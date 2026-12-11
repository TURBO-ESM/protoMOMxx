// SKILLS: 0.3.3
///
/// @file mom_eos_linear.cpp
/// @brief Box-level AMReX kernels for the MOM6 linear equation of state.
///
#include <AMReX.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>

#include "mom_eos_linear.hpp"

using namespace amrex;
using namespace amrex::literals;

namespace MOM {

///
/// @brief Integral in x of the difference between the pressure anomaly at the top and bottom of
///        each layer, divided by the x grid spacing, at u-points.
///
/// @tparam do_massWeight  Indicates whether to do mass weighting.
/// @tparam top_massWeight Indicates whether to do mass weighting the sea surface
/// @param bx         The u-points and layers to work on
/// @param T          Potential temperature relative to the surface [C ~> degC]
/// @param S          Salinity [S ~> ppt]
/// @param e          Height of interfaces [Z ~> m]
/// @param z0pres     The height at which the pressure is zero [Z ~> m]
/// @param dpa        The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param intx_dpa   The integral in x of the difference between the pressure anomaly at the top
///                   and bottom of the layer divided by the x grid spacing [R L2 T-2 ~> Pa]
/// @param bathyT     The depth of the bathymetry [Z ~> m]
/// @param SSH        The sea surface height [Z ~> m]
/// @param rho_ref    A mean density [R ~> kg m-3], that is subtracted out to reduce the magnitude
///                   of each of the integrals.
/// @param G_e        The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param GxRho      The gravitational acceleration times mean ocean density [R L2 Z-1 T-2 ~> Pa m-1]
/// @param Rho_T0_S0  The density at T=0, S=0 [R ~> kg m-3]
/// @param dRho_dT    The derivative of density with temperature [R C-1 ~> kg m-3 degC-1]
/// @param dRho_dS    The derivative of density with salinity [R S-1 ~> kg m-3 ppt-1]
/// @param dRho_dp    The derivative of density with pressure [L-2 T2 ~> m-2 s2]
/// @param dz_neglect A miniscule thickness change [Z ~> m]
///
template <bool do_massWeight, bool top_massWeight>
void int_density_dz_linear_intx(const Box& bx,
                                Array4<const Real> const& T,
                                Array4<const Real> const& S,
                                Array4<const Real> const& e,
                                Array4<const Real> const& z0pres,
                                Array4<const Real> const& dpa,
                                Array4<Real>       const& intx_dpa,
                                Array4<const Real> const& bathyT,
                                Array4<const Real> const& SSH,
                                const Real rho_ref,
                                const Real G_e,
                                const Real GxRho,
                                const Real Rho_T0_S0,
                                const Real dRho_dT,
                                const Real dRho_dS,
                                const Real dRho_dp,
                                const Real dz_neglect)
{
    /// Rational constants [nondim].
    const Real C1_6 = 1.0_rt / 6.0_rt;
    const Real C1_90 = 1.0_rt / 90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// A pressure-thickness below topography [Z ~> m].
        Real hWght;
        /// Layer thicknesses [Z ~> m].
        Real dz, dzL, dzR;
        /// The layer averaged pressure [R L2 T-2 ~> Pa]
        Real p_ave;
        /// rho_anom to the left and right [R ~> kg m-3].
        Real raL, raR;
        /// Pressure-thicknesses of the columns to the left and right [Z ~> m].
        Real hL, hR;
        /// The inverse of the denominator in the weights [Z-2 ~> m-2].
        Real iDenom;
        /// hWt_LA is the weighted influence of A on the left column [nondim].
        Real hWt_LL, hWt_LR;
        /// hWt_RA is the weighted influence of A on the right column [nondim].
        Real hWt_RL, hWt_RR;
        /// The linear weights of the left and right columns [nondim].
        Real wt_L, wt_R;
        /// The weights for tracers from the left and right columns [nondim].
        Real wtT_L, wtT_R;
        /// The density anomaly from rho_ref [R ~> kg m-3].
        Real rho_anom;
        /// The integrals of density with height at the 5 sub-column locations [R L2 T-2 ~> Pa]
        Real intz[5];

        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation of
        /// T & S along the top and bottom integrals, akin to thickness weighting.
        hWght = 0.0_rt;
        if constexpr (do_massWeight)
            hWght = amrex::max(0.0_rt, -bathyT(i,j,0)-e(i+1,j,k), -bathyT(i+1,j,0)-e(i,j,k));
        if constexpr (top_massWeight)
            hWght = amrex::max(hWght, e(i+1,j,k+1)-SSH(i,j,0), e(i,j,k+1)-SSH(i+1,j,0));

        if (hWght <= 0.0_rt) {
            dzL = e(i,j,k) - e(i,j,k+1); dzR = e(i+1,j,k) - e(i+1,j,k+1);

            p_ave = -GxRho * (0.5_rt * (e(i,j,k) + e(i,j,k+1)) - z0pres(i,j,0));
            raL = (Rho_T0_S0 - rho_ref) + ((dRho_dT*T(i,j,k) + dRho_dS*S(i,j,k)) + dRho_dp*p_ave);

            p_ave = -GxRho * (0.5_rt * (e(i+1,j,k) + e(i+1,j,k+1)) - z0pres(i+1,j,0));
            raR = (Rho_T0_S0 - rho_ref) + ((dRho_dT*T(i+1,j,k) + dRho_dS*S(i+1,j,k)) + dRho_dp*p_ave);

            intx_dpa(i,j,k) = G_e*C1_6 * ((dzL*(2.0_rt*raL + raR)) + (dzR*(2.0_rt*raR + raL)));
        } else {
            hL = (e(i,j,k) - e(i,j,k+1)) + dz_neglect;
            hR = (e(i+1,j,k) - e(i+1,j,k+1)) + dz_neglect;
            hWght = hWght * ( ((hL-hR)/(hL+hR)) * ((hL-hR)/(hL+hR)) );
            iDenom = 1.0_rt / ( hWght*(hR + hL) + hL*hR );
            hWt_LL = (hWght*hL + hR*hL) * iDenom; hWt_LR = (hWght*hR) * iDenom;
            hWt_RR = (hWght*hR + hR*hL) * iDenom; hWt_RL = (hWght*hL) * iDenom;

            intz[0] = dpa(i,j,k); intz[4] = dpa(i+1,j,k);
            for (int m = 2; m <= 4; ++m) {
                wt_L = 0.25_rt*Real(5-m); wt_R = 1.0_rt-wt_L;
                wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL); wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR);

                dz = (wt_L*(e(i,j,k) - e(i,j,k+1))) + (wt_R*(e(i+1,j,k) - e(i+1,j,k+1)));
                p_ave = -GxRho * ((wt_L * (0.5_rt * (e(i,j,k) + e(i,j,k+1)) - z0pres(i,j,0))) +
                                  (wt_R * (0.5_rt * (e(i+1,j,k) + e(i+1,j,k+1)) - z0pres(i+1,j,0))));
                rho_anom = (Rho_T0_S0 - rho_ref) +
                           ((dRho_dT * ((wtT_L*T(i,j,k)) + (wtT_R*T(i+1,j,k))) +
                             dRho_dS * ((wtT_L*S(i,j,k)) + (wtT_R*S(i+1,j,k)))) + dRho_dp * p_ave);
                intz[m-1] = G_e*rho_anom*dz;
            }
            /// Use Boole's rule to integrate the values.
            intx_dpa(i,j,k) = C1_90*(7.0_rt*(intz[0]+intz[4]) + 32.0_rt*(intz[1]+intz[3]) +
                                     12.0_rt*intz[2]);
        }
    });
}

///
/// @brief Integral in y of the difference between the pressure anomaly at the top and bottom of
///        each layer, divided by the y grid spacing, at v-points.
///
/// @tparam do_massWeight  Indicates whether to do mass weighting.
/// @tparam top_massWeight Indicates whether to do mass weighting the sea surface
/// @param bx         The v-points and layers to work on
/// @param T          Potential temperature relative to the surface [C ~> degC]
/// @param S          Salinity [S ~> ppt]
/// @param e          Height of interfaces [Z ~> m]
/// @param z0pres     The height at which the pressure is zero [Z ~> m]
/// @param dpa        The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param inty_dpa   The integral in y of the difference between the pressure anomaly at the top
///                   and bottom of the layer divided by the y grid spacing [R L2 T-2 ~> Pa]
/// @param bathyT     The depth of the bathymetry [Z ~> m]
/// @param SSH        The sea surface height [Z ~> m]
/// @param rho_ref    A mean density [R ~> kg m-3], that is subtracted out to reduce the magnitude
///                   of each of the integrals.
/// @param G_e        The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param GxRho      The gravitational acceleration times mean ocean density [R L2 Z-1 T-2 ~> Pa m-1]
/// @param Rho_T0_S0  The density at T=0, S=0 [R ~> kg m-3]
/// @param dRho_dT    The derivative of density with temperature [R C-1 ~> kg m-3 degC-1]
/// @param dRho_dS    The derivative of density with salinity [R S-1 ~> kg m-3 ppt-1]
/// @param dRho_dp    The derivative of density with pressure [L-2 T2 ~> m-2 s2]
/// @param dz_neglect A miniscule thickness change [Z ~> m]
///
template <bool do_massWeight, bool top_massWeight>
void int_density_dz_linear_inty(const Box& bx,
                                Array4<const Real> const& T,
                                Array4<const Real> const& S,
                                Array4<const Real> const& e,
                                Array4<const Real> const& z0pres,
                                Array4<const Real> const& dpa,
                                Array4<Real>       const& inty_dpa,
                                Array4<const Real> const& bathyT,
                                Array4<const Real> const& SSH,
                                const Real rho_ref,
                                const Real G_e,
                                const Real GxRho,
                                const Real Rho_T0_S0,
                                const Real dRho_dT,
                                const Real dRho_dS,
                                const Real dRho_dp,
                                const Real dz_neglect)
{
    /// Rational constants [nondim].
    const Real C1_6 = 1.0_rt / 6.0_rt;
    const Real C1_90 = 1.0_rt / 90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// A pressure-thickness below topography [Z ~> m].
        Real hWght;
        /// Layer thicknesses [Z ~> m].
        Real dz, dzL, dzR;
        /// The layer averaged pressure [R L2 T-2 ~> Pa]
        Real p_ave;
        /// rho_anom to the left and right [R ~> kg m-3].
        Real raL, raR;
        /// Pressure-thicknesses of the columns to the left and right [Z ~> m].
        Real hL, hR;
        /// The inverse of the denominator in the weights [Z-2 ~> m-2].
        Real iDenom;
        /// hWt_LA is the weighted influence of A on the left column [nondim].
        Real hWt_LL, hWt_LR;
        /// hWt_RA is the weighted influence of A on the right column [nondim].
        Real hWt_RL, hWt_RR;
        /// The linear weights of the left and right columns [nondim].
        Real wt_L, wt_R;
        /// The weights for tracers from the left and right columns [nondim].
        Real wtT_L, wtT_R;
        /// The density anomaly from rho_ref [R ~> kg m-3].
        Real rho_anom;
        /// The integrals of density with height at the 5 sub-column locations [R L2 T-2 ~> Pa]
        Real intz[5];

        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation of
        /// T & S along the top and bottom integrals, akin to thickness weighting.
        hWght = 0.0_rt;
        if constexpr (do_massWeight)
            hWght = amrex::max(0.0_rt, -bathyT(i,j,0)-e(i,j+1,k), -bathyT(i,j+1,0)-e(i,j,k));
        if constexpr (top_massWeight)
            hWght = amrex::max(hWght, e(i,j+1,k+1)-SSH(i,j,0), e(i,j,k+1)-SSH(i,j+1,0));

        if (hWght <= 0.0_rt) {
            dzL = e(i,j,k) - e(i,j,k+1); dzR = e(i,j+1,k) - e(i,j+1,k+1);

            p_ave = -GxRho * (0.5_rt * (e(i,j,k) + e(i,j,k+1)) - z0pres(i,j,0));
            raL = (Rho_T0_S0 - rho_ref) + ((dRho_dT*T(i,j,k) + dRho_dS*S(i,j,k)) + dRho_dp*p_ave);

            p_ave = -GxRho * (0.5_rt * (e(i,j+1,k) + e(i,j+1,k+1)) - z0pres(i,j+1,0));
            raR = (Rho_T0_S0 - rho_ref) + ((dRho_dT*T(i,j+1,k) + dRho_dS*S(i,j+1,k)) + dRho_dp*p_ave);

            inty_dpa(i,j,k) = G_e*C1_6 * ((dzL*(2.0_rt*raL + raR)) + (dzR*(2.0_rt*raR + raL)));
        } else {
            hL = (e(i,j,k) - e(i,j,k+1)) + dz_neglect;
            hR = (e(i,j+1,k) - e(i,j+1,k+1)) + dz_neglect;
            hWght = hWght * ( ((hL-hR)/(hL+hR)) * ((hL-hR)/(hL+hR)) );
            iDenom = 1.0_rt / ( hWght*(hR + hL) + hL*hR );
            hWt_LL = (hWght*hL + hR*hL) * iDenom; hWt_LR = (hWght*hR) * iDenom;
            hWt_RR = (hWght*hR + hR*hL) * iDenom; hWt_RL = (hWght*hL) * iDenom;

            intz[0] = dpa(i,j,k); intz[4] = dpa(i,j+1,k);
            for (int m = 2; m <= 4; ++m) {
                wt_L = 0.25_rt*Real(5-m); wt_R = 1.0_rt-wt_L;
                wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL); wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR);

                dz = (wt_L*(e(i,j,k) - e(i,j,k+1))) + (wt_R*(e(i,j+1,k) - e(i,j+1,k+1)));
                p_ave = -GxRho * ((wt_L * (0.5_rt * (e(i,j,k) + e(i,j,k+1)) - z0pres(i,j,0))) +
                                  (wt_R * (0.5_rt * (e(i,j+1,k) + e(i,j+1,k+1)) - z0pres(i,j+1,0))));
                rho_anom = (Rho_T0_S0 - rho_ref) +
                           ((dRho_dT * ((wtT_L*T(i,j,k)) + (wtT_R*T(i,j+1,k))) +
                             dRho_dS * ((wtT_L*S(i,j,k)) + (wtT_R*S(i,j+1,k)))) + dRho_dp * p_ave);
                intz[m-1] = G_e*rho_anom*dz;
            }
            /// Use Boole's rule to integrate the values.
            inty_dpa(i,j,k) = C1_90*(7.0_rt*(intz[0]+intz[4]) + 32.0_rt*(intz[1]+intz[3]) +
                                     12.0_rt*intz[2]);
        }
    });
}

void int_density_dz_linear(const Box& bxH0,
                           const Box& bxU0,
                           const Box& bxV0,
                           const Box& bxHface,
                           Array4<const Real> const& T,
                           Array4<const Real> const& S,
                           Array4<const Real> const& e,
                           const Real rho_ref,
                           const Real rho_0,
                           const Real G_e,
                           const Real Rho_T0_S0,
                           const Real dRho_dT,
                           const Real dRho_dS,
                           const Real dRho_dp,
                           Array4<Real>       const& dpa,
                           Array4<Real>       const& intz_dpa,
                           Array4<Real>       const& intx_dpa,
                           Array4<Real>       const& inty_dpa,
                           Array4<const Real> const& bathyT,
                           Array4<const Real> const& SSH,
                           const Real dz_neglect,
                           const int MassWghtInterp,
                           Array4<const Real> const& Z_0p)
{
    BL_PROFILE("int_density_dz_linear");

    /// The first and last layers to work on, the k-range of bxH0
    const int kstart = bxH0.smallEnd(2);
    const int kend   = bxH0.bigEnd(2);

    const Box hface_bx(IntVect(bxHface.smallEnd(0), bxHface.smallEnd(1), kstart),
                       IntVect(bxHface.bigEnd(0),   bxHface.bigEnd(1),   kend));
    const Box u_bx(IntVect(bxU0.smallEnd(0), bxU0.smallEnd(1), kstart),
                   IntVect(bxU0.bigEnd(0),   bxU0.bigEnd(1),   kend));
    const Box v_bx(IntVect(bxV0.smallEnd(0), bxV0.smallEnd(1), kstart),
                   IntVect(bxV0.bigEnd(0),   bxV0.bigEnd(1),   kend));
    const Box hface_2d(IntVect(bxHface.smallEnd(0), bxHface.smallEnd(1), 0),
                       IntVect(bxHface.bigEnd(0),   bxHface.bigEnd(1),   0));
    const Box e_bx = Box(e);
    const Box e_2d(IntVect(e_bx.smallEnd(0), e_bx.smallEnd(1), 0),
                   IntVect(e_bx.bigEnd(0),   e_bx.bigEnd(1),   0));

    /// The height at which the pressure is zero [Z ~> m]
    FArrayBox z0pres_fab(e_2d, 1, The_Async_Arena());
    Array4<Real> const z0pres = z0pres_fab.array();

    /// The gravitational acceleration times mean ocean density [R L2 Z-1 T-2 ~> Pa m-1]
    const Real GxRho = G_e * rho_0;

    if (Z_0p.p != nullptr) {
        z0pres_fab.copy<RunOn::Device>(FArrayBox(Z_0p), hface_2d);
    } else {
        z0pres_fab.setVal<RunOn::Device>(0.0_rt);
    }

    /// Indicates whether to do mass weighting. True for odd values
    const bool do_massWeight = (MassWghtInterp & 1) != 0;
    /// Indicates whether to do mass weighting the sea surface. True if the 2 bit is set
    const bool top_massWeight = (MassWghtInterp & 2) != 0;

    /// These array bounds work for the indexing convention of the input arrays, but
    /// on the computational domain defined for the output arrays.
    if (intz_dpa.p != nullptr) {
        ParallelFor(hface_bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int_density_dz_linear_dpa_intz_point(dpa(i,j,k), intz_dpa(i,j,k),
                                                 e(i,j,k), e(i,j,k+1), T(i,j,k), S(i,j,k),
                                                 z0pres(i,j,0), GxRho, rho_ref, G_e,
                                                 Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp);
        });
    } else {
        ParallelFor(hface_bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int_density_dz_linear_dpa_point(dpa(i,j,k),
                                            e(i,j,k), e(i,j,k+1), T(i,j,k), S(i,j,k),
                                            z0pres(i,j,0), GxRho, rho_ref, G_e,
                                            Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp);
        });
    }

    if (intx_dpa.p != nullptr) {
        if (do_massWeight && top_massWeight) {
            int_density_dz_linear_intx<true, true>(u_bx, T, S, e, z0pres, dpa, intx_dpa, bathyT, SSH,
                                                   rho_ref, G_e, GxRho, Rho_T0_S0, dRho_dT, dRho_dS,
                                                   dRho_dp, dz_neglect);
        } else if (do_massWeight) {
            int_density_dz_linear_intx<true, false>(u_bx, T, S, e, z0pres, dpa, intx_dpa, bathyT, SSH,
                                                    rho_ref, G_e, GxRho, Rho_T0_S0, dRho_dT, dRho_dS,
                                                    dRho_dp, dz_neglect);
        } else if (top_massWeight) {
            int_density_dz_linear_intx<false, true>(u_bx, T, S, e, z0pres, dpa, intx_dpa, bathyT, SSH,
                                                    rho_ref, G_e, GxRho, Rho_T0_S0, dRho_dT, dRho_dS,
                                                    dRho_dp, dz_neglect);
        } else {
            int_density_dz_linear_intx<false, false>(u_bx, T, S, e, z0pres, dpa, intx_dpa, bathyT, SSH,
                                                     rho_ref, G_e, GxRho, Rho_T0_S0, dRho_dT, dRho_dS,
                                                     dRho_dp, dz_neglect);
        }
    }

    if (inty_dpa.p != nullptr) {
        if (do_massWeight && top_massWeight) {
            int_density_dz_linear_inty<true, true>(v_bx, T, S, e, z0pres, dpa, inty_dpa, bathyT, SSH,
                                                   rho_ref, G_e, GxRho, Rho_T0_S0, dRho_dT, dRho_dS,
                                                   dRho_dp, dz_neglect);
        } else if (do_massWeight) {
            int_density_dz_linear_inty<true, false>(v_bx, T, S, e, z0pres, dpa, inty_dpa, bathyT, SSH,
                                                    rho_ref, G_e, GxRho, Rho_T0_S0, dRho_dT, dRho_dS,
                                                    dRho_dp, dz_neglect);
        } else if (top_massWeight) {
            int_density_dz_linear_inty<false, true>(v_bx, T, S, e, z0pres, dpa, inty_dpa, bathyT, SSH,
                                                    rho_ref, G_e, GxRho, Rho_T0_S0, dRho_dT, dRho_dS,
                                                    dRho_dp, dz_neglect);
        } else {
            int_density_dz_linear_inty<false, false>(v_bx, T, S, e, z0pres, dpa, inty_dpa, bathyT, SSH,
                                                     rho_ref, G_e, GxRho, Rho_T0_S0, dRho_dT, dRho_dS,
                                                     dRho_dp, dz_neglect);
        }
    }
}

///
/// @brief Integral in x of the difference between the geopotential anomaly at the top and bottom
///        of each layer, divided by the x grid spacing, at u-points.
///
/// @tparam do_massWeight  Indicates whether to do mass weighting.
/// @tparam top_massWeight Indicates whether to do mass weighting the sea surface
/// @param bx         The u-points and layers to work on
/// @param T          Potential temperature relative to the surface [C ~> degC]
/// @param S          Salinity [S ~> ppt]
/// @param p          Interface pressures [R L2 T-2 ~> Pa]
/// @param dza        The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
/// @param intx_dza   The integral in x of the difference between the geopotential anomaly at the
///                   top and bottom of the layer divided by the x grid spacing [L2 T-2 ~> m2 s-2]
/// @param bathyP     The pressure at the bathymetry [R L2 T-2 ~> Pa]
/// @param P_surf     The pressure at the ocean surface [R L2 T-2 ~> Pa]
/// @param alpha_ref  A mean specific volume that is subtracted out to reduce the magnitude of each
///                   of the integrals [R-1 ~> m3 kg-1].
/// @param Rho_T0_S0  The density at T=0, S=0 [R ~> kg m-3]
/// @param dRho_dT    The derivative of density with temperature [R C-1 ~> kg m-3 degC-1]
/// @param dRho_dS    The derivative of density with salinity [R S-1 ~> kg m-3 ppt-1]
/// @param dRho_dp    The derivative of density with pressure [L-2 T2 ~> m-2 s2]
/// @param dP_neglect A miniscule pressure change with the same units as p_t [R L2 T-2 ~> Pa]
///
template <bool do_massWeight, bool top_massWeight>
void int_spec_vol_dp_linear_intx(const Box& bx,
                                 Array4<const Real> const& T,
                                 Array4<const Real> const& S,
                                 Array4<const Real> const& p,
                                 Array4<const Real> const& dza,
                                 Array4<Real>       const& intx_dza,
                                 Array4<const Real> const& bathyP,
                                 Array4<const Real> const& P_surf,
                                 const Real alpha_ref,
                                 const Real Rho_T0_S0,
                                 const Real dRho_dT,
                                 const Real dRho_dS,
                                 const Real dRho_dp,
                                 const Real dP_neglect)
{
    /// Rational constants [nondim].
    const Real C1_6 = 1.0_rt / 6.0_rt, C1_90 = 1.0_rt / 90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// The density anomaly due to T, S and p [R ~> kg m-3]
        Real drho;
        /// The layer averaged pressure [R L2 T-2 ~> Pa]
        Real p_ave;
        /// The specific volume anomaly from 1/rho_ref [R-1 ~> m3 kg-1]
        Real alpha_anom;
        /// The specific volume anomaly to the left and right [R-1 ~> m3 kg-1]
        Real aaL, aaR;
        /// Layer pressure thicknesses [R L2 T-2 ~> Pa]
        Real dp, dpL, dpR;
        /// A pressure-thickness below topography [R L2 T-2 ~> Pa]
        Real hWght;
        /// Pressure-thicknesses of the columns to the left and right [R L2 T-2 ~> Pa]
        Real hL, hR;
        /// The inverse of the denominator in the weights [T4 R-2 L-4 ~> Pa-2]
        Real iDenom;
        /// hWt_LA is the weighted influence of A on the left column [nondim].
        Real hWt_LL, hWt_LR;
        /// hWt_RA is the weighted influence of A on the right column [nondim].
        Real hWt_RL, hWt_RR;
        /// The linear weights of the left and right columns [nondim].
        Real wt_L, wt_R;
        /// The weights for tracers from the left and right columns [nondim].
        Real wtT_L, wtT_R;
        /// The integrals of specific volume with pressure at the
        /// 5 sub-column locations [L2 T-2 ~> m2 s-2]
        Real intp[5];

        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation of
        /// T & S along the top and bottom integrals, akin to thickness weighting.
        hWght = 0.0_rt;
        if constexpr (do_massWeight) {
            hWght = amrex::max(0.0_rt, p(i+1,j,k)-bathyP(i,j,0), p(i,j,k)-bathyP(i+1,j,0));
        }
        if constexpr (top_massWeight)
            hWght = amrex::max(hWght, P_surf(i,j,0)-p(i+1,j,k+1), P_surf(i+1,j,0)-p(i,j,k+1));

        if (hWght <= 0.0_rt) {
            dpL = p(i,j,k+1) - p(i,j,k); dpR = p(i+1,j,k+1) - p(i+1,j,k);

            p_ave = 0.5_rt * (p(i,j,k+1) + p(i,j,k));
            drho = (dRho_dT*T(i,j,k) + dRho_dS*S(i,j,k)) + dRho_dp * p_ave;
            aaL = ((1.0_rt - Rho_T0_S0*alpha_ref) - drho*alpha_ref) / (Rho_T0_S0 + drho);

            p_ave = 0.5_rt * (p(i+1,j,k+1) + p(i+1,j,k));
            drho = (dRho_dT*T(i+1,j,k) + dRho_dS*S(i+1,j,k)) + dRho_dp * p_ave;
            aaR = ((1.0_rt - Rho_T0_S0*alpha_ref) - drho*alpha_ref) / (Rho_T0_S0 + drho);

            intx_dza(i,j,k) = C1_6 * (2.0_rt*((dpL*aaL) + (dpR*aaR)) + ((dpL*aaR) + (dpR*aaL)));
        } else {
            hL = (p(i,j,k+1) - p(i,j,k)) + dP_neglect;
            hR = (p(i+1,j,k+1) - p(i+1,j,k)) + dP_neglect;
            hWght = hWght * ( ((hL-hR)/(hL+hR)) * ((hL-hR)/(hL+hR)) );
            iDenom = 1.0_rt / ( hWght*(hR + hL) + hL*hR );
            hWt_LL = (hWght*hL + hR*hL) * iDenom; hWt_LR = (hWght*hR) * iDenom;
            hWt_RR = (hWght*hR + hR*hL) * iDenom; hWt_RL = (hWght*hL) * iDenom;

            intp[0] = dza(i,j,k); intp[4] = dza(i+1,j,k);
            for (int m = 2; m <= 4; ++m) {
                wt_L = 0.25_rt*Real(5-m); wt_R = 1.0_rt-wt_L;
                wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL); wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR);

                /// T, S, and p are interpolated in the horizontal.  The p interpolation
                /// is linear, but for T and S it may be thickness weighted.
                dp = (wt_L*(p(i,j,k+1) - p(i,j,k))) + (wt_R*(p(i+1,j,k+1) - p(i+1,j,k)));
                p_ave = 0.5_rt*((wt_L*(p(i,j,k)+p(i,j,k+1))) + (wt_R*(p(i+1,j,k)+p(i+1,j,k+1))));

                drho = (dRho_dT*((wtT_L*T(i,j,k)) + (wtT_R*T(i+1,j,k))) +
                        dRho_dS*((wtT_L*S(i,j,k)) + (wtT_R*S(i+1,j,k)))) + dRho_dp * p_ave;
                /// alpha_anom = 1.0/(Rho_T0_S0  + drho)) - alpha_ref
                alpha_anom = ((1.0_rt-Rho_T0_S0*alpha_ref) - drho*alpha_ref) / (Rho_T0_S0 + drho);
                intp[m-1] = alpha_anom*dp;
            }
            /// Use Boole's rule to integrate the interface height anomaly values in y.
            intx_dza(i,j,k) = C1_90*(7.0_rt*(intp[0]+intp[4]) + 32.0_rt*(intp[1]+intp[3]) +
                                     12.0_rt*intp[2]);
        }
    });
}

///
/// @brief Integral in y of the difference between the geopotential anomaly at the top and bottom
///        of each layer, divided by the y grid spacing, at v-points.
///
/// @tparam do_massWeight  Indicates whether to do mass weighting.
/// @tparam top_massWeight Indicates whether to do mass weighting the sea surface
/// @param bx         The v-points and layers to work on
/// @param T          Potential temperature relative to the surface [C ~> degC]
/// @param S          Salinity [S ~> ppt]
/// @param p          Interface pressures [R L2 T-2 ~> Pa]
/// @param dza        The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
/// @param inty_dza   The integral in y of the difference between the geopotential anomaly at the
///                   top and bottom of the layer divided by the y grid spacing [L2 T-2 ~> m2 s-2]
/// @param bathyP     The pressure at the bathymetry [R L2 T-2 ~> Pa]
/// @param P_surf     The pressure at the ocean surface [R L2 T-2 ~> Pa]
/// @param alpha_ref  A mean specific volume that is subtracted out to reduce the magnitude of each
///                   of the integrals [R-1 ~> m3 kg-1].
/// @param Rho_T0_S0  The density at T=0, S=0 [R ~> kg m-3]
/// @param dRho_dT    The derivative of density with temperature [R C-1 ~> kg m-3 degC-1]
/// @param dRho_dS    The derivative of density with salinity [R S-1 ~> kg m-3 ppt-1]
/// @param dRho_dp    The derivative of density with pressure [L-2 T2 ~> m-2 s2]
/// @param dP_neglect A miniscule pressure change with the same units as p_t [R L2 T-2 ~> Pa]
///
template <bool do_massWeight, bool top_massWeight>
void int_spec_vol_dp_linear_inty(const Box& bx,
                                 Array4<const Real> const& T,
                                 Array4<const Real> const& S,
                                 Array4<const Real> const& p,
                                 Array4<const Real> const& dza,
                                 Array4<Real>       const& inty_dza,
                                 Array4<const Real> const& bathyP,
                                 Array4<const Real> const& P_surf,
                                 const Real alpha_ref,
                                 const Real Rho_T0_S0,
                                 const Real dRho_dT,
                                 const Real dRho_dS,
                                 const Real dRho_dp,
                                 const Real dP_neglect)
{
    /// Rational constants [nondim].
    const Real C1_6 = 1.0_rt / 6.0_rt, C1_90 = 1.0_rt / 90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// The density anomaly due to T, S and p [R ~> kg m-3]
        Real drho;
        /// The layer averaged pressure [R L2 T-2 ~> Pa]
        Real p_ave;
        /// The specific volume anomaly from 1/rho_ref [R-1 ~> m3 kg-1]
        Real alpha_anom;
        /// The specific volume anomaly to the left and right [R-1 ~> m3 kg-1]
        Real aaL, aaR;
        /// Layer pressure thicknesses [R L2 T-2 ~> Pa]
        Real dp, dpL, dpR;
        /// A pressure-thickness below topography [R L2 T-2 ~> Pa]
        Real hWght;
        /// Pressure-thicknesses of the columns to the left and right [R L2 T-2 ~> Pa]
        Real hL, hR;
        /// The inverse of the denominator in the weights [T4 R-2 L-4 ~> Pa-2]
        Real iDenom;
        /// hWt_LA is the weighted influence of A on the left column [nondim].
        Real hWt_LL, hWt_LR;
        /// hWt_RA is the weighted influence of A on the right column [nondim].
        Real hWt_RL, hWt_RR;
        /// The linear weights of the left and right columns [nondim].
        Real wt_L, wt_R;
        /// The weights for tracers from the left and right columns [nondim].
        Real wtT_L, wtT_R;
        /// The integrals of specific volume with pressure at the
        /// 5 sub-column locations [L2 T-2 ~> m2 s-2]
        Real intp[5];

        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation of
        /// T & S along the top and bottom integrals, akin to thickness weighting.
        hWght = 0.0_rt;
        if constexpr (do_massWeight) {
            hWght = amrex::max(0.0_rt, p(i,j+1,k)-bathyP(i,j,0), p(i,j,k)-bathyP(i,j+1,0));
        }
        if constexpr (top_massWeight)
            hWght = amrex::max(hWght, P_surf(i,j,0)-p(i,j+1,k+1), P_surf(i,j+1,0)-p(i,j,k+1));

        if (hWght <= 0.0_rt) {
            dpL = p(i,j,k+1) - p(i,j,k); dpR = p(i,j+1,k+1) - p(i,j+1,k);

            p_ave = 0.5_rt * (p(i,j,k+1) + p(i,j,k));
            drho = (dRho_dT*T(i,j,k) + dRho_dS*S(i,j,k)) + dRho_dp * p_ave;
            aaL = ((1.0_rt - Rho_T0_S0*alpha_ref) - drho*alpha_ref) / (Rho_T0_S0 + drho);

            p_ave = 0.5_rt * (p(i,j+1,k+1) + p(i,j+1,k));
            drho = (dRho_dT*T(i,j+1,k) + dRho_dS*S(i,j+1,k)) + dRho_dp * p_ave;
            aaR = ((1.0_rt - Rho_T0_S0*alpha_ref) - drho*alpha_ref) / (Rho_T0_S0 + drho);

            inty_dza(i,j,k) = C1_6 * (2.0_rt*((dpL*aaL) + (dpR*aaR)) + ((dpL*aaR) + (dpR*aaL)));
        } else {
            hL = (p(i,j,k+1) - p(i,j,k)) + dP_neglect;
            hR = (p(i,j+1,k+1) - p(i,j+1,k)) + dP_neglect;
            hWght = hWght * ( ((hL-hR)/(hL+hR)) * ((hL-hR)/(hL+hR)) );
            iDenom = 1.0_rt / ( hWght*(hR + hL) + hL*hR );
            hWt_LL = (hWght*hL + hR*hL) * iDenom; hWt_LR = (hWght*hR) * iDenom;
            hWt_RR = (hWght*hR + hR*hL) * iDenom; hWt_RL = (hWght*hL) * iDenom;

            intp[0] = dza(i,j,k); intp[4] = dza(i,j+1,k);
            for (int m = 2; m <= 4; ++m) {
                wt_L = 0.25_rt*Real(5-m); wt_R = 1.0_rt-wt_L;
                wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL); wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR);

                /// T, S, and p are interpolated in the horizontal.  The p interpolation
                /// is linear, but for T and S it may be thickness weighted.
                dp = (wt_L*(p(i,j,k+1) - p(i,j,k))) + (wt_R*(p(i,j+1,k+1) - p(i,j+1,k)));
                p_ave = 0.5_rt*((wt_L*(p(i,j,k)+p(i,j,k+1))) + (wt_R*(p(i,j+1,k)+p(i,j+1,k+1))));

                drho = (dRho_dT*((wtT_L*T(i,j,k)) + (wtT_R*T(i,j+1,k))) +
                        dRho_dS*((wtT_L*S(i,j,k)) + (wtT_R*S(i,j+1,k)))) + dRho_dp * p_ave;
                /// alpha_anom = 1.0/(Rho_T0_S0  + drho)) - alpha_ref
                alpha_anom = ((1.0_rt-Rho_T0_S0*alpha_ref) - drho*alpha_ref) / (Rho_T0_S0 + drho);
                intp[m-1] = alpha_anom*dp;
            }
            /// Use Boole's rule to integrate the interface height anomaly values in y.
            inty_dza(i,j,k) = C1_90*(7.0_rt*(intp[0]+intp[4]) + 32.0_rt*(intp[1]+intp[3]) +
                                     12.0_rt*intp[2]);
        }
    });
}

void int_spec_vol_dp_linear(const Box& bxH0,
                            const Box& bxQ0,
                            const Box& bxHdza,
                            Array4<const Real> const& T,
                            Array4<const Real> const& S,
                            Array4<const Real> const& p,
                            const Real alpha_ref,
                            const Real Rho_T0_S0,
                            const Real dRho_dT,
                            const Real dRho_dS,
                            const Real dRho_dp,
                            Array4<Real>       const& dza,
                            Array4<Real>       const& intp_dza,
                            Array4<Real>       const& intx_dza,
                            Array4<Real>       const& inty_dza,
                            Array4<const Real> const& bathyP,
                            Array4<const Real> const& P_surf,
                            const Real dP_neglect,
                            const int MassWghtInterp)
{
    BL_PROFILE("int_spec_vol_dp_linear");

    /// The first and last layers to work on, the k-range of bxH0
    const int kstart = bxH0.smallEnd(2);
    const int kend   = bxH0.bigEnd(2);

    const Box hdza_bx(IntVect(bxHdza.smallEnd(0), bxHdza.smallEnd(1), kstart),
                      IntVect(bxHdza.bigEnd(0),   bxHdza.bigEnd(1),   kend));
    const Box u_bx(IntVect(bxQ0.smallEnd(0), bxH0.smallEnd(1), kstart),
                   IntVect(bxQ0.bigEnd(0),   bxH0.bigEnd(1),   kend));
    const Box v_bx(IntVect(bxH0.smallEnd(0), bxQ0.smallEnd(1), kstart),
                   IntVect(bxH0.bigEnd(0),   bxQ0.bigEnd(1),   kend));

    /// Indicates whether to do mass weighting. True for odd values
    const bool do_massWeight = (MassWghtInterp & 1) != 0;
    /// Indicates whether to do mass weighting the sea surface. True if the 2 bit is set
    const bool top_massWeight = (MassWghtInterp & 2) != 0;

    /// The sound speed squared [L2 T-2 ~> m2 s-2]
    Real lambda = 0.0_rt;
    if (dRho_dp != 0.0_rt) lambda = 1.0_rt / dRho_dp;

    if (intp_dza.p != nullptr) {
        ParallelFor(hdza_bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int_spec_vol_dp_linear_dza_intp_point(dza(i,j,k), intp_dza(i,j,k),
                                                  p(i,j,k), p(i,j,k+1), T(i,j,k), S(i,j,k),
                                                  alpha_ref, Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp,
                                                  lambda);
        });
    } else {
        ParallelFor(hdza_bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int_spec_vol_dp_linear_dza_point(dza(i,j,k),
                                             p(i,j,k), p(i,j,k+1), T(i,j,k), S(i,j,k),
                                             alpha_ref, Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp,
                                             lambda);
        });
    }

    if (intx_dza.p != nullptr) {
        if (do_massWeight && top_massWeight) {
            int_spec_vol_dp_linear_intx<true, true>(u_bx, T, S, p, dza, intx_dza, bathyP, P_surf, alpha_ref,
                                                    Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp, dP_neglect);
        } else if (do_massWeight) {
            int_spec_vol_dp_linear_intx<true, false>(u_bx, T, S, p, dza, intx_dza, bathyP, P_surf, alpha_ref,
                                                     Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp, dP_neglect);
        } else if (top_massWeight) {
            int_spec_vol_dp_linear_intx<false, true>(u_bx, T, S, p, dza, intx_dza, bathyP, P_surf, alpha_ref,
                                                     Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp, dP_neglect);
        } else {
            int_spec_vol_dp_linear_intx<false, false>(u_bx, T, S, p, dza, intx_dza, bathyP, P_surf, alpha_ref,
                                                      Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp, dP_neglect);
        }
    }

    if (inty_dza.p != nullptr) {
        if (do_massWeight && top_massWeight) {
            int_spec_vol_dp_linear_inty<true, true>(v_bx, T, S, p, dza, inty_dza, bathyP, P_surf, alpha_ref,
                                                    Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp, dP_neglect);
        } else if (do_massWeight) {
            int_spec_vol_dp_linear_inty<true, false>(v_bx, T, S, p, dza, inty_dza, bathyP, P_surf, alpha_ref,
                                                     Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp, dP_neglect);
        } else if (top_massWeight) {
            int_spec_vol_dp_linear_inty<false, true>(v_bx, T, S, p, dza, inty_dza, bathyP, P_surf, alpha_ref,
                                                     Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp, dP_neglect);
        } else {
            int_spec_vol_dp_linear_inty<false, false>(v_bx, T, S, p, dza, inty_dza, bathyP, P_surf, alpha_ref,
                                                      Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp, dP_neglect);
        }
    }
}

} // namespace MOM
