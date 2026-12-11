// SKILLS: 0.3.3
///
/// @file mom_eos_wright_full.cpp
/// @brief Box-level AMReX kernels for the MOM6 equation of state using the Wright 1997
///        expressions with full range of data.
///
#include <AMReX.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>

#include "mom_eos_wright_full.hpp"

using namespace amrex;
using namespace amrex::literals;

namespace MOM {

namespace {

/// @name Parameters in the Wright equation of state using the full range formula, which is a fit
///       to the UNESCO equation of state for the full range: -2 < theta < 40 [degC],
///       0 < S < 40 [PSU], 0  < p < 1e8 [Pa].
///
///  Note that a0/a1 ~= 2618 [degC] ; a0/a2 ~= -4333 [PSU]
///            b0/b1 ~= 156 [degC]  ; b0/b4 ~= 974 [PSU]
///            c0/c1 ~= 216 [degC]  ; c0/c4 ~= -741 [PSU]
/// @{
constexpr Real a0 = 7.133718e-4_rt;  ///< A parameter in the Wright alpha_0 fit [m3 kg-1]
constexpr Real a1 = 2.724670e-7_rt;  ///< A parameter in the Wright alpha_0 fit [m3 kg-1 degC-1]
constexpr Real a2 = -1.646582e-7_rt; ///< A parameter in the Wright alpha_0 fit [m3 kg-1 PSU-1]
constexpr Real b0 = 5.613770e8_rt;   ///< A parameter in the Wright p_0 fit [Pa]
constexpr Real b1 = 3.600337e6_rt;   ///< A parameter in the Wright p_0 fit [Pa degC-1]
constexpr Real b2 = -3.727194e4_rt;  ///< A parameter in the Wright p_0 fit [Pa degC-2]
constexpr Real b3 = 1.660557e2_rt;   ///< A parameter in the Wright p_0 fit [Pa degC-3]
constexpr Real b4 = 6.844158e5_rt;   ///< A parameter in the Wright p_0 fit [Pa PSU-1]
constexpr Real b5 = -8.389457e3_rt;  ///< A parameter in the Wright p_0 fit [Pa degC-1 PSU-1]
constexpr Real c0 = 1.609893e5_rt;   ///< A parameter in the Wright lambda fit [m2 s-2]
constexpr Real c1 = 8.427815e2_rt;   ///< A parameter in the Wright lambda fit [m2 s-2 degC-1]
constexpr Real c2 = -6.931554_rt;    ///< A parameter in the Wright lambda fit [m2 s-2 degC-2]
constexpr Real c3 = 3.869318e-2_rt;  ///< A parameter in the Wright lambda fit [m2 s-2 degC-3]
constexpr Real c4 = -1.664201e2_rt;  ///< A parameter in the Wright lambda fit [m2 s-2 PSU-1]
constexpr Real c5 = -2.765195_rt;    ///< A parameter in the Wright lambda fit [m2 s-2 degC-1 PSU-1]
/// @}

} // namespace

///
/// @brief Integral in x of the difference between the pressure anomaly at the top and bottom of
///        each layer, divided by the x grid spacing, at u-points.
///
/// @tparam do_massWeight  Indicates whether to do mass weighting.
/// @tparam top_massWeight Indicates whether to do mass weighting the sea surface
/// @param bx           The u-points and layers to work on
/// @param e            Height of interfaces [Z ~> m]
/// @param z0pres       The height at which the pressure is zero [Z ~> m]
/// @param al0_2d       A term in the Wright EOS [m3 kg-1]
/// @param p0_2d        A term in the Wright EOS [Pa]
/// @param lambda_2d    A term in the Wright EOS [m2 s-2]
/// @param dpa          The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param intx_dpa     The integral in x of the difference between the pressure anomaly at the
///                     top and bottom of the layer divided by the x grid spacing [R L2 T-2 ~> Pa]
/// @param bathyT       The depth of the bathymetry [Z ~> m]
/// @param SSH          The sea surface height [Z ~> m]
/// @param GxRho        The gravitational acceleration times density and unit conversion factors
///                     [Pa Z-1 ~> kg m-2 s-2]
/// @param g_Earth      The gravitational acceleration [m2 Z-1 s-2 ~> m s-2]
/// @param I_Rho        The inverse of the Boussinesq density [m3 kg-1]
/// @param rho_ref_mks  The reference density in MKS units [kg m-3]
/// @param Pa_to_RL2_T2 A conversion factor of pressures from Pa to the output units indicated by
///                     pres_scale [R L2 T-2 Pa-1 ~> 1]
/// @param dz_neglect   A miniscule thickness change [Z ~> m]
///
template <bool do_massWeight, bool top_massWeight>
void int_density_dz_wright_full_intx(const Box& bx,
                                Array4<const Real> const& e,
                                Array4<const Real> const& z0pres,
                                Array4<const Real> const& al0_2d,
                                Array4<const Real> const& p0_2d,
                                Array4<const Real> const& lambda_2d,
                                Array4<const Real> const& dpa,
                                Array4<Real>       const& intx_dpa,
                                Array4<const Real> const& bathyT,
                                Array4<const Real> const& SSH,
                                const Real GxRho,
                                const Real g_Earth,
                                const Real I_Rho,
                                const Real rho_ref_mks,
                                const Real Pa_to_RL2_T2,
                                const Real dz_neglect)
{
    /// Rational constants [nondim]
    const Real C1_3 = 1.0_rt/3.0_rt, C1_7 = 1.0_rt/7.0_rt;
    /// Rational constants [nondim]
    const Real C1_9 = 1.0_rt/9.0_rt, C1_90 = 1.0_rt/90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// A term in the Wright EOS [m3 kg-1]
        Real al0;
        /// A term in the Wright EOS [Pa]
        Real p0;
        /// A term in the Wright EOS [m2 s-2]
        Real lambda;
        /// A nondimensional ratio and its square [nondim]
        Real eps, eps2;
        /// The layer averaged pressure [Pa]
        Real p_ave;
        /// The inverse of al0 [kg m-3]
        Real I_al0;
        /// The inverse of the denominator [Pa-1]
        Real I_Lzz;
        /// The layer thickness [Z ~> m].
        Real dz;
        /// A pressure-thickness below topography [Z ~> m].
        Real hWght;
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
        /// The gravitational acceleration times the integrals of density
        /// with height at the 5 sub-column locations [R L2 T-2 ~> Pa].
        Real intz[5];

        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation of
        /// T & S along the top and bottom integrals, akin to thickness weighting.
        hWght = 0.0_rt;
        if constexpr (do_massWeight)
            hWght = amrex::max(0.0_rt, -bathyT(i,j,0)-e(i+1,j,k), -bathyT(i+1,j,0)-e(i,j,k));
        if constexpr (top_massWeight)
            hWght = amrex::max(hWght, e(i+1,j,k+1)-SSH(i,j,0), e(i,j,k+1)-SSH(i+1,j,0));
        if (hWght > 0.0_rt) {
            hL = (e(i,j,k) - e(i,j,k+1)) + dz_neglect;
            hR = (e(i+1,j,k) - e(i+1,j,k+1)) + dz_neglect;
            hWght = hWght * ( ((hL-hR)/(hL+hR)) * ((hL-hR)/(hL+hR)) );
            iDenom = 1.0_rt / ( hWght*(hR + hL) + hL*hR );
            hWt_LL = (hWght*hL + hR*hL) * iDenom; hWt_LR = (hWght*hR) * iDenom;
            hWt_RR = (hWght*hR + hR*hL) * iDenom; hWt_RL = (hWght*hL) * iDenom;
        } else {
            hWt_LL = 1.0_rt; hWt_LR = 0.0_rt; hWt_RR = 1.0_rt; hWt_RL = 0.0_rt;
        }

        intz[0] = dpa(i,j,k); intz[4] = dpa(i+1,j,k);
        for (int m = 2; m <= 4; ++m) {
            wt_L = 0.25_rt*Real(5-m); wt_R = 1.0_rt-wt_L;
            wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL); wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR);

            al0 = (wtT_L*al0_2d(i,j,k)) + (wtT_R*al0_2d(i+1,j,k));
            p0 = (wtT_L*p0_2d(i,j,k)) + (wtT_R*p0_2d(i+1,j,k));
            lambda = (wtT_L*lambda_2d(i,j,k)) + (wtT_R*lambda_2d(i+1,j,k));

            dz = (wt_L*(e(i,j,k) - e(i,j,k+1))) + (wt_R*(e(i+1,j,k) - e(i+1,j,k+1)));
            p_ave = -GxRho*((wt_L * (0.5_rt*(e(i,j,k)+e(i,j,k+1)) - z0pres(i,j,0))) +
                            (wt_R * (0.5_rt*(e(i+1,j,k)+e(i+1,j,k+1)) - z0pres(i+1,j,0))));

            I_al0 = 1.0_rt / al0;
            I_Lzz = 1.0_rt / ((p0 + p_ave) + lambda * I_al0);
            eps = 0.5_rt*(GxRho*dz)*I_Lzz; eps2 = eps*eps;

            intz[m-1] = Pa_to_RL2_T2 * ( (g_Earth*dz) * ((p0 + p_ave)*(I_Lzz*I_al0) - rho_ref_mks) - 2.0_rt*eps *
                        (I_Rho * (lambda * (I_al0*I_al0))) *
                        (eps2 * (C1_3 + eps2*(0.2_rt + eps2*(C1_7 + C1_9*eps2)))) );
        }
        /// Use Boole's rule to integrate the values.
        intx_dpa(i,j,k) = C1_90*(7.0_rt*(intz[0]+intz[4]) + 32.0_rt*(intz[1]+intz[3]) + 12.0_rt*intz[2]);
    });
}

///
/// @brief Integral in y of the difference between the pressure anomaly at the top and bottom of
///        each layer, divided by the y grid spacing, at v-points.
///
/// @tparam do_massWeight  Indicates whether to do mass weighting.
/// @tparam top_massWeight Indicates whether to do mass weighting the sea surface
/// @param bx           The v-points and layers to work on
/// @param e            Height of interfaces [Z ~> m]
/// @param z0pres       The height at which the pressure is zero [Z ~> m]
/// @param al0_2d       A term in the Wright EOS [m3 kg-1]
/// @param p0_2d        A term in the Wright EOS [Pa]
/// @param lambda_2d    A term in the Wright EOS [m2 s-2]
/// @param dpa          The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param inty_dpa     The integral in y of the difference between the pressure anomaly at the
///                     top and bottom of the layer divided by the y grid spacing [R L2 T-2 ~> Pa]
/// @param bathyT       The depth of the bathymetry [Z ~> m]
/// @param SSH          The sea surface height [Z ~> m]
/// @param GxRho        The gravitational acceleration times density and unit conversion factors
///                     [Pa Z-1 ~> kg m-2 s-2]
/// @param g_Earth      The gravitational acceleration [m2 Z-1 s-2 ~> m s-2]
/// @param I_Rho        The inverse of the Boussinesq density [m3 kg-1]
/// @param rho_ref_mks  The reference density in MKS units [kg m-3]
/// @param Pa_to_RL2_T2 A conversion factor of pressures from Pa to the output units indicated by
///                     pres_scale [R L2 T-2 Pa-1 ~> 1]
/// @param dz_neglect   A miniscule thickness change [Z ~> m]
///
template <bool do_massWeight, bool top_massWeight>
void int_density_dz_wright_full_inty(const Box& bx,
                                Array4<const Real> const& e,
                                Array4<const Real> const& z0pres,
                                Array4<const Real> const& al0_2d,
                                Array4<const Real> const& p0_2d,
                                Array4<const Real> const& lambda_2d,
                                Array4<const Real> const& dpa,
                                Array4<Real>       const& inty_dpa,
                                Array4<const Real> const& bathyT,
                                Array4<const Real> const& SSH,
                                const Real GxRho,
                                const Real g_Earth,
                                const Real I_Rho,
                                const Real rho_ref_mks,
                                const Real Pa_to_RL2_T2,
                                const Real dz_neglect)
{
    /// Rational constants [nondim]
    const Real C1_3 = 1.0_rt/3.0_rt, C1_7 = 1.0_rt/7.0_rt;
    /// Rational constants [nondim]
    const Real C1_9 = 1.0_rt/9.0_rt, C1_90 = 1.0_rt/90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// A term in the Wright EOS [m3 kg-1]
        Real al0;
        /// A term in the Wright EOS [Pa]
        Real p0;
        /// A term in the Wright EOS [m2 s-2]
        Real lambda;
        /// A nondimensional ratio and its square [nondim]
        Real eps, eps2;
        /// The layer averaged pressure [Pa]
        Real p_ave;
        /// The inverse of al0 [kg m-3]
        Real I_al0;
        /// The inverse of the denominator [Pa-1]
        Real I_Lzz;
        /// The layer thickness [Z ~> m].
        Real dz;
        /// A pressure-thickness below topography [Z ~> m].
        Real hWght;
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
        /// The gravitational acceleration times the integrals of density
        /// with height at the 5 sub-column locations [R L2 T-2 ~> Pa].
        Real intz[5];

        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation of
        /// T & S along the top and bottom integrals, akin to thickness weighting.
        hWght = 0.0_rt;
        if constexpr (do_massWeight)
            hWght = amrex::max(0.0_rt, -bathyT(i,j,0)-e(i,j+1,k), -bathyT(i,j+1,0)-e(i,j,k));
        if constexpr (top_massWeight)
            hWght = amrex::max(hWght, e(i,j+1,k+1)-SSH(i,j,0), e(i,j,k+1)-SSH(i,j+1,0));
        if (hWght > 0.0_rt) {
            hL = (e(i,j,k) - e(i,j,k+1)) + dz_neglect;
            hR = (e(i,j+1,k) - e(i,j+1,k+1)) + dz_neglect;
            hWght = hWght * ( ((hL-hR)/(hL+hR)) * ((hL-hR)/(hL+hR)) );
            iDenom = 1.0_rt / ( hWght*(hR + hL) + hL*hR );
            hWt_LL = (hWght*hL + hR*hL) * iDenom; hWt_LR = (hWght*hR) * iDenom;
            hWt_RR = (hWght*hR + hR*hL) * iDenom; hWt_RL = (hWght*hL) * iDenom;
        } else {
            hWt_LL = 1.0_rt; hWt_LR = 0.0_rt; hWt_RR = 1.0_rt; hWt_RL = 0.0_rt;
        }

        intz[0] = dpa(i,j,k); intz[4] = dpa(i,j+1,k);
        for (int m = 2; m <= 4; ++m) {
            wt_L = 0.25_rt*Real(5-m); wt_R = 1.0_rt-wt_L;
            wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL); wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR);

            al0 = (wtT_L*al0_2d(i,j,k)) + (wtT_R*al0_2d(i,j+1,k));
            p0 = (wtT_L*p0_2d(i,j,k)) + (wtT_R*p0_2d(i,j+1,k));
            lambda = (wtT_L*lambda_2d(i,j,k)) + (wtT_R*lambda_2d(i,j+1,k));

            dz = (wt_L*(e(i,j,k) - e(i,j,k+1))) + (wt_R*(e(i,j+1,k) - e(i,j+1,k+1)));
            p_ave = -GxRho*((wt_L*(0.5_rt*(e(i,j,k)+e(i,j,k+1))-z0pres(i,j,0))) +
                            (wt_R*(0.5_rt*(e(i,j+1,k)+e(i,j+1,k+1))-z0pres(i,j+1,0))));

            I_al0 = 1.0_rt / al0;
            I_Lzz = 1.0_rt / ((p0 + p_ave) + lambda * I_al0);
            eps = 0.5_rt*(GxRho*dz)*I_Lzz; eps2 = eps*eps;

            intz[m-1] = Pa_to_RL2_T2 * ( (g_Earth*dz) * ((p0 + p_ave)*(I_Lzz*I_al0) - rho_ref_mks) - 2.0_rt*eps *
                        (I_Rho * (lambda * (I_al0*I_al0))) *
                        (eps2 * (C1_3 + eps2*(0.2_rt + eps2*(C1_7 + C1_9*eps2)))) );
        }
        /// Use Boole's rule to integrate the values.
        inty_dpa(i,j,k) = C1_90*(7.0_rt*(intz[0]+intz[4]) + 32.0_rt*(intz[1]+intz[3]) + 12.0_rt*intz[2]);
    });
}

void int_density_dz_wright_full(const Box& bxH0,
                           const Box& bxU0,
                           const Box& bxV0,
                           const Box& bxHface,
                           Array4<const Real> const& T,
                           Array4<const Real> const& S,
                           Array4<const Real> const& e,
                           const Real rho_ref,
                           const Real rho_0,
                           const Real G_e,
                           Array4<Real>       const& dpa,
                           Array4<Real>       const& intz_dpa,
                           Array4<Real>       const& intx_dpa,
                           Array4<Real>       const& inty_dpa,
                           Array4<const Real> const& bathyT,
                           Array4<const Real> const& SSH,
                           const Real dz_neglect,
                           const int MassWghtInterp,
                           const Real rho_scale,
                           const Real pres_scale,
                           const Real temp_scale,
                           const Real saln_scale,
                           Array4<const Real> const& Z_0p)
{
    BL_PROFILE("int_density_dz_wright_full");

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
    const Box e_3d(IntVect(e_bx.smallEnd(0), e_bx.smallEnd(1), kstart),
                   IntVect(e_bx.bigEnd(0),   e_bx.bigEnd(1),   kend));

    /// A term in the Wright EOS [m3 kg-1]
    FArrayBox al0_2d_fab(e_3d, 1, The_Async_Arena());
    Array4<Real> const al0_2d = al0_2d_fab.array();
    /// A term in the Wright EOS [Pa]
    FArrayBox p0_2d_fab(e_3d, 1, The_Async_Arena());
    Array4<Real> const p0_2d = p0_2d_fab.array();
    /// A term in the Wright EOS [m2 s-2]
    FArrayBox lambda_2d_fab(e_3d, 1, The_Async_Arena());
    Array4<Real> const lambda_2d = lambda_2d_fab.array();
    /// The height at which the pressure is zero [Z ~> m]
    FArrayBox z0pres_fab(e_2d, 1, The_Async_Arena());
    Array4<Real> const z0pres = z0pres_fab.array();

    /// These array bounds work for the indexing convention of the input arrays, but
    /// on the computational domain defined for the output arrays.

    /// The gravitational acceleration times density and unit conversion factors [Pa Z-1 ~> kg m-2 s-2]
    const Real GxRho = pres_scale * G_e * rho_0;
    /// The gravitational acceleration [m2 Z-1 s-2 ~> m s-2]
    Real g_Earth = pres_scale * G_e;
    /// A conversion factor of pressures from Pa to the output units indicated by
    /// pres_scale [R L2 T-2 Pa-1 ~> 1].
    const Real Pa_to_RL2_T2 = 1.0_rt / pres_scale;
    g_Earth = g_Earth * rho_scale;
    /// The reference density in MKS units [kg m-3]
    const Real rho_ref_mks = rho_ref / rho_scale;
    /// The inverse of the Boussinesq density [m3 kg-1]
    const Real I_Rho = rho_scale / rho_0;
    if (Z_0p.p != nullptr) {
        z0pres_fab.copy<RunOn::Device>(FArrayBox(Z_0p), hface_2d);
    } else {
        z0pres_fab.setVal<RunOn::Device>(0.0_rt);
    }

    /// The partly rescaled parameters in the Wright equation of state
    EOS_Wright_full_coeffs cf;
    cf.a0 = a0; cf.b0 = b0; cf.c0 = c0;
    cf.a1s = a1; cf.a2s = a2;
    cf.b1s = b1; cf.b2s = b2; cf.b3s = b3; cf.b4s = b4; cf.b5s = b5;
    cf.c1s = c1; cf.c2s = c2; cf.c3s = c3; cf.c4s = c4; cf.c5s = c5;

    if (temp_scale != 1.0_rt) {
        cf.a1s = cf.a1s * temp_scale;
        cf.b1s = cf.b1s * temp_scale;                          cf.b2s = cf.b2s * (temp_scale*temp_scale);
        cf.b3s = cf.b3s * ((temp_scale*temp_scale)*temp_scale); cf.b5s = cf.b5s * temp_scale;
        cf.c1s = cf.c1s * temp_scale;                          cf.c2s = cf.c2s * (temp_scale*temp_scale);
        cf.c3s = cf.c3s * ((temp_scale*temp_scale)*temp_scale); cf.c5s = cf.c5s * temp_scale;
    }

    if (saln_scale != 1.0_rt) {
        cf.a2s = cf.a2s * saln_scale;
        cf.b4s = cf.b4s * saln_scale; cf.b5s = cf.b5s * saln_scale;
        cf.c4s = cf.c4s * saln_scale; cf.c5s = cf.c5s * saln_scale;
    }

    /// Indicates whether to do mass weighting. True for odd values
    const bool do_massWeight = (MassWghtInterp & 1) != 0;
    /// Indicates whether to do mass weighting the sea surface. True if the 2 bit is set
    const bool top_massWeight = (MassWghtInterp & 2) != 0;

    if (intz_dpa.p != nullptr) {
        ParallelFor(hface_bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int_density_dz_wright_full_dpa_intz_point(dpa(i,j,k), intz_dpa(i,j,k),
                                                 al0_2d(i,j,k), p0_2d(i,j,k), lambda_2d(i,j,k),
                                                 e(i,j,k), e(i,j,k+1), T(i,j,k), S(i,j,k),
                                                 z0pres(i,j,0), GxRho, g_Earth, I_Rho,
                                                 rho_ref_mks, Pa_to_RL2_T2, cf);
        });
    } else {
        ParallelFor(hface_bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int_density_dz_wright_full_dpa_point(dpa(i,j,k),
                                            al0_2d(i,j,k), p0_2d(i,j,k), lambda_2d(i,j,k),
                                            e(i,j,k), e(i,j,k+1), T(i,j,k), S(i,j,k),
                                            z0pres(i,j,0), GxRho, g_Earth, I_Rho,
                                            rho_ref_mks, Pa_to_RL2_T2, cf);
        });
    }

    if (intx_dpa.p != nullptr) {
        if (do_massWeight && top_massWeight) {
            int_density_dz_wright_full_intx<true, true>(u_bx, e, z0pres, al0_2d, p0_2d, lambda_2d, dpa, intx_dpa,
                                                   bathyT, SSH, GxRho, g_Earth, I_Rho, rho_ref_mks,
                                                   Pa_to_RL2_T2, dz_neglect);
        } else if (do_massWeight) {
            int_density_dz_wright_full_intx<true, false>(u_bx, e, z0pres, al0_2d, p0_2d, lambda_2d, dpa, intx_dpa,
                                                    bathyT, SSH, GxRho, g_Earth, I_Rho, rho_ref_mks,
                                                    Pa_to_RL2_T2, dz_neglect);
        } else if (top_massWeight) {
            int_density_dz_wright_full_intx<false, true>(u_bx, e, z0pres, al0_2d, p0_2d, lambda_2d, dpa, intx_dpa,
                                                    bathyT, SSH, GxRho, g_Earth, I_Rho, rho_ref_mks,
                                                    Pa_to_RL2_T2, dz_neglect);
        } else {
            int_density_dz_wright_full_intx<false, false>(u_bx, e, z0pres, al0_2d, p0_2d, lambda_2d, dpa, intx_dpa,
                                                     bathyT, SSH, GxRho, g_Earth, I_Rho, rho_ref_mks,
                                                     Pa_to_RL2_T2, dz_neglect);
        }
    }

    if (inty_dpa.p != nullptr) {
        if (do_massWeight && top_massWeight) {
            int_density_dz_wright_full_inty<true, true>(v_bx, e, z0pres, al0_2d, p0_2d, lambda_2d, dpa, inty_dpa,
                                                   bathyT, SSH, GxRho, g_Earth, I_Rho, rho_ref_mks,
                                                   Pa_to_RL2_T2, dz_neglect);
        } else if (do_massWeight) {
            int_density_dz_wright_full_inty<true, false>(v_bx, e, z0pres, al0_2d, p0_2d, lambda_2d, dpa, inty_dpa,
                                                    bathyT, SSH, GxRho, g_Earth, I_Rho, rho_ref_mks,
                                                    Pa_to_RL2_T2, dz_neglect);
        } else if (top_massWeight) {
            int_density_dz_wright_full_inty<false, true>(v_bx, e, z0pres, al0_2d, p0_2d, lambda_2d, dpa, inty_dpa,
                                                    bathyT, SSH, GxRho, g_Earth, I_Rho, rho_ref_mks,
                                                    Pa_to_RL2_T2, dz_neglect);
        } else {
            int_density_dz_wright_full_inty<false, false>(v_bx, e, z0pres, al0_2d, p0_2d, lambda_2d, dpa, inty_dpa,
                                                     bathyT, SSH, GxRho, g_Earth, I_Rho, rho_ref_mks,
                                                     Pa_to_RL2_T2, dz_neglect);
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
/// @param p          Interface pressures [R L2 T-2 ~> Pa]
/// @param al0_2d     A term in the Wright EOS [R-1 ~> m3 kg-1]
/// @param p0_2d      A term in the Wright EOS [R L2 T-2 ~> Pa]
/// @param lambda_2d  A term in the Wright EOS [L2 T-2 ~> m2 s-2]
/// @param dza        The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
/// @param intx_dza   The integral in x of the difference between the geopotential anomaly at the
///                   top and bottom of the layer divided by the x grid spacing [L2 T-2 ~> m2 s-2]
/// @param bathyP     The pressure at the bathymetry [R L2 T-2 ~> Pa]
/// @param P_surf     The pressure at the ocean surface [R L2 T-2 ~> Pa]
/// @param spv_ref    A mean specific volume that is subtracted out to reduce the magnitude of each
///                   of the integrals [R-1 ~> m3 kg-1].
/// @param dP_neglect A miniscule pressure change with the same units as p_t [R L2 T-2 ~> Pa]
///
template <bool do_massWeight, bool top_massWeight>
void int_spec_vol_dp_wright_full_intx(const Box& bx,
                                 Array4<const Real> const& p,
                                 Array4<const Real> const& al0_2d,
                                 Array4<const Real> const& p0_2d,
                                 Array4<const Real> const& lambda_2d,
                                 Array4<const Real> const& dza,
                                 Array4<Real>       const& intx_dza,
                                 Array4<const Real> const& bathyP,
                                 Array4<const Real> const& P_surf,
                                 const Real spv_ref,
                                 const Real dP_neglect)
{
    /// Rational constants [nondim]
    const Real C1_3 = 1.0_rt/3.0_rt, C1_7 = 1.0_rt/7.0_rt;
    /// Rational constants [nondim]
    const Real C1_9 = 1.0_rt/9.0_rt, C1_90 = 1.0_rt/90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// A term in the Wright EOS [R-1 ~> m3 kg-1]
        Real al0;
        /// A term in the Wright EOS [R L2 T-2 ~> Pa]
        Real p0;
        /// A term in the Wright EOS [L2 T-2 ~> m2 s-2]
        Real lambda;
        /// The layer average pressure [R L2 T-2 ~> Pa]
        Real p_ave;
        /// The inverse of p0 plus p_ave [T2 R-1 L-2 ~> Pa-1].
        Real I_pterm;
        /// A nondimensional ratio and its square [nondim]
        Real eps, eps2;
        /// The pressure change through a layer [R L2 T-2 ~> Pa].
        Real dp;
        /// A pressure-thickness below topography [R L2 T-2 ~> Pa].
        Real hWght;
        /// Pressure-thicknesses of the columns to the left and right [R L2 T-2 ~> Pa].
        Real hL, hR;
        /// The inverse of the denominator in the weights [T4 R-2 L-4 ~> Pa-2].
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
        /// 5 sub-column locations [L2 T-2 ~> m2 s-2].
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
        if (hWght > 0.0_rt) {
            hL = (p(i,j,k+1) - p(i,j,k)) + dP_neglect;
            hR = (p(i+1,j,k+1) - p(i+1,j,k)) + dP_neglect;
            hWght = hWght * ( ((hL-hR)/(hL+hR)) * ((hL-hR)/(hL+hR)) );
            iDenom = 1.0_rt / ( hWght*(hR + hL) + hL*hR );
            hWt_LL = (hWght*hL + hR*hL) * iDenom; hWt_LR = (hWght*hR) * iDenom;
            hWt_RR = (hWght*hR + hR*hL) * iDenom; hWt_RL = (hWght*hL) * iDenom;
        } else {
            hWt_LL = 1.0_rt; hWt_LR = 0.0_rt; hWt_RR = 1.0_rt; hWt_RL = 0.0_rt;
        }

        intp[0] = dza(i,j,k); intp[4] = dza(i+1,j,k);
        for (int m = 2; m <= 4; ++m) {
            wt_L = 0.25_rt*Real(5-m); wt_R = 1.0_rt-wt_L;
            wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL); wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR);

            /// T, S, and p are interpolated in the horizontal.  The p interpolation
            /// is linear, but for T and S it may be thickness weighted.
            al0 = (wtT_L*al0_2d(i,j,k)) + (wtT_R*al0_2d(i+1,j,k));
            p0 = (wtT_L*p0_2d(i,j,k)) + (wtT_R*p0_2d(i+1,j,k));
            lambda = (wtT_L*lambda_2d(i,j,k)) + (wtT_R*lambda_2d(i+1,j,k));

            dp = (wt_L*(p(i,j,k+1) - p(i,j,k))) + (wt_R*(p(i+1,j,k+1) - p(i+1,j,k)));
            p_ave = 0.5_rt*((wt_L*(p(i,j,k)+p(i,j,k+1))) + (wt_R*(p(i+1,j,k)+p(i+1,j,k+1))));

            I_pterm = 1.0_rt / (p0 + p_ave);
            eps = 0.5_rt * dp * I_pterm; eps2 = eps*eps;
            intp[m-1] = ((al0 - spv_ref) + lambda * I_pterm)*dp + 2.0_rt*eps*
                        lambda * eps2 * (C1_3 + eps2*(0.2_rt + eps2*(C1_7 + C1_9*eps2)));
        }
        /// Use Boole's rule to integrate the values.
        intx_dza(i,j,k) = C1_90*(7.0_rt*(intp[0]+intp[4]) + 32.0_rt*(intp[1]+intp[3]) +
                                 12.0_rt*intp[2]);
    });
}

///
/// @brief Integral in y of the difference between the geopotential anomaly at the top and bottom
///        of each layer, divided by the y grid spacing, at v-points.
///
/// @tparam do_massWeight  Indicates whether to do mass weighting.
/// @tparam top_massWeight Indicates whether to do mass weighting the sea surface
/// @param bx         The v-points and layers to work on
/// @param p          Interface pressures [R L2 T-2 ~> Pa]
/// @param al0_2d     A term in the Wright EOS [R-1 ~> m3 kg-1]
/// @param p0_2d      A term in the Wright EOS [R L2 T-2 ~> Pa]
/// @param lambda_2d  A term in the Wright EOS [L2 T-2 ~> m2 s-2]
/// @param dza        The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
/// @param inty_dza   The integral in y of the difference between the geopotential anomaly at the
///                   top and bottom of the layer divided by the y grid spacing [L2 T-2 ~> m2 s-2]
/// @param bathyP     The pressure at the bathymetry [R L2 T-2 ~> Pa]
/// @param P_surf     The pressure at the ocean surface [R L2 T-2 ~> Pa]
/// @param spv_ref    A mean specific volume that is subtracted out to reduce the magnitude of each
///                   of the integrals [R-1 ~> m3 kg-1].
/// @param dP_neglect A miniscule pressure change with the same units as p_t [R L2 T-2 ~> Pa]
///
template <bool do_massWeight, bool top_massWeight>
void int_spec_vol_dp_wright_full_inty(const Box& bx,
                                 Array4<const Real> const& p,
                                 Array4<const Real> const& al0_2d,
                                 Array4<const Real> const& p0_2d,
                                 Array4<const Real> const& lambda_2d,
                                 Array4<const Real> const& dza,
                                 Array4<Real>       const& inty_dza,
                                 Array4<const Real> const& bathyP,
                                 Array4<const Real> const& P_surf,
                                 const Real spv_ref,
                                 const Real dP_neglect)
{
    /// Rational constants [nondim]
    const Real C1_3 = 1.0_rt/3.0_rt, C1_7 = 1.0_rt/7.0_rt;
    /// Rational constants [nondim]
    const Real C1_9 = 1.0_rt/9.0_rt, C1_90 = 1.0_rt/90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// A term in the Wright EOS [R-1 ~> m3 kg-1]
        Real al0;
        /// A term in the Wright EOS [R L2 T-2 ~> Pa]
        Real p0;
        /// A term in the Wright EOS [L2 T-2 ~> m2 s-2]
        Real lambda;
        /// The layer average pressure [R L2 T-2 ~> Pa]
        Real p_ave;
        /// The inverse of p0 plus p_ave [T2 R-1 L-2 ~> Pa-1].
        Real I_pterm;
        /// A nondimensional ratio and its square [nondim]
        Real eps, eps2;
        /// The pressure change through a layer [R L2 T-2 ~> Pa].
        Real dp;
        /// A pressure-thickness below topography [R L2 T-2 ~> Pa].
        Real hWght;
        /// Pressure-thicknesses of the columns to the left and right [R L2 T-2 ~> Pa].
        Real hL, hR;
        /// The inverse of the denominator in the weights [T4 R-2 L-4 ~> Pa-2].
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
        /// 5 sub-column locations [L2 T-2 ~> m2 s-2].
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
        if (hWght > 0.0_rt) {
            hL = (p(i,j,k+1) - p(i,j,k)) + dP_neglect;
            hR = (p(i,j+1,k+1) - p(i,j+1,k)) + dP_neglect;
            hWght = hWght * ( ((hL-hR)/(hL+hR)) * ((hL-hR)/(hL+hR)) );
            iDenom = 1.0_rt / ( hWght*(hR + hL) + hL*hR );
            hWt_LL = (hWght*hL + hR*hL) * iDenom; hWt_LR = (hWght*hR) * iDenom;
            hWt_RR = (hWght*hR + hR*hL) * iDenom; hWt_RL = (hWght*hL) * iDenom;
        } else {
            hWt_LL = 1.0_rt; hWt_LR = 0.0_rt; hWt_RR = 1.0_rt; hWt_RL = 0.0_rt;
        }

        intp[0] = dza(i,j,k); intp[4] = dza(i,j+1,k);
        for (int m = 2; m <= 4; ++m) {
            wt_L = 0.25_rt*Real(5-m); wt_R = 1.0_rt-wt_L;
            wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL); wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR);

            /// T, S, and p are interpolated in the horizontal.  The p interpolation
            /// is linear, but for T and S it may be thickness weighted.
            al0 = (wt_L*al0_2d(i,j,k)) + (wt_R*al0_2d(i,j+1,k));
            p0 = (wt_L*p0_2d(i,j,k)) + (wt_R*p0_2d(i,j+1,k));
            lambda = (wt_L*lambda_2d(i,j,k)) + (wt_R*lambda_2d(i,j+1,k));

            dp = (wt_L*(p(i,j,k+1) - p(i,j,k))) + (wt_R*(p(i,j+1,k+1) - p(i,j+1,k)));
            p_ave = 0.5_rt*((wt_L*(p(i,j,k)+p(i,j,k+1))) + (wt_R*(p(i,j+1,k)+p(i,j+1,k+1))));

            I_pterm = 1.0_rt / (p0 + p_ave);
            eps = 0.5_rt * dp * I_pterm; eps2 = eps*eps;
            intp[m-1] = ((al0 - spv_ref) + lambda * I_pterm)*dp + 2.0_rt*eps*
                        lambda * eps2 * (C1_3 + eps2*(0.2_rt + eps2*(C1_7 + C1_9*eps2)));
        }
        /// Use Boole's rule to integrate the values.
        inty_dza(i,j,k) = C1_90*(7.0_rt*(intp[0]+intp[4]) + 32.0_rt*(intp[1]+intp[3]) +
                                 12.0_rt*intp[2]);
    });
}

void int_spec_vol_dp_wright_full(const Box& bxH0,
                            const Box& bxU0,
                            const Box& bxV0,
                            const Box& bxHdza,
                            Array4<const Real> const& T,
                            Array4<const Real> const& S,
                            Array4<const Real> const& p,
                            const Real spv_ref,
                            Array4<Real>       const& dza,
                            Array4<Real>       const& intp_dza,
                            Array4<Real>       const& intx_dza,
                            Array4<Real>       const& inty_dza,
                            Array4<const Real> const& bathyP,
                            Array4<const Real> const& P_surf,
                            const Real dP_neglect,
                            const int MassWghtInterp,
                            const Real SV_scale,
                            const Real pres_scale,
                            const Real temp_scale,
                            const Real saln_scale)
{
    BL_PROFILE("int_spec_vol_dp_wright_full");

    /// The first and last layers to work on, the k-range of bxH0
    const int kstart = bxH0.smallEnd(2);
    const int kend   = bxH0.bigEnd(2);

    const Box hdza_bx(IntVect(bxHdza.smallEnd(0), bxHdza.smallEnd(1), kstart),
                      IntVect(bxHdza.bigEnd(0),   bxHdza.bigEnd(1),   kend));
    const Box u_bx(IntVect(bxU0.smallEnd(0), bxU0.smallEnd(1), kstart),
                   IntVect(bxU0.bigEnd(0),   bxU0.bigEnd(1),   kend));
    const Box v_bx(IntVect(bxV0.smallEnd(0), bxV0.smallEnd(1), kstart),
                   IntVect(bxV0.bigEnd(0),   bxV0.bigEnd(1),   kend));
    const Box p_bx = Box(p);
    const Box p_3d(IntVect(p_bx.smallEnd(0), p_bx.smallEnd(1), kstart),
                   IntVect(p_bx.bigEnd(0),   p_bx.bigEnd(1),   kend));

    /// A term in the Wright EOS [R-1 ~> m3 kg-1]
    FArrayBox al0_2d_fab(p_3d, 1, The_Async_Arena());
    Array4<Real> const al0_2d = al0_2d_fab.array();
    /// A term in the Wright EOS [R L2 T-2 ~> Pa]
    FArrayBox p0_2d_fab(p_3d, 1, The_Async_Arena());
    Array4<Real> const p0_2d = p0_2d_fab.array();
    /// A term in the Wright EOS [L2 T-2 ~> m2 s-2]
    FArrayBox lambda_2d_fab(p_3d, 1, The_Async_Arena());
    Array4<Real> const lambda_2d = lambda_2d_fab.array();

    /// Scaling factor to convert al0 from MKS units [kg m-3 R-1 ~> 1]
    const Real al0_scale = SV_scale;
    /// Scaling factor to convert p0 from MKS units [R L2 T-2 Pa-1 ~> 1]
    Real p0_scale = 1.0_rt;
    if (pres_scale != 1.0_rt) {
        p0_scale = 1.0_rt / pres_scale;
    }
    /// Scaling factor to convert lambda from MKS units [L2 s2 T-2 m-2 ~> 1]
    const Real lam_scale = al0_scale * p0_scale;

    /// The partly rescaled parameters in the Wright equation of state
    EOS_Wright_full_coeffs cf;
    cf.a0 = a0; cf.b0 = b0; cf.c0 = c0;
    cf.a1s = a1; cf.a2s = a2;
    cf.b1s = b1; cf.b2s = b2; cf.b3s = b3; cf.b4s = b4; cf.b5s = b5;
    cf.c1s = c1; cf.c2s = c2; cf.c3s = c3; cf.c4s = c4; cf.c5s = c5;

    if (temp_scale != 1.0_rt) {
        cf.a1s = cf.a1s * temp_scale;
        cf.b1s = cf.b1s * temp_scale;                          cf.b2s = cf.b2s * (temp_scale*temp_scale);
        cf.b3s = cf.b3s * ((temp_scale*temp_scale)*temp_scale); cf.b5s = cf.b5s * temp_scale;
        cf.c1s = cf.c1s * temp_scale;                          cf.c2s = cf.c2s * (temp_scale*temp_scale);
        cf.c3s = cf.c3s * ((temp_scale*temp_scale)*temp_scale); cf.c5s = cf.c5s * temp_scale;
    }

    if (saln_scale != 1.0_rt) {
        cf.a2s = cf.a2s * saln_scale;
        cf.b4s = cf.b4s * saln_scale; cf.b5s = cf.b5s * saln_scale;
        cf.c4s = cf.c4s * saln_scale; cf.c5s = cf.c5s * saln_scale;
    }

    /// Indicates whether to do mass weighting. True for odd values
    const bool do_massWeight = (MassWghtInterp & 1) != 0;
    /// Indicates whether to do mass weighting the sea surface. True if the 2 bit is set
    const bool top_massWeight = (MassWghtInterp & 2) != 0;

    ///  alpha = (lambda + al0*(pressure + p0)) / (pressure + p0)
    if (intp_dza.p != nullptr) {
        ParallelFor(hdza_bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int_spec_vol_dp_wright_full_dza_intp_point(dza(i,j,k), intp_dza(i,j,k),
                                                  al0_2d(i,j,k), p0_2d(i,j,k), lambda_2d(i,j,k),
                                                  p(i,j,k), p(i,j,k+1), T(i,j,k), S(i,j,k),
                                                  spv_ref, al0_scale, p0_scale, lam_scale, cf);
        });
    } else {
        ParallelFor(hdza_bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int_spec_vol_dp_wright_full_dza_point(dza(i,j,k),
                                             al0_2d(i,j,k), p0_2d(i,j,k), lambda_2d(i,j,k),
                                             p(i,j,k), p(i,j,k+1), T(i,j,k), S(i,j,k),
                                             spv_ref, al0_scale, p0_scale, lam_scale, cf);
        });
    }

    if (intx_dza.p != nullptr) {
        if (do_massWeight && top_massWeight) {
            int_spec_vol_dp_wright_full_intx<true, true>(u_bx, p, al0_2d, p0_2d, lambda_2d, dza, intx_dza,
                                                 bathyP, P_surf, spv_ref, dP_neglect);
        } else if (do_massWeight) {
            int_spec_vol_dp_wright_full_intx<true, false>(u_bx, p, al0_2d, p0_2d, lambda_2d, dza, intx_dza,
                                                 bathyP, P_surf, spv_ref, dP_neglect);
        } else if (top_massWeight) {
            int_spec_vol_dp_wright_full_intx<false, true>(u_bx, p, al0_2d, p0_2d, lambda_2d, dza, intx_dza,
                                                 bathyP, P_surf, spv_ref, dP_neglect);
        } else {
            int_spec_vol_dp_wright_full_intx<false, false>(u_bx, p, al0_2d, p0_2d, lambda_2d, dza, intx_dza,
                                                 bathyP, P_surf, spv_ref, dP_neglect);
        }
    }

    if (inty_dza.p != nullptr) {
        if (do_massWeight && top_massWeight) {
            int_spec_vol_dp_wright_full_inty<true, true>(v_bx, p, al0_2d, p0_2d, lambda_2d, dza, inty_dza,
                                                 bathyP, P_surf, spv_ref, dP_neglect);
        } else if (do_massWeight) {
            int_spec_vol_dp_wright_full_inty<true, false>(v_bx, p, al0_2d, p0_2d, lambda_2d, dza, inty_dza,
                                                 bathyP, P_surf, spv_ref, dP_neglect);
        } else if (top_massWeight) {
            int_spec_vol_dp_wright_full_inty<false, true>(v_bx, p, al0_2d, p0_2d, lambda_2d, dza, inty_dza,
                                                 bathyP, P_surf, spv_ref, dP_neglect);
        } else {
            int_spec_vol_dp_wright_full_inty<false, false>(v_bx, p, al0_2d, p0_2d, lambda_2d, dza, inty_dza,
                                                 bathyP, P_surf, spv_ref, dP_neglect);
        }
    }
}

EOS_Wright_full_coeffs eos_wright_full_coeffs()
{
    EOS_Wright_full_coeffs cf;
    cf.a0 = a0; cf.b0 = b0; cf.c0 = c0;
    cf.a1s = a1; cf.a2s = a2;
    cf.b1s = b1; cf.b2s = b2; cf.b3s = b3; cf.b4s = b4; cf.b5s = b5;
    cf.c1s = c1; cf.c2s = c2; cf.c3s = c3; cf.c4s = c4; cf.c5s = c5;
    return cf;
}

} // namespace MOM
