// SKILLS: 0.3.3
///
/// @file mom_density_integrals.cpp
/// @brief Box-level AMReX kernels for the MOM6 integrals of density.
///
#include <AMReX.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>

#include "mom_density_integrals.hpp"
#include "mom_eos.hpp"
#include "mom_eos_wright.hpp"
#include "mom_eos_wright_full.hpp"
#include "mom_eos_wright_red.hpp"

#include <string>
#include <type_traits>

/// @brief Abort with @p msg annotated by the source file and line number.
/// @param msg Message to report before aborting.
#define AMREX_ABORT_LOC(msg) \
	amrex::Abort(std::string(msg) + " [" + __FILE__ + ":" + std::to_string(__LINE__) + "]")

using namespace amrex;
using namespace amrex::literals;

namespace MOM {

///
/// @brief Change in the pressure anomaly across each layer, and optionally its integral through
///        the thickness of the layer, at h-points, by numerical quadrature.
///
/// @tparam form        The equation of state to use
/// @tparam use_rho_ref Pass rho_ref to the equation of state for more accurate calculation of
///                     density anomalies.
/// @param bx           The h-points and layers to work on
/// @param T            Potential temperature of the layer [C ~> degC]
/// @param S            Salinity of the layer [S ~> ppt]
/// @param e            Height of interfaces [Z ~> m]
/// @param z0pres       The height at which the pressure is zero [Z ~> m]
/// @param dpa          The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param intz_dpa     The integral through the thickness of the layer of the pressure anomaly
///                     relative to the anomaly at the top of the layer [R L2 Z T-2 ~> Pa m];
///                     may be unallocated (default-constructed Array4)
/// @param EOS          Equation of state structure
/// @param dc           The parameters of the Wright equations of state
/// @param rho_ref      A mean density [R ~> kg m-3], that is subtracted out to reduce the magnitude
///                     of each of the integrals.
/// @param G_e          The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param GxRho        The product of the gravitational acceleration and reference density
///                     [R L2 Z-1 T-2 ~> Pa m-1]
///
template <int form, bool use_rho_ref>
void int_density_dz_generic_pcm_dpa(const Box& bx,
                                    Array4<const Real> const& T,
                                    Array4<const Real> const& S,
                                    Array4<const Real> const& e,
                                    Array4<const Real> const& z0pres,
                                    Array4<Real>       const& dpa,
                                    Array4<Real>       const& intz_dpa,
                                    const EOS_C& EOS,
                                    const EOS_density_coeffs& dc,
                                    const Real rho_ref,
                                    const Real G_e,
                                    const Real GxRho)
{
    if (intz_dpa.p != nullptr) {
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int_density_dz_generic_pcm_dpa_intz_point<form, use_rho_ref>(
                dpa(i,j,k), intz_dpa(i,j,k), e(i,j,k), e(i,j,k+1), T(i,j,k), S(i,j,k),
                z0pres(i,j,0), GxRho, G_e, rho_ref, EOS, dc);
        });
    } else {
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int_density_dz_generic_pcm_dpa_point<form, use_rho_ref>(
                dpa(i,j,k), e(i,j,k), e(i,j,k+1), T(i,j,k), S(i,j,k),
                z0pres(i,j,0), GxRho, G_e, rho_ref, EOS, dc);
        });
    }
}

///
/// @brief Integral in x of the difference between the pressure anomaly at the top and bottom of
///        each layer, divided by the x grid spacing, at u-points, by numerical quadrature.
///
/// @tparam form                  The equation of state to use
/// @tparam use_rho_ref           Pass rho_ref to the equation of state for more accurate
///                               calculation of density anomalies.
/// @param bx                     The u-points and layers to work on
/// @param T                      Potential temperature of the layer [C ~> degC]
/// @param S                      Salinity of the layer [S ~> ppt]
/// @param e                      Height of interfaces [Z ~> m]
/// @param z0pres                 The height at which the pressure is zero [Z ~> m]
/// @param dpa                    The change in the pressure anomaly across the layer
///                               [R L2 T-2 ~> Pa]
/// @param intx_dpa               The integral in x of the difference between the pressure anomaly
///                               at the top and bottom of the layer divided by the x grid spacing
///                               [R L2 T-2 ~> Pa]
/// @param bathyT                 The depth of the bathymetry [Z ~> m]
/// @param SSH                    The sea surface height [Z ~> m]
/// @param EOS                    Equation of state structure
/// @param dc                     The parameters of the Wright equations of state
/// @param rho_ref                A mean density [R ~> kg m-3], that is subtracted out to reduce
///                               the magnitude of each of the integrals.
/// @param G_e                    The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param GxRho                  The product of the gravitational acceleration and reference
///                               density [R L2 Z-1 T-2 ~> Pa m-1]
/// @param dz_neglect             A minuscule thickness change [Z ~> m]
/// @param do_massWeight          Indicates whether to do mass weighting near bathymetry
/// @param top_massWeight         Indicates whether to do mass weighting the sea surface
/// @param massWeightNVonlyToggle A non-dimensional toggle factor for only using mass weighting if
///                               at least one side vanished (0 or 1) [nondim]
/// @param h_nonvanished          nonvanished height [Z ~> m]
///
template <int form, bool use_rho_ref>
void int_density_dz_generic_pcm_intx(const Box& bx,
                                     Array4<const Real> const& T,
                                     Array4<const Real> const& S,
                                     Array4<const Real> const& e,
                                     Array4<const Real> const& z0pres,
                                     Array4<const Real> const& dpa,
                                     Array4<Real>       const& intx_dpa,
                                     Array4<const Real> const& bathyT,
                                     Array4<const Real> const& SSH,
                                     const EOS_C& EOS,
                                     const EOS_density_coeffs& dc,
                                     const Real rho_ref,
                                     const Real G_e,
                                     const Real GxRho,
                                     const Real dz_neglect,
                                     const bool do_massWeight,
                                     const bool top_massWeight,
                                     const Real massWeightNVonlyToggle,
                                     const Real h_nonvanished)
{
    /// A rational constant [nondim]
    const Real C1_90 = 1.0_rt/90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// A pressure-thickness below topography [Z ~> m]
        Real hWght;
        /// Pressure-thicknesses of the columns to the left and right [Z ~> m]
        Real hL, hR;
        /// The inverse of the denominator in the weights [Z-2 ~> m-2]
        Real iDenom;
        /// hWt_LA is the weighted influence of A on the left column [nondim]
        Real hWt_LL, hWt_LR;
        /// hWt_RA is the weighted influence of A on the right column [nondim]
        Real hWt_RL, hWt_RR;
        /// The linear weights of the left and right columns [nondim]
        Real wt_L, wt_R;
        /// The weights for tracers from the left and right columns [nondim]
        Real wtT_L, wtT_R;
        /// The gravitational acceleration times the integrals of density
        /// with height at the 5 sub-column locations [R L2 T-2 ~> Pa]
        Real intz[5];

        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation of
        /// T & S along the top and bottom integrals, akin to thickness weighting.
        hWght = 0.0_rt;
        if (do_massWeight)
            hWght = amrex::max(0.0_rt, -bathyT(i,j,0)-e(i+1,j,k), -bathyT(i+1,j,0)-e(i,j,k));
        if (top_massWeight)
            hWght = amrex::max(hWght, e(i+1,j,k+1)-SSH(i,j,0), e(i,j,k+1)-SSH(i+1,j,0));
        /// If both sides are nonvanished, then set it back to zero.
        if (((e(i,j,k) - e(i,j,k+1)) > h_nonvanished) && ((e(i+1,j,k) - e(i+1,j,k+1)) > h_nonvanished)) {
            hWght = massWeightNVonlyToggle * hWght;
        }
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
            /// T, S, and z are interpolated in the horizontal.  The z interpolation
            /// is linear, but for T and S it may be thickness weighted.
            wt_L = 0.25_rt*Real(5-m); wt_R = 1.0_rt-wt_L;
            wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL); wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR);
            /// Layer thicknesses along an x-line of subgrid locations [Z ~> m]
            Real const dz_x = (wt_L*(e(i,j,k) - e(i,j,k+1))) + (wt_R*(e(i+1,j,k) - e(i+1,j,k+1)));
            /// Temperatures at an array of subgrid locations [C ~> degC]
            Real const T15 = (wtT_L*T(i,j,k)) + (wtT_R*T(i+1,j,k));
            /// Salinities at an array of subgrid locations [S ~> ppt]
            Real const S15 = (wtT_L*S(i,j,k)) + (wtT_R*S(i+1,j,k));
            /// Pressures at an array of subgrid locations [R L2 T-2 ~> Pa]
            Real p15 = -GxRho * ((wt_L*(e(i,j,k)-z0pres(i,j,0))) + (wt_R*(e(i+1,j,k)-z0pres(i+1,j,0))));
            /// Densities at an array of subgrid locations [R ~> kg m-3]
            Real r15[5];
            r15[0] = calculate_density_point<form, use_rho_ref>(T15, S15, p15, rho_ref, EOS, dc);
            for (int n = 2; n <= 5; ++n) {
                p15 = p15 + GxRho*0.25_rt*dz_x;
                r15[n-1] = calculate_density_point<form, use_rho_ref>(T15, S15, p15, rho_ref, EOS, dc);
            }

            /// Use Boole's rule to estimate the pressure anomaly change.
            if constexpr (use_rho_ref) {
                intz[m-1] = (G_e*dz_x*(C1_90*( 7.0_rt*(r15[0]+r15[4]) +
                                              32.0_rt*(r15[1]+r15[3]) +
                                              12.0_rt*r15[2]) ));
            } else {
                intz[m-1] = (G_e*dz_x*(C1_90*( 7.0_rt*(r15[0]+r15[4]) +
                                              32.0_rt*(r15[1]+r15[3]) +
                                              12.0_rt*r15[2]) - rho_ref ));
            }
        }
        /// Use Boole's rule to integrate the bottom pressure anomaly values in x.
        intx_dpa(i,j,k) = C1_90*(7.0_rt*(intz[0]+intz[4]) + 32.0_rt*(intz[1]+intz[3]) +
                                 12.0_rt*intz[2]);
    });
}

///
/// @brief Integral in y of the difference between the pressure anomaly at the top and bottom of
///        each layer, divided by the y grid spacing, at v-points, by numerical quadrature.
///
/// @tparam form                  The equation of state to use
/// @tparam use_rho_ref           Pass rho_ref to the equation of state for more accurate
///                               calculation of density anomalies.
/// @param bx                     The v-points and layers to work on
/// @param T                      Potential temperature of the layer [C ~> degC]
/// @param S                      Salinity of the layer [S ~> ppt]
/// @param e                      Height of interfaces [Z ~> m]
/// @param z0pres                 The height at which the pressure is zero [Z ~> m]
/// @param dpa                    The change in the pressure anomaly across the layer
///                               [R L2 T-2 ~> Pa]
/// @param inty_dpa               The integral in y of the difference between the pressure anomaly
///                               at the top and bottom of the layer divided by the y grid spacing
///                               [R L2 T-2 ~> Pa]
/// @param bathyT                 The depth of the bathymetry [Z ~> m]
/// @param SSH                    The sea surface height [Z ~> m]
/// @param EOS                    Equation of state structure
/// @param dc                     The parameters of the Wright equations of state
/// @param rho_ref                A mean density [R ~> kg m-3], that is subtracted out to reduce
///                               the magnitude of each of the integrals.
/// @param G_e                    The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param GxRho                  The product of the gravitational acceleration and reference
///                               density [R L2 Z-1 T-2 ~> Pa m-1]
/// @param dz_neglect             A minuscule thickness change [Z ~> m]
/// @param do_massWeight          Indicates whether to do mass weighting near bathymetry
/// @param top_massWeight         Indicates whether to do mass weighting the sea surface
/// @param massWeightNVonlyToggle A non-dimensional toggle factor for only using mass weighting if
///                               at least one side vanished (0 or 1) [nondim]
/// @param h_nonvanished          nonvanished height [Z ~> m]
///
template <int form, bool use_rho_ref>
void int_density_dz_generic_pcm_inty(const Box& bx,
                                     Array4<const Real> const& T,
                                     Array4<const Real> const& S,
                                     Array4<const Real> const& e,
                                     Array4<const Real> const& z0pres,
                                     Array4<const Real> const& dpa,
                                     Array4<Real>       const& inty_dpa,
                                     Array4<const Real> const& bathyT,
                                     Array4<const Real> const& SSH,
                                     const EOS_C& EOS,
                                     const EOS_density_coeffs& dc,
                                     const Real rho_ref,
                                     const Real G_e,
                                     const Real GxRho,
                                     const Real dz_neglect,
                                     const bool do_massWeight,
                                     const bool top_massWeight,
                                     const Real massWeightNVonlyToggle,
                                     const Real h_nonvanished)
{
    /// A rational constant [nondim]
    const Real C1_90 = 1.0_rt/90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// A pressure-thickness below topography [Z ~> m]
        Real hWght;
        /// Pressure-thicknesses of the columns to the left and right [Z ~> m]
        Real hL, hR;
        /// The inverse of the denominator in the weights [Z-2 ~> m-2]
        Real iDenom;
        /// hWt_LA is the weighted influence of A on the left column [nondim]
        Real hWt_LL, hWt_LR;
        /// hWt_RA is the weighted influence of A on the right column [nondim]
        Real hWt_RL, hWt_RR;
        /// The linear weights of the left and right columns [nondim]
        Real wt_L, wt_R;
        /// The weights for tracers from the left and right columns [nondim]
        Real wtT_L, wtT_R;
        /// The gravitational acceleration times the integrals of density
        /// with height at the 5 sub-column locations [R L2 T-2 ~> Pa]
        Real intz[5];

        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation of
        /// T & S along the top and bottom integrals, akin to thickness weighting.
        hWght = 0.0_rt;
        if (do_massWeight)
            hWght = amrex::max(0.0_rt, -bathyT(i,j,0)-e(i,j+1,k), -bathyT(i,j+1,0)-e(i,j,k));
        if (top_massWeight)
            hWght = amrex::max(hWght, e(i,j+1,k+1)-SSH(i,j,0), e(i,j,k+1)-SSH(i,j+1,0));
        /// If both sides are nonvanished, then set it back to zero.
        if (((e(i,j,k) - e(i,j,k+1)) > h_nonvanished) && ((e(i,j+1,k) - e(i,j+1,k+1)) > h_nonvanished)) {
            hWght = massWeightNVonlyToggle * hWght;
        }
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
            /// T, S, and z are interpolated in the horizontal.  The z interpolation
            /// is linear, but for T and S it may be thickness weighted.
            wt_L = 0.25_rt*Real(5-m); wt_R = 1.0_rt-wt_L;
            wtT_L = (wt_L*hWt_LL) + (wt_R*hWt_RL); wtT_R = (wt_L*hWt_LR) + (wt_R*hWt_RR);
            /// Layer thicknesses along a y-line of subgrid locations [Z ~> m]
            Real const dz_y = (wt_L*(e(i,j,k) - e(i,j,k+1))) + (wt_R*(e(i,j+1,k) - e(i,j+1,k+1)));
            /// Temperatures at an array of subgrid locations [C ~> degC]
            Real const T15 = (wtT_L*T(i,j,k)) + (wtT_R*T(i,j+1,k));
            /// Salinities at an array of subgrid locations [S ~> ppt]
            Real const S15 = (wtT_L*S(i,j,k)) + (wtT_R*S(i,j+1,k));
            /// Pressures at an array of subgrid locations [R L2 T-2 ~> Pa]
            Real p15 = -GxRho * ((wt_L*(e(i,j,k)-z0pres(i,j,0))) + (wt_R*(e(i,j+1,k)-z0pres(i,j+1,0))));
            /// Densities at an array of subgrid locations [R ~> kg m-3]
            Real r15[5];
            r15[0] = calculate_density_point<form, use_rho_ref>(T15, S15, p15, rho_ref, EOS, dc);
            for (int n = 2; n <= 5; ++n) {
                p15 = p15 + GxRho*0.25_rt*dz_y;
                r15[n-1] = calculate_density_point<form, use_rho_ref>(T15, S15, p15, rho_ref, EOS, dc);
            }

            /// Use Boole's rule to estimate the pressure anomaly change.
            if constexpr (use_rho_ref) {
                intz[m-1] = (G_e*dz_y*(C1_90*( 7.0_rt*(r15[0]+r15[4]) +
                                              32.0_rt*(r15[1]+r15[3]) +
                                              12.0_rt*r15[2]) ));
            } else {
                intz[m-1] = (G_e*dz_y*(C1_90*( 7.0_rt*(r15[0]+r15[4]) +
                                              32.0_rt*(r15[1]+r15[3]) +
                                              12.0_rt*r15[2]) - rho_ref ));
            }
        }
        /// Use Boole's rule to integrate the values.
        inty_dpa(i,j,k) = C1_90*(7.0_rt*(intz[0]+intz[4]) + 32.0_rt*(intz[1]+intz[3]) +
                                 12.0_rt*intz[2]);
    });
}

void int_density_dz_generic_pcm(const Box& bxH0,
                                const Box& bxQ0,
                                const Box& bxHface,
                                Array4<const Real> const& T,
                                Array4<const Real> const& S,
                                Array4<const Real> const& e,
                                const Real rho_ref,
                                const Real rho_0,
                                const Real G_e,
                                const EOS_C& EOS,
                                Array4<Real>       const& dpa,
                                Array4<Real>       const& intz_dpa,
                                Array4<Real>       const& intx_dpa,
                                Array4<Real>       const& inty_dpa,
                                Array4<const Real> const& bathyT,
                                Array4<const Real> const& SSH,
                                const Real dz_neglect,
                                const int MassWghtInterp,
                                const bool use_inaccurate_form,
                                Array4<const Real> const& Z_0p,
                                const bool MassWghtInterpVanOnly,
                                const Real h_nv)
{
    BL_PROFILE("int_density_dz_generic_pcm");

    /// The first and last layers to work on, the k-range of bxH0
    const int kstart = bxH0.smallEnd(2);
    const int kend   = bxH0.bigEnd(2);

    const Box h_bx(IntVect(bxHface.smallEnd(0), bxQ0.smallEnd(1),   kstart),
                   IntVect(bxHface.bigEnd(0),   bxQ0.bigEnd(1) + 1, kend));
    const Box u_bx(IntVect(bxQ0.smallEnd(0), bxH0.smallEnd(1), kstart),
                   IntVect(bxQ0.bigEnd(0),   bxH0.bigEnd(1),   kend));
    const Box v_bx(IntVect(bxH0.smallEnd(0), bxQ0.smallEnd(1), kstart),
                   IntVect(bxH0.bigEnd(0),   bxQ0.bigEnd(1),   kend));
    const Box hface_2d(IntVect(bxHface.smallEnd(0), bxHface.smallEnd(1), 0),
                       IntVect(bxHface.bigEnd(0),   bxHface.bigEnd(1),   0));
    const Box e_bx = Box(e);
    const Box e_2d(IntVect(e_bx.smallEnd(0), e_bx.smallEnd(1), 0),
                   IntVect(e_bx.bigEnd(0),   e_bx.bigEnd(1),   0));

    /// The height at which the pressure is zero [Z ~> m]
    FArrayBox z0pres_fab(e_2d, 1, The_Async_Arena());
    Array4<Real> const z0pres = z0pres_fab.array();

    /// These array bounds work for the indexing convention of the input arrays, but
    /// on the computational domain defined for the output arrays.

    /// The product of the gravitational acceleration and reference density [R L2 Z-1 T-2 ~> Pa m-1]
    const Real GxRho = G_e * rho_0;
    if (Z_0p.p != nullptr) {
        z0pres_fab.copy<RunOn::Device>(FArrayBox(Z_0p), hface_2d);
    } else {
        z0pres_fab.setVal<RunOn::Device>(0.0_rt);
    }
    /// Pass rho_ref to the equation of state for more accurate calculation
    /// of density anomalies.
    bool use_rho_ref = true;
    if (use_inaccurate_form) use_rho_ref = !use_inaccurate_form;

    /// Indicates whether to do mass weighting near bathymetry. True for odd values
    const bool do_massWeight = (MassWghtInterp & 1) != 0;
    /// Indicates whether to do mass weighting the sea surface. True if the 2 bit is set
    const bool top_massWeight = (MassWghtInterp & 2) != 0;
    /// A non-dimensional toggle factor for only using mass weighting
    /// if at least one side vanished (0 or 1) [nondim]
    Real massWeightNVonlyToggle = 1.0_rt;
    if (MassWghtInterpVanOnly) massWeightNVonlyToggle = 0.0_rt;
    /// nonvanished height [Z ~> m]
    const Real h_nonvanished = h_nv;

    /// The parameters of the Wright equations of state
    EOS_density_coeffs dc;
    dc.wright      = eos_wright_coeffs();
    dc.wright_full = eos_wright_full_coeffs();
    dc.wright_red  = eos_wright_red_coeffs();

    dispatch_EOS_form("int_density_dz_generic_pcm", EOS.form_of_EOS, use_rho_ref,
                      [&](auto form_c, auto rho_ref_c)
    {
        constexpr int  form = decltype(form_c)::value;
        constexpr bool rr   = decltype(rho_ref_c)::value;

        int_density_dz_generic_pcm_dpa<form, rr>(h_bx, T, S, e, z0pres, dpa, intz_dpa,
                                                 EOS, dc, rho_ref, G_e, GxRho);

        if (intx_dpa.p != nullptr) {
            int_density_dz_generic_pcm_intx<form, rr>(u_bx, T, S, e, z0pres, dpa, intx_dpa, bathyT, SSH,
                                                      EOS, dc, rho_ref, G_e, GxRho, dz_neglect,
                                                      do_massWeight, top_massWeight,
                                                      massWeightNVonlyToggle, h_nonvanished);
        }

        if (inty_dpa.p != nullptr) {
            int_density_dz_generic_pcm_inty<form, rr>(v_bx, T, S, e, z0pres, dpa, inty_dpa, bathyT, SSH,
                                                      EOS, dc, rho_ref, G_e, GxRho, dz_neglect,
                                                      do_massWeight, top_massWeight,
                                                      massWeightNVonlyToggle, h_nonvanished);
        }
    });
}

///
/// @brief Change in the geopotential anomaly across each layer, and optionally its integral in
///        pressure through the layer, at h-points, by numerical quadrature.
///
/// @tparam form      The equation of state to use
/// @param bx         The h-points and layers to work on
/// @param T          Potential temperature of the layer [C ~> degC]
/// @param S          Salinity of the layer [S ~> ppt]
/// @param p          Interface pressures [R L2 T-2 ~> Pa]
/// @param dza        The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
/// @param intp_dza   The integral in pressure through the layer of the geopotential anomaly
///                   relative to the anomaly at the bottom of the layer [R L4 T-4 ~> Pa m2 s-2];
///                   may be unallocated (default-constructed Array4)
/// @param EOS        Equation of state structure
/// @param dc         The parameters of the Wright equations of state
/// @param alpha_ref  A mean specific volume that is subtracted out to reduce the magnitude of each
///                   of the integrals [R-1 ~> m3 kg-1]
///
template <int form>
void int_spec_vol_dp_generic_pcm_dza(const Box& bx,
                                     Array4<const Real> const& T,
                                     Array4<const Real> const& S,
                                     Array4<const Real> const& p,
                                     Array4<Real>       const& dza,
                                     Array4<Real>       const& intp_dza,
                                     const EOS_C& EOS,
                                     const EOS_density_coeffs& dc,
                                     const Real alpha_ref)
{
    if (intp_dza.p != nullptr) {
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int_spec_vol_dp_generic_pcm_dza_intp_point<form>(
                dza(i,j,k), intp_dza(i,j,k), p(i,j,k), p(i,j,k+1), T(i,j,k), S(i,j,k),
                alpha_ref, EOS, dc);
        });
    } else {
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int_spec_vol_dp_generic_pcm_dza_point<form>(
                dza(i,j,k), p(i,j,k), p(i,j,k+1), T(i,j,k), S(i,j,k), alpha_ref, EOS, dc);
        });
    }
}

///
/// @brief Integral in x of the difference between the geopotential anomaly at the top and bottom
///        of each layer, divided by the x grid spacing, at u-points, by numerical quadrature.
///
/// @tparam form                  The equation of state to use
/// @param bx                     The u-points and layers to work on
/// @param T                      Potential temperature of the layer [C ~> degC]
/// @param S                      Salinity of the layer [S ~> ppt]
/// @param p                      Interface pressures [R L2 T-2 ~> Pa]
/// @param dza                    The change in the geopotential anomaly across the layer
///                               [L2 T-2 ~> m2 s-2]
/// @param intx_dza               The integral in x of the difference between the geopotential
///                               anomaly at the top and bottom of the layer divided by the x grid
///                               spacing [L2 T-2 ~> m2 s-2]
/// @param bathyP                 The pressure at the bathymetry [R L2 T-2 ~> Pa]
/// @param P_surf                 The pressure at the ocean surface [R L2 T-2 ~> Pa]
/// @param EOS                    Equation of state structure
/// @param dc                     The parameters of the Wright equations of state
/// @param alpha_ref              A mean specific volume that is subtracted out to reduce the
///                               magnitude of each of the integrals [R-1 ~> m3 kg-1]
/// @param dP_neglect             A minuscule pressure change with the same units as p_t
///                               [R L2 T-2 ~> Pa]
/// @param do_massWeight          Indicates whether to do mass weighting.
/// @param top_massWeight         Indicates whether to do mass weighting the sea surface
/// @param massWeightNVonlyToggle A non-dimensional toggle factor for only using mass weighting if
///                               at least one side vanished (0 or 1) [nondim]
/// @param p_nonvanished          nonvanished pressure [R L2 T-2 ~> Pa]
///
template <int form>
void int_spec_vol_dp_generic_pcm_intx(const Box& bx,
                                      Array4<const Real> const& T,
                                      Array4<const Real> const& S,
                                      Array4<const Real> const& p,
                                      Array4<const Real> const& dza,
                                      Array4<Real>       const& intx_dza,
                                      Array4<const Real> const& bathyP,
                                      Array4<const Real> const& P_surf,
                                      const EOS_C& EOS,
                                      const EOS_density_coeffs& dc,
                                      const Real alpha_ref,
                                      const Real dP_neglect,
                                      const bool do_massWeight,
                                      const bool top_massWeight,
                                      const Real massWeightNVonlyToggle,
                                      const Real p_nonvanished)
{
    /// A rational constant [nondim]
    const Real C1_90 = 1.0_rt/90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// A pressure-thickness below topography [R L2 T-2 ~> Pa]
        Real hWght;
        /// Pressure-thicknesses of the columns to the left and right [R L2 T-2 ~> Pa]
        Real hL, hR;
        /// The inverse of the denominator in the weights [T4 R-2 L-4 ~> Pa-2]
        Real iDenom;
        /// hWt_LA is the weighted influence of A on the left column [nondim]
        Real hWt_LL, hWt_LR;
        /// hWt_RA is the weighted influence of A on the right column [nondim]
        Real hWt_RL, hWt_RR;
        /// The linear weights of the left and right columns [nondim]
        Real wt_L, wt_R;
        /// The weights for tracers from the left and right columns [nondim]
        Real wtT_L, wtT_R;
        /// The integrals of specific volume with pressure at the
        /// 5 sub-column locations [L2 T-2 ~> m2 s-2]
        Real intp[5];

        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation of
        /// T & S along the top and bottom integrals, akin to thickness weighting.
        hWght = 0.0_rt;
        if (do_massWeight) {
            hWght = amrex::max(0.0_rt, p(i+1,j,k)-bathyP(i,j,0), p(i,j,k)-bathyP(i+1,j,0));
        }
        if (top_massWeight)
            hWght = amrex::max(hWght, P_surf(i,j,0)-p(i+1,j,k+1), P_surf(i+1,j,0)-p(i,j,k+1));
        /// If both sides are nonvanished, then set it back to zero.
        if (((p(i,j,k+1) - p(i,j,k)) > p_nonvanished) && ((p(i+1,j,k+1) - p(i+1,j,k)) > p_nonvanished)) {
            hWght = massWeightNVonlyToggle * hWght;
        }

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
            /// Pressures at an array of subgrid locations [R L2 T-2 ~> Pa]
            Real p15 = (wt_L*p(i,j,k+1)) + (wt_R*p(i+1,j,k+1));
            /// The pressure change through a layer along an x-line of subgrid locations [Z ~> m]
            Real const dp_x = (wt_L*(p(i,j,k+1) - p(i,j,k))) + (wt_R*(p(i+1,j,k+1) - p(i+1,j,k)));
            /// Temperatures at an array of subgrid locations [C ~> degC]
            Real const T15 = (wtT_L*T(i,j,k)) + (wtT_R*T(i+1,j,k));
            /// Salinities at an array of subgrid locations [S ~> ppt]
            Real const S15 = (wtT_L*S(i,j,k)) + (wtT_R*S(i+1,j,k));
            /// Specific volumes at an array of subgrid locations [R ~> kg m-3]
            Real a15[5];
            a15[0] = calculate_spec_vol_point<form>(T15, S15, p15, alpha_ref, EOS, dc);
            for (int n = 2; n <= 5; ++n) {
                p15 = p15 - 0.25_rt*dp_x;
                a15[n-1] = calculate_spec_vol_point<form>(T15, S15, p15, alpha_ref, EOS, dc);
            }

            /// Use Boole's rule to estimate the interface height anomaly change.
            intp[m-1] = (dp_x*( C1_90*(7.0_rt*(a15[0]+a15[4]) + 32.0_rt*(a15[1]+a15[3]) +
                                      12.0_rt*a15[2]) ));
        }
        /// Use Boole's rule to integrate the interface height anomaly values in x.
        intx_dza(i,j,k) = C1_90*(7.0_rt*(intp[0]+intp[4]) + 32.0_rt*(intp[1]+intp[3]) +
                                 12.0_rt*intp[2]);
    });
}

///
/// @brief Integral in y of the difference between the geopotential anomaly at the top and bottom
///        of each layer, divided by the y grid spacing, at v-points, by numerical quadrature.
///
/// @tparam form                  The equation of state to use
/// @param bx                     The v-points and layers to work on
/// @param T                      Potential temperature of the layer [C ~> degC]
/// @param S                      Salinity of the layer [S ~> ppt]
/// @param p                      Interface pressures [R L2 T-2 ~> Pa]
/// @param dza                    The change in the geopotential anomaly across the layer
///                               [L2 T-2 ~> m2 s-2]
/// @param inty_dza               The integral in y of the difference between the geopotential
///                               anomaly at the top and bottom of the layer divided by the y grid
///                               spacing [L2 T-2 ~> m2 s-2]
/// @param bathyP                 The pressure at the bathymetry [R L2 T-2 ~> Pa]
/// @param P_surf                 The pressure at the ocean surface [R L2 T-2 ~> Pa]
/// @param EOS                    Equation of state structure
/// @param dc                     The parameters of the Wright equations of state
/// @param alpha_ref              A mean specific volume that is subtracted out to reduce the
///                               magnitude of each of the integrals [R-1 ~> m3 kg-1]
/// @param dP_neglect             A minuscule pressure change with the same units as p_t
///                               [R L2 T-2 ~> Pa]
/// @param do_massWeight          Indicates whether to do mass weighting.
/// @param top_massWeight         Indicates whether to do mass weighting the sea surface
/// @param massWeightNVonlyToggle A non-dimensional toggle factor for only using mass weighting if
///                               at least one side vanished (0 or 1) [nondim]
/// @param p_nonvanished          nonvanished pressure [R L2 T-2 ~> Pa]
///
template <int form>
void int_spec_vol_dp_generic_pcm_inty(const Box& bx,
                                      Array4<const Real> const& T,
                                      Array4<const Real> const& S,
                                      Array4<const Real> const& p,
                                      Array4<const Real> const& dza,
                                      Array4<Real>       const& inty_dza,
                                      Array4<const Real> const& bathyP,
                                      Array4<const Real> const& P_surf,
                                      const EOS_C& EOS,
                                      const EOS_density_coeffs& dc,
                                      const Real alpha_ref,
                                      const Real dP_neglect,
                                      const bool do_massWeight,
                                      const bool top_massWeight,
                                      const Real massWeightNVonlyToggle,
                                      const Real p_nonvanished)
{
    /// A rational constant [nondim]
    const Real C1_90 = 1.0_rt/90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// A pressure-thickness below topography [R L2 T-2 ~> Pa]
        Real hWght;
        /// Pressure-thicknesses of the columns to the left and right [R L2 T-2 ~> Pa]
        Real hL, hR;
        /// The inverse of the denominator in the weights [T4 R-2 L-4 ~> Pa-2]
        Real iDenom;
        /// hWt_LA is the weighted influence of A on the left column [nondim]
        Real hWt_LL, hWt_LR;
        /// hWt_RA is the weighted influence of A on the right column [nondim]
        Real hWt_RL, hWt_RR;
        /// The linear weights of the left and right columns [nondim]
        Real wt_L, wt_R;
        /// The weights for tracers from the left and right columns [nondim]
        Real wtT_L, wtT_R;
        /// The integrals of specific volume with pressure at the
        /// 5 sub-column locations [L2 T-2 ~> m2 s-2]
        Real intp[5];

        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation of
        /// T & S along the top and bottom integrals, akin to thickness weighting.
        hWght = 0.0_rt;
        if (do_massWeight) {
            hWght = amrex::max(0.0_rt, p(i,j+1,k)-bathyP(i,j,0), p(i,j,k)-bathyP(i,j+1,0));
        }
        if (top_massWeight)
            hWght = amrex::max(hWght, P_surf(i,j,0)-p(i,j+1,k+1), P_surf(i,j+1,0)-p(i,j,k+1));
        /// If both sides are nonvanished, then set it back to zero.
        if (((p(i,j,k+1) - p(i,j,k)) > p_nonvanished) && ((p(i,j+1,k+1) - p(i,j+1,k)) > p_nonvanished)) {
            hWght = massWeightNVonlyToggle * hWght;
        }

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
            /// Pressures at an array of subgrid locations [R L2 T-2 ~> Pa]
            Real p15 = (wt_L*p(i,j,k+1)) + (wt_R*p(i,j+1,k+1));
            /// The pressure change through a layer along a y-line of subgrid locations [Z ~> m]
            Real const dp_y = (wt_L*(p(i,j,k+1) - p(i,j,k))) + (wt_R*(p(i,j+1,k+1) - p(i,j+1,k)));
            /// Temperatures at an array of subgrid locations [C ~> degC]
            Real const T15 = (wtT_L*T(i,j,k)) + (wtT_R*T(i,j+1,k));
            /// Salinities at an array of subgrid locations [S ~> ppt]
            Real const S15 = (wtT_L*S(i,j,k)) + (wtT_R*S(i,j+1,k));
            /// Specific volumes at an array of subgrid locations [R ~> kg m-3]
            Real a15[5];
            a15[0] = calculate_spec_vol_point<form>(T15, S15, p15, alpha_ref, EOS, dc);
            for (int n = 2; n <= 5; ++n) {
                p15 = p15 - 0.25_rt*dp_y;
                a15[n-1] = calculate_spec_vol_point<form>(T15, S15, p15, alpha_ref, EOS, dc);
            }

            /// Use Boole's rule to estimate the interface height anomaly change.
            intp[m-1] = (dp_y*( C1_90*(7.0_rt*(a15[0]+a15[4]) + 32.0_rt*(a15[1]+a15[3]) +
                                      12.0_rt*a15[2]) ));
        }
        /// Use Boole's rule to integrate the interface height anomaly values in y.
        inty_dza(i,j,k) = C1_90*(7.0_rt*(intp[0]+intp[4]) + 32.0_rt*(intp[1]+intp[3]) +
                                 12.0_rt*intp[2]);
    });
}

void int_spec_vol_dp_generic_pcm(const Box& bxH0,
                                 const Box& bxQ0,
                                 const Box& bxHdza,
                                 Array4<const Real> const& T,
                                 Array4<const Real> const& S,
                                 Array4<const Real> const& p,
                                 const Real alpha_ref,
                                 const EOS_C& EOS,
                                 Array4<Real>       const& dza,
                                 Array4<Real>       const& intp_dza,
                                 Array4<Real>       const& intx_dza,
                                 Array4<Real>       const& inty_dza,
                                 Array4<const Real> const& bathyP,
                                 Array4<const Real> const& P_surf,
                                 const Real dP_neglect,
                                 const int MassWghtInterp,
                                 const bool MassWghtInterpVanOnly,
                                 const Real p_nv)
{
    BL_PROFILE("int_spec_vol_dp_generic_pcm");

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
    /// A non-dimensional toggle factor for only using mass weighting
    /// if at least one side vanished (0 or 1) [nondim]
    Real massWeightNVonlyToggle = 1.0_rt;
    if (MassWghtInterpVanOnly) massWeightNVonlyToggle = 0.0_rt;
    /// nonvanished pressure [R L2 T-2 ~> Pa]
    const Real p_nonvanished = p_nv;

    /// The parameters of the Wright equations of state
    EOS_density_coeffs dc;
    dc.wright      = eos_wright_coeffs();
    dc.wright_full = eos_wright_full_coeffs();
    dc.wright_red  = eos_wright_red_coeffs();

    dispatch_EOS_form("int_spec_vol_dp_generic_pcm", EOS.form_of_EOS, true,
                      [&](auto form_c, auto)
    {
        constexpr int form = decltype(form_c)::value;

        int_spec_vol_dp_generic_pcm_dza<form>(hdza_bx, T, S, p, dza, intp_dza, EOS, dc, alpha_ref);

        if (intx_dza.p != nullptr) {
            int_spec_vol_dp_generic_pcm_intx<form>(u_bx, T, S, p, dza, intx_dza, bathyP, P_surf,
                                                   EOS, dc, alpha_ref, dP_neglect,
                                                   do_massWeight, top_massWeight,
                                                   massWeightNVonlyToggle, p_nonvanished);
        }

        if (inty_dza.p != nullptr) {
            int_spec_vol_dp_generic_pcm_inty<form>(v_bx, T, S, p, dza, inty_dza, bathyP, P_surf,
                                                   EOS, dc, alpha_ref, dP_neglect,
                                                   do_massWeight, top_massWeight,
                                                   massWeightNVonlyToggle, p_nonvanished);
        }
    });
}

///
/// @brief Change in the pressure anomaly across each layer, and optionally its vertical integral,
///        at h-points for a PLM reconstruction.
///
/// @tparam form        The equation of state to use
/// @tparam use_rho_ref If true, subtract rho_ref inside the EOS call; otherwise subtract it after
///                     computing the in-situ density
/// @param bx           The h-points and layers to work on
/// @param T_t          Potential temperature at the top of the layer [C ~> degC]
/// @param T_b          Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t          Salinity at the top of the layer [S ~> ppt]
/// @param S_b          Salinity at the bottom of the layer [S ~> ppt]
/// @param e            Height of interfaces between layers [Z ~> m]
/// @param z0pres       The height at which the pressure is 0 [Z ~> m]
/// @param dpa          The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param intz_dpa     The vertical integral through the layer of the pressure anomaly relative to
///                     the anomaly at the top of the layer [R L2 T-2 Z ~> Pa m]; may be
///                     unallocated (default-constructed Array4)
/// @param EOS          Equation of state structure
/// @param dc           The parameters of the Wright equations of state
/// @param GxRho        The gravitational acceleration times a mean density used to convert heights
///                     to pressures [R L2 T-2 Z-1 ~> Pa m-1]
/// @param G_e          The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param rho_ref      A mean density [R ~> kg m-3] subtracted out to reduce the magnitude of each
///                     of the integrals
///
template <int form, bool use_rho_ref>
void generic_plm_update_dpa_launch(const Box& bx,
                                   Array4<const Real> const& T_t,
                                   Array4<const Real> const& T_b,
                                   Array4<const Real> const& S_t,
                                   Array4<const Real> const& S_b,
                                   Array4<const Real> const& e,
                                   Array4<const Real> const& z0pres,
                                   Array4<Real>       const& dpa,
                                   Array4<Real>       const& intz_dpa,
                                   const EOS_C& EOS,
                                   const EOS_density_coeffs& dc,
                                   const Real GxRho,
                                   const Real G_e,
                                   const Real rho_ref)
{
    if (intz_dpa.p != nullptr) {
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            generic_plm_update_dpa_intz_point<form, use_rho_ref>(
                dpa(i,j,k), intz_dpa(i,j,k), e(i,j,k), e(i,j,k+1), z0pres(i,j,0),
                T_t(i,j,k), T_b(i,j,k), S_t(i,j,k), S_b(i,j,k), GxRho, G_e, rho_ref, EOS, dc);
        });
    } else {
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            generic_plm_update_dpa_point<form, use_rho_ref>(
                dpa(i,j,k), e(i,j,k), e(i,j,k+1), z0pres(i,j,0),
                T_t(i,j,k), T_b(i,j,k), S_t(i,j,k), S_b(i,j,k), GxRho, G_e, rho_ref, EOS, dc);
        });
    }
}

void generic_plm_update_dpa(const Box& bxHface,
                            Array4<const Real> const& T_t,
                            Array4<const Real> const& T_b,
                            Array4<const Real> const& S_t,
                            Array4<const Real> const& S_b,
                            Array4<const Real> const& e,
                            Array4<const Real> const& z0pres,
                            Array4<Real>       const& dpa,
                            Array4<Real>       const& intz_dpa,
                            const Real GxRho,
                            const Real G_e,
                            const bool use_rho_ref,
                            const bool use_stanley_eos,
                            const Real rho_ref,
                            const EOS_C& EOS)
{
    BL_PROFILE("generic_plm_update_dpa");

    if (use_stanley_eos) {
        AMREX_ABORT_LOC("generic_plm_update_dpa: Stanley EOS not yet implemented");
    }

    /// The parameters of the Wright equations of state
    EOS_density_coeffs dc;
    dc.wright      = eos_wright_coeffs();
    dc.wright_full = eos_wright_full_coeffs();
    dc.wright_red  = eos_wright_red_coeffs();

    dispatch_EOS_form("generic_plm_update_dpa", EOS.form_of_EOS, use_rho_ref,
                      [&](auto form_c, auto rho_ref_c)
    {
        constexpr int  form = decltype(form_c)::value;
        constexpr bool rr   = decltype(rho_ref_c)::value;

        generic_plm_update_dpa_launch<form, rr>(bxHface, T_t, T_b, S_t, S_b, e, z0pres, dpa, intz_dpa,
                                                EOS, dc, GxRho, G_e, rho_ref);
    });
}

///
/// @brief Integral in x of the pressure anomaly difference at each u-point and layer for a PLM
///        reconstruction, by 5-point Boole's-rule quadrature.
///
/// @tparam form                  The equation of state to use
/// @tparam use_rho_ref           If true, subtract rho_ref inside the EOS call; otherwise subtract
///                               it after computing the in-situ density
/// @param bx                     The u-points and layers to work on
/// @param T_t                    Potential temperature at the top of the layer [C ~> degC]
/// @param T_b                    Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t                    Salinity at the top of the layer [S ~> ppt]
/// @param S_b                    Salinity at the bottom of the layer [S ~> ppt]
/// @param e                      Height of interfaces between layers [Z ~> m]
/// @param bathyT                 The depth of the bathymetry [Z ~> m]
/// @param z0pres                 The height at which the pressure is 0 [Z ~> m]
/// @param dpa                    The vertically-integrated pressure anomaly at the tracer points,
///                               used as the horizontal end points [R L2 T-2 ~> Pa]
/// @param intx_dpa               The integral in x of the difference between the pressure anomaly
///                               at the top and bottom of the layer divided by the x grid spacing
///                               [R L2 T-2 ~> Pa]
/// @param EOS                    Equation of state structure
/// @param dc                     The parameters of the Wright equations of state
/// @param GxRho                  The gravitational acceleration times a mean density used to
///                               convert heights to pressures [R L2 T-2 Z-1 ~> Pa m-1]
/// @param G_e                    The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param dz_subroundoff         A negligible height difference used to avoid division by zero in
///                               the mass weighting [Z ~> m]
/// @param massWeightToggle       1 to enable bottom mass weighting of the T and S edge values near
///                               topography, 0 to disable it
/// @param TopWeightToggle        1 to enable top mass weighting of the T and S edge values, 0 to
///                               disable it
/// @param massWeightNVonlyToggle 0 to restrict mass weighting to vanished layers only, 1 to allow
///                               it everywhere
/// @param h_nonvanished          The layer thickness above which a layer is considered
///                               non-vanished [Z ~> m]
/// @param rho_ref                A mean density [R ~> kg m-3] subtracted out to reduce the
///                               magnitude of each of the integrals
///
template <int form, bool use_rho_ref>
void generic_plm_update_intx_dpa_launch(const Box& bx,
                                             Array4<const Real> const& T_t,
                                             Array4<const Real> const& T_b,
                                             Array4<const Real> const& S_t,
                                             Array4<const Real> const& S_b,
                                             Array4<const Real> const& e,
                                             Array4<const Real> const& bathyT,
                                             Array4<const Real> const& z0pres,
                                             Array4<const Real> const& dpa,
                                             Array4<Real>       const& intx_dpa,
                                             const EOS_C& EOS,
                                             const EOS_density_coeffs& dc,
                                             const Real GxRho,
                                             const Real G_e,
                                             const Real dz_subroundoff,
                                             const Real massWeightToggle,
                                             const Real TopWeightToggle,
                                             const Real massWeightNVonlyToggle,
                                             const Real h_nonvanished,
                                             const Real rho_ref)
{
    /// Top weights [nondim]
    const amrex::GpuArray<Real, 5> wt_t = {1.0_rt, 0.75_rt, 0.5_rt, 0.25_rt, 0.0_rt};
    /// Bottom weights [nondim]
    const amrex::GpuArray<Real, 5> wt_b = {0.0_rt, 0.25_rt, 0.5_rt, 0.75_rt, 1.0_rt};
    /// A rational constant [nondim]
    const Real C1_90 = 1.0_rt/90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// A topographically limited thickness weight [Z ~> m]
        Real hWght;
        /// An ice draft limited thickness weight [Z ~> m]
        Real hWghtTop;
        /// The denominator of the thickness weight expressions [Z-2 ~> m-2]
        Real iDenom;
        /// Thicknesses to the left and right [Z ~> m]
        Real hL, hR;
        /// Temperatures at the velocity cell corners [C ~> degC]
        Real Ttl, Tbl, Ttr, Tbr;
        /// Salinities at the velocity cell corners [S ~> ppt]
        Real Stl, Sbl, Str, Sbr;
        /// Left and right weights [nondim]
        Real w_left, w_right;
        /// The gravitational acceleration times the integrals of density
        /// with height at the 5 sub-column locations [R L2 T-2 ~> Pa]
        Real intz[5];

        /// Corner values of T and S
        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation
        /// of T,S along the top and bottom integrals, almost like thickness
        /// weighting.
        /// Note: To work in terrain following coordinates we could offset
        /// this distance by the layer thickness to replicate other models.
        hWght = massWeightToggle *
                amrex::max(0.0_rt, -bathyT(i,j,0)-e(i+1,j,k), -bathyT(i+1,j,0)-e(i,j,k));
        /// CY: The below code just uses top interface, which may be bad in high res open ocean
        /// We want something like if (pa(i+1,k+1)<pa(i,1)) or (pa(i+1,1) <pa(i,k+1)) then...
        /// but pressures are not passed through to this submodule, and tv just has surface press.
        hWghtTop = TopWeightToggle *
                   amrex::max(0.0_rt, e(i+1,j,k+1)-e(i,j,0), e(i,j,k+1)-e(i+1,j,0));
        /// Set it to be max of the bottom and top hWghts:
        hWght = amrex::max(hWght, hWghtTop);
        /// If both sides are nonvanished, then set it back to zero.
        if (((e(i,j,k) - e(i,j,k+1)) > h_nonvanished) && ((e(i+1,j,k) - e(i+1,j,k+1)) > h_nonvanished)) {
            hWght = massWeightNVonlyToggle * hWght;
        }
        if (hWght > 0.0_rt) {
            hL = (e(i,j,k) - e(i,j,k+1)) + dz_subroundoff;
            hR = (e(i+1,j,k) - e(i+1,j,k+1)) + dz_subroundoff;
            hWght = hWght * ( ((hL-hR)/(hL+hR)) * ((hL-hR)/(hL+hR)) );
            iDenom = 1.0_rt/( hWght*(hR + hL) + hL*hR );
            Ttl = ( (hWght*hR)*T_t(i+1,j,k) + (hWght*hL + hR*hL)*T_t(i,j,k) ) * iDenom;
            Ttr = ( (hWght*hL)*T_t(i,j,k) + (hWght*hR + hR*hL)*T_t(i+1,j,k) ) * iDenom;
            Tbl = ( (hWght*hR)*T_b(i+1,j,k) + (hWght*hL + hR*hL)*T_b(i,j,k) ) * iDenom;
            Tbr = ( (hWght*hL)*T_b(i,j,k) + (hWght*hR + hR*hL)*T_b(i+1,j,k) ) * iDenom;
            Stl = ( (hWght*hR)*S_t(i+1,j,k) + (hWght*hL + hR*hL)*S_t(i,j,k) ) * iDenom;
            Str = ( (hWght*hL)*S_t(i,j,k) + (hWght*hR + hR*hL)*S_t(i+1,j,k) ) * iDenom;
            Sbl = ( (hWght*hR)*S_b(i+1,j,k) + (hWght*hL + hR*hL)*S_b(i,j,k) ) * iDenom;
            Sbr = ( (hWght*hL)*S_b(i,j,k) + (hWght*hR + hR*hL)*S_b(i+1,j,k) ) * iDenom;
        } else {
            Ttl = T_t(i,j,k); Tbl = T_b(i,j,k); Ttr = T_t(i+1,j,k); Tbr = T_b(i+1,j,k);
            Stl = S_t(i,j,k); Sbl = S_b(i,j,k); Str = S_t(i+1,j,k); Sbr = S_b(i+1,j,k);
        }

        intz[0] = dpa(i,j,k); intz[4] = dpa(i+1,j,k);
        for (int m = 2; m <= 4; ++m) {
            w_left = wt_t[m-1]; w_right = wt_b[m-1];
            /// Layer thicknesses along an x-line of subgrid locations [Z ~> m]
            Real const dz_x = (w_left*(e(i,j,k) - e(i,j,k+1))) + (w_right*(e(i+1,j,k) - e(i+1,j,k+1)));

            /// Temperatures at an array of subgrid locations [C ~> degC]
            Real T15[5];
            /// Salinities at an array of subgrid locations [S ~> ppt]
            Real S15[5];
            /// Pressures at an array of subgrid locations [R L2 T-2 ~> Pa]
            Real p15[5];
            /// Densities at an array of subgrid locations [R ~> kg m-3]
            Real r15[5];

            /// Salinity and temperature points are linearly interpolated in
            /// the horizontal. The subscript (1) refers to the top value in
            /// the vertical profile while subscript (5) refers to the bottom
            /// value in the vertical profile.
            T15[0] = (w_left*Ttl) + (w_right*Ttr);
            T15[4] = (w_left*Tbl) + (w_right*Tbr);

            S15[0] = (w_left*Stl) + (w_right*Str);
            S15[4] = (w_left*Sbl) + (w_right*Sbr);

            p15[0] = -GxRho * ((w_left*(e(i,j,k)-z0pres(i,j,0))) + (w_right*(e(i+1,j,k)-z0pres(i+1,j,0))));

            /// Pressure
            for (int n = 2; n <= 5; ++n) {
                p15[n-1] = p15[n-2] + GxRho*0.25_rt*dz_x;
            }

            /// Salinity and temperature (linear interpolation in the vertical)
            for (int n = 2; n <= 4; ++n) {
                S15[n-1] = wt_t[n-1] * S15[0] + wt_b[n-1] * S15[4];
                T15[n-1] = wt_t[n-1] * T15[0] + wt_b[n-1] * T15[4];
            }

            for (int n = 0; n < 5; ++n) {
                r15[n] = calculate_density_point<form, use_rho_ref>(T15[n], S15[n], p15[n], rho_ref, EOS, dc);
            }

            /// Use Boole's rule to estimate the pressure anomaly change.
            if constexpr (use_rho_ref) {
                intz[m-1] = (G_e*dz_x*( C1_90*(7.0_rt*(r15[0]+r15[4]) +
                                   32.0_rt*(r15[1]+r15[3]) +
                                   12.0_rt*r15[2]) ));
            } else {
                intz[m-1] = (G_e*dz_x*( C1_90*(7.0_rt*(r15[0]+r15[4]) +
                                   32.0_rt*(r15[1]+r15[3]) +
                                   12.0_rt*r15[2]) - rho_ref ));
            }
        }
        /// Use Boole's rule to integrate the bottom pressure anomaly values in x.
        intx_dpa(i,j,k) = C1_90*(7.0_rt*(intz[0]+intz[4]) + 32.0_rt*(intz[1]+intz[3]) +
                                 12.0_rt*intz[2]);
    });
}

void generic_plm_update_intx_dpa(const Box& bxU0,
                                 Array4<const Real> const& T_t,
                                 Array4<const Real> const& T_b,
                                 Array4<const Real> const& S_t,
                                 Array4<const Real> const& S_b,
                                 Array4<const Real> const& e,
                                 Array4<const Real> const& bathyT,
                                 Array4<const Real> const& z0pres,
                                 Array4<const Real> const& dpa,
                                 Array4<Real>       const& intx_dpa,
                                 const Real GxRho,
                                 const Real G_e,
                                 const Real dz_subroundoff,
                                 const Real massWeightToggle,
                                 const Real TopWeightToggle,
                                 const Real massWeightNVonlyToggle,
                                 const Real h_nonvanished,
                                 const bool use_rho_ref,
                                 const bool use_stanley_eos,
                                 const Real rho_ref,
                                 const EOS_C& EOS)
{
    BL_PROFILE("generic_plm_update_intx_dpa");

    if (use_stanley_eos) {
        AMREX_ABORT_LOC("generic_plm_update_intx_dpa: Stanley EOS not yet implemented");
    }

    /// The parameters of the Wright equations of state
    EOS_density_coeffs dc;
    dc.wright      = eos_wright_coeffs();
    dc.wright_full = eos_wright_full_coeffs();
    dc.wright_red  = eos_wright_red_coeffs();

    dispatch_EOS_form("generic_plm_update_intx_dpa", EOS.form_of_EOS, use_rho_ref,
                      [&](auto form_c, auto rho_ref_c)
    {
        constexpr int  form = decltype(form_c)::value;
        constexpr bool rr   = decltype(rho_ref_c)::value;

        generic_plm_update_intx_dpa_launch<form, rr>(bxU0, T_t, T_b, S_t, S_b, e, bathyT, z0pres, dpa, intx_dpa,
            EOS, dc, GxRho, G_e, dz_subroundoff, massWeightToggle, TopWeightToggle,
            massWeightNVonlyToggle, h_nonvanished, rho_ref);
    });
}

///
/// @brief Integral in y of the pressure anomaly difference at each v-point and layer for a PLM
///        reconstruction, by 5-point Boole's-rule quadrature.
///
/// @tparam form                  The equation of state to use
/// @tparam use_rho_ref           If true, subtract rho_ref inside the EOS call; otherwise subtract
///                               it after computing the in-situ density
/// @param bx                     The v-points and layers to work on
/// @param T_t                    Potential temperature at the top of the layer [C ~> degC]
/// @param T_b                    Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t                    Salinity at the top of the layer [S ~> ppt]
/// @param S_b                    Salinity at the bottom of the layer [S ~> ppt]
/// @param e                      Height of interfaces between layers [Z ~> m]
/// @param bathyT                 The depth of the bathymetry [Z ~> m]
/// @param z0pres                 The height at which the pressure is 0 [Z ~> m]
/// @param dpa                    The vertically-integrated pressure anomaly at the tracer points,
///                               used as the horizontal end points [R L2 T-2 ~> Pa]
/// @param inty_dpa               The integral in y of the difference between the pressure anomaly
///                               at the top and bottom of the layer divided by the y grid spacing
///                               [R L2 T-2 ~> Pa]
/// @param EOS                    Equation of state structure
/// @param dc                     The parameters of the Wright equations of state
/// @param GxRho                  The gravitational acceleration times a mean density used to
///                               convert heights to pressures [R L2 T-2 Z-1 ~> Pa m-1]
/// @param G_e                    The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param dz_subroundoff         A negligible height difference used to avoid division by zero in
///                               the mass weighting [Z ~> m]
/// @param massWeightToggle       1 to enable bottom mass weighting of the T and S edge values near
///                               topography, 0 to disable it
/// @param TopWeightToggle        1 to enable top mass weighting of the T and S edge values, 0 to
///                               disable it
/// @param massWeightNVonlyToggle 0 to restrict mass weighting to vanished layers only, 1 to allow
///                               it everywhere
/// @param h_nonvanished          The layer thickness above which a layer is considered
///                               non-vanished [Z ~> m]
/// @param rho_ref                A mean density [R ~> kg m-3] subtracted out to reduce the
///                               magnitude of each of the integrals
///
template <int form, bool use_rho_ref>
void generic_plm_update_inty_dpa_launch(const Box& bx,
                                             Array4<const Real> const& T_t,
                                             Array4<const Real> const& T_b,
                                             Array4<const Real> const& S_t,
                                             Array4<const Real> const& S_b,
                                             Array4<const Real> const& e,
                                             Array4<const Real> const& bathyT,
                                             Array4<const Real> const& z0pres,
                                             Array4<const Real> const& dpa,
                                             Array4<Real>       const& inty_dpa,
                                             const EOS_C& EOS,
                                             const EOS_density_coeffs& dc,
                                             const Real GxRho,
                                             const Real G_e,
                                             const Real dz_subroundoff,
                                             const Real massWeightToggle,
                                             const Real TopWeightToggle,
                                             const Real massWeightNVonlyToggle,
                                             const Real h_nonvanished,
                                             const Real rho_ref)
{
    /// Top weights [nondim]
    const amrex::GpuArray<Real, 5> wt_t = {1.0_rt, 0.75_rt, 0.5_rt, 0.25_rt, 0.0_rt};
    /// Bottom weights [nondim]
    const amrex::GpuArray<Real, 5> wt_b = {0.0_rt, 0.25_rt, 0.5_rt, 0.75_rt, 1.0_rt};
    /// A rational constant [nondim]
    const Real C1_90 = 1.0_rt/90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// A topographically limited thickness weight [Z ~> m]
        Real hWght;
        /// An ice draft limited thickness weight [Z ~> m]
        Real hWghtTop;
        /// The denominator of the thickness weight expressions [Z-2 ~> m-2]
        Real iDenom;
        /// Thicknesses to the left and right [Z ~> m]
        Real hL, hR;
        /// Temperatures at the velocity cell corners [C ~> degC]
        Real Ttl, Tbl, Ttr, Tbr;
        /// Salinities at the velocity cell corners [S ~> ppt]
        Real Stl, Sbl, Str, Sbr;
        /// Left and right weights [nondim]
        Real w_left, w_right;
        /// The gravitational acceleration times the integrals of density
        /// with height at the 5 sub-column locations [R L2 T-2 ~> Pa]
        Real intz[5];

        /// Corner values of T and S
        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation
        /// of T,S along the top and bottom integrals, almost like thickness
        /// weighting.
        /// Note: To work in terrain following coordinates we could offset
        /// this distance by the layer thickness to replicate other models.
        hWght = massWeightToggle *
                amrex::max(0.0_rt, -bathyT(i,j,0)-e(i,j+1,k), -bathyT(i,j+1,0)-e(i,j,k));
        /// CY: The below code just uses top interface, which may be bad in high res open ocean
        /// We want something like if (pa(j+1,k+1)<pa(j,1)) or (pa(j+1,1) <pa(i,j,k+1)) then...
        /// but pressures are not passed through to this submodule, and tv just has surface press.
        hWghtTop = TopWeightToggle *
                   amrex::max(0.0_rt, e(i,j+1,k+1)-e(i,j,0), e(i,j,k+1)-e(i,j+1,0));
        /// Set it to be max of the bottom and top hWghts:
        hWght = amrex::max(hWght, hWghtTop);
        /// If both sides are nonvanished, then set it back to zero.
        if (((e(i,j,k) - e(i,j,k+1)) > h_nonvanished) && ((e(i,j+1,k) - e(i,j+1,k+1)) > h_nonvanished)) {
            hWght = massWeightNVonlyToggle * hWght;
        }
        if (hWght > 0.0_rt) {
            hL = (e(i,j,k) - e(i,j,k+1)) + dz_subroundoff;
            hR = (e(i,j+1,k) - e(i,j+1,k+1)) + dz_subroundoff;
            hWght = hWght * ( ((hL-hR)/(hL+hR)) * ((hL-hR)/(hL+hR)) );
            iDenom = 1.0_rt/( hWght*(hR + hL) + hL*hR );
            Ttl = ( (hWght*hR)*T_t(i,j+1,k) + (hWght*hL + hR*hL)*T_t(i,j,k) ) * iDenom;
            Ttr = ( (hWght*hL)*T_t(i,j,k) + (hWght*hR + hR*hL)*T_t(i,j+1,k) ) * iDenom;
            Tbl = ( (hWght*hR)*T_b(i,j+1,k) + (hWght*hL + hR*hL)*T_b(i,j,k) ) * iDenom;
            Tbr = ( (hWght*hL)*T_b(i,j,k) + (hWght*hR + hR*hL)*T_b(i,j+1,k) ) * iDenom;
            Stl = ( (hWght*hR)*S_t(i,j+1,k) + (hWght*hL + hR*hL)*S_t(i,j,k) ) * iDenom;
            Str = ( (hWght*hL)*S_t(i,j,k) + (hWght*hR + hR*hL)*S_t(i,j+1,k) ) * iDenom;
            Sbl = ( (hWght*hR)*S_b(i,j+1,k) + (hWght*hL + hR*hL)*S_b(i,j,k) ) * iDenom;
            Sbr = ( (hWght*hL)*S_b(i,j,k) + (hWght*hR + hR*hL)*S_b(i,j+1,k) ) * iDenom;
        } else {
            Ttl = T_t(i,j,k); Tbl = T_b(i,j,k); Ttr = T_t(i,j+1,k); Tbr = T_b(i,j+1,k);
            Stl = S_t(i,j,k); Sbl = S_b(i,j,k); Str = S_t(i,j+1,k); Sbr = S_b(i,j+1,k);
        }

        intz[0] = dpa(i,j,k); intz[4] = dpa(i,j+1,k);
        for (int m = 2; m <= 4; ++m) {
            w_left = wt_t[m-1]; w_right = wt_b[m-1];
            /// Layer thicknesses along a y-line of subgrid locations [Z ~> m]
            Real const dz_y = (w_left*(e(i,j,k) - e(i,j,k+1))) + (w_right*(e(i,j+1,k) - e(i,j+1,k+1)));

            /// Temperatures at an array of subgrid locations [C ~> degC]
            Real T15[5];
            /// Salinities at an array of subgrid locations [S ~> ppt]
            Real S15[5];
            /// Pressures at an array of subgrid locations [R L2 T-2 ~> Pa]
            Real p15[5];
            /// Densities at an array of subgrid locations [R ~> kg m-3]
            Real r15[5];

            /// Salinity and temperature points are linearly interpolated in
            /// the horizontal. The subscript (1) refers to the top value in
            /// the vertical profile while subscript (5) refers to the bottom
            /// value in the vertical profile.
            T15[0] = (w_left*Ttl) + (w_right*Ttr);
            T15[4] = (w_left*Tbl) + (w_right*Tbr);

            S15[0] = (w_left*Stl) + (w_right*Str);
            S15[4] = (w_left*Sbl) + (w_right*Sbr);

            p15[0] = -GxRho * ((w_left*(e(i,j,k)-z0pres(i,j,0))) + (w_right*(e(i,j+1,k)-z0pres(i,j+1,0))));

            /// Pressure
            for (int n = 2; n <= 5; ++n) {
                p15[n-1] = p15[n-2] + GxRho*0.25_rt*dz_y;
            }

            /// Salinity and temperature (linear interpolation in the vertical)
            for (int n = 2; n <= 4; ++n) {
                S15[n-1] = wt_t[n-1] * S15[0] + wt_b[n-1] * S15[4];
                T15[n-1] = wt_t[n-1] * T15[0] + wt_b[n-1] * T15[4];
            }

            for (int n = 0; n < 5; ++n) {
                r15[n] = calculate_density_point<form, use_rho_ref>(T15[n], S15[n], p15[n], rho_ref, EOS, dc);
            }

            /// Use Boole's rule to estimate the pressure anomaly change.
            if constexpr (use_rho_ref) {
                intz[m-1] = (G_e*dz_y*( C1_90*(7.0_rt*(r15[0]+r15[4]) +
                                   32.0_rt*(r15[1]+r15[3]) +
                                   12.0_rt*r15[2]) ));
            } else {
                intz[m-1] = (G_e*dz_y*( C1_90*(7.0_rt*(r15[0]+r15[4]) +
                                   32.0_rt*(r15[1]+r15[3]) +
                                   12.0_rt*r15[2]) - rho_ref ));
            }
        }
        /// Use Boole's rule to integrate the values.
        inty_dpa(i,j,k) = C1_90*(7.0_rt*(intz[0]+intz[4]) + 32.0_rt*(intz[1]+intz[3]) +
                                 12.0_rt*intz[2]);
    });
}

void generic_plm_update_inty_dpa(const Box& bxV0,
                                 Array4<const Real> const& T_t,
                                 Array4<const Real> const& T_b,
                                 Array4<const Real> const& S_t,
                                 Array4<const Real> const& S_b,
                                 Array4<const Real> const& e,
                                 Array4<const Real> const& bathyT,
                                 Array4<const Real> const& z0pres,
                                 Array4<const Real> const& dpa,
                                 Array4<Real>       const& inty_dpa,
                                 const Real GxRho,
                                 const Real G_e,
                                 const Real dz_subroundoff,
                                 const Real massWeightToggle,
                                 const Real TopWeightToggle,
                                 const Real massWeightNVonlyToggle,
                                 const Real h_nonvanished,
                                 const bool use_rho_ref,
                                 const bool use_stanley_eos,
                                 const Real rho_ref,
                                 const EOS_C& EOS)
{
    BL_PROFILE("generic_plm_update_inty_dpa");

    if (use_stanley_eos) {
        AMREX_ABORT_LOC("generic_plm_update_inty_dpa: Stanley EOS not yet implemented");
    }

    /// The parameters of the Wright equations of state
    EOS_density_coeffs dc;
    dc.wright      = eos_wright_coeffs();
    dc.wright_full = eos_wright_full_coeffs();
    dc.wright_red  = eos_wright_red_coeffs();

    dispatch_EOS_form("generic_plm_update_inty_dpa", EOS.form_of_EOS, use_rho_ref,
                      [&](auto form_c, auto rho_ref_c)
    {
        constexpr int  form = decltype(form_c)::value;
        constexpr bool rr   = decltype(rho_ref_c)::value;

        generic_plm_update_inty_dpa_launch<form, rr>(bxV0, T_t, T_b, S_t, S_b, e, bathyT, z0pres, dpa, inty_dpa,
            EOS, dc, GxRho, G_e, dz_subroundoff, massWeightToggle, TopWeightToggle,
            massWeightNVonlyToggle, h_nonvanished, rho_ref);
    });
}

///
/// @brief Change in the pressure anomaly across each layer, and optionally its integral through
///        the thickness of the layer, at h-points, with parabolic (PPM) reconstructions of T and S
///        in the vertical.
///
/// @tparam form    The equation of state to use
/// @param bx       The h-points and layers to work on
/// @param T        The potential temperature of the layer [C ~> degC]
/// @param S        The salinity of the layer [S ~> ppt]
/// @param T_t      Potential temperature at the cell top [C ~> degC]
/// @param T_b      Potential temperature at the cell bottom [C ~> degC]
/// @param S_t      Salinity at the cell top [S ~> ppt]
/// @param S_b      Salinity at the cell bottom [S ~> ppt]
/// @param e        Height of interfaces [Z ~> m]
/// @param z0pres   The height at which the pressure is zero [Z ~> m]
/// @param dpa      The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param intz_dpa The integral through the thickness of the layer of the pressure anomaly
///                 relative to the anomaly at the top of the layer [R L2 Z T-2 ~> Pa m]; may be
///                 unallocated (default-constructed Array4)
/// @param EOS      Equation of state structure
/// @param dc       The parameters of the Wright equations of state
/// @param GxRho    The gravitational acceleration times density [R L2 Z-1 T-2 ~> kg m-2 s-2]
/// @param G_e      The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param rho_ref  A mean density [R ~> kg m-3], that is subtracted out to reduce the magnitude of
///                 each of the integrals.
///
template <int form>
void int_density_dz_generic_ppm_dpa(const Box& bx,
                                    Array4<const Real> const& T,
                                    Array4<const Real> const& S,
                                    Array4<const Real> const& T_t,
                                    Array4<const Real> const& T_b,
                                    Array4<const Real> const& S_t,
                                    Array4<const Real> const& S_b,
                                    Array4<const Real> const& e,
                                    Array4<const Real> const& z0pres,
                                    Array4<Real>       const& dpa,
                                    Array4<Real>       const& intz_dpa,
                                    const EOS_C& EOS,
                                    const EOS_density_coeffs& dc,
                                    const Real GxRho,
                                    const Real G_e,
                                    const Real rho_ref)
{
    if (intz_dpa.p != nullptr) {
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int_density_dz_generic_ppm_dpa_intz_point<form>(
                dpa(i,j,k), intz_dpa(i,j,k), e(i,j,k), e(i,j,k+1), z0pres(i,j,0), T(i,j,k), S(i,j,k),
                T_t(i,j,k), T_b(i,j,k), S_t(i,j,k), S_b(i,j,k), GxRho, G_e, rho_ref, EOS, dc);
        });
    } else {
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int_density_dz_generic_ppm_dpa_point<form>(
                dpa(i,j,k), e(i,j,k), e(i,j,k+1), z0pres(i,j,0), T(i,j,k), S(i,j,k),
                T_t(i,j,k), T_b(i,j,k), S_t(i,j,k), S_b(i,j,k), GxRho, G_e, rho_ref, EOS, dc);
        });
    }
}

///
/// @brief Integral in x of the difference between the pressure anomaly at the top and bottom of
///        each layer, divided by the x grid spacing, at u-points, with parabolic (PPM)
///        reconstructions of T and S in the vertical.
///
/// @tparam form                  The equation of state to use
/// @param bx                     The u-points and layers to work on
/// @param T                      The potential temperature of the layer [C ~> degC]
/// @param S                      The salinity of the layer [S ~> ppt]
/// @param T_t                    Potential temperature at the cell top [C ~> degC]
/// @param T_b                    Potential temperature at the cell bottom [C ~> degC]
/// @param S_t                    Salinity at the cell top [S ~> ppt]
/// @param S_b                    Salinity at the cell bottom [S ~> ppt]
/// @param e                      Height of interfaces [Z ~> m]
/// @param bathyT                 The depth of the bathymetry [Z ~> m]
/// @param z0pres                 The height at which the pressure is zero [Z ~> m]
/// @param dpa                    The change in the pressure anomaly across the layer
///                               [R L2 T-2 ~> Pa]
/// @param intx_dpa               The integral in x of the difference between the pressure anomaly
///                               at the top and bottom of the layer divided by the x grid spacing
///                               [R L2 T-2 ~> Pa]
/// @param EOS                    Equation of state structure
/// @param dc                     The parameters of the Wright equations of state
/// @param GxRho                  The gravitational acceleration times density
///                               [R L2 Z-1 T-2 ~> kg m-2 s-2]
/// @param G_e                    The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param rho_ref                A mean density [R ~> kg m-3], that is subtracted out to reduce
///                               the magnitude of each of the integrals.
/// @param dz_subroundoff         A minuscule thickness change [Z ~> m]
/// @param massWeightToggle       A non-dimensional toggle factor for near-bottom mass weighting
///                               (0 or 1) [nondim]
/// @param TopWeightToggle        A non-dimensional toggle factor for near-surface mass weighting
///                               (0 or 1) [nondim]
/// @param massWeightNVonlyToggle A non-dimensional toggle factor for only using mass weighting if
///                               at least one side vanished (0 or 1) [nondim]
/// @param h_nonvanished          nonvanished height [Z ~> m]
///
template <int form>
void int_density_dz_generic_ppm_intx(const Box& bx,
                                     Array4<const Real> const& T,
                                     Array4<const Real> const& S,
                                     Array4<const Real> const& T_t,
                                     Array4<const Real> const& T_b,
                                     Array4<const Real> const& S_t,
                                     Array4<const Real> const& S_b,
                                     Array4<const Real> const& e,
                                     Array4<const Real> const& bathyT,
                                     Array4<const Real> const& z0pres,
                                     Array4<const Real> const& dpa,
                                     Array4<Real>       const& intx_dpa,
                                     const EOS_C& EOS,
                                     const EOS_density_coeffs& dc,
                                     const Real GxRho,
                                     const Real G_e,
                                     const Real rho_ref,
                                     const Real dz_subroundoff,
                                     const Real massWeightToggle,
                                     const Real TopWeightToggle,
                                     const Real massWeightNVonlyToggle,
                                     const Real h_nonvanished)
{
    /// A rational constant [nondim]
    const Real C1_90 = 1.0_rt/90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// Top and bottom weights [nondim]
        Real wt_t[5], wt_b[5];
        for (int n = 1; n <= 5; ++n) {
            wt_t[n-1] = 0.25_rt * Real(5-n);
            wt_b[n-1] = 1.0_rt - wt_t[n-1];
        }
        /// A topographically limited thickness weight [Z ~> m]
        Real hWght;
        /// A surface displacement limited thickness weight [Z ~> m]
        Real hWghtTop;
        /// Thicknesses to the left and right [Z ~> m]
        Real hL, hR;
        /// The denominator of the thickness weight expressions [Z-2 ~> m-2]
        Real iDenom;
        /// Temperatures at the velocity cell corners [C ~> degC]
        Real Ttl, Tbl, Tml, Ttr, Tbr, Tmr;
        /// Salinities at the velocity cell corners [S ~> ppt]
        Real Stl, Sbl, Sml, Str, Sbr, Smr;
        /// Left and right weights [nondim]
        Real w_left, w_right;
        /// The gravitational acceleration times the integrals of density
        /// with height at the 5 sub-column locations [R L2 T-2 ~> Pa]
        Real intz[5];

        /// Corner values of T and S
        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation
        /// of T,S along the top and bottom integrals, almost like thickness
        /// weighting.
        /// Note: To work in terrain following coordinates we could offset
        /// this distance by the layer thickness to replicate other models.
        hWght = massWeightToggle *
                amrex::max(0.0_rt, -bathyT(i,j,0)-e(i+1,j,k), -bathyT(i+1,j,0)-e(i,j,k));
        hWghtTop = TopWeightToggle *
                amrex::max(0.0_rt, e(i+1,j,k+1)-e(i,j,0), e(i,j,k+1)-e(i+1,j,0));
        hWght = amrex::max(hWght, hWghtTop);
        /// If both sides are nonvanished, then set it back to zero.
        if (((e(i,j,k) - e(i,j,k+1)) > h_nonvanished) && ((e(i+1,j,k) - e(i+1,j,k+1)) > h_nonvanished)) {
            hWght = massWeightNVonlyToggle * hWght;
        }
        if (hWght > 0.0_rt) {
            hL = (e(i,j,k) - e(i,j,k+1)) + dz_subroundoff;
            hR = (e(i+1,j,k) - e(i+1,j,k+1)) + dz_subroundoff;
            hWght = hWght * ( ((hL-hR)/(hL+hR)) * ((hL-hR)/(hL+hR)) );
            iDenom = 1.0_rt/( hWght*(hR + hL) + hL*hR );
            Ttl = ( (hWght*hR)*T_t(i+1,j,k) + (hWght*hL + hR*hL)*T_t(i,j,k) ) * iDenom;
            Tbl = ( (hWght*hR)*T_b(i+1,j,k) + (hWght*hL + hR*hL)*T_b(i,j,k) ) * iDenom;
            Tml = ( (hWght*hR)*T(i+1,j,k)+ (hWght*hL + hR*hL)*T(i,j,k) ) * iDenom;
            Ttr = ( (hWght*hL)*T_t(i,j,k) + (hWght*hR + hR*hL)*T_t(i+1,j,k) ) * iDenom;
            Tbr = ( (hWght*hL)*T_b(i,j,k) + (hWght*hR + hR*hL)*T_b(i+1,j,k) ) * iDenom;
            Tmr = ( (hWght*hL)*T(i,j,k) + (hWght*hR + hR*hL)*T(i+1,j,k) ) * iDenom;
            Stl = ( (hWght*hR)*S_t(i+1,j,k) + (hWght*hL + hR*hL)*S_t(i,j,k) ) * iDenom;
            Sbl = ( (hWght*hR)*S_b(i+1,j,k) + (hWght*hL + hR*hL)*S_b(i,j,k) ) * iDenom;
            Sml = ( (hWght*hR)*S(i+1,j,k)+ (hWght*hL + hR*hL)*S(i,j,k) ) * iDenom;
            Str = ( (hWght*hL)*S_t(i,j,k) + (hWght*hR + hR*hL)*S_t(i+1,j,k) ) * iDenom;
            Sbr = ( (hWght*hL)*S_b(i,j,k) + (hWght*hR + hR*hL)*S_b(i+1,j,k) ) * iDenom;
            Smr = ( (hWght*hL)*S(i,j,k) + (hWght*hR + hR*hL)*S(i+1,j,k) ) * iDenom;
        } else {
            Ttl = T_t(i,j,k); Tbl = T_b(i,j,k); Ttr = T_t(i+1,j,k); Tbr = T_b(i+1,j,k);
            Tml = T(i,j,k); Tmr = T(i+1,j,k);
            Stl = S_t(i,j,k); Sbl = S_b(i,j,k); Str = S_t(i+1,j,k); Sbr = S_b(i+1,j,k);
            Sml = S(i,j,k); Smr = S(i+1,j,k);
        }

        for (int m = 2; m <= 4; ++m) {
            w_left = wt_t[m-1]; w_right = wt_b[m-1];

            /// Salinity and temperature points are linearly interpolated in
            /// the horizontal. The subscript (1) refers to the top value in
            /// the vertical profile while subscript (5) refers to the bottom
            /// value in the vertical profile.
            /// Left edge, cell mean and right edge values used in PPM reconstructions of T [C ~> degC]
            Real const T_top = (w_left*Ttl) + (w_right*Ttr);
            Real const T_mn = (w_left*Tml) + (w_right*Tmr);
            Real const T_bot = (w_left*Tbl) + (w_right*Tbr);

            /// Left edge, cell mean and right edge values used in PPM reconstructions of S [S ~> ppt]
            Real const S_top = (w_left*Stl) + (w_right*Str);
            Real const S_mn = (w_left*Sml) + (w_right*Smr);
            Real const S_bot = (w_left*Sbl) + (w_right*Sbr);

            /// Pressure
            /// Layer thicknesses along an x-line of subgrid locations [Z ~> m]
            Real const dz_x = (w_left*(e(i,j,k) - e(i,j,k+1))) + (w_right*(e(i+1,j,k) - e(i+1,j,k+1)));

            /// Pressures at an array of subgrid locations [R L2 T-2 ~> Pa]
            Real p15[5];
            p15[0] = -GxRho * ((w_left*(e(i,j,k)-z0pres(i,j,0))) + (w_right*(e(i+1,j,k)-z0pres(i+1,j,0))));
            for (int n = 2; n <= 5; ++n) {
                p15[n-1] = p15[n-2] + GxRho*0.25_rt*dz_x;
            }

            /// Parabolic reconstructions in the vertical for T and S
            /// Coefficients of the parabolas
            /// PPM curvature coefficient for S [S ~> ppt]
            Real const s6 = 3.0_rt * ( 2.0_rt*S_mn - ( S_top + S_bot ) );
            /// PPM curvature coefficient for T [C ~> degC]
            Real const t6 = 3.0_rt * ( 2.0_rt*T_mn - ( T_top + T_bot ) );
            /// Densities at an array of subgrid locations [R ~> kg m-3]
            Real r15[5];
            for (int n = 1; n <= 5; ++n) {
                /// Salinities at an array of subgrid locations [S ~> ppt]
                Real const S15 = wt_t[n-1] * S_top + wt_b[n-1] * ( S_bot + s6 * wt_t[n-1] );
                /// Temperatures at an array of subgrid locations [C ~> degC]
                Real const T15 = wt_t[n-1] * T_top + wt_b[n-1] * ( T_bot + t6 * wt_t[n-1] );
                r15[n-1] = calculate_density_point<form, true>(T15, S15, p15[n-1], rho_ref, EOS, dc);
            }

            /// Use Boole's rule to estimate the pressure anomaly change.
            intz[m-1] = (G_e*dz_x*(C1_90*( 7.0_rt*(r15[0]+r15[4]) +
                                           32.0_rt*(r15[1]+r15[3]) +
                                           12.0_rt*r15[2]) ));
        }
        intz[0] = dpa(i,j,k); intz[4] = dpa(i+1,j,k);

        /// Use Boole's rule to integrate the bottom pressure anomaly values in x.
        intx_dpa(i,j,k) = C1_90*(7.0_rt*(intz[0]+intz[4]) + 32.0_rt*(intz[1]+intz[3]) + 12.0_rt*intz[2]);
    });
}

///
/// @brief Integral in y of the difference between the pressure anomaly at the top and bottom of
///        each layer, divided by the y grid spacing, at v-points, with parabolic (PPM)
///        reconstructions of T and S in the vertical.
///
/// @tparam form                  The equation of state to use
/// @param bx                     The v-points and layers to work on
/// @param T                      The potential temperature of the layer [C ~> degC]
/// @param S                      The salinity of the layer [S ~> ppt]
/// @param T_t                    Potential temperature at the cell top [C ~> degC]
/// @param T_b                    Potential temperature at the cell bottom [C ~> degC]
/// @param S_t                    Salinity at the cell top [S ~> ppt]
/// @param S_b                    Salinity at the cell bottom [S ~> ppt]
/// @param e                      Height of interfaces [Z ~> m]
/// @param bathyT                 The depth of the bathymetry [Z ~> m]
/// @param z0pres                 The height at which the pressure is zero [Z ~> m]
/// @param dpa                    The change in the pressure anomaly across the layer
///                               [R L2 T-2 ~> Pa]
/// @param inty_dpa               The integral in y of the difference between the pressure anomaly
///                               at the top and bottom of the layer divided by the y grid spacing
///                               [R L2 T-2 ~> Pa]
/// @param EOS                    Equation of state structure
/// @param dc                     The parameters of the Wright equations of state
/// @param GxRho                  The gravitational acceleration times density
///                               [R L2 Z-1 T-2 ~> kg m-2 s-2]
/// @param G_e                    The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param rho_ref                A mean density [R ~> kg m-3], that is subtracted out to reduce
///                               the magnitude of each of the integrals.
/// @param dz_subroundoff         A minuscule thickness change [Z ~> m]
/// @param massWeightToggle       A non-dimensional toggle factor for near-bottom mass weighting
///                               (0 or 1) [nondim]
/// @param TopWeightToggle        A non-dimensional toggle factor for near-surface mass weighting
///                               (0 or 1) [nondim]
/// @param massWeightNVonlyToggle A non-dimensional toggle factor for only using mass weighting if
///                               at least one side vanished (0 or 1) [nondim]
/// @param h_nonvanished          nonvanished height [Z ~> m]
///
template <int form>
void int_density_dz_generic_ppm_inty(const Box& bx,
                                     Array4<const Real> const& T,
                                     Array4<const Real> const& S,
                                     Array4<const Real> const& T_t,
                                     Array4<const Real> const& T_b,
                                     Array4<const Real> const& S_t,
                                     Array4<const Real> const& S_b,
                                     Array4<const Real> const& e,
                                     Array4<const Real> const& bathyT,
                                     Array4<const Real> const& z0pres,
                                     Array4<const Real> const& dpa,
                                     Array4<Real>       const& inty_dpa,
                                     const EOS_C& EOS,
                                     const EOS_density_coeffs& dc,
                                     const Real GxRho,
                                     const Real G_e,
                                     const Real rho_ref,
                                     const Real dz_subroundoff,
                                     const Real massWeightToggle,
                                     const Real TopWeightToggle,
                                     const Real massWeightNVonlyToggle,
                                     const Real h_nonvanished)
{
    /// A rational constant [nondim]
    const Real C1_90 = 1.0_rt/90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// Top and bottom weights [nondim]
        Real wt_t[5], wt_b[5];
        for (int n = 1; n <= 5; ++n) {
            wt_t[n-1] = 0.25_rt * Real(5-n);
            wt_b[n-1] = 1.0_rt - wt_t[n-1];
        }
        /// A topographically limited thickness weight [Z ~> m]
        Real hWght;
        /// A surface displacement limited thickness weight [Z ~> m]
        Real hWghtTop;
        /// Thicknesses to the left and right [Z ~> m]
        Real hL, hR;
        /// The denominator of the thickness weight expressions [Z-2 ~> m-2]
        Real iDenom;
        /// Temperatures at the velocity cell corners [C ~> degC]
        Real Ttl, Tbl, Tml, Ttr, Tbr, Tmr;
        /// Salinities at the velocity cell corners [S ~> ppt]
        Real Stl, Sbl, Sml, Str, Sbr, Smr;
        /// Left and right weights [nondim]
        Real w_left, w_right;
        /// The gravitational acceleration times the integrals of density
        /// with height at the 5 sub-column locations [R L2 T-2 ~> Pa]
        Real intz[5];

        /// Corner values of T and S
        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation
        /// of T,S along the top and bottom integrals, almost like thickness
        /// weighting.
        /// Note: To work in terrain following coordinates we could offset
        /// this distance by the layer thickness to replicate other models.
        hWght = massWeightToggle *
                amrex::max(0.0_rt, -bathyT(i,j,0)-e(i,j+1,k), -bathyT(i,j+1,0)-e(i,j,k));
        hWghtTop = TopWeightToggle *
                amrex::max(0.0_rt, e(i,j+1,k+1)-e(i,j,0), e(i,j,k+1)-e(i,j+1,0));
        hWght = amrex::max(hWght, hWghtTop);
        /// If both sides are nonvanished, then set it back to zero.
        if (((e(i,j,k) - e(i,j,k+1)) > h_nonvanished) && ((e(i,j+1,k) - e(i,j+1,k+1)) > h_nonvanished)) {
            hWght = massWeightNVonlyToggle * hWght;
        }
        if (hWght > 0.0_rt) {
            hL = (e(i,j,k) - e(i,j,k+1)) + dz_subroundoff;
            hR = (e(i,j+1,k) - e(i,j+1,k+1)) + dz_subroundoff;
            hWght = hWght * ( ((hL-hR)/(hL+hR)) * ((hL-hR)/(hL+hR)) );
            iDenom = 1.0_rt/( hWght*(hR + hL) + hL*hR );
            Ttl = ( (hWght*hR)*T_t(i,j+1,k) + (hWght*hL + hR*hL)*T_t(i,j,k) ) * iDenom;
            Tbl = ( (hWght*hR)*T_b(i,j+1,k) + (hWght*hL + hR*hL)*T_b(i,j,k) ) * iDenom;
            Tml = ( (hWght*hR)*T(i,j+1,k)+ (hWght*hL + hR*hL)*T(i,j,k) ) * iDenom;
            Ttr = ( (hWght*hL)*T_t(i,j,k) + (hWght*hR + hR*hL)*T_t(i,j+1,k) ) * iDenom;
            Tbr = ( (hWght*hL)*T_b(i,j,k) + (hWght*hR + hR*hL)*T_b(i,j+1,k) ) * iDenom;
            Tmr = ( (hWght*hL)*T(i,j,k) + (hWght*hR + hR*hL)*T(i,j+1,k) ) * iDenom;
            Stl = ( (hWght*hR)*S_t(i,j+1,k) + (hWght*hL + hR*hL)*S_t(i,j,k) ) * iDenom;
            Sbl = ( (hWght*hR)*S_b(i,j+1,k) + (hWght*hL + hR*hL)*S_b(i,j,k) ) * iDenom;
            Sml = ( (hWght*hR)*S(i,j+1,k)+ (hWght*hL + hR*hL)*S(i,j,k) ) * iDenom;
            Str = ( (hWght*hL)*S_t(i,j,k) + (hWght*hR + hR*hL)*S_t(i,j+1,k) ) * iDenom;
            Sbr = ( (hWght*hL)*S_b(i,j,k) + (hWght*hR + hR*hL)*S_b(i,j+1,k) ) * iDenom;
            Smr = ( (hWght*hL)*S(i,j,k) + (hWght*hR + hR*hL)*S(i,j+1,k) ) * iDenom;
        } else {
            Ttl = T_t(i,j,k); Tbl = T_b(i,j,k); Ttr = T_t(i,j+1,k); Tbr = T_b(i,j+1,k);
            Tml = T(i,j,k); Tmr = T(i,j+1,k);
            Stl = S_t(i,j,k); Sbl = S_b(i,j,k); Str = S_t(i,j+1,k); Sbr = S_b(i,j+1,k);
            Sml = S(i,j,k); Smr = S(i,j+1,k);
        }

        for (int m = 2; m <= 4; ++m) {
            w_left = wt_t[m-1]; w_right = wt_b[m-1];

            /// Salinity and temperature points are linearly interpolated in
            /// the horizontal. The subscript (1) refers to the top value in
            /// the vertical profile while subscript (5) refers to the bottom
            /// value in the vertical profile.
            /// Left edge, cell mean and right edge values used in PPM reconstructions of T [C ~> degC]
            Real const T_top = (w_left*Ttl) + (w_right*Ttr);
            Real const T_mn = (w_left*Tml) + (w_right*Tmr);
            Real const T_bot = (w_left*Tbl) + (w_right*Tbr);

            /// Left edge, cell mean and right edge values used in PPM reconstructions of S [S ~> ppt]
            Real const S_top = (w_left*Stl) + (w_right*Str);
            Real const S_mn = (w_left*Sml) + (w_right*Smr);
            Real const S_bot = (w_left*Sbl) + (w_right*Sbr);

            /// Pressure
            /// Layer thicknesses along a y-line of subgrid locations [Z ~> m]
            Real const dz_y = (w_left*(e(i,j,k) - e(i,j,k+1))) + (w_right*(e(i,j+1,k) - e(i,j+1,k+1)));

            /// Pressures at an array of subgrid locations [R L2 T-2 ~> Pa]
            Real p15[5];
            p15[0] = -GxRho * ((w_left*(e(i,j,k)-z0pres(i,j,0))) + (w_right*(e(i,j+1,k)-z0pres(i,j+1,0))));
            for (int n = 2; n <= 5; ++n) {
                p15[n-1] = p15[n-2] + GxRho*0.25_rt*dz_y;
            }

            /// Parabolic reconstructions in the vertical for T and S
            /// Coefficients of the parabolas
            /// PPM curvature coefficient for S [S ~> ppt]
            Real const s6 = 3.0_rt * ( 2.0_rt*S_mn - ( S_top + S_bot ) );
            /// PPM curvature coefficient for T [C ~> degC]
            Real const t6 = 3.0_rt * ( 2.0_rt*T_mn - ( T_top + T_bot ) );
            /// Densities at an array of subgrid locations [R ~> kg m-3]
            Real r15[5];
            for (int n = 1; n <= 5; ++n) {
                /// Salinities at an array of subgrid locations [S ~> ppt]
                Real const S15 = wt_t[n-1] * S_top + wt_b[n-1] * ( S_bot + s6 * wt_t[n-1] );
                /// Temperatures at an array of subgrid locations [C ~> degC]
                Real const T15 = wt_t[n-1] * T_top + wt_b[n-1] * ( T_bot + t6 * wt_t[n-1] );
                r15[n-1] = calculate_density_point<form, true>(T15, S15, p15[n-1], rho_ref, EOS, dc);
            }

            /// Use Boole's rule to estimate the pressure anomaly change.
            intz[m-1] = (G_e*dz_y*(C1_90*( 7.0_rt*(r15[0]+r15[4]) +
                                           32.0_rt*(r15[1]+r15[3]) +
                                           12.0_rt*r15[2]) ));
        }
        intz[0] = dpa(i,j,k); intz[4] = dpa(i,j+1,k);

        /// Use Boole's rule to integrate the bottom pressure anomaly values in y.
        inty_dpa(i,j,k) = C1_90*(7.0_rt*(intz[0]+intz[4]) + 32.0_rt*(intz[1]+intz[3]) + 12.0_rt*intz[2]);
    });
}

void int_density_dz_generic_ppm(const Box& bxH0,
                                const Box& bxQ0,
                                const Box& bxHface,
                                Array4<const Real> const& T,
                                Array4<const Real> const& S,
                                Array4<const Real> const& T_t,
                                Array4<const Real> const& T_b,
                                Array4<const Real> const& S_t,
                                Array4<const Real> const& S_b,
                                Array4<const Real> const& e,
                                const Real rho_ref,
                                const Real rho_0,
                                const Real G_e,
                                const Real dz_subroundoff,
                                Array4<const Real> const& bathyT,
                                const EOS_C& EOS,
                                const bool use_stanley_eos,
                                Array4<Real>       const& dpa,
                                Array4<Real>       const& intz_dpa,
                                Array4<Real>       const& intx_dpa,
                                Array4<Real>       const& inty_dpa,
                                const int MassWghtInterp,
                                Array4<const Real> const& Z_0p,
                                const bool MassWghtInterpVanOnly,
                                const Real h_nv)
{
    BL_PROFILE("int_density_dz_generic_ppm");

    if (use_stanley_eos) {
        AMREX_ABORT_LOC("int_density_dz_generic_ppm: Stanley EOS not yet implemented");
    }

    /// The first and last layers to work on, the k-range of bxH0
    const int kstart = bxH0.smallEnd(2);
    const int kend   = bxH0.bigEnd(2);

    const Box h_bx(IntVect(bxHface.smallEnd(0), bxQ0.smallEnd(1),   kstart),
                   IntVect(bxHface.bigEnd(0),   bxQ0.bigEnd(1) + 1, kend));
    const Box u_bx(IntVect(bxQ0.smallEnd(0), bxH0.smallEnd(1), kstart),
                   IntVect(bxQ0.bigEnd(0),   bxH0.bigEnd(1),   kend));
    const Box v_bx(IntVect(bxH0.smallEnd(0), bxQ0.smallEnd(1), kstart),
                   IntVect(bxH0.bigEnd(0),   bxQ0.bigEnd(1),   kend));
    const Box hface_2d(IntVect(bxHface.smallEnd(0), bxHface.smallEnd(1), 0),
                       IntVect(bxHface.bigEnd(0),   bxHface.bigEnd(1),   0));
    const Box e_bx = Box(e);
    const Box e_2d(IntVect(e_bx.smallEnd(0), e_bx.smallEnd(1), 0),
                   IntVect(e_bx.bigEnd(0),   e_bx.bigEnd(1),   0));

    /// The height at which the pressure is zero [Z ~> m]
    FArrayBox z0pres_fab(e_2d, 1, The_Async_Arena());
    Array4<Real> const z0pres = z0pres_fab.array();

    /// The gravitational acceleration times density [R L2 Z-1 T-2 ~> kg m-2 s-2]
    const Real GxRho = G_e * rho_0;
    if (Z_0p.p != nullptr) {
        z0pres_fab.copy<RunOn::Device>(FArrayBox(Z_0p), hface_2d);
    } else {
        z0pres_fab.setVal<RunOn::Device>(0.0_rt);
    }
    /// A non-dimensional toggle factor for near-bottom mass weighting (0 or 1) [nondim]
    Real massWeightToggle = 0.0_rt;
    /// A non-dimensional toggle factor for near-surface mass weighting (0 or 1) [nondim]
    Real TopWeightToggle = 0.0_rt;
    if ((MassWghtInterp & 1) != 0) massWeightToggle = 1.0_rt;
    if ((MassWghtInterp & 2) != 0) TopWeightToggle = 1.0_rt;
    /// A non-dimensional toggle factor for only using mass weighting
    /// if at least one side vanished (0 or 1) [nondim]
    Real massWeightNVonlyToggle = 1.0_rt;
    if (MassWghtInterpVanOnly) massWeightNVonlyToggle = 0.0_rt;
    /// nonvanished height [Z ~> m]
    const Real h_nonvanished = h_nv;

    /// The parameters of the Wright equations of state
    EOS_density_coeffs dc;
    dc.wright      = eos_wright_coeffs();
    dc.wright_full = eos_wright_full_coeffs();
    dc.wright_red  = eos_wright_red_coeffs();

    dispatch_EOS_form("int_density_dz_generic_ppm", EOS.form_of_EOS, true,
                      [&](auto form_c, auto)
    {
        constexpr int form = decltype(form_c)::value;

        /// 1. Compute vertical integrals
        int_density_dz_generic_ppm_dpa<form>(h_bx, T, S, T_t, T_b, S_t, S_b, e, z0pres, dpa, intz_dpa,
                                             EOS, dc, GxRho, G_e, rho_ref);

        /// 2. Compute horizontal integrals in the x direction
        if (intx_dpa.p != nullptr) {
            int_density_dz_generic_ppm_intx<form>(u_bx, T, S, T_t, T_b, S_t, S_b, e, bathyT, z0pres, dpa,
                                                  intx_dpa, EOS, dc, GxRho, G_e, rho_ref, dz_subroundoff,
                                                  massWeightToggle, TopWeightToggle, massWeightNVonlyToggle,
                                                  h_nonvanished);
        }

        /// 3. Compute horizontal integrals in the y direction
        if (inty_dpa.p != nullptr) {
            int_density_dz_generic_ppm_inty<form>(v_bx, T, S, T_t, T_b, S_t, S_b, e, bathyT, z0pres, dpa,
                                                  inty_dpa, EOS, dc, GxRho, G_e, rho_ref, dz_subroundoff,
                                                  massWeightToggle, TopWeightToggle, massWeightNVonlyToggle,
                                                  h_nonvanished);
        }
    });
}

///
/// @brief Change in the geopotential anomaly across each layer, and optionally its integral in
///        pressure through the layer, at h-points, with T, S and p linearly interpolated in the
///        vertical.
///
/// @tparam form      The equation of state to use
/// @param bx         The h-points and layers to work on
/// @param T_t        Potential temperature at the top of the layer [C ~> degC]
/// @param T_b        Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t        Salinity at the top the layer [S ~> ppt]
/// @param S_b        Salinity at the bottom the layer [S ~> ppt]
/// @param p          Interface pressures [R L2 T-2 ~> Pa]
/// @param dza        The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
/// @param intp_dza   The integral in pressure through the layer of the geopotential anomaly
///                   relative to the anomaly at the bottom of the layer [R L4 T-4 ~> Pa m2 s-2];
///                   may be unallocated (default-constructed Array4)
/// @param EOS        Equation of state structure
/// @param dc         The parameters of the Wright equations of state
/// @param alpha_ref  A mean specific volume that is subtracted out to reduce the magnitude of each
///                   of the integrals [R-1 ~> m3 kg-1]
///
template <int form>
void int_spec_vol_dp_generic_plm_dza(const Box& bx,
                                     Array4<const Real> const& T_t,
                                     Array4<const Real> const& T_b,
                                     Array4<const Real> const& S_t,
                                     Array4<const Real> const& S_b,
                                     Array4<const Real> const& p,
                                     Array4<Real>       const& dza,
                                     Array4<Real>       const& intp_dza,
                                     const EOS_C& EOS,
                                     const EOS_density_coeffs& dc,
                                     const Real alpha_ref)
{
    if (intp_dza.p != nullptr) {
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int_spec_vol_dp_generic_plm_dza_intp_point<form>(
                dza(i,j,k), intp_dza(i,j,k), p(i,j,k), p(i,j,k+1),
                T_t(i,j,k), T_b(i,j,k), S_t(i,j,k), S_b(i,j,k), alpha_ref, EOS, dc);
        });
    } else {
        ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            int_spec_vol_dp_generic_plm_dza_point<form>(
                dza(i,j,k), p(i,j,k), p(i,j,k+1),
                T_t(i,j,k), T_b(i,j,k), S_t(i,j,k), S_b(i,j,k), alpha_ref, EOS, dc);
        });
    }
}

///
/// @brief Integral in x of the difference between the geopotential anomaly at the top and bottom
///        of each layer, divided by the x grid spacing, at u-points, with T, S and p linearly
///        interpolated in the vertical.
///
/// @tparam form                  The equation of state to use
/// @param bx                     The u-points and layers to work on
/// @param T_t                    Potential temperature at the top of the layer [C ~> degC]
/// @param T_b                    Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t                    Salinity at the top the layer [S ~> ppt]
/// @param S_b                    Salinity at the bottom the layer [S ~> ppt]
/// @param p                      Interface pressures [R L2 T-2 ~> Pa]
/// @param bathyP                 The pressure at the bathymetry [R L2 T-2 ~> Pa]
/// @param P_surf                 The pressure at the ocean surface [R L2 T-2 ~> Pa]
/// @param dza                    The change in the geopotential anomaly across the layer
///                               [L2 T-2 ~> m2 s-2]
/// @param intx_dza               The integral in x of the difference between the geopotential
///                               anomaly at the top and bottom of the layer divided by the x grid
///                               spacing [L2 T-2 ~> m2 s-2]
/// @param EOS                    Equation of state structure
/// @param dc                     The parameters of the Wright equations of state
/// @param alpha_ref              A mean specific volume that is subtracted out to reduce the
///                               magnitude of each of the integrals [R-1 ~> m3 kg-1]
/// @param dP_neglect             A miniscule pressure change with the same units as p_t
///                               [R L2 T-2 ~> Pa]
/// @param do_massWeight          Indicates whether to do mass weighting.
/// @param top_massWeight         Indicates whether to do mass weighting the sea surface
/// @param massWeightNVonlyToggle A non-dimensional toggle factor for only using mass weighting if
///                               at least one side vanished (0 or 1) [nondim]
/// @param p_nonvanished          nonvanished pressure [R L2 T-2 ~> Pa]
///
template <int form>
void int_spec_vol_dp_generic_plm_intx(const Box& bx,
                                      Array4<const Real> const& T_t,
                                      Array4<const Real> const& T_b,
                                      Array4<const Real> const& S_t,
                                      Array4<const Real> const& S_b,
                                      Array4<const Real> const& p,
                                      Array4<const Real> const& bathyP,
                                      Array4<const Real> const& P_surf,
                                      Array4<const Real> const& dza,
                                      Array4<Real>       const& intx_dza,
                                      const EOS_C& EOS,
                                      const EOS_density_coeffs& dc,
                                      const Real alpha_ref,
                                      const Real dP_neglect,
                                      const bool do_massWeight,
                                      const bool top_massWeight,
                                      const Real massWeightNVonlyToggle,
                                      const Real p_nonvanished)
{
    /// A rational constant [nondim]
    const Real C1_90 = 1.0_rt/90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// Weights of top and bottom values at quadrature points [nondim]
        Real wt_t[5], wt_b[5];
        for (int n = 1; n <= 5; ++n) { /// Note that these are reversed from int_density_dz.
            wt_t[n-1] = 0.25_rt * Real(n-1);
            wt_b[n-1] = 1.0_rt - wt_t[n-1];
        }
        /// A pressure-thickness below topography [R L2 T-2 ~> Pa]
        Real hWght;
        /// Pressure-thicknesses of the columns to the left and right [R L2 T-2 ~> Pa]
        Real hL, hR;
        /// The inverse of the denominator in the weights [T4 R-2 L-4 ~> Pa-2]
        Real iDenom;
        /// hWt_LA is the weighted influence of A on the left column [nondim]
        Real hWt_LL, hWt_LR;
        /// hWt_RA is the weighted influence of A on the right column [nondim]
        Real hWt_RL, hWt_RR;
        /// The linear weights of the left and right columns [nondim]
        Real wt_L, wt_R;
        /// The weights for tracers from the left and right columns [nondim]
        Real wtT_L, wtT_R;
        /// The integrals of specific volume with pressure at the
        /// 5 sub-column locations [L2 T-2 ~> m2 s-2]
        Real intp[5];

        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation
        /// of T,S along the top and bottom integrals, almost like thickness
        /// weighting. Note: To work in terrain following coordinates we could
        /// offset this distance by the layer thickness to replicate other models.
        hWght = 0.0_rt;
        if (do_massWeight) {
            hWght = amrex::max(0.0_rt, p(i+1,j,k)-bathyP(i,j,0), p(i,j,k)-bathyP(i+1,j,0));
        }
        if (top_massWeight)
            hWght = amrex::max(hWght, P_surf(i,j,0)-p(i+1,j,k+1), P_surf(i+1,j,0)-p(i,j,k+1));
        /// If both sides are nonvanished, then set it back to zero.
        if (((p(i,j,k+1) - p(i,j,k)) > p_nonvanished) && ((p(i+1,j,k+1) - p(i+1,j,k)) > p_nonvanished)) {
            hWght = massWeightNVonlyToggle * hWght;
        }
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
            /// Horizontally interpolated pressure at the cell top and bottom [R L2 T-2 ~> Pa]
            Real const P_top = (wt_L*p(i,j,k)) + (wt_R*p(i+1,j,k));
            Real const P_bot = (wt_L*p(i,j,k+1)) + (wt_R*p(i+1,j,k+1));
            /// Horizontally interpolated temperature at the cell top and bottom [C ~> degC]
            Real const T_top = (wtT_L*T_t(i,j,k)) + (wtT_R*T_t(i+1,j,k));
            Real const T_bot = (wtT_L*T_b(i,j,k)) + (wtT_R*T_b(i+1,j,k));
            /// Horizontally interpolated salinity at the cell top and bottom [S ~> ppt]
            Real const S_top = (wtT_L*S_t(i,j,k)) + (wtT_R*S_t(i+1,j,k));
            Real const S_bot = (wtT_L*S_b(i,j,k)) + (wtT_R*S_b(i+1,j,k));
            /// The pressure change through a layer divided by 90 [R L2 T-2 ~> Pa]
            Real const dp_90 = C1_90*(P_bot - P_top);

            /// Salinity, temperature and pressure with linear interpolation in the vertical.
            /// Specific volumes at an array of subgrid locations [R ~> kg m-3]
            Real a15[5];
            for (int n = 1; n <= 5; ++n) {
                /// Pressures at an array of subgrid locations [R L2 T-2 ~> Pa]
                Real const p15 = wt_t[n-1] * P_top + wt_b[n-1] * P_bot;
                /// Salinities at an array of subgrid locations [S ~> ppt]
                Real const S15 = wt_t[n-1] * S_top + wt_b[n-1] * S_bot;
                /// Temperatures at an array of subgrid locations [C ~> degC]
                Real const T15 = wt_t[n-1] * T_top + wt_b[n-1] * T_bot;
                a15[n-1] = calculate_spec_vol_point<form>(T15, S15, p15, alpha_ref, EOS, dc);
            }

            /// Use Boole's rule to estimate the interface height anomaly change.
            /// The integrals at the ends of the segment are already known.
            intp[m-1] = (dp_90*((7.0_rt*(a15[0]+a15[4]) +
                                 32.0_rt*(a15[1]+a15[3])) + 12.0_rt*a15[2] ));
        }
        /// Use Boole's rule to integrate the interface height anomaly values in x.
        intx_dza(i,j,k) = C1_90*((7.0_rt*(intp[0]+intp[4]) + 32.0_rt*(intp[1]+intp[3])) +
                                 12.0_rt*intp[2]);
    });
}

///
/// @brief Integral in y of the difference between the geopotential anomaly at the top and bottom
///        of each layer, divided by the y grid spacing, at v-points, with T, S and p linearly
///        interpolated in the vertical.
///
/// @tparam form                  The equation of state to use
/// @param bx                     The v-points and layers to work on
/// @param T_t                    Potential temperature at the top of the layer [C ~> degC]
/// @param T_b                    Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t                    Salinity at the top the layer [S ~> ppt]
/// @param S_b                    Salinity at the bottom the layer [S ~> ppt]
/// @param p                      Interface pressures [R L2 T-2 ~> Pa]
/// @param bathyP                 The pressure at the bathymetry [R L2 T-2 ~> Pa]
/// @param P_surf                 The pressure at the ocean surface [R L2 T-2 ~> Pa]
/// @param dza                    The change in the geopotential anomaly across the layer
///                               [L2 T-2 ~> m2 s-2]
/// @param inty_dza               The integral in y of the difference between the geopotential
///                               anomaly at the top and bottom of the layer divided by the y grid
///                               spacing [L2 T-2 ~> m2 s-2]
/// @param EOS                    Equation of state structure
/// @param dc                     The parameters of the Wright equations of state
/// @param alpha_ref              A mean specific volume that is subtracted out to reduce the
///                               magnitude of each of the integrals [R-1 ~> m3 kg-1]
/// @param dP_neglect             A miniscule pressure change with the same units as p_t
///                               [R L2 T-2 ~> Pa]
/// @param do_massWeight          Indicates whether to do mass weighting.
/// @param top_massWeight         Indicates whether to do mass weighting the sea surface
/// @param massWeightNVonlyToggle A non-dimensional toggle factor for only using mass weighting if
///                               at least one side vanished (0 or 1) [nondim]
/// @param p_nonvanished          nonvanished pressure [R L2 T-2 ~> Pa]
///
template <int form>
void int_spec_vol_dp_generic_plm_inty(const Box& bx,
                                      Array4<const Real> const& T_t,
                                      Array4<const Real> const& T_b,
                                      Array4<const Real> const& S_t,
                                      Array4<const Real> const& S_b,
                                      Array4<const Real> const& p,
                                      Array4<const Real> const& bathyP,
                                      Array4<const Real> const& P_surf,
                                      Array4<const Real> const& dza,
                                      Array4<Real>       const& inty_dza,
                                      const EOS_C& EOS,
                                      const EOS_density_coeffs& dc,
                                      const Real alpha_ref,
                                      const Real dP_neglect,
                                      const bool do_massWeight,
                                      const bool top_massWeight,
                                      const Real massWeightNVonlyToggle,
                                      const Real p_nonvanished)
{
    /// A rational constant [nondim]
    const Real C1_90 = 1.0_rt/90.0_rt;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// Weights of top and bottom values at quadrature points [nondim]
        Real wt_t[5], wt_b[5];
        for (int n = 1; n <= 5; ++n) { /// Note that these are reversed from int_density_dz.
            wt_t[n-1] = 0.25_rt * Real(n-1);
            wt_b[n-1] = 1.0_rt - wt_t[n-1];
        }
        /// A pressure-thickness below topography [R L2 T-2 ~> Pa]
        Real hWght;
        /// Pressure-thicknesses of the columns to the left and right [R L2 T-2 ~> Pa]
        Real hL, hR;
        /// The inverse of the denominator in the weights [T4 R-2 L-4 ~> Pa-2]
        Real iDenom;
        /// hWt_LA is the weighted influence of A on the left column [nondim]
        Real hWt_LL, hWt_LR;
        /// hWt_RA is the weighted influence of A on the right column [nondim]
        Real hWt_RL, hWt_RR;
        /// The linear weights of the left and right columns [nondim]
        Real wt_L, wt_R;
        /// The weights for tracers from the left and right columns [nondim]
        Real wtT_L, wtT_R;
        /// The integrals of specific volume with pressure at the
        /// 5 sub-column locations [L2 T-2 ~> m2 s-2]
        Real intp[5];

        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation
        /// of T,S along the top and bottom integrals, like thickness weighting.
        hWght = 0.0_rt;
        if (do_massWeight) {
            hWght = amrex::max(0.0_rt, p(i,j+1,k)-bathyP(i,j,0), p(i,j,k)-bathyP(i,j+1,0));
        }
        if (top_massWeight)
            hWght = amrex::max(hWght, P_surf(i,j,0)-p(i,j+1,k+1), P_surf(i,j+1,0)-p(i,j,k+1));
        /// If both sides are nonvanished, then set it back to zero.
        if (((p(i,j,k+1) - p(i,j,k)) > p_nonvanished) && ((p(i,j+1,k+1) - p(i,j+1,k)) > p_nonvanished)) {
            hWght = massWeightNVonlyToggle * hWght;
        }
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
            /// Horizontally interpolated pressure at the cell top and bottom [R L2 T-2 ~> Pa]
            Real const P_top = (wt_L*p(i,j,k)) + (wt_R*p(i,j+1,k));
            Real const P_bot = (wt_L*p(i,j,k+1)) + (wt_R*p(i,j+1,k+1));
            /// Horizontally interpolated temperature at the cell top and bottom [C ~> degC]
            Real const T_top = (wtT_L*T_t(i,j,k)) + (wtT_R*T_t(i,j+1,k));
            Real const T_bot = (wtT_L*T_b(i,j,k)) + (wtT_R*T_b(i,j+1,k));
            /// Horizontally interpolated salinity at the cell top and bottom [S ~> ppt]
            Real const S_top = (wtT_L*S_t(i,j,k)) + (wtT_R*S_t(i,j+1,k));
            Real const S_bot = (wtT_L*S_b(i,j,k)) + (wtT_R*S_b(i,j+1,k));
            /// The pressure change through a layer divided by 90 [R L2 T-2 ~> Pa]
            Real const dp_90 = C1_90*(P_bot - P_top);

            /// Salinity, temperature and pressure with linear interpolation in the vertical.
            /// Specific volumes at an array of subgrid locations [R ~> kg m-3]
            Real a15[5];
            for (int n = 1; n <= 5; ++n) {
                /// Pressures at an array of subgrid locations [R L2 T-2 ~> Pa]
                Real const p15 = wt_t[n-1] * P_top + wt_b[n-1] * P_bot;
                /// Salinities at an array of subgrid locations [S ~> ppt]
                Real const S15 = wt_t[n-1] * S_top + wt_b[n-1] * S_bot;
                /// Temperatures at an array of subgrid locations [C ~> degC]
                Real const T15 = wt_t[n-1] * T_top + wt_b[n-1] * T_bot;
                a15[n-1] = calculate_spec_vol_point<form>(T15, S15, p15, alpha_ref, EOS, dc);
            }

            /// Use Boole's rule to estimate the interface height anomaly change.
            /// The integrals at the ends of the segment are already known.
            intp[m-1] = (dp_90*((7.0_rt*(a15[0]+a15[4]) +
                                 32.0_rt*(a15[1]+a15[3])) + 12.0_rt*a15[2] ));
        }
        /// Use Boole's rule to integrate the interface height anomaly values in x.
        inty_dza(i,j,k) = C1_90*((7.0_rt*(intp[0]+intp[4]) + 32.0_rt*(intp[1]+intp[3])) +
                                 12.0_rt*intp[2]);
    });
}

void int_spec_vol_dp_generic_plm(const Box& bxH0,
                                 const Box& bxQ0,
                                 const Box& bxHface,
                                 Array4<const Real> const& T_t,
                                 Array4<const Real> const& T_b,
                                 Array4<const Real> const& S_t,
                                 Array4<const Real> const& S_b,
                                 Array4<const Real> const& p,
                                 const Real alpha_ref,
                                 const Real dP_neglect,
                                 Array4<const Real> const& bathyP,
                                 const EOS_C& EOS,
                                 Array4<Real>       const& dza,
                                 Array4<Real>       const& intp_dza,
                                 Array4<Real>       const& intx_dza,
                                 Array4<Real>       const& inty_dza,
                                 Array4<const Real> const& P_surf,
                                 const int MassWghtInterp,
                                 const bool MassWghtInterpVanOnly,
                                 const Real p_nv)
{
    BL_PROFILE("int_spec_vol_dp_generic_plm");

    /// The first and last layers to work on, the k-range of bxH0
    const int kstart = bxH0.smallEnd(2);
    const int kend   = bxH0.bigEnd(2);

    const Box h_bx(IntVect(bxHface.smallEnd(0), bxQ0.smallEnd(1),   kstart),
                   IntVect(bxHface.bigEnd(0),   bxQ0.bigEnd(1) + 1, kend));
    const Box u_bx(IntVect(bxQ0.smallEnd(0), bxH0.smallEnd(1), kstart),
                   IntVect(bxQ0.bigEnd(0),   bxH0.bigEnd(1),   kend));
    const Box v_bx(IntVect(bxH0.smallEnd(0), bxQ0.smallEnd(1), kstart),
                   IntVect(bxH0.bigEnd(0),   bxQ0.bigEnd(1),   kend));

    /// Indicates whether to do mass weighting. True for odd values
    const bool do_massWeight = (MassWghtInterp & 1) != 0;
    /// Indicates whether to do mass weighting the sea surface. True if the 2 bit is set
    const bool top_massWeight = (MassWghtInterp & 2) != 0;
    /// A non-dimensional toggle factor for only using mass weighting
    /// if at least one side vanished (0 or 1) [nondim]
    Real massWeightNVonlyToggle = 1.0_rt;
    if (MassWghtInterpVanOnly) massWeightNVonlyToggle = 0.0_rt;
    /// nonvanished pressure [R L2 T-2 ~> Pa]
    const Real p_nonvanished = p_nv;

    /// The parameters of the Wright equations of state
    EOS_density_coeffs dc;
    dc.wright      = eos_wright_coeffs();
    dc.wright_full = eos_wright_full_coeffs();
    dc.wright_red  = eos_wright_red_coeffs();

    dispatch_EOS_form("int_spec_vol_dp_generic_plm", EOS.form_of_EOS, true,
                      [&](auto form_c, auto)
    {
        constexpr int form = decltype(form_c)::value;

        /// 1. Compute vertical integrals
        int_spec_vol_dp_generic_plm_dza<form>(h_bx, T_t, T_b, S_t, S_b, p, dza, intp_dza, EOS, dc, alpha_ref);

        /// 2. Compute horizontal integrals in the x direction
        if (intx_dza.p != nullptr) {
            int_spec_vol_dp_generic_plm_intx<form>(u_bx, T_t, T_b, S_t, S_b, p, bathyP, P_surf, dza, intx_dza,
                                                   EOS, dc, alpha_ref, dP_neglect, do_massWeight, top_massWeight,
                                                   massWeightNVonlyToggle, p_nonvanished);
        }

        /// 3. Compute horizontal integrals in the y direction
        if (inty_dza.p != nullptr) {
            int_spec_vol_dp_generic_plm_inty<form>(v_bx, T_t, T_b, S_t, S_b, p, bathyP, P_surf, dza, inty_dza,
                                                   EOS, dc, alpha_ref, dP_neglect, do_massWeight, top_massWeight,
                                                   massWeightNVonlyToggle, p_nonvanished);
        }
    });
}

///
/// @brief Calculates MassWt_u, the fractional mass weighting at u-points, over bx.
///
/// @tparam do_massWeight          Indicates whether to do mass weighting near bathymetry
/// @tparam top_massWeight         Indicates whether to do mass weighting the sea surface
/// @param bx                      The u-point box, [IscB:IecB, jsc:jec, kstart:kend]
/// @param e                       Height of interfaces [Z ~> m]
/// @param bathyT                  The depth of the bathymetry [Z ~> m]
/// @param SSH                     The sea surface height [Z ~> m]
/// @param dz_neglect              A minuscule thickness change [Z ~> m]
/// @param MassWt_u                The fractional mass weighting at u-points [nondim]
/// @param massWeightNVonlyToggle  A non-dimensional toggle factor for only using mass weighting
/// @param h_nonvanished           nonvanished height [Z ~> m]
///
template <bool do_massWeight, bool top_massWeight>
void diagnose_mass_weight_Z_u(const Box& bx,
                              Array4<const Real> const& e,
                              Array4<const Real> const& bathyT,
                              Array4<const Real> const& SSH,
                              const Real dz_neglect,
                              Array4<Real>       const& MassWt_u,
                              const Real massWeightNVonlyToggle,
                              const Real h_nonvanished)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// A pressure-thickness below topography [Z ~> m]
        Real hWght;
        /// Pressure-thicknesses of the columns to the left and right [Z ~> m]
        Real hL, hR;
        /// The inverse of the denominator in the weights [Z-2 ~> m-2]
        Real iDenom;

        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation
        /// of T,S along the top and bottom integrals, like thickness weighting.
        hWght = 0.0_rt;
        if constexpr (do_massWeight)
            hWght = amrex::max(0.0_rt, -bathyT(i,j,0)-e(i+1,j,k), -bathyT(i+1,j,0)-e(i,j,k));
        if constexpr (top_massWeight)
            hWght = amrex::max(hWght, e(i+1,j,k+1)-SSH(i,j,0), e(i,j,k+1)-SSH(i+1,j,0));
        /// If both sides are nonvanished, then set it back to zero.
        if (((e(i,j,k) - e(i,j,k+1)) > h_nonvanished) && ((e(i+1,j,k) - e(i+1,j,k+1)) > h_nonvanished)) {
            hWght = massWeightNVonlyToggle * hWght;
        }
        if (hWght > 0.0_rt) {
            hL = (e(i,j,k) - e(i,j,k+1)) + dz_neglect;
            hR = (e(i+1,j,k) - e(i+1,j,k+1)) + dz_neglect;
            hWght = hWght * ( ((hL-hR)/(hL+hR)) * ((hL-hR)/(hL+hR)) );
            iDenom = 1.0_rt / ( hWght*(hR + hL) + hL*hR );
            MassWt_u(i,j,k) = (hWght*hR + hWght*hL) * iDenom;
        } else {
            MassWt_u(i,j,k) = 0.0_rt;
        }
    });
}

///
/// @brief Calculates MassWt_v, the fractional mass weighting at v-points, over bx.
///
/// @tparam do_massWeight          Indicates whether to do mass weighting near bathymetry
/// @tparam top_massWeight         Indicates whether to do mass weighting the sea surface
/// @param bx                      The v-point box, [isc:iec, JscB:JecB, kstart:kend]
/// @param e                       Height of interfaces [Z ~> m]
/// @param bathyT                  The depth of the bathymetry [Z ~> m]
/// @param SSH                     The sea surface height [Z ~> m]
/// @param dz_neglect              A minuscule thickness change [Z ~> m]
/// @param MassWt_v                The fractional mass weighting at v-points [nondim]
/// @param massWeightNVonlyToggle  A non-dimensional toggle factor for only using mass weighting
/// @param h_nonvanished           nonvanished height [Z ~> m]
///
template <bool do_massWeight, bool top_massWeight>
void diagnose_mass_weight_Z_v(const Box& bx,
                              Array4<const Real> const& e,
                              Array4<const Real> const& bathyT,
                              Array4<const Real> const& SSH,
                              const Real dz_neglect,
                              Array4<Real>       const& MassWt_v,
                              const Real massWeightNVonlyToggle,
                              const Real h_nonvanished)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// A pressure-thickness below topography [Z ~> m]
        Real hWght;
        /// Pressure-thicknesses of the columns to the left and right [Z ~> m]
        Real hL, hR;
        /// The inverse of the denominator in the weights [Z-2 ~> m-2]
        Real iDenom;

        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation
        /// of T,S along the top and bottom integrals, like thickness weighting.
        hWght = 0.0_rt;
        if constexpr (do_massWeight)
            hWght = amrex::max(0.0_rt, -bathyT(i,j,0)-e(i,j+1,k), -bathyT(i,j+1,0)-e(i,j,k));
        if constexpr (top_massWeight)
            hWght = amrex::max(hWght, e(i,j+1,k+1)-SSH(i,j,0), e(i,j,k+1)-SSH(i,j+1,0));
        /// If both sides are nonvanished, then set it back to zero.
        if (((e(i,j,k) - e(i,j,k+1)) > h_nonvanished) && ((e(i,j+1,k) - e(i,j+1,k+1)) > h_nonvanished)) {
            hWght = massWeightNVonlyToggle * hWght;
        }
        if (hWght > 0.0_rt) {
            hL = (e(i,j,k) - e(i,j,k+1)) + dz_neglect;
            hR = (e(i,j+1,k) - e(i,j+1,k+1)) + dz_neglect;
            hWght = hWght * ( ((hL-hR)/(hL+hR)) * ((hL-hR)/(hL+hR)) );
            iDenom = 1.0_rt / ( hWght*(hR + hL) + hL*hR );
            MassWt_v(i,j,k) = (hWght*hR + hWght*hL) * iDenom;
        } else {
            MassWt_v(i,j,k) = 0.0_rt;
        }
    });
}

///
/// @brief Calls f with do_massWeight and top_massWeight as compile-time constants.
///
/// @tparam F              A callable taking (std::integral_constant<bool, do_massWeight>,
///                        std::integral_constant<bool, top_massWeight>)
/// @param do_massWeight   Indicates whether to do mass weighting near bathymetry
/// @param top_massWeight  Indicates whether to do mass weighting the sea surface
/// @param f               The callable
///
template <class F>
void dispatch_mass_weight(const bool do_massWeight, const bool top_massWeight, F&& f)
{
    if (do_massWeight) {
        if (top_massWeight) {
            f(std::integral_constant<bool, true>{}, std::integral_constant<bool, true>{});
        } else {
            f(std::integral_constant<bool, true>{}, std::integral_constant<bool, false>{});
        }
    } else {
        if (top_massWeight) {
            f(std::integral_constant<bool, false>{}, std::integral_constant<bool, true>{});
        } else {
            f(std::integral_constant<bool, false>{}, std::integral_constant<bool, false>{});
        }
    }
}

void diagnose_mass_weight_Z(const Box& bxH0,
                            const Box& bxU0,
                            const Box& bxV0,
                            Array4<const Real> const& e,
                            Array4<const Real> const& bathyT,
                            Array4<const Real> const& SSH,
                            const Real dz_neglect,
                            const int MassWghtInterp,
                            Array4<Real>       const& MassWt_u,
                            Array4<Real>       const& MassWt_v,
                            const bool MassWghtInterpVanOnly,
                            const Real h_nv)
{
    BL_PROFILE("diagnose_mass_weight_Z");

    /// The first and last layers to work on, the k-range of bxH0
    const int kstart = bxH0.smallEnd(2);
    const int kend   = bxH0.bigEnd(2);

    const Box u_bx(IntVect(bxU0.smallEnd(0), bxU0.smallEnd(1), kstart),
                   IntVect(bxU0.bigEnd(0),   bxU0.bigEnd(1),   kend));
    const Box v_bx(IntVect(bxV0.smallEnd(0), bxV0.smallEnd(1), kstart),
                   IntVect(bxV0.bigEnd(0),   bxV0.bigEnd(1),   kend));

    /// Indicates whether to do mass weighting near bathymetry. True for odd values
    const bool do_massWeight = (MassWghtInterp & 1) != 0;
    /// Indicates whether to do mass weighting the sea surface. True if the 2 bit is set
    const bool top_massWeight = (MassWghtInterp & 2) != 0;
    /// A non-dimensional toggle factor for only using mass weighting
    Real massWeightNVonlyToggle = 1.0_rt;
    if (MassWghtInterpVanOnly) massWeightNVonlyToggle = 0.0_rt;
    /// nonvanished height [Z ~> m]
    const Real h_nonvanished = h_nv;

    dispatch_mass_weight(do_massWeight, top_massWeight, [&](auto do_mw_c, auto top_mw_c)
    {
        constexpr bool do_mw  = decltype(do_mw_c)::value;
        constexpr bool top_mw = decltype(top_mw_c)::value;

        /// Calculate MassWt_u
        diagnose_mass_weight_Z_u<do_mw, top_mw>(u_bx, e, bathyT, SSH, dz_neglect, MassWt_u,
                                                massWeightNVonlyToggle, h_nonvanished);

        /// Calculate MassWt_v
        diagnose_mass_weight_Z_v<do_mw, top_mw>(v_bx, e, bathyT, SSH, dz_neglect, MassWt_v,
                                                massWeightNVonlyToggle, h_nonvanished);
    });
}

///
/// @brief Calculates MassWt_u, the fractional mass weighting at u-points, over bx.
///
/// @tparam do_massWeight          Indicates whether to do mass weighting.
/// @tparam top_massWeight         Indicates whether to do mass weighting the sea surface
/// @param bx                      The u-point box, [IscB:IecB, jsc:jec, kstart:kend]
/// @param p                       Interface pressures [R L2 T-2 ~> Pa].
/// @param bathyP                  The pressure at the bathymetry [R L2 T-2 ~> Pa]
/// @param P_surf                  The pressure at the ocean surface [R L2 T-2 ~> Pa]
/// @param dP_neglect              A miniscule pressure change with the same units as p_t
///                                [R L2 T-2 ~> Pa]
/// @param MassWt_u                The fractional mass weighting at u-points [nondim]
/// @param massWeightNVonlyToggle  A non-dimensional toggle factor for only using mass weighting
///                                if at least one side vanished (0 or 1) [nondim]
/// @param p_nonvanished           nonvanished pressure [R L2 T-2 ~> Pa]
///
template <bool do_massWeight, bool top_massWeight>
void diagnose_mass_weight_p_u(const Box& bx,
                              Array4<const Real> const& p,
                              Array4<const Real> const& bathyP,
                              Array4<const Real> const& P_surf,
                              const Real dP_neglect,
                              Array4<Real>       const& MassWt_u,
                              const Real massWeightNVonlyToggle,
                              const Real p_nonvanished)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// A pressure-thickness below topography [R L2 T-2 ~> Pa]
        Real hWght;
        /// Pressure-thicknesses of the columns to the left and right [R L2 T-2 ~> Pa]
        Real hL, hR;
        /// The inverse of the denominator in the weights [T4 R-2 L-4 ~> Pa-2]
        Real iDenom;

        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation
        /// of T,S along the top and bottom integrals, like thickness weighting.
        hWght = 0.0_rt;
        if constexpr (do_massWeight)
            hWght = amrex::max(0.0_rt, p(i+1,j,k)-bathyP(i,j,0), p(i,j,k)-bathyP(i+1,j,0));
        if constexpr (top_massWeight)
            hWght = amrex::max(hWght, P_surf(i,j,0)-p(i+1,j,k+1), P_surf(i+1,j,0)-p(i,j,k+1));
        /// If both sides are nonvanished, then set it back to zero.
        if (((p(i,j,k+1) - p(i,j,k)) > p_nonvanished) && ((p(i+1,j,k+1) - p(i+1,j,k)) > p_nonvanished)) {
            hWght = massWeightNVonlyToggle * hWght;
        }
        if (hWght > 0.0_rt) {
            hL = (p(i,j,k+1) - p(i,j,k)) + dP_neglect;
            hR = (p(i+1,j,k+1) - p(i+1,j,k)) + dP_neglect;
            hWght = hWght * ( ((hL-hR)/(hL+hR)) * ((hL-hR)/(hL+hR)) );
            iDenom = 1.0_rt / ( hWght*(hR + hL) + hL*hR );
            MassWt_u(i,j,k) = (hWght*hR + hWght*hL) * iDenom;
        } else {
            MassWt_u(i,j,k) = 0.0_rt;
        }
    });
}

///
/// @brief Calculates MassWt_v, the fractional mass weighting at v-points, over bx.
///
/// @tparam do_massWeight          Indicates whether to do mass weighting.
/// @tparam top_massWeight         Indicates whether to do mass weighting the sea surface
/// @param bx                      The v-point box, [isc:iec, JscB:JecB, kstart:kend]
/// @param p                       Interface pressures [R L2 T-2 ~> Pa].
/// @param bathyP                  The pressure at the bathymetry [R L2 T-2 ~> Pa]
/// @param P_surf                  The pressure at the ocean surface [R L2 T-2 ~> Pa]
/// @param dP_neglect              A miniscule pressure change with the same units as p_t
///                                [R L2 T-2 ~> Pa]
/// @param MassWt_v                The fractional mass weighting at v-points [nondim]
/// @param massWeightNVonlyToggle  A non-dimensional toggle factor for only using mass weighting
///                                if at least one side vanished (0 or 1) [nondim]
/// @param p_nonvanished           nonvanished pressure [R L2 T-2 ~> Pa]
///
template <bool do_massWeight, bool top_massWeight>
void diagnose_mass_weight_p_v(const Box& bx,
                              Array4<const Real> const& p,
                              Array4<const Real> const& bathyP,
                              Array4<const Real> const& P_surf,
                              const Real dP_neglect,
                              Array4<Real>       const& MassWt_v,
                              const Real massWeightNVonlyToggle,
                              const Real p_nonvanished)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// A pressure-thickness below topography [R L2 T-2 ~> Pa]
        Real hWght;
        /// Pressure-thicknesses of the columns to the left and right [R L2 T-2 ~> Pa]
        Real hL, hR;
        /// The inverse of the denominator in the weights [T4 R-2 L-4 ~> Pa-2]
        Real iDenom;

        /// hWght is the distance measure by which the cell is violation of
        /// hydrostatic consistency. For large hWght we bias the interpolation
        /// of T,S along the top and bottom integrals, like thickness weighting.
        hWght = 0.0_rt;
        if constexpr (do_massWeight)
            hWght = amrex::max(0.0_rt, p(i,j+1,k)-bathyP(i,j,0), p(i,j,k)-bathyP(i,j+1,0));
        if constexpr (top_massWeight)
            hWght = amrex::max(hWght, P_surf(i,j,0)-p(i,j+1,k+1), P_surf(i,j+1,0)-p(i,j,k+1));
        /// If both sides are nonvanished, then set it back to zero.
        if (((p(i,j,k+1) - p(i,j,k)) > p_nonvanished) && ((p(i,j+1,k+1) - p(i,j+1,k)) > p_nonvanished)) {
            hWght = massWeightNVonlyToggle * hWght;
        }
        if (hWght > 0.0_rt) {
            hL = (p(i,j,k+1) - p(i,j,k)) + dP_neglect;
            hR = (p(i,j+1,k+1) - p(i,j+1,k)) + dP_neglect;
            hWght = hWght * ( ((hL-hR)/(hL+hR)) * ((hL-hR)/(hL+hR)) );
            iDenom = 1.0_rt / ( hWght*(hR + hL) + hL*hR );
            MassWt_v(i,j,k) = (hWght*hR + hWght*hL) * iDenom;
        } else {
            MassWt_v(i,j,k) = 0.0_rt;
        }
    });
}

void diagnose_mass_weight_p(const Box& bxH0,
                            const Box& bxU0,
                            const Box& bxV0,
                            Array4<const Real> const& p,
                            Array4<const Real> const& bathyP,
                            Array4<const Real> const& P_surf,
                            const Real dP_neglect,
                            const int MassWghtInterp,
                            Array4<Real>       const& MassWt_u,
                            Array4<Real>       const& MassWt_v,
                            const bool MassWghtInterpVanOnly,
                            const Real p_nv)
{
    BL_PROFILE("diagnose_mass_weight_p");

    /// The first and last layers to work on, the k-range of bxH0
    const int kstart = bxH0.smallEnd(2);
    const int kend   = bxH0.bigEnd(2);

    const Box u_bx(IntVect(bxU0.smallEnd(0), bxU0.smallEnd(1), kstart),
                   IntVect(bxU0.bigEnd(0),   bxU0.bigEnd(1),   kend));
    const Box v_bx(IntVect(bxV0.smallEnd(0), bxV0.smallEnd(1), kstart),
                   IntVect(bxV0.bigEnd(0),   bxV0.bigEnd(1),   kend));

    /// Indicates whether to do mass weighting. True for odd values
    const bool do_massWeight = (MassWghtInterp & 1) != 0;
    /// Indicates whether to do mass weighting the sea surface. True if the 2 bit is set
    const bool top_massWeight = (MassWghtInterp & 2) != 0;
    /// A non-dimensional toggle factor for only using mass weighting
    /// if at least one side vanished (0 or 1) [nondim]
    Real massWeightNVonlyToggle = 1.0_rt;
    if (MassWghtInterpVanOnly) massWeightNVonlyToggle = 0.0_rt;
    /// nonvanished pressure [R L2 T-2 ~> Pa]
    const Real p_nonvanished = p_nv;

    dispatch_mass_weight(do_massWeight, top_massWeight, [&](auto do_mw_c, auto top_mw_c)
    {
        constexpr bool do_mw  = decltype(do_mw_c)::value;
        constexpr bool top_mw = decltype(top_mw_c)::value;

        /// Calculate MassWt_u
        diagnose_mass_weight_p_u<do_mw, top_mw>(u_bx, p, bathyP, P_surf, dP_neglect, MassWt_u,
                                                massWeightNVonlyToggle, p_nonvanished);

        /// Calculate MassWt_v
        diagnose_mass_weight_p_v<do_mw, top_mw>(v_bx, p, bathyP, P_surf, dP_neglect, MassWt_v,
                                                massWeightNVonlyToggle, p_nonvanished);
    });
}

void int_density_dz_generic_plm(const Box& bxU0,
                                const Box& bxV0,
                                const Box& bxHface,
                                Array4<const Real> const& T_t,
                                Array4<const Real> const& T_b,
                                Array4<const Real> const& S_t,
                                Array4<const Real> const& S_b,
                                Array4<const Real> const& e,
                                const Real rho_ref,
                                const Real rho_0,
                                const Real G_e,
                                const Real dz_subroundoff,
                                Array4<const Real> const& bathyT,
                                const EOS_C& EOS,
                                const bool use_stanley_eos,
                                Array4<Real>       const& dpa,
                                Array4<Real>       const& intz_dpa,
                                Array4<Real>       const& intx_dpa,
                                Array4<Real>       const& inty_dpa,
                                const int MassWghtInterp,
                                const bool use_inaccurate_form,
                                Array4<const Real> const& Z_0p,
                                const bool MassWghtInterpVanOnly,
                                const Real h_nv)
{
    BL_PROFILE("int_density_dz_generic_plm");

    if (use_stanley_eos) {
        AMREX_ABORT_LOC("int_density_dz_generic_plm: Stanley EOS not yet implemented");
    }

    const Box hface_2d(IntVect(bxHface.smallEnd(0), bxHface.smallEnd(1), 0),
                       IntVect(bxHface.bigEnd(0),   bxHface.bigEnd(1),   0));
    const Box e_bx = Box(e);
    const Box e_2d(IntVect(e_bx.smallEnd(0), e_bx.smallEnd(1), 0),
                   IntVect(e_bx.bigEnd(0),   e_bx.bigEnd(1),   0));

    /// The height at which the pressure is zero [Z ~> m]
    FArrayBox z0pres_fab(e_2d, 1, The_Async_Arena());
    Array4<Real> const z0pres = z0pres_fab.array();

    /// The product of the gravitational acceleration and reference density [R L2 Z-1 T-2 ~> Pa m-1]
    const Real GxRho = G_e * rho_0;
    if (Z_0p.p != nullptr) {
        z0pres_fab.copy<RunOn::Device>(FArrayBox(Z_0p), hface_2d);
    } else {
        z0pres_fab.setVal<RunOn::Device>(0.0_rt);
    }
    /// A non-dimensional toggle factor for near-bottom mass weighting (0 or 1) [nondim]
    Real massWeightToggle = 0.0_rt;
    /// A non-dimensional toggle factor for near-surface mass weighting (0 or 1) [nondim]
    Real TopWeightToggle = 0.0_rt;
    if ((MassWghtInterp & 1) != 0) massWeightToggle = 1.0_rt;
    if ((MassWghtInterp & 2) != 0) TopWeightToggle = 1.0_rt;
    /// A non-dimensional toggle factor for only using mass weighting
    /// if at least one side vanished (0 or 1) [nondim]
    Real massWeightNVonlyToggle = 1.0_rt;
    if (MassWghtInterpVanOnly) massWeightNVonlyToggle = 0.0_rt;
    /// nonvanished height [Z ~> m]
    const Real h_nonvanished = h_nv;
    /// Pass rho_ref to the equation of state for more accurate calculation
    /// of density anomalies.
    const bool use_rho_ref = !use_inaccurate_form;

    /// 1. Compute vertical integrals
    generic_plm_update_dpa(bxHface, T_t, T_b, S_t, S_b, e, z0pres, dpa, intz_dpa, GxRho, G_e, use_rho_ref,
                           use_stanley_eos, rho_ref, EOS);

    /// 2. Compute horizontal integrals in the x direction
    if (intx_dpa.p != nullptr) {
        generic_plm_update_intx_dpa(bxU0, T_t, T_b, S_t, S_b, e, bathyT, z0pres, dpa, intx_dpa, GxRho, G_e,
                                    dz_subroundoff, massWeightToggle, TopWeightToggle, massWeightNVonlyToggle,
                                    h_nonvanished, use_rho_ref, use_stanley_eos, rho_ref, EOS);
    }

    /// 3. Compute horizontal integrals in the y direction
    if (inty_dpa.p != nullptr) {
        generic_plm_update_inty_dpa(bxV0, T_t, T_b, S_t, S_b, e, bathyT, z0pres, dpa, inty_dpa, GxRho, G_e,
                                    dz_subroundoff, massWeightToggle, TopWeightToggle, massWeightNVonlyToggle,
                                    h_nonvanished, use_rho_ref, use_stanley_eos, rho_ref, EOS);
    }
}

void int_density_dz_tr(const Box& bxH0,
                       const Box& bxQ0,
                       const Box& bxU0,
                       const Box& bxV0,
                       const Box& bxHface,
                       Array4<const Real> const& T,
                       Array4<const Real> const& S,
                       Array4<const Real> const& e,
                       const Real rho_ref,
                       const Real rho_0,
                       const Real G_e,
                       const EOS_C& EOS,
                       Array4<Real>       const& dpa,
                       Array4<Real>       const& intz_dpa,
                       Array4<Real>       const& intx_dpa,
                       Array4<Real>       const& inty_dpa,
                       Array4<const Real> const& bathyT,
                       Array4<const Real> const& SSH,
                       const Real dz_neglect,
                       const int MassWghtInterp,
                       Array4<const Real> const& Z_0p,
                       const bool MassWghtInterpVanOnly,
                       const Real h_nv)
{
    BL_PROFILE("int_density_dz_tr");

    if (EOS.EOS_quadrature) {
        int_density_dz_generic_pcm(bxH0, bxQ0, bxHface, T, S, e, rho_ref, rho_0, G_e, EOS, dpa, intz_dpa,
                                   intx_dpa, inty_dpa, bathyT, SSH, dz_neglect, MassWghtInterp, false, Z_0p,
                                   MassWghtInterpVanOnly, h_nv);
    } else {
        analytic_int_density_dz(bxH0, bxU0, bxV0, bxHface, T, S, e, rho_ref, rho_0, G_e, EOS, dpa, intz_dpa,
                                intx_dpa, inty_dpa, bathyT, SSH, dz_neglect, MassWghtInterp, Z_0p);
    }
}

void int_specific_vol_dp_tr(const Box& bxH0,
                            const Box& bxQ0,
                            const Box& bxU0,
                            const Box& bxV0,
                            const Box& bxHdza,
                            Array4<const Real> const& T,
                            Array4<const Real> const& S,
                            Array4<const Real> const& p,
                            const Real alpha_ref,
                            const EOS_C& EOS,
                            Array4<Real>       const& dza,
                            Array4<Real>       const& intp_dza,
                            Array4<Real>       const& intx_dza,
                            Array4<Real>       const& inty_dza,
                            Array4<const Real> const& bathyP,
                            Array4<const Real> const& P_surf,
                            const Real dP_tiny,
                            const int MassWghtInterp,
                            const bool MassWghtInterpVanOnly,
                            const Real p_nv)
{
    BL_PROFILE("int_specific_vol_dp_tr");

    if (EOS.EOS_quadrature) {
        int_spec_vol_dp_generic_pcm(bxH0, bxQ0, bxHdza, T, S, p, alpha_ref, EOS, dza, intp_dza, intx_dza,
                                    inty_dza, bathyP, P_surf, dP_tiny, MassWghtInterp, MassWghtInterpVanOnly, p_nv);
    } else {
        analytic_int_specific_vol_dp(bxH0, bxQ0, bxU0, bxV0, bxHdza, T, S, p, alpha_ref, EOS, dza, intp_dza,
                                     intx_dza, inty_dza, bathyP, P_surf, dP_tiny, MassWghtInterp);
    }
}

} // namespace MOM
