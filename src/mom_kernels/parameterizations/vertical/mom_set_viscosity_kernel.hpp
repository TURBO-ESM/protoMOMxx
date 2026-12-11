// SKILLS: 0.3.3
#pragma once
///
/// @file mom_set_viscosity_kernel.hpp
/// @brief Pointwise device helpers for the MOM6 set_viscosity module.
///
#include <AMReX_Array4.H>
#include <AMReX_Extension.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <cmath>

#include "mom_intrinsic_functions_kernel.hpp"

struct OceanOBC;          // Undefined at the moment

namespace MOM {
using amrex::Array4;
using amrex::Real;

///
/// @brief This subroutine finds a thickness-weighted value of v at the u-points.
///
/// @param v        The meridional velocity [L T-1 ~> m s-1]
/// @param h        Layer thicknesses [H ~> m or kg m-2]
/// @param i        The i-index of the u-location to work on.
/// @param j        The j-index of the u-location to work on.
/// @param k        The k-index of the u-location to work on.
/// @param mask2dCv A multiplicative mask of the v-points [nondim]
/// @param OBC      A pointer to an open boundary condition structure
/// @return The return value of v at u points points in the same units as u, i.e. [L T-1 ~> m s-1]
///         or other units.
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
Real set_v_at_u_point(Array4<const Real> const& v, Array4<const Real> const& h, int const i, int const j,
                      int const k, Array4<const Real> const& mask2dCv, [[maybe_unused]] OceanOBC* OBC) noexcept
{
    using namespace amrex::literals;

    // This subroutine finds a thickness-weighted value of v at the u-points.
    /// Masked weights used to average u onto v [H ~> m or kg m-2].
    Real hwt[2][2];

    for (int j0 = -1; j0 <= 0; ++j0) {
        for (int i0 = 0; i0 <= 1; ++i0) {
            const int i1 = i+i0 ; const int j1 = j+j0;
            hwt[i0][j0+1] = (h(i1,j1,k) + h(i1,j1+1,k)) * mask2dCv(i1,j1,0);
        }
    }

    /*
    if (OBC != nullptr) { if (OBC->number_of_segments > 0) {
        for (int j0 = -1; j0 <= 0; ++j0) {
            for (int i0 = 0; i0 <= 1; ++i0) { if (OBC->segnum_v(i+i0,j+j0,0) != 0) {
                const int i1 = i+i0 ; const int j1 = j+j0;
                if (OBC->segnum_v(i1,j1,0) > 0) { // OBC_DIRECTION_N
                    hwt[i0][j0+1] = 2.0_rt * h(i1,j1,k) * mask2dCv(i1,j1,0);
                } else if (OBC->segnum_v(i1,j1,0) < 0) { //  OBC_DIRECTION_S
                    hwt[i0][j0+1] = 2.0_rt * h(i1,j1+1,k) * mask2dCv(i1,j1,0);
                }
            }}
        }
    }}
    */

    /// The sum of the masked thicknesses [H ~> m or kg m-2].
    const Real hwt_tot = (hwt[0][0] + hwt[1][1]) + (hwt[1][0] + hwt[0][1]);
    /// The return value of v at u points [L T-1 ~> m s-1]
    Real v_at_u = 0.0_rt;
    if (hwt_tot > 0.0_rt) v_at_u =
            (((hwt[0][1] * v(i,j,k)) + (hwt[1][0] * v(i+1,j-1,k))) +
             ((hwt[1][1] * v(i+1,j,k)) + (hwt[0][0] * v(i,j-1,k)))) / hwt_tot;
    return v_at_u;
}

///
/// @brief This subroutine finds a thickness-weighted value of u at the v-points.
///
/// @param u        The zonal velocity [L T-1 ~> m s-1] or other units.
/// @param h        Layer thicknesses [H ~> m or kg m-2]
/// @param i        The i-index of the u-location to work on.
/// @param j        The j-index of the u-location to work on.
/// @param k        The k-index of the u-location to work on.
/// @param mask2dCu A multiplicative mask of the u-points [nondim]
/// @param OBC      A pointer to an open boundary condition structure
/// @return The return value of u at v points in the same units as u, i.e. [L T-1 ~> m s-1] or
///         other units.
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
Real set_u_at_v_point(Array4<const Real> const& u, Array4<const Real> const& h, int const i, int const j,
                      int const k, Array4<const Real> const& mask2dCu, [[maybe_unused]] OceanOBC* OBC) noexcept
{
    using namespace amrex::literals;

    // This subroutine finds a thickness-weighted value of u at the v-points.
    /// Masked weights used to average u onto v [H ~> m or kg m-2].
    Real hwt[2][2];

    for (int j0 = 0; j0 <= 1; ++j0) {
        for (int i0 = -1; i0 <= 0; ++i0) {
            const int i1 = i+i0 ; const int j1 = j+j0;
            hwt[i0+1][j0] = (h(i1,j1,k) + h(i1+1,j1,k)) * mask2dCu(i1,j1,0);
        }
    }

    /*
    if (OBC != nullptr) { if (OBC->number_of_segments > 0) {
        for (int j0 = 0; j0 <= 1; ++j0) {
            for (int i0 = -1; i0 <= 0; ++i0) { if (OBC->segnum_u(i+i0,j+j0,0) != 0) {
                const int i1 = i+i0 ; const int j1 = j+j0;
                if (OBC->segnum_u(i1,j1,0) > 0) { // OBC_DIRECTION_E
                    hwt[i0+1][j0] = 2.0_rt * h(i1,j1,k) * mask2dCu(i1,j1,0);
                } else if (OBC->segnum_u(i1,j1,0) < 0) { // OBC_DIRECTION_W
                    hwt[i0+1][j0] = 2.0_rt * h(i1+1,j1,k) * mask2dCu(i1,j1,0);
                }
            }}
        }
    }}
    */

    /// The sum of the masked thicknesses [H ~> m or kg m-2].
    const Real hwt_tot = (hwt[0][0] + hwt[1][1]) + (hwt[1][0] + hwt[0][1]);
    /// The return value of u at v points [L T-1 ~> m s-1]
    Real u_at_v = 0.0_rt;
    if (hwt_tot > 0.0_rt) u_at_v =
            (((hwt[1][0] * u(i,j,k)) + (hwt[0][1] * u(i-1,j+1,k))) +
             ((hwt[0][0] * u(i-1,j,k)) + (hwt[1][1] * u(i,j+1,k)))) / hwt_tot;
    return u_at_v;
}

///
/// @brief Determine the normalized open length of each interface, given the edge depths and
///        normalized volumes below each interface.
///
/// @param vol_below The volume below each interface, normalized by the full horizontal area of a
///                  velocity cell [Z ~> m]
/// @param Dp        The larger of the two depths at the edge of a velocity cell [Z ~> m]
/// @param Dm        The smaller of the two depths at the edge of a velocity cell [Z ~> m]
/// @param L         The fraction of the full cell width that is open at the depth of each
///                  interface [nondim]
/// @param i         The i-index of the velocity point
/// @param j         The j-index of the velocity point
/// @param nz        The index of the bottom layer
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void find_L_open_uniform_slope_point(Array4<const Real> const& vol_below, Real const Dp, Real const Dm,
                                     Array4<Real> const& L, int const i, int const j, int const nz) noexcept
{
    using namespace amrex::literals;

    /// The absolute value of the bottom depth slope across a cell times the cell width [Z ~> m].
    const Real slope = std::abs(Dp - Dm);
    if (slope == 0.0_rt) {
        for (int K = 0; K <= nz; ++K) L(i,j,K) = 1.0_rt;
        L(i,j,nz+1) = 0.0_rt;
    } else {
        /// The cell volume above which it is open [Z ~> m].
        const Real Vol_open = 0.5_rt*slope;
        /// The inverse of the normalized slope [Z-1 ~> m-1]
        const Real I_slope = 1.0_rt / slope;

        L(i,j,nz+1) = 0.0_rt;
        for (int K = nz; K >= 0; --K) {
            if (vol_below(i,j,K) >= Vol_open) { L(i,j,K) = 1.0_rt;
            } else {
                // With a uniformly sloping bottom, the calculation of L(K) is the solution of a simple
                // quadratic equation.
                L(i,j,K) = std::sqrt(2.0_rt*vol_below(i,j,K)*I_slope);
            }
        }
    }
}

///
/// @brief Determine the normalized open length of each interface for concave bathymetry (from the
///        ocean perspective) using trigonometric expressions.   In this case there can be two
///        separate open regions.
///
/// @param vol_below The volume below each interface, normalized by the full horizontal area of a
///                  velocity cell [Z ~> m]
/// @param D_vel     The average bottom depth at a velocity point [Z ~> m]
/// @param Dp        The larger of the two depths at the edge of a velocity cell [Z ~> m]
/// @param Dm        The smaller of the two depths at the edge of a velocity cell [Z ~> m]
/// @param L         The fraction of the full cell width that is open at the depth of each
///                  interface [nondim]
/// @param i         The i-index of the velocity point
/// @param j         The j-index of the velocity point
/// @param nz        The index of the bottom layer
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void find_L_open_concave_trigonometric_point(Array4<const Real> const& vol_below, Real const D_vel, Real const Dp,
                                             Real const Dm, Array4<Real> const& L, int const i, int const j,
                                             int const nz) noexcept
{
    using namespace amrex::literals;

    /// Rational constants [nondim]
    const Real C1_3 = 1.0_rt/3.0_rt;
    /// Rational constants [nondim]
    const Real C1_12 = 1.0_rt/12.0_rt;
    /// An irrational constant, 2/3 pi. [nondim]
    const Real C2pi_3 = 8.0_rt*std::atan(1.0_rt)/3.0_rt;

    // Each cell extends from x=-1/2 to 1/2, and has a topography
    // given by D(x) = crv*x^2 + slope*x + D_vel - crv/12.
    //crv_3 = (Dp + Dm - 2.0*D_vel) ; crv = 3.0*crv_3
    /// crv/3 [Z ~> m].
    const Real crv_3 = (Dp + Dm - (2.0_rt*D_vel));
    /// crv is the curvature of the bottom depth across a
    /// cell, times the cell width squared [Z ~> m].
    const Real crv = 3.0_rt*crv_3;
    /// The absolute value of the bottom depth slope across
    /// a cell times the cell width [Z ~> m].
    const Real slope = Dp - Dm;

    // The following "volumes" have units of vertical heights because they are normalized
    // by the full horizontal area of a velocity cell.
    /// The cell volume above which the face is fully is open [Z ~> m].
    Real Vol_open;
    /// The cell volume above which there are two separate
    /// open areas that must be integrated [Z ~> m].
    Real Vol_2_reg;

    // Calculate the volume above which the entire cell is open and the volume at which the
    // equation that is solved for L changes because there are two separate open regions.
    if (slope >= crv) {
        Vol_open = D_vel - Dm ; Vol_2_reg = Vol_open;
    } else {
        /// The slope divided by the curvature [nondim]
        const Real slope_crv = slope / crv;
        Vol_open = 0.25_rt*slope*slope_crv + C1_12*crv;
        Vol_2_reg = 0.5_rt*(slope_crv*slope_crv) * (crv - C1_3*slope);
    }
    // Define some combinations of crv & slope for later use.
    /// 24/crv [Z-1 ~> m-1].
    const Real C24_crv = 24.0_rt/crv;
    /// Combinations of crv (a) and slope (b) [Z-1 ~> m-1]
    const Real Iapb = 1.0_rt/(crv+slope);
    /// Various nondimensional ratios of crv and slope [nondim].
    const Real apb_4a = (slope+crv)/(4.0_rt*crv);
    /// Combinations of crv (a) and slope (b) [Z-1 ~> m-1]
    const Real a2x48_apb3 = (48.0_rt*(crv*crv))*(Iapb*Iapb*Iapb);
    /// Various nondimensional ratios of crv and slope [nondim].
    const Real ax2_3apb = 2.0_rt*C1_3*crv*Iapb;

    L(i,j,nz+1) = 0.0_rt;
    // Determine the normalized open length (L) at each interface.
    for (int K = nz; K >= 0; --K) {
        if (vol_below(i,j,K) >= Vol_open) { // The whole cell is open.
            L(i,j,K) = 1.0_rt;
        } else if (vol_below(i,j,K) < Vol_2_reg) {
            // In this case, there is a contiguous open region and
            //   vol_below(K) = 0.5*L^2*(slope + crv/3*(3-4L)).
            if (a2x48_apb3*vol_below(i,j,K) < 1e-8_rt) { // Could be 1e-7?
                // There is a very good approximation here for massless layers.
                //L0 = sqrt(2.0*vol_below(K)*Iapb) ; L(K) = L0*(1.0 + ax2_3apb*L0)
                /// A linear estimate of L appropriate for tiny volumes [nondim].
                const Real L0 = std::sqrt(2.0_rt*vol_below(i,j,K)*Iapb);
                L(i,j,K) = L0*(1.0_rt + (ax2_3apb*L0));
            } else {
                //L(K) = apb_4a * (1.0 - &
                //         2.0 * cos(C1_3*acos(a2x48_apb3*vol_below(K) - 1.0) - C2pi_3))
                L(i,j,K) = apb_4a * (1.0_rt -
                         2.0_rt * std::cos(C1_3*std::acos((a2x48_apb3*vol_below(i,j,K)) - 1.0_rt) - C2pi_3));
            }
            // To check the answers.
            // Vol_err = 0.5*(L(K)*L(K))*(slope + crv_3*(3.0-4.0*L(K))) - vol_below(K)
        } else { // There are two separate open regions.
            //   vol_below(K) = slope^2/4crv + crv/12 - (crv/12)*(1-L)^2*(1+2L)
            // At the deepest volume, L = slope/crv, at the top L = 1.
            //  L(K) = 0.5 - cos(C1_3*acos(1.0 - C24_crv*(Vol_open - vol_below(K))) - C2pi_3)
            /// A temporary variable [nondim]
            Real tmp_val_m1_to_p1 = 1.0_rt - C24_crv*(Vol_open - vol_below(i,j,K));
            tmp_val_m1_to_p1 = amrex::max(-1.0_rt, amrex::min(1.0_rt, tmp_val_m1_to_p1));
            L(i,j,K) = 0.5_rt - std::cos(C1_3*std::acos(tmp_val_m1_to_p1) - C2pi_3);
            // To check the answers.
            // Vol_err = Vol_open - 0.25*crv_3*(1.0+2.0*L(K)) * (1.0-L(K))**2 - vol_below(K)
        }
    } // k loop to determine L(K) in the concave case
}

///
/// @brief Determine the normalized open length of each interface for concave bathymetry (from the
///        ocean perspective) using iterative methods to solve the relevant cubic equations.   In
///        this case there can be two separate open regions.
///
/// @param vol_below The volume below each interface, normalized by the full horizontal area of a
///                  velocity cell [Z ~> m]
/// @param D_vel     The average bottom depth at a velocity point [Z ~> m]
/// @param Dp        The larger of the two depths at the edge of a velocity cell [Z ~> m]
/// @param Dm        The smaller of the two depths at the edge of a velocity cell [Z ~> m]
/// @param L         The fraction of the full cell width that is open at the depth of each
///                  interface [nondim]
/// @param i         The i-index of the velocity point
/// @param j         The j-index of the velocity point
/// @param nz        The index of the bottom layer
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void find_L_open_concave_iterative_point(Array4<const Real> const& vol_below, Real const D_vel, Real const Dp,
                                         Real const Dm, Array4<Real> const& L, int const i, int const j,
                                         int const nz) noexcept
{
    using namespace amrex::literals;

    /// Rational constants [nondim]
    const Real C1_3 = 1.0_rt / 3.0_rt;
    /// Rational constants [nondim]
    const Real C1_12 = 1.0_rt / 12.0_rt;
    /// The maximum number of iterations
    constexpr int max_itt = 10;

    // Each cell extends from x=-1/2 to 1/2, and has a topography
    // given by D(x) = crv*x^2 + slope*x + D_vel - crv/12.

    /// crv/3 [Z ~> m].
    const Real crv_3 = (Dp + Dm - 2.0_rt*D_vel);
    /// crv is the curvature of the bottom depth across a
    /// cell, times the cell width squared [Z ~> m].
    const Real crv = 3.0_rt*crv_3;
    /// The absolute value of the bottom depth slope across
    /// a cell times the cell width [Z ~> m].
    const Real slope = Dp - Dm;

    // The following "volumes" have units of vertical heights because they are normalized
    // by the full horizontal area of a velocity cell.
    /// The cell volume above which the face is fully is open [Z ~> m].
    Real Vol_open = 0.0_rt;
    /// The cell volume above which there are two separate
    /// open areas that must be integrated [Z ~> m].
    Real Vol_2_reg = 0.0_rt;
    /// The value of L when vol_below is Vol_2_reg [nondim]
    Real L_2_reg = 0.0_rt;
    /// The volume at which there is an inflection point in the expression
    /// relating L to vol_err when there is a single open region [Z ~> m]
    Real vol_inflect_1 = 0.0_rt;
    /// The volume at which there is an inflection point in the expression
    /// relating L to vol_err when there are two open regions [Z ~> m]
    Real vol_inflect_2 = 0.0_rt;
    /// The value of L that sits at an inflection point in the expression
    /// relating L to vol_err when there is a single open region [nondim]
    Real L_inflect_1 = 0.0_rt;
    /// Maximum bound on the solution for L for an interface [nondim]
    Real L_max;
    /// Minimum bound on the solution for L for an interface [nondim]
    Real L_min;
    /// The difference between the volume below an interface for a given value
    /// of L and the target value [Z ~> m]
    Real vol_err;
    /// The partial derivative of the volume below with L [Z ~> m]
    Real dVol_dL;
    /// The value of vol_err when L is L_max [Z ~> m]
    Real vol_err_max;

    // The following combinations of slope and crv are reused across layers, and hence are pre-calculated
    // for efficiency.  All are non-negative.
    /// The slope divided by the curvature [nondim]
    Real slope_crv = 0.0_rt;
    // These are only used if the slope exceeds or matches the curvature.
    /// The slope minus the curvature [Z ~> m]
    Real smc = 0.0_rt;
    /// 3 times the curvature minus the slope [Z ~> m]
    Real C3c_m_s = 0.0_rt;
    /// The inverse of 3 times the curvature minus the slope [Z-1 ~> m-1]
    Real I_3c_m_s = 0.0_rt;
    // These are only used if the curvature exceeds the slope.
    /// The inverse of a quarter of the curvature [Z-1 ~> m-1]
    Real C4_crv = 0.0_rt;
    /// The slope times the difference between the curvature and slope
    /// divided by the curvature [Z ~> m]
    Real sxcms_c = 0.0_rt;
    /// A quarter of the slope squared divided by the curvature [Z ~> m]
    Real slope2_4crv = 0.0_rt;
    /// The inverse of 3 times the slope minus the curvature [Z-1 ~> m-1]
    Real I_3s_m_c = 0.0_rt;
    /// 3 times the slope minus the curvature [Z ~> m]
    Real C3s_m_c = 0.0_rt;

    // Calculate the volume above which the entire cell is open and the volume at which the
    // equation that is solved for L changes because there are two separate open regions.
    if (slope >= crv) {
        Vol_open = D_vel - Dm ; Vol_2_reg = Vol_open;
        L_2_reg = 1.0_rt;
        if (crv + slope >= 4.0_rt*crv) {
            L_inflect_1 = 1.0_rt ; vol_inflect_1 = Vol_open;
        } else {
            slope_crv = slope / crv;
            L_inflect_1 = 0.25_rt + 0.25_rt*slope_crv;
            vol_inflect_1 = 0.25_rt*C1_12 * (((slope_crv + 1.0_rt)*(slope_crv + 1.0_rt)) * (slope + crv));
        }
        // Precalculate some combinations of crv & slope for later use.
        smc = slope - crv;
        C3c_m_s = 3.0_rt*crv - slope;
        if (C3c_m_s > 2.0_rt*smc) I_3c_m_s = 1.0_rt / C3c_m_s;
    } else {
        slope_crv = slope / crv;
        Vol_open = 0.25_rt*slope*slope_crv + C1_12*crv;
        Vol_2_reg = 0.5_rt*(slope_crv*slope_crv) * (crv - C1_3*slope);
        L_2_reg = slope_crv;

        // The inflection point is useful to know because below the inflection point
        // Newton's method converges monotonically from above and conversely above it.
        // These are the inflection point values of L and vol_below with a single open segment.
        vol_inflect_1 = 0.25_rt*C1_12 * (((slope_crv + 1.0_rt)*(slope_crv + 1.0_rt)) * (slope + crv));
        L_inflect_1 = 0.25_rt + 0.25_rt*slope_crv;
        // These are the inflection point values of L and vol_below when there are two open segments.
        // Vol_inflect_2 = Vol_open - 0.125 * crv_3, which is equivalent to:
        vol_inflect_2 = 0.25_rt*slope*slope_crv + 0.125_rt*crv_3;
        // Precalculate some combinations of crv & slope for later use.
        C4_crv = 4.0_rt / crv;
        slope2_4crv = 0.25_rt * slope * slope_crv;
        sxcms_c = slope_crv*(crv - slope);
        C3s_m_c = 3.0_rt*slope - crv;
        if (C3s_m_c > 2.0_rt*sxcms_c) I_3s_m_c = 1.0_rt / C3s_m_c;
    }
    // Define some combinations of crv & slope for later use.
    /// The inverse of the sum of crv and slope [Z-1 ~> m-1]
    const Real Icrvpslope = 1.0_rt / (crv+slope);

    L(i,j,nz+1) = 0.0_rt;
    // Determine the normalized open length (L) at each interface.
    for (int K = nz; K >= 0; --K) {
        /// The volume below this interface [Z ~> m]
        const Real vb = vol_below(i,j,K);
        if (vb >= Vol_open) { // The whole cell is open.
            L(i,j,K) = 1.0_rt;
        } else if (vb < Vol_2_reg) {
            // In this case, there is a single contiguous open region from x=1/2-L to 1/2.
            // Changing the horizontal variable in the expression from D(x) to D(L) gives:
            //   x(L) = 1/2 - L
            //   D(L) = crv*(0.5 - L)^2 + slope*(0.5 - L) + D_vel - crv/12
            //   D(L) = crv*L^2 - crv*L + crv/4 + slope*(1/2 - L) + D_vel - crv/12
            //   D(L) = crv*L^2 - (slope+crv)*L + slope/2 + D_vel + crv/6
            //   D(0) = slope/2 + D_vel + crv/6 = (Dp - Dm)/2 + D_vel + (Dp + Dm - 2*D_vel)/2 = Dp
            //   D(1) = crv - slope - crv + slope/2 + Dvel + crv/6 = D_vel - slope/2 + crv/6 = Dm
            //
            //   vol_below = integral(y = 0 to L) D(y) dy - L * D(L)
            //             = crv/3*L^3 - (slope+crv)/2*L^2 + (slope/2 + D_vel + crv/6)*L -
            //                    (crv*L^2 - (slope+crv)*L + slope/2 + D_vel + crv/6) * L
            //             = -2/3 * crv * L^3 + 1/2 * (slope+crv) * L^2
            //   vol_below(K) = 0.5*L(K)**2*(slope + crv_3*(3-4*L(K)))
            // L(K) is between L(K+1) and slope_crv.
            L_max = amrex::min(L_2_reg, 1.0_rt);
            if (vb <= vol_inflect_1) L_max = amrex::min(L_max, L_inflect_1);

            L_min = L(i,j,K+1);
            if (vb >= vol_inflect_1) L_min = amrex::max(L_min, L_inflect_1);

            // Ignoring the cubic term gives an under-estimate but is very accurate for near bottom
            // layers, so use this as a potential floor.
            if (2.0_rt*vb*Icrvpslope > L_min*L_min) L_min = std::sqrt(2.0_rt*vb*Icrvpslope);

            // Start with L_min in most cases.
            L(i,j,K) = L_min;

            if (vb <= vol_inflect_1) {
                // Starting with L_min below L_inflect_1, only the first overshooting iteration of Newton's
                // method needs bounding.
                L(i,j,K) = L_min;
                vol_err = 0.5_rt*(L(i,j,K)*L(i,j,K)) * (slope + crv*(1.0_rt - 4.0_rt*C1_3*L(i,j,K))) - vb;
                // If vol_err is 0 or positive (perhaps due to roundoff in L(K+1)), L_min is already the best solution.
                if (vol_err < 0.0_rt) {
                    dVol_dL = L(i,j,K) * (slope + crv*(1.0_rt - 2.0_rt*L(i,j,K)));
                    if (L(i,j,K)*dVol_dL > vol_err + L_max*dVol_dL) {
                        L(i,j,K) = L_max;
                    } else {
                        L(i,j,K) = L(i,j,K) - (vol_err / dVol_dL);
                    }

                    // Subsequent iterations of Newton's method do not need bounds.
                    for (int itt = 1; itt <= max_itt; ++itt) {
                        vol_err = 0.5_rt*(L(i,j,K)*L(i,j,K)) * (slope + crv*(1.0_rt - 4.0_rt*C1_3*L(i,j,K))) - vb;
                        dVol_dL = L(i,j,K) * (slope + crv*(1.0_rt - 2.0_rt*L(i,j,K)));
                        if (std::abs(vol_err) < amrex::max(1.0e-15_rt*L(i,j,K), 1.0e-25_rt)*dVol_dL) break;
                        L(i,j,K) = L(i,j,K) - (vol_err / dVol_dL);
                    }
                }
            } else { // (vol_below(K) > vol_inflect_1)
                // Iteration from below converges monotonically, but we need to deal with the case where we are
                // close to the peak of the topography and Newton's method mimics the convergence of bisection.

                // Evaluate the error when L(K) = L_min as a possible first guess.
                L(i,j,K) = L_min;
                vol_err = 0.5_rt*(L(i,j,K)*L(i,j,K)) * (slope + crv*(1.0_rt - 4.0_rt*C1_3*L(i,j,K))) - vb;
                // If vol_err is 0 or positive (perhaps due to roundoff in L(K+1)), L_min is already the best solution.
                if (vol_err < 0.0_rt) {

                    // These two upper estimates deal with the possibility that this point may be near
                    // the upper extrema, where the error term might be approximately parabolic and
                    // Newton's method would converge slowly like simple bisection.
                    if (slope < crv) {
                        // if ((L_2_reg - L_min)*(3.0*slope - crv) > 2.0*slope_crv*(crv-slope)) then
                        if ((L_2_reg - L_min)*C3s_m_c > 2.0_rt*sxcms_c) {
                            // There is a decent upper estimate of L from the approximate quadratic equation found
                            // by examining the error expressions at L ~= L_2_reg and ignoring the cubic term.
                            L_max = (slope_crv*(2.0_rt*slope) - std::sqrt(sxcms_c*sxcms_c +
                                     2.0_rt*C3s_m_c*(Vol_2_reg - vb)) ) * I_3s_m_c;
                            // The line above is equivalent to:
                            // L_max = (slope_crv*(2.0*slope) - sqrt(slope_crv**2*(crv-slope)**2 + &
                            //          2.0*(3.0*slope - crv)*(Vol_2_reg - vol_below(K))) ) / &
                            //                      (3.0*slope - crv)
                        } else {
                            L_max = slope_crv;
                        }
                    } else { // (slope >= crv)
                        if ((1.0_rt - L_min)*C3c_m_s > 2.0_rt*smc) {
                            // There is a decent upper estimate of L from the approximate quadratic equation found
                            // by examining the error expressions at L ~= 1 and ignoring the cubic term.
                            L_max = ( 2.0_rt*crv - std::sqrt(smc*smc + 2.0_rt*C3c_m_s * (Vol_open - vb)) ) * I_3c_m_s;
                            // The line above is equivalent to:
                            // L_max = ( 2.0*crv - sqrt((slope - crv)**2 + &
                            //           2.0*(3.0*crv - slope) * (Vol_open - vol_below(K))) ) / &
                            //             (3.0*crv - slope)
                        } else {
                            L_max = 1.0_rt;
                        }
                    }
                    vol_err_max = 0.5_rt*(L_max*L_max) * (slope + crv*(1.0_rt - 4.0_rt*C1_3*L_max)) - vb;
                    if ((vol_err_max < std::abs(vol_err)) && (L_max < 1.0_rt)) {
                        // Start with 1 bounded Newton's method step from L_max
                        dVol_dL = L_max * (slope + crv*(1.0_rt - 2.0_rt*L_max));
                        L(i,j,K) = amrex::max(L_min, L_max - (vol_err_max / dVol_dL) );
                    // else ! Could use the fact that Vol_err is known to take an iteration?
                    }

                    // Subsequent iterations of Newton's method do not need bounds.
                    for (int itt = 1; itt <= max_itt; ++itt) {
                        vol_err = 0.5_rt*(L(i,j,K)*L(i,j,K)) * (slope + crv*(1.0_rt - 4.0_rt*C1_3*L(i,j,K))) - vb;
                        dVol_dL = L(i,j,K) * (slope + crv*(1.0_rt - 2.0_rt*L(i,j,K)));
                        if (std::abs(vol_err) < amrex::max(1.0e-15_rt*L(i,j,K), 1.0e-25_rt)*dVol_dL) break;
                        L(i,j,K) = L(i,j,K) - (vol_err / dVol_dL);
                    }
                }

            }

            // To check the answers.
            // Vol_err = 0.5*(L(K)*L(K))*(slope + crv_3*(3.0-4.0*L(K))) - vol_below(K)
        } else { // There are two separate open regions.
            //   vol_below(K) = slope^2/(4*crv) + crv/12 - (crv/12)*(1-L)^2*(1+2L)
            // At the deepest volume, L = slope/crv, at the top L = 1.

            if (vb <= vol_inflect_2) {
                // Newton's Method would converge monotonically from above, but overshoot from below.
                L_min = amrex::max(L(i,j,K+1), L_2_reg); // L_2_reg = slope_crv
                // This under-estimate of L(K) is accurate for L ~= slope_crv:
                if ((4.0_rt*vb - slope*slope_crv) > (crv + 2.0_rt*C1_3*slope)*(L_min*L_min))
                    L_min = amrex::max(L_min, std::sqrt((4.0_rt*vb - slope*slope_crv) / (crv + 2.0_rt*C1_3*slope)));
                L_max = 0.5_rt; // = L_inflect_2

                // Starting with L_min below L_inflect_2, only the first overshooting iteration of Newton's
                // method needs bounding.
                L(i,j,K) = L_min;
                vol_err = crv_3*(L(i,j,K)*L(i,j,K))*( 0.75_rt - 0.5_rt*L(i,j,K) ) + (slope2_4crv - vb);

                // If vol_err is 0 or positive (perhaps due to roundoff in L(K+1)), L_min is already the best solution.
                if (vol_err < 0.0_rt) {
                    dVol_dL = 0.5_rt*crv * (L(i,j,K) * (1.0_rt - L(i,j,K)));
                    if (L(i,j,K)*dVol_dL >= vol_err + L_max*dVol_dL) {
                        L(i,j,K) = L_max;
                    } else {
                        L(i,j,K) = L(i,j,K) - (vol_err / dVol_dL);
                    }
                    // Subsequent iterations of Newton's method do not need bounds.
                    for (int itt = 1; itt <= max_itt; ++itt) {
                        vol_err = crv_3 * ((L(i,j,K)*L(i,j,K)) * (0.75_rt - 0.5_rt*L(i,j,K))) + (slope2_4crv - vb);
                        dVol_dL = 0.5_rt*crv * (L(i,j,K)*(1.0_rt - L(i,j,K)));
                        if (std::abs(vol_err) < amrex::max(1.0e-15_rt*L(i,j,K), 1.0e-25_rt)*dVol_dL) break;
                        L(i,j,K) = L(i,j,K) - (vol_err / dVol_dL);
                    }
                }
            } else { // (vol_below(K) > Vol_inflect_2)
                // Newton's Method would converge monotonically from below, but overshoots from above, and
                // we may need to deal with the case where we are close to the peak of the topography.
                L_min = amrex::max(L(i,j,K+1), 0.5_rt);
                L(i,j,K) = L_min;

                vol_err = crv_3 * ((L(i,j,K)*L(i,j,K)) * ( 0.75_rt - 0.5_rt*L(i,j,K))) + (slope2_4crv - vb);
                // If vol_err is 0 or positive (perhaps due to roundoff in L(K+1)), L(k) is already the best solution.
                if (vol_err < 0.0_rt) {
                    // This over-estimate of L(K) is accurate for L ~= 1:
                    L_max = 1.0_rt - std::sqrt( (Vol_open - vb) * C4_crv );
                    vol_err_max = crv_3 * ((L_max*L_max) * ( 0.75_rt - 0.5_rt*L_max)) + (slope2_4crv - vb);
                    if ((vol_err_max < std::abs(vol_err)) && (L_max < 1.0_rt)) {
                        // Start with 1 bounded Newton's method step from L_max
                        dVol_dL = 0.5_rt*crv * (L_max * (1.0_rt - L_max));
                        L(i,j,K) = amrex::max(L_min, L_max - (vol_err_max / dVol_dL) );
                    // else ! Could use the fact that Vol_err is known to take an iteration?
                    }

                    // Subsequent iterations of Newton's method do not need bounds.
                    for (int itt = 1; itt <= max_itt; ++itt) {
                        vol_err = crv_3 * ((L(i,j,K)*L(i,j,K)) * ( 0.75_rt - 0.5_rt*L(i,j,K))) + (slope2_4crv - vb);
                        dVol_dL = 0.5_rt*crv * (L(i,j,K) * (1.0_rt - L(i,j,K)));
                        if (std::abs(vol_err) < amrex::max(1.0e-15_rt*L(i,j,K), 1.0e-25_rt)*dVol_dL) break;
                        L(i,j,K) = L(i,j,K) - (vol_err / dVol_dL);
                    }
                }
            }

        }
    } // k loop to determine L(K) in the concave case
}

///
/// @brief Test the validity the normalized open lengths of each interface for concave bathymetry
///        (from the ocean perspective) by evaluating and returing the relevant cubic equations.
///
/// @param vol_below The volume below each interface, normalized by the full horizontal area of a
///                  velocity cell [Z ~> m]
/// @param D_vel     The average bottom depth at a velocity point [Z ~> m]
/// @param Dp        The larger of the two depths at the edge of a velocity cell [Z ~> m]
/// @param Dm        The smaller of the two depths at the edge of a velocity cell [Z ~> m]
/// @param L         The fraction of the full cell width that is open at the depth of each
///                  interface [nondim]
/// @param vol_err   The difference between vol_below and the value obtained from using L in the
///                  cubic equation [Z ~> m]
/// @param i         The i-index of the velocity point
/// @param j         The j-index of the velocity point
/// @param nz        The index of the bottom layer
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void test_L_open_concave_point(Array4<const Real> const& vol_below, Real const D_vel, Real const Dp, Real const Dm,
                               Array4<const Real> const& L, Array4<Real> const& vol_err, int const i, int const j,
                               int const nz) noexcept
{
    using namespace amrex::literals;

    /// Rational constants [nondim]
    const Real C1_3 = 1.0_rt / 3.0_rt;
    /// Rational constants [nondim]
    const Real C1_12 = 1.0_rt / 12.0_rt;

    // Each cell extends from x=-1/2 to 1/2, and has a topography
    // given by D(x) = crv*x^2 + slope*x + D_vel - crv/12.

    /// crv/3 [Z ~> m].
    const Real crv_3 = (Dp + Dm - 2.0_rt*D_vel);
    /// crv is the curvature of the bottom depth across a
    /// cell, times the cell width squared [Z ~> m].
    const Real crv = 3.0_rt*crv_3;
    /// The absolute value of the bottom depth slope across
    /// a cell times the cell width [Z ~> m].
    const Real slope = Dp - Dm;

    // The following "volumes" have units of vertical heights because they are normalized
    // by the full horizontal area of a velocity cell.
    /// The cell volume above which the face is fully is open [Z ~> m].
    Real Vol_open;
    /// The value of L when vol_below is Vol_2_reg [nondim]
    Real L_2_reg;
    /// The slope divided by the curvature [nondim]
    Real slope_crv;

    // Calculate the volume above which the entire cell is open and the volume at which the
    // equation that is solved for L changes because there are two separate open regions.
    if (slope >= crv) {
        Vol_open = D_vel - Dm;
        L_2_reg = 1.0_rt;
        if (crv + slope >= 4.0_rt*crv) {
            slope_crv = 1.0_rt;
        } else {
            slope_crv = slope / crv;
        }
    } else {
        slope_crv = slope / crv;
        Vol_open = 0.25_rt*slope*slope_crv + C1_12*crv;
        L_2_reg = slope_crv;
    }
    /// A quarter of the slope squared divided by the curvature [Z ~> m]
    const Real slope2_4crv = 0.25_rt * slope * slope_crv;

    // Determine the volume error based on the normalized open length (L) at each interface.
    vol_err(i,j,nz+1) = 0.0_rt;
    for (int K = nz; K >= 0; --K) {
        if (L(i,j,K) >= 1.0_rt) {
            vol_err(i,j,K) = amrex::max(Vol_open - vol_below(i,j,K), 0.0_rt);
        } else if (L(i,j,K) <= L_2_reg) {
            vol_err(i,j,K) = 0.5_rt*(L(i,j,K)*L(i,j,K)) * (slope + crv*(1.0_rt - 4.0_rt*C1_3*L(i,j,K)))
                             - vol_below(i,j,K);
        } else { // There are two separate open regions.
            vol_err(i,j,K) = crv_3 * ((L(i,j,K)*L(i,j,K)) * ( 0.75_rt - 0.5_rt*L(i,j,K))) +
                             (slope2_4crv - vol_below(i,j,K));
        }
    } // k loop to determine L(K) in the concave case
}

///
/// @brief Determine the normalized open length of each interface for convex bathymetry (from the
///        ocean perspective) using Newton's method iterations.  In this case there is a single
///        open region with the minimum depth at one edge of the cell.
///
/// @param vol_below      The volume below each interface, normalized by the full horizontal area
///                       of a velocity cell [Z ~> m]
/// @param D_vel          The average bottom depth at a velocity point [Z ~> m]
/// @param Dp             The larger of the two depths at the edge of a velocity cell [Z ~> m]
/// @param Dm             The smaller of the two depths at the edge of a velocity cell [Z ~> m]
/// @param L              The fraction of the full cell width that is open at the depth of each
///                       interface [nondim]
/// @param i              The i-index of the velocity point
/// @param j              The j-index of the velocity point
/// @param nz             The index of the bottom layer
/// @param Angstrom_Z     A one-Angstrom thickness in the model depth units [Z ~> m].
/// @param dZ_subroundoff A thickness in height units that is so small that it can be added to a
///                       vertical distance of Angstrom_Z or 1e-17 m without changing it at the bit
///                       level [Z ~> m].  This is the height equivalent of H_subroundoff.
/// @param Z_to_m         A constant that translates distances in the units of depth to meters
///                       [m Z-1 ~> 1]
/// @param answer_date    The vintage of the order of arithmetic and expressions in the set
///                       viscosity calculations.  Values below 20190101 recover the answers from
///                       the end of 2018, while higher values use updated and more robust forms of
///                       the same expressions.
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void find_L_open_convex_point(Array4<const Real> const& vol_below, Real const D_vel, Real const Dp, Real const Dm,
                              Array4<Real> const& L, int const i, int const j, int const nz,
                              Real const Angstrom_Z, Real const dZ_subroundoff, Real const Z_to_m,
                              int const answer_date) noexcept
{
    using namespace amrex::literals;

    /// Rational constants [nondim]
    const Real C1_3 = 1.0_rt/3.0_rt;
    /// Rational constants [nondim]
    const Real C1_6 = 1.0_rt/6.0_rt;
    /// The maximum number of iterations
    constexpr int maxitt = 20;

    // Each cell extends from x=-1/2 to 1/2, and has a topography
    // given by D(x) = crv*x^2 + slope*x + D_vel - crv/12.
    /// crv/3 [Z ~> m].
    const Real crv_3 = (Dp + Dm - 2.0_rt*D_vel);
    /// crv is the curvature of the bottom depth across a
    /// cell, times the cell width squared [Z ~> m].
    const Real crv = 3.0_rt*crv_3;
    /// The absolute value of the bottom depth slope across
    /// a cell times the cell width [Z ~> m].
    const Real slope = Dp - Dm;

    // All of the following "volumes" have units of vertical heights because they are normalized
    // by the full horizontal area of a velocity cell.
    /// The error in the volume with the latest estimate of
    /// L, or the error for the interface below [Z ~> m].
    Real Vol_err;
    /// The volume error below which to quit iterating [Z ~> m].
    Real Vol_quit = 0.0_rt;
    /// A volume error tolerance [Z ~> m].
    Real Vol_tol;
    /// With less than Vol_direct [Z ~> m], there is a direct
    /// solution of a cubic equation for L.
    Real Vol_direct;
    /// The value of L above volume Vol_direct [nondim].
    Real L_direct;
    /// Combinations of crv (a) and slope (b) [Z-1 ~> m-1]
    [[maybe_unused]] Real Iapb;
    /// 24/crv [Z-1 ~> m-1].
    Real C24_crv;

    // Calculate the volume above which the entire cell is open and the volume at which the
    // equation that is solved for L changes because there is a direct solution.
    /// The cell volume above which the face is fully open [Z ~> m].
    const Real Vol_open = D_vel - Dm;
    if (slope >= -crv) {
        Iapb = 1.0e30_rt*Z_to_m ; if (slope+crv != 0.0_rt) Iapb = 1.0_rt/(crv+slope);
        Vol_direct = 0.0_rt ; L_direct = 0.0_rt ; C24_crv = 0.0_rt;
    } else {
        C24_crv = 24.0_rt/crv ; Iapb = 1.0_rt/(crv+slope);
        L_direct = 1.0_rt + slope/crv; // L_direct < 1 because crv < 0
        Vol_direct = -C1_6*crv*(L_direct*L_direct*L_direct);
    }
    /// Combinations of crv (a) and slope (b) [Z-1 ~> m-1]
    const Real Ibma_2 = 2.0_rt / (slope - crv);

    if (answer_date < 20190101) Vol_quit = (0.9_rt*Angstrom_Z + dZ_subroundoff);

    L(i,j,nz+1) = 0.0_rt ; Vol_err = 0.0_rt;
    // Determine the normalized open length (L) at each interface.
    for (int K = nz; K >= 0; --K) {
        if (vol_below(i,j,K) >= Vol_open) {
            L(i,j,K) = 1.0_rt;
        } else if (vol_below(i,j,K) <= Vol_direct) {
            if (answer_date < 20260501) {
                L(i,j,K) = std::pow(-0.25_rt*C24_crv*vol_below(i,j,K), C1_3);
            } else {
                L(i,j,K) = cuberoot_point(-0.25_rt*C24_crv*vol_below(i,j,K));
            }
        } else {
            // x_R is at 1/2 but x_L is in the interior & L is found by iteratively solving
            //   vol_below(K) = 0.5*L^2*(slope + crv/3*(3-4L))

            //  Vol_err = 0.5*(L(K+1)*L(K+1))*(slope + crv_3*(3.0-4.0*L(K+1))) - vol_below(K+1)
            // Change to ...
            //   if (min(vol_below(K+1) + Vol_err, vol_below(K)) <= Vol_direct) then ?
            /// The value of L above volume Vol_0 [nondim].
            Real L0;
            /// A deeper volume with known width L0 [Z ~> m].
            Real Vol_0;
            if (vol_below(i,j,K+1) + Vol_err <= Vol_direct) {
                L0 = L_direct ; Vol_0 = Vol_direct;
            } else {
                L0 = L(i,j,K+1) ; Vol_0 = vol_below(i,j,K+1) + Vol_err;
                // Change to   Vol_0 = min(vol_below(K+1) + Vol_err, vol_below(K)) ?
            }

            //   Try a relatively simple solution that usually works well
            // for massless layers.
            /// The partial derivative of volume with L squared
            /// evaluated at L=L0 [Z ~> m].
            const Real dV_dL2 = 0.5_rt*(slope+crv) - crv*L0;
            /// vol - Vol_0 [Z ~> m].
            const Real dVol = (vol_below(i,j,K)-Vol_0);
         //  dV_dL2 = 0.5*(slope+crv) - crv*L0 ; dVol = max(vol_below(K)-Vol_0, 0.0)

            /// Control flags for L(:) Newton iteration
            bool use_L0 = false;
            /// Control flags for L(:) Newton iteration
            bool do_one_L_iter = false;
            /// Numerator of curvature cubed, used to estimate
            /// accuracy of a single L(:) Newton iteration [Z5 ~> m5]
            Real curv_tol;
            if (answer_date < 20190101) {
                curv_tol = Angstrom_Z*(dV_dL2*dV_dL2)
                           * (0.25_rt * dV_dL2 * Angstrom_Z - crv * L0 * dVol);
                do_one_L_iter = (crv * crv * (dVol*dVol*dVol)) < curv_tol;
            } else {
                // The following code is more robust when GV%Angstrom_H=0, but
                // it changes answers.
                use_L0 = (dVol <= 0.0_rt);

                Vol_tol = amrex::max(0.5_rt * Angstrom_Z + dZ_subroundoff, 1e-14_rt * vol_below(i,j,K));
                Vol_quit = amrex::max(0.9_rt * Angstrom_Z + dZ_subroundoff, 1e-14_rt * vol_below(i,j,K));

                curv_tol = Vol_tol * (dV_dL2*dV_dL2)
                           * (dV_dL2 * Vol_tol - 2.0_rt * crv * L0 * dVol);
                do_one_L_iter = (crv * crv * (dVol*dVol*dVol)) < curv_tol;
            }

            if (use_L0) {
                L(i,j,K) = L0;
                Vol_err = 0.5_rt*(L(i,j,K)*L(i,j,K))*(slope + crv_3*(3.0_rt-4.0_rt*L(i,j,K))) - vol_below(i,j,K);
            } else if (do_one_L_iter) {
                // One iteration of Newton's method should give an estimate
                // that is accurate to within Vol_tol.
                L(i,j,K) = std::sqrt(L0*L0 + dVol / dV_dL2);
                Vol_err = 0.5_rt*(L(i,j,K)*L(i,j,K))*(slope + crv_3*(3.0_rt-4.0_rt*L(i,j,K))) - vol_below(i,j,K);
            } else {
                /// Upper bound on the correct value for L [nondim].
                Real L_max;
                if (dV_dL2*(1.0_rt-L0*L0) < dVol +
                    dV_dL2 * (Vol_open - vol_below(i,j,K))*Ibma_2) {
                    L_max = std::sqrt(1.0_rt - (Vol_open - vol_below(i,j,K))*Ibma_2);
                } else {
                    L_max = std::sqrt(L0*L0 + dVol / dV_dL2);
                }
                /// Lower bound on the correct value for L [nondim].
                const Real L_min = std::sqrt(L0*L0 + dVol / (0.5_rt*(slope+crv) - crv*L_max));

                /// The volume error for the lower bound on the correct value for L [Z ~> m]
                const Real Vol_err_min = 0.5_rt*(L_min*L_min)*(slope + crv_3*(3.0_rt-4.0_rt*L_min)) - vol_below(i,j,K);
                /// The volume error for the upper bound on the correct value for L [Z ~> m]
                const Real Vol_err_max = 0.5_rt*(L_max*L_max)*(slope + crv_3*(3.0_rt-4.0_rt*L_max)) - vol_below(i,j,K);
            //  if ((abs(Vol_err_min) <= Vol_quit) .or. (Vol_err_min >= Vol_err_max)) then
                if (std::abs(Vol_err_min) <= Vol_quit) {
                    L(i,j,K) = L_min ; Vol_err = Vol_err_min;
                } else {
                    L(i,j,K) = std::sqrt(((L_min*L_min)*Vol_err_max - (L_max*L_max)*Vol_err_min) /
                                         (Vol_err_max - Vol_err_min));
                    for (int itt = 1; itt <= maxitt; ++itt) {
                        Vol_err = 0.5_rt*(L(i,j,K)*L(i,j,K))*(slope + crv_3*(3.0_rt-4.0_rt*L(i,j,K)))
                                  - vol_below(i,j,K);
                        if (std::abs(Vol_err) <= Vol_quit) break;
                        // Take a Newton's method iteration. This equation has proven
                        // robust enough not to need bracketing.
                        L(i,j,K) = L(i,j,K) - Vol_err / (L(i,j,K)* (slope + crv - 2.0_rt*crv*L(i,j,K)));
                        // This would be a Newton's method iteration for L^2:
                        //   L(K) = sqrt(L(K)*L(K) - Vol_err / (0.5*(slope+crv) - crv*L(K)))
                    }
                } // end of iterative solver
            } // end of 1-boundary alternatives.
        } // end of 0, 1- and 2- boundary cases.
    } // k loop to determine L(K) in the convex case
}

} // namespace MOM
