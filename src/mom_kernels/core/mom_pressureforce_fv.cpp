// SKILLS: 0.3.3
///
/// @file mom_pressureforce_fv.cpp
/// @brief Box-level AMReX kernels for the MOM6 finite volume pressure gradient (integrated by
///        quadrature or analytically).
///
#include <AMReX.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>
#include <AMReX_IArrayBox.H>
#include <AMReX_Math.H>

#include "mom_pressureforce_fv.hpp"
#include "mom_density_integrals.hpp"
#include "mom_pressureforce_mont.hpp"
#include "mom_tidal_forcing.hpp"
#include "mom_eos_wright.hpp"
#include "mom_eos_wright_full.hpp"
#include "mom_eos_wright_red.hpp"

#include <string>

/// @brief Abort with @p msg annotated by the source file and line number.
/// @param msg Message to report before aborting.
#define AMREX_ABORT_LOC(msg) \
	amrex::Abort(std::string(msg) + " [" + __FILE__ + ":" + std::to_string(__LINE__) + "]")

using namespace amrex;
using namespace amrex::literals;

namespace MOM {

/// A rational constant [nondim]
constexpr Real C1_90 = 1.0_rt/90.0_rt;

///
/// @brief Replaces the T & S of any layers that are lighter than the buffer layer with the
///        properties of the buffer layer.
///
/// @tparam form     The equation of state to use
/// @param bx        The h-points beside the faces in the interior layers, in a single layer
/// @param klo       The topmost interior layer
/// @param khi       The bottommost interior layer
/// @param kmb       The index of the buffer layer
/// @param T         The potential temperature [C ~> degC].
/// @param S         The salinity [S ~> ppt].
/// @param P_Ref     The pressure used to calculate the coordinate density [R L2 T-2 ~> Pa]
/// @param Rlay      The target coordinate value (potential density) in each layer [R ~> kg m-3].
/// @param EOS       Equation of state structure
/// @param dc        The parameters of the Wright equations of state
/// @param T_tmp     Temporary array of temperatures where layers that are lighter than the mixed
///                  layer have the mixed layer's properties [C ~> degC].
/// @param S_tmp     Temporary array of salinities where layers that are lighter than the mixed
///                  layer have the mixed layer's properties [S ~> ppt].
///
template <int form>
void PFV_isop_TS(const Box& bx,
                       const int klo,
                       const int khi,
                       const int kmb,
                       Array4<const Real> const& T,
                       Array4<const Real> const& S,
                       const Real P_Ref,
                       Array4<const Real> const& Rlay,
                       const EOS_C& EOS,
                       const EOS_density_coeffs& dc,
                       Array4<Real>       const& T_tmp,
                       Array4<Real>       const& S_tmp)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        /// The coordinate potential density in the deepest variable density near-surface layer
        /// [R ~> kg m-3].
        const Real Rho_cv_BL = calculate_density_point<form, false>(T(i,j,kmb), S(i,j,kmb), P_Ref, 0.0_rt,
                                                                    EOS, dc);

        for (int k = klo; k <= khi; ++k) {
            if (Rlay(k,0,0) < Rho_cv_BL) {
                T_tmp(i,j,k) = T(i,j,kmb) ; S_tmp(i,j,k) = S(i,j,kmb);
            } else {
                T_tmp(i,j,k) = T(i,j,k) ; S_tmp(i,j,k) = S(i,j,k);
            }
        }
    });
}

///
/// @brief Determines the surface density anomaly for use in the pressure gradient corrections.
///
/// @tparam form     The equation of state to use
/// @param bx        The h-points on both sides of the u and v faces, in a single layer
/// @param e         Interface height in depth units [Z ~> m].
/// @param Z_0p      The height at which the pressure used in the equation of state is 0 [Z ~> m]
/// @param T_top     Temperature of top layer used with correction_intxpa [C ~> degC]
/// @param S_top     Salinity of top layer used with correction_intxpa [S ~> ppt]
/// @param GxRho0    The gravitational acceleration times mean ocean density [R L2 Z-1 T-2 ~> Pa m-1]
/// @param rho_ref   The reference density [R ~> kg m-3].
/// @param EOS       Equation of state structure
/// @param dc        The parameters of the Wright equations of state
/// @param rho_top   Density anomaly of top layer used in calculating intx_pa_cor and inty_pa_cor
///                  [R ~> kg m-3]
///
template <int form>
void PFV_Bouss_rho_top(const Box& bx,
                       Array4<const Real> const& e,
                       Array4<const Real> const& Z_0p,
                       Array4<const Real> const& T_top,
                       Array4<const Real> const& S_top,
                       const Real GxRho0,
                       const Real rho_ref,
                       const EOS_C& EOS,
                       const EOS_density_coeffs& dc,
                       Array4<Real>       const& rho_top)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        /// P_surf_EOS here is consistent with the pressure that is used in the int_density_dz routines.
        /// The pressure at the ocean surface determined from the surface height, consistent with
        /// what is used in the density integral routines [R L2 T-2 ~> Pa]
        const Real p_surf_EOS = -GxRho0*(e(i,j,0) - Z_0p(i,j,0));
        rho_top(i,j,0) = calculate_density_point<form, true>(T_top(i,j,0), S_top(i,j,0), p_surf_EOS, rho_ref,
                                                             EOS, dc);
    });
}

///
/// @brief Sets the zonal integral of the pressure anomaly along the surface interface, attempting
///        to correct for hydrostatic variations in surface pressure under ice.
///
/// @tparam form        The equation of state to use
/// @param bx           The u-points, in a single layer
/// @param e            Interface height in depth units [Z ~> m].
/// @param pa           The pressure anomaly at the interface atop a layer [R L2 T-2 ~> Pa].
/// @param Z_0p         The height at which the pressure used in the equation of state is 0 [Z ~> m]
/// @param T_top        Temperature of top layer used with correction_intxpa [C ~> degC]
/// @param S_top        Salinity of top layer used with correction_intxpa [S ~> ppt]
/// @param rho_top      Density anomaly of top layer used in calculating intx_pa_cor [R ~> kg m-3]
/// @param g_Earth      The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
/// @param GxRho0       The gravitational acceleration times mean ocean density
///                     [R L2 Z-1 T-2 ~> Pa m-1]
/// @param rho_ref      The reference density [R ~> kg m-3].
/// @param EOS          Equation of state structure
/// @param dc           The parameters of the Wright equations of state
/// @param intx_pa_cor  Correction for curvature in intx_pa [R L2 T-2 ~> Pa]
/// @param intx_pa      The zonal integral of the pressure anomaly along the interface atop a layer,
///                     divided by the grid spacing [R L2 T-2 ~> Pa].
///
template <int form>
void PFV_Bouss_intx_pa_cor(const Box& bx,
                           Array4<const Real> const& e,
                           Array4<const Real> const& pa,
                           Array4<const Real> const& Z_0p,
                           Array4<const Real> const& T_top,
                           Array4<const Real> const& S_top,
                           Array4<const Real> const& rho_top,
                           const Real g_Earth,
                           const Real GxRho0,
                           const Real rho_ref,
                           const EOS_C& EOS,
                           const EOS_density_coeffs& dc,
                           Array4<Real>       const& intx_pa_cor,
                           Array4<Real>       const& intx_pa)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        intx_pa_cor(i,j,0) = 0.0_rt;
        /// The change in surface geopotential height between adjacent cells [L2 T-2 ~> m2 s-2]
        const Real dz_geo_sfc = g_Earth * (e(i+1,j,0)-e(i,j,0));
        if ((dz_geo_sfc * rho_ref - (pa(i+1,j,0)-pa(i,j,0)))*dz_geo_sfc > 0.0_rt) {
            /// The pressure/depth relationship has a positive implied density given by
            ///   rho_implied = rho_ref - (pa(i+1,j,1)-pa(i,j,1)) / dz_geo_sfc
            if (-dz_geo_sfc * (pa(i+1,j,0)-pa(i,j,0)) >
                0.25_rt*((rho_top(i+1,j,0)+rho_top(i,j,0))-2.0_rt*rho_ref) * (dz_geo_sfc*dz_geo_sfc)) {
                /// The pressure difference is at least half the size of the difference expected by hydrostatic
                /// balance.  This test gets rid of pressure differences that are small, e.g. open ocean.
                /// Use 5 point quadrature to calculate intxpa
                /// Temperatures at five quadrature points [C ~> degC]
                Real T5[5];
                /// Salinities at five quadrature points [S ~> ppt]
                Real S5[5];
                /// Full pressures at five quadrature points for use with the equation of state
                /// [R L2 T-2 ~> Pa]
                Real p5[5];
                /// Densities at five quadrature points [R ~> kg m-3]
                Real r5[5];
                T5[0] = T_top(i,j,0) ; T5[4] = T_top(i+1,j,0);
                S5[0] = S_top(i,j,0) ; S5[4] = S_top(i+1,j,0);
                /// Pressure input to density EOS is consistent with the pressure used in the int_density_dz
                /// routines.
                p5[0] = -GxRho0*(e(i,j,0) - Z_0p(i,j,0));
                p5[4] = -GxRho0*(e(i+1,j,0) - Z_0p(i,j,0));
                for (int m = 1; m <= 3; ++m) {
                    /// A weighting factor [nondim]
                    const Real wt_R = 0.25_rt*Real(m);
                    T5[m] = T5[0] + (T5[4]-T5[0])*wt_R;
                    S5[m] = S5[0] + (S5[4]-S5[0])*wt_R;
                    p5[m] = p5[0] + (p5[4]-p5[0])*wt_R;
                }
                for (int m = 0; m < 5; ++m) {
                    r5[m] = calculate_density_point<form, true>(T5[m], S5[m], p5[m], rho_ref, EOS, dc);
                }

                /// Use a trapezoidal rule integral of the hydrostatic equation to determine the pressure
                /// anomalies at 5 equally spaced points along the interface, and then use Boole's rule
                /// quadrature to find the integrated correction to the integral of pressure along the
                /// interface.  The derivation for this expression is shown below in the y-direction version.
                intx_pa_cor(i,j,0) = C1_90 * (4.75_rt*(r5[4]-r5[0]) + 5.5_rt*(r5[3]-r5[1])) * dz_geo_sfc;
                /// Note that (4.75 + 5.5/2) / 90 = 1/12, so this is consistent with the linear result below.
            }
        }
        intx_pa(i,j,0) = 0.5_rt*(pa(i,j,0) + pa(i+1,j,0)) + intx_pa_cor(i,j,0);
    });
}

///
/// @brief Sets the meridional integral of the pressure anomaly along the surface interface,
///        attempting to correct for hydrostatic variations in surface pressure under ice.
///
/// @tparam form        The equation of state to use
/// @param bx           The v-points, in a single layer
/// @param e            Interface height in depth units [Z ~> m].
/// @param pa           The pressure anomaly at the interface atop a layer [R L2 T-2 ~> Pa].
/// @param Z_0p         The height at which the pressure used in the equation of state is 0 [Z ~> m]
/// @param T_top        Temperature of top layer used with correction_intxpa [C ~> degC]
/// @param S_top        Salinity of top layer used with correction_intxpa [S ~> ppt]
/// @param rho_top      Density anomaly of top layer used in calculating inty_pa_cor [R ~> kg m-3]
/// @param g_Earth      The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
/// @param GxRho0       The gravitational acceleration times mean ocean density
///                     [R L2 Z-1 T-2 ~> Pa m-1]
/// @param rho_ref      The reference density [R ~> kg m-3].
/// @param EOS          Equation of state structure
/// @param dc           The parameters of the Wright equations of state
/// @param inty_pa_cor  Correction for curvature in inty_pa [R L2 T-2 ~> Pa]
/// @param inty_pa      The meridional integral of the pressure anomaly along the interface atop a
///                     layer, divided by the grid spacing [R L2 T-2 ~> Pa].
///
template <int form>
void PFV_Bouss_inty_pa_cor(const Box& bx,
                           Array4<const Real> const& e,
                           Array4<const Real> const& pa,
                           Array4<const Real> const& Z_0p,
                           Array4<const Real> const& T_top,
                           Array4<const Real> const& S_top,
                           Array4<const Real> const& rho_top,
                           const Real g_Earth,
                           const Real GxRho0,
                           const Real rho_ref,
                           const EOS_C& EOS,
                           const EOS_density_coeffs& dc,
                           Array4<Real>       const& inty_pa_cor,
                           Array4<Real>       const& inty_pa)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        inty_pa_cor(i,j,0) = 0.0_rt;
        /// The change in surface geopotential height between adjacent cells [L2 T-2 ~> m2 s-2]
        const Real dz_geo_sfc = g_Earth * (e(i,j+1,0)-e(i,j,0));
        if ((dz_geo_sfc * rho_ref - (pa(i,j+1,0)-pa(i,j,0)))*dz_geo_sfc > 0.0_rt) {
            /// The pressure/depth relationship has a positive implied density
            if (-dz_geo_sfc * (pa(i,j+1,0)-pa(i,j,0)) >
                0.25_rt*((rho_top(i,j+1,0)+rho_top(i,j,0))-2.0_rt*rho_ref) * (dz_geo_sfc*dz_geo_sfc)) {
                /// The pressure difference is at least half the size of the difference expected by hydrostatic
                /// balance.  This test gets rid of pressure differences that are small, e.g. open ocean.
                /// Use 5 point quadrature to calculate intypa
                /// Temperatures at five quadrature points [C ~> degC]
                Real T5[5];
                /// Salinities at five quadrature points [S ~> ppt]
                Real S5[5];
                /// Full pressures at five quadrature points for use with the equation of state
                /// [R L2 T-2 ~> Pa]
                Real p5[5];
                /// Densities at five quadrature points [R ~> kg m-3]
                Real r5[5];
                T5[0] = T_top(i,j,0) ; T5[4] = T_top(i,j+1,0);
                S5[0] = S_top(i,j,0) ; S5[4] = S_top(i,j+1,0);
                /// Pressure input to density EOS is consistent with the pressure used in the int_density_dz
                /// routines.
                p5[0] = -GxRho0*(e(i,j,0) - Z_0p(i,j,0));
                p5[4] = -GxRho0*(e(i,j+1,0) - Z_0p(i,j,0));

                for (int m = 1; m <= 3; ++m) {
                    /// A weighting factor [nondim]
                    const Real wt_R = 0.25_rt*Real(m);
                    T5[m] = T5[0] + (T5[4]-T5[0])*wt_R;
                    S5[m] = S5[0] + (S5[4]-S5[0])*wt_R;
                    p5[m] = p5[0] + (p5[4]-p5[0])*wt_R;
                }
                for (int m = 0; m < 5; ++m) {
                    r5[m] = calculate_density_point<form, true>(T5[m], S5[m], p5[m], rho_ref, EOS, dc);
                }

                /// Use a trapezoidal rule integral of the hydrostatic equation to determine the pressure
                /// anomalies at 5 equally spaced points along the interface, and then use Boole's rule
                /// quadrature to find the integrated correction to the integral of pressure along the
                /// interface.
                inty_pa_cor(i,j,0) = C1_90 * (4.75_rt*(r5[4]-r5[0]) + 5.5_rt*(r5[3]-r5[1])) * dz_geo_sfc;

                /// The derivation of this correction follows:

                /// Make pressure curvature a difference from the linear fit of pressure between the two points
                /// (which is equivalent to taking 4 trapezoidal rule integrals of the hydrostatic equation on
                /// sub-segments), with a constant slope that is chosen so that the pressure anomalies at the
                /// two ends of the segment agree with their known values.
                /// d_geo_8 = 0.125*dz_geo_sfc
                /// dpa_subseg = 0.25*(pa5(5)-pa5(1)) + &
                ///              0.25*d_geo_8 * ((r5(5)+r5(1)) + 2.0*((r5(4)+r5(2)) + r5(3)))
                /// do m=2,4
                ///   pa5(m) = pa5(m-1) + dpa_subseg - d_geo_8*(r5(m)+r5(m-1)))
                /// enddo

                /// Explicitly finding expressions for the incremental pressures from the recursion relation
                /// above:
                /// pa5(2) = 0.25*(3.*pa5(1) + pa5(5)) + 0.25*d_geo_8 * ( (r5(5)-3.*r5(1)) + 2.0*((r5(4)-r5(2)) +
                ///          r5(3)) )
                /// ! pa5(3) = 0.5*(pa5(1) + pa5(5)) + 0.25*d_geo_8 * &
                /// !   ( (r5(5)+r5(1)) + 2.0*((r5(4)+r5(2)) + r5(3)) + &
                /// !     (r5(5)-3.*r5(1)) + 2.0*((r5(4)-r5(2)) + r5(3)) - 4.*(r5(3)+r5(2)) )
                /// pa5(3) = 0.5*(pa5(1) + pa5(5)) + d_geo_8 * (0.5*(r5(5)-r5(1)) + (r5(4)-r5(2)) )
                /// ! pa5(4) = 0.25*(pa5(1) + 3.0*pa5(5)) + 0.25*d_geo_8 * &
                /// !   (2.0*(r5(5)-r5(1)) + 4.0*(r5(4)-r5(2)) + (r5(5)+r5(1)) + &
                /// !    2.0*(r5(4)+r5(2)) + 2.0*r5(3) - 4.*(r5(4)+r5(3)))
                /// pa5(4) = 0.25*(pa5(1) + 3.0*pa5(5)) + 0.25*d_geo_8 * ( (3.*r5(5)-r5(1)) + 2.0*((r5(4)-r5(2)) -
                ///          r5(3)) )
                /// ! pa5(5) = pa5(5) + 0.25*d_geo_8 * &
                /// !     ( (3.*r5(5)-r5(1)) + 2.0*((r5(4)-r5(2)) - r5(3)) + &
                /// !      ((r5(5)+r5(1)) + 2.0*((r5(4)+r5(2)) + r5(3))) - 4.*(r5(5)+r5(4)) )
                /// pa5(5) = pa5(5)  ! As it should.

                /// From these:
                /// pa5(2) + pa5(4) = (pa5(1) + pa5(5)) + 0.25*d_geo_8 * &
                ///     ( (r5(5)-3.*r5(1)) + 2.0*((r5(4)-r5(2)) + r5(3)) + (3.*r5(5)-r5(1)) + 2.0*((r5(4)-r5(2)) -
                ///     r5(3))
                /// pa5(2) + pa5(4) = (pa5(1) + pa5(5)) + d_geo_8 * ( (r5(5)-r5(1)) + (r5(4)-r5(2)) )

                /// Get the correction from the difference between the 5-point quadrature integral of pa5 and
                /// its trapezoidal rule integral as:
                /// inty_pa_cor(i,J) = C1_90*(7.0*(pa5(1)+pa5(5)) + 32.0*(pa5(2)+pa5(4)) + 12.0*pa5(3)) -
                ///                    0.5*(pa5(1)+pa5(5)))
                /// inty_pa_cor(i,J) = C1_90*((32.0*(pa5(2)+pa5(4)) + 12.0*pa5(3)) - 38.0*(pa5(1)+pa5(5)))
                /// inty_pa_cor(i,J) = C1_90*d_geo_8 * ((32.0*( (r5(5)-r5(1)) + (r5(4)-r5(2)) ) + &
                ///                                      (6.*(r5(5)-r5(1)) + 12.0*(r5(4)-r5(2)) ))
                /// inty_pa_cor(i,J) = C1_90*d_geo_8 * ( 38.0*(r5(5)-r5(1)) + 44.0*(r5(4)-r5(2)) )
            }
        }
        inty_pa(i,j,0) = 0.5_rt*(pa(i,j,0) + pa(i,j+1,0)) + inty_pa_cor(i,j,0);
    });
}

///
/// @brief Finds the correction to an integral of the pressure anomaly along the faces from the
///        reference interfaces, taking nonlinearities in the equation of state into account.
///
/// @tparam form            The equation of state to use
/// @param bx               The velocity points, in a single layer
/// @param T_int_0          Temperatures on the reference interface on the low-index side of a
///                         velocity point [C ~> degC]
/// @param T_int_1          Temperatures on the reference interface on the high-index side of a
///                         velocity point [C ~> degC]
/// @param S_int_0          Salinities on the reference interface on the low-index side of a velocity
///                         point [S ~> ppt]
/// @param S_int_1          Salinities on the reference interface on the high-index side of a
///                         velocity point [S ~> ppt]
/// @param p_int_0          Pressures on the reference interface on the low-index side of a velocity
///                         point [R L2 T-2 ~> Pa]
/// @param p_int_1          Pressures on the reference interface on the high-index side of a
///                         velocity point [R L2 T-2 ~> Pa]
/// @param pa_nonlin        Deviations in the previous version of the integral of the pressure
///                         anomaly for the reference interface from the value that would be obtained
///                         from assuming that pressure varies linearly with depth along that
///                         interface [R L2 T-2 ~> Pa].
/// @param dgeo             The change in geopotenial height along the reference interface
///                         [L2 T-2 ~> m2 s-2]
/// @param rho_ref          The reference density [R ~> kg m-3].
/// @param EOS              Equation of state structure
/// @param dc               The parameters of the Wright equations of state
/// @param pa_cor_ri        The correction to the integral of the pressure anomaly based on the
///                         reference interface calculations [R L2 T-2 ~> Pa]
///
template <int form>
void PFV_Bouss_pa_cor_ri(const Box& bx,
                         Array4<const Real> const& T_int_0,
                         Array4<const Real> const& T_int_1,
                         Array4<const Real> const& S_int_0,
                         Array4<const Real> const& S_int_1,
                         Array4<const Real> const& p_int_0,
                         Array4<const Real> const& p_int_1,
                         Array4<const Real> const& pa_nonlin,
                         Array4<const Real> const& dgeo,
                         const Real rho_ref,
                         const EOS_C& EOS,
                         const EOS_density_coeffs& dc,
                         Array4<Real>       const& pa_cor_ri)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        /// This expression assumes that temperature and salinity vary linearly with hieght
        /// between the corners of the reference interfaces found above to get a correction to
        /// intx_pa that takes nonlinearities in the equation of state into account.
        /// It is derived from a 5 point quadrature estimate of the integral with a large-scale
        /// linear correction so that the pressures and heights match at the end-points.  It turns
        /// out that this linear correction cancels out the mid-point density anomaly.
        /// This can be used without masking because dgeo_x and intx_pa_nonlin are 0 over land.
        /// Temperatures at five quadrature points [C ~> degC]
        Real T5[5];
        /// Salinities at five quadrature points [S ~> ppt]
        Real S5[5];
        /// Full pressures at five quadrature points for use with the equation of state [R L2 T-2 ~> Pa]
        Real p5[5];
        /// Densities at five quadrature points [R ~> kg m-3]
        Real r5[5];
        T5[0] = T_int_0(i,j,0) ; S5[0] = S_int_0(i,j,0) ; p5[0] = p_int_0(i,j,0);
        T5[4] = T_int_1(i,j,0) ; S5[4] = S_int_1(i,j,0) ; p5[4] = p_int_1(i,j,0);
        T5[1] = 0.25_rt*(3.0_rt*T5[0] + T5[4]) ; T5[3] = 0.25_rt*(3.0_rt*T5[4] + T5[0]);
        T5[2] = 0.5_rt*(T5[4] + T5[0]);
        S5[1] = 0.25_rt*(3.0_rt*S5[0] + S5[4]) ; S5[3] = 0.25_rt*(3.0_rt*S5[4] + S5[0]);
        S5[2] = 0.5_rt*(S5[4] + S5[0]);
        p5[1] = 0.25_rt*(3.0_rt*p5[0] + p5[4]) ; p5[3] = 0.25_rt*(3.0_rt*p5[4] + p5[0]);
        p5[2] = 0.5_rt*(p5[4] + p5[0]);
        for (int m = 0; m < 5; ++m) {
            r5[m] = calculate_density_point<form, true>(T5[m], S5[m], p5[m], rho_ref, EOS, dc);
        }

        /// Note the consistency with the linear form below because (4.75 + 5.5/2) / 90 = 1/12
        pa_cor_ri(i,j,0) = C1_90 * (4.75_rt*(r5[4]-r5[0]) + 5.5_rt*(r5[3]-r5[1])) * dgeo(i,j,0) -
                           pa_nonlin(i,j,0);
    });
}

///
/// @brief Calculates the in situ density of the top layer.
///
/// @tparam form         The equation of state to use
/// @param bx            The points to work on, in a single layer
/// @param T             The potential temperature of the top layer [C ~> degC].
/// @param S             The salinity of the top layer [S ~> ppt].
/// @param pres          The pressure at the top of the top layer [R L2 T-2 ~> Pa].
/// @param EOS           Equation of state structure
/// @param dc            The parameters of the Wright equations of state
/// @param rho_in_situ   The in situ density [R ~> kg m-3].
///
template <int form>
void PFV_rho_in_situ(const Box& bx,
                           Array4<const Real> const& T,
                           Array4<const Real> const& S,
                           Array4<const Real> const& pres,
                           const EOS_C& EOS,
                           const EOS_density_coeffs& dc,
                           Array4<Real>       const& rho_in_situ)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        rho_in_situ(i,j,0) = calculate_density_point<form, false>(T(i,j,0), S(i,j,0), pres(i,j,0), 0.0_rt,
                                                                  EOS, dc);
    });
}

void PressureForce_FV_Bouss(const Box& bxH0,
                            const Box& bxQ0,
                            const Box& bxU0,
                            const Box& bxV0,
                            const Box& bxHface,
                            const Box& bxHbuf,
                            const Box& bxHisop,
                            const Box& bxUintf,
                            const Box& bxVintf,
                            Array4<const Real> const& h,
                            Array4<const Real> const& T,
                            Array4<const Real> const& S,
                            const Real P_Ref,
                            const EOS_C& EOS,
                            Array4<Real>       const& PFu,
                            Array4<Real>       const& PFv,
                            const Real Z_ref,
                            Array4<const Real> const& bathyT,
                            Array4<const Real> const& meanSL,
                            Array4<const Real> const& IdxCu,
                            Array4<const Real> const& IdyCv,
                            Array4<const Real> const& mask2dCu,
                            Array4<const Real> const& mask2dCv,
                            const Real g_Earth,
                            const Real Rho0,
                            const Real H_to_Z,
                            const Real Z_to_H,
                            const Real H_to_RZ,
                            const Real H_subroundoff,
                            const Real dZ_subroundoff,
                            const int nk_rho_varies,
                            Array4<const Real> const& Rlay,
                            Array4<const Real> const& g_prime,
                            const PF_FV_opts_CS_C& CS,
                            const bool have_ALE,
                            Array4<Real>       const& sal_u,
                            Array4<Real>       const& sal_v,
                            Array4<Real>       const& tides_u,
                            Array4<Real>       const& tides_v,
                            Array4<const Real> const& p_atm,
                            Array4<Real>       const& e_sal,
                            Array4<const Real> const& e_tidal_eq,
                            Array4<const Real> const& e_tidal_sal,
                            Array4<Real>       const& e_sal_and_tide,
                            Array4<Real>       const& e_sal_diag,
                            Array4<Real>       const& MassWt_u,
                            Array4<Real>       const& MassWt_v,
                            Array4<Real>       const& p_stanley,
                            Array4<Real>       const& T_t,
                            Array4<Real>       const& T_b,
                            Array4<Real>       const& S_t,
                            Array4<Real>       const& S_b,
                            Array4<Real>       const& pbce,
                            Array4<Real>       const& eta)
{
    BL_PROFILE("PressureForce_FV_Bouss");

    if (CS.use_stanley_pgf) {
        AMREX_ABORT_LOC("PressureForce_FV_Bouss: Stanley EOS not yet implemented");
    }

    /// The index of the bottom layer
    const int nz = bxH0.bigEnd(2);
    const int ie = bxH0.bigEnd(0);
    const int je = bxH0.bigEnd(1);
    const int Isq = bxQ0.smallEnd(0);
    const int Jsq = bxQ0.smallEnd(1);
    /// Vertical block size for PLM density integrals [nondim]
    int nkblock = CS.nkblock ; if (nkblock <= 0) nkblock = nz + 1;
    /// The number of layers at the top where the density does not track any target density
    const int nkmb = nk_rho_varies;

    const Box h_bx = Box(h);
    const Box PFu_bx = Box(PFu);
    const Box PFv_bx = Box(PFv);
    const auto box2d = [](int ilo, int jlo, int ihi, int jhi) {
        return Box(IntVect(ilo, jlo, 0), IntVect(ihi, jhi, 0));
    };
    const auto box3d = [](int ilo, int jlo, int klo, int ihi, int jhi, int khi) {
        return Box(IntVect(ilo, jlo, klo), IntVect(ihi, jhi, khi));
    };
    const Box hface_2d = box2d(bxHface.smallEnd(0), bxHface.smallEnd(1), bxHface.bigEnd(0), bxHface.bigEnd(1));
    const Box u_2d = box2d(bxU0.smallEnd(0), bxU0.smallEnd(1), bxU0.bigEnd(0), bxU0.bigEnd(1));
    const Box v_2d = box2d(bxV0.smallEnd(0), bxV0.smallEnd(1), bxV0.bigEnd(0), bxV0.bigEnd(1));
    const Box h_2d = box2d(h_bx.smallEnd(0), h_bx.smallEnd(1), h_bx.bigEnd(0), h_bx.bigEnd(1));
    const Box uh_2d = box2d(PFu_bx.smallEnd(0), h_bx.smallEnd(1), PFu_bx.bigEnd(0), h_bx.bigEnd(1));
    const Box hv_2d = box2d(h_bx.smallEnd(0), PFv_bx.smallEnd(1), h_bx.bigEnd(0), PFv_bx.bigEnd(1));
    const int kintf_lo = bxH0.smallEnd(2);
    /// Interfaces at the h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke+1]
    Box bxHfaceI = bxHface;
    bxHfaceI.growHi(2, 1);

    /// Interface height in depth units [Z ~> m].
    FArrayBox e_fab(box3d(h_bx.smallEnd(0), h_bx.smallEnd(1), kintf_lo, h_bx.bigEnd(0), h_bx.bigEnd(1), nz+1),
                    1, The_Async_Arena());
    Array4<Real> const e = e_fab.array();
    /// The pressure anomaly (i.e. pressure + g*RHO_0*e) at the the interface atop a layer [R L2 T-2 ~> Pa].
    FArrayBox pa_fab(e_fab.box(), 1, The_Async_Arena());
    Array4<Real> const pa = pa_fab.array();
    /// The change in pressure anomaly between the top and bottom of a layer [R L2 T-2 ~> Pa].
    FArrayBox dpa_fab(box3d(h_bx.smallEnd(0), h_bx.smallEnd(1), 0, h_bx.bigEnd(0), h_bx.bigEnd(1), nz),
                      1, The_Async_Arena());
    Array4<Real> const dpa = dpa_fab.array();
    /// The vertical integral in depth of the pressure anomaly less the pressure anomaly at the top of
    /// the layer [H R L2 T-2 ~> m Pa].
    FArrayBox intz_dpa_fab(dpa_fab.box(), 1, The_Async_Arena());
    Array4<Real> const intz_dpa = intz_dpa_fab.array();
    /// The change in intx_pa through a layer [R L2 T-2 ~> Pa].
    FArrayBox intx_dpa_fab(box3d(PFu_bx.smallEnd(0), h_bx.smallEnd(1), 0, PFu_bx.bigEnd(0), h_bx.bigEnd(1), nz),
                           1, The_Async_Arena());
    Array4<Real> const intx_dpa = intx_dpa_fab.array();
    /// The change in inty_pa through a layer [R L2 T-2 ~> Pa].
    FArrayBox inty_dpa_fab(box3d(h_bx.smallEnd(0), PFv_bx.smallEnd(1), 0, h_bx.bigEnd(0), PFv_bx.bigEnd(1), nz),
                           1, The_Async_Arena());
    Array4<Real> const inty_dpa = inty_dpa_fab.array();
    /// The zonal integral of the pressure anomaly along the interface atop a layer, divided by the
    /// grid spacing [R L2 T-2 ~> Pa].
    FArrayBox intx_pa_fab(box3d(PFu_bx.smallEnd(0), h_bx.smallEnd(1), kintf_lo,
                                PFu_bx.bigEnd(0), h_bx.bigEnd(1), nz+1), 1, The_Async_Arena());
    Array4<Real> const intx_pa = intx_pa_fab.array();
    /// The meridional integral of the pressure anomaly along the interface atop a layer, divided by
    /// the grid spacing [R L2 T-2 ~> Pa].
    FArrayBox inty_pa_fab(box3d(h_bx.smallEnd(0), PFv_bx.smallEnd(1), kintf_lo,
                                h_bx.bigEnd(0), PFv_bx.bigEnd(1), nz+1), 1, The_Async_Arena());
    Array4<Real> const inty_pa = inty_pa_fab.array();
    /// The height at which the pressure used in the equation of state is 0 [Z ~> m]
    FArrayBox Z_0p_fab(h_2d, 1, The_Async_Arena());
    Array4<Real> const Z_0p = Z_0p_fab.array();
    /// The change in geopotential thickness through a layer [L2 T-2 ~> m2 s-2].
    FArrayBox dz_geo_fab(h_2d, 1, The_Async_Arena());
    Array4<Real> const dz_geo = dz_geo_fab.array();
    /// Temperature of top layer used with correction_intxpa [C ~> degC]
    FArrayBox T_top_fab(h_2d, 1, The_Async_Arena());
    Array4<Real> const T_top = T_top_fab.array();
    /// Salinity of top layer used with correction_intxpa [S ~> ppt]
    FArrayBox S_top_fab(h_2d, 1, The_Async_Arena());
    Array4<Real> const S_top = S_top_fab.array();
    /// Temporary array of temperatures where layers that are lighter than the mixed layer have the
    /// mixed layer's properties [C ~> degC].
    FArrayBox T_tmp_fab;
    /// Temporary array of salinities where layers that are lighter than the mixed layer have the
    /// mixed layer's properties [S ~> ppt].
    FArrayBox S_tmp_fab;
    /// T_tmp, or T when no layers are replaced [C ~> degC].
    Array4<const Real> T_use;
    /// S_tmp, or S when no layers are replaced [S ~> ppt].
    Array4<const Real> S_use;

    /// A thickness that is so small it is usually lost in roundoff and can be neglected [H ~> m].
    const Real h_neglect = H_subroundoff;
    /// A minimal thickness [Z ~> m], like e.
    const Real dz_neglect = dZ_subroundoff;
    /// A small thickness considered to be vanished for mass weighting [Z ~> m]
    const Real dz_nonvanished = H_to_Z*CS.h_nonvanished;
    /// The inverse of the Boussinesq reference density [R-1 ~> m3 kg-1].
    const Real I_Rho0 = 1.0_rt / Rho0;
    /// G_Earth / Rho_0 in [L2 Z-1 T-2 R-1 ~> m4 s-2 kg-1].
    const Real G_Rho0 = g_Earth / Rho0;
    /// The gravitational acceleration times mean ocean density [R L2 Z-1 T-2 ~> Pa m-1]
    const Real GxRho0 = g_Earth * Rho0;
    /// The reference density [R ~> kg m-3].
    const Real rho_ref = CS.rho_ref;
    /// A minimal layer thickness that indicates that a layer is thick enough to usefully reestimate
    /// the pressure integral across the interface below it [H ~> m or kg m-2]
    const Real h_nonvanished = CS.h_nonvanished;
    /// A scaling of the surface pressure gradients to allow the use of a reduced gravity model [nondim].
    const Real GFS_scale = CS.GFS_scale;
    /// Rho0 used in int_density_dz_* subroutines [R ~> kg m-3]
    Real rho0_int_density;
    /// Rho0 used in set_pbce_Bouss subroutine [R ~> kg m-3]
    Real rho0_set_pbce;
    /// The gravitational acceleration times reference density [R L2 Z-1 T-2 ~> Pa m-1]
    Real GxRho_ref;
    /// The inverse of the density times the gravitational acceleration [Z T2 L-2 R-1 ~> m Pa-1]
    Real I_g_rho;

    /// If true, use the atmospheric pressure.
    const bool use_p_atm = (p_atm.p != nullptr);
    /// If true, density is calculated from T & S using an equation of state.
    const bool use_EOS = (EOS.form_of_EOS != 0);
    /// If true, use an ALE pressure reconstruction.
    bool use_ALE = false;
    if (have_ALE) use_ALE = CS.reconstruct && use_EOS;

    /// The parameters of the Wright equations of state
    EOS_density_coeffs dc;
    dc.wright      = eos_wright_coeffs();
    dc.wright_full = eos_wright_full_coeffs();
    dc.wright_red  = eos_wright_red_coeffs();

    if (CS.rho_ref_bug) {
        rho0_int_density = rho_ref;
        rho0_set_pbce = rho_ref;
        GxRho_ref = GxRho0;
        I_g_rho = 1.0_rt / (rho_ref * g_Earth);
    } else {
        rho0_int_density = Rho0;
        rho0_set_pbce = Rho0;
        GxRho_ref = g_Earth * rho_ref;
        I_g_rho = 1.0_rt / (Rho0 * g_Earth);
    }

    if (CS.do_MassWt_diag) {
        FArrayBox(MassWt_u).setVal<RunOn::Device>(0.0_rt) ; FArrayBox(MassWt_v).setVal<RunOn::Device>(0.0_rt);
    }

    ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        e(i,j,nz+1) = -bathyT(i,j,0);
    });

    /// The following two if-blocks are used to recover old answers for self-attraction and loading
    /// (SAL) and tides only. The old algorithm moves interface heights before density calculations,
    /// and therefore is incorrect without SSH_IN_EOS_PRESSURE_FOR_PGF=True (added in August 2024).
    /// See the code right after Pa calculation loop for the new algorithm.

    /// Calculate and add SAL geopotential anomaly to interface height (old answers)
    if (CS.calculate_SAL && CS.tides_answer_date<=20250131) {

        if (CS.tides_answer_date>20230630) { /// answers_date between [20230701, 20250131]
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                e(i,j,nz+1) = e(i,j,nz+1) - e_sal(i,j,0);
            });
        }

    }

    /// Calculate and add tidal geopotential anomaly to interface height (old answers)
    if (CS.tides && CS.tides_answer_date<=20250131) {

        if (CS.tides_answer_date>20230630) { /// answers_date between [20230701, 20250131]
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                e(i,j,nz+1) = e(i,j,nz+1) - (e_tidal_eq(i,j,0) + e_tidal_sal(i,j,0));
            });
        } else {  /// answers_date before 20230701
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                e(i,j,nz+1) = e(i,j,nz+1) - e_sal_and_tide(i,j,0);
            });
        }

    }

    ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        for (int k = nz; k >= 0; --k) {
            e(i,j,k) = e(i,j,k+1) + h(i,j,k)*H_to_Z;
        }
    });

    if (use_EOS) {
        if (nkmb>0) {
            /// With a bulk mixed layer, replace the T & S of any layers that are lighter than the buffer
            /// layer with the properties of the buffer layer.  These layers will be massless anyway, and
            /// it avoids any formal calculations with hydrostatically unstable profiles.
            const Box tmp_bx = box3d(h_bx.smallEnd(0), h_bx.smallEnd(1), 0, h_bx.bigEnd(0), h_bx.bigEnd(1), nz);
            T_tmp_fab.resize(tmp_bx, 1, The_Async_Arena());
            S_tmp_fab.resize(tmp_bx, 1, The_Async_Arena());
            Array4<Real> const T_tmp = T_tmp_fab.array();
            Array4<Real> const S_tmp = S_tmp_fab.array();
            T_use = T_tmp ; S_use = S_tmp;

            if (bxHbuf.ok()) {
                ParallelFor(bxHbuf, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    T_tmp(i,j,k) = T(i,j,k) ; S_tmp(i,j,k) = S(i,j,k);
                });
            }
            const Box isop_2d = box2d(bxHisop.smallEnd(0), bxHface.smallEnd(1), bxHisop.bigEnd(0),
                                      bxHface.bigEnd(1));
            dispatch_EOS_form("PressureForce_FV_Bouss", EOS.form_of_EOS, false, [&](auto form_c, auto)
            {
                constexpr int form = decltype(form_c)::value;
                PFV_isop_TS<form>(isop_2d, bxHisop.smallEnd(2), bxHisop.bigEnd(2), nkmb-1, T, S, P_Ref,
                                  Rlay, EOS, dc, T_tmp, S_tmp);
            });
        } else {
            T_use = T ; S_use = S;
        }
    }

    /// T_t, T_b, S_t and S_b were set by PressureForce_FV_pre when use_ALE and CS%Recon_Scheme is 1, 2 or 3.
    if (CS.reset_intxpa_integral && !(use_ALE && ((CS.Recon_Scheme == 1) ||
        (CS.Recon_Scheme == 2) || (CS.Recon_Scheme == 3)))) {
        ParallelFor(bxHface, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            T_b(i,j,k) = T(i,j,k) ; S_b(i,j,k) = S(i,j,k);
        });
    }


    /// Set the surface boundary conditions on pressure anomaly and its horizontal
    /// integrals, assuming that the surface pressure anomaly varies linearly
    /// in x and y.
    if (use_p_atm) {
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            pa(i,j,0) = GxRho_ref * (e(i,j,0) - Z_ref) + p_atm(i,j,0);
        });
    } else {
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            pa(i,j,0) = GxRho_ref * (e(i,j,0) - Z_ref);
        });
    }

    if (use_EOS) {
        if (CS.use_SSH_in_Z0p && use_p_atm) {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                Z_0p(i,j,0) = e(i,j,0) + p_atm(i,j,0) * I_g_rho;
            });
        } else if (CS.use_SSH_in_Z0p) {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                Z_0p(i,j,0) = e(i,j,0);
            });
        } else {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                Z_0p(i,j,0) = meanSL(i,j,0);
            });
        }
    }

    /// Calculate 4 integrals through the layer that are required in the
    /// subsequent calculation.

    if (use_EOS) {

        /// The following routine computes the integrals that are needed to
        /// calculate the pressure gradient force. Linear profiles for T and S are
        /// assumed when regridding is activated. Otherwise, the previous version
        /// is used, whereby densities within each layer are constant no matter
        /// where the layers are located.
        /// A copy of e(:,:,1) passed to the density integrals [Z ~> m]
        FArrayBox e_top_fab(h_2d, 1, The_Async_Arena());
        Array4<Real> const e_top = e_top_fab.array();
        ParallelFor(h_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            e_top(i,j,0) = e(i,j,0);
        });
        for (int kstart = 0; kstart <= nz; kstart += nkblock) {
            const int kend = amrex::min(kstart+nkblock-1, nz);
            /// The h-point box of one block of layers, [isc:iec, jsc:jec, kstart:kend]
            Box bxHblk = bxH0 ; bxHblk.setSmall(2, kstart) ; bxHblk.setBig(2, kend);
            /// The B-grid-index box of one block of layers, [IscB:IecB, JscB:JecB, kstart:kend]
            Box bxQblk = bxQ0 ; bxQblk.setSmall(2, kstart) ; bxQblk.setBig(2, kend);
            /// The u-point box of one block of layers, [IscB:IecB, jsc:jec, kstart:kend]
            Box bxUblk = bxU0 ; bxUblk.setSmall(2, kstart) ; bxUblk.setBig(2, kend);
            /// The v-point box of one block of layers, [isc:iec, JscB:JecB, kstart:kend]
            Box bxVblk = bxV0 ; bxVblk.setSmall(2, kstart) ; bxVblk.setBig(2, kend);
            /// h-points on both sides of the u and v faces in one block of layers,
            /// [Isq:Ieq+1, Jsq:Jeq+1, kstart:kend]
            Box bxHfaceBlk = bxHface ; bxHfaceBlk.setSmall(2, kstart) ; bxHfaceBlk.setBig(2, kend);
            if ( use_ALE && CS.Recon_Scheme > 0 ) {
                if ( CS.Recon_Scheme == 1 || CS.Recon_Scheme == 3 ) {
                    int_density_dz_generic_plm(bxUblk, bxVblk, bxHfaceBlk, T_t, T_b, S_t, S_b, e, rho_ref,
                                               rho0_int_density, g_Earth, dz_neglect, bathyT, EOS,
                                               CS.use_stanley_pgf, dpa, intz_dpa, intx_dpa, inty_dpa,
                                               CS.MassWghtInterp, CS.use_inaccurate_pgf_rho_anom, Z_0p,
                                               CS.MassWghtInterpVanOnly, dz_nonvanished);
                } else if ( CS.Recon_Scheme == 2 ) {
                    int_density_dz_generic_ppm(bxHblk, bxQblk, bxHfaceBlk, T, S, T_t, T_b, S_t, S_b, e, rho_ref,
                                               rho0_int_density, g_Earth, dz_neglect, bathyT, EOS,
                                               CS.use_stanley_pgf, dpa, intz_dpa, intx_dpa, inty_dpa,
                                               CS.MassWghtInterp, Z_0p, CS.MassWghtInterpVanOnly, dz_nonvanished);
                }
                /// defensive update - not sure if it works
            } else {
                int_density_dz_tr(bxHblk, bxQblk, bxUblk, bxVblk, bxHfaceBlk, T_use, S_use, e, rho_ref,
                                  rho0_int_density, g_Earth, EOS, dpa, intz_dpa, intx_dpa, inty_dpa, bathyT, e_top,
                                  dz_neglect, CS.MassWghtInterp, Z_0p, CS.MassWghtInterpVanOnly, dz_nonvanished);
            }
            if (Z_to_H != 1.0_rt) {
                ParallelFor(bxHfaceBlk, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    intz_dpa(i,j,k) = intz_dpa(i,j,k)*Z_to_H;
                });
            }
            if (CS.do_MassWt_diag) {
                diagnose_mass_weight_Z(bxHblk, bxUblk, bxVblk, e, bathyT, e_top, dz_neglect, CS.MassWghtInterp,
                                       MassWt_u, MassWt_v, CS.MassWghtInterpVanOnly, CS.h_nonvanished);
            }
        }
    } else {
        for (int k = 0; k <= nz; ++k) {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                dz_geo(i,j,0) = g_Earth * H_to_Z*h(i,j,k);
                dpa(i,j,k) = (Rlay(k,0,0) - rho_ref) * dz_geo(i,j,0);
                intz_dpa(i,j,k) = 0.5_rt*(Rlay(k,0,0) - rho_ref) * dz_geo(i,j,0)*h(i,j,k);
            });
            ParallelFor(u_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                intx_dpa(i,j,k) = 0.5_rt*(Rlay(k,0,0) - rho_ref) * (dz_geo(i,j,0) + dz_geo(i+1,j,0));
            });
            ParallelFor(v_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                inty_dpa(i,j,k) = 0.5_rt*(Rlay(k,0,0) - rho_ref) * (dz_geo(i,j,0) + dz_geo(i,j+1,0));
            });
        }
    }

    /// Set the pressure anomalies at the interfaces.
    ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        for (int k = 0; k <= nz; ++k) {
            pa(i,j,k+1) = pa(i,j,k) + dpa(i,j,k);
        }
    });

    /// Calculate and add SAL geopotential anomaly to interface height (new answers)
    if (CS.calculate_SAL && CS.tides_answer_date>20250131) {
        AMREX_ABORT_LOC("PressureForce_FV_Bouss: calc_SAL not yet implemented");
        if (CS.sal_use_bpa) {
            /// Total bottom pressure for self-attraction and loading. Used if CALCULATE_SAL is True and
            /// SAL_USE_BPA is True [R L2 T-2 ~> Pa].
            FArrayBox pbot_fab(h_2d, 1, The_Async_Arena());
            Array4<Real> const pbot = pbot_fab.array();
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                pbot(i,j,0) = pa(i,j,nz+1) - GxRho_ref * (e(i,j,nz+1) - Z_ref);
            });
            /// call calc_SAL(bxH0, bxHface, pbot_a, e_sal_a, sal_opts, SAL_CSp, Domain, tmp_scale=Z_to_m)
        } else {
            /// Sea surfae height anomaly for self-attraction and loading. Used if CALCULATE_SAL is True and
            /// SAL_USE_BPA is False [Z ~> m].
            FArrayBox SSH_fab(h_2d, 1, The_Async_Arena());
            Array4<Real> const SSH = SSH_fab.array();
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                SSH(i,j,0) = e(i,j,0) - Z_ref;
                /// Remove above sea level topography at floodable cells
                SSH(i,j,0) = SSH(i,j,0) - amrex::max(-bathyT(i,j,0)-meanSL(i,j,0), 0.0_rt);
            });
            /// call calc_SAL(bxH0, bxHface, SSH_a, e_sal_a, sal_opts, SAL_CSp, Domain, tmp_scale=Z_to_m)
        }
        if (!CS.bq_sal_tides) {
            ParallelFor(bxHfaceI, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                e(i,j,k) = e(i,j,k) - e_sal(i,j,0);
                pa(i,j,k) = pa(i,j,k) - GxRho_ref * e_sal(i,j,0);
            });
        }
    }

    /// Calculate and add tidal geopotential anomaly to interface height (new answers)
    if (CS.tides && CS.tides_answer_date>20250131) {
        if (!CS.bq_sal_tides) {
            ParallelFor(bxHfaceI, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                e(i,j,k) = e(i,j,k) - (e_tidal_eq(i,j,0) + e_tidal_sal(i,j,0));
                pa(i,j,k) = pa(i,j,k) - GxRho_ref * (e_tidal_eq(i,j,0) + e_tidal_sal(i,j,0));
            });
        }
    }

    if (CS.correction_intxpa || CS.reset_intxpa_integral) {
        /// Determine surface temperature and salinity for use in the pressure gradient corrections
        if (use_ALE && (CS.Recon_Scheme > 0)) {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                T_top(i,j,0) = T_t(i,j,0) ; S_top(i,j,0) = S_t(i,j,0);
            });
        } else {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                T_top(i,j,0) = T(i,j,0) ; S_top(i,j,0) = S(i,j,0);
            });
        }
    }

    if (CS.correction_intxpa) {
        /// Density anomaly of top layer used in calculating intx_pa_cor and inty_pa_cor
        FArrayBox rho_top_fab(h_2d, 1, The_Async_Arena());
        Array4<Real> const rho_top = rho_top_fab.array();
        /// Correction for curvature in intx_pa [R L2 T-2 ~> Pa]
        FArrayBox intx_pa_cor_fab(uh_2d, 1, The_Async_Arena());
        Array4<Real> const intx_pa_cor = intx_pa_cor_fab.array();
        /// Correction for curvature in inty_pa [R L2 T-2 ~> Pa]
        FArrayBox inty_pa_cor_fab(hv_2d, 1, The_Async_Arena());
        Array4<Real> const inty_pa_cor = inty_pa_cor_fab.array();

        dispatch_EOS_form("PressureForce_FV_Bouss", EOS.form_of_EOS, true, [&](auto form_c, auto)
        {
            constexpr int form = decltype(form_c)::value;

            /// Determine surface density for use in the pressure gradient corrections
            PFV_Bouss_rho_top<form>(hface_2d, e, Z_0p, T_top, S_top, GxRho0, rho_ref, EOS, dc, rho_top);

            if (CS.debug) {
                AMREX_ABORT_LOC("PressureForce_FV_Bouss: checksums (hchksum) not yet implemented");
                /// call hchksum(rho_top, "intx_pa rho_top", HI, haloshift=1, unscale=R_to_kg_m3)
                /// call hchksum(e(:,:,1), "intx_pa e(1)", HI, haloshift=1, unscale=Z_to_m)
                /// call hchksum(pa(:,:,1), "intx_pa pa(1)", HI, haloshift=1, unscale=RL2_T2_to_Pa)
            }

            /// This version attempts to correct for hydrostatic variations in surface pressure under ice.
            PFV_Bouss_intx_pa_cor<form>(u_2d, e, pa, Z_0p, T_top, S_top, rho_top, g_Earth, GxRho0, rho_ref, EOS,
                                        dc, intx_pa_cor, intx_pa);
            PFV_Bouss_inty_pa_cor<form>(v_2d, e, pa, Z_0p, T_top, S_top, rho_top, g_Earth, GxRho0, rho_ref, EOS,
                                        dc, inty_pa_cor, inty_pa);
        });

        if (CS.debug) {
            AMREX_ABORT_LOC("PressureForce_FV_Bouss: checksums (uvchksum) not yet implemented");
            /// call uvchksum("int[xy]_pa_cor", intx_pa_cor, inty_pa_cor, HI, haloshift=0, &
            ///               symmetric=symmetric, scalar_pair=.true., unscale=RL2_T2_to_Pa)
            /// call uvchksum("int[xy]_pa(1)", intx_pa(:,:,1), inty_pa(:,:,1), HI, haloshift=0, &
            ///               symmetric=symmetric, scalar_pair=.true., unscale=RL2_T2_to_Pa)
        }

    } else {
        /// Set the surface boundary conditions on the horizontally integrated pressure anomaly,
        /// assuming that the surface pressure anomaly varies linearly in x and y.
        /// If there is an ice-shelf or icebergs, this linear variation would need to be applied
        /// to an interior interface.
        ParallelFor(u_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            intx_pa(i,j,0) = 0.5_rt*(pa(i,j,0) + pa(i+1,j,0));
        });
        ParallelFor(v_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            inty_pa(i,j,0) = 0.5_rt*(pa(i,j,0) + pa(i,j+1,0));
        });
    }

    ParallelFor(box2d(bxQ0.smallEnd(0), bxH0.smallEnd(1), bxQ0.bigEnd(0), bxH0.bigEnd(1)),
    [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        for (int k = 0; k <= nz; ++k) {
            intx_pa(i,j,k+1) = intx_pa(i,j,k) + intx_dpa(i,j,k);
        }
    });
    ParallelFor(box2d(bxH0.smallEnd(0), bxQ0.smallEnd(1), bxH0.bigEnd(0), bxQ0.bigEnd(1)),
    [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        for (int k = 0; k <= nz; ++k) {
            inty_pa(i,j,k+1) = inty_pa(i,j,k) + inty_dpa(i,j,k);
        }
    });

    if (CS.reset_intxpa_integral) {
        /// Having stored the pressure gradient info, we can work out where the first nonvanished layers is
        /// reset intxpa there, then adjust intxpa throughout the water column.
        /// If true, use flattest interface rather than top for reset integral in cases where no best
        /// nonvanished interface
        const bool reset_intxpa_flattest = CS.reset_intxpa_flattest;

        /// Temperatures on the reference interface to the west of a u-point [C ~> degC]
        FArrayBox T_int_W_fab(uh_2d, 1, The_Async_Arena());
        /// Temperatures on the reference interface to the east of a u-point [C ~> degC]
        FArrayBox T_int_E_fab(uh_2d, 1, The_Async_Arena());
        /// Salinities on the reference interface to the west of a u-point [S ~> ppt]
        FArrayBox S_int_W_fab(uh_2d, 1, The_Async_Arena());
        /// Salinities on the reference interface to the east of a u-point [S ~> ppt]
        FArrayBox S_int_E_fab(uh_2d, 1, The_Async_Arena());
        /// Pressures on the reference interface to the west of a u-point [R L2 T-2 ~> Pa]
        FArrayBox p_int_W_fab(uh_2d, 1, The_Async_Arena());
        /// Pressures on the reference interface to the east of a u-point [R L2 T-2 ~> Pa]
        FArrayBox p_int_E_fab(uh_2d, 1, The_Async_Arena());
        /// Deviations in the previous version of intx_pa for the reference interface from the value that
        /// would be obtained from assuming that pressure varies linearly with depth along that interface
        /// [R L2 T-2 ~> Pa].
        FArrayBox intx_pa_nonlin_fab(uh_2d, 1, The_Async_Arena());
        /// The change in x in geopotenial height along the reference interface [L2 T-2 ~> m2 s-2]
        FArrayBox dgeo_x_fab(uh_2d, 1, The_Async_Arena());
        /// The correction to intx_pa based on the reference interface calculations [R L2 T-2 ~> Pa]
        FArrayBox intx_pa_cor_ri_fab(uh_2d, 1, The_Async_Arena());
        /// If true, try to find a u-point interface that would provide a better estimate of the curvature
        /// terms in the intx_pa.
        IArrayBox seek_x_cor_fab(uh_2d, 1, The_Async_Arena());
        /// If using flattest interface for reset integral, store x interface differences [Z ~> m]
        FArrayBox delta_z_x_fab(uh_2d, 1, The_Async_Arena());
        Array4<Real> const T_int_W = T_int_W_fab.array();
        Array4<Real> const T_int_E = T_int_E_fab.array();
        Array4<Real> const S_int_W = S_int_W_fab.array();
        Array4<Real> const S_int_E = S_int_E_fab.array();
        Array4<Real> const p_int_W = p_int_W_fab.array();
        Array4<Real> const p_int_E = p_int_E_fab.array();
        Array4<Real> const intx_pa_nonlin = intx_pa_nonlin_fab.array();
        Array4<Real> const dgeo_x = dgeo_x_fab.array();
        Array4<Real> const intx_pa_cor_ri = intx_pa_cor_ri_fab.array();
        Array4<int>  const seek_x_cor = seek_x_cor_fab.array();
        Array4<Real> const delta_z_x = delta_z_x_fab.array();

        /// Zero out the 2-d arrays that will be set from various reference interfaces.
        T_int_W_fab.setVal<RunOn::Device>(0.0_rt) ; S_int_W_fab.setVal<RunOn::Device>(0.0_rt);
        p_int_W_fab.setVal<RunOn::Device>(0.0_rt);
        T_int_E_fab.setVal<RunOn::Device>(0.0_rt) ; S_int_E_fab.setVal<RunOn::Device>(0.0_rt);
        p_int_E_fab.setVal<RunOn::Device>(0.0_rt);
        intx_pa_nonlin_fab.setVal<RunOn::Device>(0.0_rt) ; dgeo_x_fab.setVal<RunOn::Device>(0.0_rt);
        intx_pa_cor_ri_fab.setVal<RunOn::Device>(0.0_rt);
        ParallelFor(u_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            seek_x_cor(i,j,0) = (mask2dCu(i,j,0) > 0.0_rt);
            delta_z_x(i,j,0)  = 0.0_rt;
        });

        ParallelFor(u_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            if (seek_x_cor(i,j,0)) {
                if ((e(i+1,j,1) <= e(i,j,0)) && (e(i,j,1) <= e(i+1,j,0))) {
                    /// This is a typical case in the open ocean, so use the topmost interface.
                    T_int_W(i,j,0) = T_top(i,j,0) ; T_int_E(i,j,0) = T_top(i+1,j,0);
                    S_int_W(i,j,0) = S_top(i,j,0) ; S_int_E(i,j,0) = S_top(i+1,j,0);
                    p_int_W(i,j,0) = -GxRho0*(e(i,j,0) - Z_0p(i,j,0));
                    p_int_E(i,j,0) = -GxRho0*(e(i+1,j,0) - Z_0p(i,j,0));
                    intx_pa_nonlin(i,j,0) = intx_pa(i,j,0) - 0.5_rt*(pa(i,j,0) + pa(i+1,j,0));
                    dgeo_x(i,j,0) = g_Earth * (e(i+1,j,0)-e(i,j,0));
                    seek_x_cor(i,j,0) = 0;
                }
            }
        });

        ParallelFor(u_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            if (seek_x_cor(i,j,0)) {
                for (int k = 0; k <= nz; ++k) {
                    /// Find the topmost layer for which both sides are nonvanished and mass-weighting is not
                    /// activated in the subgrid interpolation.
                    if (((h(i,j,k) > h_nonvanished) && (h(i+1,j,k) > h_nonvanished)) &&
                        (amrex::max(amrex::max(0.0_rt, e(i+1,j,k+1)-e(i,j,0)), e(i,j,k+1)-e(i+1,j,0)) <= 0.0_rt)) {
                        /// Store properties at the bottom of this cell to get a "good estimate" for intxpa at
                        /// the interface below this cell (it might have quadratic pressure dependence if sloped)
                        T_int_W(i,j,0) = T_b(i,j,k) ; T_int_E(i,j,0) = T_b(i+1,j,k);
                        S_int_W(i,j,0) = S_b(i,j,k) ; S_int_E(i,j,0) = S_b(i+1,j,k);
                        /// These pressures are only used for the equation of state, and are only a function of
                        /// height, consistent with the expressions in the int_density_dz routines.
                        p_int_W(i,j,0) = -GxRho0*(e(i,j,k+1) - Z_0p(i,j,0));
                        p_int_E(i,j,0) = -GxRho0*(e(i+1,j,k+1) - Z_0p(i,j,0));

                        intx_pa_nonlin(i,j,0) = intx_pa(i,j,k+1) - 0.5_rt*(pa(i,j,k+1) + pa(i+1,j,k+1));
                        dgeo_x(i,j,0) = g_Earth * (e(i+1,j,k+1)-e(i,j,k+1));
                        seek_x_cor(i,j,0) = 0;
                        break;
                    }
                }
            }
        });

        if (reset_intxpa_flattest) {
            /// There are still points where a correction is needed, so use flattest interface
            ParallelFor(u_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                if (seek_x_cor(i,j,0)) {
                    /// choose top layer first
                    T_int_W(i,j,0) = T_top(i,j,0) ; T_int_E(i,j,0) = T_top(i+1,j,0);
                    S_int_W(i,j,0) = S_top(i,j,0) ; S_int_E(i,j,0) = S_top(i+1,j,0);
                    p_int_W(i,j,0) = -GxRho0*(e(i,j,0) - Z_0p(i,j,0));
                    p_int_E(i,j,0) = -GxRho0*(e(i+1,j,0) - Z_0p(i,j,0));
                    intx_pa_nonlin(i,j,0) = intx_pa(i,j,0) - 0.5_rt*(pa(i,j,0) + pa(i+1,j,0));
                    dgeo_x(i,j,0) = g_Earth * (e(i+1,j,0)-e(i,j,0));
                    delta_z_x(i,j,0) = amrex::Math::abs(e(i+1,j,0)-e(i,j,0));
                    for (int k = 0; k <= nz; ++k) {
                        if (amrex::Math::abs(e(i+1,j,k+1)-e(i,j,k+1)) < delta_z_x(i,j,0)) {
                            /// bottom of layer is less sloped than top. Use this layer
                            delta_z_x(i,j,0) = amrex::Math::abs(e(i+1,j,k+1)-e(i,j,k+1));
                            T_int_W(i,j,0) = T_b(i,j,k) ; T_int_E(i,j,0) = T_b(i+1,j,k);
                            S_int_W(i,j,0) = S_b(i,j,k) ; S_int_E(i,j,0) = S_b(i+1,j,k);
                            p_int_W(i,j,0) = -GxRho0*(e(i,j,k+1) - Z_0p(i,j,0));
                            p_int_E(i,j,0) = -GxRho0*(e(i+1,j,k+1) - Z_0p(i,j,0));
                            intx_pa_nonlin(i,j,0) = intx_pa(i,j,k+1) - 0.5_rt*(pa(i,j,k+1) + pa(i+1,j,k+1));
                            dgeo_x(i,j,0) = g_Earth * (e(i+1,j,k+1)-e(i,j,k+1));
                        }
                    }
                    seek_x_cor(i,j,0) = 0;
                }
            });
        } else {
            /// There are still points where a correction is needed, so use the top interface for lack of a
            /// better idea?
            ParallelFor(u_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                if (seek_x_cor(i,j,0)) {
                    T_int_W(i,j,0) = T_top(i,j,0) ; T_int_E(i,j,0) = T_top(i+1,j,0);
                    S_int_W(i,j,0) = S_top(i,j,0) ; S_int_E(i,j,0) = S_top(i+1,j,0);
                    p_int_W(i,j,0) = -GxRho0*(e(i,j,0) - Z_0p(i,j,0));
                    p_int_E(i,j,0) = -GxRho0*(e(i+1,j,0) - Z_0p(i,j,0));
                    intx_pa_nonlin(i,j,0) = intx_pa(i,j,0) - 0.5_rt*(pa(i,j,0) + pa(i+1,j,0));
                    dgeo_x(i,j,0) = g_Earth * (e(i+1,j,0)-e(i,j,0));
                    seek_x_cor(i,j,0) = 0;
                }
            });
        }

        dispatch_EOS_form("PressureForce_FV_Bouss", EOS.form_of_EOS, true, [&](auto form_c, auto)
        {
            constexpr int form = decltype(form_c)::value;
            PFV_Bouss_pa_cor_ri<form>(u_2d, T_int_W, T_int_E, S_int_W, S_int_E, p_int_W, p_int_E, intx_pa_nonlin,
                                      dgeo_x, rho_ref, EOS, dc, intx_pa_cor_ri);
        });

        /// Repeat the calculations above for v-velocity points.
        /// Temperatures on the reference interface to the south of a v-point [C ~> degC]
        FArrayBox T_int_S_fab(hv_2d, 1, The_Async_Arena());
        /// Temperatures on the reference interface to the north of a v-point [C ~> degC]
        FArrayBox T_int_N_fab(hv_2d, 1, The_Async_Arena());
        /// Salinities on the reference interface to the south of a v-point [S ~> ppt]
        FArrayBox S_int_S_fab(hv_2d, 1, The_Async_Arena());
        /// Salinities on the reference interface to the north of a v-point [S ~> ppt]
        FArrayBox S_int_N_fab(hv_2d, 1, The_Async_Arena());
        /// Pressures on the reference interface to the south of a v-point [R L2 T-2 ~> Pa]
        FArrayBox p_int_S_fab(hv_2d, 1, The_Async_Arena());
        /// Pressures on the reference interface to the north of a v-point [R L2 T-2 ~> Pa]
        FArrayBox p_int_N_fab(hv_2d, 1, The_Async_Arena());
        /// Deviations in the previous version of intx_pa for the reference interface from the value that
        /// would be obtained from assuming that pressure varies linearly with depth along that interface
        /// [R L2 T-2 ~> Pa].
        FArrayBox inty_pa_nonlin_fab(hv_2d, 1, The_Async_Arena());
        /// The change in y in geopotenial height along the reference interface [L2 T-2 ~> m2 s-2]
        FArrayBox dgeo_y_fab(hv_2d, 1, The_Async_Arena());
        /// The correction to inty_pa based on the reference interface calculations [R L2 T-2 ~> Pa]
        FArrayBox inty_pa_cor_ri_fab(hv_2d, 1, The_Async_Arena());
        /// If true, try to find a v-point interface that would provide a better estimate of the curvature
        /// terms in the inty_pa.
        IArrayBox seek_y_cor_fab(hv_2d, 1, The_Async_Arena());
        /// If using flattest interface for reset integral, store y interface differences [Z ~> m]
        FArrayBox delta_z_y_fab(hv_2d, 1, The_Async_Arena());
        Array4<Real> const T_int_S = T_int_S_fab.array();
        Array4<Real> const T_int_N = T_int_N_fab.array();
        Array4<Real> const S_int_S = S_int_S_fab.array();
        Array4<Real> const S_int_N = S_int_N_fab.array();
        Array4<Real> const p_int_S = p_int_S_fab.array();
        Array4<Real> const p_int_N = p_int_N_fab.array();
        Array4<Real> const inty_pa_nonlin = inty_pa_nonlin_fab.array();
        Array4<Real> const dgeo_y = dgeo_y_fab.array();
        Array4<Real> const inty_pa_cor_ri = inty_pa_cor_ri_fab.array();
        Array4<int>  const seek_y_cor = seek_y_cor_fab.array();
        Array4<Real> const delta_z_y = delta_z_y_fab.array();

        T_int_S_fab.setVal<RunOn::Device>(0.0_rt) ; S_int_S_fab.setVal<RunOn::Device>(0.0_rt);
        p_int_S_fab.setVal<RunOn::Device>(0.0_rt);
        T_int_N_fab.setVal<RunOn::Device>(0.0_rt) ; S_int_N_fab.setVal<RunOn::Device>(0.0_rt);
        p_int_N_fab.setVal<RunOn::Device>(0.0_rt);
        inty_pa_nonlin_fab.setVal<RunOn::Device>(0.0_rt) ; dgeo_y_fab.setVal<RunOn::Device>(0.0_rt);
        inty_pa_cor_ri_fab.setVal<RunOn::Device>(0.0_rt);
        ParallelFor(v_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            seek_y_cor(i,j,0) = (mask2dCv(i,j,0) > 0.0_rt);
            delta_z_y(i,j,0)  = 0.0_rt;
        });

        ParallelFor(v_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            if (seek_y_cor(i,j,0)) {
                if ((e(i,j+1,1) <= e(i,j,0)) && (e(i,j,1) <= e(i,j+1,0))) {
                    /// This is a typical case in the open ocean, so use the topmost interface.
                    T_int_S(i,j,0) = T_top(i,j,0) ; T_int_N(i,j,0) = T_top(i,j+1,0);
                    S_int_S(i,j,0) = S_top(i,j,0) ; S_int_N(i,j,0) = S_top(i,j+1,0);
                    p_int_S(i,j,0) = -GxRho0*(e(i,j,0) - Z_0p(i,j,0));
                    p_int_N(i,j,0) = -GxRho0*(e(i,j+1,0) - Z_0p(i,j,0));
                    inty_pa_nonlin(i,j,0) = inty_pa(i,j,0) - 0.5_rt*(pa(i,j,0) + pa(i,j+1,0));
                    dgeo_y(i,j,0) = g_Earth * (e(i,j+1,0)-e(i,j,0));
                    seek_y_cor(i,j,0) = 0;
                }
            }
        });

        ParallelFor(v_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            if (seek_y_cor(i,j,0)) {
                for (int k = 0; k <= nz; ++k) {
                    /// Find the topmost layer for which both sides are nonvanished and mass-weighting is not
                    /// activated in the subgrid interpolation.
                    if (((h(i,j,k) > h_nonvanished) && (h(i,j+1,k) > h_nonvanished)) &&
                        (amrex::max(amrex::max(0.0_rt, e(i,j+1,k+1)-e(i,j,0)), e(i,j,k+1)-e(i,j+1,0)) <= 0.0_rt)) {
                        /// Store properties at the bottom of this cell to get a "good estimate" for intypa at
                        /// the interface below this cell (it might have quadratic pressure dependence if sloped)
                        T_int_S(i,j,0) = T_b(i,j,k) ; T_int_N(i,j,0) = T_b(i,j+1,k);
                        S_int_S(i,j,0) = S_b(i,j,k) ; S_int_N(i,j,0) = S_b(i,j+1,k);
                        /// These pressures are only used for the equation of state, and are only a function of
                        /// height, consistent with the expressions in the int_density_dz routines.
                        p_int_S(i,j,0) = -GxRho0*(e(i,j,k+1) - Z_0p(i,j,0));
                        p_int_N(i,j,0) = -GxRho0*(e(i,j+1,k+1) - Z_0p(i,j,0));
                        inty_pa_nonlin(i,j,0) = inty_pa(i,j,k+1) - 0.5_rt*(pa(i,j,k+1) + pa(i,j+1,k+1));
                        dgeo_y(i,j,0) = g_Earth * (e(i,j+1,k+1)-e(i,j,k+1));
                        seek_y_cor(i,j,0) = 0;
                        break;
                    }
                }
            }
        });

        if (reset_intxpa_flattest) {
            /// There are still points where a correction is needed, so use flattest interface.
            ParallelFor(v_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                if (seek_y_cor(i,j,0)) {
                    /// choose top interface first
                    T_int_S(i,j,0) = T_top(i,j,0) ; T_int_N(i,j,0) = T_top(i,j+1,0);
                    S_int_S(i,j,0) = S_top(i,j,0) ; S_int_N(i,j,0) = S_top(i,j+1,0);
                    p_int_S(i,j,0) = -GxRho0*(e(i,j,0) - Z_0p(i,j,0));
                    p_int_N(i,j,0) = -GxRho0*(e(i,j+1,0) - Z_0p(i,j,0));
                    inty_pa_nonlin(i,j,0) = inty_pa(i,j,0) - 0.5_rt*(pa(i,j,0) + pa(i,j+1,0));
                    dgeo_y(i,j,0) = g_Earth * (e(i,j+1,0)-e(i,j,0));
                    delta_z_y(i,j,0) = amrex::Math::abs(e(i,j+1,0)-e(i,j,0));
                    for (int k = 0; k <= nz; ++k) {
                        if (amrex::Math::abs(e(i,j+1,k+1)-e(i,j,k+1)) < delta_z_y(i,j,0)) {
                            /// bottom of layer is less sloped than top. Use this layer
                            delta_z_y(i,j,0) = amrex::Math::abs(e(i,j+1,k+1)-e(i,j,k+1));
                            T_int_S(i,j,0) = T_b(i,j,k) ; T_int_N(i,j,0) = T_b(i,j+1,k);
                            S_int_S(i,j,0) = S_b(i,j,k) ; S_int_N(i,j,0) = S_b(i,j+1,k);
                            p_int_S(i,j,0) = -GxRho0*(e(i,j,k+1) - Z_0p(i,j,0));
                            p_int_N(i,j,0) = -GxRho0*(e(i,j+1,k+1) - Z_0p(i,j,0));
                            inty_pa_nonlin(i,j,0) = inty_pa(i,j,k+1) - 0.5_rt*(pa(i,j,k+1) + pa(i,j+1,k+1));
                            dgeo_y(i,j,0) = g_Earth * (e(i,j+1,k+1)-e(i,j,k+1));
                        }
                    }
                    seek_y_cor(i,j,0) = 0;
                }
            });
        } else {
            /// There are still points where a correction is needed, so use the top interface for lack of a
            /// better idea?
            ParallelFor(v_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                if (seek_y_cor(i,j,0)) {
                    T_int_S(i,j,0) = T_top(i,j,0) ; T_int_N(i,j,0) = T_top(i,j+1,0);
                    S_int_S(i,j,0) = S_top(i,j,0) ; S_int_N(i,j,0) = S_top(i,j+1,0);
                    p_int_S(i,j,0) = -GxRho0*(e(i,j,0) - Z_0p(i,j,0));
                    p_int_N(i,j,0) = -GxRho0*(e(i,j+1,0) - Z_0p(i,j,0));
                    inty_pa_nonlin(i,j,0) = inty_pa(i,j,0) - 0.5_rt*(pa(i,j,0) + pa(i,j+1,0));
                    dgeo_y(i,j,0) = g_Earth * (e(i,j+1,0)-e(i,j,0));
                    seek_y_cor(i,j,0) = 0;
                }
            });
        }

        dispatch_EOS_form("PressureForce_FV_Bouss", EOS.form_of_EOS, true, [&](auto form_c, auto)
        {
            constexpr int form = decltype(form_c)::value;
            PFV_Bouss_pa_cor_ri<form>(v_2d, T_int_S, T_int_N, S_int_S, S_int_N, p_int_S, p_int_N, inty_pa_nonlin,
                                      dgeo_y, rho_ref, EOS, dc, inty_pa_cor_ri);
        });

        /// Correct intx_pa and inty_pa at each interface using vertically constant corrections.
        ParallelFor(bxUintf, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            intx_pa(i,j,k) = intx_pa(i,j,k) + intx_pa_cor_ri(i,j,0);
        });

        ParallelFor(bxVintf, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            inty_pa(i,j,k) = inty_pa(i,j,k) + inty_pa_cor_ri(i,j,0);
        });

    } /// intx_pa and inty_pa have now been reset to reflect the properties of an unimpeded interface.

    /// NOTE: e_sal condition could be sharpened, but this is close enough.

    ParallelFor(bxU0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        PFu(i,j,k) = (((pa(i,j,k)*h(i,j,k) + intz_dpa(i,j,k)) -
                       (pa(i+1,j,k)*h(i+1,j,k) + intz_dpa(i+1,j,k))) +
                      ((h(i+1,j,k) - h(i,j,k)) * intx_pa(i,j,k) -
                       (e(i+1,j,k+1) - e(i,j,k+1)) * intx_dpa(i,j,k) * Z_to_H)) *
                     ((2.0_rt*I_Rho0*IdxCu(i,j,0)) /
                      ((h(i,j,k) + h(i+1,j,k)) + h_neglect));
    });

    /// Compute pressure gradient in y direction
    ParallelFor(bxV0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        PFv(i,j,k) = (((pa(i,j,k)*h(i,j,k) + intz_dpa(i,j,k)) -
                       (pa(i,j+1,k)*h(i,j+1,k) + intz_dpa(i,j+1,k))) +
                      ((h(i,j+1,k) - h(i,j,k)) * inty_pa(i,j,k) -
                       (e(i,j+1,k+1) - e(i,j,k+1)) * inty_dpa(i,j,k) * Z_to_H)) *
                     ((2.0_rt*I_Rho0*IdyCv(i,j,0)) /
                      ((h(i,j,k) + h(i,j+1,k)) + h_neglect));
    });


    if (CS.tides_answer_date>20230630 && CS.bq_sal_tides) {
        /// Calculate SAL geopotential anomaly and add its gradient to pressure
        /// gradient force
        if (CS.calculate_SAL) {
            ParallelFor(bxU0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                PFu(i,j,k) = PFu(i,j,k) + (e_sal(i+1,j,0) - e_sal(i,j,0)) * g_Earth * IdxCu(i,j,0);
            });
            ParallelFor(bxV0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                PFv(i,j,k) = PFv(i,j,k) + (e_sal(i,j+1,0) - e_sal(i,j,0)) * g_Earth * IdyCv(i,j,0);
            });
        }

        /// Calculate tidal geopotential anomaly and add its gradient to pressure
        /// gradient force
        if (CS.tides) {
            ParallelFor(bxU0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                PFu(i,j,k) = PFu(i,j,k) + ((e_tidal_eq(i+1,j,0) + e_tidal_sal(i+1,j,0))
                    - (e_tidal_eq(i,j,0) + e_tidal_sal(i,j,0))) * g_Earth * IdxCu(i,j,0);
            });
            ParallelFor(bxV0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                PFv(i,j,k) = PFv(i,j,k) + ((e_tidal_eq(i,j+1,0) + e_tidal_sal(i,j+1,0))
                    - (e_tidal_eq(i,j,0) + e_tidal_sal(i,j,0))) * g_Earth * IdyCv(i,j,0);
            });
        }
    }

    if (GFS_scale < 1.0_rt) {
        /// Adjust the Montgomery potential to make this a reduced gravity model.
        /// The barotropic adjustment to the Montgomery potential to account for a reduced gravity
        /// model [L2 T-2 ~> m2 s-2].
        FArrayBox dM_fab(h_2d, 1, The_Async_Arena());
        Array4<Real> const dM = dM_fab.array();

        if (use_EOS) {
            /// The in situ density [R ~> kg m-3].
            FArrayBox rho_in_situ_fab(h_2d, 1, The_Async_Arena());
            Array4<Real> const rho_in_situ = rho_in_situ_fab.array();
            /// An array of zeros to use for pressure [R L2 T-2 ~> Pa].
            FArrayBox p0_fab(h_2d, 1, The_Async_Arena());
            Array4<Real> const p0 = p0_fab.array();
            /// The 2D compute domain for the equation of state
            const Box EOSdom2d = box2d(Isq, Jsq, ie+1, je+1);
            /// The pressure passed to the equation of state [R L2 T-2 ~> Pa]
            Array4<const Real> pres;

            if (use_p_atm) {
                pres = p_atm;
            } else {

                ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                {
                    p0(i,j,0) = 0.0_rt;
                });

                pres = p0;
            }

            dispatch_EOS_form("PressureForce_FV_Bouss", EOS.form_of_EOS, false, [&](auto form_c, auto)
            {
                constexpr int form = decltype(form_c)::value;
                PFV_rho_in_situ<form>(EOSdom2d, T_use, S_use, pres, EOS, dc, rho_in_situ);
            });

            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                dM(i,j,0) = (GFS_scale - 1.0_rt) * (G_Rho0 * rho_in_situ(i,j,0)) * (e(i,j,0) - Z_ref);
            });

        } else {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                dM(i,j,0) = (GFS_scale - 1.0_rt) * (G_Rho0 * Rlay(0,0,0)) * (e(i,j,0) - Z_ref);
            });
        }

        ParallelFor(bxU0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            PFu(i,j,k) = PFu(i,j,k) - (dM(i+1,j,0) - dM(i,j,0)) * IdxCu(i,j,0);
        });
        ParallelFor(bxV0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            PFv(i,j,k) = PFv(i,j,k) - (dM(i,j+1,0) - dM(i,j,0)) * IdyCv(i,j,0);
        });

    }

    if (pbce.p != nullptr) {
        Set_pbce_Bouss(bxH0, bxHface, e, T_use, S_use, EOS, meanSL, g_prime, g_Earth, Rho0, H_to_Z,
                       dZ_subroundoff, rho0_set_pbce, GFS_scale, pbce, Array4<const Real>{});
    }

    if (eta.p != nullptr) {
        /// eta is the sea surface height relative to a time-invariant geoid, for comparison with
        /// what is used for eta in btstep.  See how e was calculated about 200 lines above.
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            eta(i,j,0) = e(i,j,0)*Z_to_H;
        });

        if (CS.tides && (!CS.bq_sal_tides)) {
            if (CS.tides_answer_date>20230630) {
                ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                {
                    eta(i,j,0) = eta(i,j,0) + (e_tidal_eq(i,j,0)+e_tidal_sal(i,j,0))*Z_to_H;
                });
            } else {
                ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                {
                    eta(i,j,0) = eta(i,j,0) + e_sal_and_tide(i,j,0)*Z_to_H;
                });
            }
        }

        if (CS.calculate_SAL && (CS.tides_answer_date>20230630) && (!CS.bq_sal_tides)) {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                eta(i,j,0) = eta(i,j,0) + e_sal(i,j,0)*Z_to_H;
            });
        }
    }


    if (CS.use_stanley_pgf) {
        /// Calculated diagnostics related to the Stanley parameterization
        if (CS.do_p_stanley_diag || CS.do_rho_pgf_diag || CS.do_rho_stanley_pgf_diag) {
            /// Find the pressure at the mid-point of each layer.
            /// A factor to convert from thickness units (H) to pressure units
            /// [R L2 T-2 H-1 ~> Pa m-1 or Pa m2 kg-1].
            const Real H_to_RL2_T2 = g_Earth*H_to_RZ;
            const Box h0_2d = box2d(bxH0.smallEnd(0), bxH0.smallEnd(1), bxH0.bigEnd(0), bxH0.bigEnd(1));
            if (use_p_atm) {
                ParallelFor(h0_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                {
                    p_stanley(i,j,0) = 0.5_rt*h(i,j,0) * H_to_RL2_T2 + p_atm(i,j,0);
                });
            } else {
                ParallelFor(h0_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                {
                    p_stanley(i,j,0) = 0.5_rt*h(i,j,0) * H_to_RL2_T2;
                });
            }
            ParallelFor(h0_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                for (int k = 1; k <= nz; ++k) {
                    p_stanley(i,j,k) = p_stanley(i,j,k-1) + 0.5_rt*(h(i,j,k-1) + h(i,j,k)) * H_to_RL2_T2;
                }
            });
        }
        if (CS.do_rho_pgf_diag) {
            /// call calculate_density(T(:,j,k), S(:,j,k), p_stanley(:,j,k), zeros, &
            ///                        zeros, zeros, rho_pgf(:,j,k), tv_a%eqn_of_state, EOSdom_h)
        }
        if (CS.do_rho_stanley_pgf_diag) {
            /// call calculate_density(T(:,j,k), S(:,j,k), p_stanley(:,j,k), varT(:,j,k), &
            ///                        zeros, zeros, rho_stanley_pgf(:,j,k), tv_a%eqn_of_state, EOSdom_h)
        }
    }

    /// Diagnostics for tidal forcing and SAL height anomaly
    if (CS.do_e_tide_diag) {
        /// To be consistent with old runs, tidal forcing diagnostic also includes total SAL.
        /// New diagnostics are given for each individual field.
        if (CS.tides_answer_date>20230630) {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                e_sal_and_tide(i,j,0) = e_sal(i,j,0) + e_tidal_eq(i,j,0) + e_tidal_sal(i,j,0);
            });
        }
    }
    if (CS.do_e_sal_diag) FArrayBox(e_sal_diag).copy<RunOn::Device>(FArrayBox(e_sal));

    /// Diagnostics for tidal forcing and SAL horizontal gradients
    if (CS.calculate_SAL && ((sal_u.p != nullptr) || (sal_v.p != nullptr))) {
        if (CS.tides) {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                e_sal(i,j,0) = e_sal(i,j,0) + e_tidal_sal(i,j,0);
            });
        }
        if (CS.bq_sal_tides) {
            /// sal_u = ( e(i+1) - e(i) ) * g / dx
            if (sal_u.p != nullptr) {
                ParallelFor(bxU0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    sal_u(i,j,k) = (e_sal(i+1,j,0) - e_sal(i,j,0)) * g_Earth * IdxCu(i,j,0);
                });
            }
            if (sal_v.p != nullptr) {
                ParallelFor(bxV0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    sal_v(i,j,k) = (e_sal(i,j+1,0) - e_sal(i,j,0)) * g_Earth * IdyCv(i,j,0);
                });
            }
        } else {
            /// sal_u = ( e(i+1) - e(i) ) * g / dx * (rho(k) / rho0)
            if (sal_u.p != nullptr) {
                ParallelFor(bxU0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    sal_u(i,j,k) = (e_sal(i+1,j,0) - e_sal(i,j,0)) * IdxCu(i,j,0) * I_Rho0 *
                        (2.0_rt * intx_dpa(i,j,k) * Z_to_H / ((h(i,j,k) + h(i+1,j,k)) + h_neglect) + GxRho_ref);
                });
            }
            if (sal_v.p != nullptr) {
                ParallelFor(bxV0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    sal_v(i,j,k) = (e_sal(i,j+1,0) - e_sal(i,j,0)) * IdyCv(i,j,0) * I_Rho0 *
                        (2.0_rt * inty_dpa(i,j,k) * Z_to_H / ((h(i,j,k) + h(i,j+1,k)) + h_neglect) + GxRho_ref);
                });
            }
        }
    }

    if (CS.tides && ((tides_u.p != nullptr) || (tides_v.p != nullptr))) {
        if (CS.bq_sal_tides) {
            /// tides_u = ( e(i+1) - e(i) ) * g / dx
            if (tides_u.p != nullptr) {
                ParallelFor(bxU0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    tides_u(i,j,k) = (e_tidal_eq(i+1,j,0) - e_tidal_eq(i,j,0)) * g_Earth * IdxCu(i,j,0);
                });
            }
            if (tides_v.p != nullptr) {
                ParallelFor(bxV0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    tides_v(i,j,k) = (e_tidal_eq(i,j+1,0) - e_tidal_eq(i,j,0)) * g_Earth * IdyCv(i,j,0);
                });
            }
        } else {
            /// tides_u = ( e(i+1) - e(i) ) * g / dx * (rho(k) / rho0)
            if (tides_u.p != nullptr) {
                ParallelFor(bxU0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    tides_u(i,j,k) = (e_tidal_eq(i+1,j,0) - e_tidal_eq(i,j,0)) * IdxCu(i,j,0) * I_Rho0 *
                        (2.0_rt * intx_dpa(i,j,k) * Z_to_H / ((h(i,j,k) + h(i+1,j,k)) + h_neglect) + GxRho_ref);
                });
            }
            if (tides_v.p != nullptr) {
                ParallelFor(bxV0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    tides_v(i,j,k) = (e_tidal_eq(i,j+1,0) - e_tidal_eq(i,j,0)) * IdyCv(i,j,0) * I_Rho0 *
                        (2.0_rt * inty_dpa(i,j,k) * Z_to_H / ((h(i,j,k) + h(i,j+1,k)) + h_neglect) + GxRho_ref);
                });
            }
        }
    }
}

///
/// @brief Sets the zonal integral of the geopotential anomaly along the surface interface, with a
///        5 point quadrature correction for hydrostatic variations in surface pressure under ice.
///
/// @tparam form        The equation of state to use
/// @param bx           The u-points, in a single layer
/// @param p            Interface pressure [R L2 T-2 ~> Pa].
/// @param za           The geopotential anomaly (i.e. g*e + alpha_0*pressure) at the interfaces
///                     [L2 T-2 ~> m2 s-2].
/// @param T_top        Temperature of top layer used with correction_intxpa [C ~> degC]
/// @param S_top        Salinity of top layer used with correction_intxpa [S ~> ppt]
/// @param alpha_ref    A reference specific volume [R-1 ~> m3 kg-1] that is used to reduce the
///                     impact of truncation errors.
/// @param EOS          Equation of state structure
/// @param dc           The parameters of the Wright equations of state
/// @param intx_za_cor  Correction for curvature in intx_za [L2 T-2 ~> m2 s-2]
/// @param intx_za      The zonal integral of the geopotential anomaly along the interfaces, divided
///                     by the grid spacing [L2 T-2 ~> m2 s-2].
///
template <int form>
void PFV_nonBouss_intx_za_cor(const Box& bx,
                              Array4<const Real> const& p,
                              Array4<const Real> const& za,
                              Array4<const Real> const& T_top,
                              Array4<const Real> const& S_top,
                              const Real alpha_ref,
                              const EOS_C& EOS,
                              const EOS_density_coeffs& dc,
                              Array4<Real>       const& intx_za_cor,
                              Array4<Real>       const& intx_za)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        intx_za_cor(i,j,0) = 0.0_rt;
        /// The change in surface pressure between adjacent cells [R L2 T-2 ~> Pa]
        const Real dp_sfc = (p(i+1,j,0) - p(i,j,0));
        /// If the changes in pressure and height anomaly were explicable by just a hydrostatic balance,
        /// the implied specific volume would be   SpV_implied = alpha_ref - (dza_x / dp_x)
        if (dp_sfc * (alpha_ref*dp_sfc - (za(i+1,j,0)-za(i,j,0))) > 0.0_rt) {
            /// Temperatures at five quadrature points [C ~> degC]
            Real T5[5];
            /// Salinities at five quadrature points [S ~> ppt]
            Real S5[5];
            /// Pressures at five quadrature points for use with the equation of state [R L2 T-2 ~> Pa]
            Real p5[5];
            /// Specific volume anomalies at five quadrature points [R-1 ~> m3 kg-1]
            Real SpV5[5];
            T5[0] = T_top(i,j,0) ; T5[4] = T_top(i+1,j,0);
            S5[0] = S_top(i,j,0) ; S5[4] = S_top(i+1,j,0);
            p5[0] = p(i,j,0)     ; p5[4] = p(i+1,j,0);
            for (int m = 1; m <= 3; ++m) {
                /// A weighting factor [nondim]
                const Real wt_R = 0.25_rt*Real(m);
                T5[m] = T5[0] + (T5[4]-T5[0])*wt_R;
                S5[m] = S5[0] + (S5[4]-S5[0])*wt_R;
                p5[m] = p5[0] + (p5[4]-p5[0])*wt_R;
            }
            for (int m = 0; m < 5; ++m) {
                SpV5[m] = calculate_spec_vol_point<form>(T5[m], S5[m], p5[m], alpha_ref, EOS, dc);
            }
            /// See the Boussinesq calculation of inty_pa_cor for the derivation of the following expression.
            intx_za_cor(i,j,0) = C1_90 * (4.75_rt*(SpV5[4]-SpV5[0]) + 5.5_rt*(SpV5[3]-SpV5[1])) * dp_sfc;
            /// Note the consistency with the linear form below because (4.75 + 5.5/2) / 90 = 1/12
        }
        intx_za(i,j,0) = 0.5_rt*(za(i,j,0) + za(i+1,j,0)) + intx_za_cor(i,j,0);
    });
}

///
/// @brief Sets the meridional integral of the geopotential anomaly along the surface interface,
///        with a 5 point quadrature correction for hydrostatic variations in surface pressure under
///        ice.
///
/// @tparam form        The equation of state to use
/// @param bx           The v-points, in a single layer
/// @param p            Interface pressure [R L2 T-2 ~> Pa].
/// @param za           The geopotential anomaly (i.e. g*e + alpha_0*pressure) at the interfaces
///                     [L2 T-2 ~> m2 s-2].
/// @param T_top        Temperature of top layer used with correction_intxpa [C ~> degC]
/// @param S_top        Salinity of top layer used with correction_intxpa [S ~> ppt]
/// @param alpha_ref    A reference specific volume [R-1 ~> m3 kg-1] that is used to reduce the
///                     impact of truncation errors.
/// @param EOS          Equation of state structure
/// @param dc           The parameters of the Wright equations of state
/// @param inty_za_cor  Correction for curvature in inty_za [L2 T-2 ~> m2 s-2]
/// @param inty_za      The meridional integral of the geopotential anomaly along the interfaces,
///                     divided by the grid spacing [L2 T-2 ~> m2 s-2].
///
template <int form>
void PFV_nonBouss_inty_za_cor(const Box& bx,
                              Array4<const Real> const& p,
                              Array4<const Real> const& za,
                              Array4<const Real> const& T_top,
                              Array4<const Real> const& S_top,
                              const Real alpha_ref,
                              const EOS_C& EOS,
                              const EOS_density_coeffs& dc,
                              Array4<Real>       const& inty_za_cor,
                              Array4<Real>       const& inty_za)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        inty_za_cor(i,j,0) = 0.0_rt;
        /// The change in surface pressure between adjacent cells [R L2 T-2 ~> Pa]
        const Real dp_sfc = (p(i,j+1,0) - p(i,j,0));
        if (dp_sfc * (alpha_ref*dp_sfc - (za(i,j+1,0)-za(i,j,0))) > 0.0_rt) {
            /// The pressure/depth relationship has a positive implied specific volume.
            /// Temperatures at five quadrature points [C ~> degC]
            Real T5[5];
            /// Salinities at five quadrature points [S ~> ppt]
            Real S5[5];
            /// Pressures at five quadrature points for use with the equation of state [R L2 T-2 ~> Pa]
            Real p5[5];
            /// Specific volume anomalies at five quadrature points [R-1 ~> m3 kg-1]
            Real SpV5[5];
            T5[0] = T_top(i,j,0) ; T5[4] = T_top(i,j+1,0);
            S5[0] = S_top(i,j,0) ; S5[4] = S_top(i,j+1,0);
            p5[0] = p(i,j,0)     ; p5[4] = p(i,j+1,0);
            for (int m = 1; m <= 3; ++m) {
                /// A weighting factor [nondim]
                const Real wt_R = 0.25_rt*Real(m);
                T5[m] = T5[0] + (T5[4]-T5[0])*wt_R;
                S5[m] = S5[0] + (S5[4]-S5[0])*wt_R;
                p5[m] = p5[0] + (p5[4]-p5[0])*wt_R;
            }
            for (int m = 0; m < 5; ++m) {
                SpV5[m] = calculate_spec_vol_point<form>(T5[m], S5[m], p5[m], alpha_ref, EOS, dc);
            }
            /// See the Boussinesq calculation of inty_pa_cor for the derivation of the following expression.
            inty_za_cor(i,j,0) = C1_90 * (4.75_rt*(SpV5[4]-SpV5[0]) + 5.5_rt*(SpV5[3]-SpV5[1])) * dp_sfc;
        }
        inty_za(i,j,0) = 0.5_rt*(za(i,j,0) + za(i,j+1,0)) + inty_za_cor(i,j,0);
    });
}

///
/// @brief Finds the correction to an integral of the geopotential anomaly along the faces from the
///        reference interfaces, taking nonlinearities in the equation of state into account.
///
/// @tparam form            The equation of state to use
/// @param bx               The velocity points, in a single layer
/// @param T_int_0          Temperatures on the reference interface on the low-index side of a
///                         velocity point [C ~> degC]
/// @param T_int_1          Temperatures on the reference interface on the high-index side of a
///                         velocity point [C ~> degC]
/// @param S_int_0          Salinities on the reference interface on the low-index side of a velocity
///                         point [S ~> ppt]
/// @param S_int_1          Salinities on the reference interface on the high-index side of a
///                         velocity point [S ~> ppt]
/// @param p_int_0          Pressures on the reference interface on the low-index side of a velocity
///                         point [R L2 T-2 ~> Pa]
/// @param p_int_1          Pressures on the reference interface on the high-index side of a
///                         velocity point [R L2 T-2 ~> Pa]
/// @param za_nonlin        Deviations in the previous version of the integral of the geopotential
///                         anomaly for the reference interface from the value that would be obtained
///                         from assuming that pressure varies linearly with depth along that
///                         interface [L2 T-2 ~> m2 s-2].
/// @param dp_int           The change in pressure along the reference interface [R L2 T-2 ~> Pa]
/// @param alpha_ref        A reference specific volume [R-1 ~> m3 kg-1] that is used to reduce the
///                         impact of truncation errors.
/// @param EOS              Equation of state structure
/// @param dc               The parameters of the Wright equations of state
/// @param za_cor_ri        The correction to the integral of the geopotential anomaly based on the
///                         reference interface calculations [L2 T-2 ~> m2 s-2]
///
template <int form>
void PFV_nonBouss_za_cor_ri(const Box& bx,
                            Array4<const Real> const& T_int_0,
                            Array4<const Real> const& T_int_1,
                            Array4<const Real> const& S_int_0,
                            Array4<const Real> const& S_int_1,
                            Array4<const Real> const& p_int_0,
                            Array4<const Real> const& p_int_1,
                            Array4<const Real> const& za_nonlin,
                            Array4<const Real> const& dp_int,
                            const Real alpha_ref,
                            const EOS_C& EOS,
                            const EOS_density_coeffs& dc,
                            Array4<Real>       const& za_cor_ri)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        /// This expression assumes that temperature and salinity vary linearly with pressure
        /// between the corners of the reference interfaces found above to get a correction to
        /// intx_pa that takes nonlinearities in the equation of state into account.
        /// It is derived from a 5 point quadrature estimate of the integral with a large-scale
        /// linear correction so that the pressures and heights match at the end-points.  It turns
        /// out that this linear correction cancels out the mid-point specific volume.
        /// This can be used without masking because dp_int_x and intx_za_nonlin are 0 over land.
        /// Temperatures at five quadrature points [C ~> degC]
        Real T5[5];
        /// Salinities at five quadrature points [S ~> ppt]
        Real S5[5];
        /// Pressures at five quadrature points for use with the equation of state [R L2 T-2 ~> Pa]
        Real p5[5];
        /// Specific volume anomalies at five quadrature points [R-1 ~> m3 kg-1]
        Real SpV5[5];
        T5[0] = T_int_0(i,j,0) ; S5[0] = S_int_0(i,j,0) ; p5[0] = p_int_0(i,j,0);
        T5[4] = T_int_1(i,j,0) ; S5[4] = S_int_1(i,j,0) ; p5[4] = p_int_1(i,j,0);
        T5[1] = 0.25_rt*(3.0_rt*T5[0] + T5[4]) ; T5[3] = 0.25_rt*(3.0_rt*T5[4] + T5[0]);
        T5[2] = 0.5_rt*(T5[4] + T5[0]);
        S5[1] = 0.25_rt*(3.0_rt*S5[0] + S5[4]) ; S5[3] = 0.25_rt*(3.0_rt*S5[4] + S5[0]);
        S5[2] = 0.5_rt*(S5[4] + S5[0]);
        p5[1] = 0.25_rt*(3.0_rt*p5[0] + p5[4]) ; p5[3] = 0.25_rt*(3.0_rt*p5[4] + p5[0]);
        p5[2] = 0.5_rt*(p5[4] + p5[0]);
        for (int m = 0; m < 5; ++m) {
            SpV5[m] = calculate_spec_vol_point<form>(T5[m], S5[m], p5[m], alpha_ref, EOS, dc);
        }

        /// Note the consistency with the linear form below because (4.75 + 5.5/2) / 90 = 1/12
        za_cor_ri(i,j,0) = C1_90 * (4.75_rt*(SpV5[4]-SpV5[0]) + 5.5_rt*(SpV5[3]-SpV5[1])) *
                           dp_int(i,j,0) - za_nonlin(i,j,0);
    });
}

void PressureForce_FV_nonBouss(const Box& bxH0,
                               const Box& bxQ0,
                               const Box& bxU0,
                               const Box& bxV0,
                               const Box& bxHface,
                               const Box& bxHbuf,
                               const Box& bxHisop,
                               const Box& bxUintf,
                               const Box& bxVintf,
                               Array4<const Real> const& h,
                               Array4<const Real> const& T,
                               Array4<const Real> const& S,
                               const Real P_Ref,
                               const EOS_C& EOS,
                               Array4<Real>       const& PFu,
                               Array4<Real>       const& PFv,
                               const Real Z_ref,
                               Array4<const Real> const& bathyT,
                               Array4<const Real> const& meanSL,
                               Array4<const Real> const& IdxCu,
                               Array4<const Real> const& IdyCv,
                               Array4<const Real> const& mask2dCu,
                               Array4<const Real> const& mask2dCv,
                               const Real g_Earth,
                               const Real H_to_RZ,
                               const Real H_subroundoff,
                               const bool semi_Boussinesq,
                               const int nk_rho_varies,
                               Array4<const Real> const& Rlay,
                               const PF_FV_opts_CS_C& CS,
                               const bool use_tidal_sal_file,
                               const bool use_tidal_sal_prev,
                               const Real sal_scalar,
                               const int nc,
                               const Real* freq,
                               const Real* phase0,
                               const Real* amp,
                               const Real* love_no,
                               const int* tide_struct,
                               const Real* tide_fn,
                               const Real* tide_un,
                               Array4<const Real> const& sin_struct,
                               Array4<const Real> const& cos_struct,
                               Array4<const Real> const& cosphasesal,
                               Array4<const Real> const& sinphasesal,
                               Array4<const Real> const& ampsal,
                               Array4<const Real> const& cosphase_prev,
                               Array4<const Real> const& sinphase_prev,
                               Array4<const Real> const& amp_prev,
                               const Real now,
                               const bool have_ALE,
                               Array4<Real>       const& sal_u,
                               Array4<Real>       const& sal_v,
                               Array4<Real>       const& tides_u,
                               Array4<Real>       const& tides_v,
                               Array4<const Real> const& p_atm,
                               Array4<Real>       const& e_tidal_eq,
                               Array4<Real>       const& e_tidal_sal,
                               Array4<Real>       const& e_sal_and_tide,
                               Array4<Real>       const& e_sal_diag,
                               Array4<Real>       const& MassWt_u,
                               Array4<Real>       const& MassWt_v,
                               Array4<Real>       const& T_t,
                               Array4<Real>       const& T_b,
                               Array4<Real>       const& S_t,
                               Array4<Real>       const& S_b,
                               Array4<Real>       const& pbce,
                               Array4<Real>       const& eta)
{
    BL_PROFILE("PressureForce_FV_nonBouss");

    /// The index of the bottom layer
    const int nz = bxH0.bigEnd(2);
    /// The number of layers at the top where the density does not track any target density
    const int nkmb = nk_rho_varies;

    const Box h_bx = Box(h);
    const Box PFu_bx = Box(PFu);
    const Box PFv_bx = Box(PFv);
    const auto box2d = [](int ilo, int jlo, int ihi, int jhi) {
        return Box(IntVect(ilo, jlo, 0), IntVect(ihi, jhi, 0));
    };
    const auto box3d = [](int ilo, int jlo, int klo, int ihi, int jhi, int khi) {
        return Box(IntVect(ilo, jlo, klo), IntVect(ihi, jhi, khi));
    };
    const Box hface_2d = box2d(bxHface.smallEnd(0), bxHface.smallEnd(1), bxHface.bigEnd(0), bxHface.bigEnd(1));
    const Box u_2d = box2d(bxU0.smallEnd(0), bxU0.smallEnd(1), bxU0.bigEnd(0), bxU0.bigEnd(1));
    const Box v_2d = box2d(bxV0.smallEnd(0), bxV0.smallEnd(1), bxV0.bigEnd(0), bxV0.bigEnd(1));
    const Box h_2d = box2d(h_bx.smallEnd(0), h_bx.smallEnd(1), h_bx.bigEnd(0), h_bx.bigEnd(1));
    const Box uh_2d = box2d(PFu_bx.smallEnd(0), h_bx.smallEnd(1), PFu_bx.bigEnd(0), h_bx.bigEnd(1));
    const Box hv_2d = box2d(h_bx.smallEnd(0), PFv_bx.smallEnd(1), h_bx.bigEnd(0), PFv_bx.bigEnd(1));
    const int kintf_lo = bxH0.smallEnd(2);

    /// Interface pressure [R L2 T-2 ~> Pa].
    FArrayBox p_fab(box3d(h_bx.smallEnd(0), h_bx.smallEnd(1), kintf_lo, h_bx.bigEnd(0), h_bx.bigEnd(1), nz+1),
                    1, The_Async_Arena());
    Array4<Real> const p = p_fab.array();
    /// The geopotential anomaly (i.e. g*e + alpha_0*pressure) at the interfaces [L2 T-2 ~> m2 s-2].
    FArrayBox za_fab(p_fab.box(), 1, The_Async_Arena());
    Array4<Real> const za = za_fab.array();
    /// The change in geopotential anomaly between the top and bottom of a layer [L2 T-2 ~> m2 s-2].
    FArrayBox dza_fab(box3d(h_bx.smallEnd(0), h_bx.smallEnd(1), 0, h_bx.bigEnd(0), h_bx.bigEnd(1), nz),
                      1, The_Async_Arena());
    Array4<Real> const dza = dza_fab.array();
    /// The vertical integral in depth of the pressure anomaly less the pressure anomaly at the top of
    /// the layer [R L4 T-4 ~> Pa m2 s-2].
    FArrayBox intp_dza_fab(dza_fab.box(), 1, The_Async_Arena());
    Array4<Real> const intp_dza = intp_dza_fab.array();
    /// The change in intx_za through a layer [L2 T-2 ~> m2 s-2].
    FArrayBox intx_dza_fab(box3d(PFu_bx.smallEnd(0), h_bx.smallEnd(1), 0, PFu_bx.bigEnd(0), h_bx.bigEnd(1), nz),
                           1, The_Async_Arena());
    Array4<Real> const intx_dza = intx_dza_fab.array();
    /// The change in inty_za through a layer [L2 T-2 ~> m2 s-2].
    FArrayBox inty_dza_fab(box3d(h_bx.smallEnd(0), PFv_bx.smallEnd(1), 0, h_bx.bigEnd(0), PFv_bx.bigEnd(1), nz),
                           1, The_Async_Arena());
    Array4<Real> const inty_dza = inty_dza_fab.array();
    /// The zonal integral of the geopotential anomaly along the interfaces, divided by the grid
    /// spacing [L2 T-2 ~> m2 s-2].
    FArrayBox intx_za_fab(box3d(PFu_bx.smallEnd(0), h_bx.smallEnd(1), kintf_lo,
                                PFu_bx.bigEnd(0), h_bx.bigEnd(1), nz+1), 1, The_Async_Arena());
    Array4<Real> const intx_za = intx_za_fab.array();
    /// The meridional integral of the geopotential anomaly along the interfaces, divided by the grid
    /// spacing [L2 T-2 ~> m2 s-2].
    FArrayBox inty_za_fab(box3d(h_bx.smallEnd(0), PFv_bx.smallEnd(1), kintf_lo,
                                h_bx.bigEnd(0), PFv_bx.bigEnd(1), nz+1), 1, The_Async_Arena());
    Array4<Real> const inty_za = inty_za_fab.array();
    /// The (positive) change in pressure across a layer [R L2 T-2 ~> Pa].
    FArrayBox dp_fab(h_2d, 1, The_Async_Arena());
    Array4<Real> const dp = dp_fab.array();
    /// The bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
    FArrayBox e_sal_fab(h_2d, 1, The_Async_Arena());
    Array4<Real> const e_sal = e_sal_fab.array();
    /// Temperature of top layer used with correction_intxpa [C ~> degC]
    FArrayBox T_top_fab(h_2d, 1, The_Async_Arena());
    Array4<Real> const T_top = T_top_fab.array();
    /// Salinity of top layer used with correction_intxpa [S ~> ppt]
    FArrayBox S_top_fab(h_2d, 1, The_Async_Arena());
    Array4<Real> const S_top = S_top_fab.array();
    /// Temporary array of temperatures where layers that are lighter than the mixed layer have the
    /// mixed layer's properties [C ~> degC].
    FArrayBox T_tmp_fab;
    /// Temporary array of salinities where layers that are lighter than the mixed layer have the
    /// mixed layer's properties [S ~> ppt].
    FArrayBox S_tmp_fab;
    /// T_tmp, or T when no layers are replaced [C ~> degC].
    Array4<const Real> T_use;
    /// S_tmp, or S when no layers are replaced [S ~> ppt].
    Array4<const Real> S_use;

    /// If true, use the atmospheric pressure.
    const bool use_p_atm = (p_atm.p != nullptr);
    /// If true, density is calculated from T & S using an equation of state.
    const bool use_EOS = (EOS.form_of_EOS != 0);
    /// If true, use an ALE pressure reconstruction.
    bool use_ALE = false;
    if (have_ALE) use_ALE = CS.reconstruct && use_EOS;

    /// The parameters of the Wright equations of state
    EOS_density_coeffs dc;
    dc.wright      = eos_wright_coeffs();
    dc.wright_full = eos_wright_full_coeffs();
    dc.wright_red  = eos_wright_red_coeffs();

    /// A factor to convert from thickness units (H) to pressure units
    /// [R L2 T-2 H-1 ~> Pa m-1 or Pa m2 kg-1].
    const Real H_to_RL2_T2 = g_Earth*H_to_RZ;
    /// A thickness that is so small it is usually lost in roundoff and can be neglected [R L2 T-2 ~> Pa].
    const Real dp_neglect = g_Earth*H_to_RZ * H_subroundoff;
    /// A reference specific volume [R-1 ~> m3 kg-1] that is used to reduce the impact of truncation
    /// errors.
    const Real alpha_ref = 1.0_rt / CS.rho_ref;
    /// The inverse of GV%g_Earth [T2 Z L-2 ~> s2 m-1]
    const Real I_gEarth = 1.0_rt / g_Earth;
    /// nonvanshed pressure [R L2 T-2 ~> Pa]
    const Real p_nonvanished = g_Earth*H_to_RZ*CS.h_nonvanished;
    /// A minimal layer thickness that indicates that a layer is thick enough to usefully reestimate
    /// the pressure integral across the interface below it [H ~> m or kg m-2]
    const Real h_nonvanished = CS.h_nonvanished;
    /// A scaling of the surface pressure gradients to allow the use of a reduced gravity model [nondim].
    const Real GFS_scale = CS.GFS_scale;

    if (CS.do_MassWt_diag) {
        FArrayBox(MassWt_u).setVal<RunOn::Device>(0.0_rt) ; FArrayBox(MassWt_v).setVal<RunOn::Device>(0.0_rt);
    }

    if (use_p_atm) {
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            p(i,j,0) = p_atm(i,j,0);
        });
    } else {
        /// oneatm = 101325.0 * US%Pa_to_RL2_T2 ! 1 atm scaled to [R L2 T-2 ~> Pa]
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            p(i,j,0) = 0.0_rt; /// or oneatm
        });
    }
    ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        for (int k = 1; k <= nz+1; ++k) {
            p(i,j,k) = p(i,j,k-1) + H_to_RL2_T2 * h(i,j,k-1);
        }
    });

    if (use_EOS) {
        ///   With a bulk mixed layer, replace the T & S of any layers that are
        /// lighter than the buffer layer with the properties of the buffer
        /// layer.  These layers will be massless anyway, and it avoids any
        /// formal calculations with hydrostatically unstable profiles.
        if (nkmb>0) {
            const Box tmp_bx = box3d(h_bx.smallEnd(0), h_bx.smallEnd(1), 0, h_bx.bigEnd(0), h_bx.bigEnd(1), nz);
            T_tmp_fab.resize(tmp_bx, 1, The_Async_Arena());
            S_tmp_fab.resize(tmp_bx, 1, The_Async_Arena());
            Array4<Real> const T_tmp = T_tmp_fab.array();
            Array4<Real> const S_tmp = S_tmp_fab.array();
            T_use = T_tmp ; S_use = S_tmp;

            if (bxHbuf.ok()) {
                ParallelFor(bxHbuf, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    T_tmp(i,j,k) = T(i,j,k) ; S_tmp(i,j,k) = S(i,j,k);
                });
            }
            const Box isop_2d = box2d(bxHisop.smallEnd(0), bxHface.smallEnd(1), bxHisop.bigEnd(0),
                                      bxHface.bigEnd(1));
            dispatch_EOS_form("PressureForce_FV_nonBouss", EOS.form_of_EOS, false, [&](auto form_c, auto)
            {
                constexpr int form = decltype(form_c)::value;
                PFV_isop_TS<form>(isop_2d, bxHisop.smallEnd(2), bxHisop.bigEnd(2), nkmb-1, T, S, P_Ref,
                                  Rlay, EOS, dc, T_tmp, S_tmp);
            });
        } else {
            T_use = T ; S_use = S;
        }
    }

    /// T_t, T_b, S_t and S_b were set by PressureForce_FV_pre when use_ALE and CS%Recon_Scheme is 1, 2 or 3.
    if (CS.reset_intxpa_integral && !(use_ALE && ((CS.Recon_Scheme == 1) ||
        (CS.Recon_Scheme == 2) || (CS.Recon_Scheme == 3)))) {
        ParallelFor(bxHface, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            T_b(i,j,k) = T(i,j,k) ; S_b(i,j,k) = S(i,j,k);
        });
    }

    /// A copy of p(:,:,1) passed to the density integrals [R L2 T-2 ~> Pa]
    FArrayBox p_top_fab;
    /// A copy of p(:,:,nz+1) passed to the density integrals [R L2 T-2 ~> Pa]
    FArrayBox p_bot_fab;
    if (use_EOS) {
        p_top_fab.resize(h_2d, 1, The_Async_Arena());
        p_bot_fab.resize(h_2d, 1, The_Async_Arena());
        Array4<Real> const p_top = p_top_fab.array();
        Array4<Real> const p_bot = p_bot_fab.array();
        ParallelFor(h_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            p_top(i,j,0) = p(i,j,0);
            p_bot(i,j,0) = p(i,j,nz+1);
        });
    }
    /// Calculate 4 integrals through the layer that are required in the
    /// subsequent calculation.
    if (use_EOS) {
        Array4<const Real> const p_top = p_top_fab.const_array();
        Array4<const Real> const p_bot = p_bot_fab.const_array();
        if ( use_ALE && CS.Recon_Scheme > 0 ) {
            if ( CS.Recon_Scheme == 1 || CS.Recon_Scheme == 3 ) {
                int_spec_vol_dp_generic_plm(bxH0, bxQ0, bxHface, T_t, T_b, S_t, S_b, p, alpha_ref, dp_neglect,
                                            p_bot, EOS, dza, intp_dza, intx_dza, inty_dza, p_top, CS.MassWghtInterp,
                                            CS.MassWghtInterpVanOnly, p_nonvanished);
            } else if ( CS.Recon_Scheme == 2 ) {
                AMREX_ABORT_LOC("PressureForce_FV_nonBouss: int_spec_vol_dp_generic_ppm does not exist yet.");
                ///  call int_spec_vol_dp_generic_ppm ( tv%T(:,:,k), T_t(:,:,k), T_b(:,:,k), &
                ///            tv%S(:,:,k), S_t(:,:,k), S_b(:,:,k), p(:,:,K), p(:,:,K+1), &
                ///            alpha_ref, G%HI, tv%eqn_of_state, dza(:,:,k), intp_dza(:,:,k), &
                ///            intx_dza(:,:,k), inty_dza(:,:,k), P_surf=p(:,:,1), MassWghtInterp=CS%MassWghtInterp)
            }
        } else {
            int_specific_vol_dp_tr(bxH0, bxQ0, bxU0, bxV0, bxHface, T_use, S_use, p, alpha_ref, EOS, dza,
                                   intp_dza, intx_dza, inty_dza, p_bot, p_top, dp_neglect, CS.MassWghtInterp,
                                   CS.MassWghtInterpVanOnly, p_nonvanished);
        }
        if (CS.do_MassWt_diag) {
            diagnose_mass_weight_p(bxH0, bxU0, bxV0, p, p_bot, p_top, dp_neglect, CS.MassWghtInterp, MassWt_u,
                                   MassWt_v, CS.MassWghtInterpVanOnly, p_nonvanished);
        }
    } else {
        for (int k = 0; k <= nz; ++k) {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                /// The in-situ specific volume, averaged over a layer, less alpha_ref [R-1 ~> m3 kg-1].
                const Real alpha_anom = 1.0_rt / Rlay(k,0,0) - alpha_ref;
                dp(i,j,0) = H_to_RL2_T2 * h(i,j,k);
                dza(i,j,k) = alpha_anom * dp(i,j,0);
                intp_dza(i,j,k) = 0.5_rt * alpha_anom * (dp(i,j,0)*dp(i,j,0));
            });
            ParallelFor(u_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                /// The in-situ specific volume, averaged over a layer, less alpha_ref [R-1 ~> m3 kg-1].
                const Real alpha_anom = 1.0_rt / Rlay(k,0,0) - alpha_ref;
                intx_dza(i,j,k) = 0.5_rt * alpha_anom * (dp(i,j,0)+dp(i+1,j,0));
            });
            ParallelFor(v_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                /// The in-situ specific volume, averaged over a layer, less alpha_ref [R-1 ~> m3 kg-1].
                const Real alpha_anom = 1.0_rt / Rlay(k,0,0) - alpha_ref;
                inty_dza(i,j,k) = 0.5_rt * alpha_anom * (dp(i,j,0)+dp(i,j+1,0));
            });
        }
    }

    ///   The bottom geopotential anomaly is calculated first so that the increments
    /// to the geopotential anomalies can be reused.  Alternately, the surface
    /// geopotential could be calculated directly with separate calls to
    /// int_specific_vol_dp with alpha_ref=0, and the anomalies used going
    /// downward, which would relieve the need for dza, intp_dza, intx_dza, and
    /// inty_dza to be 3-D arrays.

    /// Sum vertically to determine the surface geopotential anomaly.
    ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        za(i,j,nz+1) = alpha_ref*p(i,j,nz+1) - g_Earth*bathyT(i,j,0);
        for (int k = nz; k >= 0; --k) {
            za(i,j,k) = za(i,j,k+1) + dza(i,j,k);
        }
    });

    /// Calculate and add self-attraction and loading (SAL) geopotential height anomaly to interface height.
    if (CS.calculate_SAL) {
        AMREX_ABORT_LOC("PressureForce_FV_nonBouss: calc_SAL not yet implemented");
        if (CS.sal_use_bpa) {
            /// Total bottom pressure for self-attraction and loading. Used if CALCULATE_SAL is True and
            /// SAL_USE_BPA is True [R L2 T-2 ~> Pa].
            FArrayBox pbot_fab(h_2d, 1, The_Async_Arena());
            Array4<Real> const pbot = pbot_fab.array();
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                pbot(i,j,0) = p(i,j,nz+1);
            });
            /// call calc_SAL(bxH0, bxHface, pbot_a, e_sal_a, sal_opts, SAL_CSp, Domain, tmp_scale=Z_to_m)
        } else {
            /// Sea surfae height anomaly for self-attraction and loading. Used if CALCULATE_SAL is True and
            /// SAL_USE_BPA is False [Z ~> m].
            FArrayBox SSH_fab(h_2d, 1, The_Async_Arena());
            Array4<Real> const SSH = SSH_fab.array();
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                SSH(i,j,0) = (za(i,j,0) - alpha_ref*p(i,j,0)) * I_gEarth - Z_ref;
                /// Remove above sea level topography at floodable cells
                SSH(i,j,0) = SSH(i,j,0) - amrex::max(-bathyT(i,j,0)-meanSL(i,j,0), 0.0_rt);
            });
            /// call calc_SAL(bxH0, bxHface, SSH_a, e_sal_a, sal_opts, SAL_CSp, Domain, tmp_scale=Z_to_m)
        }

        /// This gives new answers after the change of separating SAL from tidal forcing module.
        if ((CS.tides_answer_date>20230630) || (!semi_Boussinesq) || (!CS.tides)) {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                za(i,j,0) = za(i,j,0) - g_Earth * e_sal(i,j,0);
            });
        }
    }

    /// Calculate and add tidal geopotential height anomaly to interface height.
    if (CS.tides) {
        if ((CS.tides_answer_date>20230630) || (!semi_Boussinesq)) {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                za(i,j,0) = za(i,j,0) - g_Earth * (e_tidal_eq(i,j,0) + e_tidal_sal(i,j,0));
            });
        } else {  /// This block recreates older answers with tides.
            if (!CS.calculate_SAL) e_sal_fab.setVal<RunOn::Device>(0.0_rt);
            calc_tidal_forcing_legacy(bxHface, e_sal, e_sal_and_tide, e_tidal_eq, e_tidal_sal, now,
                                      use_tidal_sal_file, use_tidal_sal_prev, sal_scalar, nc, freq, phase0, amp,
                                      love_no, tide_struct, tide_fn, tide_un, sin_struct, cos_struct, cosphasesal,
                                      sinphasesal, ampsal, cosphase_prev, sinphase_prev, amp_prev);
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                za(i,j,0) = za(i,j,0) - g_Earth * e_sal_and_tide(i,j,0);
            });
        }
    }

    /// Find the height anomalies at the interfaces.  If there are no tides and no SAL,
    /// there is no need to correct za, but omitting this changes answers at roundoff.
    ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        for (int k = 0; k <= nz; ++k) {
            za(i,j,k+1) = za(i,j,k) - dza(i,j,k);
        }
    });

    if (CS.debug) {
        AMREX_ABORT_LOC("PressureForce_FV_nonBouss: checksums (hchksum) not yet implemented");
        /// call hchksum(za, "Pre-correction za", HI, haloshift=1, unscale=L_T_to_m_s**2)
        /// call hchksum(p, "Pre-correction p", HI, haloshift=1, unscale=RL2_T2_to_Pa)
    }

    ///   With an ice-shelf or icebergs, this linearity condition might need to be applied
    /// to a sub-surface interface.
    if (CS.correction_intxpa || CS.reset_intxpa_integral) {
        /// Determine surface temperature and salinity for use in the pressure gradient corrections
        if (use_ALE && (CS.Recon_Scheme > 0)) {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                T_top(i,j,0) = T_t(i,j,0) ; S_top(i,j,0) = S_t(i,j,0);
            });
        } else {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                T_top(i,j,0) = T(i,j,0) ; S_top(i,j,0) = S(i,j,0);
            });
        }
    }

    if (CS.correction_intxpa) {
        /// This version makes a 5 point quadrature correction for hydrostatic variations in surface
        /// pressure under ice.
        /// Correction for curvature in intx_za [L2 T-2 ~> m2 s-2]
        FArrayBox intx_za_cor_fab(uh_2d, 1, The_Async_Arena());
        /// Correction for curvature in inty_za [L2 T-2 ~> m2 s-2]
        FArrayBox inty_za_cor_fab(hv_2d, 1, The_Async_Arena());
        Array4<Real> const intx_za_cor = intx_za_cor_fab.array();
        Array4<Real> const inty_za_cor = inty_za_cor_fab.array();
        dispatch_EOS_form("PressureForce_FV_nonBouss", EOS.form_of_EOS, true, [&](auto form_c, auto)
        {
            constexpr int form = decltype(form_c)::value;
            PFV_nonBouss_intx_za_cor<form>(u_2d, p, za, T_top, S_top, alpha_ref, EOS, dc, intx_za_cor, intx_za);
            PFV_nonBouss_inty_za_cor<form>(v_2d, p, za, T_top, S_top, alpha_ref, EOS, dc, inty_za_cor, inty_za);
        });
    } else {
        ///   This order of integrating upward and then downward again is necessary with
        /// a nonlinear equation of state, so that the surface geopotentials will go
        /// linearly between the values at thickness points, but the bottom geopotentials
        /// will not now be linear at the sub-grid-scale.  Doing this ensures no motion
        /// with flat isopycnals, even with a nonlinear equation of state.
        ParallelFor(u_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            intx_za(i,j,0) = 0.5_rt*(za(i,j,0) + za(i+1,j,0));
        });
        ParallelFor(v_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            inty_za(i,j,0) = 0.5_rt*(za(i,j,0) + za(i,j+1,0));
        });
    }

    ParallelFor(u_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        for (int k = 0; k <= nz; ++k) {
            intx_za(i,j,k+1) = intx_za(i,j,k) - intx_dza(i,j,k);
        }
    });
    ParallelFor(v_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        for (int k = 0; k <= nz; ++k) {
            inty_za(i,j,k+1) = inty_za(i,j,k) - inty_dza(i,j,k);
        }
    });

    if (CS.debug) {
        AMREX_ABORT_LOC("PressureForce_FV_nonBouss: checksums (uvchksum) not yet implemented");
        /// call uvchksum("Prelim int[xy]_za", intx_za, inty_za, HI, haloshift=0, &
        ///               symmetric=symmetric, scalar_pair=.true., unscale=L_T_to_m_s**2)
        /// call uvchksum("Prelim int[xy]_dza", intx_dza, inty_dza, HI, haloshift=0, &
        ///               symmetric=symmetric, scalar_pair=.true., unscale=L_T_to_m_s**2)
    }

    if (CS.reset_intxpa_integral) {
        /// Having stored the pressure gradient info, we can work out where the first nonvanished layers is
        /// reset intx_za there, then adjust intx_za throughout the water column.
        /// If true, use flattest interface rather than top for reset integral in cases where no best
        /// nonvanished interface
        const bool reset_intxpa_flattest = CS.reset_intxpa_flattest;

        /// Temperatures on the reference interface to the west of a u-point [C ~> degC]
        FArrayBox T_int_W_fab(uh_2d, 1, The_Async_Arena());
        /// Temperatures on the reference interface to the east of a u-point [C ~> degC]
        FArrayBox T_int_E_fab(uh_2d, 1, The_Async_Arena());
        /// Salinities on the reference interface to the west of a u-point [S ~> ppt]
        FArrayBox S_int_W_fab(uh_2d, 1, The_Async_Arena());
        /// Salinities on the reference interface to the east of a u-point [S ~> ppt]
        FArrayBox S_int_E_fab(uh_2d, 1, The_Async_Arena());
        /// Pressures on the reference interface to the west of a u-point [R L2 T-2 ~> Pa]
        FArrayBox p_int_W_fab(uh_2d, 1, The_Async_Arena());
        /// Pressures on the reference interface to the east of a u-point [R L2 T-2 ~> Pa]
        FArrayBox p_int_E_fab(uh_2d, 1, The_Async_Arena());
        /// Deviations in the previous version of intx_pa for the reference interface from the value that
        /// would be obtained from assuming that pressure varies linearly with depth along that interface
        /// [R L2 T-2 ~> Pa].
        FArrayBox intx_za_nonlin_fab(uh_2d, 1, The_Async_Arena());
        /// The change in x in pressure along the reference interface [R L2 T-2 ~> Pa]
        FArrayBox dp_int_x_fab(uh_2d, 1, The_Async_Arena());
        /// The correction to intx_za based on the reference interface calculations [L2 T-2 ~> m2 s-2]
        FArrayBox intx_za_cor_ri_fab(uh_2d, 1, The_Async_Arena());
        /// If true, try to find a u-point interface that would provide a better estimate of the curvature
        /// terms in the intx_pa.
        IArrayBox seek_x_cor_fab(uh_2d, 1, The_Async_Arena());
        /// If using flattest interface for reset integral, store x interface differences [R L2 T-2 ~> Pa]
        FArrayBox delta_p_x_fab(uh_2d, 1, The_Async_Arena());
        Array4<Real> const T_int_W = T_int_W_fab.array();
        Array4<Real> const T_int_E = T_int_E_fab.array();
        Array4<Real> const S_int_W = S_int_W_fab.array();
        Array4<Real> const S_int_E = S_int_E_fab.array();
        Array4<Real> const p_int_W = p_int_W_fab.array();
        Array4<Real> const p_int_E = p_int_E_fab.array();
        Array4<Real> const intx_za_nonlin = intx_za_nonlin_fab.array();
        Array4<Real> const dp_int_x = dp_int_x_fab.array();
        Array4<Real> const intx_za_cor_ri = intx_za_cor_ri_fab.array();
        Array4<int>  const seek_x_cor = seek_x_cor_fab.array();
        Array4<Real> const delta_p_x = delta_p_x_fab.array();

        /// Zero out the 2-d arrays that will be set from various reference interfaces.
        T_int_W_fab.setVal<RunOn::Device>(0.0_rt) ; S_int_W_fab.setVal<RunOn::Device>(0.0_rt);
        p_int_W_fab.setVal<RunOn::Device>(0.0_rt);
        T_int_E_fab.setVal<RunOn::Device>(0.0_rt) ; S_int_E_fab.setVal<RunOn::Device>(0.0_rt);
        p_int_E_fab.setVal<RunOn::Device>(0.0_rt);
        intx_za_nonlin_fab.setVal<RunOn::Device>(0.0_rt) ; intx_za_cor_ri_fab.setVal<RunOn::Device>(0.0_rt);
        dp_int_x_fab.setVal<RunOn::Device>(0.0_rt);
        ParallelFor(u_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            seek_x_cor(i,j,0) = (mask2dCu(i,j,0) > 0.0_rt);
            delta_p_x(i,j,0)  = 0.0_rt;
        });

        ParallelFor(u_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            if (seek_x_cor(i,j,0)) {
                if ((p(i+1,j,1) >= p(i,j,0)) && (p(i,j,1) >= p(i+1,j,0))) {
                    /// This is the typical case in the open ocean, so use the topmost interface.
                    T_int_W(i,j,0) = T_top(i,j,0) ; T_int_E(i,j,0) = T_top(i+1,j,0);
                    S_int_W(i,j,0) = S_top(i,j,0) ; S_int_E(i,j,0) = S_top(i+1,j,0);
                    p_int_W(i,j,0) = p(i,j,0) ; p_int_E(i,j,0) = p(i+1,j,0);
                    intx_za_nonlin(i,j,0) = intx_za(i,j,0) - 0.5_rt*(za(i,j,0) + za(i+1,j,0));
                    dp_int_x(i,j,0) = p(i+1,j,0)-p(i,j,0);
                    seek_x_cor(i,j,0) = 0;
                }
            }
        });

        ParallelFor(u_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            if (seek_x_cor(i,j,0)) {
                for (int k = 0; k <= nz; ++k) {
                    /// Find the topmost layer for which both sides are nonvanished and mass-weighting is not
                    /// activated in the subgrid interpolation.
                    if (((h(i,j,k) > h_nonvanished) && (h(i+1,j,k) > h_nonvanished)) &&
                        (amrex::max(amrex::max(0.0_rt, p(i,j,0)-p(i+1,j,k+1)), p(i+1,j,0)-p(i,j,k+1)) <= 0.0_rt)) {
                        /// Store properties at the bottom of this cell to get a "good estimate" for intxpa at
                        /// the interface below this cell (it might have quadratic pressure dependence if sloped)
                        T_int_W(i,j,0) = T_b(i,j,k) ; T_int_E(i,j,0) = T_b(i+1,j,k);
                        S_int_W(i,j,0) = S_b(i,j,k) ; S_int_E(i,j,0) = S_b(i+1,j,k);
                        p_int_W(i,j,0) = p(i,j,k+1) ; p_int_E(i,j,0) = p(i+1,j,k+1);

                        intx_za_nonlin(i,j,0) = intx_za(i,j,k+1) - 0.5_rt*(za(i,j,k+1) + za(i+1,j,k+1));
                        dp_int_x(i,j,0) = p(i+1,j,k+1)-p(i,j,k+1);
                        seek_x_cor(i,j,0) = 0;
                        break;
                    }
                }
            }
        });

        if (reset_intxpa_flattest) {
            /// There are still points where a correction is needed, so use flattest interface
            ParallelFor(u_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                if (seek_x_cor(i,j,0)) {
                    /// choose top layer first
                    T_int_W(i,j,0) = T_top(i,j,0) ; T_int_E(i,j,0) = T_top(i+1,j,0);
                    S_int_W(i,j,0) = S_top(i,j,0) ; S_int_E(i,j,0) = S_top(i+1,j,0);
                    p_int_W(i,j,0) = p(i,j,0) ; p_int_E(i,j,0) = p(i+1,j,0);
                    intx_za_nonlin(i,j,0) = intx_za(i,j,0) - 0.5_rt*(za(i,j,0) + za(i+1,j,0));
                    dp_int_x(i,j,0) = p(i+1,j,0)-p(i,j,0);
                    delta_p_x(i,j,0) = amrex::Math::abs(p(i+1,j,0)-p(i,j,0));
                    for (int k = 0; k <= nz; ++k) {
                        if (amrex::Math::abs(p(i+1,j,k+1)-p(i,j,k+1)) < delta_p_x(i,j,0)) {
                            /// bottom of layer is less sloped than top. Use this layer
                            delta_p_x(i,j,0) = amrex::Math::abs(p(i+1,j,k+1)-p(i,j,k+1));
                            T_int_W(i,j,0) = T_b(i,j,k) ; T_int_E(i,j,0) = T_b(i+1,j,k);
                            S_int_W(i,j,0) = S_b(i,j,k) ; S_int_E(i,j,0) = S_b(i+1,j,k);
                            p_int_W(i,j,0) = p(i,j,k+1) ; p_int_E(i,j,0) = p(i+1,j,k+1);
                            intx_za_nonlin(i,j,0) = intx_za(i,j,k+1) - 0.5_rt*(za(i,j,k+1) + za(i+1,j,k+1));
                            dp_int_x(i,j,0) = p(i+1,j,k+1)-p(i,j,k+1);
                        }
                    }
                    seek_x_cor(i,j,0) = 0;
                }
            });
        } else {
            /// There are still points where a correction is needed, so use the top interface.
            ParallelFor(u_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                if (seek_x_cor(i,j,0)) {
                    T_int_W(i,j,0) = T_top(i,j,0) ; T_int_E(i,j,0) = T_top(i+1,j,0);
                    S_int_W(i,j,0) = S_top(i,j,0) ; S_int_E(i,j,0) = S_top(i+1,j,0);
                    p_int_W(i,j,0) = p(i,j,0) ; p_int_E(i,j,0) = p(i+1,j,0);
                    intx_za_nonlin(i,j,0) = intx_za(i,j,0) - 0.5_rt*(za(i,j,0) + za(i+1,j,0));
                    dp_int_x(i,j,0) = p(i+1,j,0)-p(i,j,0);
                    seek_x_cor(i,j,0) = 0;
                }
            });
        }

        dispatch_EOS_form("PressureForce_FV_nonBouss", EOS.form_of_EOS, true, [&](auto form_c, auto)
        {
            constexpr int form = decltype(form_c)::value;
            PFV_nonBouss_za_cor_ri<form>(u_2d, T_int_W, T_int_E, S_int_W, S_int_E, p_int_W, p_int_E,
                                         intx_za_nonlin, dp_int_x, alpha_ref, EOS, dc, intx_za_cor_ri);
        });

        /// Repeat the calculations above for v-velocity points.
        /// Temperatures on the reference interface to the south of a v-point [C ~> degC]
        FArrayBox T_int_S_fab(hv_2d, 1, The_Async_Arena());
        /// Temperatures on the reference interface to the north of a v-point [C ~> degC]
        FArrayBox T_int_N_fab(hv_2d, 1, The_Async_Arena());
        /// Salinities on the reference interface to the south of a v-point [S ~> ppt]
        FArrayBox S_int_S_fab(hv_2d, 1, The_Async_Arena());
        /// Salinities on the reference interface to the north of a v-point [S ~> ppt]
        FArrayBox S_int_N_fab(hv_2d, 1, The_Async_Arena());
        /// Pressures on the reference interface to the south of a v-point [R L2 T-2 ~> Pa]
        FArrayBox p_int_S_fab(hv_2d, 1, The_Async_Arena());
        /// Pressures on the reference interface to the north of a v-point [R L2 T-2 ~> Pa]
        FArrayBox p_int_N_fab(hv_2d, 1, The_Async_Arena());
        /// Deviations in the previous version of intx_pa for the reference interface from the value that
        /// would be obtained from assuming that pressure varies linearly with depth along that interface
        /// [L2 T-2 ~> m2 s-2].
        FArrayBox inty_za_nonlin_fab(hv_2d, 1, The_Async_Arena());
        /// The change in y in geopotenial height along the reference interface [R L2 T-2 ~> Pa]
        FArrayBox dp_int_y_fab(hv_2d, 1, The_Async_Arena());
        /// The correction to inty_za based on the reference interface calculations [L2 T-2 ~> m2 s-2]
        FArrayBox inty_za_cor_ri_fab(hv_2d, 1, The_Async_Arena());
        /// If true, try to find a v-point interface that would provide a better estimate of the curvature
        /// terms in the inty_pa.
        IArrayBox seek_y_cor_fab(hv_2d, 1, The_Async_Arena());
        /// If using flattest interface for reset integral, store y interface differences [R L2 T-2 ~> Pa]
        FArrayBox delta_p_y_fab(hv_2d, 1, The_Async_Arena());
        Array4<Real> const T_int_S = T_int_S_fab.array();
        Array4<Real> const T_int_N = T_int_N_fab.array();
        Array4<Real> const S_int_S = S_int_S_fab.array();
        Array4<Real> const S_int_N = S_int_N_fab.array();
        Array4<Real> const p_int_S = p_int_S_fab.array();
        Array4<Real> const p_int_N = p_int_N_fab.array();
        Array4<Real> const inty_za_nonlin = inty_za_nonlin_fab.array();
        Array4<Real> const dp_int_y = dp_int_y_fab.array();
        Array4<Real> const inty_za_cor_ri = inty_za_cor_ri_fab.array();
        Array4<int>  const seek_y_cor = seek_y_cor_fab.array();
        Array4<Real> const delta_p_y = delta_p_y_fab.array();

        T_int_S_fab.setVal<RunOn::Device>(0.0_rt) ; S_int_S_fab.setVal<RunOn::Device>(0.0_rt);
        p_int_S_fab.setVal<RunOn::Device>(0.0_rt);
        T_int_N_fab.setVal<RunOn::Device>(0.0_rt) ; S_int_N_fab.setVal<RunOn::Device>(0.0_rt);
        p_int_N_fab.setVal<RunOn::Device>(0.0_rt);
        inty_za_nonlin_fab.setVal<RunOn::Device>(0.0_rt) ; inty_za_cor_ri_fab.setVal<RunOn::Device>(0.0_rt);
        dp_int_y_fab.setVal<RunOn::Device>(0.0_rt);
        ParallelFor(v_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            seek_y_cor(i,j,0) = (mask2dCv(i,j,0) > 0.0_rt);
            delta_p_y(i,j,0) = 0.0_rt;
        });

        ParallelFor(v_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            if (seek_y_cor(i,j,0)) {
                if ((p(i,j+1,1) >= p(i,j,0)) && (p(i,j,1) >= p(i,j+1,0))) {
                    /// This is the typical case in the open ocean, so use the topmost interface.
                    T_int_S(i,j,0) = T_top(i,j,0) ; T_int_N(i,j,0) = T_top(i,j+1,0);
                    S_int_S(i,j,0) = S_top(i,j,0) ; S_int_N(i,j,0) = S_top(i,j+1,0);
                    p_int_S(i,j,0) = p(i,j,0) ; p_int_N(i,j,0) = p(i,j+1,0);
                    inty_za_nonlin(i,j,0) = inty_za(i,j,0) - 0.5_rt*(za(i,j,0) + za(i,j+1,0));
                    dp_int_y(i,j,0) = p(i,j+1,0) - p(i,j,0);
                    seek_y_cor(i,j,0) = 0;
                }
            }
        });

        ParallelFor(v_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            if (seek_y_cor(i,j,0)) {
                for (int k = 0; k <= nz; ++k) {
                    /// Find the topmost layer for which both sides are nonvanished and mass-weighting is not
                    /// activated in the subgrid interpolation.
                    if (((h(i,j,k) > h_nonvanished) && (h(i,j+1,k) > h_nonvanished)) &&
                        (amrex::max(amrex::max(0.0_rt, p(i,j,0)-p(i,j+1,k+1)), p(i,j+1,0)-p(i,j,k+1)) <= 0.0_rt)) {
                        /// Store properties at the bottom of this cell to get a "good estimate" for intypa at
                        /// the interface below this cell (it might have quadratic pressure dependence if sloped)
                        T_int_S(i,j,0) = T_b(i,j,k) ; T_int_N(i,j,0) = T_b(i,j+1,k);
                        S_int_S(i,j,0) = S_b(i,j,k) ; S_int_N(i,j,0) = S_b(i,j+1,k);
                        p_int_S(i,j,0) = p(i,j,k+1) ; p_int_N(i,j,0) = p(i,j+1,k+1);
                        inty_za_nonlin(i,j,0) = inty_za(i,j,k+1) - 0.5_rt*(za(i,j,k+1) + za(i,j+1,k+1));
                        dp_int_y(i,j,0) = p(i,j+1,k+1) - p(i,j,k+1);
                        seek_y_cor(i,j,0) = 0;
                        break;
                    }
                }
            }
        });

        if (reset_intxpa_flattest) {
            /// There are still points where a correction is needed, so use flattest interface.
            ParallelFor(v_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                if (seek_y_cor(i,j,0)) {
                    /// choose top interface first
                    T_int_S(i,j,0) = T_top(i,j,0) ; T_int_N(i,j,0) = T_top(i,j+1,0);
                    S_int_S(i,j,0) = S_top(i,j,0) ; S_int_N(i,j,0) = S_top(i,j+1,0);
                    p_int_S(i,j,0) = p(i,j,0) ; p_int_N(i,j,0) = p(i,j+1,0);
                    inty_za_nonlin(i,j,0) = inty_za(i,j,0) - 0.5_rt*(za(i,j,0) + za(i,j+1,0));
                    dp_int_y(i,j,0) = p(i,j+1,0) - p(i,j,0);
                    delta_p_y(i,j,0) = amrex::Math::abs(p(i,j+1,0)-p(i,j,0));
                    for (int k = 0; k <= nz; ++k) {
                        if (amrex::Math::abs(p(i,j+1,k+1)-p(i,j,k+1)) < delta_p_y(i,j,0)) {
                            /// bottom of layer is less sloped than top. Use this layer
                            delta_p_y(i,j,0) = amrex::Math::abs(p(i,j+1,k+1)-p(i,j,k+1));
                            T_int_S(i,j,0) = T_b(i,j,k) ; T_int_N(i,j,0) = T_b(i,j+1,k);
                            S_int_S(i,j,0) = S_b(i,j,k) ; S_int_N(i,j,0) = S_b(i,j+1,k);
                            p_int_S(i,j,0) = p(i,j,k+1) ; p_int_N(i,j,0) = p(i,j+1,k+1);
                            inty_za_nonlin(i,j,0) = inty_za(i,j,k+1) - 0.5_rt*(za(i,j,k+1) + za(i,j+1,k+1));
                            dp_int_y(i,j,0) = p(i,j+1,k+1) - p(i,j,k+1);
                        }
                    }
                    seek_y_cor(i,j,0) = 0;
                }
            });
        } else {
            /// There are still points where a correction is needed, so use the top interface.
            ParallelFor(v_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                if (seek_y_cor(i,j,0)) {
                    T_int_S(i,j,0) = T_top(i,j,0) ; T_int_N(i,j,0) = T_top(i,j+1,0);
                    S_int_S(i,j,0) = S_top(i,j,0) ; S_int_N(i,j,0) = S_top(i,j+1,0);
                    p_int_S(i,j,0) = p(i,j,0) ; p_int_N(i,j,0) = p(i,j+1,0);
                    inty_za_nonlin(i,j,0) = inty_za(i,j,0) - 0.5_rt*(za(i,j,0) + za(i,j+1,0));
                    dp_int_y(i,j,0) = p(i,j+1,0) - p(i,j,0);
                    seek_y_cor(i,j,0) = 0;
                }
            });
        }

        dispatch_EOS_form("PressureForce_FV_nonBouss", EOS.form_of_EOS, true, [&](auto form_c, auto)
        {
            constexpr int form = decltype(form_c)::value;
            PFV_nonBouss_za_cor_ri<form>(v_2d, T_int_S, T_int_N, S_int_S, S_int_N, p_int_S, p_int_N,
                                         inty_za_nonlin, dp_int_y, alpha_ref, EOS, dc, inty_za_cor_ri);
        });

        if (CS.debug) {
            AMREX_ABORT_LOC("PressureForce_FV_nonBouss: checksums (uvchksum) not yet implemented");
            /// call uvchksum("Pre-reset int[xy]_za", intx_za, inty_za, HI, haloshift=0, &
            ///               symmetric=symmetric, scalar_pair=.true., unscale=L_T_to_m_s**2)
            /// call uvchksum("int[xy]_za_cor", intx_za_cor_ri, inty_za_cor_ri, HI, haloshift=0, &
            ///               symmetric=symmetric, scalar_pair=.true., unscale=L_T_to_m_s**2)
            /// call uvchksum("int[xy]_za_nonlin", intx_za_nonlin, inty_za_nonlin, HI, haloshift=0, &
            ///               symmetric=symmetric, scalar_pair=.true., unscale=L_T_to_m_s**2)
            /// call uvchksum("dp_int_[xy]", dp_int_x, dp_int_y, HI, haloshift=0, &
            ///               symmetric=symmetric, unscale=RL2_T2_to_Pa)
        }

        /// Correct intx_pa and inty_pa at each interface using vertically constant corrections.
        ParallelFor(bxUintf, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            intx_za(i,j,k) = intx_za(i,j,k) + intx_za_cor_ri(i,j,0);
        });

        ParallelFor(bxVintf, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            inty_za(i,j,k) = inty_za(i,j,k) + inty_za_cor_ri(i,j,0);
        });

        if (CS.debug) {
            AMREX_ABORT_LOC("PressureForce_FV_nonBouss: checksums (uvchksum) not yet implemented");
            /// call uvchksum("Post-reset int[xy]_za", intx_za, inty_za, HI, haloshift=0, &
            ///               symmetric=symmetric, scalar_pair=.true., unscale=L_T_to_m_s**2)
        }

    } /// intx_za and inty_za have now been reset to reflect the properties of an unimpeded interface.

    /// Find the horizontal pressure gradient accelerations.
    /// These expressions for the accelerations have been carefully checked in
    /// a set of idealized cases, and should be bug-free.
    ParallelFor(bxU0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// The (positive) change in pressure across a layer [R L2 T-2 ~> Pa].
        const Real dp_i   = H_to_RL2_T2 * h(i,j,k);
        /// The (positive) change in pressure across a layer [R L2 T-2 ~> Pa].
        const Real dp_ip1 = H_to_RL2_T2 * h(i+1,j,k);
        PFu(i,j,k) = ( ((za(i,j,k+1)*dp_i + intp_dza(i,j,k)) -
                        (za(i+1,j,k+1)*dp_ip1 + intp_dza(i+1,j,k))) +
                       ((dp_ip1 - dp_i) * intx_za(i,j,k+1) -
                        (p(i+1,j,k) - p(i,j,k)) * intx_dza(i,j,k)) ) *
                     (2.0_rt*IdxCu(i,j,0) / ((dp_i + dp_ip1) + dp_neglect));
    });

    ParallelFor(bxV0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        /// The (positive) change in pressure across a layer [R L2 T-2 ~> Pa].
        const Real dp_j   = H_to_RL2_T2 * h(i,j,k);
        /// The (positive) change in pressure across a layer [R L2 T-2 ~> Pa].
        const Real dp_jp1 = H_to_RL2_T2 * h(i,j+1,k);
        PFv(i,j,k) = (((za(i,j,k+1)*dp_j + intp_dza(i,j,k)) -
                       (za(i,j+1,k+1)*dp_jp1 + intp_dza(i,j+1,k))) +
                      ((dp_jp1 - dp_j) * inty_za(i,j,k+1) -
                       (p(i,j+1,k) - p(i,j,k)) * inty_dza(i,j,k))) *
                     (2.0_rt*IdyCv(i,j,0) / ((dp_j + dp_jp1) + dp_neglect));
    });

    if (GFS_scale < 1.0_rt) {
        /// Adjust the Montgomery potential to make this a reduced gravity model.
        /// The barotropic adjustment to the Montgomery potential to account for a reduced gravity
        /// model [L2 T-2 ~> m2 s-2].
        FArrayBox dM_fab(h_2d, 1, The_Async_Arena());
        Array4<Real> const dM = dM_fab.array();
        if (use_EOS) {
            /// The in situ density [R ~> kg m-3].
            FArrayBox rho_in_situ_fab(h_2d, 1, The_Async_Arena());
            Array4<Real> const rho_in_situ = rho_in_situ_fab.array();
            dispatch_EOS_form("PressureForce_FV_nonBouss", EOS.form_of_EOS, false, [&](auto form_c, auto)
            {
                constexpr int form = decltype(form_c)::value;
                PFV_rho_in_situ<form>(hface_2d, T_use, S_use, p, EOS, dc, rho_in_situ);
            });

            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                dM(i,j,0) = (GFS_scale - 1.0_rt) * (p(i,j,0)*(1.0_rt/rho_in_situ(i,j,0) - alpha_ref) + za(i,j,0));
            });
        } else {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                dM(i,j,0) = (GFS_scale - 1.0_rt) * (p(i,j,0)*(1.0_rt/Rlay(0,0,0) - alpha_ref) + za(i,j,0));
            });
        }

        ParallelFor(bxU0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            PFu(i,j,k) = PFu(i,j,k) - (dM(i+1,j,0) - dM(i,j,0)) * IdxCu(i,j,0);
        });
        ParallelFor(bxV0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            PFv(i,j,k) = PFv(i,j,k) - (dM(i,j+1,0) - dM(i,j,0)) * IdyCv(i,j,0);
        });
    }

    if (pbce.p != nullptr) {
        Set_pbce_nonBouss(bxH0, bxHface, p, T_use, S_use, EOS, Rlay, g_Earth, H_to_RZ, H_subroundoff, GFS_scale,
                          pbce, Array4<const Real>{});
    }

    if (eta.p != nullptr) {
        /// A factor to convert from Pa to the thickness units (H) [H T2 R-1 L-2 ~> m Pa-1 or kg m-2 Pa-1].
        const Real Pa_to_H = 1.0_rt / (g_Earth * H_to_RZ);
        if (use_p_atm) {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                eta(i,j,0) = (p(i,j,nz+1) - p_atm(i,j,0))*Pa_to_H; /// eta has the same units as h.
            });
        } else {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                eta(i,j,0) = p(i,j,nz+1)*Pa_to_H; /// eta has the same units as h.
            });
        }
    }

    /// Diagnostics for tidal forcing and SAL height anomaly
    if (CS.do_e_tide_diag) {
        /// To be consistent with old runs, tidal forcing diagnostic also includes total SAL.
        /// New diagnostics are given for each individual field.
        if (CS.tides_answer_date>20230630) {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                e_sal_and_tide(i,j,0) = e_sal(i,j,0) + e_tidal_eq(i,j,0) + e_tidal_sal(i,j,0);
            });
        }
    }
    if (CS.do_e_sal_diag) FArrayBox(e_sal_diag).copy<RunOn::Device>(e_sal_fab);

    /// Diagnostics for tidal forcing and SAL horizontal gradients
    if (CS.calculate_SAL && ((sal_u.p != nullptr) || (sal_v.p != nullptr))) {
        if (CS.tides) {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                e_sal(i,j,0) = e_sal(i,j,0) + e_tidal_sal(i,j,0);
            });
        }
        if (sal_u.p != nullptr) {
            ParallelFor(bxU0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                sal_u(i,j,k) = (e_sal(i+1,j,0) - e_sal(i,j,0)) * g_Earth * IdxCu(i,j,0);
            });
        }
        if (sal_v.p != nullptr) {
            ParallelFor(bxV0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                sal_v(i,j,k) = (e_sal(i,j+1,0) - e_sal(i,j,0)) * g_Earth * IdyCv(i,j,0);
            });
        }
    }

    if (CS.tides && ((tides_u.p != nullptr) || (tides_v.p != nullptr))) {
        if (tides_u.p != nullptr) {
            ParallelFor(bxU0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                tides_u(i,j,k) = (e_tidal_eq(i+1,j,0) - e_tidal_eq(i,j,0)) * g_Earth * IdxCu(i,j,0);
            });
        }
        if (tides_v.p != nullptr) {
            ParallelFor(bxV0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
            {
                tides_v(i,j,k) = (e_tidal_eq(i,j+1,0) - e_tidal_eq(i,j,0)) * g_Earth * IdyCv(i,j,0);
            });
        }
    }
}

} // namespace MOM
