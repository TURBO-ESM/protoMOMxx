// SKILLS: 0.3.3
#pragma once
///
/// @file mom_density_integrals_kernel.hpp
/// @brief Per-point device primitives for the MOM6 integrals of density.
///
#include <AMReX_Gpu.H>
#include <AMReX_REAL.H>

#include "mom_eos_kernel.hpp"

namespace MOM {
using amrex::Real;

///
/// @brief Sets the change in the pressure anomaly across a layer at one h-point, using Boole's
///        rule over 5 densities through the layer.
///
/// @tparam form        The equation of state to use
/// @tparam use_rho_ref Pass rho_ref to the equation of state for more accurate calculation of
///                     density anomalies.
/// @param dpa          The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param z_t          Height at the top of the layer [Z ~> m]
/// @param z_b          Height at the bottom of the layer [Z ~> m]
/// @param T            Potential temperature of the layer [C ~> degC]
/// @param S            Salinity of the layer [S ~> ppt]
/// @param z0pres       The height at which the pressure is zero [Z ~> m]
/// @param GxRho        The product of the gravitational acceleration and reference density
///                     [R L2 Z-1 T-2 ~> Pa m-1]
/// @param G_e          The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param rho_ref      A mean density [R ~> kg m-3], that is subtracted out to reduce the magnitude
///                     of each of the integrals.
/// @param EOS          Equation of state structure
/// @param dc           The parameters of the Wright equations of state
///
template <int form, bool use_rho_ref>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void int_density_dz_generic_pcm_dpa_point(Real& dpa,
                                          Real const z_t,
                                          Real const z_b,
                                          Real const T,
                                          Real const S,
                                          Real const z0pres,
                                          Real const GxRho,
                                          Real const G_e,
                                          Real const rho_ref,
                                          EOS_C const& EOS,
                                          EOS_density_coeffs const& dc) noexcept
{
    using namespace amrex::literals;

    /// A rational constant [nondim]
    Real const C1_90 = 1.0_rt/90.0_rt;

    /// The layer thickness [Z ~> m]
    Real dz = z_t - z_b;
    /// Densities anomalies along a line of subgrid locations [R ~> kg m-3]
    Real r5[5];
    for (int n = 1; n <= 5; ++n) {
        /// Pressures along a line of subgrid locations [R L2 T-2 ~> Pa]
        Real const p5 = -GxRho*((z_t - z0pres) - 0.25_rt*Real(n-1)*dz);
        r5[n-1] = calculate_density_point<form, use_rho_ref>(T, S, p5, rho_ref, EOS, dc);
    }

    /// Use Boole's rule to estimate the pressure anomaly change.
    /// The depth averaged density anomaly [R ~> kg m-3]
    Real rho_anom = C1_90*(7.0_rt*(r5[0]+r5[4]) + 32.0_rt*(r5[1]+r5[3]) + 12.0_rt*r5[2]);
    if constexpr (!use_rho_ref) rho_anom = rho_anom - rho_ref;
    dz = z_t - z_b;
    dpa = G_e*dz*rho_anom;
}

///
/// @brief Sets the change in the pressure anomaly across a layer and its integral through the
///        thickness of the layer at one h-point, using Boole's rule over 5 densities through the
///        layer.
///
/// @tparam form        The equation of state to use
/// @tparam use_rho_ref Pass rho_ref to the equation of state for more accurate calculation of
///                     density anomalies.
/// @param dpa          The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param intz_dpa     The integral through the thickness of the layer of the pressure anomaly
///                     relative to the anomaly at the top of the layer [R L2 Z T-2 ~> Pa m]
/// @param z_t          Height at the top of the layer [Z ~> m]
/// @param z_b          Height at the bottom of the layer [Z ~> m]
/// @param T            Potential temperature of the layer [C ~> degC]
/// @param S            Salinity of the layer [S ~> ppt]
/// @param z0pres       The height at which the pressure is zero [Z ~> m]
/// @param GxRho        The product of the gravitational acceleration and reference density
///                     [R L2 Z-1 T-2 ~> Pa m-1]
/// @param G_e          The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param rho_ref      A mean density [R ~> kg m-3], that is subtracted out to reduce the magnitude
///                     of each of the integrals.
/// @param EOS          Equation of state structure
/// @param dc           The parameters of the Wright equations of state
///
template <int form, bool use_rho_ref>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void int_density_dz_generic_pcm_dpa_intz_point(Real& dpa,
                                               Real& intz_dpa,
                                               Real const z_t,
                                               Real const z_b,
                                               Real const T,
                                               Real const S,
                                               Real const z0pres,
                                               Real const GxRho,
                                               Real const G_e,
                                               Real const rho_ref,
                                               EOS_C const& EOS,
                                               EOS_density_coeffs const& dc) noexcept
{
    using namespace amrex::literals;

    /// A rational constant [nondim]
    Real const C1_90 = 1.0_rt/90.0_rt;

    /// The layer thickness [Z ~> m]
    Real dz = z_t - z_b;
    /// Densities anomalies along a line of subgrid locations [R ~> kg m-3]
    Real r5[5];
    for (int n = 1; n <= 5; ++n) {
        /// Pressures along a line of subgrid locations [R L2 T-2 ~> Pa]
        Real const p5 = -GxRho*((z_t - z0pres) - 0.25_rt*Real(n-1)*dz);
        r5[n-1] = calculate_density_point<form, use_rho_ref>(T, S, p5, rho_ref, EOS, dc);
    }

    /// Use Boole's rule to estimate the pressure anomaly change.
    /// The depth averaged density anomaly [R ~> kg m-3]
    Real rho_anom = C1_90*(7.0_rt*(r5[0]+r5[4]) + 32.0_rt*(r5[1]+r5[3]) + 12.0_rt*r5[2]);
    if constexpr (!use_rho_ref) rho_anom = rho_anom - rho_ref;
    dz = z_t - z_b;
    dpa = G_e*dz*rho_anom;
    /// Use a Boole's-rule-like fifth-order accurate estimate of the double integral of
    /// the pressure anomaly.
    intz_dpa = 0.5_rt*G_e*(dz*dz) *
               (rho_anom - C1_90*(16.0_rt*(r5[3]-r5[1]) + 7.0_rt*(r5[4]-r5[0])) );
}

///
/// @brief Sets the change in the geopotential anomaly across a layer at one h-point, using Boole's
///        rule over 5 specific volumes through the layer.
///
/// @tparam form      The equation of state to use
/// @param dza        The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
/// @param p_t        Pressure atop the layer [R L2 T-2 ~> Pa]
/// @param p_b        Pressure below the layer [R L2 T-2 ~> Pa]
/// @param T          Potential temperature of the layer [C ~> degC]
/// @param S          Salinity of the layer [S ~> ppt]
/// @param alpha_ref  A mean specific volume that is subtracted out to reduce the magnitude of each
///                   of the integrals [R-1 ~> m3 kg-1]
/// @param EOS        Equation of state structure
/// @param dc         The parameters of the Wright equations of state
///
template <int form>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void int_spec_vol_dp_generic_pcm_dza_point(Real& dza,
                                           Real const p_t,
                                           Real const p_b,
                                           Real const T,
                                           Real const S,
                                           Real const alpha_ref,
                                           EOS_C const& EOS,
                                           EOS_density_coeffs const& dc) noexcept
{
    using namespace amrex::literals;

    /// A rational constant [nondim]
    Real const C1_90 = 1.0_rt/90.0_rt;

    /// The pressure change through a layer [R L2 T-2 ~> Pa]
    Real dp = p_b - p_t;
    /// Specific volumes anomalies along a line of subgrid locations [R-1 ~> m3 kg-1]
    Real a5[5];
    for (int n = 1; n <= 5; ++n) {
        /// Pressures along a line of subgrid locations [R L2 T-2 ~> Pa]
        Real const p5 = p_b - 0.25_rt*Real(n-1)*dp;
        a5[n-1] = calculate_spec_vol_point<form>(T, S, p5, alpha_ref, EOS, dc);
    }

    dp = p_b - p_t;
    /// Use Boole's rule to estimate the interface height anomaly change.
    /// The depth averaged specific density anomaly [R-1 ~> m3 kg-1]
    Real const alpha_anom = C1_90*(7.0_rt*(a5[0]+a5[4]) + 32.0_rt*(a5[1]+a5[3]) + 12.0_rt*a5[2]);
    dza = dp*alpha_anom;
}

///
/// @brief Sets the change in the geopotential anomaly across a layer and its integral in pressure
///        through the layer at one h-point, using Boole's rule over 5 specific volumes through
///        the layer.
///
/// @tparam form      The equation of state to use
/// @param dza        The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
/// @param intp_dza   The integral in pressure through the layer of the geopotential anomaly
///                   relative to the anomaly at the bottom of the layer [R L4 T-4 ~> Pa m2 s-2]
/// @param p_t        Pressure atop the layer [R L2 T-2 ~> Pa]
/// @param p_b        Pressure below the layer [R L2 T-2 ~> Pa]
/// @param T          Potential temperature of the layer [C ~> degC]
/// @param S          Salinity of the layer [S ~> ppt]
/// @param alpha_ref  A mean specific volume that is subtracted out to reduce the magnitude of each
///                   of the integrals [R-1 ~> m3 kg-1]
/// @param EOS        Equation of state structure
/// @param dc         The parameters of the Wright equations of state
///
template <int form>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void int_spec_vol_dp_generic_pcm_dza_intp_point(Real& dza,
                                                Real& intp_dza,
                                                Real const p_t,
                                                Real const p_b,
                                                Real const T,
                                                Real const S,
                                                Real const alpha_ref,
                                                EOS_C const& EOS,
                                                EOS_density_coeffs const& dc) noexcept
{
    using namespace amrex::literals;

    /// A rational constant [nondim]
    Real const C1_90 = 1.0_rt/90.0_rt;

    /// The pressure change through a layer [R L2 T-2 ~> Pa]
    Real dp = p_b - p_t;
    /// Specific volumes anomalies along a line of subgrid locations [R-1 ~> m3 kg-1]
    Real a5[5];
    for (int n = 1; n <= 5; ++n) {
        /// Pressures along a line of subgrid locations [R L2 T-2 ~> Pa]
        Real const p5 = p_b - 0.25_rt*Real(n-1)*dp;
        a5[n-1] = calculate_spec_vol_point<form>(T, S, p5, alpha_ref, EOS, dc);
    }

    dp = p_b - p_t;
    /// Use Boole's rule to estimate the interface height anomaly change.
    /// The depth averaged specific density anomaly [R-1 ~> m3 kg-1]
    Real const alpha_anom = C1_90*(7.0_rt*(a5[0]+a5[4]) + 32.0_rt*(a5[1]+a5[3]) + 12.0_rt*a5[2]);
    dza = dp*alpha_anom;
    /// Use a Boole's-rule-like fifth-order accurate estimate of the double integral of
    /// the interface height anomaly.
    intp_dza = 0.5_rt*(dp*dp) *
               (alpha_anom - C1_90*(16.0_rt*(a5[3]-a5[1]) + 7.0_rt*(a5[4]-a5[0])) );
}

///
/// @brief Sets the change in the pressure anomaly across a layer at one h-point for a PLM
///        reconstruction, by 5-point Boole's-rule quadrature.
///
/// @tparam form        The equation of state to use
/// @tparam use_rho_ref If true, subtract rho_ref inside the EOS call; otherwise subtract it after
///                     computing the in-situ density
/// @param dpa          The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param z_t          Height of the interface at the top of the layer [Z ~> m]
/// @param z_b          Height of the interface at the bottom of the layer [Z ~> m]
/// @param z0pres       The height at which the pressure is 0 [Z ~> m]
/// @param T_t          Potential temperature at the top of the layer [C ~> degC]
/// @param T_b          Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t          Salinity at the top of the layer [S ~> ppt]
/// @param S_b          Salinity at the bottom of the layer [S ~> ppt]
/// @param GxRho        The gravitational acceleration times a mean density used to convert heights
///                     to pressures [R L2 T-2 Z-1 ~> Pa m-1]
/// @param G_e          The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param rho_ref      A mean density [R ~> kg m-3] subtracted out to reduce the magnitude of each
///                     of the integrals
/// @param EOS          Equation of state structure
/// @param dc           The parameters of the Wright equations of state
///
template <int form, bool use_rho_ref>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void generic_plm_update_dpa_point(Real& dpa,
                                  Real const z_t,
                                  Real const z_b,
                                  Real const z0pres,
                                  Real const T_t,
                                  Real const T_b,
                                  Real const S_t,
                                  Real const S_b,
                                  Real const GxRho,
                                  Real const G_e,
                                  Real const rho_ref,
                                  EOS_C const& EOS,
                                  EOS_density_coeffs const& dc) noexcept
{
    using namespace amrex::literals;

    /// Top weights [nondim]
    Real const wt_t[5] = {1.0_rt, 0.75_rt, 0.5_rt, 0.25_rt, 0.0_rt};
    /// Bottom weights [nondim]
    Real const wt_b[5] = {0.0_rt, 0.25_rt, 0.5_rt, 0.75_rt, 1.0_rt};
    /// A rational constant [nondim]
    Real const C1_90 = 1.0_rt/90.0_rt;

    /// Layer thickness at a tracer point [Z ~> m]
    Real dz = z_t - z_b;
    /// Density anomalies at an array of subgrid locations [R ~> kg m-3]
    Real r5[5];
    for (int n = 1; n <= 5; ++n) {
        /// Pressures at an array of subgrid locations [R L2 T-2 ~> Pa]
        Real const p5 = -GxRho*((z_t - z0pres) - 0.25_rt*Real(n-1)*dz);
        /// Salinity and temperature points are linearly interpolated
        /// Salinities at an array of subgrid locations [S ~> ppt]
        Real const S5 = wt_t[n-1] * S_t + wt_b[n-1] * S_b;
        /// Temperatures at an array of subgrid locations [C ~> degC]
        Real const T5 = wt_t[n-1] * T_t + wt_b[n-1] * T_b;
        r5[n-1] = calculate_density_point<form, use_rho_ref>(T5, S5, p5, rho_ref, EOS, dc);
    }

    dz = z_t - z_b;
    /// Use Boole's rule to estimate the pressure anomaly change.
    /// A density anomaly [R ~> kg m-3]
    Real rho_anom;
    if constexpr (use_rho_ref) {
        rho_anom = C1_90*(7.0_rt*(r5[0]+r5[4]) +
                          32.0_rt*(r5[1]+r5[3]) + 12.0_rt*r5[2]);
    } else {
        rho_anom = C1_90*(7.0_rt*(r5[0]+r5[4]) +
                          32.0_rt*(r5[1]+r5[3]) + 12.0_rt*r5[2])
                   - rho_ref;
    }
    dpa = G_e*dz*rho_anom;
}

///
/// @brief Sets the change in the pressure anomaly across a layer and its vertical integral through
///        the layer at one h-point for a PLM reconstruction, by 5-point Boole's-rule quadrature.
///
/// @tparam form        The equation of state to use
/// @tparam use_rho_ref If true, subtract rho_ref inside the EOS call; otherwise subtract it after
///                     computing the in-situ density
/// @param dpa          The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param intz_dpa     The vertical integral through the layer of the pressure anomaly relative
///                     to the anomaly at the top of the layer [R L2 T-2 Z ~> Pa m]
/// @param z_t          Height of the interface at the top of the layer [Z ~> m]
/// @param z_b          Height of the interface at the bottom of the layer [Z ~> m]
/// @param z0pres       The height at which the pressure is 0 [Z ~> m]
/// @param T_t          Potential temperature at the top of the layer [C ~> degC]
/// @param T_b          Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t          Salinity at the top of the layer [S ~> ppt]
/// @param S_b          Salinity at the bottom of the layer [S ~> ppt]
/// @param GxRho        The gravitational acceleration times a mean density used to convert heights
///                     to pressures [R L2 T-2 Z-1 ~> Pa m-1]
/// @param G_e          The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param rho_ref      A mean density [R ~> kg m-3] subtracted out to reduce the magnitude of each
///                     of the integrals
/// @param EOS          Equation of state structure
/// @param dc           The parameters of the Wright equations of state
///
template <int form, bool use_rho_ref>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void generic_plm_update_dpa_intz_point(Real& dpa,
                                       Real& intz_dpa,
                                       Real const z_t,
                                       Real const z_b,
                                       Real const z0pres,
                                       Real const T_t,
                                       Real const T_b,
                                       Real const S_t,
                                       Real const S_b,
                                       Real const GxRho,
                                       Real const G_e,
                                       Real const rho_ref,
                                       EOS_C const& EOS,
                                       EOS_density_coeffs const& dc) noexcept
{
    using namespace amrex::literals;

    /// Top weights [nondim]
    Real const wt_t[5] = {1.0_rt, 0.75_rt, 0.5_rt, 0.25_rt, 0.0_rt};
    /// Bottom weights [nondim]
    Real const wt_b[5] = {0.0_rt, 0.25_rt, 0.5_rt, 0.75_rt, 1.0_rt};
    /// A rational constant [nondim]
    Real const C1_90 = 1.0_rt/90.0_rt;

    /// Layer thickness at a tracer point [Z ~> m]
    Real dz = z_t - z_b;
    /// Density anomalies at an array of subgrid locations [R ~> kg m-3]
    Real r5[5];
    /// Density anomalies at an array of subgrid locations
    /// (used for inaccurate form) [R ~> kg m-3]
    Real u5[5];
    for (int n = 1; n <= 5; ++n) {
        /// Pressures at an array of subgrid locations [R L2 T-2 ~> Pa]
        Real const p5 = -GxRho*((z_t - z0pres) - 0.25_rt*Real(n-1)*dz);
        /// Salinity and temperature points are linearly interpolated
        /// Salinities at an array of subgrid locations [S ~> ppt]
        Real const S5 = wt_t[n-1] * S_t + wt_b[n-1] * S_b;
        /// Temperatures at an array of subgrid locations [C ~> degC]
        Real const T5 = wt_t[n-1] * T_t + wt_b[n-1] * T_b;
        r5[n-1] = calculate_density_point<form, use_rho_ref>(T5, S5, p5, rho_ref, EOS, dc);
    }

    if constexpr (!use_rho_ref) {
        for (int n = 0; n < 5; ++n) {
            u5[n] = r5[n] - rho_ref;
        }
    }

    dz = z_t - z_b;
    /// Use Boole's rule to estimate the pressure anomaly change.
    /// A density anomaly [R ~> kg m-3]
    Real rho_anom;
    if constexpr (use_rho_ref) {
        rho_anom = C1_90*(7.0_rt*(r5[0]+r5[4]) +
                          32.0_rt*(r5[1]+r5[3]) + 12.0_rt*r5[2]);
    } else {
        rho_anom = C1_90*(7.0_rt*(r5[0]+r5[4]) +
                          32.0_rt*(r5[1]+r5[3]) + 12.0_rt*r5[2])
                   - rho_ref;
    }
    dpa = G_e*dz*rho_anom;
    /// Use a Boole's-rule-like fifth-order accurate estimate of
    /// the double integral of the pressure anomaly.
    if constexpr (use_rho_ref) {
        intz_dpa = 0.5_rt*G_e*(dz*dz) *
                   (rho_anom - C1_90*(16.0_rt*(r5[3]-r5[1]) +
                                      7.0_rt*(r5[4]-r5[0])) );
    } else {
        intz_dpa = 0.5_rt*G_e*(dz*dz) *
                   (rho_anom - C1_90*(16.0_rt*(u5[3]-u5[1]) +
                                      7.0_rt*(u5[4]-u5[0])) );
    }
}

///
/// @brief Sets the change in the pressure anomaly across a layer at one h-point, with parabolic
///        (PPM) reconstructions of T and S in the vertical.
///
/// @tparam form     The equation of state to use
/// @param dpa       The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param z_t       Height of the interface at the top of the layer [Z ~> m]
/// @param z_b       Height of the interface at the bottom of the layer [Z ~> m]
/// @param z0pres    The height at which the pressure is zero [Z ~> m]
/// @param T         The potential temperature of the layer [C ~> degC]
/// @param S         The salinity of the layer [S ~> ppt]
/// @param T_t       Potential temperature at the cell top [C ~> degC]
/// @param T_b       Potential temperature at the cell bottom [C ~> degC]
/// @param S_t       Salinity at the cell top [S ~> ppt]
/// @param S_b       Salinity at the cell bottom [S ~> ppt]
/// @param GxRho     The gravitational acceleration times density [R L2 Z-1 T-2 ~> kg m-2 s-2]
/// @param G_e       The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param rho_ref   A mean density [R ~> kg m-3], that is subtracted out to reduce the magnitude of
///                  each of the integrals.
/// @param EOS       Equation of state structure
/// @param dc        The parameters of the Wright equations of state
///
template <int form>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void int_density_dz_generic_ppm_dpa_point(Real& dpa,
                                          Real const z_t,
                                          Real const z_b,
                                          Real const z0pres,
                                          Real const T,
                                          Real const S,
                                          Real const T_t,
                                          Real const T_b,
                                          Real const S_t,
                                          Real const S_b,
                                          Real const GxRho,
                                          Real const G_e,
                                          Real const rho_ref,
                                          EOS_C const& EOS,
                                          EOS_density_coeffs const& dc) noexcept
{
    using namespace amrex::literals;

    /// A rational constant [nondim]
    Real const C1_90 = 1.0_rt/90.0_rt;
    /// Top and bottom weights [nondim]
    Real wt_t[5], wt_b[5];
    for (int n = 1; n <= 5; ++n) {
        wt_t[n-1] = 0.25_rt * Real(5-n);
        wt_b[n-1] = 1.0_rt - wt_t[n-1];
    }

    /// Curvature coefficient of the parabolas
    /// PPM curvature coefficient for S [S ~> ppt]
    Real const s6 = 3.0_rt * ( 2.0_rt*S - ( S_t + S_b ) );
    /// PPM curvature coefficient for T [C ~> degC]
    Real const t6 = 3.0_rt * ( 2.0_rt*T - ( T_t + T_b ) );
    /// Layer thicknesses at tracer points [Z ~> m]
    Real dz = z_t - z_b;
    /// Densities anomalies along a line of subgrid locations [R ~> kg m-3]
    Real r5[5];
    for (int n = 1; n <= 5; ++n) {
        /// Pressures along a line of subgrid locations [R L2 T-2 ~> Pa]
        Real const p5 = -GxRho*((z_t - z0pres) - 0.25_rt*Real(n-1)*dz);
        /// Salinity and temperature points are reconstructed with PPM
        /// Salinities along a line of subgrid locations [S ~> ppt]
        Real const S5 = wt_t[n-1] * S_t + wt_b[n-1] * ( S_b + s6 * wt_t[n-1] );
        /// Temperatures along a line of subgrid locations [C ~> degC]
        Real const T5 = wt_t[n-1] * T_t + wt_b[n-1] * ( T_b + t6 * wt_t[n-1] );
        r5[n-1] = calculate_density_point<form, true>(T5, S5, p5, rho_ref, EOS, dc);
    }

    dz = z_t - z_b;
    /// Use Boole's rule to estimate the pressure anomaly change.
    /// The integrated density anomaly [R ~> kg m-3]
    Real const rho_anom = C1_90*(7.0_rt*(r5[0]+r5[4]) + 32.0_rt*(r5[1]+r5[3]) + 12.0_rt*r5[2]);
    dpa = G_e*dz*rho_anom;
}

///
/// @brief Sets the change in the pressure anomaly across a layer and its integral through the
///        thickness of the layer at one h-point, with parabolic (PPM) reconstructions of T and S
///        in the vertical.
///
/// @tparam form     The equation of state to use
/// @param dpa       The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param intz_dpa  The integral through the thickness of the layer of the pressure anomaly
///                  relative to the anomaly at the top of the layer [R L2 Z T-2 ~> Pa m]
/// @param z_t       Height of the interface at the top of the layer [Z ~> m]
/// @param z_b       Height of the interface at the bottom of the layer [Z ~> m]
/// @param z0pres    The height at which the pressure is zero [Z ~> m]
/// @param T         The potential temperature of the layer [C ~> degC]
/// @param S         The salinity of the layer [S ~> ppt]
/// @param T_t       Potential temperature at the cell top [C ~> degC]
/// @param T_b       Potential temperature at the cell bottom [C ~> degC]
/// @param S_t       Salinity at the cell top [S ~> ppt]
/// @param S_b       Salinity at the cell bottom [S ~> ppt]
/// @param GxRho     The gravitational acceleration times density [R L2 Z-1 T-2 ~> kg m-2 s-2]
/// @param G_e       The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param rho_ref   A mean density [R ~> kg m-3], that is subtracted out to reduce the magnitude of
///                  each of the integrals.
/// @param EOS       Equation of state structure
/// @param dc        The parameters of the Wright equations of state
///
template <int form>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void int_density_dz_generic_ppm_dpa_intz_point(Real& dpa,
                                               Real& intz_dpa,
                                               Real const z_t,
                                               Real const z_b,
                                               Real const z0pres,
                                               Real const T,
                                               Real const S,
                                               Real const T_t,
                                               Real const T_b,
                                               Real const S_t,
                                               Real const S_b,
                                               Real const GxRho,
                                               Real const G_e,
                                               Real const rho_ref,
                                               EOS_C const& EOS,
                                               EOS_density_coeffs const& dc) noexcept
{
    using namespace amrex::literals;

    /// A rational constant [nondim]
    Real const C1_90 = 1.0_rt/90.0_rt;
    /// Top and bottom weights [nondim]
    Real wt_t[5], wt_b[5];
    for (int n = 1; n <= 5; ++n) {
        wt_t[n-1] = 0.25_rt * Real(5-n);
        wt_b[n-1] = 1.0_rt - wt_t[n-1];
    }

    /// Curvature coefficient of the parabolas
    /// PPM curvature coefficient for S [S ~> ppt]
    Real const s6 = 3.0_rt * ( 2.0_rt*S - ( S_t + S_b ) );
    /// PPM curvature coefficient for T [C ~> degC]
    Real const t6 = 3.0_rt * ( 2.0_rt*T - ( T_t + T_b ) );
    /// Layer thicknesses at tracer points [Z ~> m]
    Real dz = z_t - z_b;
    /// Densities anomalies along a line of subgrid locations [R ~> kg m-3]
    Real r5[5];
    for (int n = 1; n <= 5; ++n) {
        /// Pressures along a line of subgrid locations [R L2 T-2 ~> Pa]
        Real const p5 = -GxRho*((z_t - z0pres) - 0.25_rt*Real(n-1)*dz);
        /// Salinity and temperature points are reconstructed with PPM
        /// Salinities along a line of subgrid locations [S ~> ppt]
        Real const S5 = wt_t[n-1] * S_t + wt_b[n-1] * ( S_b + s6 * wt_t[n-1] );
        /// Temperatures along a line of subgrid locations [C ~> degC]
        Real const T5 = wt_t[n-1] * T_t + wt_b[n-1] * ( T_b + t6 * wt_t[n-1] );
        r5[n-1] = calculate_density_point<form, true>(T5, S5, p5, rho_ref, EOS, dc);
    }

    dz = z_t - z_b;
    /// Use Boole's rule to estimate the pressure anomaly change.
    /// The integrated density anomaly [R ~> kg m-3]
    Real const rho_anom = C1_90*(7.0_rt*(r5[0]+r5[4]) + 32.0_rt*(r5[1]+r5[3]) + 12.0_rt*r5[2]);
    dpa = G_e*dz*rho_anom;
    /// Use a Boole's-rule-like fifth-order accurate estimate of
    /// the double integral of the pressure anomaly.
    intz_dpa = 0.5_rt*G_e*(dz*dz) *
               (rho_anom - C1_90*(16.0_rt*(r5[3]-r5[1]) + 7.0_rt*(r5[4]-r5[0])) );
}

///
/// @brief Sets the change in the geopotential anomaly across a layer at one h-point, with T, S and
///        p linearly interpolated in the vertical.
///
/// @tparam form      The equation of state to use
/// @param dza        The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
/// @param p_t        Pressure atop the layer [R L2 T-2 ~> Pa]
/// @param p_b        Pressure below the layer [R L2 T-2 ~> Pa]
/// @param T_t        Potential temperature at the top of the layer [C ~> degC]
/// @param T_b        Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t        Salinity at the top the layer [S ~> ppt]
/// @param S_b        Salinity at the bottom the layer [S ~> ppt]
/// @param alpha_ref  A mean specific volume that is subtracted out to reduce the magnitude of each
///                   of the integrals [R-1 ~> m3 kg-1]
/// @param EOS        Equation of state structure
/// @param dc         The parameters of the Wright equations of state
///
template <int form>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void int_spec_vol_dp_generic_plm_dza_point(Real& dza,
                                           Real const p_t,
                                           Real const p_b,
                                           Real const T_t,
                                           Real const T_b,
                                           Real const S_t,
                                           Real const S_b,
                                           Real const alpha_ref,
                                           EOS_C const& EOS,
                                           EOS_density_coeffs const& dc) noexcept
{
    using namespace amrex::literals;

    /// A rational constant [nondim]
    Real const C1_90 = 1.0_rt/90.0_rt;
    /// Weights of top and bottom values at quadrature points [nondim]
    Real wt_t[5], wt_b[5];
    for (int n = 1; n <= 5; ++n) { /// Note that these are reversed from int_density_dz.
        wt_t[n-1] = 0.25_rt * Real(n-1);
        wt_b[n-1] = 1.0_rt - wt_t[n-1];
    }

    /// Specific volumes anomalies along a line of subgrid locations [R-1 ~> m3 kg-1]
    Real a5[5];
    for (int n = 1; n <= 5; ++n) { /// T, S and p are linearly interpolated in the vertical.
        /// Pressures along a line of subgrid locations [R L2 T-2 ~> Pa]
        Real const p5 = wt_t[n-1] * p_t + wt_b[n-1] * p_b;
        /// Salinities along a line of subgrid locations [S ~> ppt]
        Real const S5 = wt_t[n-1] * S_t + wt_b[n-1] * S_b;
        /// Temperatures along a line of subgrid locations [C ~> degC]
        Real const T5 = wt_t[n-1] * T_t + wt_b[n-1] * T_b;
        a5[n-1] = calculate_spec_vol_point<form>(T5, S5, p5, alpha_ref, EOS, dc);
    }

    /// Use Boole's rule to estimate the interface height anomaly change.
    /// The pressure change through a layer [R L2 T-2 ~> Pa]
    Real const dp = p_b - p_t;
    /// The depth averaged specific density anomaly [R-1 ~> m3 kg-1]
    Real const alpha_anom = C1_90*((7.0_rt*(a5[0]+a5[4]) + 32.0_rt*(a5[1]+a5[3])) + 12.0_rt*a5[2]);
    dza = dp*alpha_anom;
}

///
/// @brief Sets the change in the geopotential anomaly across a layer and its integral in pressure
///        through the layer at one h-point, with T, S and p linearly interpolated in the vertical.
///
/// @tparam form      The equation of state to use
/// @param dza        The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
/// @param intp_dza  The integral in pressure through the layer of the geopotential anomaly
///                  relative to the anomaly at the bottom of the layer [R L4 T-4 ~> Pa m2 s-2]
/// @param p_t        Pressure atop the layer [R L2 T-2 ~> Pa]
/// @param p_b        Pressure below the layer [R L2 T-2 ~> Pa]
/// @param T_t        Potential temperature at the top of the layer [C ~> degC]
/// @param T_b        Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t        Salinity at the top the layer [S ~> ppt]
/// @param S_b        Salinity at the bottom the layer [S ~> ppt]
/// @param alpha_ref  A mean specific volume that is subtracted out to reduce the magnitude of each
///                   of the integrals [R-1 ~> m3 kg-1]
/// @param EOS        Equation of state structure
/// @param dc         The parameters of the Wright equations of state
///
template <int form>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void int_spec_vol_dp_generic_plm_dza_intp_point(Real& dza,
                                                Real& intp_dza,
                                                Real const p_t,
                                                Real const p_b,
                                                Real const T_t,
                                                Real const T_b,
                                                Real const S_t,
                                                Real const S_b,
                                                Real const alpha_ref,
                                                EOS_C const& EOS,
                                                EOS_density_coeffs const& dc) noexcept
{
    using namespace amrex::literals;

    /// A rational constant [nondim]
    Real const C1_90 = 1.0_rt/90.0_rt;
    /// Weights of top and bottom values at quadrature points [nondim]
    Real wt_t[5], wt_b[5];
    for (int n = 1; n <= 5; ++n) { /// Note that these are reversed from int_density_dz.
        wt_t[n-1] = 0.25_rt * Real(n-1);
        wt_b[n-1] = 1.0_rt - wt_t[n-1];
    }

    /// Specific volumes anomalies along a line of subgrid locations [R-1 ~> m3 kg-1]
    Real a5[5];
    for (int n = 1; n <= 5; ++n) { /// T, S and p are linearly interpolated in the vertical.
        /// Pressures along a line of subgrid locations [R L2 T-2 ~> Pa]
        Real const p5 = wt_t[n-1] * p_t + wt_b[n-1] * p_b;
        /// Salinities along a line of subgrid locations [S ~> ppt]
        Real const S5 = wt_t[n-1] * S_t + wt_b[n-1] * S_b;
        /// Temperatures along a line of subgrid locations [C ~> degC]
        Real const T5 = wt_t[n-1] * T_t + wt_b[n-1] * T_b;
        a5[n-1] = calculate_spec_vol_point<form>(T5, S5, p5, alpha_ref, EOS, dc);
    }

    /// Use Boole's rule to estimate the interface height anomaly change.
    /// The pressure change through a layer [R L2 T-2 ~> Pa]
    Real const dp = p_b - p_t;
    /// The depth averaged specific density anomaly [R-1 ~> m3 kg-1]
    Real const alpha_anom = C1_90*((7.0_rt*(a5[0]+a5[4]) + 32.0_rt*(a5[1]+a5[3])) + 12.0_rt*a5[2]);
    dza = dp*alpha_anom;
    /// Use a Boole's-rule-like fifth-order accurate estimate of the double integral of
    /// the interface height anomaly.
    intp_dza = 0.5_rt*(dp*dp) *
               (alpha_anom - C1_90*(16.0_rt*(a5[3]-a5[1]) + 7.0_rt*(a5[4]-a5[0])) );
}

} // namespace MOM
