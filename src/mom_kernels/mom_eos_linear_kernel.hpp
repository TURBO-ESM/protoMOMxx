// SKILLS: 0.3.3
#pragma once
///
/// @file mom_eos_linear_kernel.hpp
/// @brief Per-point device primitives for the MOM6 linear equation of state kernels.
///
#include <AMReX_Gpu.H>
#include <AMReX_REAL.H>

namespace MOM {
using amrex::Real;

///
/// @brief Sets the change in the pressure anomaly across a layer at one h-point.
///
/// @param dpa        The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param z_t        Height at the top of the layer [Z ~> m]
/// @param z_b        Height at the bottom of the layer [Z ~> m]
/// @param T          Potential temperature relative to the surface [C ~> degC]
/// @param S          Salinity [S ~> ppt]
/// @param z0pres     The height at which the pressure is zero [Z ~> m]
/// @param GxRho      The gravitational acceleration times mean ocean density [R L2 Z-1 T-2 ~> Pa m-1]
/// @param rho_ref    A mean density [R ~> kg m-3], that is subtracted out to reduce the magnitude
///                   of each of the integrals.
/// @param G_e        The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param Rho_T0_S0  The density at T=0, S=0 [R ~> kg m-3]
/// @param dRho_dT    The derivative of density with temperature [R C-1 ~> kg m-3 degC-1]
/// @param dRho_dS    The derivative of density with salinity [R S-1 ~> kg m-3 ppt-1]
/// @param dRho_dp    The derivative of density with pressure [L-2 T2 ~> m-2 s2]
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void int_density_dz_linear_dpa_point(Real& dpa,
                                     Real const z_t,
                                     Real const z_b,
                                     Real const T,
                                     Real const S,
                                     Real const z0pres,
                                     Real const GxRho,
                                     Real const rho_ref,
                                     Real const G_e,
                                     Real const Rho_T0_S0,
                                     Real const dRho_dT,
                                     Real const dRho_dS,
                                     Real const dRho_dp) noexcept
{
    using namespace amrex::literals;

    /// Layer thickness [Z ~> m]
    Real const dz = z_t - z_b;
    /// The layer averaged pressure [R L2 T-2 ~> Pa]
    Real const p_ave = -GxRho * (0.5_rt * (z_t + z_b) - z0pres);
    /// The density anomaly from rho_ref [R ~> kg m-3]
    Real const rho_anom = (Rho_T0_S0 - rho_ref) + dRho_dT * T + dRho_dS * S + dRho_dp * p_ave;
    dpa = G_e * rho_anom * dz;
}

///
/// @brief Sets the change in the pressure anomaly across a layer and its integral through the
///        thickness of the layer at one h-point.
///
/// @param dpa        The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param intz_dpa   The integral through the thickness of the layer of the pressure anomaly
///                   relative to the anomaly at the top of the layer [R L2 Z T-2 ~> Pa m]
/// @param z_t        Height at the top of the layer [Z ~> m]
/// @param z_b        Height at the bottom of the layer [Z ~> m]
/// @param T          Potential temperature relative to the surface [C ~> degC]
/// @param S          Salinity [S ~> ppt]
/// @param z0pres     The height at which the pressure is zero [Z ~> m]
/// @param GxRho      The gravitational acceleration times mean ocean density [R L2 Z-1 T-2 ~> Pa m-1]
/// @param rho_ref    A mean density [R ~> kg m-3], that is subtracted out to reduce the magnitude
///                   of each of the integrals.
/// @param G_e        The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param Rho_T0_S0  The density at T=0, S=0 [R ~> kg m-3]
/// @param dRho_dT    The derivative of density with temperature [R C-1 ~> kg m-3 degC-1]
/// @param dRho_dS    The derivative of density with salinity [R S-1 ~> kg m-3 ppt-1]
/// @param dRho_dp    The derivative of density with pressure [L-2 T2 ~> m-2 s2]
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void int_density_dz_linear_dpa_intz_point(Real& dpa,
                                          Real& intz_dpa,
                                          Real const z_t,
                                          Real const z_b,
                                          Real const T,
                                          Real const S,
                                          Real const z0pres,
                                          Real const GxRho,
                                          Real const rho_ref,
                                          Real const G_e,
                                          Real const Rho_T0_S0,
                                          Real const dRho_dT,
                                          Real const dRho_dS,
                                          Real const dRho_dp) noexcept
{
    using namespace amrex::literals;

    /// Rational constant [nondim]
    Real const C1_6 = 1.0_rt / 6.0_rt;

    /// Layer thickness [Z ~> m]
    Real const dz = z_t - z_b;
    /// The layer averaged pressure [R L2 T-2 ~> Pa]
    Real const p_ave = -GxRho * (0.5_rt * (z_t + z_b) - z0pres);
    /// The density anomaly from rho_ref [R ~> kg m-3]
    Real const rho_anom = (Rho_T0_S0 - rho_ref) + dRho_dT * T + dRho_dS * S + dRho_dp * p_ave;
    dpa = G_e * rho_anom * dz;
    intz_dpa = 0.5_rt * G_e * (rho_anom - C1_6 * dRho_dp * (GxRho * dz)) * (dz * dz);
}

///
/// @brief Sets the change in the geopotential anomaly across a layer at one h-point.
///
/// @param dza        The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
/// @param p_t        Pressure at the top of the layer [R L2 T-2 ~> Pa]
/// @param p_b        Pressure at the bottom of the layer [R L2 T-2 ~> Pa]
/// @param T          Potential temperature relative to the surface [C ~> degC]
/// @param S          Salinity [S ~> ppt]
/// @param alpha_ref  A mean specific volume that is subtracted out to reduce the magnitude of each
///                   of the integrals [R-1 ~> m3 kg-1].
/// @param Rho_T0_S0  The density at T=0, S=0 [R ~> kg m-3]
/// @param dRho_dT    The derivative of density with temperature [R C-1 ~> kg m-3 degC-1]
/// @param dRho_dS    The derivative of density with salinity [R S-1 ~> kg m-3 ppt-1]
/// @param dRho_dp    The derivative of density with pressure [L-2 T2 ~> m-2 s2]
/// @param lambda     The sound speed squared [L2 T-2 ~> m2 s-2]
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void int_spec_vol_dp_linear_dza_point(Real& dza,
                                      Real const p_t,
                                      Real const p_b,
                                      Real const T,
                                      Real const S,
                                      Real const alpha_ref,
                                      Real const Rho_T0_S0,
                                      Real const dRho_dT,
                                      Real const dRho_dS,
                                      Real const dRho_dp,
                                      Real const lambda) noexcept
{
    using namespace amrex::literals;

    /// Rational constants [nondim]
    Real const C1_3 = 1.0_rt/3.0_rt, C1_7 = 1.0_rt/7.0_rt, C1_9 = 1.0_rt/9.0_rt;

    /// Layer pressure thickness [R L2 T-2 ~> Pa]
    Real const dp = p_b - p_t;
    /// The layer averaged pressure [R L2 T-2 ~> Pa]
    Real const p_ave = 0.5_rt * (p_t + p_b);

    /// The density anomaly due to T, S and p [R ~> kg m-3]
    Real const drho = (dRho_dT * T + dRho_dS * S) + dRho_dp * p_ave;
    /// The specific volume at p_ave [R-1 ~> m3 kg-1]
    Real const alpha_p_ave = 1.0_rt / (Rho_T0_S0 + drho);

    /// A realistic upbound of eps is ~0.02, using dRho_dp ~ (1500 m/s)**(-2), alpha_p_ave ~ 1/(1030 kg/m3)
    /// and dp ~ 1e8 Pa [~dz=10000m]. And if we use dp ~ 1e6 [~dz=100m], eps ~ 2e-4.
    /// Analytically dza = 1/dRho_dp * ln[(1+eps)/(1-eps)] - alpha_ref * dp, and the expression here gives the first
    /// five terms from its Taylor series with a truncation error of O(eps**11), which is beyond double floating
    /// point precision.
    /// A nondimensional ratio and its square [nondim]
    Real const eps = 0.5_rt * (dRho_dp * dp) * alpha_p_ave;
    Real const eps2 = eps * eps;
    /// alpha_anom = 1.0/(Rho_T0_S0 + dRho) - alpha_ref
    /// The specific volume anomaly from 1/rho_ref [R-1 ~> m3 kg-1]
    Real const alpha_anom = ((1.0_rt - Rho_T0_S0 * alpha_ref) - drho * alpha_ref) / (Rho_T0_S0 + drho);
    /// The following expression would be more efficient but I suspect it changes answer.
    /// alpha_anom = ((1.0 - Rho_T0_S0 * alpha_ref) - drho * alpha_ref) * alpha_p_ave
    /// [L2 T-2 ~> m2 s-2]
    Real const rem = (lambda * eps2) * (C1_3 + eps2 * (0.2_rt + eps2 * (C1_7 + C1_9 * eps2)));
    dza = alpha_anom * dp + 2.0_rt * eps * rem;
}

///
/// @brief Sets the change in the geopotential anomaly across a layer and its integral in pressure
///        through the layer at one h-point.
///
/// @param dza        The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
/// @param intp_dza   The integral in pressure through the layer of the geopotential anomaly
///                   relative to the anomaly at the bottom of the layer [R L4 T-4 ~> Pa m2 s-2]
/// @param p_t        Pressure at the top of the layer [R L2 T-2 ~> Pa]
/// @param p_b        Pressure at the bottom of the layer [R L2 T-2 ~> Pa]
/// @param T          Potential temperature relative to the surface [C ~> degC]
/// @param S          Salinity [S ~> ppt]
/// @param alpha_ref  A mean specific volume that is subtracted out to reduce the magnitude of each
///                   of the integrals [R-1 ~> m3 kg-1].
/// @param Rho_T0_S0  The density at T=0, S=0 [R ~> kg m-3]
/// @param dRho_dT    The derivative of density with temperature [R C-1 ~> kg m-3 degC-1]
/// @param dRho_dS    The derivative of density with salinity [R S-1 ~> kg m-3 ppt-1]
/// @param dRho_dp    The derivative of density with pressure [L-2 T2 ~> m-2 s2]
/// @param lambda     The sound speed squared [L2 T-2 ~> m2 s-2]
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void int_spec_vol_dp_linear_dza_intp_point(Real& dza,
                                           Real& intp_dza,
                                           Real const p_t,
                                           Real const p_b,
                                           Real const T,
                                           Real const S,
                                           Real const alpha_ref,
                                           Real const Rho_T0_S0,
                                           Real const dRho_dT,
                                           Real const dRho_dS,
                                           Real const dRho_dp,
                                           Real const lambda) noexcept
{
    using namespace amrex::literals;

    /// Rational constants [nondim]
    Real const C1_3 = 1.0_rt/3.0_rt, C1_7 = 1.0_rt/7.0_rt, C1_9 = 1.0_rt/9.0_rt;

    /// Layer pressure thickness [R L2 T-2 ~> Pa]
    Real const dp = p_b - p_t;
    /// The layer averaged pressure [R L2 T-2 ~> Pa]
    Real const p_ave = 0.5_rt * (p_t + p_b);

    /// The density anomaly due to T, S and p [R ~> kg m-3]
    Real const drho = (dRho_dT * T + dRho_dS * S) + dRho_dp * p_ave;
    /// The specific volume at p_ave [R-1 ~> m3 kg-1]
    Real const alpha_p_ave = 1.0_rt / (Rho_T0_S0 + drho);

    /// A realistic upbound of eps is ~0.02, using dRho_dp ~ (1500 m/s)**(-2), alpha_p_ave ~ 1/(1030 kg/m3)
    /// and dp ~ 1e8 Pa [~dz=10000m]. And if we use dp ~ 1e6 [~dz=100m], eps ~ 2e-4.
    /// Analytically dza = 1/dRho_dp * ln[(1+eps)/(1-eps)] - alpha_ref * dp, and the expression here gives the first
    /// five terms from its Taylor series with a truncation error of O(eps**11), which is beyond double floating
    /// point precision.
    /// A nondimensional ratio and its square [nondim]
    Real const eps = 0.5_rt * (dRho_dp * dp) * alpha_p_ave;
    Real const eps2 = eps * eps;
    /// alpha_anom = 1.0/(Rho_T0_S0 + dRho) - alpha_ref
    /// The specific volume anomaly from 1/rho_ref [R-1 ~> m3 kg-1]
    Real const alpha_anom = ((1.0_rt - Rho_T0_S0 * alpha_ref) - drho * alpha_ref) / (Rho_T0_S0 + drho);
    /// The following expression would be more efficient but I suspect it changes answer.
    /// alpha_anom = ((1.0 - Rho_T0_S0 * alpha_ref) - drho * alpha_ref) * alpha_p_ave
    /// [L2 T-2 ~> m2 s-2]
    Real const rem = (lambda * eps2) * (C1_3 + eps2 * (0.2_rt + eps2 * (C1_7 + C1_9 * eps2)));
    dza = alpha_anom * dp + 2.0_rt * eps * rem;
    intp_dza = 0.5_rt * alpha_anom * (dp * dp) - dp * ((1.0_rt - eps) * rem);
}

} // namespace MOM
