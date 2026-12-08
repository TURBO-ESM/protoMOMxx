// SKILLS: 0.3.3
#pragma once
///
/// @file mom_eos_wright_red_kernel.hpp
/// @brief Per-point device primitives for the MOM6 equation of state using the Wright 1997
///        expressions with reduced range of data.
///
#include <AMReX_Gpu.H>
#include <AMReX_REAL.H>

namespace MOM {
using amrex::Real;

/// @brief The parameters in the Wright equation of state using the reduced range formula,
///        partly rescaled by the temperature and salinity scaling factors.
struct EOS_Wright_red_coeffs {
    Real a0;   ///< A parameter in the Wright alpha_0 fit [m3 kg-1]
    Real a1s;  ///< Partly rescaled version of a1 [m3 kg-1 C-1 ~> m3 kg-1 degC-1]
    Real a2s;  ///< Partly rescaled version of a2 [m3 kg-1 S-1 ~> m3 kg-1 PSU-1]
    Real b0;   ///< A parameter in the Wright p_0 fit [Pa]
    Real b1s;  ///< Partly rescaled version of b1 [Pa C-1 ~> Pa degC-1]
    Real b2s;  ///< Partly rescaled version of b2 [Pa C-2 ~> Pa degC-2]
    Real b3s;  ///< Partly rescaled version of b3 [Pa C-3 ~> Pa degC-3]
    Real b4s;  ///< Partly rescaled version of b4 [Pa S-1 ~> Pa PSU-1]
    Real b5s;  ///< Partly rescaled version of b5 [Pa C-1 S-1 ~> Pa degC-1 PSU-1]
    Real c0;   ///< A parameter in the Wright lambda fit [m2 s-2]
    Real c1s;  ///< Partly rescaled version of c1 [m2 s-2 C-1 ~> m2 s-2 degC-1]
    Real c2s;  ///< Partly rescaled version of c2 [m2 s-2 C-2 ~> m2 s-2 degC-2]
    Real c3s;  ///< Partly rescaled version of c3 [m2 s-2 C-3 ~> m2 s-2 degC-3]
    Real c4s;  ///< Partly rescaled version of c4 [m2 s-2 S-1 ~> m2 s-2 PSU-1]
    Real c5s;  ///< Partly rescaled version of c5 [m2 s-2 C-1 S-1 ~> m2 s-2 degC-1 PSU-1]
};

///
/// @brief Sets the Wright EOS terms and the change in the pressure anomaly across a layer at one
///        h-point.
///
/// @param dpa          The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param al0_2d       A term in the Wright EOS [m3 kg-1]
/// @param p0_2d        A term in the Wright EOS [Pa]
/// @param lambda_2d    A term in the Wright EOS [m2 s-2]
/// @param z_t          Height at the top of the layer [Z ~> m]
/// @param z_b          Height at the bottom of the layer [Z ~> m]
/// @param T            Potential temperature relative to the surface [C ~> degC]
/// @param S            Salinity [S ~> PSU]
/// @param z0pres       The height at which the pressure is zero [Z ~> m]
/// @param GxRho        The gravitational acceleration times density and unit conversion factors
///                     [Pa Z-1 ~> kg m-2 s-2]
/// @param g_Earth      The gravitational acceleration [m2 Z-1 s-2 ~> m s-2]
/// @param I_Rho        The inverse of the Boussinesq density [m3 kg-1]
/// @param rho_ref_mks  The reference density in MKS units [kg m-3]
/// @param Pa_to_RL2_T2 A conversion factor of pressures from Pa to the output units indicated by
///                     pres_scale [R L2 T-2 Pa-1 ~> 1]
/// @param cf           The partly rescaled parameters in the Wright equation of state
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void int_density_dz_wright_red_dpa_point(Real& dpa,
                                     Real& al0_2d,
                                     Real& p0_2d,
                                     Real& lambda_2d,
                                     Real const z_t,
                                     Real const z_b,
                                     Real const T,
                                     Real const S,
                                     Real const z0pres,
                                     Real const GxRho,
                                     Real const g_Earth,
                                     Real const I_Rho,
                                     Real const rho_ref_mks,
                                     Real const Pa_to_RL2_T2,
                                     EOS_Wright_red_coeffs const& cf) noexcept
{
    using namespace amrex::literals;

    /// Rational constants [nondim]
    Real const C1_3 = 1.0_rt/3.0_rt, C1_7 = 1.0_rt/7.0_rt;
    /// Rational constants [nondim]
    Real const C1_9 = 1.0_rt/9.0_rt;

    al0_2d = cf.a0 + (cf.a1s*T + cf.a2s*S);
    p0_2d = cf.b0 + ( cf.b4s*S + T * (cf.b1s + (T*(cf.b2s + cf.b3s*T) + cf.b5s*S)) );
    lambda_2d = cf.c0 + ( cf.c4s*S + T * (cf.c1s + (T*(cf.c2s + cf.c3s*T) + cf.c5s*S)) );

    /// A term in the Wright EOS [m3 kg-1]
    Real const al0 = al0_2d;
    /// A term in the Wright EOS [Pa]
    Real const p0 = p0_2d;
    /// A term in the Wright EOS [m2 s-2]
    Real const lambda = lambda_2d;

    /// The layer thickness [Z ~> m].
    Real const dz = z_t - z_b;
    /// The layer averaged pressure [Pa]
    Real const p_ave = -GxRho*(0.5_rt*(z_t+z_b) - z0pres);

    /// The inverse of al0 [kg m-3]
    Real const I_al0 = 1.0_rt / al0;
    /// The inverse of the denominator [Pa-1]
    Real const I_Lzz = 1.0_rt / ((p0 + p_ave) + lambda * I_al0);
    /// A nondimensional ratio and its square [nondim]
    Real const eps = 0.5_rt*(GxRho*dz)*I_Lzz;
    Real const eps2 = eps*eps;

    ///     rho(j) = (pressure(j) + p0) / (lambda + al0*(pressure(j) + p0))

    /// The density anomaly from rho_ref [kg m-3].
    Real const rho_anom = (p0 + p_ave)*(I_Lzz*I_al0) - rho_ref_mks;
    /// [kg m-1 s-2]
    Real const rem = (I_Rho * (lambda * (I_al0*I_al0))) *
                     (eps2 * (C1_3 + eps2*(0.2_rt + eps2*(C1_7 + C1_9*eps2))));
    dpa = Pa_to_RL2_T2 * ((g_Earth*rho_anom)*dz - 2.0_rt*eps*rem);
}

///
/// @brief Sets the Wright EOS terms, the change in the pressure anomaly across a layer and its
///        integral through the thickness of the layer at one h-point.
///
/// @param dpa          The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param intz_dpa     The integral through the thickness of the layer of the pressure anomaly
///                     relative to the anomaly at the top of the layer [R Z L2 T-2 ~> Pa m]
/// @param al0_2d       A term in the Wright EOS [m3 kg-1]
/// @param p0_2d        A term in the Wright EOS [Pa]
/// @param lambda_2d    A term in the Wright EOS [m2 s-2]
/// @param z_t          Height at the top of the layer [Z ~> m]
/// @param z_b          Height at the bottom of the layer [Z ~> m]
/// @param T            Potential temperature relative to the surface [C ~> degC]
/// @param S            Salinity [S ~> PSU]
/// @param z0pres       The height at which the pressure is zero [Z ~> m]
/// @param GxRho        The gravitational acceleration times density and unit conversion factors
///                     [Pa Z-1 ~> kg m-2 s-2]
/// @param g_Earth      The gravitational acceleration [m2 Z-1 s-2 ~> m s-2]
/// @param I_Rho        The inverse of the Boussinesq density [m3 kg-1]
/// @param rho_ref_mks  The reference density in MKS units [kg m-3]
/// @param Pa_to_RL2_T2 A conversion factor of pressures from Pa to the output units indicated by
///                     pres_scale [R L2 T-2 Pa-1 ~> 1]
/// @param cf           The partly rescaled parameters in the Wright equation of state
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void int_density_dz_wright_red_dpa_intz_point(Real& dpa,
                                          Real& intz_dpa,
                                          Real& al0_2d,
                                          Real& p0_2d,
                                          Real& lambda_2d,
                                          Real const z_t,
                                          Real const z_b,
                                          Real const T,
                                          Real const S,
                                          Real const z0pres,
                                          Real const GxRho,
                                          Real const g_Earth,
                                          Real const I_Rho,
                                          Real const rho_ref_mks,
                                          Real const Pa_to_RL2_T2,
                                          EOS_Wright_red_coeffs const& cf) noexcept
{
    using namespace amrex::literals;

    /// Rational constants [nondim]
    Real const C1_3 = 1.0_rt/3.0_rt, C1_7 = 1.0_rt/7.0_rt;
    /// Rational constants [nondim]
    Real const C1_9 = 1.0_rt/9.0_rt;

    al0_2d = cf.a0 + (cf.a1s*T + cf.a2s*S);
    p0_2d = cf.b0 + ( cf.b4s*S + T * (cf.b1s + (T*(cf.b2s + cf.b3s*T) + cf.b5s*S)) );
    lambda_2d = cf.c0 + ( cf.c4s*S + T * (cf.c1s + (T*(cf.c2s + cf.c3s*T) + cf.c5s*S)) );

    /// A term in the Wright EOS [m3 kg-1]
    Real const al0 = al0_2d;
    /// A term in the Wright EOS [Pa]
    Real const p0 = p0_2d;
    /// A term in the Wright EOS [m2 s-2]
    Real const lambda = lambda_2d;

    /// The layer thickness [Z ~> m].
    Real const dz = z_t - z_b;
    /// The layer averaged pressure [Pa]
    Real const p_ave = -GxRho*(0.5_rt*(z_t+z_b) - z0pres);

    /// The inverse of al0 [kg m-3]
    Real const I_al0 = 1.0_rt / al0;
    /// The inverse of the denominator [Pa-1]
    Real const I_Lzz = 1.0_rt / ((p0 + p_ave) + lambda * I_al0);
    /// A nondimensional ratio and its square [nondim]
    Real const eps = 0.5_rt*(GxRho*dz)*I_Lzz;
    Real const eps2 = eps*eps;

    ///     rho(j) = (pressure(j) + p0) / (lambda + al0*(pressure(j) + p0))

    /// The density anomaly from rho_ref [kg m-3].
    Real const rho_anom = (p0 + p_ave)*(I_Lzz*I_al0) - rho_ref_mks;
    /// [kg m-1 s-2]
    Real const rem = (I_Rho * (lambda * (I_al0*I_al0))) *
                     (eps2 * (C1_3 + eps2*(0.2_rt + eps2*(C1_7 + C1_9*eps2))));
    dpa = Pa_to_RL2_T2 * ((g_Earth*rho_anom)*dz - 2.0_rt*eps*rem);
    intz_dpa = Pa_to_RL2_T2 * (0.5_rt*(g_Earth*rho_anom)*(dz*dz) - dz*((1.0_rt+eps)*rem));
}

///
/// @brief Sets the Wright EOS terms and the change in the geopotential anomaly across a layer at
///        one h-point.
///
/// @param dza        The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
/// @param al0_2d     A term in the Wright EOS [R-1 ~> m3 kg-1]
/// @param p0_2d      A term in the Wright EOS [R L2 T-2 ~> Pa]
/// @param lambda_2d  A term in the Wright EOS [L2 T-2 ~> m2 s-2]
/// @param p_t        Pressure at the top of the layer [R L2 T-2 ~> Pa]
/// @param p_b        Pressure at the bottom of the layer [R L2 T-2 ~> Pa]
/// @param T          Potential temperature relative to the surface [C ~> degC]
/// @param S          Salinity [S ~> PSU]
/// @param spv_ref    A mean specific volume that is subtracted out to reduce the magnitude of each
///                   of the integrals [R-1 ~> m3 kg-1].
/// @param al0_scale  Scaling factor to convert al0 from MKS units [kg m-3 R-1 ~> 1]
/// @param p0_scale   Scaling factor to convert p0 from MKS units [R L2 T-2 Pa-1 ~> 1]
/// @param lam_scale  Scaling factor to convert lambda from MKS units [L2 s2 T-2 m-2 ~> 1]
/// @param cf         The partly rescaled parameters in the Wright equation of state
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void int_spec_vol_dp_wright_red_dza_point(Real& dza,
                                      Real& al0_2d,
                                      Real& p0_2d,
                                      Real& lambda_2d,
                                      Real const p_t,
                                      Real const p_b,
                                      Real const T,
                                      Real const S,
                                      Real const spv_ref,
                                      Real const al0_scale,
                                      Real const p0_scale,
                                      Real const lam_scale,
                                      EOS_Wright_red_coeffs const& cf) noexcept
{
    using namespace amrex::literals;

    /// Rational constants [nondim]
    Real const C1_3 = 1.0_rt/3.0_rt, C1_7 = 1.0_rt/7.0_rt;
    /// Rational constants [nondim]
    Real const C1_9 = 1.0_rt/9.0_rt;

    al0_2d = al0_scale * ( cf.a0 + (cf.a1s*T + cf.a2s*S) );
    p0_2d = p0_scale * ( cf.b0 + ( cf.b4s*S + T * (cf.b1s + (T*(cf.b2s + cf.b3s*T) + cf.b5s*S)) ) );
    lambda_2d = lam_scale * ( cf.c0 + ( cf.c4s*S + T * (cf.c1s + (T*(cf.c2s + cf.c3s*T) + cf.c5s*S)) ) );

    /// A term in the Wright EOS [R-1 ~> m3 kg-1]
    Real const al0 = al0_2d;
    /// A term in the Wright EOS [R L2 T-2 ~> Pa]
    Real const p0 = p0_2d;
    /// A term in the Wright EOS [L2 T-2 ~> m2 s-2]
    Real const lambda = lambda_2d;
    /// The pressure change through a layer [R L2 T-2 ~> Pa].
    Real const dp = p_b - p_t;
    /// The layer average pressure [R L2 T-2 ~> Pa]
    Real const p_ave = 0.5_rt*(p_t+p_b);
    /// The inverse of p0 plus p_ave [T2 R-1 L-2 ~> Pa-1].
    Real const I_pterm = 1.0_rt / (p0 + p_ave);

    /// A nondimensional ratio and its square [nondim]
    Real const eps = 0.5_rt * dp * I_pterm;
    Real const eps2 = eps*eps;
    /// The depth averaged specific volume anomaly [R-1 ~> m3 kg-1].
    Real const alpha_anom = (al0 - spv_ref) + lambda * I_pterm;
    /// [L2 T-2 ~> m2 s-2]
    Real const rem = (lambda * eps2) * (C1_3 + eps2*(0.2_rt + eps2*(C1_7 + C1_9*eps2)));
    dza = alpha_anom*dp + 2.0_rt*eps*rem;
}

///
/// @brief Sets the Wright EOS terms, the change in the geopotential anomaly across a layer and its
///        integral in pressure through the layer at one h-point.
///
/// @param dza        The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
/// @param intp_dza   The integral in pressure through the layer of the geopotential anomaly
///                   relative to the anomaly at the bottom of the layer [R L4 T-4 ~> Pa m2 s-2]
/// @param al0_2d     A term in the Wright EOS [R-1 ~> m3 kg-1]
/// @param p0_2d      A term in the Wright EOS [R L2 T-2 ~> Pa]
/// @param lambda_2d  A term in the Wright EOS [L2 T-2 ~> m2 s-2]
/// @param p_t        Pressure at the top of the layer [R L2 T-2 ~> Pa]
/// @param p_b        Pressure at the bottom of the layer [R L2 T-2 ~> Pa]
/// @param T          Potential temperature relative to the surface [C ~> degC]
/// @param S          Salinity [S ~> PSU]
/// @param spv_ref    A mean specific volume that is subtracted out to reduce the magnitude of each
///                   of the integrals [R-1 ~> m3 kg-1].
/// @param al0_scale  Scaling factor to convert al0 from MKS units [kg m-3 R-1 ~> 1]
/// @param p0_scale   Scaling factor to convert p0 from MKS units [R L2 T-2 Pa-1 ~> 1]
/// @param lam_scale  Scaling factor to convert lambda from MKS units [L2 s2 T-2 m-2 ~> 1]
/// @param cf         The partly rescaled parameters in the Wright equation of state
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void int_spec_vol_dp_wright_red_dza_intp_point(Real& dza,
                                           Real& intp_dza,
                                           Real& al0_2d,
                                           Real& p0_2d,
                                           Real& lambda_2d,
                                           Real const p_t,
                                           Real const p_b,
                                           Real const T,
                                           Real const S,
                                           Real const spv_ref,
                                           Real const al0_scale,
                                           Real const p0_scale,
                                           Real const lam_scale,
                                           EOS_Wright_red_coeffs const& cf) noexcept
{
    using namespace amrex::literals;

    /// Rational constants [nondim]
    Real const C1_3 = 1.0_rt/3.0_rt, C1_7 = 1.0_rt/7.0_rt;
    /// Rational constants [nondim]
    Real const C1_9 = 1.0_rt/9.0_rt;

    al0_2d = al0_scale * ( cf.a0 + (cf.a1s*T + cf.a2s*S) );
    p0_2d = p0_scale * ( cf.b0 + ( cf.b4s*S + T * (cf.b1s + (T*(cf.b2s + cf.b3s*T) + cf.b5s*S)) ) );
    lambda_2d = lam_scale * ( cf.c0 + ( cf.c4s*S + T * (cf.c1s + (T*(cf.c2s + cf.c3s*T) + cf.c5s*S)) ) );

    /// A term in the Wright EOS [R-1 ~> m3 kg-1]
    Real const al0 = al0_2d;
    /// A term in the Wright EOS [R L2 T-2 ~> Pa]
    Real const p0 = p0_2d;
    /// A term in the Wright EOS [L2 T-2 ~> m2 s-2]
    Real const lambda = lambda_2d;
    /// The pressure change through a layer [R L2 T-2 ~> Pa].
    Real const dp = p_b - p_t;
    /// The layer average pressure [R L2 T-2 ~> Pa]
    Real const p_ave = 0.5_rt*(p_t+p_b);
    /// The inverse of p0 plus p_ave [T2 R-1 L-2 ~> Pa-1].
    Real const I_pterm = 1.0_rt / (p0 + p_ave);

    /// A nondimensional ratio and its square [nondim]
    Real const eps = 0.5_rt * dp * I_pterm;
    Real const eps2 = eps*eps;
    /// The depth averaged specific volume anomaly [R-1 ~> m3 kg-1].
    Real const alpha_anom = (al0 - spv_ref) + lambda * I_pterm;
    /// [L2 T-2 ~> m2 s-2]
    Real const rem = (lambda * eps2) * (C1_3 + eps2*(0.2_rt + eps2*(C1_7 + C1_9*eps2)));
    dza = alpha_anom*dp + 2.0_rt*eps*rem;
    intp_dza = 0.5_rt*alpha_anom*(dp*dp) - dp*((1.0_rt-eps)*rem);
}

} // namespace MOM
