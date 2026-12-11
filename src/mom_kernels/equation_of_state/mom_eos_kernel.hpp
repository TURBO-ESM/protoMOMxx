// SKILLS: 0.3.3
#pragma once
///
/// @file mom_eos_kernel.hpp
/// @brief The MOM6 equation of state structure and per-point device primitives that calculate
///        density with the equation of state it selects.
///
#include <AMReX.H>
#include <AMReX_Gpu.H>
#include <AMReX_REAL.H>

#include <string>
#include <type_traits>

#include "mom_eos_linear_kernel.hpp"
#include "mom_eos_wright_kernel.hpp"
#include "mom_eos_wright_full_kernel.hpp"
#include "mom_eos_wright_red_kernel.hpp"

/// @brief Equation of state structure.
/// Field-for-field mirror of the Fortran `bind(C)` type `EOS_C` -- order and types must not change.
struct EOS_C {
    int    form_of_EOS;              ///< The equation of state to use.
    int    form_of_TFreeze;          ///< The expression for the potential temperature of the
                                     ///< freezing point.
    bool   EOS_quadrature;           ///< If true, always use the generic (quadrature) code for the
                                     ///< integrals of density.
    bool   Compressible;             ///< If true, in situ density is a function of pressure.
    double Rho_T0_S0;                ///< The density at T=0, S=0 [kg m-3]
    double dRho_dT;                  ///< The partial derivative of density with temperature
                                     ///< [kg m-3 degC-1]
    double dRho_dS;                  ///< The partial derivative of density with salinity
                                     ///< [kg m-3 ppt-1]
    double dRho_dp;                  ///< The partial derivative of density with pressure [s2 m-2]
    double TFr_S0_P0;                ///< The freezing potential temperature at S=0, P=0 [degC]
    double dTFr_dS;                  ///< The derivative of freezing point with salinity
                                     ///< [degC ppt-1]
    double dTFr_dp;                  ///< The derivative of freezing point with pressure
                                     ///< [degC Pa-1]
    bool   use_conT_absS;            ///< True if the model internal temperature is the
                                     ///< conservative temperature and the salinity is absolute
                                     ///< salinity.
    bool   TFreeze_S_is_pracS;       ///< True if the freezing point expression is formulated
                                     ///< from practical salinity
    bool   TFreeze_T_is_potT;        ///< True if the freezing point expression yields a
                                     ///< potential temperature
    bool   use_Wright_2nd_deriv_bug; ///< If true, use the buggy version of the second
                                     ///< derivatives of density with temperature and with
                                     ///< temperature and pressure.
    double m_to_Z;                   ///< A constant that translates distances in meters to the
                                     ///< units of depth [Z m-1 ~> 1]
    double kg_m3_to_R;               ///< A constant that translates kilograms per meter cubed to
                                     ///< the units of density [R m3 kg-1 ~> 1]
    double R_to_kg_m3;               ///< A constant that translates the units of density to
                                     ///< kilograms per meter cubed [kg m-3 R-1 ~> 1]
    double RL2_T2_to_Pa;             ///< Convert pressures from R L2 T-2 to Pa [Pa T2 R-1 L-2 ~> 1]
    double L_T_to_m_s;               ///< Convert lateral velocities from L T-1 to m s-1
                                     ///< [m T s-1 L-1 ~> 1]
    double degC_to_C;                ///< A constant that translates degrees Celsius to the units
                                     ///< of temperature [C degC-1 ~> 1]
    double C_to_degC;                ///< A constant that translates the units of temperature to
                                     ///< degrees Celsius [degC C-1 ~> 1]
    double ppt_to_S;                 ///< A constant that translates parts per thousand to the
                                     ///< units of salinity [S ppt-1 ~> 1]
    double S_to_ppt;                 ///< A constant that translates the units of salinity to
                                     ///< parts per thousand [ppt S-1 ~> 1]
    double lin_Rho_T0_S0;            ///< linear_EOS%Rho_T0_S0, the density at T=0, S=0 and p=0
                                     ///< [kg m-3]
    double lin_dRho_dT;              ///< linear_EOS%dRho_dT, the derivative of density with
                                     ///< temperature [kg m-3 degC-1]
    double lin_dRho_dS;              ///< linear_EOS%dRho_dS, the derivative of density with
                                     ///< salinity [kg m-3 ppt-1]
    double lin_dRho_dp;              ///< linear_EOS%dRho_dp, the derivative of density with
                                     ///< pressure [s2 m-2]
    double Wright_three;             ///< buggy_Wright_EOS%three, a constant that can be adjusted
                                     ///< to recreate some bugs [nondim]
};

namespace MOM {
using amrex::Real;

constexpr int EOS_LINEAR = 1;         ///< A named integer specifying an equation of state
constexpr int EOS_UNESCO = 2;         ///< A named integer specifying an equation of state
constexpr int EOS_WRIGHT = 3;         ///< A named integer specifying an equation of state
constexpr int EOS_WRIGHT_FULL = 4;    ///< A named integer specifying an equation of state
constexpr int EOS_WRIGHT_REDUCED = 5; ///< A named integer specifying an equation of state
constexpr int EOS_TEOS10 = 6;         ///< A named integer specifying an equation of state
constexpr int EOS_ROQUET_RHO = 7;     ///< A named integer specifying an equation of state
constexpr int EOS_ROQUET_SPV = 8;     ///< A named integer specifying an equation of state
constexpr int EOS_JACKETT06 = 9;      ///< A named integer specifying an equation of state

/// @brief The parameters of the Wright equations of state, one set per form.
struct EOS_density_coeffs {
    EOS_Wright_coeffs      wright;      ///< Parameters of the buggy Wright equation of state
    EOS_Wright_full_coeffs wright_full; ///< Parameters of the full range Wright equation of state
    EOS_Wright_red_coeffs  wright_red;  ///< Parameters of the reduced range Wright equation of state
};

///
/// @brief Calculates the density of sea water at one point with the equation of state selected by
///        form.  If use_rho_ref is true, the anomaly with respect to rho_ref is returned.
///
/// @tparam form        The equation of state to use
/// @tparam use_rho_ref If true, return the density anomaly with respect to rho_ref
/// @param T            Potential temperature referenced to the surface [C ~> degC]
/// @param S            Salinity [S ~> ppt]
/// @param pressure     Pressure [R L2 T-2 ~> Pa]
/// @param rho_ref      A reference density [R ~> kg m-3]
/// @param EOS          Equation of state structure
/// @param dc           The parameters of the Wright equations of state
/// @return Density (in-situ if pressure is local) [R ~> kg m-3]
///
template <int form, bool use_rho_ref>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
Real calculate_density_point(Real const T, Real const S, Real const pressure, Real const rho_ref,
                             EOS_C const& EOS, EOS_density_coeffs const& dc) noexcept
{
    /// Pressure converted to [Pa]
    Real const pres = EOS.RL2_T2_to_Pa * pressure;
    /// Temperature converted to [degC]
    Real const Ta = EOS.C_to_degC * T;
    /// Salinity converted to [ppt]
    Real const Sa = EOS.S_to_ppt * S;
    /// Density [kg m-3]
    Real rho;

    if constexpr (form == EOS_LINEAR) {
        if constexpr (use_rho_ref) {
            rho = density_anomaly_elem_linear_point(Ta, Sa, pres, EOS.R_to_kg_m3*rho_ref, EOS.lin_Rho_T0_S0,
                                                    EOS.lin_dRho_dT, EOS.lin_dRho_dS, EOS.lin_dRho_dp);
        } else {
            rho = density_elem_linear_point(Ta, Sa, pres, EOS.lin_Rho_T0_S0,
                                            EOS.lin_dRho_dT, EOS.lin_dRho_dS, EOS.lin_dRho_dp);
        }
    } else if constexpr (form == EOS_WRIGHT) {
        if constexpr (use_rho_ref) {
            rho = density_anomaly_elem_buggy_Wright_point(Ta, Sa, pres, EOS.R_to_kg_m3*rho_ref, dc.wright);
        } else {
            rho = density_elem_buggy_Wright_point(Ta, Sa, pres, dc.wright);
        }
    } else if constexpr (form == EOS_WRIGHT_FULL) {
        if constexpr (use_rho_ref) {
            rho = density_anomaly_elem_Wright_full_point(Ta, Sa, pres, EOS.R_to_kg_m3*rho_ref, dc.wright_full);
        } else {
            rho = density_elem_Wright_full_point(Ta, Sa, pres, dc.wright_full);
        }
    } else {
        static_assert(form == EOS_WRIGHT_REDUCED, "calculate_density_point: EOS form not implemented");
        if constexpr (use_rho_ref) {
            rho = density_anomaly_elem_Wright_red_point(Ta, Sa, pres, EOS.R_to_kg_m3*rho_ref, dc.wright_red);
        } else {
            rho = density_elem_Wright_red_point(Ta, Sa, pres, dc.wright_red);
        }
    }

    /// A factor to convert density from kg m-3 to the desired units [R m3 kg-1 ~> 1]
    Real const rho_scale = EOS.kg_m3_to_R;
    return rho_scale * rho;
}

///
/// @brief Calculates the specific volume anomaly of sea water with respect to spv_ref at one point,
///        with the equation of state selected by form.
///
/// @tparam form    The equation of state to use
/// @param T        Potential temperature referenced to the surface [C ~> degC]
/// @param S        Salinity [S ~> ppt]
/// @param pressure Pressure [R L2 T-2 ~> Pa]
/// @param spv_ref  A reference specific volume [R-1 ~> m3 kg-1]
/// @param EOS      Equation of state structure
/// @param dc       The parameters of the Wright equations of state
/// @return In situ specific volume anomaly [R-1 ~> m3 kg-1]
///
template <int form>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
Real calculate_spec_vol_point(Real const T, Real const S, Real const pressure, Real const spv_ref,
                              EOS_C const& EOS, EOS_density_coeffs const& dc) noexcept
{
    /// Pressure converted to [Pa]
    Real const pres = EOS.RL2_T2_to_Pa * pressure;
    /// Temperature converted to [degC]
    Real const Ta = EOS.C_to_degC * T;
    /// Salinity converted to [ppt]
    Real const Sa = EOS.S_to_ppt * S;
    /// Specific volume anomaly [m3 kg-1]
    Real specvol;

    if constexpr (form == EOS_LINEAR) {
        specvol = spec_vol_anomaly_elem_linear_point(Ta, Sa, pres, EOS.kg_m3_to_R*spv_ref, EOS.lin_Rho_T0_S0,
                                                     EOS.lin_dRho_dT, EOS.lin_dRho_dS, EOS.lin_dRho_dp);
    } else if constexpr (form == EOS_WRIGHT) {
        specvol = spec_vol_anomaly_elem_buggy_Wright_point(Ta, Sa, pres, EOS.kg_m3_to_R*spv_ref, dc.wright);
    } else if constexpr (form == EOS_WRIGHT_FULL) {
        specvol = spec_vol_anomaly_elem_Wright_full_point(Ta, Sa, pres, EOS.kg_m3_to_R*spv_ref, dc.wright_full);
    } else {
        static_assert(form == EOS_WRIGHT_REDUCED, "calculate_spec_vol_point: EOS form not implemented");
        specvol = spec_vol_anomaly_elem_Wright_red_point(Ta, Sa, pres, EOS.kg_m3_to_R*spv_ref, dc.wright_red);
    }

    /// A factor to convert specific volume from m3 kg-1 to the desired units [kg m-3 R-1 ~> 1]
    Real const spv_scale = EOS.R_to_kg_m3;
    return spv_scale * specvol;
}

///
/// @brief Calculate the derivatives of density with temperature and salinity at one point with
///        the equation of state selected by form.
///
/// @tparam form     The equation of state to use
/// @param T         Potential temperature referenced to the surface [C ~> degC]
/// @param S         Salinity [S ~> ppt]
/// @param pressure  Pressure [R L2 T-2 ~> Pa]
/// @param drho_dT   The partial derivative of density with potential temperature
///                  [R C-1 ~> kg m-3 degC-1]
/// @param drho_dS   The partial derivative of density with salinity [R S-1 ~> kg m-3 ppt-1]
/// @param EOS       Equation of state structure
/// @param dc        The parameters of the Wright equations of state
///
template <int form>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void calculate_density_derivs_point(Real const T, Real const S, Real const pressure,
                                    Real& drho_dT, Real& drho_dS,
                                    EOS_C const& EOS, EOS_density_coeffs const& dc) noexcept
{
    /// Pressure converted to [Pa]
    Real const press = EOS.RL2_T2_to_Pa * pressure;
    /// Temperature converted to [degC]
    Real const Ta = EOS.C_to_degC * T;
    /// Salinity converted to [ppt]
    Real const Sa = EOS.S_to_ppt * S;

    if constexpr (form == EOS_LINEAR) {
        calculate_density_derivs_elem_linear_point(Ta, Sa, press, drho_dT, drho_dS,
                                                   EOS.lin_dRho_dT, EOS.lin_dRho_dS);
    } else if constexpr (form == EOS_WRIGHT) {
        calculate_density_derivs_elem_buggy_Wright_point(Ta, Sa, press, drho_dT, drho_dS, dc.wright);
    } else if constexpr (form == EOS_WRIGHT_FULL) {
        calculate_density_derivs_elem_Wright_full_point(Ta, Sa, press, drho_dT, drho_dS, dc.wright_full);
    } else {
        static_assert(form == EOS_WRIGHT_REDUCED, "calculate_density_derivs_point: EOS form not implemented");
        calculate_density_derivs_elem_Wright_red_point(Ta, Sa, press, drho_dT, drho_dS, dc.wright_red);
    }

    drho_dT = EOS.kg_m3_to_R * EOS.C_to_degC * drho_dT;
    drho_dS = EOS.kg_m3_to_R * EOS.S_to_ppt * drho_dS;
}

///
/// @brief Calculate the derivatives of specific volume with temperature and salinity at one point
///        with the equation of state selected by form.
///
/// @tparam form     The equation of state to use
/// @param T         Potential temperature referenced to the surface [C ~> degC]
/// @param S         Salinity [S ~> ppt]
/// @param pressure  Pressure [R L2 T-2 ~> Pa]
/// @param dSV_dT    The partial derivative of specific volume with potential temperature
///                  [R-1 C-1 ~> m3 kg-1 degC-1]
/// @param dSV_dS    The partial derivative of specific volume with salinity
///                  [R-1 S-1 ~> m3 kg-1 ppt-1]
/// @param EOS       Equation of state structure
/// @param dc        The parameters of the Wright equations of state
///
template <int form>
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
void calculate_spec_vol_derivs_point(Real const T, Real const S, Real const pressure,
                                     Real& dSV_dT, Real& dSV_dS,
                                     EOS_C const& EOS, EOS_density_coeffs const& dc) noexcept
{
    /// Pressure converted to [Pa]
    Real const pres = EOS.RL2_T2_to_Pa * pressure;
    /// Temperature converted to [degC]
    Real const Ta = EOS.C_to_degC * T;
    /// Salinity converted to [ppt]
    Real const Sa = EOS.S_to_ppt * S;

    if constexpr (form == EOS_LINEAR) {
        calculate_specvol_derivs_elem_linear_point(Ta, Sa, pres, dSV_dT, dSV_dS, EOS.lin_Rho_T0_S0,
                                                   EOS.lin_dRho_dT, EOS.lin_dRho_dS, EOS.lin_dRho_dp);
    } else if constexpr (form == EOS_WRIGHT) {
        calculate_specvol_derivs_elem_buggy_Wright_point(Ta, Sa, pres, dSV_dT, dSV_dS, dc.wright);
    } else if constexpr (form == EOS_WRIGHT_FULL) {
        calculate_specvol_derivs_elem_Wright_full_point(Ta, Sa, pres, dSV_dT, dSV_dS, dc.wright_full);
    } else {
        static_assert(form == EOS_WRIGHT_REDUCED, "calculate_spec_vol_derivs_point: EOS form not implemented");
        calculate_specvol_derivs_elem_Wright_red_point(Ta, Sa, pres, dSV_dT, dSV_dS, dc.wright_red);
    }

    /// A factor to convert specific volume from m3 kg-1 to the desired units [kg R-1 m-3 ~> 1]
    Real const spv_scale = EOS.R_to_kg_m3;
    /// A factor to convert dSV_dT to the desired units [kg degC R-1 C-1 m-3 ~> 1]
    Real const dSVdT_scale = spv_scale * EOS.C_to_degC;
    /// A factor to convert dSV_dS to the desired units [kg ppt R-1 S-1 m-3 ~> 1]
    Real const dSVdS_scale = spv_scale * EOS.S_to_ppt;
    dSV_dT = dSVdT_scale * dSV_dT;
    dSV_dS = dSVdS_scale * dSV_dS;
}

///
/// @brief Calls f with the equation of state form and use_rho_ref as compile-time constants.
///
/// @tparam F          A callable taking (std::integral_constant<int, form>,
///                    std::integral_constant<bool, use_rho_ref>)
/// @param kernel      The name of the calling kernel, for the abort message
/// @param form_of_EOS The equation of state to use
/// @param use_rho_ref Pass rho_ref to the equation of state for more accurate calculation of
///                    density anomalies.
/// @param f           The callable
///
template <class F>
inline void dispatch_EOS_form(const char* kernel, const int form_of_EOS, const bool use_rho_ref, F&& f)
{
    auto with_rho_ref = [&](auto form) {
        if (use_rho_ref) {
            f(form, std::true_type{});
        } else {
            f(form, std::false_type{});
        }
    };
    switch (form_of_EOS) {
        case EOS_LINEAR:         with_rho_ref(std::integral_constant<int, EOS_LINEAR>{});         break;
        case EOS_WRIGHT:         with_rho_ref(std::integral_constant<int, EOS_WRIGHT>{});         break;
        case EOS_WRIGHT_FULL:    with_rho_ref(std::integral_constant<int, EOS_WRIGHT_FULL>{});    break;
        case EOS_WRIGHT_REDUCED: with_rho_ref(std::integral_constant<int, EOS_WRIGHT_REDUCED>{}); break;
        default:
            amrex::Abort(std::string(kernel) + ": equation of state form " + std::to_string(form_of_EOS) +
                         " not yet implemented [" + __FILE__ + ":" + std::to_string(__LINE__) + "]");
    }
}

} // namespace MOM
