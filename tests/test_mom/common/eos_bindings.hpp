// Reconstruction of the equation of state structure from its captured fields.
// The Fortran shims record it with record_EOS(rec, prefix, EOS), one scalar per
// field of the bind(C) mirror, named "<prefix>_<field>".

// SKILLS: 0.3.3

#pragma once

#include <string>

#include "captured_io.hpp"
#include "mom_eos_kernel.hpp"

namespace test_mom {

/// @brief Reads a captured equation of state structure.
/// @param captured The captured Fortran I/O fixture
/// @param prefix   The start of each captured field name, e.g. "_EOS"
/// @return The equation of state structure, field for field
inline EOS_C read_eos(const CapturedFile& captured, const std::string& prefix) {
    EOS_C eos{};
    eos.form_of_EOS              = captured.integer(prefix + "_form_of_EOS");
    eos.form_of_TFreeze          = captured.integer(prefix + "_form_of_TFreeze");
    eos.EOS_quadrature           = captured.logical(prefix + "_EOS_quadrature");
    eos.Compressible             = captured.logical(prefix + "_Compressible");
    eos.Rho_T0_S0                = captured.real64(prefix + "_Rho_T0_S0");
    eos.dRho_dT                  = captured.real64(prefix + "_dRho_dT");
    eos.dRho_dS                  = captured.real64(prefix + "_dRho_dS");
    eos.dRho_dp                  = captured.real64(prefix + "_dRho_dp");
    eos.TFr_S0_P0                = captured.real64(prefix + "_TFr_S0_P0");
    eos.dTFr_dS                  = captured.real64(prefix + "_dTFr_dS");
    eos.dTFr_dp                  = captured.real64(prefix + "_dTFr_dp");
    eos.use_conT_absS            = captured.logical(prefix + "_use_conT_absS");
    eos.TFreeze_S_is_pracS       = captured.logical(prefix + "_TFreeze_S_is_pracS");
    eos.TFreeze_T_is_potT        = captured.logical(prefix + "_TFreeze_T_is_potT");
    eos.use_Wright_2nd_deriv_bug = captured.logical(prefix + "_use_Wright_2nd_deriv_bug");
    eos.m_to_Z                   = captured.real64(prefix + "_m_to_Z");
    eos.kg_m3_to_R               = captured.real64(prefix + "_kg_m3_to_R");
    eos.R_to_kg_m3               = captured.real64(prefix + "_R_to_kg_m3");
    eos.RL2_T2_to_Pa             = captured.real64(prefix + "_RL2_T2_to_Pa");
    eos.L_T_to_m_s               = captured.real64(prefix + "_L_T_to_m_s");
    eos.degC_to_C                = captured.real64(prefix + "_degC_to_C");
    eos.C_to_degC                = captured.real64(prefix + "_C_to_degC");
    eos.ppt_to_S                 = captured.real64(prefix + "_ppt_to_S");
    eos.S_to_ppt                 = captured.real64(prefix + "_S_to_ppt");
    eos.lin_Rho_T0_S0            = captured.real64(prefix + "_lin_Rho_T0_S0");
    eos.lin_dRho_dT              = captured.real64(prefix + "_lin_dRho_dT");
    eos.lin_dRho_dS              = captured.real64(prefix + "_lin_dRho_dS");
    eos.lin_dRho_dp              = captured.real64(prefix + "_lin_dRho_dp");
    eos.Wright_three             = captured.real64(prefix + "_Wright_three");
    return eos;
}

} // namespace test_mom
