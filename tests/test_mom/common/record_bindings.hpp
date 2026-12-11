// Reconstruction of the derived types the Fortran shims capture with their record_* routines
// (record_PressureForce_tv, record_PF_vgrid_consts_CS, record_tidal_opts_CS, record_PF_FV_opts_CS,
// record_PF_Mont_opts_CS, record_ML_opts_CS, record_BBL_opts_CS, record_set_visc_tv). Arrays in
// these records are written only when they are allocated.

// SKILLS: 0.3.3

#pragma once

#include <array>
#include <string>

#include <AMReX_FArrayBox.H>

#include "captured_io.hpp"
#include "eos_bindings.hpp"
#include "optional_bindings.hpp"
#include "mom_pressureforce_fv.hpp"
#include "mom_pressureforce_mont.hpp"
#include "mom_set_viscosity.hpp"
#include "mom_tidal_forcing.hpp"

namespace test_mom {

/// @brief The thermodynamic variables used by the PressureForce call tree.
struct PressureForceTv {
    OptionalInput T;    ///< Potential temperature [C ~> degC]; may be unallocated
    OptionalInput S;    ///< Salinity [S ~> ppt]; may be unallocated
    double P_Ref = 0.0; ///< The coordinate-density reference pressure [R L2 T-2 ~> Pa]
    EOS_C EOS{};        ///< The equation of state, with form_of_EOS = 0 when there is none
};

/// @brief Reads a thermodynamic variables record written by record_PressureForce_tv, with the
///        array values recorded under the "_before" suffix.
/// @param captured The captured Fortran I/O fixture
/// @param prefix   The start of each captured field name, e.g. "_tv"
/// @return The thermodynamic variables
inline PressureForceTv read_pressureforce_tv(const CapturedFile& captured, const std::string& prefix) {
    PressureForceTv tv;
    tv.T = bind_recorded_input(captured, prefix + "_T_before");
    tv.S = bind_recorded_input(captured, prefix + "_S_before");
    tv.P_Ref = captured.real64(prefix + "_P_Ref");
    if (captured.logical(prefix + "_eqn_of_state_associated")) {
        tv.EOS = read_eos(captured, prefix + "_eqn_of_state");
    }
    return tv;
}

/// @brief The vertical grid constants read by the pressure force kernels.
struct PFVgridConsts {
    double g_Earth = 0.0;         ///< The gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
    double Rho0 = 0.0;            ///< The density used in the Boussinesq approximation or nominal
                                  ///< density used to convert depths into mass units [R ~> kg m-3]
    double H_to_Z = 0.0;          ///< Converts thickness units to depth units [Z H-1 ~> 1 or m3 kg-1]
    double Z_to_H = 0.0;          ///< Converts depth units to thickness units [H Z-1 ~> 1 or kg m-3]
    double H_to_RZ = 0.0;         ///< Converts thickness units to mass per unit area
                                  ///< [R Z H-1 ~> kg m-3 or 1]
    double H_subroundoff = 0.0;   ///< A negligible thickness [H ~> m or kg m-2]
    double dZ_subroundoff = 0.0;  ///< A negligible height [Z ~> m]
    int    nk_rho_varies = 0;     ///< The number of layers at the top where the density does not
                                  ///< track any target density
    bool   semi_Boussinesq = false; ///< If true, use Rho0 to convert layer thicknesses into
                                    ///< certain height changes in non-Boussinesq mode
    OptionalInput Rlay;           ///< The target potential density in each layer [R ~> kg m-3];
                                  ///< may be unallocated
    OptionalInput g_prime;        ///< The reduced gravity at each interface [L2 Z-1 T-2 ~> m s-2];
                                  ///< may be unallocated
};

/// @brief Reads a vertical grid constants record written by record_PF_vgrid_consts_CS, with the
///        array values recorded under the "_before" suffix.
/// @param captured The captured Fortran I/O fixture
/// @param prefix   The start of each captured field name, e.g. "_vgrid"
/// @return The vertical grid constants
inline PFVgridConsts read_pf_vgrid(const CapturedFile& captured, const std::string& prefix) {
    PFVgridConsts v;
    v.g_Earth         = captured.real64(prefix + "_g_Earth");
    v.Rho0            = captured.real64(prefix + "_Rho0");
    v.H_to_Z          = captured.real64(prefix + "_H_to_Z");
    v.Z_to_H          = captured.real64(prefix + "_Z_to_H");
    v.H_to_RZ         = captured.real64(prefix + "_H_to_RZ");
    v.H_subroundoff   = captured.real64(prefix + "_H_subroundoff");
    v.dZ_subroundoff  = captured.real64(prefix + "_dZ_subroundoff");
    v.nk_rho_varies   = captured.integer(prefix + "_nk_rho_varies");
    v.semi_Boussinesq = captured.logical(prefix + "_semi_Boussinesq");
    v.Rlay            = bind_recorded_input_1d(captured, prefix + "_Rlay_a_before");
    v.g_prime         = bind_recorded_input_1d(captured, prefix + "_g_prime_a_before");
    return v;
}

/// @brief The tidal options, constituent parameters and init-time fields read by
///        calc_tidal_forcing_legacy.
struct TidalOpts {
    bool   use_tidal_sal_file = false; ///< If true, read the tidal self-attraction and loading from
                                       ///< input files
    bool   use_tidal_sal_prev = false; ///< If true, use the SAL from the previous iteration of the
                                       ///< tides to facilitate convergence
    double sal_scalar = 0.0;           ///< The constant of proportionality between SAL geopotential
                                       ///< anomaly and total geopotential anomalies [nondim]
    int    nc = 0;                     ///< The number of tidal constituents in use
    std::array<double, MOM::MAX_CONSTITUENTS> freq{};    ///< Constituent frequencies [rad T-1 ~> rad s-1]
    std::array<double, MOM::MAX_CONSTITUENTS> phase0{};  ///< Constituent phases at time 0 [rad]
    std::array<double, MOM::MAX_CONSTITUENTS> amp{};     ///< Constituent amplitudes at time 0 [Z ~> m]
    std::array<double, MOM::MAX_CONSTITUENTS> love_no{}; ///< Constituent Love numbers [nondim]
    std::array<int, MOM::MAX_CONSTITUENTS> tide_struct{}; ///< Encoded spatial structure of each
                                                          ///< constituent
    amrex::FArrayBox tide_fn_fab;      ///< Host copy of the nodal amplitude modulation [nondim]
    amrex::FArrayBox tide_un_fab;      ///< Host copy of the nodal phase modulation [rad]
    bool tide_fn_allocated = false;    ///< True if tide_fn was allocated at capture time
    bool tide_un_allocated = false;    ///< True if tide_un was allocated at capture time
    OptionalInput sin_struct;          ///< Sine based structures of the astronomical forcing [nondim]
    OptionalInput cos_struct;          ///< Cosine based structures of the astronomical forcing [nondim]
    OptionalInput cosphasesal;         ///< Cosine of the phase of the SAL amphidromes [nondim]
    OptionalInput sinphasesal;         ///< Sine of the phase of the SAL amphidromes [nondim]
    OptionalInput ampsal;              ///< Amplitude of the SAL [Z ~> m]
    OptionalInput cosphase_prev;       ///< Cosine of the phase of the previous tidal amphidromes [nondim]
    OptionalInput sinphase_prev;       ///< Sine of the phase of the previous tidal amphidromes [nondim]
    OptionalInput amp_prev;            ///< Amplitude of the previous tidal solution [Z ~> m]

    /// @brief Host pointer to the nodal amplitude modulation, or nullptr when unallocated
    /// @return The pointer
    const double* tide_fn() const { return tide_fn_allocated ? tide_fn_fab.dataPtr() : nullptr; }
    /// @brief Host pointer to the nodal phase modulation, or nullptr when unallocated
    /// @return The pointer
    const double* tide_un() const { return tide_un_allocated ? tide_un_fab.dataPtr() : nullptr; }
};

/// @brief Reads a tidal options record written by record_tidal_opts_CS, with the array values
///        recorded under the "_before" suffix.
/// @param captured The captured Fortran I/O fixture
/// @param prefix   The start of each captured field name, e.g. "_tide_opts"
/// @return The tidal options
inline TidalOpts read_tidal_opts(const CapturedFile& captured, const std::string& prefix) {
    TidalOpts t;
    t.use_tidal_sal_file = captured.logical(prefix + "_use_tidal_sal_file");
    t.use_tidal_sal_prev = captured.logical(prefix + "_use_tidal_sal_prev");
    t.sal_scalar         = captured.real64(prefix + "_sal_scalar");
    t.nc                 = captured.integer(prefix + "_nc");
    for (int c = 0; c < MOM::MAX_CONSTITUENTS; ++c) {
        const std::string n = std::to_string(c + 1);
        t.freq[c]        = captured.real64(prefix + "_freq_" + n);
        t.phase0[c]      = captured.real64(prefix + "_phase0_" + n);
        t.amp[c]         = captured.real64(prefix + "_amp_" + n);
        t.love_no[c]     = captured.real64(prefix + "_love_no_" + n);
        t.tide_struct[c] = captured.integer(prefix + "_struct_" + n);
    }
    t.tide_fn_allocated = captured.has_entry(prefix + "_tide_fn_before");
    if (t.tide_fn_allocated) t.tide_fn_fab = captured.fab_host_1d(prefix + "_tide_fn_before");
    t.tide_un_allocated = captured.has_entry(prefix + "_tide_un_before");
    if (t.tide_un_allocated) t.tide_un_fab = captured.fab_host_1d(prefix + "_tide_un_before");
    t.sin_struct    = bind_recorded_input(captured, prefix + "_sin_struct_before");
    t.cos_struct    = bind_recorded_input(captured, prefix + "_cos_struct_before");
    t.cosphasesal   = bind_recorded_input(captured, prefix + "_cosphasesal_before");
    t.sinphasesal   = bind_recorded_input(captured, prefix + "_sinphasesal_before");
    t.ampsal        = bind_recorded_input(captured, prefix + "_ampsal_before");
    t.cosphase_prev = bind_recorded_input(captured, prefix + "_cosphase_prev_before");
    t.sinphase_prev = bind_recorded_input(captured, prefix + "_sinphase_prev_before");
    t.amp_prev      = bind_recorded_input(captured, prefix + "_amp_prev_before");
    return t;
}

/// @brief Reads finite volume PGF options written by record_PF_FV_opts_CS.
/// @param captured The captured Fortran I/O fixture
/// @param prefix   The start of each captured field name, e.g. "_CS"
/// @return The options, field for field
inline PF_FV_opts_CS_C read_pf_fv_opts(const CapturedFile& captured, const std::string& prefix) {
    PF_FV_opts_CS_C o{};
    o.calculate_SAL               = captured.logical(prefix + "_calculate_SAL");
    o.sal_use_bpa                 = captured.logical(prefix + "_sal_use_bpa");
    o.tides                       = captured.logical(prefix + "_tides");
    o.rho_ref                     = captured.real64(prefix + "_rho_ref");
    o.rho_ref_bug                 = captured.logical(prefix + "_rho_ref_bug");
    o.GFS_scale                   = captured.real64(prefix + "_GFS_scale");
    o.MassWghtInterp              = captured.integer(prefix + "_MassWghtInterp");
    o.correction_intxpa           = captured.logical(prefix + "_correction_intxpa");
    o.reset_intxpa_integral       = captured.logical(prefix + "_reset_intxpa_integral");
    o.MassWghtInterpVanOnly       = captured.logical(prefix + "_MassWghtInterpVanOnly");
    o.reset_intxpa_flattest       = captured.logical(prefix + "_reset_intxpa_flattest");
    o.h_nonvanished               = captured.real64(prefix + "_h_nonvanished");
    o.use_inaccurate_pgf_rho_anom = captured.logical(prefix + "_use_inaccurate_pgf_rho_anom");
    o.reconstruct                 = captured.logical(prefix + "_reconstruct");
    o.Recon_Scheme                = captured.integer(prefix + "_Recon_Scheme");
    o.debug                       = captured.logical(prefix + "_debug");
    o.use_SSH_in_Z0p              = captured.logical(prefix + "_use_SSH_in_Z0p");
    o.use_stanley_pgf             = captured.logical(prefix + "_use_stanley_pgf");
    o.bq_sal_tides                = captured.logical(prefix + "_bq_sal_tides");
    o.tides_answer_date           = captured.integer(prefix + "_tides_answer_date");
    o.nkblock                     = captured.integer(prefix + "_nkblock");
    o.niblock_plm                 = captured.integer(prefix + "_niblock_plm");
    o.njblock_plm                 = captured.integer(prefix + "_njblock_plm");
    o.do_MassWt_diag              = captured.logical(prefix + "_do_MassWt_diag");
    o.do_e_tide_diag              = captured.logical(prefix + "_do_e_tide_diag");
    o.do_e_sal_diag               = captured.logical(prefix + "_do_e_sal_diag");
    o.do_p_stanley_diag           = captured.logical(prefix + "_do_p_stanley_diag");
    o.do_rho_pgf_diag             = captured.logical(prefix + "_do_rho_pgf_diag");
    o.do_rho_stanley_pgf_diag     = captured.logical(prefix + "_do_rho_stanley_pgf_diag");
    return o;
}

/// @brief Reads Montgomery potential PGF options written by record_PF_Mont_opts_CS.
/// @param captured The captured Fortran I/O fixture
/// @param prefix   The start of each captured field name, e.g. "_CS"
/// @return The options, field for field
inline PF_Mont_opts_CS_C read_pf_mont_opts(const CapturedFile& captured, const std::string& prefix) {
    PF_Mont_opts_CS_C o{};
    o.calculate_SAL = captured.logical(prefix + "_calculate_SAL");
    o.tides         = captured.logical(prefix + "_tides");
    o.Rho0          = captured.real64(prefix + "_Rho0");
    o.GFS_scale     = captured.real64(prefix + "_GFS_scale");
    return o;
}

/// @brief Reads set_viscous_ML options written by record_ML_opts_CS.
/// @param captured The captured Fortran I/O fixture
/// @param prefix   The start of each captured field name, e.g. "_CS"
/// @return The options, field for field
inline ML_opts_CS_C read_ml_opts(const CapturedFile& captured, const std::string& prefix) {
    ML_opts_CS_C o{};
    o.dynamic_viscous_ML = captured.logical(prefix + "_dynamic_viscous_ML");
    o.bulk_Ri_ML         = captured.real64(prefix + "_bulk_Ri_ML");
    o.omega              = captured.real64(prefix + "_omega");
    o.ustar_min          = captured.real64(prefix + "_ustar_min");
    o.TKE_decay          = captured.real64(prefix + "_TKE_decay");
    o.omega_frac         = captured.real64(prefix + "_omega_frac");
    return o;
}

/// @brief Reads set_viscous_BBL options written by record_BBL_opts_CS.
/// @param captured The captured Fortran I/O fixture
/// @param prefix   The start of each captured field name, e.g. "_CS"
/// @return The options, field for field
inline BBL_opts_CS_C read_bbl_opts(const CapturedFile& captured, const std::string& prefix) {
    BBL_opts_CS_C o{};
    o.Hbbl                    = captured.real64(prefix + "_Hbbl");
    o.dz_bbl                  = captured.real64(prefix + "_dz_bbl");
    o.cdrag                   = captured.real64(prefix + "_cdrag");
    o.c_Smag                  = captured.real64(prefix + "_c_Smag");
    o.drag_bg_vel             = captured.real64(prefix + "_drag_bg_vel");
    o.BBL_thick_min           = captured.real64(prefix + "_BBL_thick_min");
    o.KV_BBL_min              = captured.real64(prefix + "_KV_BBL_min");
    o.bottomdragmap           = captured.logical(prefix + "_bottomdragmap");
    o.body_force_drag         = captured.logical(prefix + "_body_force_drag");
    o.BBL_use_EOS             = captured.logical(prefix + "_BBL_use_EOS");
    o.linear_drag             = captured.logical(prefix + "_linear_drag");
    o.Channel_drag            = captured.logical(prefix + "_Channel_drag");
    o.Chan_drag_max_vol       = captured.real64(prefix + "_Chan_drag_max_vol");
    o.channel_break_depth     = captured.real64(prefix + "_channel_break_depth");
    o.correct_BBL_bounds      = captured.logical(prefix + "_correct_BBL_bounds");
    o.RiNo_mix                = captured.logical(prefix + "_RiNo_mix");
    o.tideampfac2             = captured.real64(prefix + "_tideampfac2");
    o.concave_trigonometric_L = captured.logical(prefix + "_concave_trigonometric_L");
    o.answer_date             = captured.integer(prefix + "_answer_date");
    o.BBL_use_tidal_bg        = captured.logical(prefix + "_BBL_use_tidal_bg");
    return o;
}

/// @brief The thermodynamic variables used by the set_viscous_BBL and set_viscous_ML call trees.
struct SetViscTv {
    OptionalInput T;       ///< Potential temperature [C ~> degC]; may be unallocated
    OptionalInput S;       ///< Salinity [S ~> ppt]; may be unallocated
    OptionalInput p_surf;  ///< Ocean surface pressure [R L2 T-2 ~> Pa]; may be unallocated
    OptionalInput SpV_avg; ///< The layer averaged in situ specific volume [R-1 ~> m3 kg-1]; may be
                           ///< unallocated
    double P_Ref = 0.0;    ///< The coordinate-density reference pressure [R L2 T-2 ~> Pa]
    EOS_C EOS{};           ///< The equation of state, with form_of_EOS = 0 when there is none
};

/// @brief Reads a thermodynamic variables record written by record_set_visc_tv, with the array
///        values recorded under the "_before" suffix.
/// @param captured The captured Fortran I/O fixture
/// @param prefix   The start of each captured field name, e.g. "_tv"
/// @return The thermodynamic variables
inline SetViscTv read_set_visc_tv(const CapturedFile& captured, const std::string& prefix) {
    SetViscTv tv;
    tv.T       = bind_recorded_input(captured, prefix + "_T_before");
    tv.S       = bind_recorded_input(captured, prefix + "_S_before");
    tv.p_surf  = bind_recorded_input(captured, prefix + "_p_surf_before");
    tv.SpV_avg = bind_recorded_input(captured, prefix + "_SpV_avg_before");
    tv.P_Ref   = captured.real64(prefix + "_P_Ref");
    if (captured.logical(prefix + "_eqn_of_state_associated")) {
        tv.EOS = read_eos(captured, prefix + "_eqn_of_state");
    }
    return tv;
}

} // namespace test_mom
