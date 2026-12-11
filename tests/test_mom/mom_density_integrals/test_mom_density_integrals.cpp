// Unit tests for the MOM::density integral kernels: int_density_dz_generic_pcm,
// int_spec_vol_dp_generic_pcm, generic_plm_update_dpa, generic_plm_update_intx_dpa,
// generic_plm_update_inty_dpa, int_density_dz_generic_ppm, int_spec_vol_dp_generic_plm,
// diagnose_mass_weight_Z and diagnose_mass_weight_p.
//
// Each test loads a captured Fortran (input, expected-output) pair from
// <data-dir>/<name>.{bin,meta}, runs the C++ kernel over equivalent AMReX
// containers, and compares the result against the captured "after" arrays.

// SKILLS: 0.3.3

#include <gtest/gtest.h>

#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>

#include "amrex_assertions.hpp"
#include "captured_io.hpp"
#include "data_dir.hpp"
#include "eos_bindings.hpp"
#include "optional_bindings.hpp"
#include "mom_density_integrals.hpp"

using test_mom::expect_arrays_equal;
using test_mom::to_host_fab;
using test_mom::bind_optional_input;
using test_mom::bind_optional_inout;
using test_mom::bind_recorded_input;
using test_mom::read_eos;

// -------------------------------------------------------------------------
// int_density_dz_generic_pcm
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/core/MOM_density_integrals.F90:1415-1449 (int_density_dz_generic_pcm capture block).
TEST(IntDensityDzGenericPcm, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "int_density_dz_generic_pcm");

    const auto   bxH0      = captured.box("_bxH0");
    const auto   bxQ0      = captured.box("_bxQ0");
    const auto   bxHface   = captured.box("_bxHface");
    // Potential temperature referenced to the surface [C ~> degC]
    const auto   T         = captured.fab_device("_T");
    // Salinity [S ~> ppt]
    const auto   S         = captured.fab_device("_S");
    // Height of interfaces [Z ~> m]
    const auto   e         = captured.fab_device("_e");
    // A mean density that is subtracted out to reduce the magnitude of each of
    // the integrals [R ~> kg m-3]
    const double rho_ref   = captured.real64("_rho_ref");
    // A density that is used to calculate the pressure (as p~=-z*rho_0*G_e)
    // used in the equation of state [R ~> kg m-3]
    const double rho_0     = captured.real64("_rho_0");
    // The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
    const double G_e       = captured.real64("_G_e");
    // Equation of state structure
    const EOS_C  EOS       = read_eos(captured, "_EOS");

    // The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
    auto         dpa       = captured.fab_device("_dpa_before");
    const auto   dpa_after = captured.fab_host("_dpa_after");
    // The integral through the thickness of the layer of the pressure anomaly
    // relative to the anomaly at the top of the layer [R L2 Z T-2 ~> Pa m]
    auto intz_dpa = bind_optional_inout(captured, "_intz_dpa");
    // The integral in x of the difference between the pressure anomaly at the top
    // and bottom of the layer divided by the x grid spacing [R L2 T-2 ~> Pa]
    auto intx_dpa = bind_optional_inout(captured, "_intx_dpa");
    // The integral in y of the difference between the pressure anomaly at the top
    // and bottom of the layer divided by the y grid spacing [R L2 T-2 ~> Pa]
    auto inty_dpa = bind_optional_inout(captured, "_inty_dpa");

    // The depth of the bathymetry [Z ~> m]
    const auto bathyT = bind_optional_input(captured, "_bathyT");
    // The sea surface height [Z ~> m]
    const auto SSH    = bind_optional_input(captured, "_SSH");
    // A miniscule thickness change [Z ~> m]
    const double dz_neglect            = captured.real64("_dz_neglect");
    const int    MassWghtInterp        = captured.integer("_MassWghtInterp");
    // If true, use the inaccurate form of the density anomalies
    const bool   use_inaccurate_form   = captured.logical("_use_inaccurate_form");
    // The height at which the pressure is 0 [Z ~> m]
    const auto Z_0p   = bind_optional_input(captured, "_Z_0p");
    // If true, does not do mass weighting of T/S unless one side is vanished
    const bool   MassWghtInterpVanOnly = captured.logical("_MassWghtInterpVanOnly");
    // Nonvanished height [Z ~> m]
    const double h_nv                  = captured.real64("_h_nv");

    MOM::int_density_dz_generic_pcm(bxH0, bxQ0, bxHface,
                                    T.const_array(), S.const_array(), e.const_array(),
                                    rho_ref, rho_0, G_e, EOS,
                                    dpa.array(), intz_dpa.arr, intx_dpa.arr, inty_dpa.arr,
                                    bathyT.arr, SSH.arr, dz_neglect, MassWghtInterp,
                                    use_inaccurate_form, Z_0p.arr, MassWghtInterpVanOnly, h_nv);
    amrex::Gpu::synchronize();

    expect_arrays_equal(dpa_after, to_host_fab(dpa), "dpa");
    if (intz_dpa.allocated) {
        expect_arrays_equal(intz_dpa.after_fab, to_host_fab(intz_dpa.before_fab), "intz_dpa");
    }
    if (intx_dpa.allocated) {
        expect_arrays_equal(intx_dpa.after_fab, to_host_fab(intx_dpa.before_fab), "intx_dpa");
    }
    if (inty_dpa.allocated) {
        expect_arrays_equal(inty_dpa.after_fab, to_host_fab(inty_dpa.before_fab), "inty_dpa");
    }
}

// -------------------------------------------------------------------------
// int_spec_vol_dp_generic_pcm
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/core/MOM_density_integrals.F90:4208-4237 (int_spec_vol_dp_generic_pcm capture block).
TEST(IntSpecVolDpGenericPcm, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "int_spec_vol_dp_generic_pcm");

    const auto   bxH0      = captured.box("_bxH0");
    const auto   bxQ0      = captured.box("_bxQ0");
    const auto   bxHdza    = captured.box("_bxHdza");
    // Potential temperature referenced to the surface [C ~> degC]
    const auto   T         = captured.fab_device("_T");
    // Salinity [S ~> ppt]
    const auto   S         = captured.fab_device("_S");
    // Pressure at the interfaces [R L2 T-2 ~> Pa]
    const auto   p         = captured.fab_device("_p");
    // A mean specific volume that is subtracted out to reduce the magnitude of
    // each of the integrals [R-1 ~> m3 kg-1]
    const double alpha_ref = captured.real64("_alpha_ref");
    // Equation of state structure
    const EOS_C  EOS       = read_eos(captured, "_EOS");

    // The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
    auto         dza       = captured.fab_device("_dza_before");
    const auto   dza_after = captured.fab_host("_dza_after");
    // The integral in pressure through the layer of the geopotential anomaly
    // relative to the anomaly at the bottom of the layer [R L4 T-4 ~> Pa m2 s-2]
    auto intp_dza = bind_optional_inout(captured, "_intp_dza");
    // The integral in x of the difference between the geopotential anomaly at the
    // top and bottom of the layer divided by the x grid spacing [L2 T-2 ~> m2 s-2]
    auto intx_dza = bind_optional_inout(captured, "_intx_dza");
    // The integral in y of the difference between the geopotential anomaly at the
    // top and bottom of the layer divided by the y grid spacing [L2 T-2 ~> m2 s-2]
    auto inty_dza = bind_optional_inout(captured, "_inty_dza");

    // The pressure at the bathymetry [R L2 T-2 ~> Pa]
    const auto bathyP = bind_optional_input(captured, "_bathyP");
    // The pressure at the ocean surface [R L2 T-2 ~> Pa]
    const auto P_surf = bind_optional_input(captured, "_P_surf");
    // A miniscule pressure change with the same units as p [R L2 T-2 ~> Pa]
    const double dP_neglect            = captured.real64("_dP_neglect");
    const int    MassWghtInterp        = captured.integer("_MassWghtInterp");
    // If true, does not do mass weighting of T/S unless one side is vanished
    const bool   MassWghtInterpVanOnly = captured.logical("_MassWghtInterpVanOnly");
    // Nonvanished pressure [R L2 T-2 ~> Pa]
    const double p_nv                  = captured.real64("_p_nv");

    MOM::int_spec_vol_dp_generic_pcm(bxH0, bxQ0, bxHdza,
                                     T.const_array(), S.const_array(), p.const_array(), alpha_ref, EOS,
                                     dza.array(), intp_dza.arr, intx_dza.arr, inty_dza.arr,
                                     bathyP.arr, P_surf.arr, dP_neglect, MassWghtInterp,
                                     MassWghtInterpVanOnly, p_nv);
    amrex::Gpu::synchronize();

    expect_arrays_equal(dza_after, to_host_fab(dza), "dza");
    if (intp_dza.allocated) {
        expect_arrays_equal(intp_dza.after_fab, to_host_fab(intp_dza.before_fab), "intp_dza");
    }
    if (intx_dza.allocated) {
        expect_arrays_equal(intx_dza.after_fab, to_host_fab(intx_dza.before_fab), "intx_dza");
    }
    if (inty_dza.allocated) {
        expect_arrays_equal(inty_dza.after_fab, to_host_fab(inty_dza.before_fab), "inty_dza");
    }
}

// -------------------------------------------------------------------------
// generic_plm_update_dpa
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/core/MOM_density_integrals.F90:2022-2056 (generic_plm_update_dpa capture block).
TEST(GenericPlmUpdateDpa, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "generic_plm_update_dpa");

    const auto   bxHface   = captured.box("_bxHface");
    // Potential temperature at the top of the layer [C ~> degC]
    const auto   T_t       = captured.fab_device("_T_t");
    // Potential temperature at the bottom of the layer [C ~> degC]
    const auto   T_b       = captured.fab_device("_T_b");
    // Salinity at the top of the layer [S ~> ppt]
    const auto   S_t       = captured.fab_device("_S_t");
    // Salinity at the bottom of the layer [S ~> ppt]
    const auto   S_b       = captured.fab_device("_S_b");
    // Height of interfaces between layers [Z ~> m]
    const auto   e         = captured.fab_device("_e");
    // The height at which the pressure is 0 [Z ~> m]
    const auto   z0pres    = bind_optional_input(captured, "_z0pres");

    // The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
    auto         dpa       = captured.fab_device("_dpa_before");
    const auto   dpa_after = captured.fab_host("_dpa_after");
    // The integral through the thickness of the layer of the pressure anomaly
    // relative to the anomaly at the top of the layer [R L2 Z T-2 ~> Pa m]
    auto intz_dpa = bind_optional_inout(captured, "_intz_dpa");

    // The gravitational acceleration times a mean density used to convert
    // heights to pressures [R L2 Z-1 T-2 ~> kg m-2 s-2]
    const double GxRho           = captured.real64("_GxRho");
    // The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
    const double G_e             = captured.real64("_G_e");
    // If true, subtract rho_ref inside the EOS call
    const bool   use_rho_ref     = captured.logical("_use_rho_ref");
    // If true, use the Stanley parameterization of the SGS T variance
    const bool   use_stanley_eos = captured.logical("_use_stanley_eos");
    // A mean density subtracted out to reduce the magnitude of the integrals [R ~> kg m-3]
    const double rho_ref         = captured.real64("_rho_ref");
    // Equation of state structure
    const EOS_C  EOS             = read_eos(captured, "_EOS");

    MOM::generic_plm_update_dpa(bxHface,
                                T_t.const_array(), T_b.const_array(), S_t.const_array(), S_b.const_array(),
                                e.const_array(), z0pres.arr,
                                dpa.array(), intz_dpa.arr,
                                GxRho, G_e, use_rho_ref, use_stanley_eos, rho_ref, EOS);
    amrex::Gpu::synchronize();

    expect_arrays_equal(dpa_after, to_host_fab(dpa), "dpa");
    if (intz_dpa.allocated) {
        expect_arrays_equal(intz_dpa.after_fab, to_host_fab(intz_dpa.before_fab), "intz_dpa");
    }
}

// -------------------------------------------------------------------------
// generic_plm_update_intx_dpa
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/core/MOM_density_integrals.F90:2419-2461 (generic_plm_update_intx_dpa capture block).
TEST(GenericPlmUpdateIntxDpa, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "generic_plm_update_intx_dpa");

    const auto   bxU0      = captured.box("_bxU0");
    // Potential temperature at the top of the layer [C ~> degC]
    const auto   T_t       = captured.fab_device("_T_t");
    // Potential temperature at the bottom of the layer [C ~> degC]
    const auto   T_b       = captured.fab_device("_T_b");
    // Salinity at the top of the layer [S ~> ppt]
    const auto   S_t       = captured.fab_device("_S_t");
    // Salinity at the bottom of the layer [S ~> ppt]
    const auto   S_b       = captured.fab_device("_S_b");
    // Height of interfaces between layers [Z ~> m]
    const auto   e         = captured.fab_device("_e");
    // The depth of the bathymetry [Z ~> m]
    const auto   bathyT    = bind_optional_input(captured, "_bathyT");
    // The height at which the pressure is 0 [Z ~> m]
    const auto   z0pres    = bind_optional_input(captured, "_z0pres");
    // The change in the pressure anomaly across the layer at the tracer points [R L2 T-2 ~> Pa]
    const auto   dpa       = captured.fab_device("_dpa");

    // The integral in x of the difference between the pressure anomaly at the top
    // and bottom of the layer divided by the x grid spacing [R L2 T-2 ~> Pa]
    auto         intx_dpa       = captured.fab_device("_intx_dpa_before");
    const auto   intx_dpa_after = captured.fab_host("_intx_dpa_after");

    // The gravitational acceleration times a mean density used to convert
    // heights to pressures [R L2 Z-1 T-2 ~> kg m-2 s-2]
    const double GxRho                  = captured.real64("_GxRho");
    // The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
    const double G_e                    = captured.real64("_G_e");
    // A negligible height difference used to avoid division by zero [Z ~> m]
    const double dz_subroundoff         = captured.real64("_dz_subroundoff");
    // 1 to enable bottom mass weighting of the T and S edge values, 0 otherwise [nondim]
    const double massWeightToggle       = captured.real64("_massWeightToggle");
    // 1 to enable top mass weighting of the T and S edge values, 0 otherwise [nondim]
    const double TopWeightToggle        = captured.real64("_TopWeightToggle");
    // 0 to restrict mass weighting to vanished layers only, 1 otherwise [nondim]
    const double massWeightNVonlyToggle = captured.real64("_massWeightNVonlyToggle");
    // The layer thickness above which a layer is considered nonvanished [Z ~> m]
    const double h_nonvanished          = captured.real64("_h_nonvanished");
    // If true, subtract rho_ref inside the EOS call
    const bool   use_rho_ref            = captured.logical("_use_rho_ref");
    // If true, use the Stanley parameterization of the SGS T variance
    const bool   use_stanley_eos        = captured.logical("_use_stanley_eos");
    // A mean density subtracted out to reduce the magnitude of the integrals [R ~> kg m-3]
    const double rho_ref                = captured.real64("_rho_ref");
    // Equation of state structure
    const EOS_C  EOS                    = read_eos(captured, "_EOS");

    MOM::generic_plm_update_intx_dpa(bxU0,
                                     T_t.const_array(), T_b.const_array(), S_t.const_array(), S_b.const_array(),
                                     e.const_array(), bathyT.arr, z0pres.arr, dpa.const_array(), intx_dpa.array(),
                                     GxRho, G_e, dz_subroundoff, massWeightToggle, TopWeightToggle,
                                     massWeightNVonlyToggle, h_nonvanished, use_rho_ref, use_stanley_eos, rho_ref, EOS);
    amrex::Gpu::synchronize();

    expect_arrays_equal(intx_dpa_after, to_host_fab(intx_dpa), "intx_dpa");
}

// -------------------------------------------------------------------------
// generic_plm_update_inty_dpa
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/core/MOM_density_integrals.F90:2829-2871 (generic_plm_update_inty_dpa capture block).
TEST(GenericPlmUpdateIntyDpa, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "generic_plm_update_inty_dpa");

    const auto   bxV0      = captured.box("_bxV0");
    // Potential temperature at the top of the layer [C ~> degC]
    const auto   T_t       = captured.fab_device("_T_t");
    // Potential temperature at the bottom of the layer [C ~> degC]
    const auto   T_b       = captured.fab_device("_T_b");
    // Salinity at the top of the layer [S ~> ppt]
    const auto   S_t       = captured.fab_device("_S_t");
    // Salinity at the bottom of the layer [S ~> ppt]
    const auto   S_b       = captured.fab_device("_S_b");
    // Height of interfaces between layers [Z ~> m]
    const auto   e         = captured.fab_device("_e");
    // The depth of the bathymetry [Z ~> m]
    const auto   bathyT    = bind_optional_input(captured, "_bathyT");
    // The height at which the pressure is 0 [Z ~> m]
    const auto   z0pres    = bind_optional_input(captured, "_z0pres");
    // The change in the pressure anomaly across the layer at the tracer points [R L2 T-2 ~> Pa]
    const auto   dpa       = captured.fab_device("_dpa");

    // The integral in y of the difference between the pressure anomaly at the top
    // and bottom of the layer divided by the y grid spacing [R L2 T-2 ~> Pa]
    auto         inty_dpa       = captured.fab_device("_inty_dpa_before");
    const auto   inty_dpa_after = captured.fab_host("_inty_dpa_after");

    // The gravitational acceleration times a mean density used to convert
    // heights to pressures [R L2 Z-1 T-2 ~> kg m-2 s-2]
    const double GxRho                  = captured.real64("_GxRho");
    // The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
    const double G_e                    = captured.real64("_G_e");
    // A negligible height difference used to avoid division by zero [Z ~> m]
    const double dz_subroundoff         = captured.real64("_dz_subroundoff");
    // 1 to enable bottom mass weighting of the T and S edge values, 0 otherwise [nondim]
    const double massWeightToggle       = captured.real64("_massWeightToggle");
    // 1 to enable top mass weighting of the T and S edge values, 0 otherwise [nondim]
    const double TopWeightToggle        = captured.real64("_TopWeightToggle");
    // 0 to restrict mass weighting to vanished layers only, 1 otherwise [nondim]
    const double massWeightNVonlyToggle = captured.real64("_massWeightNVonlyToggle");
    // The layer thickness above which a layer is considered nonvanished [Z ~> m]
    const double h_nonvanished          = captured.real64("_h_nonvanished");
    // If true, subtract rho_ref inside the EOS call
    const bool   use_rho_ref            = captured.logical("_use_rho_ref");
    // If true, use the Stanley parameterization of the SGS T variance
    const bool   use_stanley_eos        = captured.logical("_use_stanley_eos");
    // A mean density subtracted out to reduce the magnitude of the integrals [R ~> kg m-3]
    const double rho_ref                = captured.real64("_rho_ref");
    // Equation of state structure
    const EOS_C  EOS                    = read_eos(captured, "_EOS");

    MOM::generic_plm_update_inty_dpa(bxV0,
                                     T_t.const_array(), T_b.const_array(), S_t.const_array(), S_b.const_array(),
                                     e.const_array(), bathyT.arr, z0pres.arr, dpa.const_array(), inty_dpa.array(),
                                     GxRho, G_e, dz_subroundoff, massWeightToggle, TopWeightToggle,
                                     massWeightNVonlyToggle, h_nonvanished, use_rho_ref, use_stanley_eos, rho_ref, EOS);
    amrex::Gpu::synchronize();

    expect_arrays_equal(inty_dpa_after, to_host_fab(inty_dpa), "inty_dpa");
}

// -------------------------------------------------------------------------
// int_density_dz_generic_ppm
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/core/MOM_density_integrals.F90:3456-3493 (int_density_dz_generic_ppm capture block).
TEST(IntDensityDzGenericPpm, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "int_density_dz_generic_ppm");

    const auto   bxH0      = captured.box("_bxH0");
    const auto   bxQ0      = captured.box("_bxQ0");
    const auto   bxHface   = captured.box("_bxHface");
    // The potential temperature of the layer [C ~> degC]
    const auto   T         = bind_recorded_input(captured, "_tv_T_before");
    // The salinity of the layer [S ~> ppt]
    const auto   S         = bind_recorded_input(captured, "_tv_S_before");
    // Potential temperature at the cell top [C ~> degC]
    const auto   T_t       = captured.fab_device("_T_t");
    // Potential temperature at the cell bottom [C ~> degC]
    const auto   T_b       = captured.fab_device("_T_b");
    // Salinity at the cell top [S ~> ppt]
    const auto   S_t       = captured.fab_device("_S_t");
    // Salinity at the cell bottom [S ~> ppt]
    const auto   S_b       = captured.fab_device("_S_b");
    // Height of interfaces [Z ~> m]
    const auto   e         = captured.fab_device("_e");
    // A mean density that is subtracted out to reduce the magnitude of each of
    // the integrals [R ~> kg m-3]
    const double rho_ref   = captured.real64("_rho_ref");
    // A density that is used to calculate the pressure (as p~=-z*rho_0*G_e)
    // used in the equation of state [R ~> kg m-3]
    const double rho_0     = captured.real64("_rho_0");
    // The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
    const double G_e       = captured.real64("_G_e");
    // A minuscule thickness change [Z ~> m]
    const double dz_subroundoff  = captured.real64("_dz_subroundoff");
    // The depth of the bathymetry [Z ~> m]
    const auto   bathyT    = bind_optional_input(captured, "_bathyT");
    // Equation of state structure
    const EOS_C  EOS       = read_eos(captured, "_EOS");
    // If true, turn on Stanley SGS T variance parameterization
    const bool   use_stanley_eos = captured.logical("_use_stanley_eos");

    // The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
    auto         dpa       = captured.fab_device("_dpa_before");
    const auto   dpa_after = captured.fab_host("_dpa_after");
    // The integral through the thickness of the layer of the pressure anomaly
    // relative to the anomaly at the top of the layer [R L2 Z T-2 ~> Pa m]
    auto intz_dpa = bind_optional_inout(captured, "_intz_dpa");
    // The integral in x of the difference between the pressure anomaly at the top
    // and bottom of the layer divided by the x grid spacing [R L2 T-2 ~> Pa]
    auto intx_dpa = bind_optional_inout(captured, "_intx_dpa");
    // The integral in y of the difference between the pressure anomaly at the top
    // and bottom of the layer divided by the y grid spacing [R L2 T-2 ~> Pa]
    auto inty_dpa = bind_optional_inout(captured, "_inty_dpa");

    const int    MassWghtInterp        = captured.integer("_MassWghtInterp");
    // The height at which the pressure is 0 [Z ~> m]
    const auto   Z_0p                  = bind_optional_input(captured, "_Z_0p");
    // If true, does not do mass weighting of T/S unless one side is vanished
    const bool   MassWghtInterpVanOnly = captured.logical("_MassWghtInterpVanOnly");
    // Nonvanished height [Z ~> m]
    const double h_nv                  = captured.real64("_h_nv");

    MOM::int_density_dz_generic_ppm(bxH0, bxQ0, bxHface, T.arr, S.arr,
                                    T_t.const_array(), T_b.const_array(), S_t.const_array(), S_b.const_array(),
                                    e.const_array(), rho_ref, rho_0, G_e, dz_subroundoff, bathyT.arr,
                                    EOS, use_stanley_eos,
                                    dpa.array(), intz_dpa.arr, intx_dpa.arr, inty_dpa.arr,
                                    MassWghtInterp, Z_0p.arr, MassWghtInterpVanOnly, h_nv);
    amrex::Gpu::synchronize();

    expect_arrays_equal(dpa_after, to_host_fab(dpa), "dpa");
    if (intz_dpa.allocated) {
        expect_arrays_equal(intz_dpa.after_fab, to_host_fab(intz_dpa.before_fab), "intz_dpa");
    }
    if (intx_dpa.allocated) {
        expect_arrays_equal(intx_dpa.after_fab, to_host_fab(intx_dpa.before_fab), "intx_dpa");
    }
    if (inty_dpa.allocated) {
        expect_arrays_equal(inty_dpa.after_fab, to_host_fab(inty_dpa.before_fab), "inty_dpa");
    }
}

// -------------------------------------------------------------------------
// int_spec_vol_dp_generic_plm
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/core/MOM_density_integrals.F90:4654-4685 (int_spec_vol_dp_generic_plm capture block).
TEST(IntSpecVolDpGenericPlm, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "int_spec_vol_dp_generic_plm");

    const auto   bxH0      = captured.box("_bxH0");
    const auto   bxQ0      = captured.box("_bxQ0");
    const auto   bxHface   = captured.box("_bxHface");
    // Potential temperature at the top of the layer [C ~> degC]
    const auto   T_t       = captured.fab_device("_T_t");
    // Potential temperature at the bottom of the layer [C ~> degC]
    const auto   T_b       = captured.fab_device("_T_b");
    // Salinity at the top of the layer [S ~> ppt]
    const auto   S_t       = captured.fab_device("_S_t");
    // Salinity at the bottom of the layer [S ~> ppt]
    const auto   S_b       = captured.fab_device("_S_b");
    // Pressure at the interfaces [R L2 T-2 ~> Pa]
    const auto   p         = captured.fab_device("_p");
    // A mean specific volume that is subtracted out to reduce the magnitude of
    // each of the integrals [R-1 ~> m3 kg-1]
    const double alpha_ref  = captured.real64("_alpha_ref");
    // A miniscule pressure change with the same units as p [R L2 T-2 ~> Pa]
    const double dP_neglect = captured.real64("_dP_neglect");
    // The pressure at the bathymetry [R L2 T-2 ~> Pa]
    const auto   bathyP     = bind_optional_input(captured, "_bathyP");
    // Equation of state structure
    const EOS_C  EOS        = read_eos(captured, "_EOS");

    // The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
    auto         dza       = captured.fab_device("_dza_before");
    const auto   dza_after = captured.fab_host("_dza_after");
    // The integral in pressure through the layer of the geopotential anomaly
    // relative to the anomaly at the bottom of the layer [R L4 T-4 ~> Pa m2 s-2]
    auto intp_dza = bind_optional_inout(captured, "_intp_dza");
    // The integral in x of the difference between the geopotential anomaly at the
    // top and bottom of the layer divided by the x grid spacing [L2 T-2 ~> m2 s-2]
    auto intx_dza = bind_optional_inout(captured, "_intx_dza");
    // The integral in y of the difference between the geopotential anomaly at the
    // top and bottom of the layer divided by the y grid spacing [L2 T-2 ~> m2 s-2]
    auto inty_dza = bind_optional_inout(captured, "_inty_dza");

    // The pressure at the ocean surface [R L2 T-2 ~> Pa]
    const auto   P_surf                = bind_optional_input(captured, "_P_surf");
    const int    MassWghtInterp        = captured.integer("_MassWghtInterp");
    // If true, does not do mass weighting of T/S unless one side is vanished
    const bool   MassWghtInterpVanOnly = captured.logical("_MassWghtInterpVanOnly");
    // Nonvanished pressure [R L2 T-2 ~> Pa]
    const double p_nv                  = captured.real64("_p_nv");

    MOM::int_spec_vol_dp_generic_plm(bxH0, bxQ0, bxHface,
                                     T_t.const_array(), T_b.const_array(), S_t.const_array(), S_b.const_array(),
                                     p.const_array(), alpha_ref, dP_neglect, bathyP.arr, EOS,
                                     dza.array(), intp_dza.arr, intx_dza.arr, inty_dza.arr,
                                     P_surf.arr, MassWghtInterp, MassWghtInterpVanOnly, p_nv);
    amrex::Gpu::synchronize();

    expect_arrays_equal(dza_after, to_host_fab(dza), "dza");
    if (intp_dza.allocated) {
        expect_arrays_equal(intp_dza.after_fab, to_host_fab(intp_dza.before_fab), "intp_dza");
    }
    if (intx_dza.allocated) {
        expect_arrays_equal(intx_dza.after_fab, to_host_fab(intx_dza.before_fab), "intx_dza");
    }
    if (inty_dza.allocated) {
        expect_arrays_equal(inty_dza.after_fab, to_host_fab(inty_dza.before_fab), "inty_dza");
    }
}

// -------------------------------------------------------------------------
// diagnose_mass_weight_Z
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/core/MOM_density_integrals.F90:4873-4893 (diagnose_mass_weight_Z capture block).
TEST(DiagnoseMassWeightZ, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "diagnose_mass_weight_z");

    const auto   bxH0   = captured.box("_bxH0");
    const auto   bxU0   = captured.box("_bxU0");
    const auto   bxV0   = captured.box("_bxV0");
    // Height of interfaces [Z ~> m]
    const auto   e      = captured.fab_device("_e");
    // The depth of the bathymetry [Z ~> m]
    const auto   bathyT = bind_optional_input(captured, "_bathyT");
    // The sea surface height [Z ~> m]
    const auto   SSH    = bind_optional_input(captured, "_SSH");
    // A miniscule thickness change [Z ~> m]
    const double dz_neglect     = captured.real64("_dz_neglect");
    const int    MassWghtInterp = captured.integer("_MassWghtInterp");

    // The fractional mass weighting at a u-point [nondim]
    auto         MassWt_u       = captured.fab_device("_MassWt_u_before");
    const auto   MassWt_u_after = captured.fab_host("_MassWt_u_after");
    // The fractional mass weighting at a v-point [nondim]
    auto         MassWt_v       = captured.fab_device("_MassWt_v_before");
    const auto   MassWt_v_after = captured.fab_host("_MassWt_v_after");

    // If true, does not do mass weighting of T/S unless one side is vanished
    const bool   MassWghtInterpVanOnly = captured.logical("_MassWghtInterpVanOnly");
    // Nonvanished height [Z ~> m]
    const double h_nv                  = captured.real64("_h_nv");

    MOM::diagnose_mass_weight_Z(bxH0, bxU0, bxV0, e.const_array(), bathyT.arr, SSH.arr, dz_neglect, MassWghtInterp,
                                MassWt_u.array(), MassWt_v.array(), MassWghtInterpVanOnly, h_nv);
    amrex::Gpu::synchronize();

    expect_arrays_equal(MassWt_u_after, to_host_fab(MassWt_u), "MassWt_u");
    expect_arrays_equal(MassWt_v_after, to_host_fab(MassWt_v), "MassWt_v");
}

// -------------------------------------------------------------------------
// diagnose_mass_weight_p
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/core/MOM_density_integrals.F90:5084-5104 (diagnose_mass_weight_p capture block).
TEST(DiagnoseMassWeightP, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "diagnose_mass_weight_p");

    const auto   bxH0   = captured.box("_bxH0");
    const auto   bxU0   = captured.box("_bxU0");
    const auto   bxV0   = captured.box("_bxV0");
    // Pressure at the interfaces [R L2 T-2 ~> Pa]
    const auto   p      = captured.fab_device("_p");
    // The pressure at the bathymetry [R L2 T-2 ~> Pa]
    const auto   bathyP = bind_optional_input(captured, "_bathyP");
    // The pressure at the ocean surface [R L2 T-2 ~> Pa]
    const auto   P_surf = bind_optional_input(captured, "_P_surf");
    // A miniscule pressure change [R L2 T-2 ~> Pa]
    const double dP_neglect     = captured.real64("_dP_neglect");
    const int    MassWghtInterp = captured.integer("_MassWghtInterp");

    // The fractional mass weighting at a u-point [nondim]
    auto         MassWt_u       = captured.fab_device("_MassWt_u_before");
    const auto   MassWt_u_after = captured.fab_host("_MassWt_u_after");
    // The fractional mass weighting at a v-point [nondim]
    auto         MassWt_v       = captured.fab_device("_MassWt_v_before");
    const auto   MassWt_v_after = captured.fab_host("_MassWt_v_after");

    // If true, does not do mass weighting of T/S unless one side is vanished
    const bool   MassWghtInterpVanOnly = captured.logical("_MassWghtInterpVanOnly");
    // Nonvanished pressure [R L2 T-2 ~> Pa]
    const double p_nv                  = captured.real64("_p_nv");

    MOM::diagnose_mass_weight_p(bxH0, bxU0, bxV0, p.const_array(), bathyP.arr, P_surf.arr, dP_neglect, MassWghtInterp,
                                MassWt_u.array(), MassWt_v.array(), MassWghtInterpVanOnly, p_nv);
    amrex::Gpu::synchronize();

    expect_arrays_equal(MassWt_u_after, to_host_fab(MassWt_u), "MassWt_u");
    expect_arrays_equal(MassWt_v_after, to_host_fab(MassWt_v), "MassWt_v");
}
