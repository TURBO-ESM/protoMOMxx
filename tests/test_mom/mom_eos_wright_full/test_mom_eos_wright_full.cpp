// Unit tests for MOM::int_density_dz_wright_full and MOM::int_spec_vol_dp_wright_full.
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
#include "optional_bindings.hpp"
#include "mom_eos_wright_full.hpp"

using test_mom::expect_arrays_equal;
using test_mom::to_host_fab;
using test_mom::bind_optional_input;
using test_mom::bind_optional_inout;

// -------------------------------------------------------------------------
// int_density_dz_wright_full
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/equation_of_state/MOM_EOS_Wright_full.F90:883-916 (int_density_dz_wright_full capture block).
TEST(IntDensityDzWrightFull, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "int_density_dz_wright_full");

    const auto   bxH0      = captured.box("_bxH0");
    const auto   bxU0      = captured.box("_bxU0");
    const auto   bxV0      = captured.box("_bxV0");
    const auto   bxHface   = captured.box("_bxHface");
    // Potential temperature relative to the surface [C ~> degC]
    const auto   T         = captured.fab_device("_T");
    // Salinity [S ~> PSU]
    const auto   S         = captured.fab_device("_S");
    // Height of interfaces [Z ~> m]
    const auto   e         = captured.fab_device("_e");
    const double rho_ref   = captured.real64("_rho_ref");
    const double rho_0     = captured.real64("_rho_0");
    const double G_e       = captured.real64("_G_e");

    // The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
    auto         dpa       = captured.fab_device("_dpa_before");
    const auto   dpa_after = captured.fab_host("_dpa_after");
    // The integral through the thickness of the layer of the pressure anomaly
    // relative to the anomaly at the top of the layer [R Z L2 T-2 ~> Pa m]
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
    const double dz_neglect     = captured.real64("_dz_neglect");
    const int    MassWghtInterp = captured.integer("_MassWghtInterp");
    // A multiplicative factor by which to scale density from kg m-3 to the
    // desired units [R m3 kg-1 ~> 1]
    const double rho_scale  = captured.real64("_rho_scale");
    // A multiplicative factor to convert pressure into Pa [Pa T2 R-1 L-2 ~> 1]
    const double pres_scale = captured.real64("_pres_scale");
    // A multiplicative factor by which to scale temperature into degC [degC C-1 ~> 1]
    const double temp_scale = captured.real64("_temp_scale");
    // A multiplicative factor to convert pressure into PSU [PSU S-1 ~> 1]
    const double saln_scale = captured.real64("_saln_scale");
    // The height at which the pressure is 0 [Z ~> m]
    const auto Z_0p   = bind_optional_input(captured, "_Z_0p");

    MOM::int_density_dz_wright_full(bxH0, bxU0, bxV0, bxHface,
                                    T.const_array(), S.const_array(), e.const_array(),
                                    rho_ref, rho_0, G_e,
                                    dpa.array(), intz_dpa.arr, intx_dpa.arr, inty_dpa.arr,
                                    bathyT.arr, SSH.arr, dz_neglect, MassWghtInterp,
                                    rho_scale, pres_scale, temp_scale, saln_scale, Z_0p.arr);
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
// int_spec_vol_dp_wright_full
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/equation_of_state/MOM_EOS_Wright_full.F90:1307-1338 (capture block).
TEST(IntSpecVolDpWrightFull, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "int_spec_vol_dp_wright_full");

    const auto   bxH0      = captured.box("_bxH0");
    const auto   bxU0      = captured.box("_bxU0");
    const auto   bxV0      = captured.box("_bxV0");
    const auto   bxHdza    = captured.box("_bxHdza");
    // Potential temperature relative to the surface [C ~> degC]
    const auto   T         = captured.fab_device("_T");
    // Salinity [S ~> PSU]
    const auto   S         = captured.fab_device("_S");
    // Pressure at the top and bottom of the layer [R L2 T-2 ~> Pa]
    const auto   p         = captured.fab_device("_p");
    // A mean specific volume that is subtracted out to reduce the magnitude of
    // each of the integrals [R-1 ~> m3 kg-1]
    const double spv_ref   = captured.real64("_spv_ref");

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
    const double dP_neglect     = captured.real64("_dP_neglect");
    const int    MassWghtInterp = captured.integer("_MassWghtInterp");
    // A multiplicative factor by which to scale specific volume from m3 kg-1 to
    // the desired units [kg m-3 R-1 ~> 1]
    const double SV_scale   = captured.real64("_SV_scale");
    // A multiplicative factor to convert pressure into Pa [Pa T2 R-1 L-2 ~> 1]
    const double pres_scale = captured.real64("_pres_scale");
    // A multiplicative factor by which to scale temperature into degC [degC C-1 ~> 1]
    const double temp_scale = captured.real64("_temp_scale");
    // A multiplicative factor by which to scale salinity into PSU [PSU S-1 ~> 1]
    const double saln_scale = captured.real64("_saln_scale");

    MOM::int_spec_vol_dp_wright_full(bxH0, bxU0, bxV0, bxHdza,
                                     T.const_array(), S.const_array(), p.const_array(), spv_ref,
                                     dza.array(), intp_dza.arr, intx_dza.arr, inty_dza.arr,
                                     bathyP.arr, P_surf.arr, dP_neglect, MassWghtInterp,
                                     SV_scale, pres_scale, temp_scale, saln_scale);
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
