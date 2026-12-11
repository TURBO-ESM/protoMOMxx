// Unit tests for MOM::int_density_dz_linear and MOM::int_spec_vol_dp_linear.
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
#include "mom_eos_linear.hpp"

using test_mom::expect_arrays_equal;
using test_mom::to_host_fab;
using test_mom::bind_optional_input;
using test_mom::bind_optional_inout;

// -------------------------------------------------------------------------
// int_density_dz_linear
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/equation_of_state/MOM_EOS_linear.F90:692-734 (int_density_dz_linear capture block).
TEST(IntDensityDzLinear, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "int_density_dz_linear");

    const auto   bxH0      = captured.box("_bxH0");
    const auto   bxU0      = captured.box("_bxU0");
    const auto   bxV0      = captured.box("_bxV0");
    const auto   bxHface   = captured.box("_bxHface");
    // Potential temperature relative to the surface [C ~> degC]
    const auto   T         = captured.fab_device("_T");
    // Salinity [S ~> ppt]
    const auto   S         = captured.fab_device("_S");
    // Height of interfaces [Z ~> m]
    const auto   e         = captured.fab_device("_e");
    const double rho_ref   = captured.real64("_rho_ref");
    const double rho_0     = captured.real64("_rho_0");
    const double G_e       = captured.real64("_G_e");
    const double Rho_T0_S0 = captured.real64("_Rho_T0_S0");
    const double dRho_dT   = captured.real64("_dRho_dT");
    const double dRho_dS   = captured.real64("_dRho_dS");
    const double dRho_dp   = captured.real64("_dRho_dp");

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
    const double dz_neglect     = captured.real64("_dz_neglect");
    const int    MassWghtInterp = captured.integer("_MassWghtInterp");
    // The height at which the pressure is 0 [Z ~> m]
    const auto Z_0p   = bind_optional_input(captured, "_Z_0p");

    MOM::int_density_dz_linear(bxH0, bxU0, bxV0, bxHface,
                               T.const_array(), S.const_array(), e.const_array(),
                               rho_ref, rho_0, G_e, Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp,
                               dpa.array(), intz_dpa.arr, intx_dpa.arr, inty_dpa.arr,
                               bathyT.arr, SSH.arr, dz_neglect, MassWghtInterp, Z_0p.arr);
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
// int_spec_vol_dp_linear
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/equation_of_state/MOM_EOS_linear.F90:1089-1119 (int_spec_vol_dp_linear capture block).
TEST(IntSpecVolDpLinear, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "int_spec_vol_dp_linear");

    const auto   bxH0      = captured.box("_bxH0");
    const auto   bxQ0      = captured.box("_bxQ0");
    const auto   bxHdza    = captured.box("_bxHdza");
    // Potential temperature relative to the surface [C ~> degC]
    const auto   T         = captured.fab_device("_T");
    // Salinity [S ~> ppt]
    const auto   S         = captured.fab_device("_S");
    // Pressure at the top and bottom of the layer [R L2 T-2 ~> Pa]
    const auto   p         = captured.fab_device("_p");
    // A mean specific volume that is subtracted out to reduce the magnitude of
    // each of the integrals [R-1 ~> m3 kg-1]
    const double alpha_ref = captured.real64("_alpha_ref");
    // The density at T=0, S=0, p=0 [R ~> kg m-3]
    const double Rho_T0_S0 = captured.real64("_Rho_T0_S0");
    // The derivative of density with temperature [R C-1 ~> kg m-3 degC-1]
    const double dRho_dT   = captured.real64("_dRho_dT");
    // The derivative of density with salinity [R S-1 ~> kg m-3 ppt-1]
    const double dRho_dS   = captured.real64("_dRho_dS");
    // The derivative of density with pressure [T2 L-2 ~> s2 m-2]
    const double dRho_dp   = captured.real64("_dRho_dp");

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

    MOM::int_spec_vol_dp_linear(bxH0, bxQ0, bxHdza,
                                T.const_array(), S.const_array(), p.const_array(), alpha_ref,
                                Rho_T0_S0, dRho_dT, dRho_dS, dRho_dp,
                                dza.array(), intp_dza.arr, intx_dza.arr, inty_dza.arr,
                                bathyP.arr, P_surf.arr, dP_neglect, MassWghtInterp);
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
