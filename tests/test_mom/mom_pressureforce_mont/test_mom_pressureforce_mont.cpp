// Unit tests for MOM::Set_pbce_Bouss, MOM::Set_pbce_nonBouss, MOM::PressureForce_Mont_Bouss
// and MOM::PressureForce_Mont_nonBouss.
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
#include "record_bindings.hpp"
#include "mom_pressureforce_mont.hpp"

using test_mom::expect_arrays_equal;
using test_mom::to_host_fab;
using test_mom::bind_optional_input;
using test_mom::read_pressureforce_tv;
using test_mom::read_pf_vgrid;
using test_mom::read_pf_mont_opts;
using test_mom::bind_optional_inout;

// -------------------------------------------------------------------------
// Set_pbce_Bouss
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/core/MOM_PressureForce_Montgomery.F90:1787-1808 (Set_pbce_Bouss capture block).
TEST(SetPbceBouss, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "set_pbce_bouss");

    const auto   bxH0      = captured.box("_bxH0");
    const auto   bxHface   = captured.box("_bxHface");
    // Interface height [Z ~> m]
    const auto   e         = captured.fab_device("_e");
    // Thermodynamic variables
    const auto   tv        = read_pressureforce_tv(captured, "_tv");
    // Spatially varying time mean sea level [Z ~> m]
    const auto   meanSL    = captured.fab_device("_meanSL");
    // The vertical grid constants
    const auto   vgrid     = read_pf_vgrid(captured, "_vgrid");
    // The "Boussinesq" ocean density [R ~> kg m-3]
    const double Rho0      = captured.real64("_Rho0");
    // Ratio between gravity applied to top interface and the gravitational
    // acceleration of the planet [nondim]
    const double GFS_scale = captured.real64("_GFS_scale");

    // The baroclinic pressure anomaly in each layer due to free surface height
    // anomalies [L2 T-2 H-1 ~> m s-2]
    auto         pbce       = captured.fab_device("_pbce_before");
    const auto   pbce_after = captured.fab_host("_pbce_after");
    // The layer densities (maybe compressibility compensated), times g/rho_0
    // [L2 Z-1 T-2 ~> m s-2]
    const auto   rho_star   = bind_optional_input(captured, "_rho_star");

    MOM::Set_pbce_Bouss(bxH0, bxHface, e.const_array(), tv.T.arr, tv.S.arr, tv.EOS,
                        meanSL.const_array(), vgrid.g_prime.arr, vgrid.g_Earth, vgrid.Rho0,
                        vgrid.H_to_Z, vgrid.dZ_subroundoff, Rho0, GFS_scale,
                        pbce.array(), rho_star.arr);
    amrex::Gpu::synchronize();

    expect_arrays_equal(pbce_after, to_host_fab(pbce), "pbce");
}

// -------------------------------------------------------------------------
// Set_pbce_nonBouss
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/core/MOM_PressureForce_Montgomery.F90:2013-2031 (Set_pbce_nonBouss capture block).
TEST(SetPbceNonBouss, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "set_pbce_nonbouss");

    const auto   bxH0      = captured.box("_bxH0");
    const auto   bxHface   = captured.box("_bxHface");
    // Interface pressures [R L2 T-2 ~> Pa]
    const auto   p         = captured.fab_device("_p");
    // Thermodynamic variables
    const auto   tv        = read_pressureforce_tv(captured, "_tv");
    // The vertical grid constants
    const auto   vgrid     = read_pf_vgrid(captured, "_vgrid");
    // Ratio between gravity applied to top interface and the gravitational
    // acceleration of the planet [nondim]
    const double GFS_scale = captured.real64("_GFS_scale");

    // The baroclinic pressure anomaly in each layer due to free surface height
    // anomalies [L2 H-1 T-2 ~> m4 kg-1 s-2]
    auto         pbce       = captured.fab_device("_pbce_before");
    const auto   pbce_after = captured.fab_host("_pbce_after");
    // The layer specific volumes (maybe compressibility compensated) [R-1 ~> m3 kg-1]
    const auto   alpha_star = bind_optional_input(captured, "_alpha_star");

    MOM::Set_pbce_nonBouss(bxH0, bxHface, p.const_array(), tv.T.arr, tv.S.arr, tv.EOS,
                           vgrid.Rlay.arr, vgrid.g_Earth, vgrid.H_to_RZ, vgrid.H_subroundoff,
                           GFS_scale, pbce.array(), alpha_star.arr);
    amrex::Gpu::synchronize();

    expect_arrays_equal(pbce_after, to_host_fab(pbce), "pbce");
}

// -------------------------------------------------------------------------
// PressureForce_Mont_Bouss
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/core/MOM_PressureForce_Montgomery.F90:1397-1437 (PressureForce_Mont_Bouss capture block).
TEST(PressureForceMontBouss, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "pressureforce_mont_bouss");
    // Thermodynamic variables
    const auto tv = read_pressureforce_tv(captured, "_tv");
    // The vertical grid constants
    const auto vgrid = read_pf_vgrid(captured, "_vgrid");
    // Montgomery potential PGF options
    const auto CS = read_pf_mont_opts(captured, "_CS");
    // The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
    const auto bxH0 = captured.box("_bxH0");
    // The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
    const auto bxU0 = captured.box("_bxU0");
    // The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
    const auto bxV0 = captured.box("_bxV0");
    // h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
    const auto bxHface = captured.box("_bxHface");
    // h-points beside the faces in the mixed and buffer layers, [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
    const auto bxHbuf = captured.box("_bxHbuf");
    // h-points beside the faces in the interior layers, [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
    const auto bxHisop = captured.box("_bxHisop");
    // Layer thickness [H ~> m].
    const auto h = captured.fab_device("_h");
    // Zonal acceleration due to pressure gradients (equal to -dM/dx) [L T-2 ~> m s-2].
    auto PFu = captured.fab_device("_PFu_before");
    const auto PFu_after = captured.fab_host("_PFu_after");
    // Meridional acceleration due to pressure gradients (equal to -dM/dy) [L T-2 ~> m s-2].
    auto PFv = captured.fab_device("_PFv_before");
    const auto PFv_after = captured.fab_host("_PFv_after");
    // Ocean bottom depth at tracer points, in depth units [Z ~> m].
    const auto bathyT = captured.fab_device("_bathyT");
    // Spatially varying time mean sea level [Z ~> m]
    const auto meanSL = captured.fab_device("_meanSL");
    // 1/dxCu [L-1 ~> m-1].
    const auto IdxCu = captured.fab_device("_IdxCu");
    // 1/dyCv [L-1 ~> m-1].
    const auto IdyCv = captured.fab_device("_IdyCv");
    // Zonal accelerations due to pressure gradients deriving from density gradients within layers [L T-2 ~> m s-2]
    auto PFu_bc_diag = bind_optional_inout(captured, "_PFu_bc_diag");
    // Meridional accelerations due to pressure gradients deriving from density gradients within layers [L T-2 ~> m s-2]
    auto PFv_bc_diag = bind_optional_inout(captured, "_PFv_bc_diag");
    // The pressure at the ice-ocean or atmosphere-ocean [R L2 T-2 ~> Pa]
    const auto p_atm = bind_optional_input(captured, "_p_atm");
    // The bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
    const auto e_sal = bind_optional_input(captured, "_e_sal");
    // Bottom geopotential anomaly due to tidal forces from astronomical sources [Z ~> m].
    const auto e_tide_eq = bind_optional_input(captured, "_e_tide_eq");
    // Bottom geopotential anomaly due to harmonic self-attraction and loading specific to tides, in depth units [Z ~>
    // m].
    const auto e_tide_sal = bind_optional_input(captured, "_e_tide_sal");
    // The baroclinic pressure anomaly in each layer due to free surface height anomalies [L2 T-2 H-1 ~> m s-2]
    auto pbce = bind_optional_inout(captured, "_pbce");
    // Free surface height [H ~> m]
    auto eta = bind_optional_inout(captured, "_eta");

    MOM::PressureForce_Mont_Bouss(bxH0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, h.const_array(), tv.T.arr, tv.S.arr,
                                  tv.P_Ref, tv.EOS, PFu.array(), PFv.array(), bathyT.const_array(),
                                  meanSL.const_array(), IdxCu.const_array(), IdyCv.const_array(), vgrid.g_Earth,
                                  vgrid.Rho0, vgrid.H_to_Z, vgrid.Z_to_H, vgrid.dZ_subroundoff, vgrid.nk_rho_varies,
                                  vgrid.Rlay.arr, vgrid.g_prime.arr, CS, PFu_bc_diag.arr, PFv_bc_diag.arr, p_atm.arr,
                                  e_sal.arr, e_tide_eq.arr, e_tide_sal.arr, pbce.arr, eta.arr);
    amrex::Gpu::synchronize();

    expect_arrays_equal(PFu_after, to_host_fab(PFu), "PFu");
    expect_arrays_equal(PFv_after, to_host_fab(PFv), "PFv");
    if (PFu_bc_diag.allocated) {
        expect_arrays_equal(PFu_bc_diag.after_fab, to_host_fab(PFu_bc_diag.before_fab), "PFu_bc_diag");
    }
    if (PFv_bc_diag.allocated) {
        expect_arrays_equal(PFv_bc_diag.after_fab, to_host_fab(PFv_bc_diag.before_fab), "PFv_bc_diag");
    }
    if (pbce.allocated) {
        expect_arrays_equal(pbce.after_fab, to_host_fab(pbce.before_fab), "pbce");
    }
    if (eta.allocated) {
        expect_arrays_equal(eta.after_fab, to_host_fab(eta.before_fab), "eta");
    }
}

// -------------------------------------------------------------------------
// PressureForce_Mont_nonBouss
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/core/MOM_PressureForce_Montgomery.F90:908-957 (PressureForce_Mont_nonBouss capture block).
TEST(PressureForceMontNonBouss, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "pressureforce_mont_nonbouss");
    // Thermodynamic variables
    const auto tv = read_pressureforce_tv(captured, "_tv");
    // The vertical grid constants
    const auto vgrid = read_pf_vgrid(captured, "_vgrid");
    // Montgomery potential PGF options
    const auto CS = read_pf_mont_opts(captured, "_CS");
    // The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
    const auto bxH0 = captured.box("_bxH0");
    // The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
    const auto bxQ0 = captured.box("_bxQ0");
    // The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
    const auto bxU0 = captured.box("_bxU0");
    // The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
    const auto bxV0 = captured.box("_bxV0");
    // h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
    const auto bxHface = captured.box("_bxHface");
    // h-points beside the faces in the mixed and buffer layers, [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
    const auto bxHbuf = captured.box("_bxHbuf");
    // h-points beside the faces in the interior layers, [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
    const auto bxHisop = captured.box("_bxHisop");
    // h-points with a halo of one point, [is-1:ie+1, js-1:je+1, ks:ke]
    const auto bxHhalo = captured.box("_bxHhalo");
    // Layer thickness, [H ~> kg m-2].
    const auto h = captured.fab_device("_h");
    // Zonal acceleration due to pressure gradients (equal to -dM/dx) [L T-2 ~> m s-2].
    auto PFu = captured.fab_device("_PFu_before");
    const auto PFu_after = captured.fab_host("_PFu_after");
    // Meridional acceleration due to pressure gradients (equal to -dM/dy) [L T-2 ~> m s-2].
    auto PFv = captured.fab_device("_PFv_before");
    const auto PFv_after = captured.fab_host("_PFv_after");
    // Ocean bottom depth at tracer points, in depth units [Z ~> m].
    const auto bathyT = captured.fab_device("_bathyT");
    // Spatially varying time mean sea level [Z ~> m]
    const auto meanSL = captured.fab_device("_meanSL");
    // 1/dxCu [L-1 ~> m-1].
    const auto IdxCu = captured.fab_device("_IdxCu");
    // 1/dyCv [L-1 ~> m-1].
    const auto IdyCv = captured.fab_device("_IdyCv");
    // Zonal accelerations due to pressure gradients deriving from density gradients within layers [L T-2 ~> m s-2]
    auto PFu_bc_diag = bind_optional_inout(captured, "_PFu_bc_diag");
    // Meridional accelerations due to pressure gradients deriving from density gradients within layers [L T-2 ~> m s-2]
    auto PFv_bc_diag = bind_optional_inout(captured, "_PFv_bc_diag");
    // The pressure at the ice-ocean or atmosphere-ocean [R L2 T-2 ~> Pa]
    const auto p_atm = bind_optional_input(captured, "_p_atm");
    // Bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
    auto e_sal = bind_optional_inout(captured, "_e_sal");
    // Bottom geopotential anomaly due to tidal forces from astronomical sources [Z ~> m].
    const auto e_tide_eq = bind_optional_input(captured, "_e_tide_eq");
    // Bottom geopotential anomaly due to harmonic self-attraction and loading specific to tides [Z ~> m].
    const auto e_tide_sal = bind_optional_input(captured, "_e_tide_sal");
    // The baroclinic pressure anomaly in each layer due to free surface height anomalies [L2 T-2 H-1 ~> m4 kg-1 s-2]
    auto pbce = bind_optional_inout(captured, "_pbce");
    // The total column mass used to calculate PFu and PFv [H ~> kg m-2]
    auto eta = bind_optional_inout(captured, "_eta");

    MOM::PressureForce_Mont_nonBouss(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, bxHhalo, h.const_array(),
                                     tv.T.arr, tv.S.arr, tv.P_Ref, tv.EOS, PFu.array(), PFv.array(),
                                     bathyT.const_array(), meanSL.const_array(), IdxCu.const_array(),
                                     IdyCv.const_array(), vgrid.g_Earth, vgrid.H_to_RZ, vgrid.H_subroundoff,
                                     vgrid.nk_rho_varies, vgrid.Rlay.arr, CS, PFu_bc_diag.arr, PFv_bc_diag.arr,
                                     p_atm.arr, e_sal.arr, e_tide_eq.arr, e_tide_sal.arr, pbce.arr, eta.arr);
    amrex::Gpu::synchronize();

    expect_arrays_equal(PFu_after, to_host_fab(PFu), "PFu");
    expect_arrays_equal(PFv_after, to_host_fab(PFv), "PFv");
    if (PFu_bc_diag.allocated) {
        expect_arrays_equal(PFu_bc_diag.after_fab, to_host_fab(PFu_bc_diag.before_fab), "PFu_bc_diag");
    }
    if (PFv_bc_diag.allocated) {
        expect_arrays_equal(PFv_bc_diag.after_fab, to_host_fab(PFv_bc_diag.before_fab), "PFv_bc_diag");
    }
    if (e_sal.allocated) {
        expect_arrays_equal(e_sal.after_fab, to_host_fab(e_sal.before_fab), "e_sal");
    }
    if (pbce.allocated) {
        expect_arrays_equal(pbce.after_fab, to_host_fab(pbce.before_fab), "pbce");
    }
    if (eta.allocated) {
        expect_arrays_equal(eta.after_fab, to_host_fab(eta.before_fab), "eta");
    }
}
