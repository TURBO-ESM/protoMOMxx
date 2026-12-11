// Unit tests for MOM::PressureForce_TR.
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
#include "mom_pressureforce.hpp"

using namespace test_mom;

// -------------------------------------------------------------------------
// PressureForce_TR
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/core/MOM_PressureForce.F90:640-738 (PressureForce_TR capture block).
TEST(PressureForceTr, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "pressureforce_tr");
    // Thermodynamic variables
    const auto tv = read_pressureforce_tv(captured, "_tv");
    // The vertical grid constants of the finite volume form
    const auto FV_vgrid = read_pf_vgrid(captured, "_FV_vgrid");
    // Finite volume PGF options
    const auto FV_opts = read_pf_fv_opts(captured, "_FV_opts");
    // The vertical grid constants of the Montgomery form
    const auto Mont_vgrid = read_pf_vgrid(captured, "_Mont_vgrid");
    // Montgomery potential PGF options
    const auto Mont_opts = read_pf_mont_opts(captured, "_Mont_opts");
    // The tidal options, constituent parameters and init-time fields
    const auto opts = read_tidal_opts(captured, "_tide_opts");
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
    // u-points at every interface, [Isq:Ieq, js:je, ks:ke+1]
    const auto bxUintf = captured.box("_bxUintf");
    // v-points at every interface, [is:ie, Jsq:Jeq, ks:ke+1]
    const auto bxVintf = captured.box("_bxVintf");
    // Layer thicknesses [H ~> m or kg m-2]
    const auto h = captured.fab_device("_h");
    // Zonal pressure force acceleration [L T-2 ~> m s-2]
    auto PFu = captured.fab_device("_PFu_before");
    const auto PFu_after = captured.fab_host("_PFu_after");
    // Meridional pressure force acceleration [L T-2 ~> m s-2]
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
    // 0 for boundary points and 1 for ocean points on the u grid [nondim].
    const auto mask2dCu = captured.fab_device("_mask2dCu");
    // 0 for boundary points and 1 for ocean points on the v grid [nondim].
    const auto mask2dCv = captured.fab_device("_mask2dCv");
    // A reference value for all geometric height fields, such as bathyT [Z ~> m].
    const double Z_ref = captured.real64("_Z_ref");
    // If true, make the Boussinesq approximation.
    const bool Boussinesq = captured.logical("_Boussinesq");
    // If true, use the analytic finite volume form (Adcroft et al., Ocean Mod. 2008) of the PGF.
    const bool Analytic_FV_PGF = captured.logical("_Analytic_FV_PGF");
    // Zonal accelerations due to pressure gradients deriving from density gradients within layers [L T-2 ~> m s-2]
    auto PFu_bc = bind_optional_inout(captured, "_PFu_bc");
    // Meridional accelerations due to pressure gradients deriving from density gradients within layers [L T-2 ~> m s-2]
    auto PFv_bc = bind_optional_inout(captured, "_PFv_bc");
    // The relative time compared with the tidal reference [T ~> s]
    const double now = captured.real64("_now");
    // True if an ALE control structure is in use
    const bool have_ALE = captured.logical("_have_ALE");
    // Zonal acceleration due to self-attraction and loading [L T-2 ~> m s-2]
    auto sal_u = bind_recorded_inout(captured, "_AD_sal_u");
    // Meridional acceleration due to self-attraction and loading [L T-2 ~> m s-2]
    auto sal_v = bind_recorded_inout(captured, "_AD_sal_v");
    // Zonal acceleration due to astronomical tidal forcing [L T-2 ~> m s-2]
    auto tides_u = bind_recorded_inout(captured, "_AD_tides_u");
    // Meridional acceleration due to astronomical tidal forcing [L T-2 ~> m s-2]
    auto tides_v = bind_recorded_inout(captured, "_AD_tides_v");
    // The pressure at the ice-ocean or atmosphere-ocean interface [R L2 T-2 ~> Pa]
    const auto p_atm = bind_optional_input(captured, "_p_atm");
    // The bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
    auto e_sal = bind_optional_inout(captured, "_e_sal");
    // The bottom geopotential anomaly due to tidal forces from astronomical sources [Z ~> m].
    auto e_tidal_eq = bind_optional_inout(captured, "_e_tidal_eq");
    // The bottom geopotential anomaly due to harmonic self-attraction and loading specific to tides [Z ~> m].
    auto e_tidal_sal = bind_optional_inout(captured, "_e_tidal_sal");
    // The summation of self-attraction and loading and tidal forcing [Z ~> m].
    auto e_sal_and_tide = bind_optional_inout(captured, "_e_sal_and_tide");
    // e_sal as the finite volume forms post it, before any later change to it [Z ~> m].
    auto e_sal_diag = bind_optional_inout(captured, "_e_sal_diag");
    // The fractional mass weighting at a u-point [nondim].
    auto MassWt_u = bind_optional_inout(captured, "_MassWt_u");
    // The fractional mass weighting at a v-point [nondim].
    auto MassWt_v = bind_optional_inout(captured, "_MassWt_v");
    // Pressure [R L2 T-2 ~> Pa] estimated with Rho_0
    auto p_stanley = bind_optional_inout(captured, "_p_stanley");
    // Top edge values for linear reconstructions of temperature within each layer [C ~> degC].
    auto T_t = bind_optional_inout(captured, "_T_t");
    // Bottom edge values for linear reconstructions of temperature within each layer [C ~> degC].
    auto T_b = bind_optional_inout(captured, "_T_b");
    // Top edge values for linear reconstructions of salinity within each layer [S ~> ppt].
    auto S_t = bind_optional_inout(captured, "_S_t");
    // Bottom edge values for linear reconstructions of salinity within each layer [S ~> ppt].
    auto S_b = bind_optional_inout(captured, "_S_b");
    // The baroclinic pressure anomaly in each layer due to eta anomalies [L2 T-2 H-1 ~> m s-2 or m4 s-2 kg-1]
    auto pbce = bind_optional_inout(captured, "_pbce");
    // The bottom mass used to calculate PFu and PFv, [H ~> m or kg m-2], with any tidal contributions
    auto eta = bind_optional_inout(captured, "_eta");

    MOM::PressureForce_TR(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, bxHhalo, bxUintf, bxVintf,
                          h.const_array(), tv.T.arr, tv.S.arr, tv.P_Ref, tv.EOS, PFu.array(), PFv.array(),
                          bathyT.const_array(), meanSL.const_array(), IdxCu.const_array(), IdyCv.const_array(),
                          mask2dCu.const_array(), mask2dCv.const_array(), Z_ref, Boussinesq, Analytic_FV_PGF,
                          FV_vgrid.g_Earth, FV_vgrid.Rho0, FV_vgrid.H_to_Z, FV_vgrid.Z_to_H, FV_vgrid.H_to_RZ,
                          FV_vgrid.H_subroundoff, FV_vgrid.dZ_subroundoff, FV_vgrid.nk_rho_varies,
                          FV_vgrid.semi_Boussinesq, FV_vgrid.Rlay.arr, FV_vgrid.g_prime.arr, FV_opts,
                          Mont_vgrid.g_Earth, Mont_vgrid.Rho0, Mont_vgrid.H_to_Z, Mont_vgrid.Z_to_H,
                          Mont_vgrid.H_to_RZ, Mont_vgrid.H_subroundoff, Mont_vgrid.dZ_subroundoff,
                          Mont_vgrid.nk_rho_varies, Mont_vgrid.Rlay.arr, Mont_vgrid.g_prime.arr, Mont_opts,
                          PFu_bc.arr, PFv_bc.arr, opts.use_tidal_sal_file, opts.use_tidal_sal_prev, opts.sal_scalar,
                          opts.nc, opts.freq.data(), opts.phase0.data(), opts.amp.data(), opts.love_no.data(),
                          opts.tide_struct.data(), opts.tide_fn(), opts.tide_un(), opts.sin_struct.arr,
                          opts.cos_struct.arr, opts.cosphasesal.arr, opts.sinphasesal.arr, opts.ampsal.arr,
                          opts.cosphase_prev.arr, opts.sinphase_prev.arr, opts.amp_prev.arr, now, have_ALE, sal_u.arr,
                          sal_v.arr, tides_u.arr, tides_v.arr, p_atm.arr, e_sal.arr, e_tidal_eq.arr, e_tidal_sal.arr,
                          e_sal_and_tide.arr, e_sal_diag.arr, MassWt_u.arr, MassWt_v.arr, p_stanley.arr, T_t.arr,
                          T_b.arr, S_t.arr, S_b.arr, pbce.arr, eta.arr);
    amrex::Gpu::synchronize();

    expect_arrays_equal(PFu_after, to_host_fab(PFu), "PFu");
    expect_arrays_equal(PFv_after, to_host_fab(PFv), "PFv");
    if (PFu_bc.allocated) {
        expect_arrays_equal(PFu_bc.after_fab, to_host_fab(PFu_bc.before_fab), "PFu_bc");
    }
    if (PFv_bc.allocated) {
        expect_arrays_equal(PFv_bc.after_fab, to_host_fab(PFv_bc.before_fab), "PFv_bc");
    }
    if (sal_u.allocated) {
        expect_arrays_equal(sal_u.after_fab, to_host_fab(sal_u.before_fab), "sal_u");
    }
    if (sal_v.allocated) {
        expect_arrays_equal(sal_v.after_fab, to_host_fab(sal_v.before_fab), "sal_v");
    }
    if (tides_u.allocated) {
        expect_arrays_equal(tides_u.after_fab, to_host_fab(tides_u.before_fab), "tides_u");
    }
    if (tides_v.allocated) {
        expect_arrays_equal(tides_v.after_fab, to_host_fab(tides_v.before_fab), "tides_v");
    }
    if (e_sal.allocated) {
        expect_arrays_equal(e_sal.after_fab, to_host_fab(e_sal.before_fab), "e_sal");
    }
    if (e_tidal_eq.allocated) {
        expect_arrays_equal(e_tidal_eq.after_fab, to_host_fab(e_tidal_eq.before_fab), "e_tidal_eq");
    }
    if (e_tidal_sal.allocated) {
        expect_arrays_equal(e_tidal_sal.after_fab, to_host_fab(e_tidal_sal.before_fab), "e_tidal_sal");
    }
    if (e_sal_and_tide.allocated) {
        expect_arrays_equal(e_sal_and_tide.after_fab, to_host_fab(e_sal_and_tide.before_fab), "e_sal_and_tide");
    }
    if (e_sal_diag.allocated) {
        expect_arrays_equal(e_sal_diag.after_fab, to_host_fab(e_sal_diag.before_fab), "e_sal_diag");
    }
    if (MassWt_u.allocated) {
        expect_arrays_equal(MassWt_u.after_fab, to_host_fab(MassWt_u.before_fab), "MassWt_u");
    }
    if (MassWt_v.allocated) {
        expect_arrays_equal(MassWt_v.after_fab, to_host_fab(MassWt_v.before_fab), "MassWt_v");
    }
    if (p_stanley.allocated) {
        expect_arrays_equal(p_stanley.after_fab, to_host_fab(p_stanley.before_fab), "p_stanley");
    }
    if (T_t.allocated) {
        expect_arrays_equal(T_t.after_fab, to_host_fab(T_t.before_fab), "T_t");
    }
    if (T_b.allocated) {
        expect_arrays_equal(T_b.after_fab, to_host_fab(T_b.before_fab), "T_b");
    }
    if (S_t.allocated) {
        expect_arrays_equal(S_t.after_fab, to_host_fab(S_t.before_fab), "S_t");
    }
    if (S_b.allocated) {
        expect_arrays_equal(S_b.after_fab, to_host_fab(S_b.before_fab), "S_b");
    }
    if (pbce.allocated) {
        expect_arrays_equal(pbce.after_fab, to_host_fab(pbce.before_fab), "pbce");
    }
    if (eta.allocated) {
        expect_arrays_equal(eta.after_fab, to_host_fab(eta.before_fab), "eta");
    }
}
