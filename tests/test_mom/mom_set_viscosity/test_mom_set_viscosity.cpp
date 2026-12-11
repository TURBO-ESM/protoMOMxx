// Unit tests for MOM::set_viscous_ML_TR and MOM::set_viscous_BBL_TR.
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
#include "mom_set_viscosity.hpp"

using namespace test_mom;

// -------------------------------------------------------------------------
// set_viscous_ML_TR
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/parameterizations/vertical/MOM_set_viscosity.F90:3301-3336 (set_viscous_ML_TR capture block).
TEST(SetViscousMlTr, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "set_viscous_ml_tr");
    // Thermodynamic variables
    const auto tv = read_set_visc_tv(captured, "_tv");
    // The options and parameters read by the set_viscous_ML call tree
    const auto CS = read_ml_opts(captured, "_CS");
    // The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
    const auto bxH0 = captured.box("_bxH0");
    // The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
    const auto bxQ0 = captured.box("_bxQ0");
    // The zonal velocity [L T-1 ~> m s-1].
    const auto u = captured.fab_device("_u");
    // The meridional velocity [L T-1 ~> m s-1].
    const auto v = captured.fab_device("_v");
    // Layer thicknesses [H ~> m or kg m-2].
    const auto h = captured.fab_device("_h");
    // zonal wind stress [R L Z T-2 ~> Pa]
    const auto taux = bind_recorded_input(captured, "_forces_taux_before");
    // meridional wind stress [R L Z T-2 ~> Pa]
    const auto tauy = bind_recorded_input(captured, "_forces_tauy_before");
    // The wind friction velocity in thickness-based units, calculated using the Boussinesq reference density or the
    // time-evolving surface density in non-Boussinesq mode [H T-1 ~> m s-1 or kg m-2 s-1]
    const auto U_star_2d = captured.fab_device("_U_star_2d");
    // The number of layers in the viscous surface mixed layer at u-points [nondim]
    auto nkml_visc_u = bind_recorded_inout(captured, "_visc_nkml_visc_u");
    // The number of layers in the viscous surface mixed layer at v-points [nondim]
    auto nkml_visc_v = bind_recorded_inout(captured, "_visc_nkml_visc_v");
    // Time increment [T ~> s].
    const double dt = captured.real64("_dt");
    // Land mask at u-points [nondim]
    const auto mask2dCu = captured.fab_device("_mask2dCu");
    // Land mask at v-points [nondim]
    const auto mask2dCv = captured.fab_device("_mask2dCv");
    // The Coriolis parameter at corner points [T-1 ~> s-1]
    const auto CoriolisBu = captured.fab_device("_CoriolisBu");
    // A constant that translates thickness units to the units of mass per unit area [R Z H-1 ~> kg m-3 or 1].
    const double H_to_RZ = captured.real64("_H_to_RZ");
    // A thickness that is so small that it can be added to a thickness of Angstrom or larger without changing it at the
    // bit level [H ~> m or kg m-2].
    const double H_subroundoff = captured.real64("_H_subroundoff");
    // A one-Angstrom thickness in the model thickness units [H ~> m or kg m-2].
    const double Angstrom_H = captured.real64("_Angstrom_H");
    // The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
    const double g_Earth = captured.real64("_g_Earth");
    // A constant that translates thickness units to the units of depth [Z H-1 ~> 1 or m3 kg-1].
    const double H_to_Z = captured.real64("_H_to_Z");
    // The density used in the Boussinesq approximation or nominal density used to convert depths into mass units [R ~>
    // kg m-3].
    const double Rho0 = captured.real64("_Rho0");
    // The number of layers at the top that should be treated as parts of a homogeneous region.
    const int nkml = captured.integer("_nkml");
    // The target coordinate value (potential density) in each layer [R ~> kg m-3]
    const auto Rlay = bind_recorded_input_1d(captured, "_consts_Rlay_before");

    MOM::set_viscous_ML_TR(bxH0, bxQ0, u.const_array(), v.const_array(), h.const_array(), tv.T.arr, tv.S.arr,
                           tv.p_surf.arr, tv.SpV_avg.arr, tv.EOS, taux.arr, tauy.arr, U_star_2d.const_array(),
                           nkml_visc_u.arr, nkml_visc_v.arr, dt, mask2dCu.const_array(), mask2dCv.const_array(),
                           CoriolisBu.const_array(), H_to_RZ, H_subroundoff, Angstrom_H, g_Earth, H_to_Z, Rho0, nkml,
                           CS, Rlay.arr);
    amrex::Gpu::synchronize();

    if (nkml_visc_u.allocated) {
        expect_arrays_equal(nkml_visc_u.after_fab, to_host_fab(nkml_visc_u.before_fab), "nkml_visc_u");
    }
    if (nkml_visc_v.allocated) {
        expect_arrays_equal(nkml_visc_v.after_fab, to_host_fab(nkml_visc_v.before_fab), "nkml_visc_v");
    }
}

// -------------------------------------------------------------------------
// set_viscous_BBL_TR
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/parameterizations/vertical/MOM_set_viscosity.F90:1853-1908 (capture block).
TEST(SetViscousBblTr, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "set_viscous_bbl_tr");
    // Thermodynamic variables
    const auto tv = read_set_visc_tv(captured, "_tv");
    // The options and parameters read by the set_viscous_BBL call tree
    const auto CS = read_bbl_opts(captured, "_CS");
    // The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
    const auto bxH0 = captured.box("_bxH0");
    // The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
    const auto bxQ0 = captured.box("_bxQ0");
    // The zonal velocity [L T-1 ~> m s-1].
    const auto u = captured.fab_device("_u");
    // The meridional velocity [L T-1 ~> m s-1].
    const auto v = captured.fab_device("_v");
    // Layer thicknesses [H ~> m or kg m-2].
    const auto h = captured.fab_device("_h");
    // Height change across layers [Z ~> m]
    const auto dz = captured.fab_device("_dz");
    // The Rayleigh drag velocity to be applied to each layer at u-points [H T-1 ~> m s-1 or Pa s m-1]
    auto Ray_u = bind_recorded_inout(captured, "_visc_Ray_u");
    // The Rayleigh drag velocity to be applied to each layer at v-points [H T-1 ~> m s-1 or Pa s m-1]
    auto Ray_v = bind_recorded_inout(captured, "_visc_Ray_v");
    // The bottom boundary layer thickness at the u-points [Z ~> m].
    auto bbl_thick_u = bind_recorded_inout(captured, "_visc_bbl_thick_u");
    // The bottom boundary layer thickness at the v-points [Z ~> m].
    auto bbl_thick_v = bind_recorded_inout(captured, "_visc_bbl_thick_v");
    // The bottom boundary layer viscosity at the u-points [H Z T-1 ~> m2 s-1 or Pa s]
    auto kv_bbl_u = bind_recorded_inout(captured, "_visc_kv_bbl_u");
    // The bottom boundary layer viscosity at the v-points [H Z T-1 ~> m2 s-1 or Pa s]
    auto kv_bbl_v = bind_recorded_inout(captured, "_visc_kv_bbl_v");
    // The Coriolis parameter at corner points [T-1 ~> s-1]
    const auto CoriolisBu = captured.fab_device("_CoriolisBu");
    // Ocean bottom depth at tracer points [Z ~> m]
    const auto bathyT = captured.fab_device("_bathyT");
    // Land mask at u-points [nondim]
    const auto mask2dCu = captured.fab_device("_mask2dCu");
    // Land mask at v-points [nondim]
    const auto mask2dCv = captured.fab_device("_mask2dCv");
    // Land mask at tracer points [nondim]
    const auto mask2dT = captured.fab_device("_mask2dT");
    // The unblocked lengths of the v-faces [L ~> m]
    const auto dx_Cv = captured.fab_device("_dx_Cv");
    // The unblocked lengths of the u-faces [L ~> m]
    const auto dy_Cu = captured.fab_device("_dy_Cu");
    // The radius of the planet in rescaled units [L ~> m]
    const double Rad_Earth_L = captured.real64("_Rad_Earth_L");
    // A one-Angstrom thickness in the model thickness units [H ~> m or kg m-2].
    const double Angstrom_H = captured.real64("_Angstrom_H");
    // A one-Angstrom thickness in the model depth units [Z ~> m].
    const double Angstrom_Z = captured.real64("_Angstrom_Z");
    // A thickness that is so small that it can be added to a thickness of Angstrom or larger without changing it at the
    // bit level [H ~> m or kg m-2].
    const double H_subroundoff = captured.real64("_H_subroundoff");
    // A thickness in height units that is so small that it can be added to a vertical distance of Angstrom_Z or 1e-17 m
    // without changing it at the bit level [Z ~> m].
    const double dZ_subroundoff = captured.real64("_dZ_subroundoff");
    // A constant that translates thickness units to the units of mass per unit area [R Z H-1 ~> kg m-3 or 1].
    const double H_to_RZ = captured.real64("_H_to_RZ");
    // A constant that translates mass per unit area units to thickness units [H R-1 Z-1 ~> m3 kg-2 or 1].
    const double RZ_to_H = captured.real64("_RZ_to_H");
    // A constant that translates distances in m to the units of thickness [H m-1 ~> 1 or kg m-3].
    const double m_to_H = captured.real64("_m_to_H");
    // The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
    const double g_Earth = captured.real64("_g_Earth");
    // The gravitational acceleration in alternatively rescaled units [Z T-2 ~> m s-2]
    const double g_Earth_Z_T2 = captured.real64("_g_Earth_Z_T2");
    // The number of layers at the top where the density does not track any target density.
    const int nk_rho_varies = captured.integer("_nk_rho_varies");
    // The number of layers at the top that should be treated as parts of a homogeneous region.
    const int nkml = captured.integer("_nkml");
    // A constant that translates lengths in the units of horizontal lengths to meters [m L-1 ~> 1]
    const double L_to_m = captured.real64("_L_to_m");
    // Convert lateral lengths to vertical distances [Z L-1 ~> 1]
    const double L_to_Z = captured.real64("_L_to_Z");
    // A constant that translates distances in the units of depth to meters [m Z-1 ~> 1]
    const double Z_to_m = captured.real64("_Z_to_m");
    // The spatially varying quadratic drag coefficient at u-points [nondim]
    const auto cdrag_u = bind_recorded_input(captured, "_consts_cdrag_u_before");
    // The spatially varying quadratic drag coefficient at v-points [nondim]
    const auto cdrag_v = bind_recorded_input(captured, "_consts_cdrag_v_before");
    // RMS tidal amplitude at h points [Z T-1 ~> m s-1]
    const auto tideamp = bind_recorded_input(captured, "_consts_tideamp_before");
    // The target coordinate value (potential density) in each layer [R ~> kg m-3]
    const auto Rlay = bind_recorded_input_1d(captured, "_consts_Rlay_before");
    // BBL mean U current [L T-1 ~> m s-1]
    auto bbl_u = bind_optional_inout(captured, "_bbl_u");
    // BBL mean V current [L T-1 ~> m s-1]
    auto bbl_v = bind_optional_inout(captured, "_bbl_v");
    // If true, write verbose checksums for debugging purposes.
    const bool debug = captured.logical("_debug");
    // fractional open area of U-faces [nondim]
    const auto por_face_areaU = captured.fab_device("_por_face_areaU");
    // fractional open area of V-faces [nondim]
    const auto por_face_areaV = captured.fab_device("_por_face_areaV");
    // fractional open width of U-faces [nondim]
    const auto por_layer_widthU = captured.fab_device("_por_layer_widthU");
    // fractional open width of V-faces [nondim]
    const auto por_layer_widthV = captured.fab_device("_por_layer_widthV");

    MOM::set_viscous_BBL_TR(bxH0, bxQ0, u.const_array(), v.const_array(), h.const_array(), dz.const_array(), tv.T.arr,
                            tv.S.arr, tv.p_surf.arr, tv.SpV_avg.arr, tv.P_Ref, tv.EOS, Ray_u.arr, Ray_v.arr,
                            bbl_thick_u.arr, bbl_thick_v.arr, kv_bbl_u.arr, kv_bbl_v.arr, CoriolisBu.const_array(),
                            bathyT.const_array(), mask2dCu.const_array(), mask2dCv.const_array(),
                            mask2dT.const_array(), dx_Cv.const_array(), dy_Cu.const_array(), Rad_Earth_L, Angstrom_H,
                            Angstrom_Z, H_subroundoff, dZ_subroundoff, H_to_RZ, RZ_to_H, m_to_H, g_Earth,
                            g_Earth_Z_T2, nk_rho_varies, nkml, L_to_m, L_to_Z, Z_to_m, CS, cdrag_u.arr, cdrag_v.arr,
                            tideamp.arr, Rlay.arr, bbl_u.arr, bbl_v.arr, debug, nullptr, por_face_areaU.const_array(),
                            por_face_areaV.const_array(), por_layer_widthU.const_array(),
                            por_layer_widthV.const_array());
    amrex::Gpu::synchronize();

    if (Ray_u.allocated) {
        expect_arrays_equal(Ray_u.after_fab, to_host_fab(Ray_u.before_fab), "Ray_u");
    }
    if (Ray_v.allocated) {
        expect_arrays_equal(Ray_v.after_fab, to_host_fab(Ray_v.before_fab), "Ray_v");
    }
    if (bbl_thick_u.allocated) {
        expect_arrays_equal(bbl_thick_u.after_fab, to_host_fab(bbl_thick_u.before_fab), "bbl_thick_u");
    }
    if (bbl_thick_v.allocated) {
        expect_arrays_equal(bbl_thick_v.after_fab, to_host_fab(bbl_thick_v.before_fab), "bbl_thick_v");
    }
    if (kv_bbl_u.allocated) {
        expect_arrays_equal(kv_bbl_u.after_fab, to_host_fab(kv_bbl_u.before_fab), "kv_bbl_u");
    }
    if (kv_bbl_v.allocated) {
        expect_arrays_equal(kv_bbl_v.after_fab, to_host_fab(kv_bbl_v.before_fab), "kv_bbl_v");
    }
    if (bbl_u.allocated) {
        expect_arrays_equal(bbl_u.after_fab, to_host_fab(bbl_u.before_fab), "bbl_u");
    }
    if (bbl_v.allocated) {
        expect_arrays_equal(bbl_v.after_fab, to_host_fab(bbl_v.before_fab), "bbl_v");
    }
}
