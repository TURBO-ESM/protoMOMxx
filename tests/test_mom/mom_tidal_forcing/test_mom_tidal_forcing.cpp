// Unit tests for MOM::calc_tidal_forcing_legacy.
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
#include "record_bindings.hpp"
#include "mom_tidal_forcing.hpp"

using test_mom::expect_arrays_equal;
using test_mom::to_host_fab;
using test_mom::read_tidal_opts;

// -------------------------------------------------------------------------
// calc_tidal_forcing_legacy
// -------------------------------------------------------------------------
// Field mapping: MOM6 src/parameterizations/lateral/MOM_tidal_forcing.F90:943-960 (capture block).
TEST(CalcTidalForcingLegacy, MatchesFortranCapture) {
    test_mom::CapturedFile captured(test_mom::data_dir / "calc_tidal_forcing_legacy");

    const auto   bxHface          = captured.box("_bxHface");
    // The bottom geopotential anomaly due to self-attraction and loading [Z ~> m]
    const auto   e_sal            = captured.fab_device("_e_sal");
    // The bottom geopotential anomaly due to self-attraction and loading and
    // tidal forcing [Z ~> m]
    auto         e_sal_tide       = captured.fab_device("_e_sal_tide_before");
    const auto   e_sal_tide_after = captured.fab_host("_e_sal_tide_after");
    // The bottom geopotential anomaly due to tidal forces from astronomical
    // sources [Z ~> m]
    auto         e_tide_eq        = captured.fab_device("_e_tide_eq_before");
    const auto   e_tide_eq_after  = captured.fab_host("_e_tide_eq_after");
    // The bottom geopotential anomaly due to harmonic self-attraction and loading
    // specific to tides [Z ~> m]
    auto         e_tide_sal       = captured.fab_device("_e_tide_sal_before");
    const auto   e_tide_sal_after = captured.fab_host("_e_tide_sal_after");
    // The relative time compared with the tidal reference [T ~> s]
    const double now              = captured.real64("_now");
    // The tidal options, constituent parameters and init-time fields
    const auto   opts             = read_tidal_opts(captured, "_tide_opts");

    MOM::calc_tidal_forcing_legacy(bxHface, e_sal.const_array(), e_sal_tide.array(), e_tide_eq.array(),
                                   e_tide_sal.array(), now, opts.use_tidal_sal_file, opts.use_tidal_sal_prev,
                                   opts.sal_scalar, opts.nc, opts.freq.data(), opts.phase0.data(),
                                   opts.amp.data(), opts.love_no.data(), opts.tide_struct.data(),
                                   opts.tide_fn(), opts.tide_un(),
                                   opts.sin_struct.arr, opts.cos_struct.arr, opts.cosphasesal.arr,
                                   opts.sinphasesal.arr, opts.ampsal.arr, opts.cosphase_prev.arr,
                                   opts.sinphase_prev.arr, opts.amp_prev.arr);
    amrex::Gpu::synchronize();

    expect_arrays_equal(e_sal_tide_after, to_host_fab(e_sal_tide), "e_sal_tide");
    expect_arrays_equal(e_tide_eq_after, to_host_fab(e_tide_eq), "e_tide_eq");
    expect_arrays_equal(e_tide_sal_after, to_host_fab(e_tide_sal), "e_tide_sal");
}
