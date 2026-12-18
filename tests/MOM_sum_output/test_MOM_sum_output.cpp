// Tests for the integrated diagnostics, src/diagnostics/MOM_sum_output.cpp:
// the setup, the depth list, and write_energy on double_gyre's initial state.
// They need the grids, which live on the infra layer, hence the main() below.
// The tests also run on 2 ranks (test_MOM_sum_output_mpi).

#include <algorithm>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include <gtest/gtest.h>

#include <AMReX_Gpu.H>
#include <AMReX_MFIter.H>
#include <AMReX_MultiFab.H>
#include <AMReX_ParallelDescriptor.H>

#include "MOM_coms.hpp"
#include "MOM_domains.hpp"
#include "MOM_file_parser.hpp"
#include "MOM_fixed_initialization.hpp"
#include "MOM_grid.hpp"
#include "MOM_infra.hpp"
#include "MOM_logger.hpp"
#include "MOM_state.hpp"
#include "MOM_state_initialization.hpp"
#include "MOM_sum_output.hpp"
#include "MOM_test_output_dir.hpp"
#include "MOM_time_manager.hpp"
#include "MOM_vertical_grid.hpp"

namespace {

/// @brief The directory of this test.
std::filesystem::path test_dir() { return std::filesystem::path(__FILE__).parent_path(); }

/// @brief The double_gyre parameter file.
std::string double_gyre_input() {
  return (test_dir().parent_path() / "double_gyre" / "MOM_input").string();
}

/// @brief This run's output directories, registered in main().
const MOM::test_support::OutputDirs *output_dirs = nullptr;

/// @brief An empty output directory for one test, shared by all ranks.
/// @param name A name for the directory, unique among the tests.
std::string fresh_output_dir(const std::string &name) { return output_dirs->fresh(name); }

/// @brief The domain from the parameters, split into n_boxes boxes.
MOM::Domain make_boxed_domain(MOM::RuntimeParams &params, const int n_boxes) {
  const MOM::Domain whole = MOM::make_domain(params);
  return MOM::Domain({.ni_global = whole.ni_global(),
                      .nj_global = whole.nj_global(),
                      .ni_halo = whole.ni_halo(),
                      .nj_halo = whole.nj_halo(),
                      .n_boxes = n_boxes});
}

/// @brief double_gyre's domain, grids and initial state.
struct SumOutputSetup {
  MOM::RuntimeParams params;
  MOM::Domain domain;
  MOM::Grid G;
  MOM::VerticalGrid GV;
  MOM::State state;

  /// @param files The parameter files.
  /// @param n_boxes The number of boxes to split the domain into.
  explicit SumOutputSetup(const std::vector<std::string> &files, const int n_boxes = 6)
    : params(files),
      domain(make_boxed_domain(params, n_boxes)),
      G(MOM::make_grid(domain, params)),
      GV(params),
      state(MOM::make_state(domain, G, GV, params)) {}

  /// @brief The integrated diagnostics, writing to dir, starting at time 0.
  MOM::SumOutput make_sum_output(const std::string &dir) {
    return MOM::SumOutput(domain, G, GV, params, dir, MOM::Time{}, MOM::Calendar::Julian);
  }
};

/// @brief The sum of bathyT * mask2dT * areaT over the valid points [m3].
double ocean_volume(const MOM::Domain &domain, const MOM::Grid &G) {
  amrex::MultiFab vol = domain.make_h_field({.nk = 1});
  vol.setVal(0.0);
  for (amrex::MFIter mfi(vol); mfi.isValid(); ++mfi) {
    const amrex::Array4<amrex::Real> v = vol.array(mfi);
    const amrex::Array4<const amrex::Real> D = G.bathyT().const_array(mfi);
    const amrex::Array4<const amrex::Real> mask = G.mask2dT().const_array(mfi);
    const amrex::Array4<const amrex::Real> area = G.areaT().const_array(mfi);
    amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int) {
      v(i, j, 0) = D(i, j, 0) * mask(i, j, 0) * area(i, j, 0);
    });
  }
  return vol.sum(0);
}

/// @brief The lines of a text file.
std::vector<std::string> read_lines(const std::string &path) {
  std::ifstream in(path);
  std::vector<std::string> lines;
  for (std::string line; std::getline(in, line);) lines.push_back(line);
  return lines;
}

} // namespace

// double_gyre's own settings set up without an error, so the fatal tests
// below fail for the reason they name.
TEST(SumOutputTest, DoubleGyreSetsUp) {
  SumOutputSetup s({double_gyre_input()});
  const std::string dir = fresh_output_dir("sets_up");
  const MOM::SumOutput sum_output = s.make_sum_output(dir);
  EXPECT_EQ(sum_output.energyfile(), dir + "/ocean.stats");
}

TEST(SumOutputTest, ThermodynamicsIsFatal) {
  SumOutputSetup s({double_gyre_input(),
           (test_dir() / "MOM_param_files" / "MOM_override_thermo").string()});
  const std::string dir = fresh_output_dir("thermo");
  EXPECT_THROW((void)s.make_sum_output(dir), MOM::logger::FatalError);
}

// double_gyre sets READ_DEPTH_LIST = True. Reading the file is not
// implemented yet, so an existing file is fatal.
TEST(SumOutputTest, ExistingDepthListFileIsFatal) {
  SumOutputSetup s({double_gyre_input()});
  const std::string dir = fresh_output_dir("depth_list_file");
  if (MOM::is_root_pe()) std::ofstream(dir + "/Depth_list.nc") << "";
  amrex::ParallelDescriptor::Barrier();
  EXPECT_THROW((void)s.make_sum_output(dir), MOM::logger::FatalError);
}

// The list runs from the deepest point to the shallowest, with the area
// growing and the volume below growing, as MOM6 builds it.
TEST(SumOutputTest, DepthListIsSorted) {
  SumOutputSetup s({double_gyre_input()});
  const MOM::SumOutput sum_output = s.make_sum_output(fresh_output_dir("depth_list"));
  const MOM::DepthList &DL = sum_output.depth_list();

  const int n = DL.listsize();
  ASSERT_GE(n, 3);
  ASSERT_EQ(DL.area.size(), DL.depth.size());
  ASSERT_EQ(DL.vol_below.size(), DL.depth.size());

  EXPECT_EQ(DL.depth[0], s.G.bathyT().max(0));
  EXPECT_EQ(DL.vol_below[0], 0.0);
  for (int l = 1; l < n; ++l) {
    EXPECT_LE(DL.depth[l], DL.depth[l - 1]) << "entry " << l;
    EXPECT_GE(DL.area[l], DL.area[l - 1]) << "entry " << l;
    EXPECT_GE(DL.vol_below[l], DL.vol_below[l - 1]) << "entry " << l;
  }
  // The last entry repeats the one before it, with 1000 times the volume.
  EXPECT_EQ(DL.depth[n - 1], DL.depth[n - 2]);
  EXPECT_EQ(DL.vol_below[n - 1], DL.vol_below[n - 2] * 1000.0);
}

// The depth list is the same, bit for bit, however the domain is split.
TEST(SumOutputTest, DepthListIndependentOfLayout) {
  SumOutputSetup one({double_gyre_input()}, 1);
  SumOutputSetup six({double_gyre_input()}, 6);
  const MOM::SumOutput a = one.make_sum_output(fresh_output_dir("layout_1"));
  const MOM::SumOutput b = six.make_sum_output(fresh_output_dir("layout_6"));
  EXPECT_EQ(a.depth_list().depth, b.depth_list().depth);
  EXPECT_EQ(a.depth_list().area, b.depth_list().area);
  EXPECT_EQ(a.depth_list().vol_below, b.depth_list().vol_below);
}

// double_gyre starts at rest, so there is no kinetic energy, the CFL numbers
// are 0, and the mass has not changed. The layers fill the basin, so the
// mass is Rho0 times the volume of the basin.
TEST(SumOutputTest, WriteEnergyAtRest) {
  SumOutputSetup s({double_gyre_input()});
  MOM::SumOutput sum_output = s.make_sum_output(fresh_output_dir("at_rest"));
  int ntrunc = 0;
  const auto stats =
      sum_output.write_energy(s.state.u, s.state.v, s.state.h, MOM::Time{}, 0, ntrunc);
  ASSERT_TRUE(stats.has_value());

  const int nk = s.GV.nk();
  ASSERT_EQ(stats->KE.size(), static_cast<std::size_t>(nk));
  ASSERT_EQ(stats->mass_lay.size(), static_cast<std::size_t>(nk));
  ASSERT_EQ(stats->PE.size(), static_cast<std::size_t>(nk + 1));
  ASSERT_EQ(stats->Z_0APE.size(), static_cast<std::size_t>(nk + 1));

  for (const double ke : stats->KE) EXPECT_EQ(ke, 0.0);
  for (const double pe : stats->PE) EXPECT_GE(pe, 0.0);
  EXPECT_EQ(stats->PE[nk], 0.0);  // The bottom interface has no APE.
  EXPECT_EQ(stats->max_CFL[0], 0.0);
  EXPECT_EQ(stats->max_CFL[1], 0.0);
  EXPECT_EQ(stats->mass_chg, 0.0);
  EXPECT_EQ(stats->mass_anom, 0.0);
  EXPECT_EQ(stats->ntrunc, 0);
  EXPECT_EQ(stats->reday, 0.0);

  double mass = 0.0;
  for (const double m : stats->mass_lay) {
    EXPECT_GT(m, 0.0);
    mass = mass + m;
  }
  EXPECT_EQ(stats->mass_tot, mass);
  const double expected = s.GV.Rho0() * ocean_volume(s.domain, s.G);
  EXPECT_NEAR(stats->mass_tot, expected, 1.0e-8 * expected);
  // With no kinetic energy, the total is the sum of the interface APEs, from
  // the top down, as reproducing_sum adds them.
  double PE_tot = 0.0;
  for (const double pe : stats->PE) PE_tot = PE_tot + pe;
  EXPECT_EQ(stats->toten, PE_tot);
  EXPECT_EQ(stats->En_mass, stats->toten / stats->mass_tot);
}

// The diagnostics are the same, bit for bit, however the domain is split.
TEST(SumOutputTest, WriteEnergyIndependentOfLayout) {
  std::vector<MOM::EnergyStats> results;
  for (const int n_boxes : {1, 6}) {
    SumOutputSetup s({double_gyre_input()}, n_boxes);
    // A flow, so that the kinetic energy and the CFL numbers are not 0.
    s.state.u.setVal(0.3);
    s.state.v.setVal(-0.2);
    MOM::SumOutput sum_output =
        s.make_sum_output(fresh_output_dir("energy_layout_" + std::to_string(n_boxes)));
    int ntrunc = 0;
    const auto stats =
        sum_output.write_energy(s.state.u, s.state.v, s.state.h, MOM::Time{}, 0, ntrunc);
    ASSERT_TRUE(stats.has_value());
    results.push_back(*stats);
  }
  const MOM::EnergyStats &a = results[0];
  const MOM::EnergyStats &b = results[1];
  EXPECT_GT(a.KE[0], 0.0);
  EXPECT_GT(a.max_CFL[0], 0.0);
  EXPECT_EQ(a.toten, b.toten);
  EXPECT_EQ(a.PE, b.PE);
  EXPECT_EQ(a.KE, b.KE);
  EXPECT_EQ(a.Z_0APE, b.Z_0APE);
  EXPECT_EQ(a.mass_lay, b.mass_lay);
  EXPECT_EQ(a.mass_tot, b.mass_tot);
  EXPECT_EQ(a.max_CFL, b.max_CFL);
  EXPECT_EQ(a.En_mass, b.En_mass);
}

// The finite-difference CFL number of a uniform zonal flow is u*dt/dx at
// the narrowest u face.
TEST(SumOutputTest, LinearCFL) {
  SumOutputSetup s({double_gyre_input()});
  s.state.u.setVal(1.0);
  MOM::SumOutput sum_output = s.make_sum_output(fresh_output_dir("cfl"));
  int ntrunc = 0;
  const auto stats =
      sum_output.write_energy(s.state.u, s.state.v, s.state.h, MOM::Time{}, 0, ntrunc);
  ASSERT_TRUE(stats.has_value());
  double dt = 0.0;
  s.params.get("DT", dt);
  EXPECT_EQ(stats->max_CFL[1], dt * s.G.IdxCu().max(0));
}

// The first call writes, a call before the next save time doesn't, and a
// call at the next save time (ENERGYSAVEDAYS = 1 day) does. The energy file
// has the header and one line per write.
TEST(SumOutputTest, WritesOnSchedule) {
  SumOutputSetup s({double_gyre_input()});
  const std::string dir = fresh_output_dir("schedule");
  MOM::SumOutput sum_output = s.make_sum_output(dir);
  int ntrunc = 0;
  const MOM::Time start{};
  const MOM::Duration dt_forcing{2400};

  EXPECT_TRUE(sum_output.write_energy(s.state.u, s.state.v, s.state.h, start, 0, ntrunc,
                                      dt_forcing).has_value());
  EXPECT_FALSE(sum_output.write_energy(s.state.u, s.state.v, s.state.h,
                                       start + MOM::Duration{2400}, 8, ntrunc,
                                       dt_forcing).has_value());
  const auto stats = sum_output.write_energy(s.state.u, s.state.v, s.state.h,
                                             start + std::chrono::days{1}, 288, ntrunc,
                                             dt_forcing);
  ASSERT_TRUE(stats.has_value());
  EXPECT_EQ(stats->reday, 1.0);

  if (MOM::is_root_pe()) {
    const std::vector<std::string> lines = read_lines(sum_output.energyfile());
    // MOM6's format statements, with each nX written out as n blanks.
    const auto sp = [](const int n) { return std::string(n, ' '); };
    ASSERT_EQ(lines.size(), 4u);
    EXPECT_EQ(lines[0], "  Step," + sp(7) +
                            "Day," + sp(2) + "Truncs," + sp(6) + "Energy/Mass," + sp(6) +
                            "Maximum CFL," + sp(2) + "Mean sea level," + sp(3) + "Total Mass," +
                            sp(4) + "Frac Mass Err");
    EXPECT_EQ(lines[1], sp(12) + "[days]" + sp(17) + "[m2 s-2]" + sp(11) + "[Nondim]" + sp(8) +
                            "[m]" + sp(13) + "[kg]" + sp(11) + "[Nondim]");
    EXPECT_TRUE(lines[2].starts_with("     0,       0.000,     0, En ")) << lines[2];
    EXPECT_TRUE(lines[3].starts_with("   288,       1.000,     0, En ")) << lines[3];
  }
}

// An energy file that can't be opened, here because a directory has its
// name, stops the run on every PE: only the root PE opens it, and a PE that
// didn't throw would wait in the sums of the next call.
TEST(SumOutputTest, UnopenableEnergyFileIsFatal) {
  SumOutputSetup s({double_gyre_input()});
  const std::string dir = fresh_output_dir("unopenable");
  if (MOM::is_root_pe()) std::filesystem::create_directory(dir + "/ocean.stats");
  amrex::ParallelDescriptor::Barrier();
  int ntrunc = 0;
  {
    MOM::SumOutput sum_output = s.make_sum_output(dir);
    EXPECT_THROW((void)sum_output.write_energy(s.state.u, s.state.v, s.state.h, MOM::Time{}, 0,
                                               ntrunc),
                 MOM::logger::FatalError);
  }

  // The PEs are still in step: a write that follows it is collective.
  MOM::SumOutput sum_output = s.make_sum_output(fresh_output_dir("after_unopenable"));
  EXPECT_TRUE(
      sum_output.write_energy(s.state.u, s.state.v, s.state.h, MOM::Time{}, 0, ntrunc).has_value());
}

// More truncations than MAXTRUNC (0 in double_gyre) stop the run. Without
// truncations, ntrunc stays 0.
TEST(SumOutputTest, TruncationsAreFatal) {
  SumOutputSetup s({double_gyre_input()});
  {
    MOM::SumOutput sum_output = s.make_sum_output(fresh_output_dir("no_truncations"));
    int ntrunc = 0;
    EXPECT_NO_THROW((void)sum_output.write_energy(s.state.u, s.state.v, s.state.h,
                                                  MOM::Time{}, 0, ntrunc));
    EXPECT_EQ(ntrunc, 0);
  }
  {
    MOM::SumOutput sum_output = s.make_sum_output(fresh_output_dir("truncations"));
    int ntrunc = 1;
    EXPECT_THROW((void)sum_output.write_energy(s.state.u, s.state.v, s.state.h, MOM::Time{},
                                               0, ntrunc),
                 MOM::logger::FatalError);
  }
}

// An energy per unit mass above MAX_ENERGY (10*MAXVEL^2 = 360 m2 s-2 in
// double_gyre) stops the run.
TEST(SumOutputTest, ExcessiveEnergyIsFatal) {
  SumOutputSetup s({double_gyre_input()});
  s.state.u.setVal(100.0);
  MOM::SumOutput sum_output = s.make_sum_output(fresh_output_dir("energy"));
  int ntrunc = 0;
  EXPECT_THROW((void)sum_output.write_energy(s.state.u, s.state.v, s.state.h, MOM::Time{}, 0,
                                             ntrunc),
               MOM::logger::FatalError);
}

/// @brief Test-binary entry point: initialize GTest, bring up the
/// infrastructure layer, and run all tests.
int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  const MOM::Infra infra(argc, argv);
  output_dirs = static_cast<const MOM::test_support::OutputDirs *>(
      ::testing::AddGlobalTestEnvironment(
          new MOM::test_support::OutputDirs("test_MOM_sum_output")));
  return RUN_ALL_TESTS();
}
