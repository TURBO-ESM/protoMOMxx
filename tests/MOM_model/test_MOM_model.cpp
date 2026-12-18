// Unit test for the Model initialization skeleton (src/core/MOM.cpp).
//
// A Model is constructed from a RuntimeParams object, the output directory,
// the start time and the calendar, all injected by the driver. Additionally,
// the Model implicitly depends on the infra (AMReX) layer being initialized.
// (Hence the main() below).

#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <string>
#include <vector>

#include "MOM.hpp"
#include "MOM_coms.hpp"
#include "MOM_forcing_type.hpp"
#include "MOM_infra.hpp"
#include "MOM_test_output_dir.hpp"
#include "MOM_time_manager.hpp"

// Helper function to get the absolute path to the test data directory
std::filesystem::path get_test_data_dir() {
  return std::filesystem::path(__FILE__).parent_path() / "MOM_param_files";
}

// This run's output directories, registered in main().
const MOM::test_support::OutputDirs *output_dirs = nullptr;

// An empty output directory for one test, shared by all ranks.
std::string fresh_output_dir(const std::string &name) { return output_dirs->fresh(name); }

// Check if the Model can be constructed from a RuntimeParams object.
TEST(MOMModelTest, ConstructsFromInjectedParams) {
  auto test_file_path = get_test_data_dir() / "MOM_input_test";
  ASSERT_TRUE(std::filesystem::exists(test_file_path)) << "Test file " << test_file_path << " does not exist";

  MOM::RuntimeParams params(test_file_path.string());
  const MOM::Model model(params, fresh_output_dir("constructs"), MOM::Time{},
                         MOM::Calendar::NoCalendar);

  EXPECT_FALSE(model.config().split);
  EXPECT_TRUE(model.config().use_RK2);
  EXPECT_DOUBLE_EQ(model.config().dt, 300.0);
  EXPECT_EQ(model.domain().ni_global(), 44);
  EXPECT_EQ(model.domain().nj_global(), 40);
  EXPECT_DOUBLE_EQ(model.grid().geoLatBu().min(0), 30.0);
  EXPECT_EQ(model.vertical_grid().nk(), 2);

  // Uniform layers over a flat 2000 m bottom: both layers are 1000 m thick.
  EXPECT_DOUBLE_EQ(model.state().h.min(0), 1000.0);
  EXPECT_DOUBLE_EQ(model.state().h.max(0), 1000.0);
}

// Two Model instances can coexist in one process (multi-instance mode).
// Each is constructed from its own injected RuntimeParams on the shared
// infra runtime, and each ends up with its own independent domain.
// todo: Note that each RuntimeParams here is constructed without a parameter-doc
// writer; two instances documenting to the same MOM_parameter_doc files
// would collide, so per-instance doc file naming is expected to become the
// first real friction point when instances gain doc writers.
TEST(MOMModelTest, TwoInstancesCoexist) {
  auto params_path_a = get_test_data_dir() / "MOM_input_test";
  auto params_path_b = get_test_data_dir() / "MOM_input_test_smaller";
  ASSERT_TRUE(std::filesystem::exists(params_path_a));
  ASSERT_TRUE(std::filesystem::exists(params_path_b));

  MOM::RuntimeParams params_a(params_path_a.string());
  MOM::RuntimeParams params_b(params_path_b.string());

  const MOM::Model model_a(params_a, fresh_output_dir("instance_a"), MOM::Time{},
                           MOM::Calendar::NoCalendar);
  const MOM::Model model_b(params_b, fresh_output_dir("instance_b"), MOM::Time{},
                           MOM::Calendar::NoCalendar);

  // The two instances hold independent configurations and domains.
  EXPECT_DOUBLE_EQ(model_a.config().dt, 300.0);
  EXPECT_DOUBLE_EQ(model_b.config().dt, 1200.0);
  EXPECT_EQ(model_a.domain().ni_global(), 44);
  EXPECT_EQ(model_a.domain().nj_global(), 40);
  EXPECT_EQ(model_b.domain().ni_global(), 14);
  EXPECT_EQ(model_b.domain().nj_global(), 10);
  EXPECT_TRUE(model_b.domain().reentrant_x());  // default in b, off in a
  EXPECT_FALSE(model_a.domain().reentrant_x());
  EXPECT_EQ(model_a.vertical_grid().nk(), 2);
  EXPECT_EQ(model_b.vertical_grid().nk(), 3);
}

// finish_initialization writes the energy of the initial state, and step
// writes it again once a day (ENERGYSAVEDAYS) has passed, numbered by the
// total count of dynamics steps (86400 s / DT = 288).
TEST(MOMModelTest, WritesTheEnergyFile) {
  MOM::RuntimeParams params((get_test_data_dir() / "MOM_input_test").string());
  const std::string dir = fresh_output_dir("energy");
  MOM::Model model(params, dir, MOM::Time{}, MOM::Calendar::NoCalendar);
  const MOM::MechForcing forces = MOM::make_mech_forcing(model.domain());

  model.finish_initialization(MOM::Time{});
  model.step(forces, MOM::Time{}, 43200.0);   // Half a day: not due.
  model.step(forces, MOM::Time{MOM::Duration{43200}}, 43200.0);

  if (MOM::is_root_pe()) {
    std::ifstream in(dir + "/ocean.stats");
    std::vector<std::string> lines;
    for (std::string line; std::getline(in, line);) lines.push_back(line);
    ASSERT_EQ(lines.size(), 4u);  // Two header lines and two writes.
    EXPECT_TRUE(lines[2].starts_with("     0,       0.000,     0, En ")) << lines[2];
    EXPECT_TRUE(lines[3].starts_with("   288,       1.000,     0, En ")) << lines[3];
  }
}

/// @brief Test-binary entry point: initialize GTest, bring up the infrastructure
/// layer, and run all tests.
int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  const MOM::Infra infra(argc, argv);
  output_dirs = static_cast<const MOM::test_support::OutputDirs *>(
      ::testing::AddGlobalTestEnvironment(new MOM::test_support::OutputDirs("test_MOM_model")));
  return RUN_ALL_TESTS();
}
