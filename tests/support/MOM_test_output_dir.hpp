/// @file MOM_test_output_dir.hpp
/// @brief Output directories for tests that write files, unique to each run of
///        a test binary.
///
/// A fixed name under the system temp directory is not safe: ctest -j can run
/// two copies of one test at once (a test and its _mpi twin, both from the same
/// binary), and on a shared /tmp another user's directory can hold the name.
/// The root PE makes the directory with mkdtemp, which picks a name no one has
/// and creates it atomically, then broadcasts the name to the other PEs.

#pragma once

#include <filesystem>
#include <string>

#include <gtest/gtest.h>

namespace MOM::test_support {

/// @brief A directory, unique to one run of a test binary, holding the
///        tests' output directories. A GoogleTest global environment:
///        register it in main with AddGlobalTestEnvironment, after the infra
///        layer is up. SetUp creates the directory and TearDown removes it.
///        Every PE must use it, since both are collective.
class OutputDirs : public ::testing::Environment {
public:
  /// @param prefix The start of the directory's name, e.g. the test binary's.
  explicit OutputDirs(std::string prefix);

  /// @brief Create the run's directory on the root PE and share its name.
  void SetUp() override;

  /// @brief Remove the run's directory, once every PE is done with it.
  void TearDown() override;

  /// @brief An empty output directory for one test, shared by all PEs.
  ///        A collective call.
  /// @param name A name for the directory, unique among the binary's tests.
  /// @return The directory's path.
  std::string fresh(const std::string &name) const;

private:
  std::string prefix_;          ///< The start of the run directory's name.
  std::filesystem::path root_;  ///< The run's directory, once SetUp has made it.
};

} // namespace MOM::test_support
