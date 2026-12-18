/// @file MOM_test_output_dir.cpp
/// @brief Output directories for tests that write files, unique to each run of
///        a test binary.

#include "MOM_test_output_dir.hpp"

#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <utility>
#include <vector>

#include <AMReX_ParallelDescriptor.H>

#include "MOM_coms_infra.hpp"

namespace MOM::test_support {

OutputDirs::OutputDirs(std::string prefix) : prefix_(std::move(prefix)) {}

void OutputDirs::SetUp() {
  const int root = amrex::ParallelDescriptor::IOProcessorNumber();

  // The root makes the directory; an empty name means it could not.
  std::string name;
  std::string error;
  if (MOM::is_root_pe()) {
    std::string tmpl =
        (std::filesystem::temp_directory_path() / (prefix_ + "_XXXXXX")).string();
    std::vector<char> buf(tmpl.begin(), tmpl.end());
    buf.push_back('\0');
    if (::mkdtemp(buf.data()) != nullptr) {
      name = buf.data();
    } else {
      error = tmpl + ": " + std::strerror(errno);
    }
  }

  int length = static_cast<int>(name.size());
  amrex::ParallelDescriptor::Bcast(&length, 1, root);
  name.resize(static_cast<std::size_t>(length));
  if (length > 0) amrex::ParallelDescriptor::Bcast(name.data(), name.size(), root);

  if (length == 0) {
    FAIL() << "Could not make the tests' output directory"
           << (error.empty() ? std::string{} : " " + error);
  }
  root_ = name;
}

void OutputDirs::TearDown() {
  amrex::ParallelDescriptor::Barrier();
  if (MOM::is_root_pe() && !root_.empty()) {
    std::error_code ec;  // A directory left behind is not a test failure.
    std::filesystem::remove_all(root_, ec);
  }
}

std::string OutputDirs::fresh(const std::string &name) const {
  const std::filesystem::path dir = root_ / name;
  if (MOM::is_root_pe()) {
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
  }
  amrex::ParallelDescriptor::Barrier();
  return dir.string();
}

} // namespace MOM::test_support
