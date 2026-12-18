#pragma once
/// @file MOM_error_infra.hpp
/// @brief Stopping the run, as a thin wrapper over TIM's abort. The analogue
///        of MOM6's MOM_error_infra, whose FATAL goes to FMS's mpp_error.

#include <string_view>

namespace MOM {

/// @brief Stop the run on every PE, as MOM6's FATAL does through FMS's
/// mpp_error, which calls MPI_Abort. Called from any one PE, it stops them
/// all, so no PE is left waiting in a collective.
/// @param message A last line for the error stream. The caller has already
///        logged the error itself.
[[noreturn]] void abort_all_PEs(std::string_view message);

} // namespace MOM
