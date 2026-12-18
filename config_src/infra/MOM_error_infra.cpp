/// @file MOM_error_infra.cpp
/// @brief Stopping the run, as a thin wrapper over TIM's abort.

#include "MOM_error_infra.hpp"

#include "core/tim_abort.hpp"

void MOM::abort_all_PEs(const std::string_view message) { TIM::abort(message); }
