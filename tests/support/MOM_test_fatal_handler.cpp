/// @file MOM_test_fatal_handler.cpp
/// @brief Makes logger::fatal throw FatalError in the tests, so a test can
///        check a fatal error with EXPECT_THROW instead of a death test.
///
/// The model's own fatal handler stops the run on every PE (MPI_Abort). This
/// file is linked into each test executable as an object file, so its static
/// initializer installs the throwing handler before main runs.

#include "MOM_logger.hpp"

namespace {

const MOM::logger::FatalHandler model_fatal_handler =
    MOM::logger::set_fatal_handler(&MOM::logger::throw_fatal_error);

} // namespace
