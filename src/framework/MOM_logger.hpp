/**
 * @file MOM_logger.hpp
 * @brief Logging utility for protoMOMxx.
 *
 * Provides logging and error handling. Intended to mirror the behavior
 * of MOM_error_handler.F90 from MOM6.
 *
 * ## Usage
 * @code
 *   MOM::logger::set_verbosity(MOM::logger::LogLevel::DEBUG);
 *   MOM::logger::info("Starting timestep ", n, " dt=", dt);
 *   MOM::logger::warning("CFL condition approaching limit: dt=", dt);
 * @endcode
 *
 * ## Log routing
 *   - FATAL and WARNING always write to err_stream (default: std::cerr)
 *   - All other levels write to log_stream (default: std::cout) if they
 *     are at or below the current verbosity level
 *   - FATAL logs to err_stream, flushes both streams, and calls the fatal
 *     handler, which by default stops the run on every PE (MPI_Abort), as
 *     MOM6's FATAL does through FMS. The tests install throw_fatal_error,
 *     which throws MOM::logger::FatalError instead.
 */


#pragma once
#include <iostream>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string_view>

namespace MOM {

/// @brief Logging class with static members for controlling message severity and verbosity.
class logger {
public:

  /// @brief Log severity levels, ordered from most to least severe.
  ///
  /// Numeric gaps are intentional to allow future levels to be inserted
  /// without renumbering existing ones.
  enum class LogLevel {
    FATAL     = 0,  ///< Unrecoverable error. Logs to err_stream, then calls the fatal handler.
    WARNING   = 1,  ///< Important warning. Always logs to err_stream.
    NOTE      = 2,  ///< Notable but non-critical information.
    INFO      = 3,  ///< General progress information.
    DEBUG     = 9   ///< Detailed diagnostic output.
  };

  /// @brief Exception thrown by throw_fatal_error, the fatal handler of the
  /// tests. The model never throws it: the default handler stops the run.
  class FatalError : public std::runtime_error {
    using std::runtime_error::runtime_error;
  };

  /// @brief What fatal() calls after logging the message. It must not return:
  /// it stops the run or throws. If it returns, fatal() calls abort_on_fatal.
  using FatalHandler = void (*)(std::string_view message);

  /// @brief Replace the fatal handler.
  /// @param handler The new handler, e.g. throw_fatal_error in the tests.
  /// @return The handler it replaces.
  static FatalHandler set_fatal_handler(FatalHandler handler);

  /// @brief The default fatal handler: stops the run on every PE, through
  /// MPI_Abort, as MOM6's FATAL does through FMS's mpp_error.
  /// @param message The message, which fatal() has already logged.
  [[noreturn]] static void abort_on_fatal(std::string_view message);

  /// @brief The fatal handler of the tests: throws FatalError, so a test can
  /// check a fatal error with EXPECT_THROW. On more than one PE, it is safe
  /// only where every PE throws, which code shares a rank-local error for.
  /// @param message The message, which fatal() has already logged.
  /// @throws FatalError Always.
  [[noreturn]] static void throw_fatal_error(std::string_view message);

  /// @brief Redirect log output stream.
  /// @param log_stream Destination for INFO/NOTE/DEBUG messages (default: std::cout).
  static void set_log_stream(std::ostream& log_stream);

  /// @brief Redirect error output stream.
  /// @param err_stream Destination for WARNING/FATAL messages (default: std::cerr).
  static void set_err_stream(std::ostream& err_stream);

  /// @brief Set the minimum verbosity level. Messages above this level are suppressed.
  /// @param level The new verbosity threshold.
  static void set_verbosity(LogLevel level);

  /// @brief Set the minimum verbosity level using an integer. Valid range is 0-9.
  /// @param level The new verbosity threshold as an integer (0=FATAL, 1=WARNING, 2=NOTE, 3=INFO, 9=DEBUG).
  static void set_verbosity(int level);

  /// @brief Return the current verbosity level.
  /// @return The current verbosity threshold (of type LogLevel).
  static LogLevel get_verbosity();

  /// @brief Log a message at the specified log level.
  /// @param level The log level at which to log the message. At FATAL, it
  ///        does not return (see fatal()).
  /// @param args The components of the message to log. These will be streamed together into a single message.
  /// @note It is preferred to use the level-specific logging functions (e.g. `fatal`, `warning`, etc.).
  template<typename... Args>
  static void log(LogLevel level, Args&&... args) {
    std::ostringstream oss;
    (oss << ... << std::forward<Args>(args));
    log_impl(level, oss.str());
  }

  /// @brief Log a message at the FATAL log level and call the fatal handler,
  /// which by default stops the run on every PE. It never returns.
  /// @param args The components of the message to log. These will be streamed together into a single message.
  /// @throws FatalError Only if the tests' handler, throw_fatal_error, is installed.
  template<typename... Args>
  [[noreturn]] static void fatal(Args&&... args) {
    std::ostringstream oss;
    (oss << ... << std::forward<Args>(args));
    fatal_impl(oss.str());
  }

  /// @brief Log a message at the WARNING log level.
  /// @param args The components of the message to log. These will be streamed together into a single message.
  template<typename... Args>
  static void warning(Args&&... args) { log(LogLevel::WARNING, std::forward<Args>(args)...); }

  /// @brief Log a message at the NOTE log level.
  /// @param args The components of the message to log. These will be streamed together into a single message.
  template<typename... Args>
  static void note(Args&&... args)    { log(LogLevel::NOTE,    std::forward<Args>(args)...); }

  /// @brief Log a message at the INFO log level.
  /// @param args The components of the message to log. These will be streamed together into a single message.
  template<typename... Args>
  static void info(Args&&... args)    { log(LogLevel::INFO,    std::forward<Args>(args)...); }

  /// @brief Log a message at the DEBUG log level.
  /// @param args The components of the message to log. These will be streamed together into a single message.
  template<typename... Args>
  static void debug(Args&&... args)   { log(LogLevel::DEBUG,   std::forward<Args>(args)...); }

private:
  /// @brief Core logging function that routes messages based on log level and current verbosity.
  static void log_impl(LogLevel level, std::string_view message);

  /// @brief Log a FATAL message, flush the streams, and call the fatal handler.
  [[noreturn]] static void fatal_impl(std::string_view message);

  inline static LogLevel      log_level_       = LogLevel::INFO;
  inline static std::ostream* log_stream_      = &std::cout;
  inline static std::ostream* err_stream_      = &std::cerr;
  inline static FatalHandler  fatal_handler_   = &abort_on_fatal;
};

/// @brief Stream insertion for LogLevel, producing human-readable names.
/// @param os The output stream to write to.
/// @param level The log level to convert to a string.
/// @return The output stream with the log level name appended.
inline std::ostream &operator<<(std::ostream &os, logger::LogLevel level) {
  switch (level) {
  case logger::LogLevel::FATAL:   return os << "FATAL";
  case logger::LogLevel::WARNING: return os << "WARNING";
  case logger::LogLevel::NOTE:    return os << "NOTE";
  case logger::LogLevel::INFO:    return os << "INFO";
  case logger::LogLevel::DEBUG:   return os << "DEBUG";
  default:                        return os << "UNKNOWN(" << static_cast<int>(level) << ")";
  }
}

} // namespace MOM
