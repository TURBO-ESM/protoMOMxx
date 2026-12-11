// Bindings for captured arrays that may be unallocated at capture time
// (recorded with ndim == -1). An unallocated array is passed to a kernel as a
// default-constructed Array4 (.p == nullptr), as the extern "C" bridges do.

// SKILLS: 0.3.3

#pragma once

#include <string>

#include <AMReX_Array4.H>
#include <AMReX_FArrayBox.H>

#include "captured_io.hpp"

namespace test_mom {

/// @brief An input array that may be unallocated at capture time.
struct OptionalInput {
    amrex::FArrayBox fab;                  ///< Device copy of the captured array, when allocated
    amrex::Array4<const amrex::Real> arr{}; ///< View passed to the kernel; .p == nullptr when unallocated
    bool allocated = false;                ///< True if the array was allocated at capture time
};

/// @brief Binds a captured input array that may be unallocated.
/// @param captured The captured Fortran I/O fixture
/// @param name     The captured field name
/// @return The binding, with a default-constructed view when the array is unallocated
inline OptionalInput bind_optional_input(const CapturedFile& captured, const std::string& name) {
    OptionalInput d;
    d.allocated = captured.is_associated(name);
    if (d.allocated) {
        d.fab = captured.fab_device(name);
        d.arr = d.fab.const_array();
    }
    return d;
}

/// @brief An in/out array that may be unallocated at capture time. When allocated, its pre- and
///        post-call states are "<prefix>_before" / "<prefix>_after".
struct OptionalInOut {
    amrex::FArrayBox before_fab;      ///< Device copy of the pre-call state, updated by the kernel
    amrex::FArrayBox after_fab;       ///< Host copy of the expected post-call state
    amrex::Array4<amrex::Real> arr{}; ///< View passed to the kernel; .p == nullptr when unallocated
    bool allocated = false;           ///< True if the array was allocated at capture time
};

/// @brief Binds a captured in/out array that may be unallocated.
/// @param captured The captured Fortran I/O fixture
/// @param prefix   The captured field name, without the "_before" / "_after" suffix
/// @return The binding, with a default-constructed view when the array is unallocated
inline OptionalInOut bind_optional_inout(const CapturedFile& captured, const std::string& prefix) {
    OptionalInOut d;
    d.allocated = captured.is_associated(prefix + "_before");
    if (d.allocated) {
        d.before_fab = captured.fab_device(prefix + "_before");
        d.arr = d.before_fab.array();
        d.after_fab = captured.fab_host(prefix + "_after");
    }
    return d;
}

/// @brief Binds a captured input array that is recorded only when it is allocated, so that a
///        missing entry means unallocated.
/// @param captured The captured Fortran I/O fixture
/// @param name     The captured field name
/// @return The binding, with a default-constructed view when the array is unallocated
inline OptionalInput bind_recorded_input(const CapturedFile& captured, const std::string& name) {
    if (!captured.has_entry(name)) return OptionalInput{};
    return bind_optional_input(captured, name);
}

/// @brief Binds a captured 1D input array that is recorded only when it is allocated, so that a
///        missing entry means unallocated. The storage box spans the array's indices along the
///        first index and the single index 0 along the other two.
/// @param captured The captured Fortran I/O fixture
/// @param name     The captured field name
/// @return The binding, with a default-constructed view when the array is unallocated
inline OptionalInput bind_recorded_input_1d(const CapturedFile& captured, const std::string& name) {
    OptionalInput d;
    d.allocated = captured.has_entry(name) && captured.is_associated(name);
    if (d.allocated) {
        d.fab = captured.fab_device_1d(name);
        d.arr = d.fab.const_array();
    }
    return d;
}

/// @brief Binds a captured in/out array that is recorded only when it is allocated, so that a
///        missing "<prefix>_before" entry means unallocated.
/// @param captured The captured Fortran I/O fixture
/// @param prefix   The captured field name, without the "_before" / "_after" suffix
/// @return The binding, with a default-constructed view when the array is unallocated
inline OptionalInOut bind_recorded_inout(const CapturedFile& captured, const std::string& prefix) {
    if (!captured.has_entry(prefix + "_before")) return OptionalInOut{};
    return bind_optional_inout(captured, prefix);
}

} // namespace test_mom
