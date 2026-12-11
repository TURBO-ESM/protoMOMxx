// SKILLS: 0.3.3
#pragma once
///
/// @file turbotmp_mom_optional_array4.hpp
/// @brief Host<->device transfer of Fortran arrays that may be unallocated, shared by the
///        extern "C" bridges (temporary turbotmp layer).
///
#include "turbotmp_bridge_c_types.h"
#include "turbotmp_helper.hpp"

/// @brief Allocates a device copy of a Fortran array that may be unallocated (data == nullptr),
///        and copies the host values into it.
/// @param a The Fortran array descriptor
/// @return The device copy, default-constructed when the array is unallocated
static inline turbotmp::A4Box make_optional_array4(const RealArray_C* a)
{
    turbotmp::A4Box a4{};
    if (a->data != nullptr) {
        a4 = turbotmp::make_array4(a);
        turbotmp::copy_FortranHost_to_array4(a->data, a4);
    }
    return a4;
}

/// @brief Copies a device array back to a Fortran array that may be unallocated (data == nullptr).
/// @param a4 The device copy
/// @param a  The Fortran array descriptor
static inline void copy_optional_array4_to_FortranHost(const turbotmp::A4Box& a4, RealArray_C* a)
{
    if (a->data != nullptr) turbotmp::copy_array4_to_FortranHost(a4, a->data);
}
