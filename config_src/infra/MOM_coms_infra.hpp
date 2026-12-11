#pragma once
/// @file MOM_coms_infra.hpp
/// @brief Reductions across PEs, as thin wrappers over TIM's. The analogue of
///        MOM6's MOM_coms_infra, which wraps FMS's mpp_mod.
///
/// src/framework/MOM_coms builds the reproducing sums on these, as MOM6's
/// MOM_coms does on MOM_coms_infra.

#include <AMReX_INT.H>
#include <AMReX_REAL.H>
#include <AMReX_Vector.H>

namespace MOM {

/// @brief The number of PEs. MOM6's num_PEs.
/// @return The number of ranks in the communicator.
int num_PEs();

/// @brief Whether this is the root PE, which writes the output files. MOM6's
/// is_root_pe, which MOM6 defines in MOM_coms_helpers and re-exports from
/// MOM_error_infra.
/// @return True on the root PE.
bool is_root_pe();

/// @brief Sum an integer across all PEs, in place. MOM6's sum_across_PEs. A
/// collective call.
/// @param value The value. On return, the sum over all PEs.
void sum_across_PEs(int &value);

/// @brief Sum each element of a list of 64-bit integers across all PEs, in
/// place. MOM6's sum_across_PEs. A collective call. Integer sums are exact,
/// so they reproduce across PE counts and layouts.
/// @param values The values. On return, the sums over all PEs.
void sum_across_PEs(amrex::Vector<amrex::Long> &values);

/// @brief Sum each element of a list of reals across all PEs, in place.
/// MOM6's sum_across_PEs. A collective call. The sum is not reproducing
/// unless at most one PE has a nonzero value for each element.
/// @param values The values. On return, the sums over all PEs.
void sum_across_PEs(amrex::Vector<amrex::Real> &values);

/// @brief Take the maximum of each element of a list of reals across all
/// PEs, in place. MOM6's max_across_PEs. A collective call.
/// @param values The values. On return, the maxima over all PEs.
void max_across_PEs(amrex::Vector<amrex::Real> &values);

} // namespace MOM
