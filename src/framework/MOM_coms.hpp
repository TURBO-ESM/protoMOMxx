#pragma once
/// @file MOM_coms.hpp
/// @brief The reproducing sums of extended fixed point (EFP) numbers, and the
///        plain reductions across PEs of MOM_coms_infra. The analogue of
///        MOM6's MOM_coms.
///
/// As in MOM6, the reproducing sum is implemented here, not in the
/// infrastructure: it needs only the plain integer sums of MOM_coms_infra
/// (config_src/infra), which wraps TIM as MOM6's wraps FMS. This header
/// includes MOM_coms_infra.hpp, as MOM6's MOM_coms re-exports
/// MOM_coms_infra's routines.
///
/// The reproducing sum converts each value into six 64-bit integers, adds
/// the integers, and converts the total back to a real number (Hallberg &
/// Adcroft, 2014, Parallel Computing, doi:10.1016/j.parco.2014.04.007).
/// Integer addition is exact and associative, so the sum does not depend on
/// the order of the additions, and so on the domain decomposition or the
/// number of PEs. The arithmetic is MOM6's, operation for operation, so the
/// sums match MOM6's bit for bit (DESIGN.md §5).
///
/// MOM6 keeps the overflow and NaN flags of these sums in module variables.
/// Here they are local to each call, so the functions hold no state.
///
/// todo: DESIGN.md §5 asks for a reduction service with a reproducing and a
///       fast version behind one interface. Only the reproducing version
///       exists so far.

#include <array>
#include <cstdint>
#include <vector>

#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include "MOM_coms_infra.hpp"

namespace MOM {

/// The number of 64-bit integers ("digits", each in base 2^46) that make up
/// an EFP number. MOM6's efp_digits.
inline constexpr int efp_digits = 6;

/// @brief An extended fixed point number: a real number held as six 64-bit
/// integers, so that sums of them are exact. The analogue of MOM6's EFP_type.
///
/// The digits need not be in a canonical form: digits of either sign and
/// above the base can stand for the same value. EFP_to_real puts them into
/// the canonical form before it converts them.
class EFP {
public:
  /// The digits, most significant first.
  using Digits = std::array<std::int64_t, efp_digits>;

  /// @brief Zero.
  constexpr EFP() = default;

  /// @brief An EFP number with the given digits.
  /// @param v The digits, most significant first.
  constexpr explicit EFP(const Digits &v) : v_(v) {}

  /// @brief The digits, most significant first.
  /// @return The digits.
  const Digits &digits() const { return v_; }

  /// @brief The sum of two EFP numbers. MOM6's EFP_plus.
  /// @param a The first number.
  /// @param b The second number.
  /// @return a + b.
  friend EFP operator+(const EFP &a, const EFP &b);

  /// @brief The difference of two EFP numbers. MOM6's EFP_minus.
  /// @param a The first number.
  /// @param b The number subtracted from a.
  /// @return a - b.
  friend EFP operator-(const EFP &a, const EFP &b);

private:
  Digits v_{};  ///< The digits, most significant first.
};

/// @brief The EFP number for a real number. MOM6's real_to_EFP.
/// @param val The real number [a].
/// @return The EFP number.
/// @throws logger::FatalError if val is too large to be represented.
EFP real_to_EFP(double val);

/// @brief The real number for an EFP number. MOM6's EFP_to_real, which
/// regularizes its argument in place. Regularizing does not change the
/// value, so here it is done on a copy.
/// @param efp The EFP number.
/// @return The real number [a].
double EFP_to_real(const EFP &efp);

/// @brief Sum an EFP number across all PEs, in place. MOM6's
/// EFP_val_sum_across_PEs. A collective call.
/// @param efp The number. On return, the sum over all PEs.
/// @throws logger::FatalError on an overflow.
void EFP_sum_across_PEs(EFP &efp);

/// @brief The result of a reproducing sum of a 3-D field.
struct ReproducingSum {
  double sum = 0.0;          ///< The sum over all points and layers [a].
  std::vector<double> sums;  ///< The sums of the layers, top first [a].
  EFP efp_sum;               ///< The sum over all points and layers, as an EFP number [a].
};

/// @brief The reproducing sum of a field over the computational domain,
/// layer by layer. MOM6's reproducing_sum(_3d) with its sums and EFP_sum
/// arguments present, over the compute domain (isr:ier, jsr:jer). A
/// collective call.
///
/// The total is the sum of the layer sums in floating point, from the top
/// layer down, as in MOM6. The sums do not depend on how the domain is
/// split into boxes, so they reproduce across PE counts and layouts.
///
/// MOM6's unscale argument is left out: it undoes MOM6's unit scaling, and
/// protoMOMxx has none.
/// @param mf The field: cell-centered with one component. Only its valid
///        boxes are summed, not its ghost cells. Each k level is one layer.
/// @return The total, the layer sums and the EFP total.
/// @throws logger::FatalError if the field is not cell-centered or has more
///         than one component, if there are too many PEs for the
///         precision, or on a NaN or an overflow, when the tests' fatal
///         handler is installed (otherwise these stop the run). A NaN or an
///         overflow on any PE is fatal on every PE.
ReproducingSum reproducing_sum(const amrex::MultiFab &mf);

} // namespace MOM
