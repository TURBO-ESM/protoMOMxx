/// @file MOM_coms.cpp
/// @brief Implementation of the reproducing sums. The EFP arithmetic is
///        ported from MOM6's MOM_coms.F90 operation for operation; the
///        comments name the MOM6 routine each piece comes from. The sums
///        across PEs go through MOM_coms_infra, as in MOM6.

#include "MOM_coms.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <type_traits>

#include <AMReX_Gpu.H>
#include <AMReX_MFIter.H>
#include <AMReX_Reduce.H>

#include "MOM_fortran_format.hpp"
#include "MOM_logger.hpp"

namespace MOM {

namespace {

using Long = amrex::Long;
using Digits = EFP::Digits;

static_assert(sizeof(Long) == 8, "The EFP digits need 64-bit integers.");
static_assert(std::is_same_v<amrex::Real, double>,
              "The EFP arithmetic is MOM6's double-precision arithmetic.");

// The constants of MOM6's MOM_coms.
constexpr int accum_width = std::numeric_limits<std::int64_t>::digits;  // 63 bits
constexpr int prec_width = 46;  // The bits of each digit.
constexpr int guard_width = accum_width - prec_width;  // Bits reserved for carries.
// The most values that can be summed with no risk of a carry overflow.
constexpr int max_summands = 1 << guard_width;
constexpr Long prec = Long{1} << prec_width;  // The base of the digits, 2^46.
constexpr double I_prec = 0x1p-46;            // 1 / prec.
// The largest real with an EFP representation: pr(1)*real(huge(1_int64)).
// huge(1_int64) rounds to 2^63 as a double, so this is 2^155.
constexpr double max_efp_float = 0x1p92 * 9223372036854775807.0;

/// @brief The value of digit n (0-based), MOM6's pr(n+1): prec^2, prec, 1,
/// prec^-1, prec^-2, prec^-3.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE constexpr double pr(const int n) {
  switch (n) {
    case 0: return 0x1p92;
    case 1: return 0x1p46;
    case 2: return 1.0;
    case 3: return 0x1p-46;
    case 4: return 0x1p-92;
    default: return 0x1p-138;
  }
}

/// @brief 1 / pr(n), MOM6's I_pr(n+1).
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE constexpr double I_pr(const int n) {
  switch (n) {
    case 0: return 0x1p-92;
    case 1: return 0x1p-46;
    case 2: return 1.0;
    case 3: return 0x1p46;
    case 4: return 0x1p92;
    default: return 0x1p138;
  }
}

/// @brief The PE-count dependent limit of the first digit that is safe from
/// overflows in sums across PEs. MOM6's prec_error.
Long prec_error_for_PEs() {
  const int npes = num_PEs();
  if (npes > max_summands) {
    logger::fatal("reproducing_sum: Too many processors are being used for the value of "
                  "prec.  Reduce prec to (2^63-1)/num_PEs.");
  }
  return std::numeric_limits<Long>::max() / npes;
}

/// @brief Decompose one real into its signed contributions to the six
/// digits. MOM6's efp_decompose.
/// @param r The real number [a].
/// @param e The contributions to the digits.
/// @param rmag abs(r), or 0 if r is a NaN [a].
/// @param is_nan 1 if r is a NaN, 0 otherwise.
/// @param is_ovf 1 if abs(r) has no EFP representation, 0 otherwise.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void efp_decompose(const double r, Long e[efp_digits],
                                                            double &rmag, int &is_nan,
                                                            int &is_ovf) {
  for (int n = 0; n < efp_digits; ++n) e[n] = 0;
  rmag = 0.0;
  is_nan = 0;
  is_ovf = 0;

  // True only for a NaN, as MOM6's ((r >= 1e30) .eqv. (r < 1e30)).
  if ((r >= 1e30) == (r < 1e30)) {
    is_nan = 1;
    return;
  }

  const Long sgn = (r < 0.0) ? -1 : 1;
  double rs = std::abs(r);
  rmag = rs;

  // MOM6 tests rs > max_efp_float. At exactly max_efp_float the first digit
  // would be 2^63, which does not fit in an int64, so that value counts as
  // an overflow here too. No smaller value is affected.
  if (!(rs < max_efp_float)) {
    is_ovf = 1;
    return;
  }

  for (int n = 0; n < efp_digits; ++n) {
    const Long ival = static_cast<Long>(rs * I_pr(n));
    rs = rs - static_cast<double>(ival) * pr(n);
    e[n] = sgn * ival;
  }
}

/// @brief Carry the overflow of each digit into the next more significant
/// one, without changing the value. MOM6's carry_overflow.
/// @param v The digits.
/// @param prec_error The limit of the first digit.
/// @return True if the first digit exceeds prec_error.
bool carry_overflow(Digits &v, const Long prec_error) {
  for (int i = efp_digits - 1; i >= 1; --i) {
    if (std::llabs(v[i]) >= prec) {
      // A default (32-bit) integer in MOM6.
      const int num_carry = static_cast<int>(static_cast<double>(v[i]) * I_prec);
      v[i] = v[i] - Long{num_carry} * prec;
      v[i - 1] = v[i - 1] + num_carry;
    }
  }
  return std::llabs(v[0]) > prec_error;
}

/// @brief Carry the overflows, then give every digit the sign of the value,
/// without changing it. This is the canonical form: one value has one set
/// of regularized digits. MOM6's regularize_ints.
/// @param v The digits.
void regularize_ints(Digits &v) {
  for (int i = efp_digits - 1; i >= 1; --i) {
    if (std::llabs(v[i]) >= prec) {
      const int num_carry = static_cast<int>(static_cast<double>(v[i]) * I_prec);
      v[i] = v[i] - Long{num_carry} * prec;
      v[i - 1] = v[i - 1] + num_carry;
    }
  }

  // The sign of the value is the sign of its first nonzero digit.
  bool positive = true;
  for (int i = 0; i < efp_digits; ++i) {
    if (std::llabs(v[i]) > 0) {
      if (v[i] < 0) positive = false;
      break;
    }
  }

  if (positive) {
    for (int i = efp_digits - 1; i >= 1; --i) {
      if (v[i] < 0) {
        v[i] = v[i] + prec;
        v[i - 1] = v[i - 1] - 1;
      }
    }
  } else {
    for (int i = efp_digits - 1; i >= 1; --i) {
      if (v[i] > 0) {
        v[i] = v[i] - prec;
        v[i - 1] = v[i - 1] + 1;
      }
    }
  }
}

/// @brief Add the digits of one EFP number to another's. MOM6's
/// increment_ints.
/// @param sum The digits being incremented.
/// @param b The digits being added.
/// @param limit The limit of the first digit: prec, or the PE-count
///        dependent prec_error.
/// @return True if the first digit of the sum exceeds limit. MOM6 records
///         this in its module-wide overflow flag.
bool increment_ints(Digits &sum, const Digits &b, const Long limit = prec) {
  for (int i = efp_digits - 1; i >= 1; --i) {
    sum[i] = sum[i] + b[i];
    // Carry the local overflow.
    if (sum[i] > prec) {
      sum[i] = sum[i] - prec;
      sum[i - 1] = sum[i - 1] + 1;
    } else if (sum[i] < -prec) {
      sum[i] = sum[i] + prec;
      sum[i - 1] = sum[i - 1] - 1;
    }
  }
  sum[0] = sum[0] + b[0];
  return std::llabs(sum[0]) > limit;
}

/// @brief The real number for a set of digits. MOM6's ints_to_real.
double ints_to_real(const Digits &v) {
  double r = 0.0;
  for (int i = 0; i < efp_digits; ++i) {
    r = r + pr(i) * static_cast<double>(v[i]);
  }
  return r;
}

/// @brief The running state of a reproducing sum over several blocks.
struct SumFlags {
  double max_mag = 0.0;   ///< The largest magnitude summed so far [a].
  bool nan = false;       ///< True if a NaN was found.
  bool overflow = false;  ///< True if a value or a sum overflowed.
};

/// @brief Sum one block of a field in EFP form. The inner loop of MOM6's
/// increment_block_ints.
/// @param a The field.
/// @param bx The block, at most max_summands - 2 points, so that the
///        digits cannot overflow.
/// @param flags The running state, updated with this block.
/// @return The digits of the block's sum, not yet carried.
Digits sum_block(const amrex::Array4<const amrex::Real> &a, const amrex::Box &bx,
                 SumFlags &flags) {
  using amrex::ReduceOpMax;
  using amrex::ReduceOpSum;
  amrex::ReduceOps<ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum, ReduceOpSum,
                   ReduceOpMax, ReduceOpMax, ReduceOpMax>
      reduce_op;
  amrex::ReduceData<Long, Long, Long, Long, Long, Long, double, int, int> reduce_data(reduce_op);
  using ReduceTuple = typename decltype(reduce_data)::Type;

  reduce_op.eval(bx, reduce_data, [=] AMREX_GPU_DEVICE(int i, int j, int k) -> ReduceTuple {
    Long e[efp_digits];
    double rmag = 0.0;
    int is_nan = 0, is_ovf = 0;
    efp_decompose(a(i, j, k), e, rmag, is_nan, is_ovf);
    return {e[0], e[1], e[2], e[3], e[4], e[5], rmag, is_nan, is_ovf};
  });

  const ReduceTuple r = reduce_data.value(reduce_op);
  const Digits block_sum{static_cast<std::int64_t>(amrex::get<0>(r)),
                         static_cast<std::int64_t>(amrex::get<1>(r)),
                         static_cast<std::int64_t>(amrex::get<2>(r)),
                         static_cast<std::int64_t>(amrex::get<3>(r)),
                         static_cast<std::int64_t>(amrex::get<4>(r)),
                         static_cast<std::int64_t>(amrex::get<5>(r))};
  flags.max_mag = std::max(flags.max_mag, amrex::get<6>(r));
  if (amrex::get<7>(r) != 0) flags.nan = true;
  if (amrex::get<8>(r) != 0) flags.overflow = true;
  return block_sum;
}

/// @brief Add one layer of one box of a field to an EFP sum. MOM6's
/// increment_block_ints.
///
/// MOM6 calls this once per layer over each PE's whole compute domain. Here
/// it is called once per box and layer, since a PE can hold several boxes.
/// The carries between the calls do not change the value, and the final
/// regularized digits depend only on the value, so the sum is the same.
///
/// MOM6 keeps the signed largest term, but uses only its magnitude, so only
/// the magnitude is kept here.
/// @param a The field.
/// @param box The box's cells in one layer.
/// @param ints_sum The digits being incremented.
/// @param flags The running state.
/// @param prec_error The limit of the first digit.
void increment_block_ints(const amrex::Array4<const amrex::Real> &a, const amrex::Box &box,
                          Digits &ints_sum, SumFlags &flags, const Long prec_error) {
  // Leave room for the cumulative sums of array_sum and ints_sum.
  const int max_sum_count = max_summands - 2;

  const int is = box.smallEnd(0), js = box.smallEnd(1), k = box.smallEnd(2);
  const int ni = box.length(0);
  const int nj = box.length(1);

  // Split the box into blocks of at most max_sum_count points.
  const int niblocks = (ni + max_sum_count - 1) / max_sum_count;
  const int isize_max = (ni + niblocks - 1) / niblocks;
  const int jsize = max_sum_count / isize_max;
  const int njblocks = (nj + jsize - 1) / jsize;
  const int nblocks = niblocks * njblocks;

  if (nblocks > max_sum_count) {
    logger::fatal("reproducing sum: Number of blocks exceeds summmation carry limit.");
  }

  Digits array_sum{};
  for (int jb = 1; jb <= njblocks; ++jb) {
    for (int ib = 1; ib <= niblocks; ++ib) {
      const int jbs = js + ((jb - 1) * nj) / njblocks;
      const int jbe = js + (jb * nj) / njblocks - 1;
      const int ibs = is + ((ib - 1) * ni) / niblocks;
      const int ibe = is + (ib * ni) / niblocks - 1;

      const Digits block_sum =
          sum_block(a, amrex::Box(amrex::IntVect(ibs, jbs, k), amrex::IntVect(ibe, jbe, k)), flags);
      for (int n = 0; n < efp_digits; ++n) array_sum[n] = array_sum[n] + block_sum[n];

      // Carry between blocks. ints_sum carries after the last one.
      const int b = (jb - 1) * niblocks + ib;
      if (b < nblocks && carry_overflow(array_sum, prec_error)) flags.overflow = true;
    }
  }

  for (int n = 0; n < efp_digits; ++n) ints_sum[n] = ints_sum[n] + array_sum[n];
  if (carry_overflow(ints_sum, prec_error)) flags.overflow = true;
}

} // namespace

EFP operator+(const EFP &a, const EFP &b) {
  // MOM6 records an overflow of the result in a module flag that the sums
  // in this file do not read, so it is not kept here.
  Digits v = a.v_;
  (void)increment_ints(v, b.v_);
  return EFP(v);
}

EFP operator-(const EFP &a, const EFP &b) {
  Digits v{};
  for (int i = 0; i < efp_digits; ++i) v[i] = -1 * b.v_[i];
  (void)increment_ints(v, a.v_);
  return EFP(v);
}

EFP real_to_EFP(const double val) {
  // MOM6's real_to_ints with its overflow argument present.
  // MOM6 returns zero for a NaN without an error. A NaN is fatal here,
  // since a silent zero would hide it.
  if ((val >= 1e30) == (val < 1e30)) {
    logger::fatal("NaN in real_to_EFP conversion.");
  }

  double rs = std::abs(val);
  if (!(rs < static_cast<double>(prec) * pr(0))) {
    logger::fatal("Overflow in real_to_EFP conversion of ", fortran_format::es(val, 13, 5));
  }

  const Long sgn = (val < 0.0) ? -1 : 1;
  Digits v{};
  for (int i = 0; i < efp_digits; ++i) {
    const Long ival = static_cast<Long>(rs * I_pr(i));
    rs = rs - static_cast<double>(ival) * pr(i);
    v[i] = sgn * ival;
  }
  return EFP(v);
}

double EFP_to_real(const EFP &efp) {
  Digits v = efp.digits();
  regularize_ints(v);
  return ints_to_real(v);
}

void EFP_sum_across_PEs(EFP &efp) {
  const Long prec_error = prec_error_for_PEs();

  amrex::Vector<Long> ints(efp_digits);
  for (int n = 0; n < efp_digits; ++n) ints[n] = efp.digits()[n];
  sum_across_PEs(ints);

  Digits v{};
  for (int n = 0; n < efp_digits; ++n) v[n] = ints[n];
  const bool overflow = carry_overflow(v, prec_error);
  efp = EFP(v);

  if (overflow) {
    logger::warning("EFP_val_sum_across_PEs error val was ",
                    fortran_format::es(EFP_to_real(efp), 12, 6), ", prec_error = ",
                    fortran_format::es(static_cast<double>(prec_error), 12, 6));
    logger::fatal("Overflow in EFP_val_sum_across_PEs.");
  }
}

ReproducingSum reproducing_sum(const amrex::MultiFab &mf) {
  if (!mf.ixType().cellCentered()) {
    logger::fatal("reproducing_sum: the field must be at h points.");
  }
  if (mf.nComp() != 1) {
    logger::fatal("reproducing_sum: the field has ", mf.nComp(), " components, not 1.");
  }

  const Long prec_error = prec_error_for_PEs();

  // The layers are the k levels of the field.
  const amrex::Box whole = mf.boxArray().minimalBox();
  const int klo = whole.smallEnd(2);
  const int nk = whole.length(2);

  std::vector<Digits> ints_sums(nk, Digits{});
  SumFlags flags;

  for (amrex::MFIter mfi(mf); mfi.isValid(); ++mfi) {
    const amrex::Box bx = mfi.validbox();
    const amrex::Array4<const amrex::Real> a = mf.const_array(mfi);
    for (int k = bx.smallEnd(2); k <= bx.bigEnd(2); ++k) {
      amrex::Box layer = bx;
      layer.setSmall(2, k);
      layer.setBig(2, k);
      increment_block_ints(a, layer, ints_sums[k - klo], flags, prec_error);
    }
  }

  const bool conversion_overflow =
      std::abs(flags.max_mag) >= static_cast<double>(prec_error) * pr(0);

  // One collective sum for all the layers, followed by the counts of the PEs
  // that found a NaN, a value too large to convert, or an overflow. MOM6
  // stops on the PE that finds one, since its FATAL aborts the whole run,
  // and so does logger::fatal. The errors are still summed with the layers,
  // at no extra cost, so every PE reports the same error, and so the tests,
  // whose fatal handler throws instead, throw on every PE: a PE that threw
  // alone would leave the others waiting in this collective.
  constexpr int n_flags = 3;
  const int n_sums = nk * efp_digits;
  amrex::Vector<Long> buffer(n_sums + n_flags);
  for (int k = 0; k < nk; ++k) {
    for (int n = 0; n < efp_digits; ++n) buffer[k * efp_digits + n] = ints_sums[k][n];
  }
  buffer[n_sums + 0] = flags.nan ? 1 : 0;
  buffer[n_sums + 1] = conversion_overflow ? 1 : 0;
  buffer[n_sums + 2] = flags.overflow ? 1 : 0;
  sum_across_PEs(buffer);

  if (buffer[n_sums + 0] > 0) logger::fatal("NaN in input field of reproducing_sum(_3d).");
  if (buffer[n_sums + 1] > 0) {
    // Every PE takes this branch, so the largest magnitude can be gathered.
    amrex::Vector<amrex::Real> max_mag{std::abs(flags.max_mag)};
    max_across_PEs(max_mag);
    logger::fatal("Overflow in reproducing_sum(_3d) conversion of ",
                  fortran_format::es(max_mag[0], 13, 5));
  }
  if (buffer[n_sums + 2] > 0) logger::fatal("Overflow in reproducing_sum(_3d).");

  for (int k = 0; k < nk; ++k) {
    for (int n = 0; n < efp_digits; ++n) ints_sums[k][n] = buffer[k * efp_digits + n];
  }

  ReproducingSum result;
  result.sums.resize(nk);
  for (int k = 0; k < nk; ++k) {
    regularize_ints(ints_sums[k]);
    const double val = ints_to_real(ints_sums[k]);
    result.sums[k] = val;
    result.sum = result.sum + val;
  }

  Digits efp_sum{};
  for (int k = 0; k < nk; ++k) (void)increment_ints(efp_sum, ints_sums[k]);
  result.efp_sum = EFP(efp_sum);

  return result;
}

} // namespace MOM
