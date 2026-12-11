// SKILLS: 0.3.3
#pragma once
///
/// @file mom_intrinsic_functions_kernel.hpp
/// @brief Pointwise device ports of the MOM6 MOM_intrinsic_functions module: intrinsic functions
///        that are used by MOM but are not supported by some compilers.
///
#include <AMReX_GpuQualifiers.H>
#include <AMReX_REAL.H>

#include <cstdint>
#include <cstring>

namespace MOM {
using amrex::Real;

/// The double precision exponent offset
constexpr std::int64_t intrinsic_bias = 1023;
/// Position of sign bit
constexpr int intrinsic_signbit = 63;
/// Bit size of exponent
constexpr int intrinsic_explen = 11;
/// Position of lowest exponent bit
constexpr int intrinsic_expbit = intrinsic_signbit - intrinsic_explen;
/// Length of fractional part
constexpr int intrinsic_fraclen = intrinsic_expbit;

///
/// @brief Returns the cube root of a real argument at roundoff accuracy, in a form that works
///        properly with rescaling of the argument by integer powers of 8.  If the argument is a
///        NaN, a NaN is returned.
///
/// @param a   The number to be rescaled for cube-root computation [A3]
/// @param x   The rescaled value of `a` in the range [0.125, 1) [B3]
/// @param e_r The integral component of the cube-root exponent of `a`.
/// @param s_a Sign bit of `a`.  A nonzero value indicates negative sign.
///
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
void rescale_cbrt_point(Real const a, Real& x, std::int64_t& e_r, std::int64_t& s_a) noexcept
{
    static_assert(sizeof(Real) == sizeof(std::uint64_t), "rescale_cbrt_point requires double precision");

    /// Floating point integer representation of `a`
    std::uint64_t xb;
    std::memcpy(&xb, &a, sizeof(xb));

    // Pack bits of a into xb and extract its exponent and sign.
    s_a = static_cast<std::int64_t>((xb >> intrinsic_signbit) & 1u);
    /// Exponent of `a`
    const std::int64_t e_a = static_cast<std::int64_t>((xb >> intrinsic_expbit) &
                                                       ((std::uint64_t(1) << intrinsic_explen) - 1u))
                             - intrinsic_bias;

    // The floating-point form of `a` with exponent `e` is
    //
    //   a = s * (1 + m) * 2**e
    //
    // where (1+m) is in [1,2).  We want to split 2**e so that (1+m) is rescaled to
    // the range [0.125, 1); that is, [2**-3, 2**0).
    //
    // First decompose the exponent `e` into quotient-remainder form:
    //
    //   e = 3*floor(e/3) + modulo(e,3)
    //
    // Since modulo(e,3) is in {0,1,2}, the second term of the following expression is
    // in {-3,-2,-1}.
    //
    //   e = 3 * (floor(e/3) + 1) + (modulo(e,3) - 3).
    //
    // Here, (modulo(e,3) - 3) is in the range [2**-3, 1) and holds the
    // floating-point exponent of `x`.
    //
    // Integer division is round-to-zero.  To convert to floor division,
    // we use the sign of e to shift negative values downward.
    //
    //   floor(e/3) = (e + sign(1,e) - 1) / 3
    //
    // floor(e/3) + 1 reduces to the form below.  This is what we call the integral
    // cube-root of `a` in the description above.
    e_r = (e_a + ((e_a >= 0) ? std::int64_t(1) : std::int64_t(-1)) + 2) / 3;

    // The remainder is computed as r = n - 3*q.
    /// Exponent of `x`
    const std::int64_t e_x = e_a - e_r * 3;

    // Insert the new 11-bit exponent into xb and write to x and extend the
    // bitcount to 12, so that the sign bit is zero and x is always positive.
    /// The bits written by the new exponent
    constexpr std::uint64_t field_mask = ((std::uint64_t(1) << (intrinsic_explen + 1)) - 1u);
    xb = (xb & ~(field_mask << intrinsic_fraclen)) |
         ((static_cast<std::uint64_t>(e_x + intrinsic_bias) & field_mask) << intrinsic_fraclen);
    std::memcpy(&x, &xb, sizeof(xb));
}

///
/// @brief Undo the rescaling of a real number back to its original base.
///
/// @param x   The rescaled value which is to be restored in ambiguous units [B]
/// @param e_a Exponent of the unscaled value
/// @param s_a Sign bit of the unscaled value
/// @return Restored value with the corrected exponent and sign in arbitrary units [A]
///
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real descale_point(Real const x, std::int64_t const e_a, std::int64_t const s_a) noexcept
{
    /// Bit-packed real number into integer form
    std::uint64_t xb;
    std::memcpy(&xb, &x, sizeof(xb));

    // Apply the corrected exponent and sign to x.
    /// Biased exponent of x
    constexpr std::uint64_t exp_mask = ((std::uint64_t(1) << intrinsic_explen) - 1u);
    const std::int64_t e_x = static_cast<std::int64_t>((xb >> intrinsic_expbit) & exp_mask);
    xb = (xb & ~(exp_mask << intrinsic_expbit)) |
         ((static_cast<std::uint64_t>(e_a + e_x) & exp_mask) << intrinsic_expbit);
    xb = (xb & ~(std::uint64_t(1) << intrinsic_signbit)) |
         ((static_cast<std::uint64_t>(s_a) & 1u) << intrinsic_signbit);
    /// Restored value with the corrected exponent and sign in arbitrary units [A]
    Real a;
    std::memcpy(&a, &xb, sizeof(xb));
    return a;
}

///
/// @brief Returns the cube root of a real argument at roundoff accuracy, in a form that works
///        properly with rescaling of the argument by integer powers of 8.  If the argument is a
///        NaN, a NaN is returned.
///
/// @param x The argument of cuberoot in arbitrary units cubed [A3]
/// @return The real cube root of x in arbitrary units [A]
///
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
Real cuberoot_point(Real const x) noexcept
{
    using namespace amrex::literals;

    /// The real cube root of x in arbitrary units [A]
    Real root;

    if ((x >= 0.0_rt) == (x <= 0.0_rt)) {
        // Return 0 for an input of 0, or NaN for a NaN input.
        root = x;
    } else {
        /// The absolute value of x rescaled by an integer power of 8 to put it into
        /// the range from 0.125 < asx <= 1.0, in ambiguous units cubed [B3]
        Real asx;
        std::int64_t e_x;
        std::int64_t s_x;
        rescale_cbrt_point(x, asx, e_x, s_x);

        //   Iteratively determine root_asx = asx**1/3 using Halley's method and then Newton's method,
        // noting that Halley's method onverges monotonically and needs no bounding.  Halley's method is
        // slightly more complicated that Newton's method, but converges in a third fewer iterations.
        //   Keeping the estimates in a fractional form Root = num / den allows this calculation with
        // no real divisions during the iterations before doing a single real division at the end,
        // and it is therefore more computationally efficient.

        // This first estimate gives the same magnitude of errors for 0.125 and 1.0 after two iterations.
        // The first iteration is applied explicitly.
        /// Initial value of the iterative solver. [B C]
        const Real r0 = 0.707106_rt;
        /// r0 cubed [B3 C3]
        const Real r0_3 = r0 * r0 * r0;
        /// The numerator of an expression for the evolving estimate of the cube root of asx
        /// in arbitrary units that can grow or shrink with each iteration [B C]
        Real num = r0 * (r0_3 + 2.0_rt * asx);
        /// The denominator of an expression for the evolving estimate of the cube root of asx
        /// in arbitrary units that can grow or shrink with each iteration [C]
        Real den = 2.0_rt * r0_3 + asx;

        for (int itt = 1; itt <= 2; ++itt) {
            // Halley's method iterates estimates as Root = Root * (Root**3 + 2.*asx) / (2.*Root**3 + asx).
            /// The numerator of an expression for the previous iteration of the evolving estimate
            /// of the cube root of asx in arbitrary units that can grow or shrink with each iteration [B D]
            const Real num_prev = num;
            /// The denominator of an expression for the previous iteration of the evolving estimate of
            /// the cube root of asx in arbitrary units that can grow or shrink with each iteration [D]
            const Real den_prev = den;

            // Pre-compute these as integer powers, to avoid `pow()`-like intrinsics.
            /// num_prev cubed  [B3 D3]
            const Real np_3 = num_prev * num_prev * num_prev;
            /// den_prev cubed  [C3]
            const Real dp_3 = den_prev * den_prev * den_prev;

            num = num_prev * (np_3 + 2.0_rt * asx * dp_3);
            den = den_prev * (2.0_rt * np_3 + asx * dp_3);
            // Equivalent to:  root_asx = root_asx * (root_asx**3 + 2.*asx) / (2.*root_asx**3 + asx)
        }
        // At this point the error in root_asx is better than 1 part in 3e14.
        /// The cube root of asx [B]
        Real root_asx = num / den;

        // One final iteration with Newton's method polishes up the root and gives a solution
        // that is within the last bit of the true solution.
        /// root_asx cubed [B3]
        const Real ra_3 = root_asx * root_asx * root_asx;
        root_asx = root_asx - (ra_3 - asx) / (3.0_rt * (root_asx * root_asx));

        root = descale_point(root_asx, e_x, s_x);
    }
    return root;
}

} // namespace MOM
