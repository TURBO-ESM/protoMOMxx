// SKILLS: 0.3.3
///
/// @file mom_tidal_forcing.cpp
/// @brief Box-level AMReX kernels for the MOM6 tidal contributions to geopotential.
///
#include <cmath>

#include <AMReX.H>
#include <AMReX_Array.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>

#include "mom_tidal_forcing.hpp"
#include "mom_tidal_forcing_kernel.hpp"

using namespace amrex;
using namespace amrex::literals;

namespace MOM {

void calc_tidal_forcing_legacy(const Box& bxHface,
                               Array4<const Real> const& e_sal,
                               Array4<Real>       const& e_sal_tide,
                               Array4<Real>       const& e_tide_eq,
                               Array4<Real>       const& e_tide_sal,
                               const Real now,
                               const bool use_tidal_sal_file,
                               const bool use_tidal_sal_prev,
                               const Real sal_scalar,
                               const int nc,
                               const Real* freq,
                               const Real* phase0,
                               const Real* amp,
                               const Real* love_no,
                               const int* tide_struct,
                               const Real* tide_fn,
                               const Real* tide_un,
                               Array4<const Real> const& sin_struct,
                               Array4<const Real> const& cos_struct,
                               Array4<const Real> const& cosphasesal,
                               Array4<const Real> const& sinphasesal,
                               Array4<const Real> const& ampsal,
                               Array4<const Real> const& cosphase_prev,
                               Array4<const Real> const& sinphase_prev,
                               Array4<const Real> const& amp_prev)
{
    BL_PROFILE("calc_tidal_forcing_legacy");

    const Box hface_2d(IntVect(bxHface.smallEnd(0), bxHface.smallEnd(1), 0),
                       IntVect(bxHface.bigEnd(0),   bxHface.bigEnd(1),   0));

    FArrayBox(e_sal_tide).setVal<RunOn::Device>(0.0_rt, hface_2d);
    FArrayBox(e_tide_eq).setVal<RunOn::Device>(0.0_rt, hface_2d);
    FArrayBox(e_tide_sal).setVal<RunOn::Device>(0.0_rt, hface_2d);

    if (nc == 0) {
        return;
    }

    FArrayBox(e_sal_tide).copy<RunOn::Device>(FArrayBox(e_sal), hface_2d);

    /// The encoded spatial structure of each constituent
    GpuArray<int, MAX_CONSTITUENTS> m{};
    /// The tidal amplitudes times the cosine component of the phase [Z ~> m]
    GpuArray<Real, MAX_CONSTITUENTS> amp_cosomegat{};
    /// The tidal amplitudes times the sine component of the phase [Z ~> m]
    GpuArray<Real, MAX_CONSTITUENTS> amp_sinomegat{};
    /// The cosine component of the phase [nondim]
    GpuArray<Real, MAX_CONSTITUENTS> cosomegat{};
    /// The sine component of the phase [nondim]
    GpuArray<Real, MAX_CONSTITUENTS> sinomegat{};

    for (int c = 0; c < nc; ++c) {
        m[c] = tide_struct[c] - 1;
        amp_cosomegat[c] = amp[c]*love_no[c]*tide_fn[c] *
                           std::cos(freq[c]*now + (phase0[c] + tide_un[c]));
        amp_sinomegat[c] = amp[c]*love_no[c]*tide_fn[c] *
                           std::sin(freq[c]*now + (phase0[c] + tide_un[c]));
        cosomegat[c] = tide_fn[c] * std::cos(freq[c]*now + (phase0[c] + tide_un[c]));
        sinomegat[c] = tide_fn[c] * std::sin(freq[c]*now + (phase0[c] + tide_un[c]));
    }

    ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        for (int c = 0; c < nc; ++c) {
            /// A temporary field that adds cosines and sines [nondim]
            const Real amp_cossin = calc_tidal_forcing_legacy_eq_point(amp_cosomegat[c], amp_sinomegat[c],
                                                                       cos_struct(i,j,m[c]), sin_struct(i,j,m[c]));
            e_sal_tide(i,j,0) = e_sal_tide(i,j,0) + amp_cossin;
            e_tide_eq(i,j,0) = e_tide_eq(i,j,0) + amp_cossin;
        }
    });

    if (use_tidal_sal_file) {
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            for (int c = 0; c < nc; ++c) {
                /// A temporary field that adds cosines and sines [nondim]
                const Real amp_cossin = calc_tidal_forcing_legacy_sal_file_point(cosomegat[c], sinomegat[c],
                                                                                 ampsal(i,j,c), cosphasesal(i,j,c),
                                                                                 sinphasesal(i,j,c));
                e_sal_tide(i,j,0) = e_sal_tide(i,j,0) + amp_cossin;
                e_tide_sal(i,j,0) = e_tide_sal(i,j,0) + amp_cossin;
            }
        });
    }

    if (use_tidal_sal_prev) {
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            for (int c = 0; c < nc; ++c) {
                /// A temporary field that adds cosines and sines [nondim]
                const Real amp_cossin = calc_tidal_forcing_legacy_sal_prev_point(cosomegat[c], sinomegat[c],
                                                                                 sal_scalar, amp_prev(i,j,c),
                                                                                 cosphase_prev(i,j,c),
                                                                                 sinphase_prev(i,j,c));
                e_sal_tide(i,j,0) = e_sal_tide(i,j,0) + amp_cossin;
                e_tide_sal(i,j,0) = e_tide_sal(i,j,0) + amp_cossin;
            }
        });
    }
}

} // namespace MOM
