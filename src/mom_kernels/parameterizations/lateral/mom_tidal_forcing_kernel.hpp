// SKILLS: 0.3.3
#pragma once
///
/// @file mom_tidal_forcing_kernel.hpp
/// @brief Per-point device primitives for the MOM6 tidal contributions to geopotential.
///
#include <AMReX_Gpu.H>
#include <AMReX_REAL.H>

namespace MOM {
using amrex::Real;

///
/// @brief Returns the contribution of one tidal constituent's astronomical forcing to the
///        geopotential height anomaly at one point.
///
/// @param amp_cosomegat The tidal amplitude times the cosine component of the phase [Z ~> m]
/// @param amp_sinomegat The tidal amplitude times the sine component of the phase [Z ~> m]
/// @param cos_struct    The cosine based structure associated with the astronomical forcing [nondim].
/// @param sin_struct    The sine based structure associated with the astronomical forcing [nondim].
/// @return A temporary field that adds cosines and sines [nondim]
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
Real calc_tidal_forcing_legacy_eq_point(Real const amp_cosomegat, Real const amp_sinomegat,
                                        Real const cos_struct, Real const sin_struct) noexcept
{
    return (amp_cosomegat*cos_struct + amp_sinomegat*sin_struct);
}

///
/// @brief Returns the contribution of one tidal constituent's self-attraction and loading, read
///        from the tidal input file, to the geopotential height anomaly at one point.
///
/// @param cosomegat   The cosine component of the phase [nondim]
/// @param sinomegat   The sine component of the phase [nondim]
/// @param ampsal      The amplitude of the SAL [Z ~> m].
/// @param cosphasesal The cosine of the phase of the self-attraction and loading amphidromes [nondim].
/// @param sinphasesal The sine of the phase of the self-attraction and loading amphidromes [nondim].
/// @return A temporary field that adds cosines and sines [nondim]
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
Real calc_tidal_forcing_legacy_sal_file_point(Real const cosomegat, Real const sinomegat, Real const ampsal,
                                              Real const cosphasesal, Real const sinphasesal) noexcept
{
    return ampsal * (cosomegat*cosphasesal + sinomegat*sinphasesal);
}

///
/// @brief Returns the contribution of one tidal constituent's self-attraction and loading from the
///        previous tidal solution to the geopotential height anomaly at one point.
///
/// @param cosomegat     The cosine component of the phase [nondim]
/// @param sinomegat     The sine component of the phase [nondim]
/// @param sal_scalar    The constant of proportionality between self-attraction and loading (SAL)
///                      geopotential anomaly and total geopotential geopotential anomalies [nondim].
/// @param amp_prev      The amplitude of the previous tidal solution [Z ~> m].
/// @param cosphase_prev The cosine of the phase of the amphidromes in the previous tidal
///                      solutions [nondim].
/// @param sinphase_prev The sine of the phase of the amphidromes in the previous tidal
///                      solutions [nondim].
/// @return A temporary field that adds cosines and sines [nondim]
///
AMREX_GPU_DEVICE AMREX_FORCE_INLINE
Real calc_tidal_forcing_legacy_sal_prev_point(Real const cosomegat, Real const sinomegat, Real const sal_scalar,
                                              Real const amp_prev, Real const cosphase_prev,
                                              Real const sinphase_prev) noexcept
{
    return -(sal_scalar * amp_prev * (cosomegat*cosphase_prev + sinomegat*sinphase_prev));
}

} // namespace MOM
