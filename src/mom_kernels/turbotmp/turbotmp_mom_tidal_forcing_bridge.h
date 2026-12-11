// SKILLS: 0.3.3
#pragma once
/// @file turbotmp_mom_tidal_forcing_bridge.h
/// @brief extern "C" bridge declarations between the MOM6 Fortran shims in
///        MOM_tidal_forcing and the AMReX kernels (temporary turbotmp layer).

#include <stdbool.h>

#include "turbotmp_bridge_c_types.h"

/// Defined in turbotmp_mom_tidal_opts.hpp -- field-for-field mirror of the Fortran
/// bind(C) type of the same name.
struct tidal_opts_CS_C;
/// @brief Alias letting C callers spell the tidal options without the `struct` keyword.
typedef struct tidal_opts_CS_C tidal_opts_CS_C;

#ifdef __cplusplus
extern "C" {
#endif

/// @brief Bridge for the MOM6 calc_tidal_forcing_legacy subroutine.
///
/// @param bxHface_HOST    h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param e_sal_HOST      The self-attraction and loading fields calculated previously used to
///                        initialized e_sal_tide [Z ~> m].
/// @param e_sal_tide_HOST The total geopotential height anomalies due to both SAL and tidal
///                        forcings [Z ~> m].
/// @param e_tide_eq_HOST  The geopotential height anomalies due to the equilibrium tides [Z ~> m].
/// @param e_tide_sal_HOST The geopotential height anomalies due to the tidal SAL [Z ~> m].
/// @param now             The relative time compared with the tidal reference [T ~> s]
/// @param tide_opts_HOST  The tidal options, constituent parameters and init-time fields
void turbotmp_calc_tidal_forcing_legacy_bridge(const Box_C* bxHface_HOST,
                                               const RealArray_C* e_sal_HOST,
                                               RealArray_C* e_sal_tide_HOST,
                                               RealArray_C* e_tide_eq_HOST,
                                               RealArray_C* e_tide_sal_HOST,
                                               const double now,
                                               const tidal_opts_CS_C* tide_opts_HOST);

#ifdef __cplusplus
}
#endif
