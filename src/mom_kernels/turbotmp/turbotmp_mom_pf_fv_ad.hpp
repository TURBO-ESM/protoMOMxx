// SKILLS: 0.3.3
#pragma once
///
/// @file turbotmp_mom_pf_fv_ad.hpp
/// @brief The C mirror of the acceleration diagnostics filled by the finite volume pressure force,
///        shared by the extern "C" bridges (temporary turbotmp layer).
///
#include "turbotmp_bridge_c_types.h"

/// @brief Copies of the acceleration diagnostics that the finite volume pressure force
/// calculations fill, each allocated only if its accel_diag_ptrs counterpart is associated.
/// Field-for-field mirror of the Fortran `bind(C)` type `PF_FV_AD_C` -- order and types must not
/// change.
struct PF_FV_AD_C {
    struct RealArray_C sal_u;   ///< Zonal acceleration due to self-attraction and loading [L T-2 ~> m s-2]
    struct RealArray_C sal_v;   ///< Meridional acceleration due to self-attraction and loading
                                ///< [L T-2 ~> m s-2]
    struct RealArray_C tides_u; ///< Zonal acceleration due to astronomical tidal forcing [L T-2 ~> m s-2]
    struct RealArray_C tides_v; ///< Meridional acceleration due to astronomical tidal forcing
                                ///< [L T-2 ~> m s-2]
};
