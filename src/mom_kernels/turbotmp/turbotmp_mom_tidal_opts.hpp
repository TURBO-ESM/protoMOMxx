// SKILLS: 0.3.3
#pragma once
///
/// @file turbotmp_mom_tidal_opts.hpp
/// @brief The C mirror of the tidal options used within the PressureForce call tree, shared by the
///        extern "C" bridges (temporary turbotmp layer).
///
#include "mom_tidal_forcing.hpp"
#include "turbotmp_bridge_c_types.h"

/// @brief The options, constituent parameters and init-time fields read by
/// calc_tidal_forcing_legacy. Field-for-field mirror of the Fortran `bind(C)` type
/// `tidal_opts_CS_C` -- order and types must not change.
struct tidal_opts_CS_C {
    bool   use_tidal_sal_file;                   ///< If true, Read the tidal self-attraction
                                                 ///< and loading from input files, specified
                                                 ///< by TIDAL_INPUT_FILE.
    bool   use_tidal_sal_prev;                   ///< If true, use the SAL from the previous
                                                 ///< iteration of the tides to facilitate convergence.
    double sal_scalar;                           ///< The constant of proportionality between
                                                 ///< self-attraction and loading (SAL) geopotential
                                                 ///< anomaly and total geopotential geopotential
                                                 ///< anomalies. This is only used if
                                                 ///< USE_PREVIOUS_TIDES is true. [nondim].
    int    nc;                                   ///< The number of tidal constituents in use.
    double freq[MOM::MAX_CONSTITUENTS];          ///< The frequency of a tidal constituent
                                                 ///< [rad T-1 ~> rad s-1].
    double phase0[MOM::MAX_CONSTITUENTS];        ///< The phase of a tidal constituent at time 0 [rad].
    double amp[MOM::MAX_CONSTITUENTS];           ///< The amplitude of a tidal constituent at time 0
                                                 ///< [Z ~> m].
    double love_no[MOM::MAX_CONSTITUENTS];       ///< The Love number of a tidal constituent at time 0
                                                 ///< [nondim].
    int    tide_struct[MOM::MAX_CONSTITUENTS];   ///< An encoded spatial structure for each constituent
    struct RealArray_C tide_fn;       ///< Amplitude modulation of tides by nodal cycle [nondim].
    struct RealArray_C tide_un;       ///< Phase modulation of tides by nodal cycle [rad].
    struct RealArray_C sin_struct;    ///< The sine based structures that can be associated with
                                      ///< the astronomical forcing [nondim].
    struct RealArray_C cos_struct;    ///< The cosine based structures that can be associated with
                                      ///< the astronomical forcing [nondim].
    struct RealArray_C cosphasesal;   ///< The cosine of the phase of the self-attraction and loading
                                      ///< amphidromes [nondim].
    struct RealArray_C sinphasesal;   ///< The sine of the phase of the self-attraction and loading
                                      ///< amphidromes [nondim].
    struct RealArray_C ampsal;        ///< The amplitude of the SAL [Z ~> m].
    struct RealArray_C cosphase_prev; ///< The cosine of the phase of the amphidromes in the previous
                                      ///< tidal solutions [nondim].
    struct RealArray_C sinphase_prev; ///< The sine of the phase of the amphidromes in the previous
                                      ///< tidal solutions [nondim].
    struct RealArray_C amp_prev;      ///< The amplitude of the previous tidal solution [Z ~> m].
};
