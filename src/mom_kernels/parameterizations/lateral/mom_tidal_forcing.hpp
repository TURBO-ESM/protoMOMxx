// SKILLS: 0.3.3
#pragma once
///
/// @file mom_tidal_forcing.hpp
/// @brief Box-level AMReX kernel declarations for the MOM6 tidal contributions to geopotential.
///
#include <AMReX_Box.H>
#include <AMReX_Array4.H>

namespace MOM {
using amrex::Box;
using amrex::Array4;
using amrex::Real;

/// The maximum number of tidal constituents that could be used.
constexpr int MAX_CONSTITUENTS = 10;

///
/// @brief Outputs a field that combines previously calculated self-attraction and loading (SAL)
///        and tidal forcings, so that old answers can be preserved bitwise before SAL is
///        separated out as an individual module.
///
/// @param bxHface            h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param e_sal              The self-attraction and loading fields calculated previously used to
///                           initialized e_sal_tide [Z ~> m].
/// @param e_sal_tide         The total geopotential height anomalies due to both SAL and tidal
///                           forcings [Z ~> m].
/// @param e_tide_eq          The geopotential height anomalies due to the equilibrium tides [Z ~> m].
/// @param e_tide_sal         The geopotential height anomalies due to the tidal SAL [Z ~> m].
/// @param now                The relative time compared with the tidal reference [T ~> s]
/// @param use_tidal_sal_file If true, Read the tidal self-attraction and loading from input files,
///                           specified by TIDAL_INPUT_FILE.
/// @param use_tidal_sal_prev If true, use the SAL from the previous iteration of the tides to
///                           facilitate convergence.
/// @param sal_scalar         The constant of proportionality between self-attraction and loading
///                           (SAL) geopotential anomaly and total geopotential geopotential
///                           anomalies [nondim].
/// @param nc                 The number of tidal constituents in use.
/// @param freq               The frequency of each tidal constituent [rad T-1 ~> rad s-1]; host
///                           array of length nc
/// @param phase0             The phase of each tidal constituent at time 0 [rad]; host array of
///                           length nc
/// @param amp                The amplitude of each tidal constituent at time 0 [Z ~> m]; host
///                           array of length nc
/// @param love_no            The Love number of each tidal constituent at time 0 [nondim]; host
///                           array of length nc
/// @param tide_struct        An encoded spatial structure for each constituent; host array of
///                           length nc
/// @param tide_fn            Amplitude modulation of tides by nodal cycle [nondim]; host array of
///                           length nc
/// @param tide_un            Phase modulation of tides by nodal cycle [rad]; host array of length nc
/// @param sin_struct         The sine based structures that can be associated with the
///                           astronomical forcing [nondim].
/// @param cos_struct         The cosine based structures that can be associated with the
///                           astronomical forcing [nondim].
/// @param cosphasesal        The cosine of the phase of the self-attraction and loading
///                           amphidromes [nondim]; may be unallocated (default-constructed Array4)
/// @param sinphasesal        The sine of the phase of the self-attraction and loading
///                           amphidromes [nondim]; may be unallocated (default-constructed Array4)
/// @param ampsal             The amplitude of the SAL [Z ~> m]; may be unallocated
///                           (default-constructed Array4)
/// @param cosphase_prev      The cosine of the phase of the amphidromes in the previous tidal
///                           solutions [nondim]; may be unallocated (default-constructed Array4)
/// @param sinphase_prev      The sine of the phase of the amphidromes in the previous tidal
///                           solutions [nondim]; may be unallocated (default-constructed Array4)
/// @param amp_prev           The amplitude of the previous tidal solution [Z ~> m]; may be
///                           unallocated (default-constructed Array4)
///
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
                               Array4<const Real> const& amp_prev);

} // namespace MOM
