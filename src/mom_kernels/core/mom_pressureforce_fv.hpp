// SKILLS: 0.3.3
#pragma once
///
/// @file mom_pressureforce_fv.hpp
/// @brief Box-level AMReX kernel declarations for the MOM6 finite volume pressure gradient
///        (integrated by quadrature or analytically).
///
#include <AMReX_Box.H>
#include <AMReX_Array4.H>

#include "mom_eos_kernel.hpp"

/// @brief Options used by PressureForce_FV_Bouss and PressureForce_FV_nonBouss. Field-for-field
/// mirror of the Fortran `bind(C)` type `PF_FV_opts_CS_C` -- order and types must not change.
struct PF_FV_opts_CS_C {
    bool   calculate_SAL;               ///< If true, calculate self-attraction and loading.
    bool   sal_use_bpa;                 ///< If true, use bottom pressure anomaly instead of SSH
                                        ///< to calculate SAL.
    bool   tides;                       ///< If true, apply tidal momentum forcing.
    double rho_ref;                     ///< The reference density that is subtracted off when calculating
                                        ///< pressure gradient forces [R ~> kg m-3].
    bool   rho_ref_bug;                 ///< If true, recover a bug that mixes GV%Rho0 and CS%rho_ref in
                                        ///< Boussinesq mode.
    double GFS_scale;                   ///< A scaling of the surface pressure gradients to
                                        ///< allow the use of a reduced gravity model [nondim].
    int    MassWghtInterp;              ///< A flag indicating whether and how to use mass weighting in T/S
                                        ///< interpolation
    bool   correction_intxpa;           ///< If true, apply a correction to the value of intxpa at a selected
                                        ///< interface under ice, using matching at the end values along with a
                                        ///< 5-point quadrature integral of the hydrostatic pressure or height
                                        ///< changes along that interface.  The selected interface is either at
                                        ///< the ocean's surface or in the interior, depending on
                                        ///< reset_intxpa_integral.
    bool   reset_intxpa_integral;       ///< If true and the surface displacement between adjacent cells exceeds
                                        ///< the vertical grid spacing, reset intxpa at the interface below a
                                        ///< trusted interior cell.  (This often applies in ice shelf cavities.)
    bool   MassWghtInterpVanOnly;       ///< If true, don't do mass weighting of T/S interpolation unless
                                        ///< vanished
    bool   reset_intxpa_flattest;       ///< If true, use flattest interface rather than top for reset integral
                                        ///< in cases where no best nonvanished interface
    double h_nonvanished;               ///< A minimal layer thickness that indicates that a layer is thick
                                        ///< enough to usefully reestimate the pressure integral across the
                                        ///< interface below it [H ~> m or kg m-2]
    bool   use_inaccurate_pgf_rho_anom; ///< If true, uses the older and less accurate
                                        ///< method to calculate density anomalies, as used prior to
                                        ///< March 2018.
    bool   reconstruct;                 ///< If true, polynomial profiles of T & S will be
                                        ///< reconstructed and used in the integrals for the
                                        ///< finite volume pressure gradient calculation.
                                        ///< The default depends on whether regridding is being used.
    int    Recon_Scheme;                ///< Order of the polynomial of the reconstruction of T & S
                                        ///< for the finite volume pressure gradient calculation.
                                        ///< By the default (1) is for a piecewise linear method
    bool   debug;                       ///< If true, write verbose checksums for debugging purposes.
    bool   use_SSH_in_Z0p;              ///< If true, adjust the height at which the pressure used in the
                                        ///< equation of state is 0 to account for the displacement of the sea
                                        ///< surface including adjustments for atmospheric or sea-ice pressure.
    bool   use_stanley_pgf;             ///< If true, turn on Stanley parameterization in the PGF
    bool   bq_sal_tides;                ///< If true, use an alternative method for SAL and tides
                                        ///< in Boussinesq mode
    int    tides_answer_date;           ///< Recover old answers with tides
    int    nkblock;                     ///< Vertical block size for PLM density integrals [nondim]
    int    niblock_plm;                 ///< i-tile size for PLM density integrals, 0 = full domain [nondim]
    int    njblock_plm;                 ///< j-tile size for PLM density integrals, 0 = full domain [nondim]
    bool   do_MassWt_diag;              ///< If true, the MassWt_u or MassWt_v diagnostic is requested.
    bool   do_e_tide_diag;              ///< If true, the e_tidal diagnostic is requested.
    bool   do_e_sal_diag;               ///< If true, the e_sal diagnostic is requested.
    bool   do_p_stanley_diag;           ///< If true, the p_stanley diagnostic is requested.
    bool   do_rho_pgf_diag;             ///< If true, the rho_pgf diagnostic is requested.
    bool   do_rho_stanley_pgf_diag;     ///< If true, the rho_stanley_pgf diagnostic is requested.
};

namespace MOM {
using amrex::Box;
using amrex::Array4;
using amrex::Real;

///
/// @brief Boussinesq analytically-integrated finite volume form of pressure gradient
///
/// Determines the acceleration due to hydrostatic pressure forces, using
/// the finite volume form of the terms and analytic integrals in depth.
///
/// To work, the following fields must be set outside of the usual (is:ie,js:je)
/// range before this subroutine is called:
///   h(isB:ie+1,jsB:je+1), T(isB:ie+1,jsB:je+1), and S(isB:ie+1,jsB:je+1).
///
/// @param bxH0            The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0            The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxU0            The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0            The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHface         h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param bxHbuf          h-points beside the faces in the mixed and buffer layers,
///                        [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
/// @param bxHisop         h-points beside the faces in the interior layers,
///                        [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
/// @param bxUintf         u-points at every interface, [Isq:Ieq, js:je, ks:ke+1]
/// @param bxVintf         v-points at every interface, [is:ie, Jsq:Jeq, ks:ke+1]
/// @param h               Layer thickness [H ~> m]
/// @param T               The potential temperature [C ~> degC]; may be unallocated
///                        (default-constructed Array4)
/// @param S               The salinity [S ~> ppt]; may be unallocated (default-constructed Array4)
/// @param P_Ref           The coordinate-density reference pressure [R L2 T-2 ~> Pa].
/// @param EOS             Equation of state structure, with form_of_EOS = 0 when there is no
///                        equation of state
/// @param PFu             Zonal acceleration [L T-2 ~> m s-2]
/// @param PFv             Meridional acceleration [L T-2 ~> m s-2]
/// @param Z_ref           A reference value for all geometric height fields, such as bathyT [Z ~> m].
/// @param bathyT          Ocean bottom depth, referenced to Z_ref at tracer points [Z ~> m]
/// @param meanSL          Spatially varying time mean sea level, referenced to Z_ref at tracer
///                        points [Z ~> m]
/// @param IdxCu           1/dxCu [L-1 ~> m-1].
/// @param IdyCv           1/dyCv [L-1 ~> m-1].
/// @param mask2dCu        0 for boundary points and 1 for ocean points on the u grid [nondim].
/// @param mask2dCv        0 for boundary points and 1 for ocean points on the v grid [nondim].
/// @param g_Earth         The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
/// @param Rho0            The density used in the Boussinesq approximation or nominal density used
///                        to convert depths into mass units [R ~> kg m-3].
/// @param H_to_Z          A constant that translates thickness units to the units of depth
///                        [Z H-1 ~> 1 or m3 kg-1].
/// @param Z_to_H          A constant that translates depth units to thickness units
///                        [H Z-1 ~> 1 or kg m-3].
/// @param H_to_RZ         A constant that translates thickness units to the units of mass per unit
///                        area [R Z H-1 ~> kg m-3 or 1].
/// @param H_subroundoff   A thickness that is so small that it can be added to a thickness of
///                        Angstrom or larger without changing it at the bit level [H ~> m or kg m-2].
/// @param dZ_subroundoff  A thickness in height units that is so small that it can be added to a
///                        vertical distance of Angstrom_Z or 1e-17 m without changing it at the bit
///                        level [Z ~> m].
/// @param nk_rho_varies   The number of layers at the top where the density does not track any
///                        target density.
/// @param Rlay            The target coordinate value (potential density) in each layer [R ~> kg m-3].
/// @param g_prime         The reduced gravity at each interface [L2 Z-1 T-2 ~> m s-2].
/// @param CS              Finite volume PGF options
/// @param have_ALE        True if an ALE control structure is in use
/// @param sal_u           Zonal acceleration due to self-attraction and loading [L T-2 ~> m s-2];
///                        may be unallocated (default-constructed Array4)
/// @param sal_v           Meridional acceleration due to self-attraction and loading
///                        [L T-2 ~> m s-2]; may be unallocated (default-constructed Array4)
/// @param tides_u         Zonal acceleration due to astronomical tidal forcing [L T-2 ~> m s-2];
///                        may be unallocated (default-constructed Array4)
/// @param tides_v         Meridional acceleration due to astronomical tidal forcing
///                        [L T-2 ~> m s-2]; may be unallocated (default-constructed Array4)
/// @param p_atm           The pressure at the ice-ocean or atmosphere-ocean interface
///                        [R L2 T-2 ~> Pa]; may be unallocated (default-constructed Array4)
/// @param e_sal           The bottom geopotential anomaly due to self-attraction and loading
///                        [Z ~> m].
/// @param e_tidal_eq      The bottom geopotential anomaly due to tidal forces from astronomical
///                        sources [Z ~> m].
/// @param e_tidal_sal     The bottom geopotential anomaly due to harmonic self-attraction and
///                        loading specific to tides [Z ~> m].
/// @param e_sal_and_tide  The summation of self-attraction and loading and tidal forcing [Z ~> m].
/// @param e_sal_diag      The bottom geopotential anomaly due to self-attraction and loading [Z ~> m],
///                        copied where it is posted as a diagnostic, before any later change to it.
/// @param MassWt_u        The fractional mass weighting at a u-point [nondim].
/// @param MassWt_v        The fractional mass weighting at a v-point [nondim].
/// @param p_stanley       Pressure [R L2 T-2 ~> Pa] estimated with Rho_0
/// @param T_t             Top edge values for linear reconstructions of temperature within each
///                        layer [C ~> degC].
/// @param T_b             Bottom edge values for linear reconstructions of temperature within each
///                        layer [C ~> degC].
/// @param S_t             Top edge values for linear reconstructions of salinity within each layer
///                        [S ~> ppt].
/// @param S_b             Bottom edge values for linear reconstructions of salinity within each
///                        layer [S ~> ppt].
/// @param pbce            The baroclinic pressure anomaly in each layer due to eta anomalies
///                        [L2 T-2 H-1 ~> m s-2]; may be unallocated (default-constructed Array4)
/// @param eta             The sea-surface height used to calculate PFu and PFv [H ~> m], with any
///                        tidal contributions; may be unallocated (default-constructed Array4)
///
void PressureForce_FV_Bouss(const Box& bxH0,
                            const Box& bxQ0,
                            const Box& bxU0,
                            const Box& bxV0,
                            const Box& bxHface,
                            const Box& bxHbuf,
                            const Box& bxHisop,
                            const Box& bxUintf,
                            const Box& bxVintf,
                            Array4<const Real> const& h,
                            Array4<const Real> const& T,
                            Array4<const Real> const& S,
                            const Real P_Ref,
                            const EOS_C& EOS,
                            Array4<Real>       const& PFu,
                            Array4<Real>       const& PFv,
                            const Real Z_ref,
                            Array4<const Real> const& bathyT,
                            Array4<const Real> const& meanSL,
                            Array4<const Real> const& IdxCu,
                            Array4<const Real> const& IdyCv,
                            Array4<const Real> const& mask2dCu,
                            Array4<const Real> const& mask2dCv,
                            const Real g_Earth,
                            const Real Rho0,
                            const Real H_to_Z,
                            const Real Z_to_H,
                            const Real H_to_RZ,
                            const Real H_subroundoff,
                            const Real dZ_subroundoff,
                            const int nk_rho_varies,
                            Array4<const Real> const& Rlay,
                            Array4<const Real> const& g_prime,
                            const PF_FV_opts_CS_C& CS,
                            const bool have_ALE,
                            Array4<Real>       const& sal_u,
                            Array4<Real>       const& sal_v,
                            Array4<Real>       const& tides_u,
                            Array4<Real>       const& tides_v,
                            Array4<const Real> const& p_atm,
                            Array4<Real>       const& e_sal,
                            Array4<const Real> const& e_tidal_eq,
                            Array4<const Real> const& e_tidal_sal,
                            Array4<Real>       const& e_sal_and_tide,
                            Array4<Real>       const& e_sal_diag,
                            Array4<Real>       const& MassWt_u,
                            Array4<Real>       const& MassWt_v,
                            Array4<Real>       const& p_stanley,
                            Array4<Real>       const& T_t,
                            Array4<Real>       const& T_b,
                            Array4<Real>       const& S_t,
                            Array4<Real>       const& S_b,
                            Array4<Real>       const& pbce,
                            Array4<Real>       const& eta);

///
/// @brief Non-Boussinesq analytically-integrated finite volume form of pressure gradient
///
/// Determines the acceleration due to hydrostatic pressure forces, using
/// the analytic finite volume form of the Pressure gradient, and does not
/// make the Boussinesq approximation.
///
/// To work, the following fields must be set outside of the usual (is:ie,js:je)
/// range before this subroutine is called:
///   h(isB:ie+1,jsB:je+1), T(isB:ie+1,jsB:je+1), and S(isB:ie+1,jsB:je+1).
///
/// @param bxH0                The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0                The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxU0                The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0                The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHface             h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param bxHbuf              h-points beside the faces in the mixed and buffer layers,
///                            [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
/// @param bxHisop             h-points beside the faces in the interior layers,
///                            [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
/// @param bxUintf             u-points at every interface, [Isq:Ieq, js:je, ks:ke+1]
/// @param bxVintf             v-points at every interface, [is:ie, Jsq:Jeq, ks:ke+1]
/// @param h                   Layer thickness [H ~> kg m-2]
/// @param T                   The potential temperature [C ~> degC]; may be unallocated
///                            (default-constructed Array4)
/// @param S                   The salinity [S ~> ppt]; may be unallocated (default-constructed Array4)
/// @param P_Ref               The coordinate-density reference pressure [R L2 T-2 ~> Pa].
/// @param EOS                 Equation of state structure, with form_of_EOS = 0 when there is no
///                            equation of state
/// @param PFu                 Zonal acceleration [L T-2 ~> m s-2]
/// @param PFv                 Meridional acceleration [L T-2 ~> m s-2]
/// @param Z_ref               A reference value for all geometric height fields, such as bathyT
///                            [Z ~> m].
/// @param bathyT              Ocean bottom depth, referenced to Z_ref at tracer points [Z ~> m]
/// @param meanSL              Spatially varying time mean sea level, referenced to Z_ref at tracer
///                            points [Z ~> m]
/// @param IdxCu               1/dxCu [L-1 ~> m-1].
/// @param IdyCv               1/dyCv [L-1 ~> m-1].
/// @param mask2dCu            0 for boundary points and 1 for ocean points on the u grid [nondim].
/// @param mask2dCv            0 for boundary points and 1 for ocean points on the v grid [nondim].
/// @param g_Earth             The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
/// @param H_to_RZ             A constant that translates thickness units to the units of mass per
///                            unit area [R Z H-1 ~> kg m-3 or 1].
/// @param H_subroundoff       A thickness that is so small that it can be added to a thickness of
///                            Angstrom or larger without changing it at the bit level
///                            [H ~> m or kg m-2].
/// @param semi_Boussinesq     If true, do non-Boussinesq pressure force calculations and use
///                            mass-based "thicknesses, but use Rho0 to convert layer thicknesses
///                            into certain height changes.
/// @param nk_rho_varies       The number of layers at the top where the density does not track any
///                            target density.
/// @param Rlay                The target coordinate value (potential density) in each layer
///                            [R ~> kg m-3].
/// @param CS                  Finite volume PGF options
/// @param use_tidal_sal_file  If true, Read the tidal self-attraction and loading from input files,
///                            specified by TIDAL_INPUT_FILE.
/// @param use_tidal_sal_prev  If true, use the SAL from the previous iteration of the tides to
///                            facilitate convergence.
/// @param sal_scalar          The constant of proportionality between self-attraction and loading
///                            (SAL) geopotential anomaly and total geopotential geopotential
///                            anomalies [nondim].
/// @param nc                  The number of tidal constituents in use.
/// @param freq                The frequency of each tidal constituent [rad T-1 ~> rad s-1]; host
///                            array of length nc
/// @param phase0              The phase of each tidal constituent at time 0 [rad]; host array of
///                            length nc
/// @param amp                 The amplitude of each tidal constituent at time 0 [Z ~> m]; host
///                            array of length nc
/// @param love_no             The Love number of each tidal constituent at time 0 [nondim]; host
///                            array of length nc
/// @param tide_struct         An encoded spatial structure for each constituent; host array of
///                            length nc
/// @param tide_fn             Amplitude modulation of tides by nodal cycle [nondim]; host array of
///                            length nc
/// @param tide_un             Phase modulation of tides by nodal cycle [rad]; host array of length
///                            nc
/// @param sin_struct          The sine based structures that can be associated with the
///                            astronomical forcing [nondim]; may be unallocated
///                            (default-constructed Array4)
/// @param cos_struct          The cosine based structures that can be associated with the
///                            astronomical forcing [nondim]; may be unallocated
///                            (default-constructed Array4)
/// @param cosphasesal         The cosine of the phase of the self-attraction and loading
///                            amphidromes [nondim]; may be unallocated (default-constructed Array4)
/// @param sinphasesal         The sine of the phase of the self-attraction and loading amphidromes
///                            [nondim]; may be unallocated (default-constructed Array4)
/// @param ampsal              The amplitude of the SAL [Z ~> m]; may be unallocated
///                            (default-constructed Array4)
/// @param cosphase_prev       The cosine of the phase of the amphidromes in the previous tidal
///                            solutions [nondim]; may be unallocated (default-constructed Array4)
/// @param sinphase_prev       The sine of the phase of the amphidromes in the previous tidal
///                            solutions [nondim]; may be unallocated (default-constructed Array4)
/// @param amp_prev            The amplitude of the previous tidal solution [Z ~> m]; may be
///                            unallocated (default-constructed Array4)
/// @param now                 The relative time compared with the tidal reference [T ~> s]
/// @param have_ALE            True if an ALE control structure is in use
/// @param sal_u               Zonal acceleration due to self-attraction and loading
///                            [L T-2 ~> m s-2]; may be unallocated (default-constructed Array4)
/// @param sal_v               Meridional acceleration due to self-attraction and loading
///                            [L T-2 ~> m s-2]; may be unallocated (default-constructed Array4)
/// @param tides_u             Zonal acceleration due to astronomical tidal forcing [L T-2 ~> m s-2];
///                            may be unallocated (default-constructed Array4)
/// @param tides_v             Meridional acceleration due to astronomical tidal forcing
///                            [L T-2 ~> m s-2]; may be unallocated (default-constructed Array4)
/// @param p_atm               The pressure at the ice-ocean or atmosphere-ocean interface
///                            [R L2 T-2 ~> Pa]; may be unallocated (default-constructed Array4)
/// @param e_tidal_eq          The bottom geopotential anomaly due to tidal forces from astronomical
///                            sources [Z ~> m].
/// @param e_tidal_sal         The bottom geopotential anomaly due to harmonic self-attraction and
///                            loading specific to tides [Z ~> m].
/// @param e_sal_and_tide      The summation of self-attraction and loading and tidal forcing, used
///                            for recovering old answers only [Z ~> m].
/// @param e_sal_diag          The bottom geopotential anomaly due to self-attraction and loading
///                            [Z ~> m], copied where it is posted as a diagnostic, before any later
///                            change to it.
/// @param MassWt_u            The fractional mass weighting at a u-point [nondim].
/// @param MassWt_v            The fractional mass weighting at a v-point [nondim].
/// @param T_t                 Top edge values for linear reconstructions of temperature within each
///                            layer [C ~> degC].
/// @param T_b                 Bottom edge values for linear reconstructions of temperature within
///                            each layer [C ~> degC].
/// @param S_t                 Top edge values for linear reconstructions of salinity within each
///                            layer [S ~> ppt].
/// @param S_b                 Bottom edge values for linear reconstructions of salinity within each
///                            layer [S ~> ppt].
/// @param pbce                The baroclinic pressure anomaly in each layer due to eta anomalies
///                            [L2 T-2 H-1 ~> m4 s-2 kg-1]; may be unallocated (default-constructed
///                            Array4)
/// @param eta                 The total column mass used to calculate PFu and PFv [H ~> kg m-2];
///                            may be unallocated (default-constructed Array4)
///
void PressureForce_FV_nonBouss(const Box& bxH0,
                               const Box& bxQ0,
                               const Box& bxU0,
                               const Box& bxV0,
                               const Box& bxHface,
                               const Box& bxHbuf,
                               const Box& bxHisop,
                               const Box& bxUintf,
                               const Box& bxVintf,
                               Array4<const Real> const& h,
                               Array4<const Real> const& T,
                               Array4<const Real> const& S,
                               const Real P_Ref,
                               const EOS_C& EOS,
                               Array4<Real>       const& PFu,
                               Array4<Real>       const& PFv,
                               const Real Z_ref,
                               Array4<const Real> const& bathyT,
                               Array4<const Real> const& meanSL,
                               Array4<const Real> const& IdxCu,
                               Array4<const Real> const& IdyCv,
                               Array4<const Real> const& mask2dCu,
                               Array4<const Real> const& mask2dCv,
                               const Real g_Earth,
                               const Real H_to_RZ,
                               const Real H_subroundoff,
                               const bool semi_Boussinesq,
                               const int nk_rho_varies,
                               Array4<const Real> const& Rlay,
                               const PF_FV_opts_CS_C& CS,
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
                               Array4<const Real> const& amp_prev,
                               const Real now,
                               const bool have_ALE,
                               Array4<Real>       const& sal_u,
                               Array4<Real>       const& sal_v,
                               Array4<Real>       const& tides_u,
                               Array4<Real>       const& tides_v,
                               Array4<const Real> const& p_atm,
                               Array4<Real>       const& e_tidal_eq,
                               Array4<Real>       const& e_tidal_sal,
                               Array4<Real>       const& e_sal_and_tide,
                               Array4<Real>       const& e_sal_diag,
                               Array4<Real>       const& MassWt_u,
                               Array4<Real>       const& MassWt_v,
                               Array4<Real>       const& T_t,
                               Array4<Real>       const& T_b,
                               Array4<Real>       const& S_t,
                               Array4<Real>       const& S_b,
                               Array4<Real>       const& pbce,
                               Array4<Real>       const& eta);

} // namespace MOM
