// SKILLS: 0.3.3
#pragma once
///
/// @file mom_pressureforce.hpp
/// @brief Box-level AMReX kernel declaration for the root of the MOM6 pressure force call tree.
///
#include <AMReX_Box.H>
#include <AMReX_Array4.H>

#include "mom_eos_kernel.hpp"
#include "mom_pressureforce_fv.hpp"
#include "mom_pressureforce_mont.hpp"

namespace MOM {
using amrex::Box;
using amrex::Array4;
using amrex::Real;

///
/// @brief The implementation of PressureForce (the root of its call tree): calls the finite volume
///        or Montgomery potential form of the pressure force, in its Boussinesq or non-Boussinesq
///        version.
///
/// @param bxH0                The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0                The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxU0                The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0                The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHface             h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param bxHbuf              h-points beside the faces in the mixed and buffer layers, [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
/// @param bxHisop             h-points beside the faces in the interior layers, [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
/// @param bxHhalo             h-points with a halo of one point, [is-1:ie+1, js-1:je+1, ks:ke]
/// @param bxUintf             u-points at every interface, [Isq:Ieq, js:je, ks:ke+1]
/// @param bxVintf             v-points at every interface, [is:ie, Jsq:Jeq, ks:ke+1]
/// @param h                   Layer thicknesses [H ~> m or kg m-2]
/// @param T                   The potential temperature [C ~> degC]; may be unallocated (default-constructed Array4)
/// @param S                   The salinity [S ~> ppt]; may be unallocated (default-constructed Array4)
/// @param P_Ref               The coordinate-density reference pressure [R L2 T-2 ~> Pa].
/// @param EOS                 Equation of state structure, with form_of_EOS = 0 when there is no equation of state
/// @param PFu                 Zonal pressure force acceleration [L T-2 ~> m s-2]
/// @param PFv                 Meridional pressure force acceleration [L T-2 ~> m s-2]
/// @param bathyT              Ocean bottom depth at tracer points, in depth units [Z ~> m].
/// @param meanSL              Spatially varying time mean sea level [Z ~> m]
/// @param IdxCu               1/dxCu [L-1 ~> m-1].
/// @param IdyCv               1/dyCv [L-1 ~> m-1].
/// @param mask2dCu            0 for boundary points and 1 for ocean points on the u grid [nondim].
/// @param mask2dCv            0 for boundary points and 1 for ocean points on the v grid [nondim].
/// @param Z_ref               A reference value for all geometric height fields, such as bathyT [Z ~> m].
/// @param Boussinesq          If true, make the Boussinesq approximation.
/// @param Analytic_FV_PGF     If true, use the analytic finite volume form (Adcroft et al., Ocean Mod. 2008) of the
///                            PGF.
/// @param FV_g_Earth          The gravitational acceleration of the finite volume form [L2 Z-1 T-2 ~> m s-2].
/// @param FV_Rho0             The density used in the Boussinesq approximation or nominal density used to convert
///                            depths into mass units, of the finite volume form [R ~> kg m-3].
/// @param FV_H_to_Z           A constant that translates thickness units to the units of depth, of the finite volume
///                            form [Z H-1 ~> 1 or m3 kg-1].
/// @param FV_Z_to_H           A constant that translates depth units to thickness units, of the finite volume form [H
///                            Z-1 ~> 1 or kg m-3].
/// @param FV_H_to_RZ          A constant that translates thickness units to the units of mass per unit area, of the
///                            finite volume form [R Z H-1 ~> kg m-3 or 1].
/// @param FV_H_subroundoff    A thickness that is so small that it can be added to a thickness of Angstrom or larger
///                            without changing it at the bit level, of the finite volume form [H ~> m or kg m-2].
/// @param FV_dZ_subroundoff   A thickness in height units that is so small that it can be added to a vertical distance
///                            of Angstrom_Z or 1e-17 m without changing it at the bit level, of the finite volume form
///                            [Z ~> m].
/// @param FV_nk_rho_varies    The number of layers at the top where the density does not track any target density, of
///                            the finite volume form.
/// @param FV_semi_Boussinesq  If true, do non-Boussinesq pressure force calculations and use mass-based "thicknesses,
///                            but use Rho0 to convert layer thicknesses into certain height changes, in the finite
///                            volume form.
/// @param FV_Rlay             The target coordinate value (potential density) in each layer of the finite volume form
///                            [R ~> kg m-3]; may be unallocated (default-constructed Array4)
/// @param FV_g_prime          The reduced gravity at each interface of the finite volume form [L2 Z-1 T-2 ~> m s-2];
///                            may be unallocated (default-constructed Array4)
/// @param FV_opts             Finite volume PGF options
/// @param Mont_g_Earth        The gravitational acceleration of the Montgomery form [L2 Z-1 T-2 ~> m s-2].
/// @param Mont_Rho0           The density used in the Boussinesq approximation or nominal density used to convert
///                            depths into mass units, of the Montgomery form [R ~> kg m-3].
/// @param Mont_H_to_Z         A constant that translates thickness units to the units of depth, of the Montgomery form
///                            [Z H-1 ~> 1 or m3 kg-1].
/// @param Mont_Z_to_H         A constant that translates depth units to thickness units, of the Montgomery form [H Z-1
///                            ~> 1 or kg m-3].
/// @param Mont_H_to_RZ        A constant that translates thickness units to the units of mass per unit area, of the
///                            Montgomery form [R Z H-1 ~> kg m-3 or 1].
/// @param Mont_H_subroundoff  A thickness that is so small that it can be added to a thickness of Angstrom or larger
///                            without changing it at the bit level, of the Montgomery form [H ~> m or kg m-2].
/// @param Mont_dZ_subroundoff A thickness in height units that is so small that it can be added to a vertical distance
///                            of Angstrom_Z or 1e-17 m without changing it at the bit level, of the Montgomery form [Z
///                            ~> m].
/// @param Mont_nk_rho_varies  The number of layers at the top where the density does not track any target density, of
///                            the Montgomery form.
/// @param Mont_Rlay           The target coordinate value (potential density) in each layer of the Montgomery form [R
///                            ~> kg m-3]; may be unallocated (default-constructed Array4)
/// @param Mont_g_prime        The reduced gravity at each interface of the Montgomery form [L2 Z-1 T-2 ~> m s-2]; may
///                            be unallocated (default-constructed Array4)
/// @param Mont_opts           Montgomery potential PGF options
/// @param PFu_bc              Zonal accelerations due to pressure gradients deriving from density gradients within
///                            layers [L T-2 ~> m s-2]; may be unallocated (default-constructed Array4)
/// @param PFv_bc              Meridional accelerations due to pressure gradients deriving from density gradients within
///                            layers [L T-2 ~> m s-2]; may be unallocated (default-constructed Array4)
/// @param use_tidal_sal_file  If true, Read the tidal self-attraction and loading from input files, specified by
///                            TIDAL_INPUT_FILE.
/// @param use_tidal_sal_prev  If true, use the SAL from the previous iteration of the tides to facilitate convergence.
/// @param sal_scalar          The constant of proportionality between self-attraction and loading (SAL) geopotential
///                            anomaly and total geopotential geopotential anomalies [nondim].
/// @param nc                  The number of tidal constituents in use.
/// @param freq                The frequency of each tidal constituent [rad T-1 ~> rad s-1]; host array of length nc
/// @param phase0              The phase of each tidal constituent at time 0 [rad]; host array of length nc
/// @param amp                 The amplitude of each tidal constituent at time 0 [Z ~> m]; host array of length nc
/// @param love_no             The Love number of each tidal constituent at time 0 [nondim]; host array of length nc
/// @param tide_struct         An encoded spatial structure for each constituent; host array of length nc
/// @param tide_fn             Amplitude modulation of tides by nodal cycle [nondim]; host array
/// @param tide_un             Phase modulation of tides by nodal cycle [rad]; host array
/// @param sin_struct          The sine based structures that can be associated with the astronomical forcing [nondim];
///                            may be unallocated (default-constructed Array4)
/// @param cos_struct          The cosine based structures that can be associated with the astronomical forcing
///                            [nondim]; may be unallocated (default-constructed Array4)
/// @param cosphasesal         The cosine of the phase of the self-attraction and loading amphidromes [nondim]; may be
///                            unallocated (default-constructed Array4)
/// @param sinphasesal         The sine of the phase of the self-attraction and loading amphidromes [nondim]; may be
///                            unallocated (default-constructed Array4)
/// @param ampsal              The amplitude of the SAL [Z ~> m]; may be unallocated (default-constructed Array4)
/// @param cosphase_prev       The cosine of the phase of the amphidromes in the previous tidal solutions [nondim]; may
///                            be unallocated (default-constructed Array4)
/// @param sinphase_prev       The sine of the phase of the amphidromes in the previous tidal solutions [nondim]; may be
///                            unallocated (default-constructed Array4)
/// @param amp_prev            The amplitude of the previous tidal solution [Z ~> m]; may be unallocated (default-
///                            constructed Array4)
/// @param now                 The relative time compared with the tidal reference [T ~> s]
/// @param have_ALE            True if an ALE control structure is in use
/// @param sal_u               Zonal acceleration due to self-attraction and loading [L T-2 ~> m s-2]; may be
///                            unallocated (default-constructed Array4)
/// @param sal_v               Meridional acceleration due to self-attraction and loading [L T-2 ~> m s-2]; may be
///                            unallocated (default-constructed Array4)
/// @param tides_u             Zonal acceleration due to astronomical tidal forcing [L T-2 ~> m s-2]; may be unallocated
///                            (default-constructed Array4)
/// @param tides_v             Meridional acceleration due to astronomical tidal forcing [L T-2 ~> m s-2]; may be
///                            unallocated (default-constructed Array4)
/// @param p_atm               The pressure at the ice-ocean or atmosphere-ocean interface [R L2 T-2 ~> Pa]; may be
///                            unallocated (default-constructed Array4)
/// @param e_sal               The bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
/// @param e_tidal_eq          The bottom geopotential anomaly due to tidal forces from astronomical sources [Z ~> m].
/// @param e_tidal_sal         The bottom geopotential anomaly due to harmonic self-attraction and loading specific to
///                            tides [Z ~> m].
/// @param e_sal_and_tide      The summation of self-attraction and loading and tidal forcing [Z ~> m].
/// @param e_sal_diag          e_sal as the finite volume forms post it, before any later change to it [Z ~> m].
/// @param MassWt_u            The fractional mass weighting at a u-point [nondim].
/// @param MassWt_v            The fractional mass weighting at a v-point [nondim].
/// @param p_stanley           Pressure [R L2 T-2 ~> Pa] estimated with Rho_0
/// @param T_t                 Top edge values for linear reconstructions of temperature within each layer [C ~> degC].
/// @param T_b                 Bottom edge values for linear reconstructions of temperature within each layer [C ~>
///                            degC].
/// @param S_t                 Top edge values for linear reconstructions of salinity within each layer [S ~> ppt].
/// @param S_b                 Bottom edge values for linear reconstructions of salinity within each layer [S ~> ppt].
/// @param pbce                The baroclinic pressure anomaly in each layer due to eta anomalies [L2 T-2 H-1 ~> m s-2
///                            or m4 s-2 kg-1]; may be unallocated (default-constructed Array4)
/// @param eta                 The bottom mass used to calculate PFu and PFv, [H ~> m or kg m-2], with any tidal
///                            contributions; may be unallocated (default-constructed Array4)
///
void PressureForce_TR(const Box& bxH0,
                      const Box& bxQ0,
                      const Box& bxU0,
                      const Box& bxV0,
                      const Box& bxHface,
                      const Box& bxHbuf,
                      const Box& bxHisop,
                      const Box& bxHhalo,
                      const Box& bxUintf,
                      const Box& bxVintf,
                      Array4<const Real> const& h,
                      Array4<const Real> const& T,
                      Array4<const Real> const& S,
                      const Real P_Ref,
                      const EOS_C& EOS,
                      Array4<Real>       const& PFu,
                      Array4<Real>       const& PFv,
                      Array4<const Real> const& bathyT,
                      Array4<const Real> const& meanSL,
                      Array4<const Real> const& IdxCu,
                      Array4<const Real> const& IdyCv,
                      Array4<const Real> const& mask2dCu,
                      Array4<const Real> const& mask2dCv,
                      const Real Z_ref,
                      const bool Boussinesq,
                      const bool Analytic_FV_PGF,
                      const Real FV_g_Earth,
                      const Real FV_Rho0,
                      const Real FV_H_to_Z,
                      const Real FV_Z_to_H,
                      const Real FV_H_to_RZ,
                      const Real FV_H_subroundoff,
                      const Real FV_dZ_subroundoff,
                      const int FV_nk_rho_varies,
                      const bool FV_semi_Boussinesq,
                      Array4<const Real> const& FV_Rlay,
                      Array4<const Real> const& FV_g_prime,
                      const PF_FV_opts_CS_C& FV_opts,
                      const Real Mont_g_Earth,
                      const Real Mont_Rho0,
                      const Real Mont_H_to_Z,
                      const Real Mont_Z_to_H,
                      const Real Mont_H_to_RZ,
                      const Real Mont_H_subroundoff,
                      const Real Mont_dZ_subroundoff,
                      const int Mont_nk_rho_varies,
                      Array4<const Real> const& Mont_Rlay,
                      Array4<const Real> const& Mont_g_prime,
                      const PF_Mont_opts_CS_C& Mont_opts,
                      Array4<Real>       const& PFu_bc,
                      Array4<Real>       const& PFv_bc,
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
                      Array4<Real>       const& e_sal,
                      Array4<Real>       const& e_tidal_eq,
                      Array4<Real>       const& e_tidal_sal,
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

} // namespace MOM
