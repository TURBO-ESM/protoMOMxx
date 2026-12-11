// SKILLS: 0.3.3
#pragma once
///
/// @file mom_pressureforce_mont.hpp
/// @brief Box-level AMReX kernel declarations for the MOM6 Montgomery potential form of the
///        pressure gradient.
///
#include <AMReX_Box.H>
#include <AMReX_Array4.H>

#include "mom_eos_kernel.hpp"

/// @brief Options used by PressureForce_Mont_Bouss and PressureForce_Mont_nonBouss.
/// Field-for-field mirror of the Fortran `bind(C)` type `PF_Mont_opts_CS_C` -- order and types
/// must not change.
struct PF_Mont_opts_CS_C {
    bool   calculate_SAL; ///< If true, calculate self-attraction and loading.
    bool   tides;         ///< If true, apply tidal momentum forcing.
    double Rho0;          ///< The density used in the Boussinesq approximation [R ~> kg m-3].
    double GFS_scale;     ///< Ratio between gravity applied to top interface and the gravitational
                          ///< acceleration of the planet [nondim]. Usually this ratio is 1.
};

namespace MOM {
using amrex::Box;
using amrex::Array4;
using amrex::Real;

///
/// @brief Determines the partial derivative of the acceleration due to pressure forces with the
///        free surface height.
///
/// @param bxH0           The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxHface        h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param e              Interface height [Z ~> m].
/// @param T              The potential temperature [C ~> degC]; may be unallocated
///                       (default-constructed Array4)
/// @param S              The salinity [S ~> ppt]; may be unallocated (default-constructed Array4)
/// @param EOS            Equation of state structure, with form_of_EOS = 0 when there is no
///                       equation of state
/// @param meanSL         Spatially varying time mean sea level, referenced to Z_ref at tracer
///                       points [Z ~> m]
/// @param g_prime        The reduced gravity at each interface [L2 Z-1 T-2 ~> m s-2].
/// @param g_Earth        The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
/// @param vgrid_Rho0     The density used in the Boussinesq approximation or nominal density used
///                       to convert depths into mass units [R ~> kg m-3].
/// @param H_to_Z         A constant that translates thickness units to the units of depth
///                       [Z H-1 ~> 1 or m3 kg-1].
/// @param dZ_subroundoff A thickness in height units that is so small that it can be added to a
///                       vertical distance of Angstrom_Z or 1e-17 m without changing it at the bit
///                       level [Z ~> m].
/// @param Rho0           The "Boussinesq" ocean density [R ~> kg m-3].
/// @param GFS_scale      Ratio between gravity applied to top interface and the gravitational
///                       acceleration of the planet [nondim]. Usually this ratio is 1.
/// @param pbce           The baroclinic pressure anomaly in each layer due to free surface height
///                       anomalies [L2 T-2 H-1 ~> m s-2].
/// @param rho_star       The layer densities (maybe compressibility compensated), times g/rho_0
///                       [L2 Z-1 T-2 ~> m s-2]; may be unallocated (default-constructed Array4)
///
void Set_pbce_Bouss(const Box& bxH0,
                    const Box& bxHface,
                    Array4<const Real> const& e,
                    Array4<const Real> const& T,
                    Array4<const Real> const& S,
                    const EOS_C& EOS,
                    Array4<const Real> const& meanSL,
                    Array4<const Real> const& g_prime,
                    const Real g_Earth,
                    const Real vgrid_Rho0,
                    const Real H_to_Z,
                    const Real dZ_subroundoff,
                    const Real Rho0,
                    const Real GFS_scale,
                    Array4<Real>       const& pbce,
                    Array4<const Real> const& rho_star);

///
/// @brief Determines the partial derivative of the acceleration due to pressure forces with the
///        column mass.
///
/// @param bxH0          The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxHface       h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param p             Interface pressures [R L2 T-2 ~> Pa].
/// @param T             The potential temperature [C ~> degC]; may be unallocated
///                      (default-constructed Array4)
/// @param S             The salinity [S ~> ppt]; may be unallocated (default-constructed Array4)
/// @param EOS           Equation of state structure, with form_of_EOS = 0 when there is no
///                      equation of state
/// @param Rlay          The target coordinate value (potential density) in each layer [R ~> kg m-3].
/// @param g_Earth       The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
/// @param H_to_RZ       A constant that translates thickness units to the units of mass per unit
///                      area [R Z H-1 ~> kg m-3 or 1].
/// @param H_subroundoff A thickness that is so small that it can be added to a thickness of
///                      Angstrom or larger without changing it at the bit level [H ~> m or kg m-2].
/// @param GFS_scale     Ratio between gravity applied to top interface and the gravitational
///                      acceleration of the planet [nondim]. Usually this ratio is 1.
/// @param pbce          The baroclinic pressure anomaly in each layer due to free surface height
///                      anomalies [L2 H-1 T-2 ~> m4 kg-1 s-2].
/// @param alpha_star    The layer specific volumes (maybe compressibility compensated)
///                      [R-1 ~> m3 kg-1]; may be unallocated (default-constructed Array4)
///
void Set_pbce_nonBouss(const Box& bxH0,
                       const Box& bxHface,
                       Array4<const Real> const& p,
                       Array4<const Real> const& T,
                       Array4<const Real> const& S,
                       const EOS_C& EOS,
                       Array4<const Real> const& Rlay,
                       const Real g_Earth,
                       const Real H_to_RZ,
                       const Real H_subroundoff,
                       const Real GFS_scale,
                       Array4<Real>       const& pbce,
                       Array4<const Real> const& alpha_star);

///
/// @brief Non-Boussinesq Montgomery-potential form of pressure gradient
///
/// Determines the acceleration due to pressure forces in a non-Boussinesq fluid using the
/// compressibility compensated (if appropriate) Montgomery-potential form described in Hallberg
/// (Ocean Mod., 2005).
///
/// To work, the following fields must be set outside of the usual (is:ie,js:je) range before this
/// subroutine is called: h(isB:ie+1,jsB:je+1), T(isB:ie+1,jsB:je+1), and S(isB:ie+1,jsB:je+1).
///
/// @param bxH0          The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0          The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxU0          The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0          The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHface       h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param bxHbuf        h-points beside the faces in the mixed and buffer layers,
///                      [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
/// @param bxHisop       h-points beside the faces in the interior layers,
///                      [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
/// @param bxHhalo       h-points with a halo of one point, [is-1:ie+1, js-1:je+1, ks:ke]
/// @param h             Layer thickness, [H ~> kg m-2].
/// @param T             The potential temperature [C ~> degC]; may be unallocated
///                      (default-constructed Array4)
/// @param S             The salinity [S ~> ppt]; may be unallocated (default-constructed Array4)
/// @param P_Ref         The coordinate-density reference pressure [R L2 T-2 ~> Pa].
/// @param EOS           Equation of state structure, with form_of_EOS = 0 when there is no
///                      equation of state
/// @param PFu           Zonal acceleration due to pressure gradients (equal to -dM/dx)
///                      [L T-2 ~> m s-2].
/// @param PFv           Meridional acceleration due to pressure gradients (equal to -dM/dy)
///                      [L T-2 ~> m s-2].
/// @param bathyT        Ocean bottom depth at tracer points, in depth units [Z ~> m].
/// @param meanSL        Spatially varying time mean sea level [Z ~> m]
/// @param IdxCu         1/dxCu [L-1 ~> m-1].
/// @param IdyCv         1/dyCv [L-1 ~> m-1].
/// @param g_Earth       The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
/// @param H_to_RZ       A constant that translates thickness units to the units of mass per unit
///                      area [R Z H-1 ~> kg m-3 or 1].
/// @param H_subroundoff A thickness that is so small that it can be added to a thickness of
///                      Angstrom or larger without changing it at the bit level [H ~> m or kg m-2].
/// @param nk_rho_varies The number of layers at the top where the density does not track any
///                      target density.
/// @param Rlay          The target coordinate value (potential density) in each layer [R ~> kg m-3].
/// @param CS            Montgomery potential PGF options
/// @param PFu_bc_diag   Zonal accelerations due to pressure gradients deriving from density
///                      gradients within layers [L T-2 ~> m s-2]; may be unallocated
///                      (default-constructed Array4)
/// @param PFv_bc_diag   Meridional accelerations due to pressure gradients deriving from density
///                      gradients within layers [L T-2 ~> m s-2]; may be unallocated
///                      (default-constructed Array4)
/// @param p_atm         The pressure at the ice-ocean or atmosphere-ocean [R L2 T-2 ~> Pa]; may be
///                      unallocated (default-constructed Array4)
/// @param e_sal         Bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
/// @param e_tide_eq     Bottom geopotential anomaly due to tidal forces from astronomical sources
///                      [Z ~> m].
/// @param e_tide_sal    Bottom geopotential anomaly due to harmonic self-attraction and loading
///                      specific to tides [Z ~> m].
/// @param pbce          The baroclinic pressure anomaly in each layer due to free surface height
///                      anomalies [L2 T-2 H-1 ~> m4 kg-1 s-2]; may be unallocated
///                      (default-constructed Array4)
/// @param eta           The total column mass used to calculate PFu and PFv [H ~> kg m-2]; may be
///                      unallocated (default-constructed Array4)
///
void PressureForce_Mont_nonBouss(const Box& bxH0,
                                 const Box& bxQ0,
                                 const Box& bxU0,
                                 const Box& bxV0,
                                 const Box& bxHface,
                                 const Box& bxHbuf,
                                 const Box& bxHisop,
                                 const Box& bxHhalo,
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
                                 const Real g_Earth,
                                 const Real H_to_RZ,
                                 const Real H_subroundoff,
                                 const int nk_rho_varies,
                                 Array4<const Real> const& Rlay,
                                 const PF_Mont_opts_CS_C& CS,
                                 Array4<Real>       const& PFu_bc_diag,
                                 Array4<Real>       const& PFv_bc_diag,
                                 Array4<const Real> const& p_atm,
                                 Array4<Real>       const& e_sal,
                                 Array4<const Real> const& e_tide_eq,
                                 Array4<const Real> const& e_tide_sal,
                                 Array4<Real>       const& pbce,
                                 Array4<Real>       const& eta);

///
/// @brief Boussinesq Montgomery-potential form of pressure gradient
///
/// Determines the acceleration due to pressure forces.
///
/// To work, the following fields must be set outside of the usual (is:ie,js:je) range before this
/// subroutine is called: h(isB:ie+1,jsB:je+1), T(isB:ie+1,jsB:je+1), and S(isB:ie+1,jsB:je+1).
///
/// @param bxH0           The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxU0           The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0           The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHface        h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param bxHbuf         h-points beside the faces in the mixed and buffer layers,
///                       [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
/// @param bxHisop        h-points beside the faces in the interior layers,
///                       [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
/// @param h              Layer thickness [H ~> m].
/// @param T              The potential temperature [C ~> degC]; may be unallocated
///                       (default-constructed Array4)
/// @param S              The salinity [S ~> ppt]; may be unallocated (default-constructed Array4)
/// @param P_Ref          The coordinate-density reference pressure [R L2 T-2 ~> Pa].
/// @param EOS            Equation of state structure, with form_of_EOS = 0 when there is no
///                       equation of state
/// @param PFu            Zonal acceleration due to pressure gradients (equal to -dM/dx)
///                       [L T-2 ~> m s-2].
/// @param PFv            Meridional acceleration due to pressure gradients (equal to -dM/dy)
///                       [L T-2 ~> m s-2].
/// @param bathyT         Ocean bottom depth at tracer points, in depth units [Z ~> m].
/// @param meanSL         Spatially varying time mean sea level [Z ~> m]
/// @param IdxCu          1/dxCu [L-1 ~> m-1].
/// @param IdyCv          1/dyCv [L-1 ~> m-1].
/// @param g_Earth        The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
/// @param vgrid_Rho0     The density used in the Boussinesq approximation or nominal density used
///                       to convert depths into mass units [R ~> kg m-3].
/// @param H_to_Z         A constant that translates thickness units to the units of depth
///                       [Z H-1 ~> 1 or m3 kg-1].
/// @param Z_to_H         A constant that translates depth units to thickness units
///                       [H Z-1 ~> 1 or kg m-3].
/// @param dZ_subroundoff A thickness in height units that is so small that it can be added to a
///                       vertical distance of Angstrom_Z or 1e-17 m without changing it at the bit
///                       level [Z ~> m].
/// @param nk_rho_varies  The number of layers at the top where the density does not track any
///                       target density.
/// @param Rlay           The target coordinate value (potential density) in each layer [R ~> kg m-3].
/// @param g_prime        The reduced gravity at each interface [L2 Z-1 T-2 ~> m s-2].
/// @param CS             Montgomery potential PGF options
/// @param PFu_bc_diag    Zonal accelerations due to pressure gradients deriving from density
///                       gradients within layers [L T-2 ~> m s-2]; may be unallocated
///                       (default-constructed Array4)
/// @param PFv_bc_diag    Meridional accelerations due to pressure gradients deriving from density
///                       gradients within layers [L T-2 ~> m s-2]; may be unallocated
///                       (default-constructed Array4)
/// @param p_atm          The pressure at the ice-ocean or atmosphere-ocean [R L2 T-2 ~> Pa]; may be
///                       unallocated (default-constructed Array4)
/// @param e_sal          The bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
/// @param e_tide_eq      Bottom geopotential anomaly due to tidal forces from astronomical sources
///                       [Z ~> m].
/// @param e_tide_sal     Bottom geopotential anomaly due to harmonic self-attraction and loading
///                       specific to tides, in depth units [Z ~> m].
/// @param pbce           The baroclinic pressure anomaly in each layer due to free surface height
///                       anomalies [L2 T-2 H-1 ~> m s-2]; may be unallocated (default-constructed
///                       Array4)
/// @param eta            Free surface height [H ~> m]; may be unallocated (default-constructed
///                       Array4)
///
void PressureForce_Mont_Bouss(const Box& bxH0,
                              const Box& bxU0,
                              const Box& bxV0,
                              const Box& bxHface,
                              const Box& bxHbuf,
                              const Box& bxHisop,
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
                              const Real g_Earth,
                              const Real vgrid_Rho0,
                              const Real H_to_Z,
                              const Real Z_to_H,
                              const Real dZ_subroundoff,
                              const int nk_rho_varies,
                              Array4<const Real> const& Rlay,
                              Array4<const Real> const& g_prime,
                              const PF_Mont_opts_CS_C& CS,
                              Array4<Real>       const& PFu_bc_diag,
                              Array4<Real>       const& PFv_bc_diag,
                              Array4<const Real> const& p_atm,
                              Array4<const Real> const& e_sal,
                              Array4<const Real> const& e_tide_eq,
                              Array4<const Real> const& e_tide_sal,
                              Array4<Real>       const& pbce,
                              Array4<Real>       const& eta);

} // namespace MOM
