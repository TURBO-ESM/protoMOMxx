// SKILLS: 0.3.3
#pragma once
///
/// @file mom_density_integrals.hpp
/// @brief Box-level AMReX kernel declarations for the MOM6 integrals of density.
///
#include <AMReX_Box.H>
#include <AMReX_Array4.H>

#include "mom_density_integrals_kernel.hpp"

namespace MOM {
using amrex::Box;
using amrex::Array4;
using amrex::Real;

///
/// @brief Calculates (by numerical quadrature) integrals of pressure anomalies across layers,
///        which are required for calculating the finite-volume form pressure accelerations in a
///        Boussinesq model.
///
/// @param bxH0                  The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0                  The B-grid-index box of the whole column,
///                              [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxHface               h-points on both sides of the u and v faces,
///                              [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param T                     Potential temperature of the layer [C ~> degC]
/// @param S                     Salinity of the layer [S ~> ppt]
/// @param e                     Height of interfaces [Z ~> m]
/// @param rho_ref               A mean density [R ~> kg m-3], that is subtracted out to reduce the
///                              magnitude of each of the integrals.
/// @param rho_0                 A density [R ~> kg m-3], that is used to calculate the pressure
///                              (as p~=-z*rho_0*G_e) used in the equation of state.
/// @param G_e                   The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param EOS                   Equation of state structure
/// @param dpa                   The change in the pressure anomaly across the layer
///                              [R L2 T-2 ~> Pa]
/// @param intz_dpa              The integral through the thickness of the layer of the pressure
///                              anomaly relative to the anomaly at the top of the layer
///                              [R L2 Z T-2 ~> Pa m]; may be unallocated (default-constructed
///                              Array4)
/// @param intx_dpa              The integral in x of the difference between the pressure anomaly
///                              at the top and bottom of the layer divided by the x grid spacing
///                              [R L2 T-2 ~> Pa]; may be unallocated (default-constructed Array4)
/// @param inty_dpa              The integral in y of the difference between the pressure anomaly
///                              at the top and bottom of the layer divided by the y grid spacing
///                              [R L2 T-2 ~> Pa]; may be unallocated (default-constructed Array4)
/// @param bathyT                The depth of the bathymetry [Z ~> m]; may be unallocated
///                              (default-constructed Array4)
/// @param SSH                   The sea surface height [Z ~> m]; may be unallocated
///                              (default-constructed Array4)
/// @param dz_neglect            A minuscule thickness change [Z ~> m]
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param use_inaccurate_form   If true, uses an inaccurate form of density anomalies, as was used
///                              prior to March 2018.
/// @param Z_0p                  The height at which the pressure is 0 [Z ~> m]; may be unallocated
///                              (default-constructed Array4)
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param h_nv                  Nonvanished height [Z ~> m]
///
void int_density_dz_generic_pcm(const Box& bxH0,
                                const Box& bxQ0,
                                const Box& bxHface,
                                Array4<const Real> const& T,
                                Array4<const Real> const& S,
                                Array4<const Real> const& e,
                                const Real rho_ref,
                                const Real rho_0,
                                const Real G_e,
                                const EOS_C& EOS,
                                Array4<Real>       const& dpa,
                                Array4<Real>       const& intz_dpa,
                                Array4<Real>       const& intx_dpa,
                                Array4<Real>       const& inty_dpa,
                                Array4<const Real> const& bathyT,
                                Array4<const Real> const& SSH,
                                const Real dz_neglect,
                                const int MassWghtInterp,
                                const bool use_inaccurate_form,
                                Array4<const Real> const& Z_0p,
                                const bool MassWghtInterpVanOnly,
                                const Real h_nv);

///
/// @brief Calculates integrals of specific volume anomalies in pressure across layers, which are
///        required for calculating the finite-volume form pressure accelerations in a
///        non-Boussinesq model.  There are essentially no free assumptions, apart from the use of
///        Boole's rule quadrature to do the integrals.
///
/// @param bxH0                  The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0                  The B-grid-index box of the whole column,
///                              [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxHdza                h-points where dza is computed, [is-halo:ie+halo, js-halo:je+halo,
///                              ks:ke], extended to [Isq:Ieq+1] in i if intx_dza is computed and to
///                              [Jsq:Jeq+1] in j if inty_dza is computed
/// @param T                     Potential temperature of the layer [C ~> degC]
/// @param S                     Salinity of the layer [S ~> ppt]
/// @param p                     Interface pressures [R L2 T-2 ~> Pa]
/// @param alpha_ref             A mean specific volume that is subtracted out to reduce the
///                              magnitude of each of the integrals [R-1 ~> m3 kg-1].  The
///                              calculation is mathematically identical with different values of
///                              alpha_ref, but alpha_ref alters the effects of roundoff, and
///                              answers do change.
/// @param EOS                   Equation of state structure
/// @param dza                   The change in the geopotential anomaly across the layer
///                              [L2 T-2 ~> m2 s-2]
/// @param intp_dza              The integral in pressure through the layer of the geopotential
///                              anomaly relative to the anomaly at the bottom of the layer
///                              [R L4 T-4 ~> Pa m2 s-2]; may be unallocated (default-constructed
///                              Array4)
/// @param intx_dza              The integral in x of the difference between the geopotential
///                              anomaly at the top and bottom of the layer divided by the x grid
///                              spacing [L2 T-2 ~> m2 s-2]; may be unallocated (default-constructed
///                              Array4)
/// @param inty_dza              The integral in y of the difference between the geopotential
///                              anomaly at the top and bottom of the layer divided by the y grid
///                              spacing [L2 T-2 ~> m2 s-2]; may be unallocated (default-constructed
///                              Array4)
/// @param bathyP                The pressure at the bathymetry [R L2 T-2 ~> Pa]; may be unallocated
///                              (default-constructed Array4)
/// @param P_surf                The pressure at the ocean surface [R L2 T-2 ~> Pa]; may be
///                              unallocated (default-constructed Array4)
/// @param dP_neglect            A minuscule pressure change with the same units as p_t
///                              [R L2 T-2 ~> Pa]
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param p_nv                  Nonvanished pressure [R L2 T-2 ~> Pa]
///
void int_spec_vol_dp_generic_pcm(const Box& bxH0,
                                 const Box& bxQ0,
                                 const Box& bxHdza,
                                 Array4<const Real> const& T,
                                 Array4<const Real> const& S,
                                 Array4<const Real> const& p,
                                 const Real alpha_ref,
                                 const EOS_C& EOS,
                                 Array4<Real>       const& dza,
                                 Array4<Real>       const& intp_dza,
                                 Array4<Real>       const& intx_dza,
                                 Array4<Real>       const& inty_dza,
                                 Array4<const Real> const& bathyP,
                                 Array4<const Real> const& P_surf,
                                 const Real dP_neglect,
                                 const int MassWghtInterp,
                                 const bool MassWghtInterpVanOnly,
                                 const Real p_nv);

///
/// @brief Computes the vertical (in-layer) integral of the pressure anomaly for a PLM
///        reconstruction by 5-point Boole's-rule quadrature, filling dpa and optionally its
///        vertical integral intz_dpa.
///
/// @param bxHface         h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param T_t             Potential temperature at the top of the layer [C ~> degC]
/// @param T_b             Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t             Salinity at the top of the layer [S ~> ppt]
/// @param S_b             Salinity at the bottom of the layer [S ~> ppt]
/// @param e               Height of interfaces between layers [Z ~> m]
/// @param z0pres          The height at which the pressure is 0 [Z ~> m]
/// @param dpa             The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param intz_dpa        The vertical integral through the layer of the pressure anomaly relative
///                        to the anomaly at the top of the layer [R L2 T-2 Z ~> Pa m]; may be
///                        unallocated (default-constructed Array4)
/// @param GxRho           The gravitational acceleration times a mean density used to convert
///                        heights to pressures [R L2 T-2 Z-1 ~> Pa m-1]
/// @param G_e             The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param use_rho_ref     If true, subtract rho_ref inside the EOS call; otherwise subtract it
///                        after computing the in-situ density
/// @param use_stanley_eos If true, use the Stanley parameterization that accounts for the sub-grid
///                        T and S variances
/// @param rho_ref         A mean density [R ~> kg m-3] subtracted out to reduce the magnitude of
///                        each of the integrals
/// @param EOS             Equation of state structure
///
void generic_plm_update_dpa(const Box& bxHface,
                            Array4<const Real> const& T_t,
                            Array4<const Real> const& T_b,
                            Array4<const Real> const& S_t,
                            Array4<const Real> const& S_b,
                            Array4<const Real> const& e,
                            Array4<const Real> const& z0pres,
                            Array4<Real>       const& dpa,
                            Array4<Real>       const& intz_dpa,
                            const Real GxRho,
                            const Real G_e,
                            const bool use_rho_ref,
                            const bool use_stanley_eos,
                            const Real rho_ref,
                            const EOS_C& EOS);

///
/// @brief Computes the integral in the x-direction of the pressure anomaly difference for a PLM
///        reconstruction by 5-point Boole's-rule quadrature, filling intx_dpa.
///
/// @param bxU0                   The u-point box of the whole column
/// @param T_t                    Potential temperature at the top of the layer [C ~> degC]
/// @param T_b                    Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t                    Salinity at the top of the layer [S ~> ppt]
/// @param S_b                    Salinity at the bottom of the layer [S ~> ppt]
/// @param e                      Height of interfaces between layers [Z ~> m]
/// @param bathyT                 The depth of the bathymetry [Z ~> m]
/// @param z0pres                 The height at which the pressure is 0 [Z ~> m]
/// @param dpa                    The vertically-integrated pressure anomaly at the tracer points,
///                               used as the horizontal end points [R L2 T-2 ~> Pa]
/// @param intx_dpa               The integral in x of the difference between the pressure anomaly
///                               at the top and bottom of the layer divided by the x grid spacing
///                               [R L2 T-2 ~> Pa]
/// @param GxRho                  The gravitational acceleration times a mean density used to
///                               convert heights to pressures [R L2 T-2 Z-1 ~> Pa m-1]
/// @param G_e                    The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param dz_subroundoff         A negligible height difference used to avoid division by zero in
///                               the mass weighting [Z ~> m]
/// @param massWeightToggle       1 to enable bottom mass weighting of the T and S edge values near
///                               topography, 0 to disable it
/// @param TopWeightToggle        1 to enable top mass weighting of the T and S edge values, 0 to
///                               disable it
/// @param massWeightNVonlyToggle 0 to restrict mass weighting to vanished layers only, 1 to allow
///                               it everywhere
/// @param h_nonvanished          The layer thickness above which a layer is considered
///                               non-vanished [Z ~> m]
/// @param use_rho_ref            If true, subtract rho_ref inside the EOS call; otherwise subtract
///                               it after computing the in-situ density
/// @param use_stanley_eos        If true, use the Stanley parameterization that accounts for the
///                               sub-grid T and S variances
/// @param rho_ref                A mean density [R ~> kg m-3] subtracted out to reduce the
///                               magnitude of each of the integrals
/// @param EOS                    Equation of state structure
///
void generic_plm_update_intx_dpa(const Box& bxU0,
                                 Array4<const Real> const& T_t,
                                 Array4<const Real> const& T_b,
                                 Array4<const Real> const& S_t,
                                 Array4<const Real> const& S_b,
                                 Array4<const Real> const& e,
                                 Array4<const Real> const& bathyT,
                                 Array4<const Real> const& z0pres,
                                 Array4<const Real> const& dpa,
                                 Array4<Real>       const& intx_dpa,
                                 const Real GxRho,
                                 const Real G_e,
                                 const Real dz_subroundoff,
                                 const Real massWeightToggle,
                                 const Real TopWeightToggle,
                                 const Real massWeightNVonlyToggle,
                                 const Real h_nonvanished,
                                 const bool use_rho_ref,
                                 const bool use_stanley_eos,
                                 const Real rho_ref,
                                 const EOS_C& EOS);

///
/// @brief Computes the integral in the y-direction of the pressure anomaly difference for a PLM
///        reconstruction by 5-point Boole's-rule quadrature, filling inty_dpa.
///
/// @param bxV0                   The v-point box of the whole column
/// @param T_t                    Potential temperature at the top of the layer [C ~> degC]
/// @param T_b                    Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t                    Salinity at the top of the layer [S ~> ppt]
/// @param S_b                    Salinity at the bottom of the layer [S ~> ppt]
/// @param e                      Height of interfaces between layers [Z ~> m]
/// @param bathyT                 The depth of the bathymetry [Z ~> m]
/// @param z0pres                 The height at which the pressure is 0 [Z ~> m]
/// @param dpa                    The vertically-integrated pressure anomaly at the tracer points,
///                               used as the horizontal end points [R L2 T-2 ~> Pa]
/// @param inty_dpa               The integral in y of the difference between the pressure anomaly
///                               at the top and bottom of the layer divided by the y grid spacing
///                               [R L2 T-2 ~> Pa]
/// @param GxRho                  The gravitational acceleration times a mean density used to
///                               convert heights to pressures [R L2 T-2 Z-1 ~> Pa m-1]
/// @param G_e                    The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param dz_subroundoff         A negligible height difference used to avoid division by zero in
///                               the mass weighting [Z ~> m]
/// @param massWeightToggle       1 to enable bottom mass weighting of the T and S edge values near
///                               topography, 0 to disable it
/// @param TopWeightToggle        1 to enable top mass weighting of the T and S edge values, 0 to
///                               disable it
/// @param massWeightNVonlyToggle 0 to restrict mass weighting to vanished layers only, 1 to allow
///                               it everywhere
/// @param h_nonvanished          The layer thickness above which a layer is considered
///                               non-vanished [Z ~> m]
/// @param use_rho_ref            If true, subtract rho_ref inside the EOS call; otherwise subtract
///                               it after computing the in-situ density
/// @param use_stanley_eos        If true, use the Stanley parameterization that accounts for the
///                               sub-grid T and S variances
/// @param rho_ref                A mean density [R ~> kg m-3] subtracted out to reduce the
///                               magnitude of each of the integrals
/// @param EOS                    Equation of state structure
///
void generic_plm_update_inty_dpa(const Box& bxV0,
                                 Array4<const Real> const& T_t,
                                 Array4<const Real> const& T_b,
                                 Array4<const Real> const& S_t,
                                 Array4<const Real> const& S_b,
                                 Array4<const Real> const& e,
                                 Array4<const Real> const& bathyT,
                                 Array4<const Real> const& z0pres,
                                 Array4<const Real> const& dpa,
                                 Array4<Real>       const& inty_dpa,
                                 const Real GxRho,
                                 const Real G_e,
                                 const Real dz_subroundoff,
                                 const Real massWeightToggle,
                                 const Real TopWeightToggle,
                                 const Real massWeightNVonlyToggle,
                                 const Real h_nonvanished,
                                 const bool use_rho_ref,
                                 const bool use_stanley_eos,
                                 const Real rho_ref,
                                 const EOS_C& EOS);

///
/// @brief Compute pressure gradient force integrals for layer "k" and the case where T and S
///        are parabolic profiles
///
///        This subroutine calculates (by numerical quadrature) integrals of pressure anomalies
///        across layers, which are required for calculating the finite-volume form pressure
///        accelerations in a Boussinesq model.  The one potentially dodgy assumption here is that
///        rho_0 is used both in the denominator of the accelerations, and in the pressure used
///        to calculated density (the latter being -z*rho_0*G_e).  These two uses could be
///        separated if need be.
///
///        It is assumed that the salinity and temperature profiles are parabolic in the vertical.
///        The top and bottom values within each layer are provided and a parabolic interpolation
///        is used to compute intermediate values.
///
/// @param bxH0                  The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0                  The B-grid-index box of the whole column,
///                              [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxHface               h-points on both sides of the u and v faces,
///                              [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param T                     The potential temperature of the layer [C ~> degC]
/// @param S                     The salinity of the layer [S ~> ppt]
/// @param T_t                   Potential temperature at the cell top [C ~> degC]
/// @param T_b                   Potential temperature at the cell bottom [C ~> degC]
/// @param S_t                   Salinity at the cell top [S ~> ppt]
/// @param S_b                   Salinity at the cell bottom [S ~> ppt]
/// @param e                     Height of interfaces [Z ~> m]
/// @param rho_ref               A mean density [R ~> kg m-3], that is subtracted out to reduce the
///                              magnitude of each of the integrals.
/// @param rho_0                 A density [R ~> kg m-3], that is used to calculate the pressure
///                              (as p~=-z*rho_0*G_e) used in the equation of state.
/// @param G_e                   The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param dz_subroundoff        A minuscule thickness change [Z ~> m]
/// @param bathyT                The depth of the bathymetry [Z ~> m]
/// @param EOS                   Equation of state structure
/// @param use_stanley_eos       If true, turn on Stanley SGS T variance parameterization
/// @param dpa                   The change in the pressure anomaly across the layer
///                              [R L2 T-2 ~> Pa]
/// @param intz_dpa              The integral through the thickness of the layer of the pressure
///                              anomaly relative to the anomaly at the top of the layer
///                              [R L2 Z T-2 ~> Pa m]; may be unallocated (default-constructed
///                              Array4)
/// @param intx_dpa              The integral in x of the difference between the pressure anomaly
///                              at the top and bottom of the layer divided by the x grid spacing
///                              [R L2 T-2 ~> Pa]; may be unallocated (default-constructed Array4)
/// @param inty_dpa              The integral in y of the difference between the pressure anomaly
///                              at the top and bottom of the layer divided by the y grid spacing
///                              [R L2 T-2 ~> Pa]; may be unallocated (default-constructed Array4)
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param Z_0p                  The height at which the pressure is 0 [Z ~> m]; may be unallocated
///                              (default-constructed Array4)
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param h_nv                  Nonvanished height [Z ~> m]
///
void int_density_dz_generic_ppm(const Box& bxH0,
                                const Box& bxQ0,
                                const Box& bxHface,
                                Array4<const Real> const& T,
                                Array4<const Real> const& S,
                                Array4<const Real> const& T_t,
                                Array4<const Real> const& T_b,
                                Array4<const Real> const& S_t,
                                Array4<const Real> const& S_b,
                                Array4<const Real> const& e,
                                const Real rho_ref,
                                const Real rho_0,
                                const Real G_e,
                                const Real dz_subroundoff,
                                Array4<const Real> const& bathyT,
                                const EOS_C& EOS,
                                const bool use_stanley_eos,
                                Array4<Real>       const& dpa,
                                Array4<Real>       const& intz_dpa,
                                Array4<Real>       const& intx_dpa,
                                Array4<Real>       const& inty_dpa,
                                const int MassWghtInterp,
                                Array4<const Real> const& Z_0p,
                                const bool MassWghtInterpVanOnly,
                                const Real h_nv);

///
/// @brief This subroutine calculates integrals of specific volume anomalies in pressure across
///        layers, which are required for calculating the finite-volume form pressure accelerations
///        in a non-Boussinesq model.  There are essentially no free assumptions, apart from the use
///        of Boole's rule quadrature to do the integrals.
///
/// @param bxH0                  The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0                  The B-grid-index box of the whole column,
///                              [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxHface               h-points on both sides of the u and v faces,
///                              [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param T_t                   Potential temperature at the top of the layer [C ~> degC]
/// @param T_b                   Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t                   Salinity at the top the layer [S ~> ppt]
/// @param S_b                   Salinity at the bottom the layer [S ~> ppt]
/// @param p                     Interface pressures [R L2 T-2 ~> Pa]
/// @param alpha_ref             A mean specific volume that is subtracted out to reduce the
///                              magnitude of each of the integrals [R-1 ~> m3 kg-1].  The
///                              calculation is mathematically identical with different values of
///                              alpha_ref, but alpha_ref alters the effects of roundoff, and
///                              answers do change.
/// @param dP_neglect            A miniscule pressure change with the same units as p_t
///                              [R L2 T-2 ~> Pa]
/// @param bathyP                The pressure at the bathymetry [R L2 T-2 ~> Pa]
/// @param EOS                   Equation of state structure
/// @param dza                   The change in the geopotential anomaly across the layer
///                              [L2 T-2 ~> m2 s-2]
/// @param intp_dza              The integral in pressure through the layer of the geopotential
///                              anomaly relative to the anomaly at the bottom of the layer
///                              [R L4 T-4 ~> Pa m2 s-2]; may be unallocated (default-constructed
///                              Array4)
/// @param intx_dza              The integral in x of the difference between the geopotential
///                              anomaly at the top and bottom of the layer divided by the x grid
///                              spacing [L2 T-2 ~> m2 s-2]; may be unallocated (default-constructed
///                              Array4)
/// @param inty_dza              The integral in y of the difference between the geopotential
///                              anomaly at the top and bottom of the layer divided by the y grid
///                              spacing [L2 T-2 ~> m2 s-2]; may be unallocated (default-constructed
///                              Array4)
/// @param P_surf                The pressure at the ocean surface [R L2 T-2 ~> Pa]; may be
///                              unallocated (default-constructed Array4)
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param p_nv                  Nonvanished pressure [R L2 T-2 ~> Pa]
///
void int_spec_vol_dp_generic_plm(const Box& bxH0,
                                 const Box& bxQ0,
                                 const Box& bxHface,
                                 Array4<const Real> const& T_t,
                                 Array4<const Real> const& T_b,
                                 Array4<const Real> const& S_t,
                                 Array4<const Real> const& S_b,
                                 Array4<const Real> const& p,
                                 const Real alpha_ref,
                                 const Real dP_neglect,
                                 Array4<const Real> const& bathyP,
                                 const EOS_C& EOS,
                                 Array4<Real>       const& dza,
                                 Array4<Real>       const& intp_dza,
                                 Array4<Real>       const& intx_dza,
                                 Array4<Real>       const& inty_dza,
                                 Array4<const Real> const& P_surf,
                                 const int MassWghtInterp,
                                 const bool MassWghtInterpVanOnly,
                                 const Real p_nv);

///
/// @brief Diagnose the fractional mass weighting in a layer that might be used with a Boussinesq
///        calculation.
///
/// @param bxH0                  The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxU0                  The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0                  The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param e                     Height of interfaces [Z ~> m]
/// @param bathyT                The depth of the bathymetry [Z ~> m]
/// @param SSH                   The sea surface height [Z ~> m]
/// @param dz_neglect            A minuscule thickness change [Z ~> m]
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param MassWt_u              The fractional mass weighting at u-points [nondim]
/// @param MassWt_v              The fractional mass weighting at v-points [nondim]
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param h_nv                  Nonvanished height [Z ~> m]
///
void diagnose_mass_weight_Z(const Box& bxH0,
                            const Box& bxU0,
                            const Box& bxV0,
                            Array4<const Real> const& e,
                            Array4<const Real> const& bathyT,
                            Array4<const Real> const& SSH,
                            const Real dz_neglect,
                            const int MassWghtInterp,
                            Array4<Real>       const& MassWt_u,
                            Array4<Real>       const& MassWt_v,
                            const bool MassWghtInterpVanOnly,
                            const Real h_nv);

///
/// @brief Diagnose the fractional mass weighting in a layer that might be used with a
///        non-Boussinesq calculation.
///
/// @param bxH0                  The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxU0                  The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0                  The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param p                     Interface pressures [R L2 T-2 ~> Pa].
/// @param bathyP                The pressure at the bathymetry [R L2 T-2 ~> Pa]
/// @param P_surf                The pressure at the ocean surface [R L2 T-2 ~> Pa]
/// @param dP_neglect            A miniscule pressure change with the same units as p_t
///                              [R L2 T-2 ~> Pa]
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param MassWt_u              The fractional mass weighting at u-points [nondim]
/// @param MassWt_v              The fractional mass weighting at v-points [nondim]
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param p_nv                  Nonvanished pressure [R L2 T-2 ~> Pa]
///
void diagnose_mass_weight_p(const Box& bxH0,
                            const Box& bxU0,
                            const Box& bxV0,
                            Array4<const Real> const& p,
                            Array4<const Real> const& bathyP,
                            Array4<const Real> const& P_surf,
                            const Real dP_neglect,
                            const int MassWghtInterp,
                            Array4<Real>       const& MassWt_u,
                            Array4<Real>       const& MassWt_v,
                            const bool MassWghtInterpVanOnly,
                            const Real p_nv);

///
/// @brief Compute pressure gradient force integrals by quadrature for the case where T and S are
///        linear profiles.
///
/// @param bxU0                  The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0                  The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHface               h-points on both sides of the u and v faces,
///                              [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param T_t                   Potential temperature at the cell top [C ~> degC]
/// @param T_b                   Potential temperature at the cell bottom [C ~> degC]
/// @param S_t                   Salinity at the cell top [S ~> ppt]
/// @param S_b                   Salinity at the cell bottom [S ~> ppt]
/// @param e                     Height of interfaces [Z ~> m]
/// @param rho_ref               A mean density [R ~> kg m-3], that is subtracted out to reduce the
///                              magnitude of each of the integrals.
/// @param rho_0                 A density [R ~> kg m-3], that is used to calculate the pressure
///                              (as p~=-z*rho_0*G_e) used in the equation of state.
/// @param G_e                   The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param dz_subroundoff        A minuscule thickness change [Z ~> m]
/// @param bathyT                The depth of the bathymetry [Z ~> m]
/// @param EOS                   Equation of state structure
/// @param use_stanley_eos       If true, turn on Stanley SGS T variance parameterization
/// @param dpa                   The change in the pressure anomaly across the layer
///                              [R L2 T-2 ~> Pa]
/// @param intz_dpa              The integral through the thickness of the layer of the pressure
///                              anomaly relative to the anomaly at the top of the layer
///                              [R L2 Z T-2 ~> Pa m]; may be unallocated (default-constructed
///                              Array4)
/// @param intx_dpa              The integral in x of the difference between the pressure anomaly
///                              at the top and bottom of the layer divided by the x grid spacing
///                              [R L2 T-2 ~> Pa]; may be unallocated (default-constructed Array4)
/// @param inty_dpa              The integral in y of the difference between the pressure anomaly
///                              at the top and bottom of the layer divided by the y grid spacing
///                              [R L2 T-2 ~> Pa]; may be unallocated (default-constructed Array4)
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param use_inaccurate_form   If true, uses an inaccurate form of density anomalies, as was used
///                              prior to March 2018.
/// @param Z_0p                  The height at which the pressure is 0 [Z ~> m]; may be unallocated
///                              (default-constructed Array4)
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param h_nv                  Nonvanished height [Z ~> m]
///
void int_density_dz_generic_plm(const Box& bxU0,
                                const Box& bxV0,
                                const Box& bxHface,
                                Array4<const Real> const& T_t,
                                Array4<const Real> const& T_b,
                                Array4<const Real> const& S_t,
                                Array4<const Real> const& S_b,
                                Array4<const Real> const& e,
                                const Real rho_ref,
                                const Real rho_0,
                                const Real G_e,
                                const Real dz_subroundoff,
                                Array4<const Real> const& bathyT,
                                const EOS_C& EOS,
                                const bool use_stanley_eos,
                                Array4<Real>       const& dpa,
                                Array4<Real>       const& intz_dpa,
                                Array4<Real>       const& intx_dpa,
                                Array4<Real>       const& inty_dpa,
                                const int MassWghtInterp,
                                const bool use_inaccurate_form,
                                Array4<const Real> const& Z_0p,
                                const bool MassWghtInterpVanOnly,
                                const Real h_nv);

///
/// @brief The implementation of int_density_dz, for layers kstart to kend of array containers.
///
/// @param bxH0                  The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0                  The B-grid-index box of the whole column,
///                              [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxU0                  The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0                  The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHface               h-points on both sides of the u and v faces,
///                              [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param T                     Potential temperature referenced to the surface [C ~> degC]
/// @param S                     Salinity [S ~> ppt]
/// @param e                     Height of interfaces [Z ~> m]
/// @param rho_ref               A mean density [R ~> kg m-3], that is subtracted out to reduce the
///                              magnitude of each of the integrals.
/// @param rho_0                 A density [R ~> kg m-3], that is used to calculate the pressure
///                              (as p~=-z*rho_0*G_e) used in the equation of state.
/// @param G_e                   The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param EOS                   Equation of state structure
/// @param dpa                   The change in the pressure anomaly across the layer
///                              [R L2 T-2 ~> Pa]
/// @param intz_dpa              The integral through the thickness of the layer of the pressure
///                              anomaly relative to the anomaly at the top of the layer
///                              [R L2 Z T-2 ~> Pa m]; may be unallocated (default-constructed Array4)
/// @param intx_dpa              The integral in x of the difference between the pressure anomaly
///                              at the top and bottom of the layer divided by the x grid spacing
///                              [R L2 T-2 ~> Pa]; may be unallocated (default-constructed Array4)
/// @param inty_dpa              The integral in y of the difference between the pressure anomaly
///                              at the top and bottom of the layer divided by the y grid spacing
///                              [R L2 T-2 ~> Pa]; may be unallocated (default-constructed Array4)
/// @param bathyT                The depth of the bathymetry [Z ~> m]; may be unallocated
///                              (default-constructed Array4)
/// @param SSH                   The sea surface height [Z ~> m]; may be unallocated
///                              (default-constructed Array4)
/// @param dz_neglect            A minuscule thickness change [Z ~> m]
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param Z_0p                  The height at which the pressure is 0 [Z ~> m]; may be unallocated
///                              (default-constructed Array4)
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param h_nv                  Nonvanished height [Z ~> m]
///
void int_density_dz_tr(const Box& bxH0,
                       const Box& bxQ0,
                       const Box& bxU0,
                       const Box& bxV0,
                       const Box& bxHface,
                       Array4<const Real> const& T,
                       Array4<const Real> const& S,
                       Array4<const Real> const& e,
                       const Real rho_ref,
                       const Real rho_0,
                       const Real G_e,
                       const EOS_C& EOS,
                       Array4<Real>       const& dpa,
                       Array4<Real>       const& intz_dpa,
                       Array4<Real>       const& intx_dpa,
                       Array4<Real>       const& inty_dpa,
                       Array4<const Real> const& bathyT,
                       Array4<const Real> const& SSH,
                       const Real dz_neglect,
                       const int MassWghtInterp,
                       Array4<const Real> const& Z_0p,
                       const bool MassWghtInterpVanOnly,
                       const Real h_nv);

///
/// @brief The implementation of int_specific_vol_dp, for layers kstart to kend of array containers.
///
/// @param bxH0                  The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0                  The B-grid-index box of the whole column,
///                              [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxU0                  The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0                  The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHdza                h-points where dza is computed, [is-halo:ie+halo, js-halo:je+halo,
///                              ks:ke], extended to [Isq:Ieq+1] in i if intx_dza is computed and to
///                              [Jsq:Jeq+1] in j if inty_dza is computed
/// @param T                     Potential temperature referenced to the surface [C ~> degC]
/// @param S                     Salinity [S ~> ppt]
/// @param p                     Interface pressures [R L2 T-2 ~> Pa].
/// @param alpha_ref             A mean specific volume that is subtracted out to reduce the
///                              magnitude of each of the integrals [R-1 ~> m3 kg-1]. The
///                              calculation is mathematically identical with different values of
///                              alpha_ref, but this reduces the effects of roundoff.
/// @param EOS                   Equation of state structure
/// @param dza                   The change in the geopotential anomaly across the layer
///                              [L2 T-2 ~> m2 s-2]
/// @param intp_dza              The integral in pressure through the layer of the geopotential
///                              anomaly relative to the anomaly at the bottom of the layer
///                              [R L4 T-4 ~> Pa m2 s-2]; may be unallocated (default-constructed Array4)
/// @param intx_dza              The integral in x of the difference between the geopotential
///                              anomaly at the top and bottom of the layer divided by the x grid
///                              spacing [L2 T-2 ~> m2 s-2]; may be unallocated (default-constructed Array4)
/// @param inty_dza              The integral in y of the difference between the geopotential
///                              anomaly at the top and bottom of the layer divided by the y grid
///                              spacing [L2 T-2 ~> m2 s-2]; may be unallocated (default-constructed Array4)
/// @param bathyP                The pressure at the bathymetry [R L2 T-2 ~> Pa]; may be unallocated
///                              (default-constructed Array4)
/// @param P_surf                The pressure at the ocean surface [R L2 T-2 ~> Pa]; may be
///                              unallocated (default-constructed Array4)
/// @param dP_tiny               A minuscule pressure change with the same units as p_t
///                              [R L2 T-2 ~> Pa]
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param p_nv                  Nonvanished pressure [R L2 T-2 ~> Pa]
///
void int_specific_vol_dp_tr(const Box& bxH0,
                            const Box& bxQ0,
                            const Box& bxU0,
                            const Box& bxV0,
                            const Box& bxHdza,
                            Array4<const Real> const& T,
                            Array4<const Real> const& S,
                            Array4<const Real> const& p,
                            const Real alpha_ref,
                            const EOS_C& EOS,
                            Array4<Real>       const& dza,
                            Array4<Real>       const& intp_dza,
                            Array4<Real>       const& intx_dza,
                            Array4<Real>       const& inty_dza,
                            Array4<const Real> const& bathyP,
                            Array4<const Real> const& P_surf,
                            const Real dP_tiny,
                            const int MassWghtInterp,
                            const bool MassWghtInterpVanOnly,
                            const Real p_nv);

} // namespace MOM
