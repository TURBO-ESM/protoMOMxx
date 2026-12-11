// SKILLS: 0.3.3
#pragma once
/// @file turbotmp_mom_density_integrals_bridge.h
/// @brief extern "C" bridge declarations between the MOM6 Fortran shims in
///        MOM_density_integrals and the AMReX kernels (temporary turbotmp layer).

#include <stdbool.h>

#include "turbotmp_bridge_c_types.h"

/// Defined in mom_eos_kernel.hpp -- field-for-field mirror of the Fortran bind(C) type of the
/// same name.
struct EOS_C;
/// @brief Alias letting C callers spell the equation of state structure without the `struct`
/// keyword.
typedef struct EOS_C EOS_C;
/// Defined in turbotmp_mom_pressureforce_tv.hpp -- field-for-field mirror of the Fortran
/// bind(C) type of the same name.
struct PressureForce_tv_C;
/// @brief Alias letting C callers spell the thermodynamic variables without the `struct` keyword.
typedef struct PressureForce_tv_C PressureForce_tv_C;

#ifdef __cplusplus
extern "C" {
#endif

/// @brief Bridge for the MOM6 int_density_dz_generic_pcm subroutine.
///
/// @param bxH0_HOST             The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0_HOST             The B-grid-index box of the whole column,
///                              [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxHface_HOST          h-points on both sides of the u and v faces,
///                              [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param T_HOST                Potential temperature of the layer [C ~> degC]
/// @param S_HOST                Salinity of the layer [S ~> ppt]
/// @param e_HOST                Height of interfaces [Z ~> m]
/// @param rho_ref               A mean density [R ~> kg m-3], that is subtracted out to reduce the
///                              magnitude of each of the integrals.
/// @param rho_0                 A density [R ~> kg m-3], that is used to calculate the pressure
///                              (as p~=-z*rho_0*G_e) used in the equation of state.
/// @param G_e                   The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param EOS_HOST              Equation of state structure
/// @param dpa_HOST              The change in the pressure anomaly across the layer
///                              [R L2 T-2 ~> Pa]
/// @param intz_dpa_HOST         The integral through the thickness of the layer of the pressure
///                              anomaly relative to the anomaly at the top of the layer
///                              [R L2 Z T-2 ~> Pa m]; may be unallocated (data == nullptr)
/// @param intx_dpa_HOST         The integral in x of the difference between the pressure anomaly
///                              at the top and bottom of the layer divided by the x grid spacing
///                              [R L2 T-2 ~> Pa]; may be unallocated (data == nullptr)
/// @param inty_dpa_HOST         The integral in y of the difference between the pressure anomaly
///                              at the top and bottom of the layer divided by the y grid spacing
///                              [R L2 T-2 ~> Pa]; may be unallocated (data == nullptr)
/// @param bathyT_HOST           The depth of the bathymetry [Z ~> m]; may be unallocated
///                              (data == nullptr)
/// @param SSH_HOST              The sea surface height [Z ~> m]; may be unallocated
///                              (data == nullptr)
/// @param dz_neglect            A minuscule thickness change [Z ~> m]
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param use_inaccurate_form   If true, uses an inaccurate form of density anomalies, as was used
///                              prior to March 2018.
/// @param Z_0p_HOST             The height at which the pressure is 0 [Z ~> m]; may be unallocated
///                              (data == nullptr)
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param h_nv                  Nonvanished height [Z ~> m]
void turbotmp_int_density_dz_generic_pcm_bridge(const Box_C* bxH0_HOST,
                                                const Box_C* bxQ0_HOST,
                                                const Box_C* bxHface_HOST,
                                                const RealArray_C* T_HOST,
                                                const RealArray_C* S_HOST,
                                                const RealArray_C* e_HOST,
                                                const double rho_ref,
                                                const double rho_0,
                                                const double G_e,
                                                const EOS_C* EOS_HOST,
                                                RealArray_C* dpa_HOST,
                                                RealArray_C* intz_dpa_HOST,
                                                RealArray_C* intx_dpa_HOST,
                                                RealArray_C* inty_dpa_HOST,
                                                const RealArray_C* bathyT_HOST,
                                                const RealArray_C* SSH_HOST,
                                                const double dz_neglect,
                                                const int MassWghtInterp,
                                                const bool use_inaccurate_form,
                                                const RealArray_C* Z_0p_HOST,
                                                const bool MassWghtInterpVanOnly,
                                                const double h_nv);

/// @brief Bridge for the MOM6 int_spec_vol_dp_generic_pcm subroutine.
///
/// @param bxH0_HOST             The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0_HOST             The B-grid-index box of the whole column,
///                              [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxHdza_HOST           h-points where dza is computed, [is-halo:ie+halo, js-halo:je+halo,
///                              ks:ke], extended to [Isq:Ieq+1] in i if intx_dza is computed and to
///                              [Jsq:Jeq+1] in j if inty_dza is computed
/// @param T_HOST                Potential temperature of the layer [C ~> degC]
/// @param S_HOST                Salinity of the layer [S ~> ppt]
/// @param p_HOST                Interface pressures [R L2 T-2 ~> Pa]
/// @param alpha_ref             A mean specific volume that is subtracted out to reduce the
///                              magnitude of each of the integrals [R-1 ~> m3 kg-1].  The
///                              calculation is mathematically identical with different values of
///                              alpha_ref, but alpha_ref alters the effects of roundoff, and
///                              answers do change.
/// @param EOS_HOST              Equation of state structure
/// @param dza_HOST              The change in the geopotential anomaly across the layer
///                              [L2 T-2 ~> m2 s-2]
/// @param intp_dza_HOST         The integral in pressure through the layer of the geopotential
///                              anomaly relative to the anomaly at the bottom of the layer
///                              [R L4 T-4 ~> Pa m2 s-2]; may be unallocated (data == nullptr)
/// @param intx_dza_HOST         The integral in x of the difference between the geopotential
///                              anomaly at the top and bottom of the layer divided by the x grid
///                              spacing [L2 T-2 ~> m2 s-2]; may be unallocated (data == nullptr)
/// @param inty_dza_HOST         The integral in y of the difference between the geopotential
///                              anomaly at the top and bottom of the layer divided by the y grid
///                              spacing [L2 T-2 ~> m2 s-2]; may be unallocated (data == nullptr)
/// @param bathyP_HOST           The pressure at the bathymetry [R L2 T-2 ~> Pa]; may be unallocated
///                              (data == nullptr)
/// @param P_surf_HOST           The pressure at the ocean surface [R L2 T-2 ~> Pa]; may be
///                              unallocated (data == nullptr)
/// @param dP_neglect            A minuscule pressure change with the same units as p_t
///                              [R L2 T-2 ~> Pa]
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param p_nv                  Nonvanished pressure [R L2 T-2 ~> Pa]
void turbotmp_int_spec_vol_dp_generic_pcm_bridge(const Box_C* bxH0_HOST,
                                                 const Box_C* bxQ0_HOST,
                                                 const Box_C* bxHdza_HOST,
                                                 const RealArray_C* T_HOST,
                                                 const RealArray_C* S_HOST,
                                                 const RealArray_C* p_HOST,
                                                 const double alpha_ref,
                                                 const EOS_C* EOS_HOST,
                                                 RealArray_C* dza_HOST,
                                                 RealArray_C* intp_dza_HOST,
                                                 RealArray_C* intx_dza_HOST,
                                                 RealArray_C* inty_dza_HOST,
                                                 const RealArray_C* bathyP_HOST,
                                                 const RealArray_C* P_surf_HOST,
                                                 const double dP_neglect,
                                                 const int MassWghtInterp,
                                                 const bool MassWghtInterpVanOnly,
                                                 const double p_nv);

/// @brief Bridge for the MOM6 generic_plm_update_dpa subroutine.
///
/// @param bxQ0_HOST        The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxHface_HOST     h-points on both sides of the u and v faces,
///                         [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param niblock          Number of columns per block in the i-direction
/// @param njblock          Number of columns per block in the j-direction
/// @param kstart           The index of the first layer to integrate over
/// @param kend             The index of the last layer to integrate over
/// @param tv_HOST          Thermodynamic variables, used for the sub-grid T and S variances when the
///                         Stanley EOS is active
/// @param T_t_HOST         Potential temperature at the top of the layer [C ~> degC]
/// @param T_b_HOST         Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t_HOST         Salinity at the top of the layer [S ~> ppt]
/// @param S_b_HOST         Salinity at the bottom of the layer [S ~> ppt]
/// @param e_HOST           Height of interfaces between layers [Z ~> m]
/// @param z0pres_HOST      The height at which the pressure is 0 [Z ~> m]
/// @param dpa_HOST         The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param intz_dpa_HOST    The vertical integral through the layer of the pressure anomaly relative
///                         to the anomaly at the top of the layer [R L2 T-2 Z ~> Pa m]; may be
///                         unallocated (data == nullptr)
/// @param GxRho            The gravitational acceleration times a mean density used to convert
///                         heights to pressures [R L2 T-2 Z-1 ~> Pa m-1]
/// @param G_e              The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param use_rho_ref      If true, subtract rho_ref inside the EOS call; otherwise subtract it
///                         after computing the in-situ density
/// @param use_stanley_eos  If true, use the Stanley parameterization that accounts for the sub-grid
///                         T and S variances
/// @param use_varT         If true, the temperature variance tv%varT is used
/// @param use_covarTS      If true, the T-S covariance tv%covarTS is used
/// @param use_varS         If true, the salinity variance tv%varS is used
/// @param rho_ref          A mean density [R ~> kg m-3] subtracted out to reduce the magnitude of
///                         each of the integrals
/// @param EOS_HOST         Equation of state structure
void turbotmp_generic_plm_update_dpa_bridge(const Box_C* bxQ0_HOST,
                                            const Box_C* bxHface_HOST,
                                            const int niblock,
                                            const int njblock,
                                            const int kstart,
                                            const int kend,
                                            const PressureForce_tv_C* tv_HOST,
                                            const RealArray_C* T_t_HOST,
                                            const RealArray_C* T_b_HOST,
                                            const RealArray_C* S_t_HOST,
                                            const RealArray_C* S_b_HOST,
                                            const RealArray_C* e_HOST,
                                            const RealArray_C* z0pres_HOST,
                                            RealArray_C* dpa_HOST,
                                            RealArray_C* intz_dpa_HOST,
                                            const double GxRho,
                                            const double G_e,
                                            const bool use_rho_ref,
                                            const bool use_stanley_eos,
                                            const bool use_varT,
                                            const bool use_covarTS,
                                            const bool use_varS,
                                            const double rho_ref,
                                            const EOS_C* EOS_HOST);

/// @brief Bridge for the MOM6 generic_plm_update_intx_dpa subroutine.
///
/// @param bxH0_HOST              The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0_HOST              The B-grid-index box of the whole column,
///                               [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxU0_HOST              The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param niblock                Number of points per block in the i-direction
/// @param njblock                Number of points per block in the j-direction
/// @param kstart                 The index of the first layer to integrate over
/// @param kend                   The index of the last layer to integrate over
/// @param tv_HOST                Thermodynamic variables, used for the sub-grid T and S variances
///                               when the Stanley EOS is active
/// @param T_t_HOST               Potential temperature at the top of the layer [C ~> degC]
/// @param T_b_HOST               Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t_HOST               Salinity at the top of the layer [S ~> ppt]
/// @param S_b_HOST               Salinity at the bottom of the layer [S ~> ppt]
/// @param e_HOST                 Height of interfaces between layers [Z ~> m]
/// @param bathyT_HOST            The depth of the bathymetry [Z ~> m]
/// @param z0pres_HOST            The height at which the pressure is 0 [Z ~> m]
/// @param dpa_HOST               The vertically-integrated pressure anomaly at the tracer points,
///                               used as the horizontal end points [R L2 T-2 ~> Pa]
/// @param intx_dpa_HOST          The integral in x of the difference between the pressure anomaly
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
/// @param use_varT               If true, the temperature variance tv%varT is used
/// @param use_covarTS            If true, the T-S covariance tv%covarTS is used
/// @param use_varS               If true, the salinity variance tv%varS is used
/// @param rho_ref                A mean density [R ~> kg m-3] subtracted out to reduce the
///                               magnitude of each of the integrals
/// @param EOS_HOST               Equation of state structure
void turbotmp_generic_plm_update_intx_dpa_bridge(const Box_C* bxH0_HOST,
                                                 const Box_C* bxQ0_HOST,
                                                 const Box_C* bxU0_HOST,
                                                 const int niblock,
                                                 const int njblock,
                                                 const int kstart,
                                                 const int kend,
                                                 const PressureForce_tv_C* tv_HOST,
                                                 const RealArray_C* T_t_HOST,
                                                 const RealArray_C* T_b_HOST,
                                                 const RealArray_C* S_t_HOST,
                                                 const RealArray_C* S_b_HOST,
                                                 const RealArray_C* e_HOST,
                                                 const RealArray_C* bathyT_HOST,
                                                 const RealArray_C* z0pres_HOST,
                                                 const RealArray_C* dpa_HOST,
                                                 RealArray_C* intx_dpa_HOST,
                                                 const double GxRho,
                                                 const double G_e,
                                                 const double dz_subroundoff,
                                                 const double massWeightToggle,
                                                 const double TopWeightToggle,
                                                 const double massWeightNVonlyToggle,
                                                 const double h_nonvanished,
                                                 const bool use_rho_ref,
                                                 const bool use_stanley_eos,
                                                 const bool use_varT,
                                                 const bool use_covarTS,
                                                 const bool use_varS,
                                                 const double rho_ref,
                                                 const EOS_C* EOS_HOST);

/// @brief Bridge for the MOM6 generic_plm_update_inty_dpa subroutine.
///
/// @param bxH0_HOST              The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0_HOST              The B-grid-index box of the whole column,
///                               [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxV0_HOST              The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param niblock                Number of points per block in the i-direction
/// @param njblock                Number of points per block in the j-direction
/// @param kstart                 The index of the first layer to integrate over
/// @param kend                   The index of the last layer to integrate over
/// @param tv_HOST                Thermodynamic variables, used for the sub-grid T and S variances
///                               when the Stanley EOS is active
/// @param T_t_HOST               Potential temperature at the top of the layer [C ~> degC]
/// @param T_b_HOST               Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t_HOST               Salinity at the top of the layer [S ~> ppt]
/// @param S_b_HOST               Salinity at the bottom of the layer [S ~> ppt]
/// @param e_HOST                 Height of interfaces between layers [Z ~> m]
/// @param bathyT_HOST            The depth of the bathymetry [Z ~> m]
/// @param z0pres_HOST            The height at which the pressure is 0 [Z ~> m]
/// @param dpa_HOST               The vertically-integrated pressure anomaly at the tracer points,
///                               used as the horizontal end points [R L2 T-2 ~> Pa]
/// @param inty_dpa_HOST          The integral in y of the difference between the pressure anomaly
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
/// @param use_varT               If true, the temperature variance tv%varT is used
/// @param use_covarTS            If true, the T-S covariance tv%covarTS is used
/// @param use_varS               If true, the salinity variance tv%varS is used
/// @param rho_ref                A mean density [R ~> kg m-3] subtracted out to reduce the
///                               magnitude of each of the integrals
/// @param EOS_HOST               Equation of state structure
void turbotmp_generic_plm_update_inty_dpa_bridge(const Box_C* bxH0_HOST,
                                                 const Box_C* bxQ0_HOST,
                                                 const Box_C* bxV0_HOST,
                                                 const int niblock,
                                                 const int njblock,
                                                 const int kstart,
                                                 const int kend,
                                                 const PressureForce_tv_C* tv_HOST,
                                                 const RealArray_C* T_t_HOST,
                                                 const RealArray_C* T_b_HOST,
                                                 const RealArray_C* S_t_HOST,
                                                 const RealArray_C* S_b_HOST,
                                                 const RealArray_C* e_HOST,
                                                 const RealArray_C* bathyT_HOST,
                                                 const RealArray_C* z0pres_HOST,
                                                 const RealArray_C* dpa_HOST,
                                                 RealArray_C* inty_dpa_HOST,
                                                 const double GxRho,
                                                 const double G_e,
                                                 const double dz_subroundoff,
                                                 const double massWeightToggle,
                                                 const double TopWeightToggle,
                                                 const double massWeightNVonlyToggle,
                                                 const double h_nonvanished,
                                                 const bool use_rho_ref,
                                                 const bool use_stanley_eos,
                                                 const bool use_varT,
                                                 const bool use_covarTS,
                                                 const bool use_varS,
                                                 const double rho_ref,
                                                 const EOS_C* EOS_HOST);

/// @brief Bridge for the MOM6 int_density_dz_generic_ppm subroutine.
///
/// @param bxH0_HOST             The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0_HOST             The B-grid-index box of the whole column,
///                              [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxHface_HOST          h-points on both sides of the u and v faces,
///                              [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param tv_HOST               Thermodynamic variables
/// @param T_t_HOST              Potential temperature at the cell top [C ~> degC]
/// @param T_b_HOST              Potential temperature at the cell bottom [C ~> degC]
/// @param S_t_HOST              Salinity at the cell top [S ~> ppt]
/// @param S_b_HOST              Salinity at the cell bottom [S ~> ppt]
/// @param e_HOST                Height of interfaces [Z ~> m]
/// @param rho_ref               A mean density [R ~> kg m-3], that is subtracted out to reduce the
///                              magnitude of each of the integrals.
/// @param rho_0                 A density [R ~> kg m-3], that is used to calculate the pressure
///                              (as p~=-z*rho_0*G_e) used in the equation of state.
/// @param G_e                   The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param dz_subroundoff        A minuscule thickness change [Z ~> m]
/// @param bathyT_HOST           The depth of the bathymetry [Z ~> m]
/// @param EOS_HOST              Equation of state structure
/// @param use_stanley_eos       If true, turn on Stanley SGS T variance parameterization
/// @param dpa_HOST              The change in the pressure anomaly across the layer
///                              [R L2 T-2 ~> Pa]
/// @param intz_dpa_HOST         The integral through the thickness of the layer of the pressure
///                              anomaly relative to the anomaly at the top of the layer
///                              [R L2 Z T-2 ~> Pa m]; may be unallocated (data == nullptr)
/// @param intx_dpa_HOST         The integral in x of the difference between the pressure anomaly
///                              at the top and bottom of the layer divided by the x grid spacing
///                              [R L2 T-2 ~> Pa]; may be unallocated (data == nullptr)
/// @param inty_dpa_HOST         The integral in y of the difference between the pressure anomaly
///                              at the top and bottom of the layer divided by the y grid spacing
///                              [R L2 T-2 ~> Pa]; may be unallocated (data == nullptr)
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param Z_0p_HOST             The height at which the pressure is 0 [Z ~> m]; may be unallocated
///                              (data == nullptr)
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param h_nv                  Nonvanished height [Z ~> m]
void turbotmp_int_density_dz_generic_ppm_bridge(const Box_C* bxH0_HOST,
                                                const Box_C* bxQ0_HOST,
                                                const Box_C* bxHface_HOST,
                                                const PressureForce_tv_C* tv_HOST,
                                                const RealArray_C* T_t_HOST,
                                                const RealArray_C* T_b_HOST,
                                                const RealArray_C* S_t_HOST,
                                                const RealArray_C* S_b_HOST,
                                                const RealArray_C* e_HOST,
                                                const double rho_ref,
                                                const double rho_0,
                                                const double G_e,
                                                const double dz_subroundoff,
                                                const RealArray_C* bathyT_HOST,
                                                const EOS_C* EOS_HOST,
                                                const bool use_stanley_eos,
                                                RealArray_C* dpa_HOST,
                                                RealArray_C* intz_dpa_HOST,
                                                RealArray_C* intx_dpa_HOST,
                                                RealArray_C* inty_dpa_HOST,
                                                const int MassWghtInterp,
                                                const RealArray_C* Z_0p_HOST,
                                                const bool MassWghtInterpVanOnly,
                                                const double h_nv);

/// @brief Bridge for the MOM6 int_spec_vol_dp_generic_plm subroutine.
///
/// @param bxH0_HOST             The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0_HOST             The B-grid-index box of the whole column,
///                              [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxHface_HOST          h-points on both sides of the u and v faces,
///                              [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param T_t_HOST              Potential temperature at the top of the layer [C ~> degC]
/// @param T_b_HOST              Potential temperature at the bottom of the layer [C ~> degC]
/// @param S_t_HOST              Salinity at the top the layer [S ~> ppt]
/// @param S_b_HOST              Salinity at the bottom the layer [S ~> ppt]
/// @param p_HOST                Interface pressures [R L2 T-2 ~> Pa]
/// @param alpha_ref             A mean specific volume that is subtracted out to reduce the
///                              magnitude of each of the integrals [R-1 ~> m3 kg-1].  The
///                              calculation is mathematically identical with different values of
///                              alpha_ref, but alpha_ref alters the effects of roundoff, and
///                              answers do change.
/// @param dP_neglect            A miniscule pressure change with the same units as p_t
///                              [R L2 T-2 ~> Pa]
/// @param bathyP_HOST           The pressure at the bathymetry [R L2 T-2 ~> Pa]
/// @param EOS_HOST              Equation of state structure
/// @param dza_HOST              The change in the geopotential anomaly across the layer
///                              [L2 T-2 ~> m2 s-2]
/// @param intp_dza_HOST         The integral in pressure through the layer of the geopotential
///                              anomaly relative to the anomaly at the bottom of the layer
///                              [R L4 T-4 ~> Pa m2 s-2]; may be unallocated (data == nullptr)
/// @param intx_dza_HOST         The integral in x of the difference between the geopotential
///                              anomaly at the top and bottom of the layer divided by the x grid
///                              spacing [L2 T-2 ~> m2 s-2]; may be unallocated (data == nullptr)
/// @param inty_dza_HOST         The integral in y of the difference between the geopotential
///                              anomaly at the top and bottom of the layer divided by the y grid
///                              spacing [L2 T-2 ~> m2 s-2]; may be unallocated (data == nullptr)
/// @param P_surf_HOST           The pressure at the ocean surface [R L2 T-2 ~> Pa]; may be
///                              unallocated (data == nullptr)
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param p_nv                  Nonvanished pressure [R L2 T-2 ~> Pa]
void turbotmp_int_spec_vol_dp_generic_plm_bridge(const Box_C* bxH0_HOST,
                                                 const Box_C* bxQ0_HOST,
                                                 const Box_C* bxHface_HOST,
                                                 const RealArray_C* T_t_HOST,
                                                 const RealArray_C* T_b_HOST,
                                                 const RealArray_C* S_t_HOST,
                                                 const RealArray_C* S_b_HOST,
                                                 const RealArray_C* p_HOST,
                                                 const double alpha_ref,
                                                 const double dP_neglect,
                                                 const RealArray_C* bathyP_HOST,
                                                 const EOS_C* EOS_HOST,
                                                 RealArray_C* dza_HOST,
                                                 RealArray_C* intp_dza_HOST,
                                                 RealArray_C* intx_dza_HOST,
                                                 RealArray_C* inty_dza_HOST,
                                                 const RealArray_C* P_surf_HOST,
                                                 const int MassWghtInterp,
                                                 const bool MassWghtInterpVanOnly,
                                                 const double p_nv);

/// @brief Bridge for the MOM6 diagnose_mass_weight_Z subroutine.
///
/// @param bxH0_HOST             The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxU0_HOST             The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0_HOST             The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param e_HOST                Height of interfaces [Z ~> m]
/// @param bathyT_HOST           The depth of the bathymetry [Z ~> m]
/// @param SSH_HOST              The sea surface height [Z ~> m]
/// @param dz_neglect            A minuscule thickness change [Z ~> m]
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param MassWt_u_HOST         The fractional mass weighting at u-points [nondim]
/// @param MassWt_v_HOST         The fractional mass weighting at v-points [nondim]
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param h_nv                  Nonvanished height [Z ~> m]
void turbotmp_diagnose_mass_weight_z_bridge(const Box_C* bxH0_HOST,
                                            const Box_C* bxU0_HOST,
                                            const Box_C* bxV0_HOST,
                                            const RealArray_C* e_HOST,
                                            const RealArray_C* bathyT_HOST,
                                            const RealArray_C* SSH_HOST,
                                            const double dz_neglect,
                                            const int MassWghtInterp,
                                            RealArray_C* MassWt_u_HOST,
                                            RealArray_C* MassWt_v_HOST,
                                            const bool MassWghtInterpVanOnly,
                                            const double h_nv);

/// @brief Bridge for the MOM6 diagnose_mass_weight_p subroutine.
///
/// @param bxH0_HOST             The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxU0_HOST             The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0_HOST             The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param p_HOST                Interface pressures [R L2 T-2 ~> Pa].
/// @param bathyP_HOST           The pressure at the bathymetry [R L2 T-2 ~> Pa]
/// @param P_surf_HOST           The pressure at the ocean surface [R L2 T-2 ~> Pa]
/// @param dP_neglect            A miniscule pressure change with the same units as p_t
///                              [R L2 T-2 ~> Pa]
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param MassWt_u_HOST         The fractional mass weighting at u-points [nondim]
/// @param MassWt_v_HOST         The fractional mass weighting at v-points [nondim]
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param p_nv                  Nonvanished pressure [R L2 T-2 ~> Pa]
void turbotmp_diagnose_mass_weight_p_bridge(const Box_C* bxH0_HOST,
                                            const Box_C* bxU0_HOST,
                                            const Box_C* bxV0_HOST,
                                            const RealArray_C* p_HOST,
                                            const RealArray_C* bathyP_HOST,
                                            const RealArray_C* P_surf_HOST,
                                            const double dP_neglect,
                                            const int MassWghtInterp,
                                            RealArray_C* MassWt_u_HOST,
                                            RealArray_C* MassWt_v_HOST,
                                            const bool MassWghtInterpVanOnly,
                                            const double p_nv);

/// @brief Bridge for the MOM6 int_density_dz_generic_plm subroutine.
///
/// @param bxH0_HOST             The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0_HOST             The B-grid-index box of the whole column,
///                              [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxU0_HOST             The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0_HOST             The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHface_HOST          h-points on both sides of the u and v faces,
///                              [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param tv_HOST               Thermodynamic variables
/// @param T_t_HOST              Potential temperature at the cell top [C ~> degC]
/// @param T_b_HOST              Potential temperature at the cell bottom [C ~> degC]
/// @param S_t_HOST              Salinity at the cell top [S ~> ppt]
/// @param S_b_HOST              Salinity at the cell bottom [S ~> ppt]
/// @param e_HOST                Height of interfaces [Z ~> m]
/// @param rho_ref               A mean density [R ~> kg m-3], that is subtracted out to reduce the
///                              magnitude of each of the integrals.
/// @param rho_0                 A density [R ~> kg m-3], that is used to calculate the pressure
///                              (as p~=-z*rho_0*G_e) used in the equation of state.
/// @param G_e                   The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param dz_subroundoff        A minuscule thickness change [Z ~> m]
/// @param bathyT_HOST           The depth of the bathymetry [Z ~> m]
/// @param EOS_HOST              Equation of state structure
/// @param use_stanley_eos       If true, turn on Stanley SGS T variance parameterization
/// @param dpa_HOST              The change in the pressure anomaly across the layer
///                              [R L2 T-2 ~> Pa]
/// @param intz_dpa_HOST         The integral through the thickness of the layer of the pressure
///                              anomaly relative to the anomaly at the top of the layer
///                              [R L2 Z T-2 ~> Pa m]; may be unallocated (data == nullptr)
/// @param intx_dpa_HOST         The integral in x of the difference between the pressure anomaly
///                              at the top and bottom of the layer divided by the x grid spacing
///                              [R L2 T-2 ~> Pa]; may be unallocated (data == nullptr)
/// @param inty_dpa_HOST         The integral in y of the difference between the pressure anomaly
///                              at the top and bottom of the layer divided by the y grid spacing
///                              [R L2 T-2 ~> Pa]; may be unallocated (data == nullptr)
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param use_inaccurate_form   If true, uses an inaccurate form of density anomalies, as was used
///                              prior to March 2018.
/// @param Z_0p_HOST             The height at which the pressure is 0 [Z ~> m]; may be unallocated
///                              (data == nullptr)
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param h_nv                  Nonvanished height [Z ~> m]
void turbotmp_int_density_dz_generic_plm_bridge(const Box_C* bxH0_HOST,
                                                const Box_C* bxQ0_HOST,
                                                const Box_C* bxU0_HOST,
                                                const Box_C* bxV0_HOST,
                                                const Box_C* bxHface_HOST,
                                                const PressureForce_tv_C* tv_HOST,
                                                const RealArray_C* T_t_HOST,
                                                const RealArray_C* T_b_HOST,
                                                const RealArray_C* S_t_HOST,
                                                const RealArray_C* S_b_HOST,
                                                const RealArray_C* e_HOST,
                                                const double rho_ref,
                                                const double rho_0,
                                                const double G_e,
                                                const double dz_subroundoff,
                                                const RealArray_C* bathyT_HOST,
                                                const EOS_C* EOS_HOST,
                                                const bool use_stanley_eos,
                                                RealArray_C* dpa_HOST,
                                                RealArray_C* intz_dpa_HOST,
                                                RealArray_C* intx_dpa_HOST,
                                                RealArray_C* inty_dpa_HOST,
                                                const int MassWghtInterp,
                                                const bool use_inaccurate_form,
                                                const RealArray_C* Z_0p_HOST,
                                                const bool MassWghtInterpVanOnly,
                                                const double h_nv);

/// @brief Bridge for the MOM6 int_density_dz_TR subroutine.
///
/// @param bxH0_HOST             The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0_HOST             The B-grid-index box of the whole column,
///                              [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxU0_HOST             The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0_HOST             The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHface_HOST          h-points on both sides of the u and v faces,
///                              [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param T_HOST                Potential temperature referenced to the surface [C ~> degC]
/// @param S_HOST                Salinity [S ~> ppt]
/// @param e_HOST                Height of interfaces [Z ~> m]
/// @param rho_ref               A mean density [R ~> kg m-3], that is subtracted out to reduce the
///                              magnitude of each of the integrals.
/// @param rho_0                 A density [R ~> kg m-3], that is used to calculate the pressure
///                              (as p~=-z*rho_0*G_e) used in the equation of state.
/// @param G_e                   The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param EOS_HOST              Equation of state structure
/// @param dpa_HOST              The change in the pressure anomaly across the layer
///                              [R L2 T-2 ~> Pa]
/// @param intz_dpa_HOST         The integral through the thickness of the layer of the pressure
///                              anomaly relative to the anomaly at the top of the layer
///                              [R L2 Z T-2 ~> Pa m]; may be unallocated (data == nullptr)
/// @param intx_dpa_HOST         The integral in x of the difference between the pressure anomaly
///                              at the top and bottom of the layer divided by the x grid spacing
///                              [R L2 T-2 ~> Pa]; may be unallocated (data == nullptr)
/// @param inty_dpa_HOST         The integral in y of the difference between the pressure anomaly
///                              at the top and bottom of the layer divided by the y grid spacing
///                              [R L2 T-2 ~> Pa]; may be unallocated (data == nullptr)
/// @param bathyT_HOST           The depth of the bathymetry [Z ~> m]; may be unallocated
///                              (data == nullptr)
/// @param SSH_HOST              The sea surface height [Z ~> m]; may be unallocated
///                              (data == nullptr)
/// @param dz_neglect            A minuscule thickness change [Z ~> m]
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param Z_0p_HOST             The height at which the pressure is 0 [Z ~> m]; may be unallocated
///                              (data == nullptr)
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param h_nv                  Nonvanished height [Z ~> m]
void turbotmp_int_density_dz_tr_bridge(const Box_C* bxH0_HOST,
                                       const Box_C* bxQ0_HOST,
                                       const Box_C* bxU0_HOST,
                                       const Box_C* bxV0_HOST,
                                       const Box_C* bxHface_HOST,
                                       const RealArray_C* T_HOST,
                                       const RealArray_C* S_HOST,
                                       const RealArray_C* e_HOST,
                                       const double rho_ref,
                                       const double rho_0,
                                       const double G_e,
                                       const EOS_C* EOS_HOST,
                                       RealArray_C* dpa_HOST,
                                       RealArray_C* intz_dpa_HOST,
                                       RealArray_C* intx_dpa_HOST,
                                       RealArray_C* inty_dpa_HOST,
                                       const RealArray_C* bathyT_HOST,
                                       const RealArray_C* SSH_HOST,
                                       const double dz_neglect,
                                       const int MassWghtInterp,
                                       const RealArray_C* Z_0p_HOST,
                                       const bool MassWghtInterpVanOnly,
                                       const double h_nv);

/// @brief Bridge for the MOM6 int_specific_vol_dp_TR subroutine.
///
/// @param bxH0_HOST             The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0_HOST             The B-grid-index box of the whole column,
///                              [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxU0_HOST             The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0_HOST             The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHdza_HOST           h-points where dza is computed, [is-halo:ie+halo, js-halo:je+halo,
///                              ks:ke], extended to [Isq:Ieq+1] in i if intx_dza is computed and to
///                              [Jsq:Jeq+1] in j if inty_dza is computed
/// @param T_HOST                Potential temperature referenced to the surface [C ~> degC]
/// @param S_HOST                Salinity [S ~> ppt]
/// @param p_HOST                Interface pressures [R L2 T-2 ~> Pa].
/// @param alpha_ref             A mean specific volume that is subtracted out to reduce the
///                              magnitude of each of the integrals [R-1 ~> m3 kg-1]. The
///                              calculation is mathematically identical with different values of
///                              alpha_ref, but this reduces the effects of roundoff.
/// @param EOS_HOST              Equation of state structure
/// @param dza_HOST              The change in the geopotential anomaly across the layer
///                              [L2 T-2 ~> m2 s-2]
/// @param intp_dza_HOST         The integral in pressure through the layer of the geopotential
///                              anomaly relative to the anomaly at the bottom of the layer
///                              [R L4 T-4 ~> Pa m2 s-2]; may be unallocated (data == nullptr)
/// @param intx_dza_HOST         The integral in x of the difference between the geopotential
///                              anomaly at the top and bottom of the layer divided by the x grid
///                              spacing [L2 T-2 ~> m2 s-2]; may be unallocated (data == nullptr)
/// @param inty_dza_HOST         The integral in y of the difference between the geopotential
///                              anomaly at the top and bottom of the layer divided by the y grid
///                              spacing [L2 T-2 ~> m2 s-2]; may be unallocated (data == nullptr)
/// @param bathyP_HOST           The pressure at the bathymetry [R L2 T-2 ~> Pa]; may be unallocated
///                              (data == nullptr)
/// @param P_surf_HOST           The pressure at the ocean surface [R L2 T-2 ~> Pa]; may be
///                              unallocated (data == nullptr)
/// @param dP_tiny               A minuscule pressure change with the same units as p_t
///                              [R L2 T-2 ~> Pa]
/// @param MassWghtInterp        A flag indicating whether and how to use mass weighting to
///                              interpolate T/S in integrals
/// @param MassWghtInterpVanOnly If true, does not do mass weighting of T/S unless one side smaller
///                              than h_nv (i.e. vanished)
/// @param p_nv                  Nonvanished pressure [R L2 T-2 ~> Pa]
void turbotmp_int_specific_vol_dp_tr_bridge(const Box_C* bxH0_HOST,
                                            const Box_C* bxQ0_HOST,
                                            const Box_C* bxU0_HOST,
                                            const Box_C* bxV0_HOST,
                                            const Box_C* bxHdza_HOST,
                                            const RealArray_C* T_HOST,
                                            const RealArray_C* S_HOST,
                                            const RealArray_C* p_HOST,
                                            const double alpha_ref,
                                            const EOS_C* EOS_HOST,
                                            RealArray_C* dza_HOST,
                                            RealArray_C* intp_dza_HOST,
                                            RealArray_C* intx_dza_HOST,
                                            RealArray_C* inty_dza_HOST,
                                            const RealArray_C* bathyP_HOST,
                                            const RealArray_C* P_surf_HOST,
                                            const double dP_tiny,
                                            const int MassWghtInterp,
                                            const bool MassWghtInterpVanOnly,
                                            const double p_nv);

#ifdef __cplusplus
}
#endif
