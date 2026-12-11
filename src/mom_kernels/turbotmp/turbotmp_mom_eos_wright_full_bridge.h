// SKILLS: 0.3.3
#pragma once
/// @file turbotmp_mom_eos_wright_full_bridge.h
/// @brief extern "C" bridge declarations between the MOM6 Fortran shims in
///        MOM_EOS_Wright_full and the AMReX kernels (temporary turbotmp layer).

#include "turbotmp_bridge_c_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/// @brief Bridge for the MOM6 int_density_dz_wright_full subroutine.
///
/// @param bxH0_HOST      The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxU0_HOST      The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0_HOST      The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHface_HOST   h-points on both sides of the u and v faces,
///                       [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param T_HOST         Potential temperature relative to the surface [C ~> degC]
/// @param S_HOST         Salinity [S ~> PSU]
/// @param e_HOST         Height of interfaces [Z ~> m]
/// @param rho_ref        A mean density [R ~> kg m-3], that is subtracted out to reduce the
///                       magnitude of each of the integrals. (The pressure is calculated as
///                       p~=-z*rho_0*G_e.)
/// @param rho_0          Density [R ~> kg m-3], that is used to calculate the pressure (as
///                       p~=-z*rho_0*G_e) used in the equation of state.
/// @param G_e            The Earth's gravitational acceleration [L2 Z-1 T-2 ~> m s-2]
/// @param dpa_HOST       The change in the pressure anomaly across the layer [R L2 T-2 ~> Pa]
/// @param intz_dpa_HOST  The integral through the thickness of the layer of the pressure anomaly
///                       relative to the anomaly at the top of the layer [R Z L2 T-2 ~> Pa m];
///                       may be unallocated (data == nullptr)
/// @param intx_dpa_HOST  The integral in x of the difference between the pressure anomaly at the
///                       top and bottom of the layer divided by the x grid spacing
///                       [R L2 T-2 ~> Pa]; may be unallocated (data == nullptr)
/// @param inty_dpa_HOST  The integral in y of the difference between the pressure anomaly at the
///                       top and bottom of the layer divided by the y grid spacing
///                       [R L2 T-2 ~> Pa]; may be unallocated (data == nullptr)
/// @param bathyT_HOST    The depth of the bathymetry [Z ~> m]; may be unallocated
///                       (data == nullptr)
/// @param SSH_HOST       The sea surface height [Z ~> m]; may be unallocated (data == nullptr)
/// @param dz_neglect     A miniscule thickness change [Z ~> m]
/// @param MassWghtInterp A flag indicating whether and how to use mass weighting to interpolate
///                       T/S in integrals
/// @param rho_scale      A multiplicative factor by which to scale density from kg m-3 to the
///                       desired units [R m3 kg-1 ~> 1]
/// @param pres_scale     A multiplicative factor to convert pressure into Pa [Pa T2 R-1 L-2 ~> 1]
/// @param temp_scale     A multiplicative factor by which to scale temperature into degC
///                       [degC C-1 ~> 1]
/// @param saln_scale     A multiplicative factor to convert pressure into PSU [PSU S-1 ~> 1]
/// @param Z_0p_HOST      The height at which the pressure is 0 [Z ~> m]; may be unallocated
///                       (data == nullptr)
void turbotmp_int_density_dz_wright_full_bridge(const Box_C* bxH0_HOST,
                                           const Box_C* bxU0_HOST,
                                           const Box_C* bxV0_HOST,
                                           const Box_C* bxHface_HOST,
                                           const RealArray_C* T_HOST,
                                           const RealArray_C* S_HOST,
                                           const RealArray_C* e_HOST,
                                           const double rho_ref,
                                           const double rho_0,
                                           const double G_e,
                                           RealArray_C* dpa_HOST,
                                           RealArray_C* intz_dpa_HOST,
                                           RealArray_C* intx_dpa_HOST,
                                           RealArray_C* inty_dpa_HOST,
                                           const RealArray_C* bathyT_HOST,
                                           const RealArray_C* SSH_HOST,
                                           const double dz_neglect,
                                           const int MassWghtInterp,
                                           const double rho_scale,
                                           const double pres_scale,
                                           const double temp_scale,
                                           const double saln_scale,
                                           const RealArray_C* Z_0p_HOST);

/// @brief Bridge for the MOM6 int_spec_vol_dp_wright_full subroutine.
///
/// @param bxH0_HOST      The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxU0_HOST      The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0_HOST      The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHdza_HOST    h-points where dza is computed, [is-halo:ie+halo, js-halo:je+halo, ks:ke],
///                       extended to [Isq:Ieq+1] in i if intx_dza is computed and to [Jsq:Jeq+1]
///                       in j if inty_dza is computed
/// @param T_HOST         Potential temperature relative to the surface [C ~> degC]
/// @param S_HOST         Salinity [S ~> PSU]
/// @param p_HOST         Interface pressures [R L2 T-2 ~> Pa]
/// @param spv_ref        A mean specific volume that is subtracted out to reduce the magnitude of
///                       each of the integrals [R-1 ~> m3 kg-1].  The calculation is
///                       mathematically identical with different values of spv_ref, but this
///                       reduces the effects of roundoff.
/// @param dza_HOST       The change in the geopotential anomaly across the layer [L2 T-2 ~> m2 s-2]
/// @param intp_dza_HOST  The integral in pressure through the layer of the geopotential anomaly
///                       relative to the anomaly at the bottom of the layer
///                       [R L4 T-4 ~> Pa m2 s-2]; may be unallocated (data == nullptr)
/// @param intx_dza_HOST  The integral in x of the difference between the geopotential anomaly at
///                       the top and bottom of the layer divided by the x grid spacing
///                       [L2 T-2 ~> m2 s-2]; may be unallocated (data == nullptr)
/// @param inty_dza_HOST  The integral in y of the difference between the geopotential anomaly at
///                       the top and bottom of the layer divided by the y grid spacing
///                       [L2 T-2 ~> m2 s-2]; may be unallocated (data == nullptr)
/// @param bathyP_HOST    The pressure at the bathymetry [R L2 T-2 ~> Pa]; may be unallocated
///                       (data == nullptr)
/// @param P_surf_HOST    The pressure at the ocean surface [R L2 T-2 ~> Pa]; may be unallocated
///                       (data == nullptr)
/// @param dP_neglect     A miniscule pressure change with the same units as p_t [R L2 T-2 ~> Pa]
/// @param MassWghtInterp A flag indicating whether and how to use mass weighting to interpolate
///                       T/S in integrals
/// @param SV_scale       A multiplicative factor by which to scale specific volume from m3 kg-1 to
///                       the desired units [kg m-3 R-1 ~> 1]
/// @param pres_scale     A multiplicative factor to convert pressure into Pa [Pa T2 R-1 L-2 ~> 1]
/// @param temp_scale     A multiplicative factor by which to scale temperature into degC
///                       [degC C-1 ~> 1]
/// @param saln_scale     A multiplicative factor to convert pressure into PSU [PSU S-1 ~> 1]
void turbotmp_int_spec_vol_dp_wright_full_bridge(const Box_C* bxH0_HOST,
                                            const Box_C* bxU0_HOST,
                                            const Box_C* bxV0_HOST,
                                            const Box_C* bxHdza_HOST,
                                            const RealArray_C* T_HOST,
                                            const RealArray_C* S_HOST,
                                            const RealArray_C* p_HOST,
                                            const double spv_ref,
                                            RealArray_C* dza_HOST,
                                            RealArray_C* intp_dza_HOST,
                                            RealArray_C* intx_dza_HOST,
                                            RealArray_C* inty_dza_HOST,
                                            const RealArray_C* bathyP_HOST,
                                            const RealArray_C* P_surf_HOST,
                                            const double dP_neglect,
                                            const int MassWghtInterp,
                                            const double SV_scale,
                                            const double pres_scale,
                                            const double temp_scale,
                                            const double saln_scale);

#ifdef __cplusplus
}
#endif
