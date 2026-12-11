// SKILLS: 0.3.3
/// @file turbotmp_mom_eos_wright_full_bridge.cpp
/// @brief Marshalling bridges between the MOM6 Fortran shims in MOM_EOS_Wright_full
///        (mode = AMREX) and the AMReX kernels in mom_eos_wright_full.cpp.

#include <AMReX_Arena.H>
#include <AMReX_Gpu.H>

#include "mom_eos_wright_full.hpp"
#include "turbotmp_helper.hpp"
#include "turbotmp_mom_eos_wright_full_bridge.h"

using namespace amrex;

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
                                           const RealArray_C* Z_0p_HOST)
{
    /// Reconstruct the iteration Boxes (Fortran 1-based -> AMReX 0-based)
    Box bxH0    = turbotmp::to_box(bxH0_HOST);
    Box bxU0    = turbotmp::to_box(bxU0_HOST);
    Box bxV0    = turbotmp::to_box(bxV0_HOST);
    Box bxHface = turbotmp::to_box(bxHface_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto T_DEV   = turbotmp::make_array4(T_HOST);
    auto S_DEV   = turbotmp::make_array4(S_HOST);
    auto e_DEV   = turbotmp::make_array4(e_HOST);
    auto dpa_DEV = turbotmp::make_array4(dpa_HOST);

    /// intz_dpa, intx_dpa, inty_dpa, bathyT, SSH and Z_0p may be unallocated (data == nullptr);
    /// only allocate/copy them when allocated.
    const bool intz_dpa_allocated = (intz_dpa_HOST->data != nullptr);
    const bool intx_dpa_allocated = (intx_dpa_HOST->data != nullptr);
    const bool inty_dpa_allocated = (inty_dpa_HOST->data != nullptr);
    const bool bathyT_allocated   = (bathyT_HOST->data != nullptr);
    const bool SSH_allocated      = (SSH_HOST->data != nullptr);
    const bool Z_0p_allocated     = (Z_0p_HOST->data != nullptr);
    turbotmp::A4Box intz_dpa_DEV{};
    turbotmp::A4Box intx_dpa_DEV{};
    turbotmp::A4Box inty_dpa_DEV{};
    turbotmp::A4Box bathyT_DEV{};
    turbotmp::A4Box SSH_DEV{};
    turbotmp::A4Box Z_0p_DEV{};
    if (intz_dpa_allocated) intz_dpa_DEV = turbotmp::make_array4(intz_dpa_HOST);
    if (intx_dpa_allocated) intx_dpa_DEV = turbotmp::make_array4(intx_dpa_HOST);
    if (inty_dpa_allocated) inty_dpa_DEV = turbotmp::make_array4(inty_dpa_HOST);
    if (bathyT_allocated)   bathyT_DEV   = turbotmp::make_array4(bathyT_HOST);
    if (SSH_allocated)      SSH_DEV      = turbotmp::make_array4(SSH_HOST);
    if (Z_0p_allocated)     Z_0p_DEV     = turbotmp::make_array4(Z_0p_HOST);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(T_HOST->data,   T_DEV);
    turbotmp::copy_FortranHost_to_array4(S_HOST->data,   S_DEV);
    turbotmp::copy_FortranHost_to_array4(e_HOST->data,   e_DEV);
    turbotmp::copy_FortranHost_to_array4(dpa_HOST->data, dpa_DEV);
    if (intz_dpa_allocated) turbotmp::copy_FortranHost_to_array4(intz_dpa_HOST->data, intz_dpa_DEV);
    if (intx_dpa_allocated) turbotmp::copy_FortranHost_to_array4(intx_dpa_HOST->data, intx_dpa_DEV);
    if (inty_dpa_allocated) turbotmp::copy_FortranHost_to_array4(inty_dpa_HOST->data, inty_dpa_DEV);
    if (bathyT_allocated)   turbotmp::copy_FortranHost_to_array4(bathyT_HOST->data,   bathyT_DEV);
    if (SSH_allocated)      turbotmp::copy_FortranHost_to_array4(SSH_HOST->data,      SSH_DEV);
    if (Z_0p_allocated)     turbotmp::copy_FortranHost_to_array4(Z_0p_HOST->data,     Z_0p_DEV);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::int_density_dz_wright_full(bxH0, bxU0, bxV0, bxHface,
                               T_DEV.arr, S_DEV.arr, e_DEV.arr,
                               rho_ref, rho_0, G_e,
                               dpa_DEV.arr, intz_dpa_DEV.arr, intx_dpa_DEV.arr, inty_dpa_DEV.arr,
                               bathyT_DEV.arr, SSH_DEV.arr,
                               dz_neglect, MassWghtInterp,
                               rho_scale, pres_scale, temp_scale, saln_scale,
                               Z_0p_DEV.arr);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    turbotmp::copy_array4_to_FortranHost(dpa_DEV, dpa_HOST->data);
    if (intz_dpa_allocated) turbotmp::copy_array4_to_FortranHost(intz_dpa_DEV, intz_dpa_HOST->data);
    if (intx_dpa_allocated) turbotmp::copy_array4_to_FortranHost(intx_dpa_DEV, intx_dpa_HOST->data);
    if (inty_dpa_allocated) turbotmp::copy_array4_to_FortranHost(inty_dpa_DEV, inty_dpa_HOST->data);

    /// Free everything we allocated (freeing a never-allocated container is a no-op)
    turbotmp::free_array4(T_DEV);
    turbotmp::free_array4(S_DEV);
    turbotmp::free_array4(e_DEV);
    turbotmp::free_array4(dpa_DEV);
    turbotmp::free_array4(intz_dpa_DEV);
    turbotmp::free_array4(intx_dpa_DEV);
    turbotmp::free_array4(inty_dpa_DEV);
    turbotmp::free_array4(bathyT_DEV);
    turbotmp::free_array4(SSH_DEV);
    turbotmp::free_array4(Z_0p_DEV);
}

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
                                            const double saln_scale)
{
    /// Reconstruct the iteration Boxes (Fortran 1-based -> AMReX 0-based)
    Box bxH0   = turbotmp::to_box(bxH0_HOST);
    Box bxU0   = turbotmp::to_box(bxU0_HOST);
    Box bxV0   = turbotmp::to_box(bxV0_HOST);
    Box bxHdza = turbotmp::to_box(bxHdza_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto T_DEV   = turbotmp::make_array4(T_HOST);
    auto S_DEV   = turbotmp::make_array4(S_HOST);
    auto p_DEV   = turbotmp::make_array4(p_HOST);
    auto dza_DEV = turbotmp::make_array4(dza_HOST);

    /// intp_dza, intx_dza, inty_dza, bathyP and P_surf may be unallocated (data == nullptr);
    /// only allocate/copy them when allocated.
    const bool intp_dza_allocated = (intp_dza_HOST->data != nullptr);
    const bool intx_dza_allocated = (intx_dza_HOST->data != nullptr);
    const bool inty_dza_allocated = (inty_dza_HOST->data != nullptr);
    const bool bathyP_allocated   = (bathyP_HOST->data != nullptr);
    const bool P_surf_allocated   = (P_surf_HOST->data != nullptr);
    turbotmp::A4Box intp_dza_DEV{};
    turbotmp::A4Box intx_dza_DEV{};
    turbotmp::A4Box inty_dza_DEV{};
    turbotmp::A4Box bathyP_DEV{};
    turbotmp::A4Box P_surf_DEV{};
    if (intp_dza_allocated) intp_dza_DEV = turbotmp::make_array4(intp_dza_HOST);
    if (intx_dza_allocated) intx_dza_DEV = turbotmp::make_array4(intx_dza_HOST);
    if (inty_dza_allocated) inty_dza_DEV = turbotmp::make_array4(inty_dza_HOST);
    if (bathyP_allocated)   bathyP_DEV   = turbotmp::make_array4(bathyP_HOST);
    if (P_surf_allocated)   P_surf_DEV   = turbotmp::make_array4(P_surf_HOST);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(T_HOST->data,   T_DEV);
    turbotmp::copy_FortranHost_to_array4(S_HOST->data,   S_DEV);
    turbotmp::copy_FortranHost_to_array4(p_HOST->data,   p_DEV);
    turbotmp::copy_FortranHost_to_array4(dza_HOST->data, dza_DEV);
    if (intp_dza_allocated) turbotmp::copy_FortranHost_to_array4(intp_dza_HOST->data, intp_dza_DEV);
    if (intx_dza_allocated) turbotmp::copy_FortranHost_to_array4(intx_dza_HOST->data, intx_dza_DEV);
    if (inty_dza_allocated) turbotmp::copy_FortranHost_to_array4(inty_dza_HOST->data, inty_dza_DEV);
    if (bathyP_allocated)   turbotmp::copy_FortranHost_to_array4(bathyP_HOST->data,   bathyP_DEV);
    if (P_surf_allocated)   turbotmp::copy_FortranHost_to_array4(P_surf_HOST->data,   P_surf_DEV);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::int_spec_vol_dp_wright_full(bxH0, bxU0, bxV0, bxHdza,
                                T_DEV.arr, S_DEV.arr, p_DEV.arr,
                                spv_ref,
                                dza_DEV.arr, intp_dza_DEV.arr, intx_dza_DEV.arr, inty_dza_DEV.arr,
                                bathyP_DEV.arr, P_surf_DEV.arr,
                                dP_neglect, MassWghtInterp,
                                SV_scale, pres_scale, temp_scale, saln_scale);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    turbotmp::copy_array4_to_FortranHost(dza_DEV, dza_HOST->data);
    if (intp_dza_allocated) turbotmp::copy_array4_to_FortranHost(intp_dza_DEV, intp_dza_HOST->data);
    if (intx_dza_allocated) turbotmp::copy_array4_to_FortranHost(intx_dza_DEV, intx_dza_HOST->data);
    if (inty_dza_allocated) turbotmp::copy_array4_to_FortranHost(inty_dza_DEV, inty_dza_HOST->data);

    /// Free everything we allocated (freeing a never-allocated container is a no-op)
    turbotmp::free_array4(T_DEV);
    turbotmp::free_array4(S_DEV);
    turbotmp::free_array4(p_DEV);
    turbotmp::free_array4(dza_DEV);
    turbotmp::free_array4(intp_dza_DEV);
    turbotmp::free_array4(intx_dza_DEV);
    turbotmp::free_array4(inty_dza_DEV);
    turbotmp::free_array4(bathyP_DEV);
    turbotmp::free_array4(P_surf_DEV);
}
