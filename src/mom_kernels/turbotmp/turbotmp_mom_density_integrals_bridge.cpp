// SKILLS: 0.3.3
/// @file turbotmp_mom_density_integrals_bridge.cpp
/// @brief Marshalling bridges between the MOM6 Fortran shims in MOM_density_integrals
///        (mode = AMREX) and the AMReX kernels in mom_density_integrals.cpp.

#include <AMReX_Arena.H>
#include <AMReX_Gpu.H>

#include "mom_density_integrals.hpp"
#include "turbotmp_helper.hpp"
#include "turbotmp_mom_pressureforce_tv.hpp"
#include "turbotmp_mom_density_integrals_bridge.h"

using namespace amrex;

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
                                                const double h_nv)
{
    /// Reconstruct the iteration Boxes (Fortran 1-based -> AMReX 0-based)
    Box bxH0    = turbotmp::to_box(bxH0_HOST);
    Box bxQ0    = turbotmp::to_box(bxQ0_HOST);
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
    MOM::int_density_dz_generic_pcm(bxH0, bxQ0, bxHface,
                                    T_DEV.arr, S_DEV.arr, e_DEV.arr,
                                    rho_ref, rho_0, G_e, *EOS_HOST,
                                    dpa_DEV.arr, intz_dpa_DEV.arr, intx_dpa_DEV.arr, inty_dpa_DEV.arr,
                                    bathyT_DEV.arr, SSH_DEV.arr,
                                    dz_neglect, MassWghtInterp, use_inaccurate_form,
                                    Z_0p_DEV.arr, MassWghtInterpVanOnly, h_nv);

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
                                                 const double p_nv)
{
    /// Reconstruct the iteration Boxes (Fortran 1-based -> AMReX 0-based)
    Box bxH0   = turbotmp::to_box(bxH0_HOST);
    Box bxQ0   = turbotmp::to_box(bxQ0_HOST);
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
    MOM::int_spec_vol_dp_generic_pcm(bxH0, bxQ0, bxHdza,
                                     T_DEV.arr, S_DEV.arr, p_DEV.arr,
                                     alpha_ref, *EOS_HOST,
                                     dza_DEV.arr, intp_dza_DEV.arr, intx_dza_DEV.arr, inty_dza_DEV.arr,
                                     bathyP_DEV.arr, P_surf_DEV.arr,
                                     dP_neglect, MassWghtInterp, MassWghtInterpVanOnly, p_nv);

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
                                            const EOS_C* EOS_HOST)
{
    /// Reconstruct the iteration Box (Fortran 1-based -> AMReX 0-based)
    Box bxHface = turbotmp::to_box(bxHface_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto T_t_DEV    = turbotmp::make_array4(T_t_HOST);
    auto T_b_DEV    = turbotmp::make_array4(T_b_HOST);
    auto S_t_DEV    = turbotmp::make_array4(S_t_HOST);
    auto S_b_DEV    = turbotmp::make_array4(S_b_HOST);
    auto e_DEV      = turbotmp::make_array4(e_HOST);
    auto z0pres_DEV = turbotmp::make_array4(z0pres_HOST);
    auto dpa_DEV    = turbotmp::make_array4(dpa_HOST);

    /// intz_dpa may be unallocated (data == nullptr); only allocate/copy it when allocated.
    const bool intz_dpa_allocated = (intz_dpa_HOST->data != nullptr);
    turbotmp::A4Box intz_dpa_DEV{};
    if (intz_dpa_allocated) intz_dpa_DEV = turbotmp::make_array4(intz_dpa_HOST);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(T_t_HOST->data,    T_t_DEV);
    turbotmp::copy_FortranHost_to_array4(T_b_HOST->data,    T_b_DEV);
    turbotmp::copy_FortranHost_to_array4(S_t_HOST->data,    S_t_DEV);
    turbotmp::copy_FortranHost_to_array4(S_b_HOST->data,    S_b_DEV);
    turbotmp::copy_FortranHost_to_array4(e_HOST->data,      e_DEV);
    turbotmp::copy_FortranHost_to_array4(z0pres_HOST->data, z0pres_DEV);
    turbotmp::copy_FortranHost_to_array4(dpa_HOST->data,    dpa_DEV);
    if (intz_dpa_allocated) turbotmp::copy_FortranHost_to_array4(intz_dpa_HOST->data, intz_dpa_DEV);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::generic_plm_update_dpa(bxHface,
                                T_t_DEV.arr, T_b_DEV.arr, S_t_DEV.arr, S_b_DEV.arr,
                                e_DEV.arr, z0pres_DEV.arr,
                                dpa_DEV.arr, intz_dpa_DEV.arr,
                                GxRho, G_e, use_rho_ref, use_stanley_eos, rho_ref, *EOS_HOST);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    turbotmp::copy_array4_to_FortranHost(dpa_DEV, dpa_HOST->data);
    if (intz_dpa_allocated) turbotmp::copy_array4_to_FortranHost(intz_dpa_DEV, intz_dpa_HOST->data);

    /// Free everything we allocated (freeing a never-allocated container is a no-op)
    turbotmp::free_array4(T_t_DEV);
    turbotmp::free_array4(T_b_DEV);
    turbotmp::free_array4(S_t_DEV);
    turbotmp::free_array4(S_b_DEV);
    turbotmp::free_array4(e_DEV);
    turbotmp::free_array4(z0pres_DEV);
    turbotmp::free_array4(dpa_DEV);
    turbotmp::free_array4(intz_dpa_DEV);
}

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
                                                 const EOS_C* EOS_HOST)
{
    /// Reconstruct the iteration Box (Fortran 1-based -> AMReX 0-based)
    Box bxU0 = turbotmp::to_box(bxU0_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto T_t_DEV      = turbotmp::make_array4(T_t_HOST);
    auto T_b_DEV      = turbotmp::make_array4(T_b_HOST);
    auto S_t_DEV      = turbotmp::make_array4(S_t_HOST);
    auto S_b_DEV      = turbotmp::make_array4(S_b_HOST);
    auto e_DEV        = turbotmp::make_array4(e_HOST);
    auto bathyT_DEV   = turbotmp::make_array4(bathyT_HOST);
    auto z0pres_DEV   = turbotmp::make_array4(z0pres_HOST);
    auto dpa_DEV      = turbotmp::make_array4(dpa_HOST);
    auto intx_dpa_DEV = turbotmp::make_array4(intx_dpa_HOST);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(T_t_HOST->data,          T_t_DEV);
    turbotmp::copy_FortranHost_to_array4(T_b_HOST->data,          T_b_DEV);
    turbotmp::copy_FortranHost_to_array4(S_t_HOST->data,          S_t_DEV);
    turbotmp::copy_FortranHost_to_array4(S_b_HOST->data,          S_b_DEV);
    turbotmp::copy_FortranHost_to_array4(e_HOST->data,            e_DEV);
    turbotmp::copy_FortranHost_to_array4(bathyT_HOST->data,       bathyT_DEV);
    turbotmp::copy_FortranHost_to_array4(z0pres_HOST->data,       z0pres_DEV);
    turbotmp::copy_FortranHost_to_array4(dpa_HOST->data,          dpa_DEV);
    turbotmp::copy_FortranHost_to_array4(intx_dpa_HOST->data,     intx_dpa_DEV);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::generic_plm_update_intx_dpa(bxU0,
        T_t_DEV.arr, T_b_DEV.arr, S_t_DEV.arr, S_b_DEV.arr, e_DEV.arr, bathyT_DEV.arr,
        z0pres_DEV.arr, dpa_DEV.arr, intx_dpa_DEV.arr,
        GxRho, G_e, dz_subroundoff, massWeightToggle, TopWeightToggle, massWeightNVonlyToggle,
        h_nonvanished, use_rho_ref, use_stanley_eos, rho_ref, *EOS_HOST);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    turbotmp::copy_array4_to_FortranHost(intx_dpa_DEV, intx_dpa_HOST->data);

    /// Free everything we allocated
    turbotmp::free_array4(T_t_DEV);
    turbotmp::free_array4(T_b_DEV);
    turbotmp::free_array4(S_t_DEV);
    turbotmp::free_array4(S_b_DEV);
    turbotmp::free_array4(e_DEV);
    turbotmp::free_array4(bathyT_DEV);
    turbotmp::free_array4(z0pres_DEV);
    turbotmp::free_array4(dpa_DEV);
    turbotmp::free_array4(intx_dpa_DEV);
}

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
                                                 const EOS_C* EOS_HOST)
{
    /// Reconstruct the iteration Box (Fortran 1-based -> AMReX 0-based)
    Box bxV0 = turbotmp::to_box(bxV0_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto T_t_DEV      = turbotmp::make_array4(T_t_HOST);
    auto T_b_DEV      = turbotmp::make_array4(T_b_HOST);
    auto S_t_DEV      = turbotmp::make_array4(S_t_HOST);
    auto S_b_DEV      = turbotmp::make_array4(S_b_HOST);
    auto e_DEV        = turbotmp::make_array4(e_HOST);
    auto bathyT_DEV   = turbotmp::make_array4(bathyT_HOST);
    auto z0pres_DEV   = turbotmp::make_array4(z0pres_HOST);
    auto dpa_DEV      = turbotmp::make_array4(dpa_HOST);
    auto inty_dpa_DEV = turbotmp::make_array4(inty_dpa_HOST);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(T_t_HOST->data,          T_t_DEV);
    turbotmp::copy_FortranHost_to_array4(T_b_HOST->data,          T_b_DEV);
    turbotmp::copy_FortranHost_to_array4(S_t_HOST->data,          S_t_DEV);
    turbotmp::copy_FortranHost_to_array4(S_b_HOST->data,          S_b_DEV);
    turbotmp::copy_FortranHost_to_array4(e_HOST->data,            e_DEV);
    turbotmp::copy_FortranHost_to_array4(bathyT_HOST->data,       bathyT_DEV);
    turbotmp::copy_FortranHost_to_array4(z0pres_HOST->data,       z0pres_DEV);
    turbotmp::copy_FortranHost_to_array4(dpa_HOST->data,          dpa_DEV);
    turbotmp::copy_FortranHost_to_array4(inty_dpa_HOST->data,     inty_dpa_DEV);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::generic_plm_update_inty_dpa(bxV0,
        T_t_DEV.arr, T_b_DEV.arr, S_t_DEV.arr, S_b_DEV.arr, e_DEV.arr, bathyT_DEV.arr,
        z0pres_DEV.arr, dpa_DEV.arr, inty_dpa_DEV.arr,
        GxRho, G_e, dz_subroundoff, massWeightToggle, TopWeightToggle, massWeightNVonlyToggle,
        h_nonvanished, use_rho_ref, use_stanley_eos, rho_ref, *EOS_HOST);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    turbotmp::copy_array4_to_FortranHost(inty_dpa_DEV, inty_dpa_HOST->data);

    /// Free everything we allocated
    turbotmp::free_array4(T_t_DEV);
    turbotmp::free_array4(T_b_DEV);
    turbotmp::free_array4(S_t_DEV);
    turbotmp::free_array4(S_b_DEV);
    turbotmp::free_array4(e_DEV);
    turbotmp::free_array4(bathyT_DEV);
    turbotmp::free_array4(z0pres_DEV);
    turbotmp::free_array4(dpa_DEV);
    turbotmp::free_array4(inty_dpa_DEV);
}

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
                                                const double h_nv)
{
    /// Reconstruct the iteration Boxes (Fortran 1-based -> AMReX 0-based)
    Box bxH0 = turbotmp::to_box(bxH0_HOST);
    Box bxQ0 = turbotmp::to_box(bxQ0_HOST);
    Box bxHface = turbotmp::to_box(bxHface_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto T_DEV        = turbotmp::make_array4(&tv_HOST->T);
    auto S_DEV        = turbotmp::make_array4(&tv_HOST->S);
    auto T_t_DEV      = turbotmp::make_array4(T_t_HOST);
    auto T_b_DEV      = turbotmp::make_array4(T_b_HOST);
    auto S_t_DEV      = turbotmp::make_array4(S_t_HOST);
    auto S_b_DEV      = turbotmp::make_array4(S_b_HOST);
    auto e_DEV        = turbotmp::make_array4(e_HOST);
    auto bathyT_DEV   = turbotmp::make_array4(bathyT_HOST);
    auto dpa_DEV      = turbotmp::make_array4(dpa_HOST);

    /// intz_dpa, intx_dpa, inty_dpa, Z_0p may be unallocated (data == nullptr);
    /// only allocate/copy them when allocated.
    const bool intz_dpa_allocated = (intz_dpa_HOST->data != nullptr);
    const bool intx_dpa_allocated = (intx_dpa_HOST->data != nullptr);
    const bool inty_dpa_allocated = (inty_dpa_HOST->data != nullptr);
    const bool Z_0p_allocated = (Z_0p_HOST->data != nullptr);
    turbotmp::A4Box intz_dpa_DEV{};
    turbotmp::A4Box intx_dpa_DEV{};
    turbotmp::A4Box inty_dpa_DEV{};
    turbotmp::A4Box Z_0p_DEV{};
    if (intz_dpa_allocated) intz_dpa_DEV = turbotmp::make_array4(intz_dpa_HOST);
    if (intx_dpa_allocated) intx_dpa_DEV = turbotmp::make_array4(intx_dpa_HOST);
    if (inty_dpa_allocated) inty_dpa_DEV = turbotmp::make_array4(inty_dpa_HOST);
    if (Z_0p_allocated) Z_0p_DEV = turbotmp::make_array4(Z_0p_HOST);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(tv_HOST->T.data, T_DEV);
    turbotmp::copy_FortranHost_to_array4(tv_HOST->S.data, S_DEV);
    turbotmp::copy_FortranHost_to_array4(T_t_HOST->data, T_t_DEV);
    turbotmp::copy_FortranHost_to_array4(T_b_HOST->data, T_b_DEV);
    turbotmp::copy_FortranHost_to_array4(S_t_HOST->data, S_t_DEV);
    turbotmp::copy_FortranHost_to_array4(S_b_HOST->data, S_b_DEV);
    turbotmp::copy_FortranHost_to_array4(e_HOST->data, e_DEV);
    turbotmp::copy_FortranHost_to_array4(bathyT_HOST->data, bathyT_DEV);
    turbotmp::copy_FortranHost_to_array4(dpa_HOST->data, dpa_DEV);
    if (intz_dpa_allocated) turbotmp::copy_FortranHost_to_array4(intz_dpa_HOST->data, intz_dpa_DEV);
    if (intx_dpa_allocated) turbotmp::copy_FortranHost_to_array4(intx_dpa_HOST->data, intx_dpa_DEV);
    if (inty_dpa_allocated) turbotmp::copy_FortranHost_to_array4(inty_dpa_HOST->data, inty_dpa_DEV);
    if (Z_0p_allocated) turbotmp::copy_FortranHost_to_array4(Z_0p_HOST->data, Z_0p_DEV);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::int_density_dz_generic_ppm(bxH0, bxQ0, bxHface,
                                    T_DEV.arr, S_DEV.arr, T_t_DEV.arr, T_b_DEV.arr, S_t_DEV.arr, S_b_DEV.arr,
                                    e_DEV.arr, rho_ref, rho_0, G_e, dz_subroundoff, bathyT_DEV.arr,
                                    *EOS_HOST, use_stanley_eos,
                                    dpa_DEV.arr, intz_dpa_DEV.arr, intx_dpa_DEV.arr, inty_dpa_DEV.arr,
                                    MassWghtInterp, Z_0p_DEV.arr, MassWghtInterpVanOnly, h_nv);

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
    turbotmp::free_array4(T_t_DEV);
    turbotmp::free_array4(T_b_DEV);
    turbotmp::free_array4(S_t_DEV);
    turbotmp::free_array4(S_b_DEV);
    turbotmp::free_array4(e_DEV);
    turbotmp::free_array4(bathyT_DEV);
    turbotmp::free_array4(dpa_DEV);
    turbotmp::free_array4(intz_dpa_DEV);
    turbotmp::free_array4(intx_dpa_DEV);
    turbotmp::free_array4(inty_dpa_DEV);
    turbotmp::free_array4(Z_0p_DEV);
}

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
                                                 const double p_nv)
{
    /// Reconstruct the iteration Boxes (Fortran 1-based -> AMReX 0-based)
    Box bxH0 = turbotmp::to_box(bxH0_HOST);
    Box bxQ0 = turbotmp::to_box(bxQ0_HOST);
    Box bxHface = turbotmp::to_box(bxHface_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto T_t_DEV      = turbotmp::make_array4(T_t_HOST);
    auto T_b_DEV      = turbotmp::make_array4(T_b_HOST);
    auto S_t_DEV      = turbotmp::make_array4(S_t_HOST);
    auto S_b_DEV      = turbotmp::make_array4(S_b_HOST);
    auto p_DEV        = turbotmp::make_array4(p_HOST);
    auto bathyP_DEV   = turbotmp::make_array4(bathyP_HOST);
    auto dza_DEV      = turbotmp::make_array4(dza_HOST);

    /// intp_dza, intx_dza, inty_dza, P_surf may be unallocated (data == nullptr);
    /// only allocate/copy them when allocated.
    const bool intp_dza_allocated = (intp_dza_HOST->data != nullptr);
    const bool intx_dza_allocated = (intx_dza_HOST->data != nullptr);
    const bool inty_dza_allocated = (inty_dza_HOST->data != nullptr);
    const bool P_surf_allocated = (P_surf_HOST->data != nullptr);
    turbotmp::A4Box intp_dza_DEV{};
    turbotmp::A4Box intx_dza_DEV{};
    turbotmp::A4Box inty_dza_DEV{};
    turbotmp::A4Box P_surf_DEV{};
    if (intp_dza_allocated) intp_dza_DEV = turbotmp::make_array4(intp_dza_HOST);
    if (intx_dza_allocated) intx_dza_DEV = turbotmp::make_array4(intx_dza_HOST);
    if (inty_dza_allocated) inty_dza_DEV = turbotmp::make_array4(inty_dza_HOST);
    if (P_surf_allocated) P_surf_DEV = turbotmp::make_array4(P_surf_HOST);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(T_t_HOST->data, T_t_DEV);
    turbotmp::copy_FortranHost_to_array4(T_b_HOST->data, T_b_DEV);
    turbotmp::copy_FortranHost_to_array4(S_t_HOST->data, S_t_DEV);
    turbotmp::copy_FortranHost_to_array4(S_b_HOST->data, S_b_DEV);
    turbotmp::copy_FortranHost_to_array4(p_HOST->data, p_DEV);
    turbotmp::copy_FortranHost_to_array4(bathyP_HOST->data, bathyP_DEV);
    turbotmp::copy_FortranHost_to_array4(dza_HOST->data, dza_DEV);
    if (intp_dza_allocated) turbotmp::copy_FortranHost_to_array4(intp_dza_HOST->data, intp_dza_DEV);
    if (intx_dza_allocated) turbotmp::copy_FortranHost_to_array4(intx_dza_HOST->data, intx_dza_DEV);
    if (inty_dza_allocated) turbotmp::copy_FortranHost_to_array4(inty_dza_HOST->data, inty_dza_DEV);
    if (P_surf_allocated) turbotmp::copy_FortranHost_to_array4(P_surf_HOST->data, P_surf_DEV);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::int_spec_vol_dp_generic_plm(bxH0, bxQ0, bxHface,
                                     T_t_DEV.arr, T_b_DEV.arr, S_t_DEV.arr, S_b_DEV.arr, p_DEV.arr,
                                     alpha_ref, dP_neglect, bathyP_DEV.arr, *EOS_HOST,
                                     dza_DEV.arr, intp_dza_DEV.arr, intx_dza_DEV.arr, inty_dza_DEV.arr,
                                     P_surf_DEV.arr, MassWghtInterp, MassWghtInterpVanOnly, p_nv);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    turbotmp::copy_array4_to_FortranHost(dza_DEV, dza_HOST->data);
    if (intp_dza_allocated) turbotmp::copy_array4_to_FortranHost(intp_dza_DEV, intp_dza_HOST->data);
    if (intx_dza_allocated) turbotmp::copy_array4_to_FortranHost(intx_dza_DEV, intx_dza_HOST->data);
    if (inty_dza_allocated) turbotmp::copy_array4_to_FortranHost(inty_dza_DEV, inty_dza_HOST->data);

    /// Free everything we allocated (freeing a never-allocated container is a no-op)
    turbotmp::free_array4(T_t_DEV);
    turbotmp::free_array4(T_b_DEV);
    turbotmp::free_array4(S_t_DEV);
    turbotmp::free_array4(S_b_DEV);
    turbotmp::free_array4(p_DEV);
    turbotmp::free_array4(bathyP_DEV);
    turbotmp::free_array4(dza_DEV);
    turbotmp::free_array4(intp_dza_DEV);
    turbotmp::free_array4(intx_dza_DEV);
    turbotmp::free_array4(inty_dza_DEV);
    turbotmp::free_array4(P_surf_DEV);
}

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
                                            const double h_nv)
{
    /// Reconstruct the iteration Boxes (Fortran 1-based -> AMReX 0-based)
    Box bxH0 = turbotmp::to_box(bxH0_HOST);
    Box bxU0 = turbotmp::to_box(bxU0_HOST);
    Box bxV0 = turbotmp::to_box(bxV0_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto e_DEV        = turbotmp::make_array4(e_HOST);
    auto bathyT_DEV   = turbotmp::make_array4(bathyT_HOST);
    auto SSH_DEV      = turbotmp::make_array4(SSH_HOST);
    auto MassWt_u_DEV = turbotmp::make_array4(MassWt_u_HOST);
    auto MassWt_v_DEV = turbotmp::make_array4(MassWt_v_HOST);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(e_HOST->data, e_DEV);
    turbotmp::copy_FortranHost_to_array4(bathyT_HOST->data, bathyT_DEV);
    turbotmp::copy_FortranHost_to_array4(SSH_HOST->data, SSH_DEV);
    turbotmp::copy_FortranHost_to_array4(MassWt_u_HOST->data, MassWt_u_DEV);
    turbotmp::copy_FortranHost_to_array4(MassWt_v_HOST->data, MassWt_v_DEV);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::diagnose_mass_weight_Z(bxH0, bxU0, bxV0, e_DEV.arr, bathyT_DEV.arr, SSH_DEV.arr, dz_neglect,
                                MassWghtInterp, MassWt_u_DEV.arr, MassWt_v_DEV.arr, MassWghtInterpVanOnly,
                                h_nv);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    turbotmp::copy_array4_to_FortranHost(MassWt_u_DEV, MassWt_u_HOST->data);
    turbotmp::copy_array4_to_FortranHost(MassWt_v_DEV, MassWt_v_HOST->data);

    /// Free everything we allocated
    turbotmp::free_array4(e_DEV);
    turbotmp::free_array4(bathyT_DEV);
    turbotmp::free_array4(SSH_DEV);
    turbotmp::free_array4(MassWt_u_DEV);
    turbotmp::free_array4(MassWt_v_DEV);
}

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
                                            const double p_nv)
{
    /// Reconstruct the iteration Boxes (Fortran 1-based -> AMReX 0-based)
    Box bxH0 = turbotmp::to_box(bxH0_HOST);
    Box bxU0 = turbotmp::to_box(bxU0_HOST);
    Box bxV0 = turbotmp::to_box(bxV0_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto p_DEV        = turbotmp::make_array4(p_HOST);
    auto bathyP_DEV   = turbotmp::make_array4(bathyP_HOST);
    auto P_surf_DEV   = turbotmp::make_array4(P_surf_HOST);
    auto MassWt_u_DEV = turbotmp::make_array4(MassWt_u_HOST);
    auto MassWt_v_DEV = turbotmp::make_array4(MassWt_v_HOST);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(p_HOST->data, p_DEV);
    turbotmp::copy_FortranHost_to_array4(bathyP_HOST->data, bathyP_DEV);
    turbotmp::copy_FortranHost_to_array4(P_surf_HOST->data, P_surf_DEV);
    turbotmp::copy_FortranHost_to_array4(MassWt_u_HOST->data, MassWt_u_DEV);
    turbotmp::copy_FortranHost_to_array4(MassWt_v_HOST->data, MassWt_v_DEV);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::diagnose_mass_weight_p(bxH0, bxU0, bxV0, p_DEV.arr, bathyP_DEV.arr, P_surf_DEV.arr, dP_neglect,
                                MassWghtInterp, MassWt_u_DEV.arr, MassWt_v_DEV.arr, MassWghtInterpVanOnly,
                                p_nv);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    turbotmp::copy_array4_to_FortranHost(MassWt_u_DEV, MassWt_u_HOST->data);
    turbotmp::copy_array4_to_FortranHost(MassWt_v_DEV, MassWt_v_HOST->data);

    /// Free everything we allocated
    turbotmp::free_array4(p_DEV);
    turbotmp::free_array4(bathyP_DEV);
    turbotmp::free_array4(P_surf_DEV);
    turbotmp::free_array4(MassWt_u_DEV);
    turbotmp::free_array4(MassWt_v_DEV);
}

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
void turbotmp_int_density_dz_generic_plm_bridge([[maybe_unused]] const Box_C* bxH0_HOST,
                                                [[maybe_unused]] const Box_C* bxQ0_HOST,
                                                const Box_C* bxU0_HOST,
                                                const Box_C* bxV0_HOST,
                                                const Box_C* bxHface_HOST,
                                                [[maybe_unused]] const PressureForce_tv_C* tv_HOST,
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
                                                const double h_nv)
{
    /// Reconstruct the iteration Boxes (Fortran 1-based -> AMReX 0-based)
    Box bxU0 = turbotmp::to_box(bxU0_HOST);
    Box bxV0 = turbotmp::to_box(bxV0_HOST);
    Box bxHface = turbotmp::to_box(bxHface_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto T_t_DEV      = turbotmp::make_array4(T_t_HOST);
    auto T_b_DEV      = turbotmp::make_array4(T_b_HOST);
    auto S_t_DEV      = turbotmp::make_array4(S_t_HOST);
    auto S_b_DEV      = turbotmp::make_array4(S_b_HOST);
    auto e_DEV        = turbotmp::make_array4(e_HOST);
    auto bathyT_DEV   = turbotmp::make_array4(bathyT_HOST);
    auto dpa_DEV      = turbotmp::make_array4(dpa_HOST);

    /// intz_dpa, intx_dpa, inty_dpa, Z_0p may be unallocated (data == nullptr);
    /// only allocate/copy them when allocated.
    const bool intz_dpa_allocated = (intz_dpa_HOST->data != nullptr);
    const bool intx_dpa_allocated = (intx_dpa_HOST->data != nullptr);
    const bool inty_dpa_allocated = (inty_dpa_HOST->data != nullptr);
    const bool Z_0p_allocated = (Z_0p_HOST->data != nullptr);
    turbotmp::A4Box intz_dpa_DEV{};
    turbotmp::A4Box intx_dpa_DEV{};
    turbotmp::A4Box inty_dpa_DEV{};
    turbotmp::A4Box Z_0p_DEV{};
    if (intz_dpa_allocated) intz_dpa_DEV = turbotmp::make_array4(intz_dpa_HOST);
    if (intx_dpa_allocated) intx_dpa_DEV = turbotmp::make_array4(intx_dpa_HOST);
    if (inty_dpa_allocated) inty_dpa_DEV = turbotmp::make_array4(inty_dpa_HOST);
    if (Z_0p_allocated) Z_0p_DEV = turbotmp::make_array4(Z_0p_HOST);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(T_t_HOST->data, T_t_DEV);
    turbotmp::copy_FortranHost_to_array4(T_b_HOST->data, T_b_DEV);
    turbotmp::copy_FortranHost_to_array4(S_t_HOST->data, S_t_DEV);
    turbotmp::copy_FortranHost_to_array4(S_b_HOST->data, S_b_DEV);
    turbotmp::copy_FortranHost_to_array4(e_HOST->data, e_DEV);
    turbotmp::copy_FortranHost_to_array4(bathyT_HOST->data, bathyT_DEV);
    turbotmp::copy_FortranHost_to_array4(dpa_HOST->data, dpa_DEV);
    if (intz_dpa_allocated) turbotmp::copy_FortranHost_to_array4(intz_dpa_HOST->data, intz_dpa_DEV);
    if (intx_dpa_allocated) turbotmp::copy_FortranHost_to_array4(intx_dpa_HOST->data, intx_dpa_DEV);
    if (inty_dpa_allocated) turbotmp::copy_FortranHost_to_array4(inty_dpa_HOST->data, inty_dpa_DEV);
    if (Z_0p_allocated) turbotmp::copy_FortranHost_to_array4(Z_0p_HOST->data, Z_0p_DEV);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::int_density_dz_generic_plm(bxU0, bxV0, bxHface,
                                    T_t_DEV.arr, T_b_DEV.arr, S_t_DEV.arr, S_b_DEV.arr,
                                    e_DEV.arr, rho_ref, rho_0, G_e, dz_subroundoff, bathyT_DEV.arr,
                                    *EOS_HOST, use_stanley_eos,
                                    dpa_DEV.arr, intz_dpa_DEV.arr, intx_dpa_DEV.arr, inty_dpa_DEV.arr,
                                    MassWghtInterp, use_inaccurate_form, Z_0p_DEV.arr,
                                    MassWghtInterpVanOnly, h_nv);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    turbotmp::copy_array4_to_FortranHost(dpa_DEV, dpa_HOST->data);
    if (intz_dpa_allocated) turbotmp::copy_array4_to_FortranHost(intz_dpa_DEV, intz_dpa_HOST->data);
    if (intx_dpa_allocated) turbotmp::copy_array4_to_FortranHost(intx_dpa_DEV, intx_dpa_HOST->data);
    if (inty_dpa_allocated) turbotmp::copy_array4_to_FortranHost(inty_dpa_DEV, inty_dpa_HOST->data);

    /// Free everything we allocated (freeing a never-allocated container is a no-op)
    turbotmp::free_array4(T_t_DEV);
    turbotmp::free_array4(T_b_DEV);
    turbotmp::free_array4(S_t_DEV);
    turbotmp::free_array4(S_b_DEV);
    turbotmp::free_array4(e_DEV);
    turbotmp::free_array4(bathyT_DEV);
    turbotmp::free_array4(dpa_DEV);
    turbotmp::free_array4(intz_dpa_DEV);
    turbotmp::free_array4(intx_dpa_DEV);
    turbotmp::free_array4(inty_dpa_DEV);
    turbotmp::free_array4(Z_0p_DEV);
}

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
                                       const double h_nv)
{
    /// Reconstruct the iteration Boxes (Fortran 1-based -> AMReX 0-based)
    Box bxH0    = turbotmp::to_box(bxH0_HOST);
    Box bxQ0    = turbotmp::to_box(bxQ0_HOST);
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
    MOM::int_density_dz_tr(bxH0, bxQ0, bxU0, bxV0, bxHface,
                           T_DEV.arr, S_DEV.arr, e_DEV.arr,
                           rho_ref, rho_0, G_e, *EOS_HOST,
                           dpa_DEV.arr, intz_dpa_DEV.arr, intx_dpa_DEV.arr, inty_dpa_DEV.arr,
                           bathyT_DEV.arr, SSH_DEV.arr,
                           dz_neglect, MassWghtInterp,
                           Z_0p_DEV.arr, MassWghtInterpVanOnly, h_nv);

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
                                            const double p_nv)
{
    /// Reconstruct the iteration Boxes (Fortran 1-based -> AMReX 0-based)
    Box bxH0   = turbotmp::to_box(bxH0_HOST);
    Box bxQ0   = turbotmp::to_box(bxQ0_HOST);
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
    MOM::int_specific_vol_dp_tr(bxH0, bxQ0, bxU0, bxV0, bxHdza,
                                T_DEV.arr, S_DEV.arr, p_DEV.arr,
                                alpha_ref, *EOS_HOST,
                                dza_DEV.arr, intp_dza_DEV.arr, intx_dza_DEV.arr, inty_dza_DEV.arr,
                                bathyP_DEV.arr, P_surf_DEV.arr,
                                dP_tiny, MassWghtInterp, MassWghtInterpVanOnly, p_nv);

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
