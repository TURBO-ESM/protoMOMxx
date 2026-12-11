// SKILLS: 0.3.3
/// @file turbotmp_mom_pressureforce_mont_bridge.cpp
/// @brief Marshalling bridges between the MOM6 Fortran shims in MOM_PressureForce_Mont
///        (mode = AMREX) and the AMReX kernels in mom_pressureforce_mont.cpp.

#include <AMReX_Arena.H>
#include <AMReX_Gpu.H>

#include "mom_pressureforce_mont.hpp"
#include "turbotmp_helper.hpp"
#include "turbotmp_mom_pressureforce_tv.hpp"
#include "turbotmp_mom_pressureforce_mont_bridge.h"
#include "turbotmp_mom_optional_array4.hpp"

using namespace amrex;

/// @brief Bridge for the MOM6 Set_pbce_Bouss subroutine.
///
/// @param bxH0_HOST     The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0_HOST     The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxHface_HOST  h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param e_HOST        Interface height [Z ~> m].
/// @param tv_HOST       Thermodynamic variables
/// @param Gcore_HOST    Persistent copies of the core ocean grid fields
/// @param vgrid_HOST    The vertical grid constants
/// @param Rho0          The "Boussinesq" ocean density [R ~> kg m-3].
/// @param GFS_scale     Ratio between gravity applied to top interface and the gravitational
///                      acceleration of the planet [nondim]. Usually this ratio is 1.
/// @param pbce_HOST     The baroclinic pressure anomaly in each layer due to free surface height
///                      anomalies [L2 T-2 H-1 ~> m s-2].
/// @param rho_star_HOST The layer densities (maybe compressibility compensated), times g/rho_0
///                      [L2 Z-1 T-2 ~> m s-2]; may be unallocated (data == nullptr)
/// @param nkblock       The number of vertical levels in each block for the variable density
///                      near-surface layer.
void turbotmp_set_pbce_bouss_bridge(const Box_C* bxH0_HOST,
                                    [[maybe_unused]] const Box_C* bxQ0_HOST,
                                    const Box_C* bxHface_HOST,
                                    const RealArray_C* e_HOST,
                                    const PressureForce_tv_C* tv_HOST,
                                    const grid_core_C* Gcore_HOST,
                                    const PF_vgrid_consts_CS_C* vgrid_HOST,
                                    const double Rho0,
                                    const double GFS_scale,
                                    RealArray_C* pbce_HOST,
                                    const RealArray_C* rho_star_HOST,
                                    [[maybe_unused]] const int nkblock)
{
    /// Reconstruct the iteration Boxes (Fortran 1-based -> AMReX 0-based)
    Box bxH0 = turbotmp::to_box(bxH0_HOST);
    Box bxHface = turbotmp::to_box(bxHface_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto e_DEV       = turbotmp::make_array4(e_HOST);
    auto meanSL_DEV  = turbotmp::make_array4(&Gcore_HOST->meanSL);
    auto g_prime_DEV = turbotmp::make_array4(&vgrid_HOST->g_prime_a);
    auto pbce_DEV    = turbotmp::make_array4(pbce_HOST);

    /// T, S, rho_star may be unallocated (data == nullptr);
    /// only allocate/copy them when allocated.
    const bool T_allocated = (tv_HOST->T.data != nullptr);
    const bool S_allocated = (tv_HOST->S.data != nullptr);
    const bool rho_star_allocated = (rho_star_HOST->data != nullptr);
    turbotmp::A4Box T_DEV{};
    turbotmp::A4Box S_DEV{};
    turbotmp::A4Box rho_star_DEV{};
    if (T_allocated) T_DEV = turbotmp::make_array4(&tv_HOST->T);
    if (S_allocated) S_DEV = turbotmp::make_array4(&tv_HOST->S);
    if (rho_star_allocated) rho_star_DEV = turbotmp::make_array4(rho_star_HOST);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(e_HOST->data, e_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->meanSL.data, meanSL_DEV);
    turbotmp::copy_FortranHost_to_array4(vgrid_HOST->g_prime_a.data, g_prime_DEV);
    turbotmp::copy_FortranHost_to_array4(pbce_HOST->data, pbce_DEV);
    if (T_allocated) turbotmp::copy_FortranHost_to_array4(tv_HOST->T.data, T_DEV);
    if (S_allocated) turbotmp::copy_FortranHost_to_array4(tv_HOST->S.data, S_DEV);
    if (rho_star_allocated) turbotmp::copy_FortranHost_to_array4(rho_star_HOST->data, rho_star_DEV);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::Set_pbce_Bouss(bxH0, bxHface, e_DEV.arr, T_DEV.arr, S_DEV.arr, tv_HOST->eqn_of_state,
                        meanSL_DEV.arr, g_prime_DEV.arr, vgrid_HOST->g_Earth, vgrid_HOST->Rho0,
                        vgrid_HOST->H_to_Z, vgrid_HOST->dZ_subroundoff, Rho0, GFS_scale,
                        pbce_DEV.arr, rho_star_DEV.arr);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    turbotmp::copy_array4_to_FortranHost(pbce_DEV, pbce_HOST->data);

    /// Free everything we allocated (freeing a never-allocated container is a no-op)
    turbotmp::free_array4(e_DEV);
    turbotmp::free_array4(meanSL_DEV);
    turbotmp::free_array4(g_prime_DEV);
    turbotmp::free_array4(pbce_DEV);
    turbotmp::free_array4(T_DEV);
    turbotmp::free_array4(S_DEV);
    turbotmp::free_array4(rho_star_DEV);
}

/// @brief Bridge for the MOM6 Set_pbce_nonBouss subroutine.
///
/// @param bxH0_HOST       The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0_HOST       The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxHface_HOST    h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param bxHintI_HOST    Interior interfaces, [is:ie, js:je, ks+1:ke]
/// @param p_HOST          Interface pressures [R L2 T-2 ~> Pa].
/// @param tv_HOST         Thermodynamic variables
/// @param vgrid_HOST      The vertical grid constants
/// @param GFS_scale       Ratio between gravity applied to top interface and the gravitational
///                        acceleration of the planet [nondim]. Usually this ratio is 1.
/// @param pbce_HOST       The baroclinic pressure anomaly in each layer due to free surface height
///                        anomalies [L2 H-1 T-2 ~> m4 kg-1 s-2].
/// @param alpha_star_HOST The layer specific volumes (maybe compressibility compensated)
///                        [R-1 ~> m3 kg-1]; may be unallocated (data == nullptr)
void turbotmp_set_pbce_nonbouss_bridge(const Box_C* bxH0_HOST,
                                       [[maybe_unused]] const Box_C* bxQ0_HOST,
                                       const Box_C* bxHface_HOST,
                                       [[maybe_unused]] const Box_C* bxHintI_HOST,
                                       const RealArray_C* p_HOST,
                                       const PressureForce_tv_C* tv_HOST,
                                       const PF_vgrid_consts_CS_C* vgrid_HOST,
                                       const double GFS_scale,
                                       RealArray_C* pbce_HOST,
                                       const RealArray_C* alpha_star_HOST)
{
    /// Reconstruct the iteration Boxes (Fortran 1-based -> AMReX 0-based)
    Box bxH0 = turbotmp::to_box(bxH0_HOST);
    Box bxHface = turbotmp::to_box(bxHface_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto p_DEV    = turbotmp::make_array4(p_HOST);
    auto Rlay_DEV = turbotmp::make_array4(&vgrid_HOST->Rlay_a);
    auto pbce_DEV = turbotmp::make_array4(pbce_HOST);

    /// T, S, alpha_star may be unallocated (data == nullptr);
    /// only allocate/copy them when allocated.
    const bool T_allocated = (tv_HOST->T.data != nullptr);
    const bool S_allocated = (tv_HOST->S.data != nullptr);
    const bool alpha_star_allocated = (alpha_star_HOST->data != nullptr);
    turbotmp::A4Box T_DEV{};
    turbotmp::A4Box S_DEV{};
    turbotmp::A4Box alpha_star_DEV{};
    if (T_allocated) T_DEV = turbotmp::make_array4(&tv_HOST->T);
    if (S_allocated) S_DEV = turbotmp::make_array4(&tv_HOST->S);
    if (alpha_star_allocated) alpha_star_DEV = turbotmp::make_array4(alpha_star_HOST);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(p_HOST->data, p_DEV);
    turbotmp::copy_FortranHost_to_array4(vgrid_HOST->Rlay_a.data, Rlay_DEV);
    turbotmp::copy_FortranHost_to_array4(pbce_HOST->data, pbce_DEV);
    if (T_allocated) turbotmp::copy_FortranHost_to_array4(tv_HOST->T.data, T_DEV);
    if (S_allocated) turbotmp::copy_FortranHost_to_array4(tv_HOST->S.data, S_DEV);
    if (alpha_star_allocated) turbotmp::copy_FortranHost_to_array4(alpha_star_HOST->data, alpha_star_DEV);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::Set_pbce_nonBouss(bxH0, bxHface, p_DEV.arr, T_DEV.arr, S_DEV.arr, tv_HOST->eqn_of_state,
                           Rlay_DEV.arr, vgrid_HOST->g_Earth, vgrid_HOST->H_to_RZ,
                           vgrid_HOST->H_subroundoff, GFS_scale, pbce_DEV.arr, alpha_star_DEV.arr);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    turbotmp::copy_array4_to_FortranHost(pbce_DEV, pbce_HOST->data);

    /// Free everything we allocated (freeing a never-allocated container is a no-op)
    turbotmp::free_array4(p_DEV);
    turbotmp::free_array4(Rlay_DEV);
    turbotmp::free_array4(pbce_DEV);
    turbotmp::free_array4(T_DEV);
    turbotmp::free_array4(S_DEV);
    turbotmp::free_array4(alpha_star_DEV);
}

/// @brief Bridge for the MOM6 PressureForce_Mont_nonBouss subroutine.
///
/// @param bxH0_HOST        The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0_HOST        The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxU0_HOST        The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0_HOST        The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHface_HOST     h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param bxHintI_HOST     Interior interfaces, [is:ie, js:je, ks+1:ke]
/// @param bxHbuf_HOST      h-points beside the faces in the mixed and buffer layers,
///                         [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
/// @param bxHisop_HOST     h-points beside the faces in the interior layers,
///                         [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
/// @param bxHhalo_HOST     h-points with a halo of one point, [is-1:ie+1, js-1:je+1, ks:ke]
/// @param h_HOST           Layer thickness, [H ~> kg m-2].
/// @param tv_HOST          Thermodynamic variables
/// @param PFu_HOST         Zonal acceleration due to pressure gradients (equal to -dM/dx)
///                         [L T-2 ~> m s-2].
/// @param PFv_HOST         Meridional acceleration due to pressure gradients (equal to -dM/dy)
///                         [L T-2 ~> m s-2].
/// @param Gcore_HOST       Persistent copies of the core ocean grid fields
/// @param vgrid_HOST       The vertical grid constants
/// @param Domain           The ocean model domain, passed whole to calc_SAL
/// @param Z_to_m           Converts depths to m in calc_SAL's reproducing sums [m Z-1 ~> 1]
/// @param CS_HOST          Montgomery potential PGF options
/// @param sal_opts_HOST    SAL options and reference bottom pressure
/// @param SAL_CSp          SAL control structure
/// @param PFu_bc_diag_HOST Zonal accelerations due to pressure gradients deriving from density
///                         gradients within layers [L T-2 ~> m s-2]; may be unallocated
///                         (data == nullptr)
/// @param PFv_bc_diag_HOST Meridional accelerations due to pressure gradients deriving from density
///                         gradients within layers [L T-2 ~> m s-2]; may be unallocated
///                         (data == nullptr)
/// @param p_atm_HOST       The pressure at the ice-ocean or atmosphere-ocean [R L2 T-2 ~> Pa]; may
///                         be unallocated (data == nullptr)
/// @param e_sal_HOST       Bottom geopotential anomaly due to self-attraction and loading [Z ~> m].
/// @param e_tide_eq_HOST   Bottom geopotential anomaly due to tidal forces from astronomical sources
///                         [Z ~> m].
/// @param e_tide_sal_HOST  Bottom geopotential anomaly due to harmonic self-attraction and loading
///                         specific to tides [Z ~> m].
/// @param pbce_HOST        The baroclinic pressure anomaly in each layer due to free surface height
///                         anomalies, [L2 T-2 H-1 ~> m s-2 or m4 kg-1 s-2]; may be unallocated
///                         (data == nullptr)
/// @param eta_HOST         The total column mass used to calculate PFu and PFv [H ~> kg m-2]; may be
///                         unallocated (data == nullptr)
void turbotmp_pressureforce_mont_nonbouss_bridge(const Box_C* bxH0_HOST,
                                                 const Box_C* bxQ0_HOST,
                                                 const Box_C* bxU0_HOST,
                                                 const Box_C* bxV0_HOST,
                                                 const Box_C* bxHface_HOST,
                                                 [[maybe_unused]] const Box_C* bxHintI_HOST,
                                                 const Box_C* bxHbuf_HOST,
                                                 const Box_C* bxHisop_HOST,
                                                 const Box_C* bxHhalo_HOST,
                                                 const RealArray_C* h_HOST,
                                                 const PressureForce_tv_C* tv_HOST,
                                                 RealArray_C* PFu_HOST,
                                                 RealArray_C* PFv_HOST,
                                                 const grid_core_C* Gcore_HOST,
                                                 const PF_vgrid_consts_CS_C* vgrid_HOST,
                                                 [[maybe_unused]] MOM_domain_type* Domain,
                                                 [[maybe_unused]] const double Z_to_m,
                                                 const PF_Mont_opts_CS_C* CS_HOST,
                                                 [[maybe_unused]] const SAL_scalar_CS_C* sal_opts_HOST,
                                                 [[maybe_unused]] SAL_CS* SAL_CSp,
                                                 RealArray_C* PFu_bc_diag_HOST,
                                                 RealArray_C* PFv_bc_diag_HOST,
                                                 const RealArray_C* p_atm_HOST,
                                                 RealArray_C* e_sal_HOST,
                                                 const RealArray_C* e_tide_eq_HOST,
                                                 const RealArray_C* e_tide_sal_HOST,
                                                 RealArray_C* pbce_HOST,
                                                 RealArray_C* eta_HOST)
{
    /// Reconstruct the iteration Boxes (Fortran 1-based -> AMReX 0-based)
    Box bxH0    = turbotmp::to_box(bxH0_HOST);
    Box bxQ0    = turbotmp::to_box(bxQ0_HOST);
    Box bxU0    = turbotmp::to_box(bxU0_HOST);
    Box bxV0    = turbotmp::to_box(bxV0_HOST);
    Box bxHface = turbotmp::to_box(bxHface_HOST);
    Box bxHbuf  = turbotmp::to_box(bxHbuf_HOST);
    Box bxHisop = turbotmp::to_box(bxHisop_HOST);
    Box bxHhalo = turbotmp::to_box(bxHhalo_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto h_DEV          = turbotmp::make_array4(h_HOST);
    auto PFu_DEV        = turbotmp::make_array4(PFu_HOST);
    auto PFv_DEV        = turbotmp::make_array4(PFv_HOST);
    auto bathyT_DEV     = turbotmp::make_array4(&Gcore_HOST->bathyT);
    auto meanSL_DEV     = turbotmp::make_array4(&Gcore_HOST->meanSL);
    auto IdxCu_DEV      = turbotmp::make_array4(&Gcore_HOST->IdxCu);
    auto IdyCv_DEV      = turbotmp::make_array4(&Gcore_HOST->IdyCv);
    auto Rlay_DEV       = turbotmp::make_array4(&vgrid_HOST->Rlay_a);
    auto e_sal_DEV      = turbotmp::make_array4(e_sal_HOST);
    auto e_tide_eq_DEV  = turbotmp::make_array4(e_tide_eq_HOST);
    auto e_tide_sal_DEV = turbotmp::make_array4(e_tide_sal_HOST);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(h_HOST->data,            h_DEV);
    turbotmp::copy_FortranHost_to_array4(PFu_HOST->data,          PFu_DEV);
    turbotmp::copy_FortranHost_to_array4(PFv_HOST->data,          PFv_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->bathyT.data, bathyT_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->meanSL.data, meanSL_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->IdxCu.data,  IdxCu_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->IdyCv.data,  IdyCv_DEV);
    turbotmp::copy_FortranHost_to_array4(vgrid_HOST->Rlay_a.data, Rlay_DEV);
    turbotmp::copy_FortranHost_to_array4(e_sal_HOST->data,        e_sal_DEV);
    turbotmp::copy_FortranHost_to_array4(e_tide_eq_HOST->data,    e_tide_eq_DEV);
    turbotmp::copy_FortranHost_to_array4(e_tide_sal_HOST->data,   e_tide_sal_DEV);

    /// The remaining arrays may be unallocated (data == nullptr); only allocate/copy them when
    /// allocated.
    auto T_DEV           = make_optional_array4(&tv_HOST->T);
    auto S_DEV           = make_optional_array4(&tv_HOST->S);
    auto PFu_bc_diag_DEV = make_optional_array4(PFu_bc_diag_HOST);
    auto PFv_bc_diag_DEV = make_optional_array4(PFv_bc_diag_HOST);
    auto p_atm_DEV       = make_optional_array4(p_atm_HOST);
    auto pbce_DEV        = make_optional_array4(pbce_HOST);
    auto eta_DEV         = make_optional_array4(eta_HOST);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::PressureForce_Mont_nonBouss(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, bxHhalo,
                                     h_DEV.arr, T_DEV.arr, S_DEV.arr, tv_HOST->P_Ref, tv_HOST->eqn_of_state,
                                     PFu_DEV.arr, PFv_DEV.arr,
                                     bathyT_DEV.arr, meanSL_DEV.arr, IdxCu_DEV.arr, IdyCv_DEV.arr,
                                     vgrid_HOST->g_Earth, vgrid_HOST->H_to_RZ, vgrid_HOST->H_subroundoff,
                                     vgrid_HOST->nk_rho_varies, Rlay_DEV.arr, *CS_HOST,
                                     PFu_bc_diag_DEV.arr, PFv_bc_diag_DEV.arr, p_atm_DEV.arr, e_sal_DEV.arr,
                                     e_tide_eq_DEV.arr, e_tide_sal_DEV.arr, pbce_DEV.arr, eta_DEV.arr);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    turbotmp::copy_array4_to_FortranHost(PFu_DEV,   PFu_HOST->data);
    turbotmp::copy_array4_to_FortranHost(PFv_DEV,   PFv_HOST->data);
    turbotmp::copy_array4_to_FortranHost(e_sal_DEV, e_sal_HOST->data);
    copy_optional_array4_to_FortranHost(PFu_bc_diag_DEV, PFu_bc_diag_HOST);
    copy_optional_array4_to_FortranHost(PFv_bc_diag_DEV, PFv_bc_diag_HOST);
    copy_optional_array4_to_FortranHost(pbce_DEV,        pbce_HOST);
    copy_optional_array4_to_FortranHost(eta_DEV,         eta_HOST);

    /// Free everything we allocated (freeing a never-allocated container is a no-op)
    turbotmp::free_array4(h_DEV);
    turbotmp::free_array4(PFu_DEV);
    turbotmp::free_array4(PFv_DEV);
    turbotmp::free_array4(bathyT_DEV);
    turbotmp::free_array4(meanSL_DEV);
    turbotmp::free_array4(IdxCu_DEV);
    turbotmp::free_array4(IdyCv_DEV);
    turbotmp::free_array4(Rlay_DEV);
    turbotmp::free_array4(e_sal_DEV);
    turbotmp::free_array4(e_tide_eq_DEV);
    turbotmp::free_array4(e_tide_sal_DEV);
    turbotmp::free_array4(T_DEV);
    turbotmp::free_array4(S_DEV);
    turbotmp::free_array4(PFu_bc_diag_DEV);
    turbotmp::free_array4(PFv_bc_diag_DEV);
    turbotmp::free_array4(p_atm_DEV);
    turbotmp::free_array4(pbce_DEV);
    turbotmp::free_array4(eta_DEV);
}

/// @brief Bridge for the MOM6 PressureForce_Mont_Bouss subroutine.
///
/// @param bxH0_HOST        The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0_HOST        The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxU0_HOST        The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0_HOST        The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHface_HOST     h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param bxHbuf_HOST      h-points beside the faces in the mixed and buffer layers,
///                         [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
/// @param bxHisop_HOST     h-points beside the faces in the interior layers,
///                         [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
/// @param h_HOST           Layer thickness [H ~> m].
/// @param tv_HOST          Thermodynamic variables
/// @param PFu_HOST         Zonal acceleration due to pressure gradients (equal to -dM/dx)
///                         [L T-2 ~> m s-2].
/// @param PFv_HOST         Meridional acceleration due to pressure gradients (equal to -dM/dy)
///                         [L T-2 ~> m s-2].
/// @param Gcore_HOST       Persistent copies of the core ocean grid fields
/// @param vgrid_HOST       The vertical grid constants
/// @param CS_HOST          Montgomery potential PGF options
/// @param PFu_bc_diag_HOST Zonal accelerations due to pressure gradients deriving from density
///                         gradients within layers [L T-2 ~> m s-2]; may be unallocated
///                         (data == nullptr)
/// @param PFv_bc_diag_HOST Meridional accelerations due to pressure gradients deriving from density
///                         gradients within layers [L T-2 ~> m s-2]; may be unallocated
///                         (data == nullptr)
/// @param p_atm_HOST       The pressure at the ice-ocean or atmosphere-ocean [R L2 T-2 ~> Pa]; may
///                         be unallocated (data == nullptr)
/// @param e_sal_HOST       The bottom geopotential anomaly due to self-attraction and loading
///                         [Z ~> m].
/// @param e_tide_eq_HOST   Bottom geopotential anomaly due to tidal forces from astronomical sources
///                         [Z ~> m].
/// @param e_tide_sal_HOST  Bottom geopotential anomaly due to harmonic self-attraction and loading
///                         specific to tides, in depth units [Z ~> m].
/// @param pbce_HOST        The baroclinic pressure anomaly in each layer due to free surface height
///                         anomalies [L2 T-2 H-1 ~> m s-2]; may be unallocated (data == nullptr)
/// @param eta_HOST         Free surface height [H ~> m]; may be unallocated (data == nullptr)
void turbotmp_pressureforce_mont_bouss_bridge(const Box_C* bxH0_HOST,
                                              [[maybe_unused]] const Box_C* bxQ0_HOST,
                                              const Box_C* bxU0_HOST,
                                              const Box_C* bxV0_HOST,
                                              const Box_C* bxHface_HOST,
                                              const Box_C* bxHbuf_HOST,
                                              const Box_C* bxHisop_HOST,
                                              const RealArray_C* h_HOST,
                                              const PressureForce_tv_C* tv_HOST,
                                              RealArray_C* PFu_HOST,
                                              RealArray_C* PFv_HOST,
                                              const grid_core_C* Gcore_HOST,
                                              const PF_vgrid_consts_CS_C* vgrid_HOST,
                                              const PF_Mont_opts_CS_C* CS_HOST,
                                              RealArray_C* PFu_bc_diag_HOST,
                                              RealArray_C* PFv_bc_diag_HOST,
                                              const RealArray_C* p_atm_HOST,
                                              const RealArray_C* e_sal_HOST,
                                              const RealArray_C* e_tide_eq_HOST,
                                              const RealArray_C* e_tide_sal_HOST,
                                              RealArray_C* pbce_HOST,
                                              RealArray_C* eta_HOST)
{
    /// Reconstruct the iteration Boxes (Fortran 1-based -> AMReX 0-based)
    Box bxH0    = turbotmp::to_box(bxH0_HOST);
    Box bxU0    = turbotmp::to_box(bxU0_HOST);
    Box bxV0    = turbotmp::to_box(bxV0_HOST);
    Box bxHface = turbotmp::to_box(bxHface_HOST);
    Box bxHbuf  = turbotmp::to_box(bxHbuf_HOST);
    Box bxHisop = turbotmp::to_box(bxHisop_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto h_DEV          = turbotmp::make_array4(h_HOST);
    auto PFu_DEV        = turbotmp::make_array4(PFu_HOST);
    auto PFv_DEV        = turbotmp::make_array4(PFv_HOST);
    auto bathyT_DEV     = turbotmp::make_array4(&Gcore_HOST->bathyT);
    auto meanSL_DEV     = turbotmp::make_array4(&Gcore_HOST->meanSL);
    auto IdxCu_DEV      = turbotmp::make_array4(&Gcore_HOST->IdxCu);
    auto IdyCv_DEV      = turbotmp::make_array4(&Gcore_HOST->IdyCv);
    auto Rlay_DEV       = turbotmp::make_array4(&vgrid_HOST->Rlay_a);
    auto g_prime_DEV    = turbotmp::make_array4(&vgrid_HOST->g_prime_a);
    auto e_sal_DEV      = turbotmp::make_array4(e_sal_HOST);
    auto e_tide_eq_DEV  = turbotmp::make_array4(e_tide_eq_HOST);
    auto e_tide_sal_DEV = turbotmp::make_array4(e_tide_sal_HOST);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(h_HOST->data,               h_DEV);
    turbotmp::copy_FortranHost_to_array4(PFu_HOST->data,             PFu_DEV);
    turbotmp::copy_FortranHost_to_array4(PFv_HOST->data,             PFv_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->bathyT.data,    bathyT_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->meanSL.data,    meanSL_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->IdxCu.data,     IdxCu_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->IdyCv.data,     IdyCv_DEV);
    turbotmp::copy_FortranHost_to_array4(vgrid_HOST->Rlay_a.data,    Rlay_DEV);
    turbotmp::copy_FortranHost_to_array4(vgrid_HOST->g_prime_a.data, g_prime_DEV);
    turbotmp::copy_FortranHost_to_array4(e_sal_HOST->data,           e_sal_DEV);
    turbotmp::copy_FortranHost_to_array4(e_tide_eq_HOST->data,       e_tide_eq_DEV);
    turbotmp::copy_FortranHost_to_array4(e_tide_sal_HOST->data,      e_tide_sal_DEV);

    /// The remaining arrays may be unallocated (data == nullptr); only allocate/copy them when
    /// allocated.
    auto T_DEV           = make_optional_array4(&tv_HOST->T);
    auto S_DEV           = make_optional_array4(&tv_HOST->S);
    auto PFu_bc_diag_DEV = make_optional_array4(PFu_bc_diag_HOST);
    auto PFv_bc_diag_DEV = make_optional_array4(PFv_bc_diag_HOST);
    auto p_atm_DEV       = make_optional_array4(p_atm_HOST);
    auto pbce_DEV        = make_optional_array4(pbce_HOST);
    auto eta_DEV         = make_optional_array4(eta_HOST);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::PressureForce_Mont_Bouss(bxH0, bxU0, bxV0, bxHface, bxHbuf, bxHisop,
                                  h_DEV.arr, T_DEV.arr, S_DEV.arr, tv_HOST->P_Ref, tv_HOST->eqn_of_state,
                                  PFu_DEV.arr, PFv_DEV.arr,
                                  bathyT_DEV.arr, meanSL_DEV.arr, IdxCu_DEV.arr, IdyCv_DEV.arr,
                                  vgrid_HOST->g_Earth, vgrid_HOST->Rho0, vgrid_HOST->H_to_Z, vgrid_HOST->Z_to_H,
                                  vgrid_HOST->dZ_subroundoff, vgrid_HOST->nk_rho_varies, Rlay_DEV.arr,
                                  g_prime_DEV.arr, *CS_HOST,
                                  PFu_bc_diag_DEV.arr, PFv_bc_diag_DEV.arr, p_atm_DEV.arr, e_sal_DEV.arr,
                                  e_tide_eq_DEV.arr, e_tide_sal_DEV.arr, pbce_DEV.arr, eta_DEV.arr);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    turbotmp::copy_array4_to_FortranHost(PFu_DEV, PFu_HOST->data);
    turbotmp::copy_array4_to_FortranHost(PFv_DEV, PFv_HOST->data);
    copy_optional_array4_to_FortranHost(PFu_bc_diag_DEV, PFu_bc_diag_HOST);
    copy_optional_array4_to_FortranHost(PFv_bc_diag_DEV, PFv_bc_diag_HOST);
    copy_optional_array4_to_FortranHost(pbce_DEV,        pbce_HOST);
    copy_optional_array4_to_FortranHost(eta_DEV,         eta_HOST);

    /// Free everything we allocated (freeing a never-allocated container is a no-op)
    turbotmp::free_array4(h_DEV);
    turbotmp::free_array4(PFu_DEV);
    turbotmp::free_array4(PFv_DEV);
    turbotmp::free_array4(bathyT_DEV);
    turbotmp::free_array4(meanSL_DEV);
    turbotmp::free_array4(IdxCu_DEV);
    turbotmp::free_array4(IdyCv_DEV);
    turbotmp::free_array4(Rlay_DEV);
    turbotmp::free_array4(g_prime_DEV);
    turbotmp::free_array4(e_sal_DEV);
    turbotmp::free_array4(e_tide_eq_DEV);
    turbotmp::free_array4(e_tide_sal_DEV);
    turbotmp::free_array4(T_DEV);
    turbotmp::free_array4(S_DEV);
    turbotmp::free_array4(PFu_bc_diag_DEV);
    turbotmp::free_array4(PFv_bc_diag_DEV);
    turbotmp::free_array4(p_atm_DEV);
    turbotmp::free_array4(pbce_DEV);
    turbotmp::free_array4(eta_DEV);
}
