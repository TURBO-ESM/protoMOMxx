// SKILLS: 0.3.3
#pragma once
/// @file turbotmp_mom_pressureforce_mont_bridge.h
/// @brief extern "C" bridge declarations between the MOM6 Fortran shims in
///        MOM_PressureForce_Mont and the AMReX kernels (temporary turbotmp layer).

#include <stdbool.h>

#include "turbotmp_bridge_c_types.h"
#include "turbotmp_mom_grid_c_types.h"

/// Defined in turbotmp_mom_pressureforce_tv.hpp -- field-for-field mirror of the Fortran
/// bind(C) type of the same name.
struct PressureForce_tv_C;
/// @brief Alias letting C callers spell the thermodynamic variables without the `struct` keyword.
typedef struct PressureForce_tv_C PressureForce_tv_C;
/// Defined in turbotmp_mom_pressureforce_tv.hpp -- field-for-field mirror of the Fortran
/// bind(C) type of the same name.
struct PF_vgrid_consts_CS_C;
/// @brief Alias letting C callers spell the vertical grid constants without the `struct` keyword.
typedef struct PF_vgrid_consts_CS_C PF_vgrid_consts_CS_C;
/// Defined in mom_pressureforce_mont.hpp -- field-for-field mirror of the Fortran bind(C) type of
/// the same name.
struct PF_Mont_opts_CS_C;
/// @brief Alias letting C callers spell the Montgomery potential PGF options without the `struct`
/// keyword.
typedef struct PF_Mont_opts_CS_C PF_Mont_opts_CS_C;
/// The SAL options and reference bottom pressure, mirroring the Fortran bind(C) type of the same
/// name.
struct SAL_scalar_CS_C;
/// @brief Alias letting C callers spell the SAL options without the `struct` keyword.
typedef struct SAL_scalar_CS_C SAL_scalar_CS_C;
/// The ocean model domain (opaque).
struct MOM_domain_type;
/// @brief Alias letting C callers spell the ocean model domain without the `struct` keyword.
typedef struct MOM_domain_type MOM_domain_type;
/// The SAL control structure (opaque).
struct SAL_CS;
/// @brief Alias letting C callers spell the SAL control structure without the `struct` keyword.
typedef struct SAL_CS SAL_CS;

#ifdef __cplusplus
extern "C" {
#endif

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
                                    const Box_C* bxQ0_HOST,
                                    const Box_C* bxHface_HOST,
                                    const RealArray_C* e_HOST,
                                    const PressureForce_tv_C* tv_HOST,
                                    const grid_core_C* Gcore_HOST,
                                    const PF_vgrid_consts_CS_C* vgrid_HOST,
                                    const double Rho0,
                                    const double GFS_scale,
                                    RealArray_C* pbce_HOST,
                                    const RealArray_C* rho_star_HOST,
                                    const int nkblock);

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
                                       const Box_C* bxQ0_HOST,
                                       const Box_C* bxHface_HOST,
                                       const Box_C* bxHintI_HOST,
                                       const RealArray_C* p_HOST,
                                       const PressureForce_tv_C* tv_HOST,
                                       const PF_vgrid_consts_CS_C* vgrid_HOST,
                                       const double GFS_scale,
                                       RealArray_C* pbce_HOST,
                                       const RealArray_C* alpha_star_HOST);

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
                                                 const Box_C* bxHintI_HOST,
                                                 const Box_C* bxHbuf_HOST,
                                                 const Box_C* bxHisop_HOST,
                                                 const Box_C* bxHhalo_HOST,
                                                 const RealArray_C* h_HOST,
                                                 const PressureForce_tv_C* tv_HOST,
                                                 RealArray_C* PFu_HOST,
                                                 RealArray_C* PFv_HOST,
                                                 const grid_core_C* Gcore_HOST,
                                                 const PF_vgrid_consts_CS_C* vgrid_HOST,
                                                 MOM_domain_type* Domain,
                                                 const double Z_to_m,
                                                 const PF_Mont_opts_CS_C* CS_HOST,
                                                 const SAL_scalar_CS_C* sal_opts_HOST,
                                                 SAL_CS* SAL_CSp,
                                                 RealArray_C* PFu_bc_diag_HOST,
                                                 RealArray_C* PFv_bc_diag_HOST,
                                                 const RealArray_C* p_atm_HOST,
                                                 RealArray_C* e_sal_HOST,
                                                 const RealArray_C* e_tide_eq_HOST,
                                                 const RealArray_C* e_tide_sal_HOST,
                                                 RealArray_C* pbce_HOST,
                                                 RealArray_C* eta_HOST);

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
                                              const Box_C* bxQ0_HOST,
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
                                              RealArray_C* eta_HOST);

#ifdef __cplusplus
}
#endif
