// SKILLS: 0.3.3
#pragma once
/// @file turbotmp_mom_set_viscosity_bridge.h
/// @brief extern "C" bridge declarations between the MOM6 Fortran shims in MOM_set_viscosity and
///        the AMReX kernels (temporary turbotmp layer).

#include <stdbool.h>

#include "turbotmp_bridge_c_types.h"
#include "turbotmp_mom_grid_c_types.h"

/// Defined in turbotmp_mom_set_viscosity_bridge.cpp -- field-for-field mirror of the Fortran bind(C) type of
/// the same name.
struct set_visc_tv_C;
/// @brief Alias letting C callers spell the thermodynamic variables without the `struct` keyword.
typedef struct set_visc_tv_C set_visc_tv_C;
/// Defined in turbotmp_mom_set_viscosity_bridge.cpp -- field-for-field mirror of the Fortran bind(C) type of
/// the same name.
struct set_visc_forces_C;
/// @brief Alias letting C callers spell the mechanical forces without the `struct` keyword.
typedef struct set_visc_forces_C set_visc_forces_C;
/// Defined in turbotmp_mom_set_viscosity_bridge.cpp -- field-for-field mirror of the Fortran bind(C) type of
/// the same name.
struct set_visc_visc_C;
/// @brief Alias letting C callers spell the vertical viscosities without the `struct` keyword.
typedef struct set_visc_visc_C set_visc_visc_C;
/// Defined in turbotmp_mom_set_viscosity_bridge.cpp -- field-for-field mirror of the Fortran bind(C) type of
/// the same name.
struct set_visc_consts_CS_C;
/// @brief Alias letting C callers spell the init-time constant arrays without the `struct` keyword.
typedef struct set_visc_consts_CS_C set_visc_consts_CS_C;
/// Defined in mom_set_viscosity.hpp -- field-for-field mirror of the Fortran bind(C) type of
/// the same name.
struct BBL_opts_CS_C;
/// @brief Alias letting C callers spell the bottom boundary layer options without the `struct`
/// keyword.
typedef struct BBL_opts_CS_C BBL_opts_CS_C;
/// The open boundaries control structure (opaque).
struct OceanOBC;
/// @brief Alias letting C callers spell the open boundaries control structure without the `struct`
/// keyword.
typedef struct OceanOBC OceanOBC;
/// Defined in mom_set_viscosity.hpp -- field-for-field mirror of the Fortran bind(C) type of
/// the same name.
struct ML_opts_CS_C;
/// @brief Alias letting C callers spell the mixed layer options without the `struct` keyword.
typedef struct ML_opts_CS_C ML_opts_CS_C;

#ifdef __cplusplus
extern "C" {
#endif

/// @brief Bridge for the MOM6 set_viscous_ML_TR subroutine.
///
/// @param bxH0_HOST      The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0_HOST      The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
/// @param u_HOST         The zonal velocity [L T-1 ~> m s-1].
/// @param v_HOST         The meridional velocity [L T-1 ~> m s-1].
/// @param h_HOST         Layer thicknesses [H ~> m or kg m-2].
/// @param tv_HOST        A structure containing pointers to any available thermodynamic fields. Absent fields have NULL
///                       pointers.
/// @param forces_HOST    A structure with the driving mechanical forces
/// @param U_star_2d_HOST The wind friction velocity in thickness-based units, calculated using the Boussinesq reference
///                       density or the time-evolving surface density in non-Boussinesq mode [H T-1 ~> m s-1 or kg m-2
///                       s-1]
/// @param visc_HOST      A structure containing vertical viscosities and related fields.
/// @param dt             Time increment [T ~> s].
/// @param Gcore_HOST     Persistent copies of the core ocean grid fields
/// @param H_to_RZ        A constant that translates thickness units to the units of mass per unit area [R Z H-1 ~> kg
///                       m-3 or 1].
/// @param H_subroundoff  A thickness that is so small that it can be added to a thickness of Angstrom or larger without
///                       changing it at the bit level [H ~> m or kg m-2].
/// @param Angstrom_H     A one-Angstrom thickness in the model thickness units [H ~> m or kg m-2].
/// @param g_Earth        The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
/// @param H_to_Z         A constant that translates thickness units to the units of depth [Z H-1 ~> 1 or m3 kg-1].
/// @param Rho0           The density used in the Boussinesq approximation or nominal density used to convert depths
///                       into mass units [R ~> kg m-3].
/// @param nk_rho_varies  The number of layers at the top where the density does not track any target density.
/// @param nkml           The number of layers at the top that should be treated as parts of a homogeneous region.
/// @param CS_HOST        The control structure returned by a previous call to set_visc_init.
/// @param consts_HOST    Persistent container copies of the init-time constant arrays
void turbotmp_set_viscous_ml_tr_bridge(const Box_C* bxH0_HOST,
                                       const Box_C* bxQ0_HOST,
                                       const RealArray_C* u_HOST,
                                       const RealArray_C* v_HOST,
                                       const RealArray_C* h_HOST,
                                       const set_visc_tv_C* tv_HOST,
                                       const set_visc_forces_C* forces_HOST,
                                       const RealArray_C* U_star_2d_HOST,
                                       set_visc_visc_C* visc_HOST,
                                       const double dt,
                                       const grid_core_C* Gcore_HOST,
                                       const double H_to_RZ,
                                       const double H_subroundoff,
                                       const double Angstrom_H,
                                       const double g_Earth,
                                       const double H_to_Z,
                                       const double Rho0,
                                       const int nk_rho_varies,
                                       const int nkml,
                                       const ML_opts_CS_C* CS_HOST,
                                       const set_visc_consts_CS_C* consts_HOST);

/// @brief Bridge for the MOM6 set_viscous_BBL_TR subroutine.
///
/// @param bxH0_HOST             The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0_HOST             The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
/// @param u_HOST                The zonal velocity [L T-1 ~> m s-1].
/// @param v_HOST                The meridional velocity [L T-1 ~> m s-1].
/// @param h_HOST                Layer thicknesses [H ~> m or kg m-2].
/// @param dz_HOST               Height change across layers [Z ~> m]
/// @param tv_HOST               A structure containing pointers to any available thermodynamic fields. Absent fields
///                              have NULL pointers.
/// @param visc_HOST             A structure containing vertical viscosities and related fields.
/// @param Gcore_HOST            Persistent copies of the core ocean grid fields
/// @param Rad_Earth_L           The radius of the planet in rescaled units [L ~> m]
/// @param Angstrom_H            A one-Angstrom thickness in the model thickness units [H ~> m or kg m-2].
/// @param Angstrom_Z            A one-Angstrom thickness in the model depth units [Z ~> m].
/// @param H_subroundoff         A thickness that is so small that it can be added to a thickness of Angstrom or larger
///                              without changing it at the bit level [H ~> m or kg m-2].
/// @param dZ_subroundoff        A thickness in height units that is so small that it can be added to a vertical
///                              distance of Angstrom_Z or 1e-17 m without changing it at the bit level [Z ~> m].
/// @param H_to_RZ               A constant that translates thickness units to the units of mass per unit area [R Z H-1
///                              ~> kg m-3 or 1].
/// @param RZ_to_H               A constant that translates mass per unit area units to thickness units [H R-1 Z-1 ~> m3
///                              kg-2 or 1].
/// @param m_to_H                A constant that translates distances in m to the units of thickness [H m-1 ~> 1 or kg
///                              m-3].
/// @param g_Earth               The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
/// @param g_Earth_Z_T2          The gravitational acceleration in alternatively rescaled units [Z T-2 ~> m s-2]
/// @param nk_rho_varies         The number of layers at the top where the density does not track any target density.
/// @param nkml                  The number of layers at the top that should be treated as parts of a homogeneous
///                              region.
/// @param L_to_m                A constant that translates lengths in the units of horizontal lengths to meters [m L-1
///                              ~> 1]
/// @param L_to_Z                Convert lateral lengths to vertical distances [Z L-1 ~> 1]
/// @param Z_to_m                A constant that translates distances in the units of depth to meters [m Z-1 ~> 1]
/// @param CS_HOST               The control structure returned by a previous call to set_visc_init.
/// @param consts_HOST           Persistent container copies of the init-time constant arrays
/// @param bbl_u_HOST            BBL mean U current [L T-1 ~> m s-1]; may be unallocated (data == nullptr)
/// @param bbl_v_HOST            BBL mean V current [L T-1 ~> m s-1]; may be unallocated (data == nullptr)
/// @param debug                 If true, write verbose checksums for debugging purposes.
/// @param OBC                   Open boundaries control structure
/// @param por_face_areaU_HOST   fractional open area of U-faces [nondim]
/// @param por_face_areaV_HOST   fractional open area of V-faces [nondim]
/// @param por_layer_widthU_HOST fractional open width of U-faces [nondim]
/// @param por_layer_widthV_HOST fractional open width of V-faces [nondim]
void turbotmp_set_viscous_bbl_tr_bridge(const Box_C* bxH0_HOST,
                                        const Box_C* bxQ0_HOST,
                                        const RealArray_C* u_HOST,
                                        const RealArray_C* v_HOST,
                                        const RealArray_C* h_HOST,
                                        const RealArray_C* dz_HOST,
                                        const set_visc_tv_C* tv_HOST,
                                        set_visc_visc_C* visc_HOST,
                                        const grid_core_C* Gcore_HOST,
                                        const double Rad_Earth_L,
                                        const double Angstrom_H,
                                        const double Angstrom_Z,
                                        const double H_subroundoff,
                                        const double dZ_subroundoff,
                                        const double H_to_RZ,
                                        const double RZ_to_H,
                                        const double m_to_H,
                                        const double g_Earth,
                                        const double g_Earth_Z_T2,
                                        const int nk_rho_varies,
                                        const int nkml,
                                        const double L_to_m,
                                        const double L_to_Z,
                                        const double Z_to_m,
                                        const BBL_opts_CS_C* CS_HOST,
                                        const set_visc_consts_CS_C* consts_HOST,
                                        RealArray_C* bbl_u_HOST,
                                        RealArray_C* bbl_v_HOST,
                                        const bool debug,
                                        OceanOBC* OBC,
                                        const RealArray_C* por_face_areaU_HOST,
                                        const RealArray_C* por_face_areaV_HOST,
                                        const RealArray_C* por_layer_widthU_HOST,
                                        const RealArray_C* por_layer_widthV_HOST);

#ifdef __cplusplus
}
#endif
