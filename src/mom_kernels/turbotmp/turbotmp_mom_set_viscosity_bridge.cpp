// SKILLS: 0.3.3
/// @file turbotmp_mom_set_viscosity_bridge.cpp
/// @brief Marshalling bridges between the MOM6 Fortran shims in MOM_set_viscosity (mode = AMREX)
///        and the AMReX kernels in mom_set_viscosity.cpp.

#include <AMReX_Arena.H>
#include <AMReX_Gpu.H>

#include "mom_eos_kernel.hpp"
#include "mom_set_viscosity.hpp"
#include "turbotmp_helper.hpp"
#include "turbotmp_mom_optional_array4.hpp"
#include "turbotmp_mom_set_viscosity_bridge.h"

using namespace amrex;

/// @brief A container-based shadow of the thermo_var_ptrs fields used within the set_viscous_BBL and
/// set_viscous_ML call trees. Field-for-field mirror of the Fortran `bind(C)` type `set_visc_tv_C` --
/// order and types must not change.
struct set_visc_tv_C {
    struct RealArray_C T;       ///< Potential temperature [C ~> degC].
    struct RealArray_C S;       ///< Salinity [PSU] or [gSalt/kg], generically [S ~> ppt].
    struct RealArray_C p_surf;  ///< Ocean surface pressure used in equation of state
                                ///< calculations [R L2 T-2 ~> Pa]
    struct RealArray_C SpV_avg; ///< The layer averaged in situ specific volume [R-1 ~> m3 kg-1].
    double             P_Ref;   ///< The coordinate-density reference pressure [R L2 T-2 ~> Pa].
                                ///< This is the pressure used to calculate Rml from
                                ///< T and S when eqn_of_state is associated.
    EOS_C eqn_of_state;         ///< Type that indicates the equation of state to use, with
                                ///< form_of_EOS = 0 when there is no equation of state.
};

/// @brief A container-based shadow of the mech_forcing fields used within the set_viscous_ML call
/// tree. Field-for-field mirror of the Fortran `bind(C)` type `set_visc_forces_C` -- order and types
/// must not change.
struct set_visc_forces_C {
    struct RealArray_C taux; ///< zonal wind stress [R L Z T-2 ~> Pa]
    struct RealArray_C tauy; ///< meridional wind stress [R L Z T-2 ~> Pa]
};

/// @brief A container-based shadow of the vertvisc_type fields written within the set_viscous_BBL
/// and set_viscous_ML call trees. Field-for-field mirror of the Fortran `bind(C)` type
/// `set_visc_visc_C` -- order and types must not change.
struct set_visc_visc_C {
    struct RealArray_C bbl_thick_u; ///< The bottom boundary layer thickness at the u-points [Z ~> m].
    struct RealArray_C bbl_thick_v; ///< The bottom boundary layer thickness at the v-points [Z ~> m].
    struct RealArray_C kv_bbl_u;    ///< The bottom boundary layer viscosity at the u-points
                                    ///< [H Z T-1 ~> m2 s-1 or Pa s]
    struct RealArray_C kv_bbl_v;    ///< The bottom boundary layer viscosity at the v-points
                                    ///< [H Z T-1 ~> m2 s-1 or Pa s]
    struct RealArray_C nkml_visc_u; ///< The number of layers in the viscous surface mixed layer at
                                    ///< u-points [nondim]. This is not an integer because there may be
                                    ///< fractional layers, and it is stored in terms of layers, not
                                    ///< depth, to facilitate the movement of the viscous boundary layer
                                    ///< with the flow.
    struct RealArray_C nkml_visc_v; ///< The number of layers in the viscous surface mixed layer at
                                    ///< v-points [nondim].
    struct RealArray_C Ray_u;       ///< The Rayleigh drag velocity to be applied to each layer at
                                    ///< u-points [H T-1 ~> m s-1 or Pa s m-1].
    struct RealArray_C Ray_v;       ///< The Rayleigh drag velocity to be applied to each layer at
                                    ///< v-points [H T-1 ~> m s-1 or Pa s m-1].
};

/// @brief Persistent container copies of the init-time constant arrays read by the set_viscous_BBL
/// and set_viscous_ML call trees. Field-for-field mirror of the Fortran `bind(C)` type
/// `set_visc_consts_CS_C` -- order and types must not change.
struct set_visc_consts_CS_C {
    struct RealArray_C cdrag_u; ///< The spatially varying quadratic drag coefficient [nondim]
    struct RealArray_C cdrag_v; ///< The spatially varying quadratic drag coefficient [nondim]
    struct RealArray_C tideamp; ///< RMS tidal amplitude at h points [Z T-1 ~> m s-1]
    struct RealArray_C Rlay;    ///< The target coordinate value (potential density) in each layer
                                ///< [R ~> kg m-3].
};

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
                                       [[maybe_unused]] const int nk_rho_varies,
                                       const int nkml,
                                       const ML_opts_CS_C* CS_HOST,
                                       const set_visc_consts_CS_C* consts_HOST)
{
    /// Reconstruct the iteration Boxes (Fortran 1-based -> AMReX 0-based)
    Box bxH0 = turbotmp::to_box(bxH0_HOST);
    Box bxQ0 = turbotmp::to_box(bxQ0_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto u_DEV          = turbotmp::make_array4(u_HOST);
    auto v_DEV          = turbotmp::make_array4(v_HOST);
    auto h_DEV          = turbotmp::make_array4(h_HOST);
    auto U_star_2d_DEV  = turbotmp::make_array4(U_star_2d_HOST);
    auto mask2dCu_DEV   = turbotmp::make_array4(&Gcore_HOST->mask2dCu);
    auto mask2dCv_DEV   = turbotmp::make_array4(&Gcore_HOST->mask2dCv);
    auto CoriolisBu_DEV = turbotmp::make_array4(&Gcore_HOST->CoriolisBu);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(u_HOST->data,              u_DEV);
    turbotmp::copy_FortranHost_to_array4(v_HOST->data,              v_DEV);
    turbotmp::copy_FortranHost_to_array4(h_HOST->data,              h_DEV);
    turbotmp::copy_FortranHost_to_array4(U_star_2d_HOST->data,      U_star_2d_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->mask2dCu.data,   mask2dCu_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->mask2dCv.data,   mask2dCv_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->CoriolisBu.data, CoriolisBu_DEV);

    /// The remaining arrays may be unallocated (data == nullptr); only allocate/copy them when
    /// allocated.
    auto T_DEV           = make_optional_array4(&tv_HOST->T);
    auto S_DEV           = make_optional_array4(&tv_HOST->S);
    auto p_surf_DEV      = make_optional_array4(&tv_HOST->p_surf);
    auto SpV_avg_DEV     = make_optional_array4(&tv_HOST->SpV_avg);
    auto taux_DEV        = make_optional_array4(&forces_HOST->taux);
    auto tauy_DEV        = make_optional_array4(&forces_HOST->tauy);
    auto nkml_visc_u_DEV = make_optional_array4(&visc_HOST->nkml_visc_u);
    auto nkml_visc_v_DEV = make_optional_array4(&visc_HOST->nkml_visc_v);
    auto Rlay_DEV        = make_optional_array4(&consts_HOST->Rlay);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::set_viscous_ML_TR(bxH0, bxQ0, u_DEV.arr, v_DEV.arr, h_DEV.arr, T_DEV.arr, S_DEV.arr, p_surf_DEV.arr,
                           SpV_avg_DEV.arr, tv_HOST->eqn_of_state, taux_DEV.arr, tauy_DEV.arr, U_star_2d_DEV.arr,
                           nkml_visc_u_DEV.arr, nkml_visc_v_DEV.arr, dt, mask2dCu_DEV.arr, mask2dCv_DEV.arr,
                           CoriolisBu_DEV.arr, H_to_RZ, H_subroundoff, Angstrom_H, g_Earth, H_to_Z, Rho0, nkml,
                           *CS_HOST, Rlay_DEV.arr);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    copy_optional_array4_to_FortranHost(nkml_visc_u_DEV, &visc_HOST->nkml_visc_u);
    copy_optional_array4_to_FortranHost(nkml_visc_v_DEV, &visc_HOST->nkml_visc_v);

    /// Free everything we allocated (freeing a never-allocated container is a no-op)
    turbotmp::free_array4(u_DEV);
    turbotmp::free_array4(v_DEV);
    turbotmp::free_array4(h_DEV);
    turbotmp::free_array4(U_star_2d_DEV);
    turbotmp::free_array4(mask2dCu_DEV);
    turbotmp::free_array4(mask2dCv_DEV);
    turbotmp::free_array4(CoriolisBu_DEV);
    turbotmp::free_array4(T_DEV);
    turbotmp::free_array4(S_DEV);
    turbotmp::free_array4(p_surf_DEV);
    turbotmp::free_array4(SpV_avg_DEV);
    turbotmp::free_array4(taux_DEV);
    turbotmp::free_array4(tauy_DEV);
    turbotmp::free_array4(nkml_visc_u_DEV);
    turbotmp::free_array4(nkml_visc_v_DEV);
    turbotmp::free_array4(Rlay_DEV);
}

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
                                        const RealArray_C* por_layer_widthV_HOST)
{
    /// Reconstruct the iteration Boxes (Fortran 1-based -> AMReX 0-based)
    Box bxH0 = turbotmp::to_box(bxH0_HOST);
    Box bxQ0 = turbotmp::to_box(bxQ0_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto u_DEV                = turbotmp::make_array4(u_HOST);
    auto v_DEV                = turbotmp::make_array4(v_HOST);
    auto h_DEV                = turbotmp::make_array4(h_HOST);
    auto dz_DEV               = turbotmp::make_array4(dz_HOST);
    auto CoriolisBu_DEV       = turbotmp::make_array4(&Gcore_HOST->CoriolisBu);
    auto bathyT_DEV           = turbotmp::make_array4(&Gcore_HOST->bathyT);
    auto mask2dCu_DEV         = turbotmp::make_array4(&Gcore_HOST->mask2dCu);
    auto mask2dCv_DEV         = turbotmp::make_array4(&Gcore_HOST->mask2dCv);
    auto mask2dT_DEV          = turbotmp::make_array4(&Gcore_HOST->mask2dT);
    auto dx_Cv_DEV            = turbotmp::make_array4(&Gcore_HOST->dx_Cv);
    auto dy_Cu_DEV            = turbotmp::make_array4(&Gcore_HOST->dy_Cu);
    auto por_face_areaU_DEV   = turbotmp::make_array4(por_face_areaU_HOST);
    auto por_face_areaV_DEV   = turbotmp::make_array4(por_face_areaV_HOST);
    auto por_layer_widthU_DEV = turbotmp::make_array4(por_layer_widthU_HOST);
    auto por_layer_widthV_DEV = turbotmp::make_array4(por_layer_widthV_HOST);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(u_HOST->data,                u_DEV);
    turbotmp::copy_FortranHost_to_array4(v_HOST->data,                v_DEV);
    turbotmp::copy_FortranHost_to_array4(h_HOST->data,                h_DEV);
    turbotmp::copy_FortranHost_to_array4(dz_HOST->data,               dz_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->CoriolisBu.data, CoriolisBu_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->bathyT.data,     bathyT_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->mask2dCu.data,   mask2dCu_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->mask2dCv.data,   mask2dCv_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->mask2dT.data,    mask2dT_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->dx_Cv.data,      dx_Cv_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->dy_Cu.data,      dy_Cu_DEV);
    turbotmp::copy_FortranHost_to_array4(por_face_areaU_HOST->data,   por_face_areaU_DEV);
    turbotmp::copy_FortranHost_to_array4(por_face_areaV_HOST->data,   por_face_areaV_DEV);
    turbotmp::copy_FortranHost_to_array4(por_layer_widthU_HOST->data, por_layer_widthU_DEV);
    turbotmp::copy_FortranHost_to_array4(por_layer_widthV_HOST->data, por_layer_widthV_DEV);

    /// The remaining arrays may be unallocated (data == nullptr); only allocate/copy them when
    /// allocated.
    auto T_DEV           = make_optional_array4(&tv_HOST->T);
    auto S_DEV           = make_optional_array4(&tv_HOST->S);
    auto p_surf_DEV      = make_optional_array4(&tv_HOST->p_surf);
    auto SpV_avg_DEV     = make_optional_array4(&tv_HOST->SpV_avg);
    auto Ray_u_DEV       = make_optional_array4(&visc_HOST->Ray_u);
    auto Ray_v_DEV       = make_optional_array4(&visc_HOST->Ray_v);
    auto bbl_thick_u_DEV = make_optional_array4(&visc_HOST->bbl_thick_u);
    auto bbl_thick_v_DEV = make_optional_array4(&visc_HOST->bbl_thick_v);
    auto kv_bbl_u_DEV    = make_optional_array4(&visc_HOST->kv_bbl_u);
    auto kv_bbl_v_DEV    = make_optional_array4(&visc_HOST->kv_bbl_v);
    auto cdrag_u_DEV     = make_optional_array4(&consts_HOST->cdrag_u);
    auto cdrag_v_DEV     = make_optional_array4(&consts_HOST->cdrag_v);
    auto tideamp_DEV     = make_optional_array4(&consts_HOST->tideamp);
    auto Rlay_DEV        = make_optional_array4(&consts_HOST->Rlay);
    auto bbl_u_DEV       = make_optional_array4(bbl_u_HOST);
    auto bbl_v_DEV       = make_optional_array4(bbl_v_HOST);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::set_viscous_BBL_TR(bxH0, bxQ0, u_DEV.arr, v_DEV.arr, h_DEV.arr, dz_DEV.arr, T_DEV.arr, S_DEV.arr,
                            p_surf_DEV.arr, SpV_avg_DEV.arr, tv_HOST->P_Ref, tv_HOST->eqn_of_state,
                            Ray_u_DEV.arr, Ray_v_DEV.arr, bbl_thick_u_DEV.arr, bbl_thick_v_DEV.arr,
                            kv_bbl_u_DEV.arr, kv_bbl_v_DEV.arr, CoriolisBu_DEV.arr, bathyT_DEV.arr,
                            mask2dCu_DEV.arr, mask2dCv_DEV.arr, mask2dT_DEV.arr, dx_Cv_DEV.arr, dy_Cu_DEV.arr,
                            Rad_Earth_L, Angstrom_H, Angstrom_Z, H_subroundoff, dZ_subroundoff, H_to_RZ, RZ_to_H,
                            m_to_H, g_Earth, g_Earth_Z_T2, nk_rho_varies, nkml, L_to_m, L_to_Z, Z_to_m, *CS_HOST,
                            cdrag_u_DEV.arr, cdrag_v_DEV.arr, tideamp_DEV.arr, Rlay_DEV.arr, bbl_u_DEV.arr,
                            bbl_v_DEV.arr, debug, OBC, por_face_areaU_DEV.arr, por_face_areaV_DEV.arr,
                            por_layer_widthU_DEV.arr, por_layer_widthV_DEV.arr);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    copy_optional_array4_to_FortranHost(Ray_u_DEV,       &visc_HOST->Ray_u);
    copy_optional_array4_to_FortranHost(Ray_v_DEV,       &visc_HOST->Ray_v);
    copy_optional_array4_to_FortranHost(bbl_thick_u_DEV, &visc_HOST->bbl_thick_u);
    copy_optional_array4_to_FortranHost(bbl_thick_v_DEV, &visc_HOST->bbl_thick_v);
    copy_optional_array4_to_FortranHost(kv_bbl_u_DEV,    &visc_HOST->kv_bbl_u);
    copy_optional_array4_to_FortranHost(kv_bbl_v_DEV,    &visc_HOST->kv_bbl_v);
    copy_optional_array4_to_FortranHost(bbl_u_DEV,       bbl_u_HOST);
    copy_optional_array4_to_FortranHost(bbl_v_DEV,       bbl_v_HOST);

    /// Free everything we allocated (freeing a never-allocated container is a no-op)
    turbotmp::free_array4(u_DEV);
    turbotmp::free_array4(v_DEV);
    turbotmp::free_array4(h_DEV);
    turbotmp::free_array4(dz_DEV);
    turbotmp::free_array4(CoriolisBu_DEV);
    turbotmp::free_array4(bathyT_DEV);
    turbotmp::free_array4(mask2dCu_DEV);
    turbotmp::free_array4(mask2dCv_DEV);
    turbotmp::free_array4(mask2dT_DEV);
    turbotmp::free_array4(dx_Cv_DEV);
    turbotmp::free_array4(dy_Cu_DEV);
    turbotmp::free_array4(por_face_areaU_DEV);
    turbotmp::free_array4(por_face_areaV_DEV);
    turbotmp::free_array4(por_layer_widthU_DEV);
    turbotmp::free_array4(por_layer_widthV_DEV);
    turbotmp::free_array4(T_DEV);
    turbotmp::free_array4(S_DEV);
    turbotmp::free_array4(p_surf_DEV);
    turbotmp::free_array4(SpV_avg_DEV);
    turbotmp::free_array4(Ray_u_DEV);
    turbotmp::free_array4(Ray_v_DEV);
    turbotmp::free_array4(bbl_thick_u_DEV);
    turbotmp::free_array4(bbl_thick_v_DEV);
    turbotmp::free_array4(kv_bbl_u_DEV);
    turbotmp::free_array4(kv_bbl_v_DEV);
    turbotmp::free_array4(cdrag_u_DEV);
    turbotmp::free_array4(cdrag_v_DEV);
    turbotmp::free_array4(tideamp_DEV);
    turbotmp::free_array4(Rlay_DEV);
    turbotmp::free_array4(bbl_u_DEV);
    turbotmp::free_array4(bbl_v_DEV);
}
