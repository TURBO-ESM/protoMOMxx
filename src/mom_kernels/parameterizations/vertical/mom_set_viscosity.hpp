// SKILLS: 0.3.3
#pragma once
///
/// @file mom_set_viscosity.hpp
/// @brief Box-level AMReX kernel declarations for the MOM6 set_viscosity module.
///
#include <AMReX_Box.H>
#include <AMReX_Array4.H>

#include "mom_eos_kernel.hpp"
#include "mom_set_viscosity_kernel.hpp"

/// @brief The options and parameters read by the set_viscous_BBL call tree. Field-for-field mirror of
/// the Fortran `bind(C)` type `BBL_opts_CS_C` -- order and types must not change.
struct BBL_opts_CS_C {
    double Hbbl;                    ///< The static bottom boundary layer thickness [H ~> m or kg m-2].
                                    ///< Runtime parameter `HBBL`.
    double dz_bbl;                  ///< The static bottom boundary layer thickness in height units [Z ~> m].
                                    ///< Runtime parameter `HBBL`.
    double cdrag;                   ///< The quadratic drag coefficient [nondim].
                                    ///< Runtime parameter `CDRAG`.
    double c_Smag;                  ///< The Laplacian Smagorinsky coefficient for
                                    ///< calculating the drag in channels [nondim].
    double drag_bg_vel;             ///< An assumed unresolved background velocity for
                                    ///< calculating the bottom drag [L T-1 ~> m s-1].
                                    ///< Runtime parameter `DRAG_BG_VEL`.
                                    ///< Should not be used if BBL_USE_TIDAL_BG is True.
    double BBL_thick_min;           ///< The minimum bottom boundary layer thickness [Z ~> m].
                                    ///< This might be Kv / (cdrag * drag_bg_vel) to give
                                    ///< Kv as the minimum near-bottom viscosity.
    double KV_BBL_min;              ///< The minimum viscosity in the bottom boundary layer
                                    ///< [H Z T-1 ~> m2 s-1 or Pa s]
    bool   bottomdragmap;           ///< If true, apply the spatially varying drag coefficient (cdrag_2d)
                                    ///< instead of the spatially uniform drag coefficient (cdrag).
    bool   body_force_drag;         ///< If true, the bottom stress is imposed as an explicit body force
                                    ///< applied over a fixed distance from the bottom, rather than as an
                                    ///< implicit calculation based on an enhanced near-bottom viscosity.
    bool   BBL_use_EOS;             ///< If true, use the equation of state in determining
                                    ///< the properties of the bottom boundary layer.
    bool   linear_drag;             ///< If true, the drag law is cdrag*`DRAG_BG_VEL`*u.
                                    ///< Runtime parameter `LINEAR_DRAG`.
    bool   Channel_drag;            ///< If true, the drag is exerted directly on each layer
                                    ///< according to what fraction of the bottom they overlie.
    double Chan_drag_max_vol;       ///< The maximum bottom boundary layer volume within which the
                                    ///< channel drag is applied, normalized by the full cell area,
                                    ///< or a negative value to apply no maximum [Z ~> m].
    double channel_break_depth;     ///< When CHANNEL_DRAG is true, the bathymetric depth interpolated
                                    ///< to the vorticity point is a combination of the harmonic mean of the
                                    ///< adjacent velocity point depths below this depth [Z ~> m] and the
                                    ///< arithmetic mean of the adjacent depths above it, to roughly mimic a
                                    ///< continental shelf break profile.  The internal version of this depth
                                    ///< uses the same offset (G%Z_ref) as the bathymetry.
    bool   correct_BBL_bounds;      ///< If true, uses the correct bounds on the BBL thickness and
                                    ///< viscosity so that the bottom layer feels the intended drag.
    bool   RiNo_mix;                ///< If true, use Richardson number dependent mixing.
    double tideampfac2;             ///< A factor to multiply by tideamp to convert to a mean ustar,
                                    ///< accounts for conversion of amplitude to mean magnitude over
                                    ///< a time average much longer than the tidal periods and for
                                    ///< non-commuting conversion of mean tideamp to mean ustar**3 [nondim]
    bool   concave_trigonometric_L; ///< If true, use trigonometric expressions to determine the
                                    ///< fractional open interface lengths for concave topography.
    int    answer_date;             ///< The vintage of the order of arithmetic and expressions in the set
                                    ///< viscosity calculations.  Values below 20190101 recover the answers
                                    ///< from the end of 2018, while higher values use updated and more robust
                                    ///< forms of the same expressions.
    bool   BBL_use_tidal_bg;        ///< If true, use a tidal background amplitude for the bottom velocity
                                    ///< when computing the bottom stress.
};

/// @brief The options and parameters read by the set_viscous_ML call tree. Field-for-field mirror of
/// the Fortran `bind(C)` type `ML_opts_CS_C` -- order and types must not change.
struct ML_opts_CS_C {
    bool   dynamic_viscous_ML; ///< If true, use a bulk Richardson number criterion to
                               ///< determine the mixed layer thickness for viscosity.
    double bulk_Ri_ML;         ///< The bulk mixed layer used to determine the
                               ///< thickness of the viscous mixed layer [nondim]
    double omega;              ///< The Earth's rotation rate [T-1 ~> s-1].
    double ustar_min;          ///< A minimum value of ustar to avoid numerical
                               ///< problems [H T-1 ~> m s-1 or kg m-2 s-1].  If the value is
                               ///< small enough, this should not affect the solution.
    double TKE_decay;          ///< The ratio of the natural Ekman depth to the TKE
                               ///< decay scale [nondim]
    double omega_frac;         ///< When setting the decay scale for turbulence, use this
                               ///< fraction of the absolute rotation rate blended with the local
                               ///< value of f, as sqrt((1-of)*f^2 + of*4*omega^2) [nondim]
};

namespace MOM {
using amrex::Box;
using amrex::Array4;
using amrex::Real;

///
/// @brief The implementation of set_viscous_ML (the root of its call tree): calculates the
///        thickness of the surface boundary layer for applying an elevated viscosity.
///
/// @param bxH0          The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0          The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
/// @param u             The zonal velocity [L T-1 ~> m s-1].
/// @param v             The meridional velocity [L T-1 ~> m s-1].
/// @param h             Layer thicknesses [H ~> m or kg m-2].
/// @param T             Potential temperature [C ~> degC]; may be unallocated
///                      (default-constructed Array4)
/// @param S             Salinity [S ~> ppt]; may be unallocated (default-constructed Array4)
/// @param p_surf        Ocean surface pressure used in equation of state calculations
///                      [R L2 T-2 ~> Pa]; may be unallocated (default-constructed Array4)
/// @param SpV_avg       The layer averaged in situ specific volume [R-1 ~> m3 kg-1]; may be
///                      unallocated (default-constructed Array4)
/// @param EOS           Equation of state structure, with form_of_EOS = 0 when there is no
///                      equation of state
/// @param taux          zonal wind stress [R L Z T-2 ~> Pa]; may be unallocated
///                      (default-constructed Array4)
/// @param tauy          meridional wind stress [R L Z T-2 ~> Pa]; may be unallocated
///                      (default-constructed Array4)
/// @param U_star_2d     The wind friction velocity in thickness-based units, calculated using the
///                      Boussinesq reference density or the time-evolving surface density in
///                      non-Boussinesq mode [H T-1 ~> m s-1 or kg m-2 s-1]
/// @param nkml_visc_u   The number of layers in the viscous surface mixed layer at u-points
///                      [nondim]; may be unallocated (default-constructed Array4)
/// @param nkml_visc_v   The number of layers in the viscous surface mixed layer at v-points
///                      [nondim]; may be unallocated (default-constructed Array4)
/// @param dt            Time increment [T ~> s].
/// @param mask2dCu      Land mask at u-points [nondim]
/// @param mask2dCv      Land mask at v-points [nondim]
/// @param CoriolisBu    The Coriolis parameter at corner points [T-1 ~> s-1]
/// @param H_to_RZ       A constant that translates thickness units to the units of mass per unit
///                      area [R Z H-1 ~> kg m-3 or 1].
/// @param H_subroundoff A thickness that is so small that it can be added to a thickness of
///                      Angstrom or larger without changing it at the bit level [H ~> m or kg m-2].
/// @param Angstrom_H    A one-Angstrom thickness in the model thickness units [H ~> m or kg m-2].
/// @param g_Earth       The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
/// @param H_to_Z        A constant that translates thickness units to the units of depth
///                      [Z H-1 ~> 1 or m3 kg-1].
/// @param Rho0          The density used in the Boussinesq approximation or nominal density used
///                      to convert depths into mass units [R ~> kg m-3].
/// @param nkml          The number of layers at the top that should be treated as parts of a
///                      homogeneous region.
/// @param CS            The options and parameters read by the set_viscous_ML call tree
/// @param Rlay          The target coordinate value (potential density) in each layer
///                      [R ~> kg m-3]; may be unallocated (default-constructed Array4)
///
void set_viscous_ML_TR(const Box& bxH0,
                       const Box& bxQ0,
                       Array4<const Real> const& u,
                       Array4<const Real> const& v,
                       Array4<const Real> const& h,
                       Array4<const Real> const& T,
                       Array4<const Real> const& S,
                       Array4<const Real> const& p_surf,
                       Array4<const Real> const& SpV_avg,
                       const EOS_C& EOS,
                       Array4<const Real> const& taux,
                       Array4<const Real> const& tauy,
                       Array4<const Real> const& U_star_2d,
                       Array4<Real>       const& nkml_visc_u,
                       Array4<Real>       const& nkml_visc_v,
                       const Real dt,
                       Array4<const Real> const& mask2dCu,
                       Array4<const Real> const& mask2dCv,
                       Array4<const Real> const& CoriolisBu,
                       const Real H_to_RZ,
                       const Real H_subroundoff,
                       const Real Angstrom_H,
                       const Real g_Earth,
                       const Real H_to_Z,
                       const Real Rho0,
                       const int nkml,
                       const ML_opts_CS_C& CS,
                       Array4<const Real> const& Rlay);

///
/// @brief The implementation of set_viscous_BBL (the root of its call tree): calculates the
///        thickness of the bottom boundary layer and the viscosity within it.
///
/// @param bxH0             The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0             The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
/// @param u                The zonal velocity [L T-1 ~> m s-1].
/// @param v                The meridional velocity [L T-1 ~> m s-1].
/// @param h                Layer thicknesses [H ~> m or kg m-2].
/// @param dz               Height change across layers [Z ~> m]
/// @param T                Potential temperature [C ~> degC]; may be unallocated
///                         (default-constructed Array4)
/// @param S                Salinity [S ~> ppt]; may be unallocated (default-constructed Array4)
/// @param p_surf           Ocean surface pressure used in equation of state calculations
///                         [R L2 T-2 ~> Pa]; may be unallocated (default-constructed Array4)
/// @param SpV_avg          The layer averaged in situ specific volume [R-1 ~> m3 kg-1]; may be
///                         unallocated (default-constructed Array4)
/// @param P_Ref            The coordinate-density reference pressure [R L2 T-2 ~> Pa].
/// @param EOS              Equation of state structure, with form_of_EOS = 0 when there is no
///                         equation of state
/// @param Ray_u            The Rayleigh drag velocity to be applied to each layer at u-points
///                         [H T-1 ~> m s-1 or Pa s m-1]; may be unallocated (default-constructed Array4)
/// @param Ray_v            The Rayleigh drag velocity to be applied to each layer at v-points
///                         [H T-1 ~> m s-1 or Pa s m-1]; may be unallocated (default-constructed Array4)
/// @param bbl_thick_u      The bottom boundary layer thickness at the u-points [Z ~> m].
/// @param bbl_thick_v      The bottom boundary layer thickness at the v-points [Z ~> m].
/// @param kv_bbl_u         The bottom boundary layer viscosity at the u-points
///                         [H Z T-1 ~> m2 s-1 or Pa s]; may be unallocated (default-constructed Array4)
/// @param kv_bbl_v         The bottom boundary layer viscosity at the v-points
///                         [H Z T-1 ~> m2 s-1 or Pa s]; may be unallocated (default-constructed Array4)
/// @param CoriolisBu       The Coriolis parameter at corner points [T-1 ~> s-1]
/// @param bathyT           Ocean bottom depth at tracer points [Z ~> m]
/// @param mask2dCu         Land mask at u-points [nondim]
/// @param mask2dCv         Land mask at v-points [nondim]
/// @param mask2dT          Land mask at tracer points [nondim]
/// @param dx_Cv            The unblocked lengths of the v-faces [L ~> m]
/// @param dy_Cu            The unblocked lengths of the u-faces [L ~> m]
/// @param Rad_Earth_L      The radius of the planet in rescaled units [L ~> m]
/// @param Angstrom_H       A one-Angstrom thickness in the model thickness units [H ~> m or kg m-2].
/// @param Angstrom_Z       A one-Angstrom thickness in the model depth units [Z ~> m].
/// @param H_subroundoff    A thickness that is so small that it can be added to a thickness of
///                         Angstrom or larger without changing it at the bit level [H ~> m or kg m-2].
/// @param dZ_subroundoff   A thickness in height units that is so small that it can be added to a
///                         vertical distance of Angstrom_Z or 1e-17 m without changing it at the bit
///                         level [Z ~> m].
/// @param H_to_RZ          A constant that translates thickness units to the units of mass per unit
///                         area [R Z H-1 ~> kg m-3 or 1].
/// @param RZ_to_H          A constant that translates mass per unit area units to thickness units
///                         [H R-1 Z-1 ~> m3 kg-2 or 1].
/// @param m_to_H           A constant that translates distances in m to the units of thickness
///                         [H m-1 ~> 1 or kg m-3].
/// @param g_Earth          The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
/// @param g_Earth_Z_T2     The gravitational acceleration in alternatively rescaled units
///                         [Z T-2 ~> m s-2]
/// @param nk_rho_varies    The number of layers at the top where the density does not track any
///                         target density.
/// @param nkml             The number of layers at the top that should be treated as parts of a
///                         homogeneous region.
/// @param L_to_m           A constant that translates lengths in the units of horizontal lengths to
///                         meters [m L-1 ~> 1]
/// @param L_to_Z           Convert lateral lengths to vertical distances [Z L-1 ~> 1]
/// @param Z_to_m           A constant that translates distances in the units of depth to meters
///                         [m Z-1 ~> 1]
/// @param CS               The options and parameters read by the set_viscous_BBL call tree
/// @param cdrag_u          The spatially varying quadratic drag coefficient at u-points [nondim];
///                         may be unallocated (default-constructed Array4)
/// @param cdrag_v          The spatially varying quadratic drag coefficient at v-points [nondim];
///                         may be unallocated (default-constructed Array4)
/// @param tideamp          RMS tidal amplitude at h points [Z T-1 ~> m s-1]; may be unallocated
///                         (default-constructed Array4)
/// @param Rlay             The target coordinate value (potential density) in each layer
///                         [R ~> kg m-3]; may be unallocated (default-constructed Array4)
/// @param bbl_u            BBL mean U current [L T-1 ~> m s-1]; may be unallocated
///                         (default-constructed Array4)
/// @param bbl_v            BBL mean V current [L T-1 ~> m s-1]; may be unallocated
///                         (default-constructed Array4)
/// @param debug            If true, write verbose checksums for debugging purposes.
/// @param OBC              Open boundaries control structure
/// @param por_face_areaU   fractional open area of U-faces [nondim]
/// @param por_face_areaV   fractional open area of V-faces [nondim]
/// @param por_layer_widthU fractional open width of U-faces [nondim]
/// @param por_layer_widthV fractional open width of V-faces [nondim]
///
void set_viscous_BBL_TR(const Box& bxH0,
                        const Box& bxQ0,
                        Array4<const Real> const& u,
                        Array4<const Real> const& v,
                        Array4<const Real> const& h,
                        Array4<const Real> const& dz,
                        Array4<const Real> const& T,
                        Array4<const Real> const& S,
                        Array4<const Real> const& p_surf,
                        Array4<const Real> const& SpV_avg,
                        const Real P_Ref,
                        const EOS_C& EOS,
                        Array4<Real>       const& Ray_u,
                        Array4<Real>       const& Ray_v,
                        Array4<Real>       const& bbl_thick_u,
                        Array4<Real>       const& bbl_thick_v,
                        Array4<Real>       const& kv_bbl_u,
                        Array4<Real>       const& kv_bbl_v,
                        Array4<const Real> const& CoriolisBu,
                        Array4<const Real> const& bathyT,
                        Array4<const Real> const& mask2dCu,
                        Array4<const Real> const& mask2dCv,
                        Array4<const Real> const& mask2dT,
                        Array4<const Real> const& dx_Cv,
                        Array4<const Real> const& dy_Cu,
                        const Real Rad_Earth_L,
                        const Real Angstrom_H,
                        const Real Angstrom_Z,
                        const Real H_subroundoff,
                        const Real dZ_subroundoff,
                        const Real H_to_RZ,
                        const Real RZ_to_H,
                        const Real m_to_H,
                        const Real g_Earth,
                        const Real g_Earth_Z_T2,
                        const int nk_rho_varies,
                        const int nkml,
                        const Real L_to_m,
                        const Real L_to_Z,
                        const Real Z_to_m,
                        const BBL_opts_CS_C& CS,
                        Array4<const Real> const& cdrag_u,
                        Array4<const Real> const& cdrag_v,
                        Array4<const Real> const& tideamp,
                        Array4<const Real> const& Rlay,
                        Array4<Real>       const& bbl_u,
                        Array4<Real>       const& bbl_v,
                        const bool debug,
                        OceanOBC* OBC,
                        Array4<const Real> const& por_face_areaU,
                        Array4<const Real> const& por_face_areaV,
                        Array4<const Real> const& por_layer_widthU,
                        Array4<const Real> const& por_layer_widthV);

} // namespace MOM
