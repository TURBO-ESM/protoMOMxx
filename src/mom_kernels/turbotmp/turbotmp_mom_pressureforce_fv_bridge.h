// SKILLS: 0.3.3
#pragma once
/// @file turbotmp_mom_pressureforce_fv_bridge.h
/// @brief extern "C" bridge declarations between the MOM6 Fortran shims in
///        MOM_PressureForce_FV and the AMReX kernels (temporary turbotmp layer).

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
/// Defined in mom_pressureforce_fv.hpp -- field-for-field mirror of the Fortran bind(C) type of
/// the same name.
struct PF_FV_opts_CS_C;
/// @brief Alias letting C callers spell the finite volume PGF options without the `struct` keyword.
typedef struct PF_FV_opts_CS_C PF_FV_opts_CS_C;
/// Defined in turbotmp_mom_pf_fv_ad.hpp -- field-for-field mirror of the Fortran bind(C) type of
/// the same name.
struct PF_FV_AD_C;
/// @brief Alias letting C callers spell the acceleration diagnostics without the `struct` keyword.
typedef struct PF_FV_AD_C PF_FV_AD_C;
/// The SAL options and reference bottom pressure, mirroring the Fortran bind(C) type of the same
/// name.
struct SAL_scalar_CS_C;
/// @brief Alias letting C callers spell the SAL options without the `struct` keyword.
typedef struct SAL_scalar_CS_C SAL_scalar_CS_C;
/// Defined in turbotmp_mom_tidal_opts.hpp -- field-for-field mirror of the Fortran bind(C) type
/// of the same name.
struct tidal_opts_CS_C;
/// @brief Alias letting C callers spell the tidal options without the `struct` keyword.
typedef struct tidal_opts_CS_C tidal_opts_CS_C;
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

/// @brief Bridge for the MOM6 PressureForce_FV_Bouss subroutine.
///
/// @param bxH0_HOST            The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0_HOST            The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxU0_HOST            The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0_HOST            The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHface_HOST         h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param bxHbuf_HOST          h-points beside the faces in the mixed and buffer layers,
///                             [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
/// @param bxHisop_HOST         h-points beside the faces in the interior layers,
///                             [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
/// @param bxUintf_HOST         u-points at every interface, [Isq:Ieq, js:je, ks:ke+1]
/// @param bxVintf_HOST         v-points at every interface, [is:ie, Jsq:Jeq, ks:ke+1]
/// @param h_HOST               Layer thickness [H ~> m]
/// @param tv_HOST              Thermodynamic variables
/// @param PFu_HOST             Zonal acceleration [L T-2 ~> m s-2]
/// @param PFv_HOST             Meridional acceleration [L T-2 ~> m s-2]
/// @param Domain               The ocean model domain, passed whole to calc_SAL
/// @param Z_ref                A reference value for all geometric height fields, such as bathyT
///                             [Z ~> m].
/// @param symmetric            True if symmetric memory is used with this domain.
/// @param turns                Number of quarter-turn rotations from input to model
/// @param RL2_T2_to_Pa         Convert pressures from R L2 T-2 to Pa [Pa T2 R-1 L-2 ~> 1]
/// @param R_to_kg_m3           A constant that translates the units of density to kilograms per
///                             meter cubed [kg m-3 R-1 ~> 1]
/// @param Z_to_m               A constant that translates distances in the units of depth to meters
///                             [m Z-1 ~> 1]
/// @param Gcore_HOST           Persistent copies of the core ocean grid fields
/// @param vgrid_HOST           The vertical grid constants
/// @param CS_HOST              Finite volume PGF options
/// @param sal_opts_HOST        SAL options and reference bottom pressure
/// @param SAL_CSp              SAL control structure
/// @param have_ALE             True if an ALE control structure is in use
/// @param AD_HOST              Copies of the acceleration diagnostics
/// @param p_atm_HOST           The pressure at the ice-ocean or atmosphere-ocean interface
///                             [R L2 T-2 ~> Pa]; may be unallocated (data == nullptr)
/// @param e_sal_HOST           The bottom geopotential anomaly due to self-attraction and loading
///                             [Z ~> m]; may be unallocated (data == nullptr)
/// @param e_tidal_eq_HOST      The bottom geopotential anomaly due to tidal forces from astronomical
///                             sources [Z ~> m]; may be unallocated (data == nullptr)
/// @param e_tidal_sal_HOST     The bottom geopotential anomaly due to harmonic self-attraction and
///                             loading specific to tides [Z ~> m]; may be unallocated
///                             (data == nullptr)
/// @param e_sal_and_tide_HOST  The summation of self-attraction and loading and tidal forcing
///                             [Z ~> m]; may be unallocated (data == nullptr)
/// @param e_sal_diag_HOST      The bottom geopotential anomaly due to self-attraction and loading
///                             [Z ~> m], copied where it is posted as a diagnostic, before any later
///                             change to it; may be unallocated (data == nullptr)
/// @param MassWt_u_HOST        The fractional mass weighting at a u-point [nondim]; may be
///                             unallocated (data == nullptr)
/// @param MassWt_v_HOST        The fractional mass weighting at a v-point [nondim]; may be
///                             unallocated (data == nullptr)
/// @param p_stanley_HOST       Pressure [R L2 T-2 ~> Pa] estimated with Rho_0; may be unallocated
///                             (data == nullptr)
/// @param rho_pgf_HOST         Density [R ~> kg m-3] from EOS with and without SGS T variance in
///                             Stanley parameterization.
/// @param rho_stanley_pgf_HOST Density [R ~> kg m-3] from EOS with and without SGS T variance in
///                             Stanley parameterization.
/// @param T_t_HOST             Top edge values for linear reconstructions of temperature within
///                             each layer [C ~> degC]; may be unallocated (data == nullptr)
/// @param T_b_HOST             Bottom edge values for linear reconstructions of temperature within
///                             each layer [C ~> degC]; may be unallocated (data == nullptr)
/// @param S_t_HOST             Top edge values for linear reconstructions of salinity within each
///                             layer [S ~> ppt]; may be unallocated (data == nullptr)
/// @param S_b_HOST             Bottom edge values for linear reconstructions of salinity within each
///                             layer [S ~> ppt]; may be unallocated (data == nullptr)
/// @param pbce_HOST            The baroclinic pressure anomaly in each layer due to eta anomalies
///                             [L2 T-2 H-1 ~> m s-2]; may be unallocated (data == nullptr)
/// @param eta_HOST             The sea-surface height used to calculate PFu and PFv [H ~> m], with
///                             any tidal contributions; may be unallocated (data == nullptr)
void turbotmp_pressureforce_fv_bouss_bridge(const Box_C* bxH0_HOST,
                                            const Box_C* bxQ0_HOST,
                                            const Box_C* bxU0_HOST,
                                            const Box_C* bxV0_HOST,
                                            const Box_C* bxHface_HOST,
                                            const Box_C* bxHbuf_HOST,
                                            const Box_C* bxHisop_HOST,
                                            const Box_C* bxUintf_HOST,
                                            const Box_C* bxVintf_HOST,
                                            const RealArray_C* h_HOST,
                                            const PressureForce_tv_C* tv_HOST,
                                            RealArray_C* PFu_HOST,
                                            RealArray_C* PFv_HOST,
                                            MOM_domain_type* Domain,
                                            const double Z_ref,
                                            const bool symmetric,
                                            const int turns,
                                            const double RL2_T2_to_Pa,
                                            const double R_to_kg_m3,
                                            const double Z_to_m,
                                            const grid_core_C* Gcore_HOST,
                                            const PF_vgrid_consts_CS_C* vgrid_HOST,
                                            const PF_FV_opts_CS_C* CS_HOST,
                                            const SAL_scalar_CS_C* sal_opts_HOST,
                                            SAL_CS* SAL_CSp,
                                            const bool have_ALE,
                                            PF_FV_AD_C* AD_HOST,
                                            const RealArray_C* p_atm_HOST,
                                            RealArray_C* e_sal_HOST,
                                            const RealArray_C* e_tidal_eq_HOST,
                                            const RealArray_C* e_tidal_sal_HOST,
                                            RealArray_C* e_sal_and_tide_HOST,
                                            RealArray_C* e_sal_diag_HOST,
                                            RealArray_C* MassWt_u_HOST,
                                            RealArray_C* MassWt_v_HOST,
                                            RealArray_C* p_stanley_HOST,
                                            RealArray_C* rho_pgf_HOST,
                                            RealArray_C* rho_stanley_pgf_HOST,
                                            RealArray_C* T_t_HOST,
                                            RealArray_C* T_b_HOST,
                                            RealArray_C* S_t_HOST,
                                            RealArray_C* S_b_HOST,
                                            RealArray_C* pbce_HOST,
                                            RealArray_C* eta_HOST);

/// @brief Bridge for the MOM6 PressureForce_FV_nonBouss subroutine.
///
/// @param bxH0_HOST            The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]
/// @param bxQ0_HOST            The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz]
/// @param bxU0_HOST            The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz]
/// @param bxV0_HOST            The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz]
/// @param bxHface_HOST         h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param bxHintI_HOST         Interior interfaces, [is:ie, js:je, ks+1:ke]
/// @param bxHbuf_HOST          h-points beside the faces in the mixed and buffer layers,
///                             [Isq:Ieq+1, Jsq:Jeq+1, 1:nkmb]
/// @param bxHisop_HOST         h-points beside the faces in the interior layers,
///                             [Isq:Ieq+1, Jsq:Jeq+1, nkmb+1:nz]
/// @param bxUintf_HOST         u-points at every interface, [Isq:Ieq, js:je, ks:ke+1]
/// @param bxVintf_HOST         v-points at every interface, [is:ie, Jsq:Jeq, ks:ke+1]
/// @param h_HOST               Layer thickness [H ~> kg m-2]
/// @param tv_HOST              Thermodynamic variables
/// @param PFu_HOST             Zonal acceleration [L T-2 ~> m s-2]
/// @param PFv_HOST             Meridional acceleration [L T-2 ~> m s-2]
/// @param Gcore_HOST           Persistent copies of the core ocean grid fields
/// @param Domain               The ocean model domain, passed whole to calc_SAL
/// @param Z_ref                A reference value for all geometric height fields, such as bathyT
///                             [Z ~> m].
/// @param symmetric            True if symmetric memory is used with this domain.
/// @param turns                Number of quarter-turn rotations from input to model
/// @param L_T_to_m_s           Convert lateral velocities from L T-1 to m s-1 [T m L-1 s-1 ~> 1]
/// @param RL2_T2_to_Pa         Convert pressures from R L2 T-2 to Pa [Pa T2 R-1 L-2 ~> 1]
/// @param Z_to_m               A constant that translates distances in the units of depth to meters
///                             [m Z-1 ~> 1]
/// @param vgrid_HOST           The vertical grid constants
/// @param CS_HOST              Finite volume PGF options
/// @param sal_opts_HOST        SAL options and reference bottom pressure
/// @param SAL_CSp              SAL control structure
/// @param tide_opts_HOST       Tidal options and fields
/// @param now                  The relative time compared with the tidal reference [T ~> s]
/// @param have_ALE             True if an ALE control structure is in use
/// @param AD_HOST              Copies of the acceleration diagnostics
/// @param p_atm_HOST           The pressure at the ice-ocean or atmosphere-ocean interface
///                             [R L2 T-2 ~> Pa]; may be unallocated (data == nullptr)
/// @param e_tidal_eq_HOST      The bottom geopotential anomaly due to tidal forces from astronomical
///                             sources [Z ~> m]; may be unallocated (data == nullptr)
/// @param e_tidal_sal_HOST     The bottom geopotential anomaly due to harmonic self-attraction and
///                             loading specific to tides [Z ~> m]; may be unallocated
///                             (data == nullptr)
/// @param e_sal_and_tide_HOST  The summation of self-attraction and loading and tidal forcing, used
///                             for recovering old answers only [Z ~> m]; may be unallocated
///                             (data == nullptr)
/// @param e_sal_diag_HOST      The bottom geopotential anomaly due to self-attraction and loading
///                             [Z ~> m], copied where it is posted as a diagnostic, before any later
///                             change to it; may be unallocated (data == nullptr)
/// @param MassWt_u_HOST        The fractional mass weighting at a u-point [nondim]; may be
///                             unallocated (data == nullptr)
/// @param MassWt_v_HOST        The fractional mass weighting at a v-point [nondim]; may be
///                             unallocated (data == nullptr)
/// @param T_t_HOST             Top edge values for linear reconstructions of temperature within
///                             each layer [C ~> degC]; may be unallocated (data == nullptr)
/// @param T_b_HOST             Bottom edge values for linear reconstructions of temperature within
///                             each layer [C ~> degC]; may be unallocated (data == nullptr)
/// @param S_t_HOST             Top edge values for linear reconstructions of salinity within each
///                             layer [S ~> ppt]; may be unallocated (data == nullptr)
/// @param S_b_HOST             Bottom edge values for linear reconstructions of salinity within each
///                             layer [S ~> ppt]; may be unallocated (data == nullptr)
/// @param pbce_HOST            The baroclinic pressure anomaly in each layer due to eta anomalies
///                             [L2 T-2 H-1 ~> m4 s-2 kg-1]; may be unallocated (data == nullptr)
/// @param eta_HOST             The total column mass used to calculate PFu and PFv [H ~> kg m-2];
///                             may be unallocated (data == nullptr)
void turbotmp_pressureforce_fv_nonbouss_bridge(const Box_C* bxH0_HOST,
                                               const Box_C* bxQ0_HOST,
                                               const Box_C* bxU0_HOST,
                                               const Box_C* bxV0_HOST,
                                               const Box_C* bxHface_HOST,
                                               const Box_C* bxHintI_HOST,
                                               const Box_C* bxHbuf_HOST,
                                               const Box_C* bxHisop_HOST,
                                               const Box_C* bxUintf_HOST,
                                               const Box_C* bxVintf_HOST,
                                               const RealArray_C* h_HOST,
                                               const PressureForce_tv_C* tv_HOST,
                                               RealArray_C* PFu_HOST,
                                               RealArray_C* PFv_HOST,
                                               const grid_core_C* Gcore_HOST,
                                               MOM_domain_type* Domain,
                                               const double Z_ref,
                                               const bool symmetric,
                                               const int turns,
                                               const double L_T_to_m_s,
                                               const double RL2_T2_to_Pa,
                                               const double Z_to_m,
                                               const PF_vgrid_consts_CS_C* vgrid_HOST,
                                               const PF_FV_opts_CS_C* CS_HOST,
                                               const SAL_scalar_CS_C* sal_opts_HOST,
                                               SAL_CS* SAL_CSp,
                                               const tidal_opts_CS_C* tide_opts_HOST,
                                               const double now,
                                               const bool have_ALE,
                                               PF_FV_AD_C* AD_HOST,
                                               const RealArray_C* p_atm_HOST,
                                               RealArray_C* e_tidal_eq_HOST,
                                               RealArray_C* e_tidal_sal_HOST,
                                               RealArray_C* e_sal_and_tide_HOST,
                                               RealArray_C* e_sal_diag_HOST,
                                               RealArray_C* MassWt_u_HOST,
                                               RealArray_C* MassWt_v_HOST,
                                               RealArray_C* T_t_HOST,
                                               RealArray_C* T_b_HOST,
                                               RealArray_C* S_t_HOST,
                                               RealArray_C* S_b_HOST,
                                               RealArray_C* pbce_HOST,
                                               RealArray_C* eta_HOST);

#ifdef __cplusplus
}
#endif
