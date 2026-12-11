#pragma once
/**
 * @file turbotmp_mom_sum_output_bridge.h
 * @brief extern "C" bridge declarations between the MOM6 Fortran shims in
 *        src/diagnostics/MOM_sum_output.F90 and the AMReX kernels of the
 *        integrated diagnostics (ocean.stats) (temporary turbotmp layer).
 *
 * Each entry point covers the per-PE part of one stage of MOM6's write_energy.
 * The global reductions (reproducing_sum, max_across_PEs), the depth list and
 * the output stay in Fortran.
 */

#include "turbotmp_bridge_c_types.h"

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief The mass of each layer in each cell (MOM6's tmp1 for mass_lay).
 * @param bxH_HOST      The cells and layers (is:ie, js:je, 1:nz).
 * @param mass_HOST     Output: the layer mass in each cell [R Z L2 ~> kg].
 * @param h_HOST        Layer thicknesses [H ~> m or kg m-2].
 * @param mask2dT_HOST  The h-point land mask [nondim].
 * @param areaT_HOST    The h-cell areas [L2 ~> m2].
 * @param H_to_RZ       GV%H_to_RZ [R Z H-1 ~> kg m-3 or 1].
 */
void turbotmp_sum_output_layer_mass_bridge(const Box_C* bxH_HOST, RealArray_C* mass_HOST,
                                           const RealArray_C* h_HOST,
                                           const RealArray_C* mask2dT_HOST,
                                           const RealArray_C* areaT_HOST, const double H_to_RZ);

/**
 * @brief The available potential energy of each interface in each column, in
 *        the Boussinesq mode (MOM6's PE_pt). K = nz+1 is left as passed in.
 * @param bxH_HOST      The columns (is:ie, js:je); the k range is ignored.
 * @param PE_pt_HOST    In/out: the interface potential energy [R Z L4 T-2 ~> J].
 * @param h_HOST        Layer thicknesses [H ~> m].
 * @param mask2dT_HOST  The h-point land mask [nondim].
 * @param areaT_HOST    The h-cell areas [L2 ~> m2].
 * @param bathyT_HOST   The bottom depth [Z ~> m].
 * @param Z_0APE_HOST   1D, nz+1 entries: the zero-APE interface depths [Z ~> m].
 * @param g_prime_HOST  1D, nz+1 entries: GV%g_prime [L2 Z-1 T-2 ~> m s-2].
 * @param nz            The number of layers.
 * @param Rho0          GV%Rho0 [R ~> kg m-3].
 * @param H_to_Z        GV%H_to_Z [Z H-1 ~> 1].
 * @param Z_ref         G%Z_ref [Z ~> m].
 */
void turbotmp_sum_output_pe_boussinesq_bridge(const Box_C* bxH_HOST, RealArray_C* PE_pt_HOST,
                                              const RealArray_C* h_HOST,
                                              const RealArray_C* mask2dT_HOST,
                                              const RealArray_C* areaT_HOST,
                                              const RealArray_C* bathyT_HOST,
                                              const RealArray_C* Z_0APE_HOST,
                                              const RealArray_C* g_prime_HOST, const int nz,
                                              const double Rho0, const double H_to_Z,
                                              const double Z_ref);

/**
 * @brief The kinetic energy of each layer in each cell (MOM6's tmp1 for KE).
 * @param bxH_HOST      The cells and layers (is:ie, js:je, 1:nz).
 * @param KE_HOST       Output: the layer kinetic energy in each cell [R Z L4 T-2 ~> J].
 * @param h_HOST        Layer thicknesses [H ~> m or kg m-2].
 * @param u_HOST        The zonal velocity [L T-1 ~> m s-1].
 * @param v_HOST        The meridional velocity [L T-1 ~> m s-1].
 * @param mask2dT_HOST  The h-point land mask [nondim].
 * @param areaT_HOST    The h-cell areas [L2 ~> m2].
 * @param H_to_RZ       GV%H_to_RZ [R Z H-1 ~> kg m-3 or 1].
 */
void turbotmp_sum_output_ke_bridge(const Box_C* bxH_HOST, RealArray_C* KE_HOST,
                                   const RealArray_C* h_HOST, const RealArray_C* u_HOST,
                                   const RealArray_C* v_HOST, const RealArray_C* mask2dT_HOST,
                                   const RealArray_C* areaT_HOST, const double H_to_RZ);

/**
 * @brief The largest CFL numbers on this PE (MOM6's max_CFL before max_across_PEs).
 * @param bxU_HOST      The u faces and layers (Isq:Ieq, js:je, 1:nz).
 * @param bxV_HOST      The v faces and layers (is:ie, Jsq:Jeq, 1:nz).
 * @param u_HOST        The zonal velocity [L T-1 ~> m s-1].
 * @param v_HOST        The meridional velocity [L T-1 ~> m s-1].
 * @param IareaT_HOST   1/areaT [L-2 ~> m-2].
 * @param dy_Cu_HOST    The open u-face lengths [L ~> m].
 * @param IdxCu_HOST    1/dxCu [L-1 ~> m-1].
 * @param dx_Cv_HOST    The open v-face lengths [L ~> m].
 * @param IdyCv_HOST    1/dyCv [L-1 ~> m-1].
 * @param dt            The baroclinic time step [T ~> s].
 * @param max_CFL       Output, 2 entries: the transport and linear CFL maxima [nondim].
 */
void turbotmp_sum_output_max_cfl_bridge(const Box_C* bxU_HOST, const Box_C* bxV_HOST,
                                        const RealArray_C* u_HOST, const RealArray_C* v_HOST,
                                        const RealArray_C* IareaT_HOST,
                                        const RealArray_C* dy_Cu_HOST,
                                        const RealArray_C* IdxCu_HOST,
                                        const RealArray_C* dx_Cv_HOST,
                                        const RealArray_C* IdyCv_HOST, const double dt,
                                        double* max_CFL);

#ifdef __cplusplus
}
#endif
