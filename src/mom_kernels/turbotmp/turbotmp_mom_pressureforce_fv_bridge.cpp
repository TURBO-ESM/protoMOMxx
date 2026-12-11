// SKILLS: 0.3.3
/// @file turbotmp_mom_pressureforce_fv_bridge.cpp
/// @brief Marshalling bridges between the MOM6 Fortran shims in MOM_PressureForce_FV
///        (mode = AMREX) and the AMReX kernels in mom_pressureforce_fv.cpp.

#include <AMReX_Arena.H>
#include <AMReX_Gpu.H>

#include "mom_pressureforce_fv.hpp"
#include "turbotmp_helper.hpp"
#include "turbotmp_mom_pressureforce_tv.hpp"
#include "turbotmp_mom_pressureforce_fv_bridge.h"
#include "turbotmp_mom_optional_array4.hpp"
#include "turbotmp_mom_pf_fv_ad.hpp"
#include "turbotmp_mom_tidal_opts.hpp"

using namespace amrex;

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
                                            [[maybe_unused]] MOM_domain_type* Domain,
                                            const double Z_ref,
                                            [[maybe_unused]] const bool symmetric,
                                            [[maybe_unused]] const int turns,
                                            [[maybe_unused]] const double RL2_T2_to_Pa,
                                            [[maybe_unused]] const double R_to_kg_m3,
                                            [[maybe_unused]] const double Z_to_m,
                                            const grid_core_C* Gcore_HOST,
                                            const PF_vgrid_consts_CS_C* vgrid_HOST,
                                            const PF_FV_opts_CS_C* CS_HOST,
                                            [[maybe_unused]] const SAL_scalar_CS_C* sal_opts_HOST,
                                            [[maybe_unused]] SAL_CS* SAL_CSp,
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
                                            [[maybe_unused]] RealArray_C* rho_pgf_HOST,
                                            [[maybe_unused]] RealArray_C* rho_stanley_pgf_HOST,
                                            RealArray_C* T_t_HOST,
                                            RealArray_C* T_b_HOST,
                                            RealArray_C* S_t_HOST,
                                            RealArray_C* S_b_HOST,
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
    Box bxUintf = turbotmp::to_box(bxUintf_HOST);
    Box bxVintf = turbotmp::to_box(bxVintf_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto h_DEV        = turbotmp::make_array4(h_HOST);
    auto PFu_DEV      = turbotmp::make_array4(PFu_HOST);
    auto PFv_DEV      = turbotmp::make_array4(PFv_HOST);
    auto bathyT_DEV   = turbotmp::make_array4(&Gcore_HOST->bathyT);
    auto meanSL_DEV   = turbotmp::make_array4(&Gcore_HOST->meanSL);
    auto IdxCu_DEV    = turbotmp::make_array4(&Gcore_HOST->IdxCu);
    auto IdyCv_DEV    = turbotmp::make_array4(&Gcore_HOST->IdyCv);
    auto mask2dCu_DEV = turbotmp::make_array4(&Gcore_HOST->mask2dCu);
    auto mask2dCv_DEV = turbotmp::make_array4(&Gcore_HOST->mask2dCv);
    auto Rlay_DEV     = turbotmp::make_array4(&vgrid_HOST->Rlay_a);
    auto g_prime_DEV  = turbotmp::make_array4(&vgrid_HOST->g_prime_a);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(h_HOST->data,               h_DEV);
    turbotmp::copy_FortranHost_to_array4(PFu_HOST->data,             PFu_DEV);
    turbotmp::copy_FortranHost_to_array4(PFv_HOST->data,             PFv_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->bathyT.data,    bathyT_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->meanSL.data,    meanSL_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->IdxCu.data,     IdxCu_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->IdyCv.data,     IdyCv_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->mask2dCu.data,  mask2dCu_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->mask2dCv.data,  mask2dCv_DEV);
    turbotmp::copy_FortranHost_to_array4(vgrid_HOST->Rlay_a.data,    Rlay_DEV);
    turbotmp::copy_FortranHost_to_array4(vgrid_HOST->g_prime_a.data, g_prime_DEV);

    /// The remaining arrays may be unallocated (data == nullptr); only allocate/copy them when
    /// allocated.
    auto T_DEV              = make_optional_array4(&tv_HOST->T);
    auto S_DEV              = make_optional_array4(&tv_HOST->S);
    auto sal_u_DEV          = make_optional_array4(&AD_HOST->sal_u);
    auto sal_v_DEV          = make_optional_array4(&AD_HOST->sal_v);
    auto tides_u_DEV        = make_optional_array4(&AD_HOST->tides_u);
    auto tides_v_DEV        = make_optional_array4(&AD_HOST->tides_v);
    auto p_atm_DEV          = make_optional_array4(p_atm_HOST);
    auto e_sal_DEV          = make_optional_array4(e_sal_HOST);
    auto e_tidal_eq_DEV     = make_optional_array4(e_tidal_eq_HOST);
    auto e_tidal_sal_DEV    = make_optional_array4(e_tidal_sal_HOST);
    auto e_sal_and_tide_DEV = make_optional_array4(e_sal_and_tide_HOST);
    auto e_sal_diag_DEV     = make_optional_array4(e_sal_diag_HOST);
    auto MassWt_u_DEV       = make_optional_array4(MassWt_u_HOST);
    auto MassWt_v_DEV       = make_optional_array4(MassWt_v_HOST);
    auto p_stanley_DEV      = make_optional_array4(p_stanley_HOST);
    auto T_t_DEV            = make_optional_array4(T_t_HOST);
    auto T_b_DEV            = make_optional_array4(T_b_HOST);
    auto S_t_DEV            = make_optional_array4(S_t_HOST);
    auto S_b_DEV            = make_optional_array4(S_b_HOST);
    auto pbce_DEV           = make_optional_array4(pbce_HOST);
    auto eta_DEV            = make_optional_array4(eta_HOST);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::PressureForce_FV_Bouss(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, bxUintf, bxVintf,
                                h_DEV.arr, T_DEV.arr, S_DEV.arr, tv_HOST->P_Ref, tv_HOST->eqn_of_state,
                                PFu_DEV.arr, PFv_DEV.arr, Z_ref,
                                bathyT_DEV.arr, meanSL_DEV.arr, IdxCu_DEV.arr, IdyCv_DEV.arr,
                                mask2dCu_DEV.arr, mask2dCv_DEV.arr,
                                vgrid_HOST->g_Earth, vgrid_HOST->Rho0, vgrid_HOST->H_to_Z, vgrid_HOST->Z_to_H,
                                vgrid_HOST->H_to_RZ, vgrid_HOST->H_subroundoff, vgrid_HOST->dZ_subroundoff,
                                vgrid_HOST->nk_rho_varies, Rlay_DEV.arr, g_prime_DEV.arr,
                                *CS_HOST, have_ALE,
                                sal_u_DEV.arr, sal_v_DEV.arr, tides_u_DEV.arr, tides_v_DEV.arr,
                                p_atm_DEV.arr, e_sal_DEV.arr, e_tidal_eq_DEV.arr, e_tidal_sal_DEV.arr,
                                e_sal_and_tide_DEV.arr, e_sal_diag_DEV.arr, MassWt_u_DEV.arr, MassWt_v_DEV.arr,
                                p_stanley_DEV.arr, T_t_DEV.arr, T_b_DEV.arr, S_t_DEV.arr, S_b_DEV.arr,
                                pbce_DEV.arr, eta_DEV.arr);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    turbotmp::copy_array4_to_FortranHost(PFu_DEV, PFu_HOST->data);
    turbotmp::copy_array4_to_FortranHost(PFv_DEV, PFv_HOST->data);
    copy_optional_array4_to_FortranHost(sal_u_DEV,          &AD_HOST->sal_u);
    copy_optional_array4_to_FortranHost(sal_v_DEV,          &AD_HOST->sal_v);
    copy_optional_array4_to_FortranHost(tides_u_DEV,        &AD_HOST->tides_u);
    copy_optional_array4_to_FortranHost(tides_v_DEV,        &AD_HOST->tides_v);
    copy_optional_array4_to_FortranHost(e_sal_DEV,          e_sal_HOST);
    copy_optional_array4_to_FortranHost(e_sal_and_tide_DEV, e_sal_and_tide_HOST);
    copy_optional_array4_to_FortranHost(e_sal_diag_DEV,     e_sal_diag_HOST);
    copy_optional_array4_to_FortranHost(MassWt_u_DEV,       MassWt_u_HOST);
    copy_optional_array4_to_FortranHost(MassWt_v_DEV,       MassWt_v_HOST);
    copy_optional_array4_to_FortranHost(p_stanley_DEV,      p_stanley_HOST);
    copy_optional_array4_to_FortranHost(T_t_DEV,            T_t_HOST);
    copy_optional_array4_to_FortranHost(T_b_DEV,            T_b_HOST);
    copy_optional_array4_to_FortranHost(S_t_DEV,            S_t_HOST);
    copy_optional_array4_to_FortranHost(S_b_DEV,            S_b_HOST);
    copy_optional_array4_to_FortranHost(pbce_DEV,           pbce_HOST);
    copy_optional_array4_to_FortranHost(eta_DEV,            eta_HOST);

    /// Free everything we allocated (freeing a never-allocated container is a no-op)
    turbotmp::free_array4(h_DEV);
    turbotmp::free_array4(PFu_DEV);
    turbotmp::free_array4(PFv_DEV);
    turbotmp::free_array4(bathyT_DEV);
    turbotmp::free_array4(meanSL_DEV);
    turbotmp::free_array4(IdxCu_DEV);
    turbotmp::free_array4(IdyCv_DEV);
    turbotmp::free_array4(mask2dCu_DEV);
    turbotmp::free_array4(mask2dCv_DEV);
    turbotmp::free_array4(Rlay_DEV);
    turbotmp::free_array4(g_prime_DEV);
    turbotmp::free_array4(T_DEV);
    turbotmp::free_array4(S_DEV);
    turbotmp::free_array4(sal_u_DEV);
    turbotmp::free_array4(sal_v_DEV);
    turbotmp::free_array4(tides_u_DEV);
    turbotmp::free_array4(tides_v_DEV);
    turbotmp::free_array4(p_atm_DEV);
    turbotmp::free_array4(e_sal_DEV);
    turbotmp::free_array4(e_tidal_eq_DEV);
    turbotmp::free_array4(e_tidal_sal_DEV);
    turbotmp::free_array4(e_sal_and_tide_DEV);
    turbotmp::free_array4(e_sal_diag_DEV);
    turbotmp::free_array4(MassWt_u_DEV);
    turbotmp::free_array4(MassWt_v_DEV);
    turbotmp::free_array4(p_stanley_DEV);
    turbotmp::free_array4(T_t_DEV);
    turbotmp::free_array4(T_b_DEV);
    turbotmp::free_array4(S_t_DEV);
    turbotmp::free_array4(S_b_DEV);
    turbotmp::free_array4(pbce_DEV);
    turbotmp::free_array4(eta_DEV);
}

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
                                               [[maybe_unused]] const Box_C* bxHintI_HOST,
                                               const Box_C* bxHbuf_HOST,
                                               const Box_C* bxHisop_HOST,
                                               const Box_C* bxUintf_HOST,
                                               const Box_C* bxVintf_HOST,
                                               const RealArray_C* h_HOST,
                                               const PressureForce_tv_C* tv_HOST,
                                               RealArray_C* PFu_HOST,
                                               RealArray_C* PFv_HOST,
                                               const grid_core_C* Gcore_HOST,
                                               [[maybe_unused]] MOM_domain_type* Domain,
                                               const double Z_ref,
                                               [[maybe_unused]] const bool symmetric,
                                               [[maybe_unused]] const int turns,
                                               [[maybe_unused]] const double L_T_to_m_s,
                                               [[maybe_unused]] const double RL2_T2_to_Pa,
                                               [[maybe_unused]] const double Z_to_m,
                                               const PF_vgrid_consts_CS_C* vgrid_HOST,
                                               const PF_FV_opts_CS_C* CS_HOST,
                                               [[maybe_unused]] const SAL_scalar_CS_C* sal_opts_HOST,
                                               [[maybe_unused]] SAL_CS* SAL_CSp,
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
    Box bxUintf = turbotmp::to_box(bxUintf_HOST);
    Box bxVintf = turbotmp::to_box(bxVintf_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto h_DEV        = turbotmp::make_array4(h_HOST);
    auto PFu_DEV      = turbotmp::make_array4(PFu_HOST);
    auto PFv_DEV      = turbotmp::make_array4(PFv_HOST);
    auto bathyT_DEV   = turbotmp::make_array4(&Gcore_HOST->bathyT);
    auto meanSL_DEV   = turbotmp::make_array4(&Gcore_HOST->meanSL);
    auto IdxCu_DEV    = turbotmp::make_array4(&Gcore_HOST->IdxCu);
    auto IdyCv_DEV    = turbotmp::make_array4(&Gcore_HOST->IdyCv);
    auto mask2dCu_DEV = turbotmp::make_array4(&Gcore_HOST->mask2dCu);
    auto mask2dCv_DEV = turbotmp::make_array4(&Gcore_HOST->mask2dCv);
    auto Rlay_DEV     = turbotmp::make_array4(&vgrid_HOST->Rlay_a);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(h_HOST->data,              h_DEV);
    turbotmp::copy_FortranHost_to_array4(PFu_HOST->data,            PFu_DEV);
    turbotmp::copy_FortranHost_to_array4(PFv_HOST->data,            PFv_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->bathyT.data,   bathyT_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->meanSL.data,   meanSL_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->IdxCu.data,    IdxCu_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->IdyCv.data,    IdyCv_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->mask2dCu.data, mask2dCu_DEV);
    turbotmp::copy_FortranHost_to_array4(Gcore_HOST->mask2dCv.data, mask2dCv_DEV);
    turbotmp::copy_FortranHost_to_array4(vgrid_HOST->Rlay_a.data,   Rlay_DEV);

    /// The remaining arrays may be unallocated (data == nullptr); only allocate/copy them when
    /// allocated.
    auto T_DEV              = make_optional_array4(&tv_HOST->T);
    auto S_DEV              = make_optional_array4(&tv_HOST->S);
    auto sin_struct_DEV     = make_optional_array4(&tide_opts_HOST->sin_struct);
    auto cos_struct_DEV     = make_optional_array4(&tide_opts_HOST->cos_struct);
    auto cosphasesal_DEV    = make_optional_array4(&tide_opts_HOST->cosphasesal);
    auto sinphasesal_DEV    = make_optional_array4(&tide_opts_HOST->sinphasesal);
    auto ampsal_DEV         = make_optional_array4(&tide_opts_HOST->ampsal);
    auto cosphase_prev_DEV  = make_optional_array4(&tide_opts_HOST->cosphase_prev);
    auto sinphase_prev_DEV  = make_optional_array4(&tide_opts_HOST->sinphase_prev);
    auto amp_prev_DEV       = make_optional_array4(&tide_opts_HOST->amp_prev);
    auto sal_u_DEV          = make_optional_array4(&AD_HOST->sal_u);
    auto sal_v_DEV          = make_optional_array4(&AD_HOST->sal_v);
    auto tides_u_DEV        = make_optional_array4(&AD_HOST->tides_u);
    auto tides_v_DEV        = make_optional_array4(&AD_HOST->tides_v);
    auto p_atm_DEV          = make_optional_array4(p_atm_HOST);
    auto e_tidal_eq_DEV     = make_optional_array4(e_tidal_eq_HOST);
    auto e_tidal_sal_DEV    = make_optional_array4(e_tidal_sal_HOST);
    auto e_sal_and_tide_DEV = make_optional_array4(e_sal_and_tide_HOST);
    auto e_sal_diag_DEV     = make_optional_array4(e_sal_diag_HOST);
    auto MassWt_u_DEV       = make_optional_array4(MassWt_u_HOST);
    auto MassWt_v_DEV       = make_optional_array4(MassWt_v_HOST);
    auto T_t_DEV            = make_optional_array4(T_t_HOST);
    auto T_b_DEV            = make_optional_array4(T_b_HOST);
    auto S_t_DEV            = make_optional_array4(S_t_HOST);
    auto S_b_DEV            = make_optional_array4(S_b_HOST);
    auto pbce_DEV           = make_optional_array4(pbce_HOST);
    auto eta_DEV            = make_optional_array4(eta_HOST);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::PressureForce_FV_nonBouss(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, bxUintf, bxVintf,
                                   h_DEV.arr, T_DEV.arr, S_DEV.arr, tv_HOST->P_Ref, tv_HOST->eqn_of_state,
                                   PFu_DEV.arr, PFv_DEV.arr, Z_ref,
                                   bathyT_DEV.arr, meanSL_DEV.arr, IdxCu_DEV.arr, IdyCv_DEV.arr,
                                   mask2dCu_DEV.arr, mask2dCv_DEV.arr,
                                   vgrid_HOST->g_Earth, vgrid_HOST->H_to_RZ, vgrid_HOST->H_subroundoff,
                                   vgrid_HOST->semi_Boussinesq, vgrid_HOST->nk_rho_varies, Rlay_DEV.arr,
                                   *CS_HOST,
                                   tide_opts_HOST->use_tidal_sal_file, tide_opts_HOST->use_tidal_sal_prev,
                                   tide_opts_HOST->sal_scalar, tide_opts_HOST->nc, tide_opts_HOST->freq,
                                   tide_opts_HOST->phase0, tide_opts_HOST->amp, tide_opts_HOST->love_no,
                                   tide_opts_HOST->tide_struct, tide_opts_HOST->tide_fn.data,
                                   tide_opts_HOST->tide_un.data,
                                   sin_struct_DEV.arr, cos_struct_DEV.arr, cosphasesal_DEV.arr, sinphasesal_DEV.arr,
                                   ampsal_DEV.arr, cosphase_prev_DEV.arr, sinphase_prev_DEV.arr, amp_prev_DEV.arr,
                                   now, have_ALE,
                                   sal_u_DEV.arr, sal_v_DEV.arr, tides_u_DEV.arr, tides_v_DEV.arr,
                                   p_atm_DEV.arr, e_tidal_eq_DEV.arr, e_tidal_sal_DEV.arr,
                                   e_sal_and_tide_DEV.arr, e_sal_diag_DEV.arr, MassWt_u_DEV.arr, MassWt_v_DEV.arr,
                                   T_t_DEV.arr, T_b_DEV.arr, S_t_DEV.arr, S_b_DEV.arr, pbce_DEV.arr, eta_DEV.arr);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    turbotmp::copy_array4_to_FortranHost(PFu_DEV, PFu_HOST->data);
    turbotmp::copy_array4_to_FortranHost(PFv_DEV, PFv_HOST->data);
    copy_optional_array4_to_FortranHost(sal_u_DEV,          &AD_HOST->sal_u);
    copy_optional_array4_to_FortranHost(sal_v_DEV,          &AD_HOST->sal_v);
    copy_optional_array4_to_FortranHost(tides_u_DEV,        &AD_HOST->tides_u);
    copy_optional_array4_to_FortranHost(tides_v_DEV,        &AD_HOST->tides_v);
    copy_optional_array4_to_FortranHost(e_tidal_eq_DEV,     e_tidal_eq_HOST);
    copy_optional_array4_to_FortranHost(e_tidal_sal_DEV,    e_tidal_sal_HOST);
    copy_optional_array4_to_FortranHost(e_sal_and_tide_DEV, e_sal_and_tide_HOST);
    copy_optional_array4_to_FortranHost(e_sal_diag_DEV,     e_sal_diag_HOST);
    copy_optional_array4_to_FortranHost(MassWt_u_DEV,       MassWt_u_HOST);
    copy_optional_array4_to_FortranHost(MassWt_v_DEV,       MassWt_v_HOST);
    copy_optional_array4_to_FortranHost(T_t_DEV,            T_t_HOST);
    copy_optional_array4_to_FortranHost(T_b_DEV,            T_b_HOST);
    copy_optional_array4_to_FortranHost(S_t_DEV,            S_t_HOST);
    copy_optional_array4_to_FortranHost(S_b_DEV,            S_b_HOST);
    copy_optional_array4_to_FortranHost(pbce_DEV,           pbce_HOST);
    copy_optional_array4_to_FortranHost(eta_DEV,            eta_HOST);

    /// Free everything we allocated (freeing a never-allocated container is a no-op)
    turbotmp::free_array4(h_DEV);
    turbotmp::free_array4(PFu_DEV);
    turbotmp::free_array4(PFv_DEV);
    turbotmp::free_array4(bathyT_DEV);
    turbotmp::free_array4(meanSL_DEV);
    turbotmp::free_array4(IdxCu_DEV);
    turbotmp::free_array4(IdyCv_DEV);
    turbotmp::free_array4(mask2dCu_DEV);
    turbotmp::free_array4(mask2dCv_DEV);
    turbotmp::free_array4(Rlay_DEV);
    turbotmp::free_array4(T_DEV);
    turbotmp::free_array4(S_DEV);
    turbotmp::free_array4(sin_struct_DEV);
    turbotmp::free_array4(cos_struct_DEV);
    turbotmp::free_array4(cosphasesal_DEV);
    turbotmp::free_array4(sinphasesal_DEV);
    turbotmp::free_array4(ampsal_DEV);
    turbotmp::free_array4(cosphase_prev_DEV);
    turbotmp::free_array4(sinphase_prev_DEV);
    turbotmp::free_array4(amp_prev_DEV);
    turbotmp::free_array4(sal_u_DEV);
    turbotmp::free_array4(sal_v_DEV);
    turbotmp::free_array4(tides_u_DEV);
    turbotmp::free_array4(tides_v_DEV);
    turbotmp::free_array4(p_atm_DEV);
    turbotmp::free_array4(e_tidal_eq_DEV);
    turbotmp::free_array4(e_tidal_sal_DEV);
    turbotmp::free_array4(e_sal_and_tide_DEV);
    turbotmp::free_array4(e_sal_diag_DEV);
    turbotmp::free_array4(MassWt_u_DEV);
    turbotmp::free_array4(MassWt_v_DEV);
    turbotmp::free_array4(T_t_DEV);
    turbotmp::free_array4(T_b_DEV);
    turbotmp::free_array4(S_t_DEV);
    turbotmp::free_array4(S_b_DEV);
    turbotmp::free_array4(pbce_DEV);
    turbotmp::free_array4(eta_DEV);
}
