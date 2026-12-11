// SKILLS: 0.3.3
/// @file turbotmp_mom_tidal_forcing_bridge.cpp
/// @brief Marshalling bridges between the MOM6 Fortran shims in MOM_tidal_forcing
///        (mode = AMREX) and the AMReX kernels in mom_tidal_forcing.cpp.

#include <AMReX_Arena.H>
#include <AMReX_Gpu.H>

#include "mom_tidal_forcing.hpp"
#include "turbotmp_helper.hpp"
#include "turbotmp_mom_tidal_forcing_bridge.h"
#include "turbotmp_mom_tidal_opts.hpp"

using namespace amrex;

/// @brief Bridge for the MOM6 calc_tidal_forcing_legacy subroutine.
///
/// @param bxHface_HOST    h-points on both sides of the u and v faces, [Isq:Ieq+1, Jsq:Jeq+1, ks:ke]
/// @param e_sal_HOST      The self-attraction and loading fields calculated previously used to
///                        initialized e_sal_tide [Z ~> m].
/// @param e_sal_tide_HOST The total geopotential height anomalies due to both SAL and tidal
///                        forcings [Z ~> m].
/// @param e_tide_eq_HOST  The geopotential height anomalies due to the equilibrium tides [Z ~> m].
/// @param e_tide_sal_HOST The geopotential height anomalies due to the tidal SAL [Z ~> m].
/// @param now             The relative time compared with the tidal reference [T ~> s]
/// @param tide_opts_HOST  The tidal options, constituent parameters and init-time fields
void turbotmp_calc_tidal_forcing_legacy_bridge(const Box_C* bxHface_HOST,
                                               const RealArray_C* e_sal_HOST,
                                               RealArray_C* e_sal_tide_HOST,
                                               RealArray_C* e_tide_eq_HOST,
                                               RealArray_C* e_tide_sal_HOST,
                                               const double now,
                                               const tidal_opts_CS_C* tide_opts_HOST)
{
    /// Reconstruct the iteration Box (Fortran 1-based -> AMReX 0-based)
    Box bxHface = turbotmp::to_box(bxHface_HOST);

    /// Allocate one A4Box per array, sized by RealArray_C::shape[] and
    /// positioned by RealArray_C::lb[]
    auto e_sal_DEV      = turbotmp::make_array4(e_sal_HOST);
    auto e_sal_tide_DEV = turbotmp::make_array4(e_sal_tide_HOST);
    auto e_tide_eq_DEV  = turbotmp::make_array4(e_tide_eq_HOST);
    auto e_tide_sal_DEV = turbotmp::make_array4(e_tide_sal_HOST);

    /// The init-time fields may be unallocated (data == nullptr);
    /// only allocate/copy them when allocated.
    const bool sin_struct_allocated    = (tide_opts_HOST->sin_struct.data != nullptr);
    const bool cos_struct_allocated    = (tide_opts_HOST->cos_struct.data != nullptr);
    const bool cosphasesal_allocated   = (tide_opts_HOST->cosphasesal.data != nullptr);
    const bool sinphasesal_allocated   = (tide_opts_HOST->sinphasesal.data != nullptr);
    const bool ampsal_allocated        = (tide_opts_HOST->ampsal.data != nullptr);
    const bool cosphase_prev_allocated = (tide_opts_HOST->cosphase_prev.data != nullptr);
    const bool sinphase_prev_allocated = (tide_opts_HOST->sinphase_prev.data != nullptr);
    const bool amp_prev_allocated      = (tide_opts_HOST->amp_prev.data != nullptr);
    turbotmp::A4Box sin_struct_DEV{};
    turbotmp::A4Box cos_struct_DEV{};
    turbotmp::A4Box cosphasesal_DEV{};
    turbotmp::A4Box sinphasesal_DEV{};
    turbotmp::A4Box ampsal_DEV{};
    turbotmp::A4Box cosphase_prev_DEV{};
    turbotmp::A4Box sinphase_prev_DEV{};
    turbotmp::A4Box amp_prev_DEV{};
    if (sin_struct_allocated)    sin_struct_DEV    = turbotmp::make_array4(&tide_opts_HOST->sin_struct);
    if (cos_struct_allocated)    cos_struct_DEV    = turbotmp::make_array4(&tide_opts_HOST->cos_struct);
    if (cosphasesal_allocated)   cosphasesal_DEV   = turbotmp::make_array4(&tide_opts_HOST->cosphasesal);
    if (sinphasesal_allocated)   sinphasesal_DEV   = turbotmp::make_array4(&tide_opts_HOST->sinphasesal);
    if (ampsal_allocated)        ampsal_DEV        = turbotmp::make_array4(&tide_opts_HOST->ampsal);
    if (cosphase_prev_allocated) cosphase_prev_DEV = turbotmp::make_array4(&tide_opts_HOST->cosphase_prev);
    if (sinphase_prev_allocated) sinphase_prev_DEV = turbotmp::make_array4(&tide_opts_HOST->sinphase_prev);
    if (amp_prev_allocated)      amp_prev_DEV      = turbotmp::make_array4(&tide_opts_HOST->amp_prev);

    /// Copy host -> device for every array, including the inouts
    turbotmp::copy_FortranHost_to_array4(e_sal_HOST->data, e_sal_DEV);
    turbotmp::copy_FortranHost_to_array4(e_sal_tide_HOST->data, e_sal_tide_DEV);
    turbotmp::copy_FortranHost_to_array4(e_tide_eq_HOST->data, e_tide_eq_DEV);
    turbotmp::copy_FortranHost_to_array4(e_tide_sal_HOST->data, e_tide_sal_DEV);
    if (sin_struct_allocated)
        turbotmp::copy_FortranHost_to_array4(tide_opts_HOST->sin_struct.data, sin_struct_DEV);
    if (cos_struct_allocated)
        turbotmp::copy_FortranHost_to_array4(tide_opts_HOST->cos_struct.data, cos_struct_DEV);
    if (cosphasesal_allocated)
        turbotmp::copy_FortranHost_to_array4(tide_opts_HOST->cosphasesal.data, cosphasesal_DEV);
    if (sinphasesal_allocated)
        turbotmp::copy_FortranHost_to_array4(tide_opts_HOST->sinphasesal.data, sinphasesal_DEV);
    if (ampsal_allocated)
        turbotmp::copy_FortranHost_to_array4(tide_opts_HOST->ampsal.data, ampsal_DEV);
    if (cosphase_prev_allocated)
        turbotmp::copy_FortranHost_to_array4(tide_opts_HOST->cosphase_prev.data, cosphase_prev_DEV);
    if (sinphase_prev_allocated)
        turbotmp::copy_FortranHost_to_array4(tide_opts_HOST->sinphase_prev.data, sinphase_prev_DEV);
    if (amp_prev_allocated)
        turbotmp::copy_FortranHost_to_array4(tide_opts_HOST->amp_prev.data, amp_prev_DEV);

    ///-------------------------------------------------
    /// Execute kernel
    ///-------------------------------------------------
    MOM::calc_tidal_forcing_legacy(bxHface, e_sal_DEV.arr, e_sal_tide_DEV.arr, e_tide_eq_DEV.arr,
                                   e_tide_sal_DEV.arr, now, tide_opts_HOST->use_tidal_sal_file,
                                   tide_opts_HOST->use_tidal_sal_prev, tide_opts_HOST->sal_scalar,
                                   tide_opts_HOST->nc, tide_opts_HOST->freq, tide_opts_HOST->phase0,
                                   tide_opts_HOST->amp, tide_opts_HOST->love_no, tide_opts_HOST->tide_struct,
                                   tide_opts_HOST->tide_fn.data, tide_opts_HOST->tide_un.data,
                                   sin_struct_DEV.arr, cos_struct_DEV.arr, cosphasesal_DEV.arr,
                                   sinphasesal_DEV.arr, ampsal_DEV.arr, cosphase_prev_DEV.arr,
                                   sinphase_prev_DEV.arr, amp_prev_DEV.arr);

    /// Ensure kernel is done before copying back
    Gpu::synchronize();

    /// Copy device -> host for outputs/inouts only
    turbotmp::copy_array4_to_FortranHost(e_sal_tide_DEV, e_sal_tide_HOST->data);
    turbotmp::copy_array4_to_FortranHost(e_tide_eq_DEV, e_tide_eq_HOST->data);
    turbotmp::copy_array4_to_FortranHost(e_tide_sal_DEV, e_tide_sal_HOST->data);

    /// Free everything we allocated (freeing a never-allocated container is a no-op)
    turbotmp::free_array4(e_sal_DEV);
    turbotmp::free_array4(e_sal_tide_DEV);
    turbotmp::free_array4(e_tide_eq_DEV);
    turbotmp::free_array4(e_tide_sal_DEV);
    turbotmp::free_array4(sin_struct_DEV);
    turbotmp::free_array4(cos_struct_DEV);
    turbotmp::free_array4(cosphasesal_DEV);
    turbotmp::free_array4(sinphasesal_DEV);
    turbotmp::free_array4(ampsal_DEV);
    turbotmp::free_array4(cosphase_prev_DEV);
    turbotmp::free_array4(sinphase_prev_DEV);
    turbotmp::free_array4(amp_prev_DEV);
}
