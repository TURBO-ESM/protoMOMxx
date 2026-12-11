/**
 * @file turbotmp_mom_sum_output_bridge.cpp
 * @brief Bridge that moves data (host to device, Fortran to C++ array order, and
 *        Box setup) between the MOM6 Fortran shims of write_energy and the
 *        AMReX kernels of the integrated diagnostics.
 */
#include "mom_sum_output.hpp"
#include "turbotmp_helper.hpp"
#include "turbotmp_mom_sum_output_bridge.h"

#include <AMReX_Gpu.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_Print.H>

using namespace amrex;

namespace {
bool verbose = false;

/// @brief Copy a 1D Fortran host array into a new device vector.
/// @param a The descriptor; must be 1D.
/// @return The device copy.
Gpu::DeviceVector<Real> make_device_vector(const RealArray_C* a)
{
    if (a->dim != 1) {
        amrex::Abort("turbotmp_mom_sum_output_bridge: expected a 1D array");
    }
    const int n = a->shape[0];
    Gpu::DeviceVector<Real> d(n);
    Gpu::copyAsync(Gpu::hostToDevice, a->data, a->data + n, d.begin());
    Gpu::streamSynchronize();
    return d;
}
} // namespace

void turbotmp_sum_output_layer_mass_bridge(const Box_C* bxH_HOST, RealArray_C* mass_HOST,
                                           const RealArray_C* h_HOST,
                                           const RealArray_C* mask2dT_HOST,
                                           const RealArray_C* areaT_HOST, const double H_to_RZ)
{
    const Box bx = turbotmp::to_box(bxH_HOST);

    auto mass_DEV    = turbotmp::make_array4(mass_HOST);
    auto h_DEV       = turbotmp::make_array4(h_HOST);
    auto mask2dT_DEV = turbotmp::make_array4(mask2dT_HOST);
    auto areaT_DEV   = turbotmp::make_array4(areaT_HOST);

    // mass is copied in too, so that the points outside bx come back unchanged.
    turbotmp::copy_FortranHost_to_array4(mass_HOST->data,    mass_DEV);
    turbotmp::copy_FortranHost_to_array4(h_HOST->data,       h_DEV);
    turbotmp::copy_FortranHost_to_array4(mask2dT_HOST->data, mask2dT_DEV);
    turbotmp::copy_FortranHost_to_array4(areaT_HOST->data,   areaT_DEV);

    if (verbose) amrex::Print() << "Entered: turbotmp_sum_output_layer_mass_bridge\n";
    MOM::sum_output_layer_mass(bx, mass_DEV.arr, h_DEV.arr, mask2dT_DEV.arr, areaT_DEV.arr,
                               H_to_RZ);
    Gpu::synchronize();

    turbotmp::copy_array4_to_FortranHost(mass_DEV, mass_HOST->data);

    turbotmp::free_array4(mass_DEV);
    turbotmp::free_array4(h_DEV);
    turbotmp::free_array4(mask2dT_DEV);
    turbotmp::free_array4(areaT_DEV);
}

void turbotmp_sum_output_pe_boussinesq_bridge(const Box_C* bxH_HOST, RealArray_C* PE_pt_HOST,
                                              const RealArray_C* h_HOST,
                                              const RealArray_C* mask2dT_HOST,
                                              const RealArray_C* areaT_HOST,
                                              const RealArray_C* bathyT_HOST,
                                              const RealArray_C* Z_0APE_HOST,
                                              const RealArray_C* g_prime_HOST, const int nz,
                                              const double Rho0, const double H_to_Z,
                                              const double Z_ref)
{
    const Box bx = turbotmp::to_box(bxH_HOST);

    auto PE_pt_DEV   = turbotmp::make_array4(PE_pt_HOST);
    auto h_DEV       = turbotmp::make_array4(h_HOST);
    auto mask2dT_DEV = turbotmp::make_array4(mask2dT_HOST);
    auto areaT_DEV   = turbotmp::make_array4(areaT_HOST);
    auto bathyT_DEV  = turbotmp::make_array4(bathyT_HOST);

    turbotmp::copy_FortranHost_to_array4(PE_pt_HOST->data,   PE_pt_DEV);
    turbotmp::copy_FortranHost_to_array4(h_HOST->data,       h_DEV);
    turbotmp::copy_FortranHost_to_array4(mask2dT_HOST->data, mask2dT_DEV);
    turbotmp::copy_FortranHost_to_array4(areaT_HOST->data,   areaT_DEV);
    turbotmp::copy_FortranHost_to_array4(bathyT_HOST->data,  bathyT_DEV);

    if (Z_0APE_HOST->shape[0] < nz + 1 || g_prime_HOST->shape[0] < nz + 1) {
        amrex::Abort("turbotmp_sum_output_pe_boussinesq_bridge: Z_0APE and g_prime need nz+1 "
                     "entries");
    }
    const Gpu::DeviceVector<Real> Z_0APE_DEV  = make_device_vector(Z_0APE_HOST);
    const Gpu::DeviceVector<Real> g_prime_DEV = make_device_vector(g_prime_HOST);

    if (verbose) amrex::Print() << "Entered: turbotmp_sum_output_pe_boussinesq_bridge\n";
    MOM::sum_output_PE_Boussinesq(bx, PE_pt_DEV.arr, h_DEV.arr, mask2dT_DEV.arr, areaT_DEV.arr,
                                  bathyT_DEV.arr, Z_0APE_DEV.data(), g_prime_DEV.data(), nz,
                                  Rho0, H_to_Z, Z_ref);
    Gpu::synchronize();

    turbotmp::copy_array4_to_FortranHost(PE_pt_DEV, PE_pt_HOST->data);

    turbotmp::free_array4(PE_pt_DEV);
    turbotmp::free_array4(h_DEV);
    turbotmp::free_array4(mask2dT_DEV);
    turbotmp::free_array4(areaT_DEV);
    turbotmp::free_array4(bathyT_DEV);
}

void turbotmp_sum_output_ke_bridge(const Box_C* bxH_HOST, RealArray_C* KE_HOST,
                                   const RealArray_C* h_HOST, const RealArray_C* u_HOST,
                                   const RealArray_C* v_HOST, const RealArray_C* mask2dT_HOST,
                                   const RealArray_C* areaT_HOST, const double H_to_RZ)
{
    const Box bx = turbotmp::to_box(bxH_HOST);

    auto KE_DEV      = turbotmp::make_array4(KE_HOST);
    auto h_DEV       = turbotmp::make_array4(h_HOST);
    auto u_DEV       = turbotmp::make_array4(u_HOST);
    auto v_DEV       = turbotmp::make_array4(v_HOST);
    auto mask2dT_DEV = turbotmp::make_array4(mask2dT_HOST);
    auto areaT_DEV   = turbotmp::make_array4(areaT_HOST);

    turbotmp::copy_FortranHost_to_array4(KE_HOST->data,      KE_DEV);
    turbotmp::copy_FortranHost_to_array4(h_HOST->data,       h_DEV);
    turbotmp::copy_FortranHost_to_array4(u_HOST->data,       u_DEV);
    turbotmp::copy_FortranHost_to_array4(v_HOST->data,       v_DEV);
    turbotmp::copy_FortranHost_to_array4(mask2dT_HOST->data, mask2dT_DEV);
    turbotmp::copy_FortranHost_to_array4(areaT_HOST->data,   areaT_DEV);

    if (verbose) amrex::Print() << "Entered: turbotmp_sum_output_ke_bridge\n";
    MOM::sum_output_KE(bx, KE_DEV.arr, h_DEV.arr, u_DEV.arr, v_DEV.arr, mask2dT_DEV.arr,
                       areaT_DEV.arr, H_to_RZ);
    Gpu::synchronize();

    turbotmp::copy_array4_to_FortranHost(KE_DEV, KE_HOST->data);

    turbotmp::free_array4(KE_DEV);
    turbotmp::free_array4(h_DEV);
    turbotmp::free_array4(u_DEV);
    turbotmp::free_array4(v_DEV);
    turbotmp::free_array4(mask2dT_DEV);
    turbotmp::free_array4(areaT_DEV);
}

void turbotmp_sum_output_max_cfl_bridge(const Box_C* bxU_HOST, const Box_C* bxV_HOST,
                                        const RealArray_C* u_HOST, const RealArray_C* v_HOST,
                                        const RealArray_C* IareaT_HOST,
                                        const RealArray_C* dy_Cu_HOST,
                                        const RealArray_C* IdxCu_HOST,
                                        const RealArray_C* dx_Cv_HOST,
                                        const RealArray_C* IdyCv_HOST, const double dt,
                                        double* max_CFL)
{
    const Box bxU = turbotmp::to_box(bxU_HOST);
    const Box bxV = turbotmp::to_box(bxV_HOST);

    auto u_DEV      = turbotmp::make_array4(u_HOST);
    auto v_DEV      = turbotmp::make_array4(v_HOST);
    auto IareaT_DEV = turbotmp::make_array4(IareaT_HOST);
    auto dy_Cu_DEV  = turbotmp::make_array4(dy_Cu_HOST);
    auto IdxCu_DEV  = turbotmp::make_array4(IdxCu_HOST);
    auto dx_Cv_DEV  = turbotmp::make_array4(dx_Cv_HOST);
    auto IdyCv_DEV  = turbotmp::make_array4(IdyCv_HOST);

    turbotmp::copy_FortranHost_to_array4(u_HOST->data,      u_DEV);
    turbotmp::copy_FortranHost_to_array4(v_HOST->data,      v_DEV);
    turbotmp::copy_FortranHost_to_array4(IareaT_HOST->data, IareaT_DEV);
    turbotmp::copy_FortranHost_to_array4(dy_Cu_HOST->data,  dy_Cu_DEV);
    turbotmp::copy_FortranHost_to_array4(IdxCu_HOST->data,  IdxCu_DEV);
    turbotmp::copy_FortranHost_to_array4(dx_Cv_HOST->data,  dx_Cv_DEV);
    turbotmp::copy_FortranHost_to_array4(IdyCv_HOST->data,  IdyCv_DEV);

    if (verbose) amrex::Print() << "Entered: turbotmp_sum_output_max_cfl_bridge\n";
    // ReduceData::value synchronizes, so the result is ready on return.
    const std::array<Real, 2> cfl =
        MOM::sum_output_max_CFL(bxU, bxV, u_DEV.arr, v_DEV.arr, IareaT_DEV.arr, dy_Cu_DEV.arr,
                                IdxCu_DEV.arr, dx_Cv_DEV.arr, IdyCv_DEV.arr, dt);
    max_CFL[0] = cfl[0];
    max_CFL[1] = cfl[1];

    turbotmp::free_array4(u_DEV);
    turbotmp::free_array4(v_DEV);
    turbotmp::free_array4(IareaT_DEV);
    turbotmp::free_array4(dy_Cu_DEV);
    turbotmp::free_array4(IdxCu_DEV);
    turbotmp::free_array4(dx_Cv_DEV);
    turbotmp::free_array4(IdyCv_DEV);
}
