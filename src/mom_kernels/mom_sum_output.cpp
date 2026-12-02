// mom_sum_output.cpp
/**
 * @file mom_sum_output.cpp
 * @brief Box-level AMReX kernels for the per-cell parts of MOM6's write_energy.
 *        The arithmetic follows MOM6 operation for operation, including the
 *        grouping of the products, so that the results are bit-identical.
 */
#include "mom_sum_output.hpp"

#include <algorithm>
#include <cmath>

#include <AMReX_Gpu.H>
#include <AMReX_Reduce.H>

using namespace amrex;

namespace MOM {

void sum_output_layer_mass(const Box& bx,
                           Array4<Real>       const& mass,
                           Array4<const Real> const& h,
                           Array4<const Real> const& mask2dT,
                           Array4<const Real> const& areaT,
                           const Real H_to_RZ)
{
    BL_PROFILE("sum_output_layer_mass");
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        // MOM6's areaTm(i,j), the masked area [L2 ~> m2].
        const Real areaTm = mask2dT(i,j,0) * areaT(i,j,0);
        mass(i,j,k) = h(i,j,k) * (H_to_RZ * areaTm);
    });
}

void sum_output_PE_Boussinesq(const Box& bx,
                              Array4<Real>       const& PE_pt,
                              Array4<const Real> const& h,
                              Array4<const Real> const& mask2dT,
                              Array4<const Real> const& areaT,
                              Array4<const Real> const& bathyT,
                              const Real* Z_0APE,
                              const Real* g_prime,
                              const int nz,
                              const Real Rho0,
                              const Real H_to_Z,
                              const Real Z_ref)
{
    BL_PROFILE("sum_output_PE_Boussinesq");
    // One thread per column: the interfaces are accumulated from the bottom up.
    const Box bx2d(IntVect(bx.smallEnd(0), bx.smallEnd(1), 0),
                   IntVect(bx.bigEnd(0),   bx.bigEnd(1),   0));
    ParallelFor(bx2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        const Real areaTm = mask2dT(i,j,0) * areaT(i,j,0);
        Real hbelow = 0.0;
        // MOM6's K = nz..1 is k = K-1 here, and Z_0APE(K), g_prime(K) are [K-1].
        for (int K = nz; K >= 1; --K) {
            hbelow = hbelow + h(i,j,K-1) * H_to_Z;
            const Real hint = Z_0APE[K-1] + (hbelow - (bathyT(i,j,0) + Z_ref));
            Real hbot = Z_0APE[K-1] - (bathyT(i,j,0) + Z_ref);
            hbot = (hbot + std::abs(hbot)) * 0.5;
            PE_pt(i,j,K-1) = (0.5 * areaTm) * (Rho0 * g_prime[K-1]) *
                             (hint * hint - hbot * hbot);
        }
    });
}

void sum_output_KE(const Box& bx,
                   Array4<Real>       const& KE,
                   Array4<const Real> const& h,
                   Array4<const Real> const& u,
                   Array4<const Real> const& v,
                   Array4<const Real> const& mask2dT,
                   Array4<const Real> const& areaT,
                   const Real H_to_RZ)
{
    BL_PROFILE("sum_output_KE");
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        const Real areaTm = mask2dT(i,j,0) * areaT(i,j,0);
        KE(i,j,k) = (0.25 * H_to_RZ * (areaTm * h(i,j,k))) *
                    (((u(i-1,j,k) * u(i-1,j,k)) + (u(i,j,k) * u(i,j,k))) +
                     ((v(i,j-1,k) * v(i,j-1,k)) + (v(i,j,k) * v(i,j,k))));
    });
}

std::array<Real, 2> sum_output_max_CFL(const Box& bxU,
                                       const Box& bxV,
                                       Array4<const Real> const& u,
                                       Array4<const Real> const& v,
                                       Array4<const Real> const& IareaT,
                                       Array4<const Real> const& dy_Cu,
                                       Array4<const Real> const& IdxCu,
                                       Array4<const Real> const& dx_Cv,
                                       Array4<const Real> const& IdyCv,
                                       const Real dt)
{
    BL_PROFILE("sum_output_max_CFL");
    ReduceOps<ReduceOpMax, ReduceOpMax> reduce_op;
    ReduceData<Real, Real> reduce_data(reduce_op);
    using ReduceTuple = typename decltype(reduce_data)::Type;

    reduce_op.eval(bxU, reduce_data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
    {
        Real CFL_Iarea = IareaT(i,j,0);
        if (u(i,j,k) < 0.0) CFL_Iarea = IareaT(i+1,j,0);
        const Real CFL_trans = std::abs(u(i,j,k) * dt) * (dy_Cu(i,j,0) * CFL_Iarea);
        const Real CFL_lin = std::abs(u(i,j,k) * dt) * IdxCu(i,j,0);
        return {CFL_trans, CFL_lin};
    });
    reduce_op.eval(bxV, reduce_data, [=] AMREX_GPU_DEVICE (int i, int j, int k) -> ReduceTuple
    {
        Real CFL_Iarea = IareaT(i,j,0);
        if (v(i,j,k) < 0.0) CFL_Iarea = IareaT(i,j+1,0);
        const Real CFL_trans = std::abs(v(i,j,k) * dt) * (dx_Cv(i,j,0) * CFL_Iarea);
        const Real CFL_lin = std::abs(v(i,j,k) * dt) * IdyCv(i,j,0);
        return {CFL_trans, CFL_lin};
    });

    const ReduceTuple r = reduce_data.value(reduce_op);
    // MOM6 starts the maxima at 0.
    return {std::max(Real(0.0), amrex::get<0>(r)),
            std::max(Real(0.0), amrex::get<1>(r))};
}

} // namespace MOM
