// mom_sum_output.hpp
#pragma once
/**
 * @file mom_sum_output.hpp
 * @brief Box-level AMReX kernels for the per-cell parts of MOM6's
 *        MOM_sum_output::write_energy: the layer masses, the available
 *        potential energy, the kinetic energy and the CFL numbers.
 *
 * The global reductions (the reproducing sums and the maxima across PEs), the
 * depth list, and the file and stdout output are not here. MOM::SumOutput
 * (src/diagnostics) wraps these kernels with protoMOMxx's reductions, and the
 * turbotmp_sum_output_*_bridge entry points expose them to MOM6, which keeps
 * its own reductions and output.
 *
 * Every Array4 is indexed with MOM6's numbering (u point I is the east face of
 * cell i, v point J the north face of cell j), shifted to 0-based indices.
 * The bridges get that numbering from the Fortran bounds; MOM::SumOutput gets
 * it from mom_view.
 */

#include <array>

#include <AMReX_Array4.H>
#include <AMReX_Box.H>
#include <AMReX_REAL.H>

namespace MOM {
using amrex::Array4;
using amrex::Box;
using amrex::Real;

/**
 * @brief The mass of each layer in each cell: h * (H_to_RZ * (mask2dT * areaT)).
 *
 * The per-cell term of the layer mass sums in MOM6's write_energy (tmp1 before
 * the first reproducing_sum).
 *
 * @param bx       The cells and layers to fill (is:ie, js:je, 1:nz).
 * @param mass     Output: the mass of each layer in each cell [R Z L2 ~> kg].
 * @param h        Layer thicknesses [H ~> m or kg m-2].
 * @param mask2dT  0 for land points and 1 for ocean points on the h-grid [nondim].
 * @param areaT    The area of an h-cell [L2 ~> m2].
 * @param H_to_RZ  The conversion from thickness units to mass per area [R Z H-1 ~> kg m-3 or 1].
 */
void sum_output_layer_mass(const Box& bx,
                           Array4<Real>       const& mass,
                           Array4<const Real> const& h,
                           Array4<const Real> const& mask2dT,
                           Array4<const Real> const& areaT,
                           const Real H_to_RZ);

/**
 * @brief The available potential energy of each interface in each column, in
 *        the Boussinesq mode.
 *
 * The Boussinesq branch of the PE_pt loop in MOM6's write_energy. The bottom
 * interface (K = nz+1) is not written; the caller zeroes it.
 *
 * @param bx       The columns to fill (is:ie, js:je); only its i-j extent is used.
 * @param PE_pt    Output: the potential energy of each interface, K = 1..nz at
 *                 k = 0..nz-1 [R Z L4 T-2 ~> J].
 * @param h        Layer thicknesses [H ~> m].
 * @param mask2dT  0 for land points and 1 for ocean points on the h-grid [nondim].
 * @param areaT    The area of an h-cell [L2 ~> m2].
 * @param bathyT   The bottom depth, positive below Z_ref [Z ~> m].
 * @param Z_0APE   Device-accessible, nz+1 entries: the depth of each interface
 *                 with no available potential energy, top first [Z ~> m].
 * @param g_prime  Device-accessible, nz+1 entries: the reduced gravity across
 *                 each interface, top first [L2 Z-1 T-2 ~> m s-2].
 * @param nz       The number of layers.
 * @param Rho0     The Boussinesq reference density [R ~> kg m-3].
 * @param H_to_Z   The conversion from thickness units to height [Z H-1 ~> 1].
 * @param Z_ref    The reference height of the bathymetry [Z ~> m].
 */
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
                              const Real Z_ref);

/**
 * @brief The kinetic energy of each layer in each cell.
 *
 * The per-cell term of the kinetic energy sums in MOM6's write_energy (tmp1
 * before the reproducing_sum for KE).
 *
 * @param bx       The cells and layers to fill (is:ie, js:je, 1:nz).
 * @param KE       Output: the kinetic energy of each layer in each cell [R Z L4 T-2 ~> J].
 * @param h        Layer thicknesses [H ~> m or kg m-2].
 * @param u        The zonal velocity [L T-1 ~> m s-1]; I-1 and I are read for cell i.
 * @param v        The meridional velocity [L T-1 ~> m s-1]; J-1 and J are read for cell j.
 * @param mask2dT  0 for land points and 1 for ocean points on the h-grid [nondim].
 * @param areaT    The area of an h-cell [L2 ~> m2].
 * @param H_to_RZ  The conversion from thickness units to mass per area [R Z H-1 ~> kg m-3 or 1].
 */
void sum_output_KE(const Box& bx,
                   Array4<Real>       const& KE,
                   Array4<const Real> const& h,
                   Array4<const Real> const& u,
                   Array4<const Real> const& v,
                   Array4<const Real> const& mask2dT,
                   Array4<const Real> const& areaT,
                   const Real H_to_RZ);

/**
 * @brief The largest transport-based and linear CFL numbers over the u and v
 *        faces of a box, on this PE only.
 *
 * The CFL loops of MOM6's write_energy, before max_across_PEs.
 *
 * @param bxU      The u faces and layers (Isq:Ieq, js:je, 1:nz).
 * @param bxV      The v faces and layers (is:ie, Jsq:Jeq, 1:nz).
 * @param u        The zonal velocity [L T-1 ~> m s-1].
 * @param v        The meridional velocity [L T-1 ~> m s-1].
 * @param IareaT   1/areaT [L-2 ~> m-2].
 * @param dy_Cu    The unblocked lengths of the u-faces of the h-cell [L ~> m].
 * @param IdxCu    1/dxCu [L-1 ~> m-1].
 * @param dx_Cv    The unblocked lengths of the v-faces of the h-cell [L ~> m].
 * @param IdyCv    1/dyCv [L-1 ~> m-1].
 * @param dt       The baroclinic dynamics time step [T ~> s].
 * @return {max transport CFL, max linear CFL} over the box, at least 0 [nondim].
 */
std::array<Real, 2> sum_output_max_CFL(const Box& bxU,
                                       const Box& bxV,
                                       Array4<const Real> const& u,
                                       Array4<const Real> const& v,
                                       Array4<const Real> const& IareaT,
                                       Array4<const Real> const& dy_Cu,
                                       Array4<const Real> const& IdxCu,
                                       Array4<const Real> const& dx_Cv,
                                       Array4<const Real> const& IdyCv,
                                       const Real dt);

} // namespace MOM
