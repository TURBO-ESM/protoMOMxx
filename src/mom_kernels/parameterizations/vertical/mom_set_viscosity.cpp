// SKILLS: 0.3.3
///
/// @file mom_set_viscosity.cpp
/// @brief Box-level AMReX kernels for the MOM6 set_viscosity module.
///
#include <AMReX.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>

#include <cmath>
#include <string>

#include "mom_set_viscosity.hpp"
#include "mom_eos_wright.hpp"
#include "mom_eos_wright_full.hpp"
#include "mom_eos_wright_red.hpp"

/// @brief Abort with @p msg annotated by the source file and line number.
/// @param msg Message to report before aborting.
#define AMREX_ABORT_LOC(msg) \
	amrex::Abort(std::string(msg) + " [" + __FILE__ + ":" + std::to_string(__LINE__) + "]")

using namespace amrex;
using namespace amrex::literals;

namespace MOM {

///
/// @brief Finds the number of layers in the viscous surface mixed layer at u-points.
///
/// @tparam form       The equation of state to use, or 0 if there is no equation of state
/// @param bx          The u-point columns, in a single layer
/// @param lo          The first index of the columns that are searched for nkml_visc_u
/// @param hi          The last index of the columns that are searched for nkml_visc_u
/// @param nz          The index of the bottom layer
/// @param nkml        The number of layers at the top that should be treated as parts of a
///                    homogeneous region.
/// @param u           The zonal velocity [L T-1 ~> m s-1].
/// @param v           The meridional velocity [L T-1 ~> m s-1].
/// @param h           Layer thicknesses [H ~> m or kg m-2].
/// @param T           Potential temperature [C ~> degC].
/// @param S           Salinity [S ~> ppt].
/// @param p_surf      Ocean surface pressure used in equation of state calculations [R L2 T-2 ~> Pa]
/// @param taux        zonal wind stress [R L Z T-2 ~> Pa]
/// @param tauy        meridional wind stress [R L Z T-2 ~> Pa]
/// @param U_star_2d   The wind friction velocity in thickness-based units [H T-1 ~> m s-1 or kg m-2 s-1]
/// @param mask2d      Land mask at u-points [nondim]
/// @param CoriolisBu  The Coriolis parameter at corner points [T-1 ~> s-1]
/// @param Rlay        The target coordinate value (potential density) in each layer [R ~> kg m-3].
/// @param EOS         Equation of state structure
/// @param dc          The parameters of the Wright equations of state
/// @param CS          The options and parameters read by the set_viscous_ML call tree
/// @param nonBous_ML  If true, use the non-Boussinesq form of some energy and
///                    stratification calculations.
/// @param dt_Rho0     The time step divided by the conversion from the layer
///                    thickness to layer mass [T H Z-1 R-1 ~> s m3 kg-1 or s].
/// @param h_neglect   A thickness that is so small it is usually lost
///                    in roundoff and can be neglected [H ~> m or kg m-2].
/// @param h_tiny      A very small thickness [H ~> m or kg m-2].
/// @param g_H_Rho0    The gravitational acceleration times the conversion from H to m divided
///                    by the mean density [L2 T-2 H-1 R-1 ~> m4 s-2 kg-1 or m7 s-2 kg-2].
/// @param H_to_RZ     A constant that translates thickness units to the units of mass per unit
///                    area [R Z H-1 ~> kg m-3 or 1].
/// @param g_Earth     The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
/// @param nkml_visc   The number of layers in the viscous surface mixed layer at u-points [nondim].
///
template <int form>
void SVML_u(const Box& bx,
            const int lo,
            const int hi,
            const int nz,
            const int nkml,
            Array4<const Real> const& u,
            Array4<const Real> const& v,
            Array4<const Real> const& h,
            Array4<const Real> const& T,
            Array4<const Real> const& S,
            Array4<const Real> const& p_surf,
            Array4<const Real> const& taux,
            Array4<const Real> const& tauy,
            Array4<const Real> const& U_star_2d,
            Array4<const Real> const& mask2d,
            Array4<const Real> const& CoriolisBu,
            Array4<const Real> const& Rlay,
            const EOS_C& EOS,
            const EOS_density_coeffs& dc,
            const ML_opts_CS_C& CS,
            const bool nonBous_ML,
            const Real dt_Rho0,
            const Real h_neglect,
            const Real h_tiny,
            const Real g_H_Rho0,
            const Real H_to_RZ,
            const Real g_Earth,
            Array4<Real>       const& nkml_visc)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        ///   The total thickness of the layers that are within the
        /// surface mixed layer [H ~> m or kg m-2].
        Real htot = 0.0_rt;
        ///   The integrated temperature of layers that are within the
        /// surface mixed layer [H C ~> m degC or kg degC m-2].
        [[maybe_unused]] Real Thtot = 0.0_rt;
        ///   The integrated salt of layers that are within the
        /// surface mixed layer [H S ~> m ppt or kg ppt m-2].
        [[maybe_unused]] Real Shtot = 0.0_rt;
        ///   The integrated density of layers that are within the surface mixed layer
        /// [H R ~> kg m-2 or kg2 m-5].  Rhtot is only used if no
        /// equation of state is used.
        [[maybe_unused]] Real Rhtot = 0.0_rt;
        ///   The depth integrated zonal velocity within the surface
        /// mixed layer [H L T-1 ~> m2 s-1 or kg m-1 s-1].
        Real uhtot = 0.0_rt;
        ///   The depth integrated meridional velocity within the surface
        /// mixed layer [H L T-1 ~> m2 s-1 or kg m-1 s-1].
        Real vhtot = 0.0_rt;
        /// The inverse of a turbulence decay length scale [H-1 ~> m-1 or m2 kg-1].
        Real Idecay_len_TKE = 0.0_rt;
        ///   Partial derivative of the density at the base of layer nkml
        /// (roughly the base of the mixed layer) with temperature [R C-1 ~> kg m-3 degC-1].
        [[maybe_unused]] Real dR_dT = 0.0_rt;
        ///   Partial derivative of the density at the base of layer nkml
        /// (roughly the base of the mixed layer) with salinity [R S-1 ~> kg m-3 ppt-1].
        [[maybe_unused]] Real dR_dS = 0.0_rt;
        ///   Partial derivative of the specific volume at the base of layer nkml
        /// (roughly the base of the mixed layer) with temperature [R-1 C-1 ~> m3 kg-1 degC-1].
        [[maybe_unused]] Real dSpV_dT = 0.0_rt;
        ///   Partial derivative of the specific volume at the base of layer nkml
        /// (roughly the base of the mixed layer) with salinity [R-1 S-1 ~> m3 kg-1 ppt-1].
        [[maybe_unused]] Real dSpV_dS = 0.0_rt;
        /// The k-index of the deepest layer yet found
        /// that has more than h_tiny thickness and will be in the
        /// viscous mixed layer.
        int k_massive = 0;
        bool do_i;

        if (mask2d(i,j,0) < 0.5_rt) {
            do_i = false ; nkml_visc(i,j,0) = nkml;
        } else {
            do_i = true;
            k_massive = nkml;
            Thtot = 0.0_rt ; Shtot = 0.0_rt ; Rhtot = 0.0_rt;
            uhtot = dt_Rho0 * taux(i,j,0);
            vhtot = 0.25_rt * dt_Rho0 * ((tauy(i,j,0) + tauy(i+1,j-1,0)) +
                                          (tauy(i,j-1,0) + tauy(i+1,j,0)));

            /// The absolute value of f averaged to velocity points [T-1 ~> s-1].
            Real absf;
            if (CS.omega_frac >= 1.0_rt) { absf = 2.0_rt*CS.omega ; } else {
                absf = 0.5_rt*(std::abs(CoriolisBu(i,j,0)) + std::abs(CoriolisBu(i,j-1,0)));
                if (CS.omega_frac > 0.0_rt)
                    absf = std::sqrt(CS.omega_frac*4.0_rt*(CS.omega*CS.omega) + (1.0_rt-CS.omega_frac)*(absf*absf));
            }
            /// The friction velocity at velocity points [H T-1 ~> m s-1 or kg m-2 s-1].
            const Real U_star = amrex::max(CS.ustar_min, 0.5_rt*(U_star_2d(i,j,0) + U_star_2d(i+1,j,0)));
            Idecay_len_TKE = (absf / U_star) * CS.TKE_decay;
        }
        /// True if this column is among those searched for nkml_visc
        const bool in_search = (i >= lo) && (i <= hi);

        if (do_i) {
            for (int k = 0; k <= nz; ++k) {
                if (k+1 > nkml) {
                    if constexpr (form != 0) {
                        if ((k+1 == nkml+1) && in_search) {
                            // Find dRho/dT and dRho_dS.
                            /// The pressure at which dR_dT and dR_dS are evaluated [R L2 T-2 ~> Pa].
                            Real press = (H_to_RZ*g_Earth) * htot;
                            if (p_surf.p != nullptr) press = press + 0.5_rt*(p_surf(i,j,0)+p_surf(i+1,j,0));
                            const int k2 = amrex::max(1,nkml) - 1;
                            /// 1 / 2*hlay [H-1 ~> m-1 or m2 kg-1].
                            const Real I_2hlay_EOS = 1.0_rt / (h(i,j,k2) + h(i+1,j,k2) + h_neglect);
                            /// The potential temperature at which dR_dT and dR_dS are evaluated [C ~> degC]
                            const Real T_EOS = ((h(i,j,k2)*T(i,j,k2)) + (h(i+1,j,k2)*T(i+1,j,k2))) * I_2hlay_EOS;
                            /// The salinity at which dR_dT and dR_dS are evaluated [S ~> ppt].
                            const Real S_EOS = ((h(i,j,k2)*S(i,j,k2)) + (h(i+1,j,k2)*S(i+1,j,k2))) * I_2hlay_EOS;
                            calculate_density_derivs_point<form>(T_EOS, S_EOS, press, dR_dT, dR_dS, EOS, dc);
                            if (nonBous_ML) {
                                calculate_spec_vol_derivs_point<form>(T_EOS, S_EOS, press, dSpV_dT, dSpV_dS, EOS, dc);
                            }
                        }
                    }

                    /// The layer thickness at velocity points [H ~> m or kg m-2].
                    const Real hlay = 0.5_rt*(h(i,j,k) + h(i+1,j,k));
                    if (hlay > h_tiny) { // Only consider non-vanished layers.
                        /// 1 / 2*hlay [H-1 ~> m-1 or m2 kg-1].
                        const Real I_2hlay = 1.0_rt / (h(i,j,k) + h(i+1,j,k));
                        /// The meridional velocity at a zonal velocity point [L T-1 ~> m s-1].
                        const Real v_at_u = 0.5_rt * ((h(i,j,k)   * (v(i,j,k) + v(i,j-1,k))) +
                                                      (h(i+1,j,k) * (v(i+1,j,k) + v(i+1,j-1,k)))) * I_2hlay;
                        /// The squared magnitude of the difference between the velocity
                        /// integrated through the mixed layer and the velocity of the
                        /// interior layer layer times the depth of the mixed layer
                        /// [H2 L2 T-2 ~> m4 s-2 or kg2 m-2 s-2].
                        const Real Uh2 = (uhtot - htot*u(i,j,k))*(uhtot - htot*u(i,j,k)) +
                                         (vhtot - htot*v_at_u)*(vhtot - htot*v_at_u);

                        ///   The mixed-layer internal gravity wave speed squared, based
                        /// on the mixed layer thickness and density difference across
                        /// the base of the mixed layer [L2 T-2 ~> m2 s-2].
                        Real gHprime;
                        if constexpr (form != 0) {
                            /// The layer temperature at velocity points [C ~> degC].
                            const Real T_lay = ((h(i,j,k)*T(i,j,k)) + (h(i+1,j,k)*T(i+1,j,k))) * I_2hlay;
                            /// The layer salinity at velocity points [S ~> ppt].
                            const Real S_lay = ((h(i,j,k)*S(i,j,k)) + (h(i+1,j,k)*S(i+1,j,k))) * I_2hlay;
                            if (nonBous_ML) {
                                gHprime = (g_Earth * H_to_RZ) * (dSpV_dT * (Thtot - T_lay*htot) +
                                                                 dSpV_dS * (Shtot - S_lay*htot));
                            } else {
                                gHprime = g_H_Rho0 * (dR_dT * (T_lay*htot - Thtot) +
                                                      dR_dS * (S_lay*htot - Shtot));
                            }
                        } else {
                            gHprime = g_H_Rho0 * (Rlay(k,0,0)*htot - Rhtot);
                        }

                        if (gHprime > 0.0_rt) {
                            /// The bulk Richardson number below which water is in the
                            /// viscous mixed layer, including reduction for turbulent decay [nondim]
                            const Real RiBulk = CS.bulk_Ri_ML * std::exp(-htot * Idecay_len_TKE);
                            if (RiBulk * Uh2 <= (htot*htot) * gHprime) {
                                nkml_visc(i,j,0) = Real(k_massive);
                                do_i = false;
                            } else if (RiBulk * Uh2 <= ((htot + hlay)*(htot + hlay)) * gHprime) {
                                nkml_visc(i,j,0) = Real(k) +
                                    ( std::sqrt(RiBulk * Uh2 / gHprime) - htot ) / hlay;
                                do_i = false;
                            }
                        }
                        k_massive = k+1;
                    } // hlay > h_tiny

                    if (!do_i) break; // This column is done.
                }

                if (in_search) {
                    htot = htot + 0.5_rt * (h(i,j,k) + h(i+1,j,k));
                    uhtot = uhtot + 0.5_rt * (h(i,j,k) + h(i+1,j,k)) * u(i,j,k);
                    vhtot = vhtot + 0.25_rt * ((h(i,j,k) * (v(i,j,k) + v(i,j-1,k))) +
                                               (h(i+1,j,k) * (v(i+1,j,k) + v(i+1,j-1,k))));
                    if constexpr (form != 0) {
                        Thtot = Thtot + 0.5_rt * ((h(i,j,k)*T(i,j,k)) + (h(i+1,j,k)*T(i+1,j,k)));
                        Shtot = Shtot + 0.5_rt * ((h(i,j,k)*S(i,j,k)) + (h(i+1,j,k)*S(i+1,j,k)));
                    } else {
                        Rhtot = Rhtot + 0.5_rt * (h(i,j,k) + h(i+1,j,k)) * Rlay(k,0,0);
                    }
                }
            }
        }

        if (do_i && in_search) {
            nkml_visc(i,j,0) = k_massive;
        }
    });
}

///
/// @brief Finds the number of layers in the viscous surface mixed layer at v-points.
///
/// @tparam form       The equation of state to use, or 0 if there is no equation of state
/// @param bx          The v-point columns, in a single layer
/// @param lo          The first index of the columns that are searched for nkml_visc_v
/// @param hi          The last index of the columns that are searched for nkml_visc_v
/// @param nz          The index of the bottom layer
/// @param nkml        The number of layers at the top that should be treated as parts of a
///                    homogeneous region.
/// @param u           The zonal velocity [L T-1 ~> m s-1].
/// @param v           The meridional velocity [L T-1 ~> m s-1].
/// @param h           Layer thicknesses [H ~> m or kg m-2].
/// @param T           Potential temperature [C ~> degC].
/// @param S           Salinity [S ~> ppt].
/// @param p_surf      Ocean surface pressure used in equation of state calculations [R L2 T-2 ~> Pa]
/// @param taux        zonal wind stress [R L Z T-2 ~> Pa]
/// @param tauy        meridional wind stress [R L Z T-2 ~> Pa]
/// @param U_star_2d   The wind friction velocity in thickness-based units [H T-1 ~> m s-1 or kg m-2 s-1]
/// @param mask2d      Land mask at v-points [nondim]
/// @param CoriolisBu  The Coriolis parameter at corner points [T-1 ~> s-1]
/// @param Rlay        The target coordinate value (potential density) in each layer [R ~> kg m-3].
/// @param EOS         Equation of state structure
/// @param dc          The parameters of the Wright equations of state
/// @param CS          The options and parameters read by the set_viscous_ML call tree
/// @param nonBous_ML  If true, use the non-Boussinesq form of some energy and
///                    stratification calculations.
/// @param dt_Rho0     The time step divided by the conversion from the layer
///                    thickness to layer mass [T H Z-1 R-1 ~> s m3 kg-1 or s].
/// @param h_neglect   A thickness that is so small it is usually lost
///                    in roundoff and can be neglected [H ~> m or kg m-2].
/// @param h_tiny      A very small thickness [H ~> m or kg m-2].
/// @param g_H_Rho0    The gravitational acceleration times the conversion from H to m divided
///                    by the mean density [L2 T-2 H-1 R-1 ~> m4 s-2 kg-1 or m7 s-2 kg-2].
/// @param H_to_RZ     A constant that translates thickness units to the units of mass per unit
///                    area [R Z H-1 ~> kg m-3 or 1].
/// @param g_Earth     The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
/// @param nkml_visc   The number of layers in the viscous surface mixed layer at v-points [nondim].
///
template <int form>
void SVML_v(const Box& bx,
            const int lo,
            const int hi,
            const int nz,
            const int nkml,
            Array4<const Real> const& u,
            Array4<const Real> const& v,
            Array4<const Real> const& h,
            Array4<const Real> const& T,
            Array4<const Real> const& S,
            Array4<const Real> const& p_surf,
            Array4<const Real> const& taux,
            Array4<const Real> const& tauy,
            Array4<const Real> const& U_star_2d,
            Array4<const Real> const& mask2d,
            Array4<const Real> const& CoriolisBu,
            Array4<const Real> const& Rlay,
            const EOS_C& EOS,
            const EOS_density_coeffs& dc,
            const ML_opts_CS_C& CS,
            const bool nonBous_ML,
            const Real dt_Rho0,
            const Real h_neglect,
            const Real h_tiny,
            const Real g_H_Rho0,
            const Real H_to_RZ,
            const Real g_Earth,
            Array4<Real>       const& nkml_visc)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        ///   The total thickness of the layers that are within the
        /// surface mixed layer [H ~> m or kg m-2].
        Real htot = 0.0_rt;
        ///   The integrated temperature of layers that are within the
        /// surface mixed layer [H C ~> m degC or kg degC m-2].
        [[maybe_unused]] Real Thtot = 0.0_rt;
        ///   The integrated salt of layers that are within the
        /// surface mixed layer [H S ~> m ppt or kg ppt m-2].
        [[maybe_unused]] Real Shtot = 0.0_rt;
        ///   The integrated density of layers that are within the surface mixed layer
        /// [H R ~> kg m-2 or kg2 m-5].  Rhtot is only used if no
        /// equation of state is used.
        [[maybe_unused]] Real Rhtot = 0.0_rt;
        ///   The depth integrated zonal velocity within the surface
        /// mixed layer [H L T-1 ~> m2 s-1 or kg m-1 s-1].
        Real uhtot = 0.0_rt;
        ///   The depth integrated meridional velocity within the surface
        /// mixed layer [H L T-1 ~> m2 s-1 or kg m-1 s-1].
        Real vhtot = 0.0_rt;
        /// The inverse of a turbulence decay length scale [H-1 ~> m-1 or m2 kg-1].
        Real Idecay_len_TKE = 0.0_rt;
        ///   Partial derivative of the density at the base of layer nkml
        /// (roughly the base of the mixed layer) with temperature [R C-1 ~> kg m-3 degC-1].
        [[maybe_unused]] Real dR_dT = 0.0_rt;
        ///   Partial derivative of the density at the base of layer nkml
        /// (roughly the base of the mixed layer) with salinity [R S-1 ~> kg m-3 ppt-1].
        [[maybe_unused]] Real dR_dS = 0.0_rt;
        ///   Partial derivative of the specific volume at the base of layer nkml
        /// (roughly the base of the mixed layer) with temperature [R-1 C-1 ~> m3 kg-1 degC-1].
        [[maybe_unused]] Real dSpV_dT = 0.0_rt;
        ///   Partial derivative of the specific volume at the base of layer nkml
        /// (roughly the base of the mixed layer) with salinity [R-1 S-1 ~> m3 kg-1 ppt-1].
        [[maybe_unused]] Real dSpV_dS = 0.0_rt;
        /// The k-index of the deepest layer yet found
        /// that has more than h_tiny thickness and will be in the
        /// viscous mixed layer.
        int k_massive = 0;
        bool do_i;

        if (mask2d(i,j,0) < 0.5_rt) {
            do_i = false ; nkml_visc(i,j,0) = nkml;
        } else {
            do_i = true;
            k_massive = nkml;
            Thtot = 0.0_rt ; Shtot = 0.0_rt ; Rhtot = 0.0_rt;
            vhtot = dt_Rho0 * tauy(i,j,0);
            uhtot = 0.25_rt * dt_Rho0 * ((taux(i,j,0) + taux(i-1,j+1,0)) +
                                          (taux(i-1,j,0) + taux(i,j+1,0)));

            /// The absolute value of f averaged to velocity points [T-1 ~> s-1].
            Real absf;
            if (CS.omega_frac >= 1.0_rt) { absf = 2.0_rt*CS.omega ; } else {
                absf = 0.5_rt*(std::abs(CoriolisBu(i-1,j,0)) + std::abs(CoriolisBu(i,j,0)));
                if (CS.omega_frac > 0.0_rt)
                    absf = std::sqrt(CS.omega_frac*4.0_rt*(CS.omega*CS.omega) + (1.0_rt-CS.omega_frac)*(absf*absf));
            }
            /// The friction velocity at velocity points [H T-1 ~> m s-1 or kg m-2 s-1].
            const Real U_star = amrex::max(CS.ustar_min, 0.5_rt*(U_star_2d(i,j,0) + U_star_2d(i,j+1,0)));
            Idecay_len_TKE = (absf / U_star) * CS.TKE_decay;
        }
        /// True if this column is among those searched for nkml_visc
        const bool in_search = (i >= lo) && (i <= hi);

        if (do_i) {
            for (int k = 0; k <= nz; ++k) {
                if (k+1 > nkml) {
                    if constexpr (form != 0) {
                        if ((k+1 == nkml+1) && in_search) {
                            // Find dRho/dT and dRho_dS.
                            /// The pressure at which dR_dT and dR_dS are evaluated [R L2 T-2 ~> Pa].
                            Real press = (H_to_RZ*g_Earth) * htot;
                            if (p_surf.p != nullptr) press = press + 0.5_rt*(p_surf(i,j,0)+p_surf(i,j+1,0));
                            const int k2 = amrex::max(1,nkml) - 1;
                            /// 1 / 2*hlay [H-1 ~> m-1 or m2 kg-1].
                            const Real I_2hlay_EOS = 1.0_rt / (h(i,j,k2) + h(i,j+1,k2) + h_neglect);
                            /// The potential temperature at which dR_dT and dR_dS are evaluated [C ~> degC]
                            const Real T_EOS = ((h(i,j,k2)*T(i,j,k2)) + (h(i,j+1,k2)*T(i,j+1,k2))) * I_2hlay_EOS;
                            /// The salinity at which dR_dT and dR_dS are evaluated [S ~> ppt].
                            const Real S_EOS = ((h(i,j,k2)*S(i,j,k2)) + (h(i,j+1,k2)*S(i,j+1,k2))) * I_2hlay_EOS;
                            calculate_density_derivs_point<form>(T_EOS, S_EOS, press, dR_dT, dR_dS, EOS, dc);
                            if (nonBous_ML) {
                                calculate_spec_vol_derivs_point<form>(T_EOS, S_EOS, press, dSpV_dT, dSpV_dS, EOS, dc);
                            }
                        }
                    }

                    /// The layer thickness at velocity points [H ~> m or kg m-2].
                    const Real hlay = 0.5_rt*(h(i,j,k) + h(i,j+1,k));
                    if (hlay > h_tiny) { // Only consider non-vanished layers.
                        /// 1 / 2*hlay [H-1 ~> m-1 or m2 kg-1].
                        const Real I_2hlay = 1.0_rt / (h(i,j,k) + h(i,j+1,k));
                        /// The zonal velocity at a meridional velocity point [L T-1 ~> m s-1].
                        const Real u_at_v = 0.5_rt * ((h(i,j,k)   * (u(i-1,j,k)   + u(i,j,k))) +
                                                      (h(i,j+1,k) * (u(i-1,j+1,k) + u(i,j+1,k)))) * I_2hlay;
                        /// The squared magnitude of the difference between the velocity
                        /// integrated through the mixed layer and the velocity of the
                        /// interior layer layer times the depth of the mixed layer
                        /// [H2 L2 T-2 ~> m4 s-2 or kg2 m-2 s-2].
                        const Real Uh2 = (vhtot - htot*v(i,j,k))*(vhtot - htot*v(i,j,k)) +
                                         (uhtot - htot*u_at_v)*(uhtot - htot*u_at_v);

                        ///   The mixed-layer internal gravity wave speed squared, based
                        /// on the mixed layer thickness and density difference across
                        /// the base of the mixed layer [L2 T-2 ~> m2 s-2].
                        Real gHprime;
                        if constexpr (form != 0) {
                            /// The layer temperature at velocity points [C ~> degC].
                            const Real T_lay = ((h(i,j,k)*T(i,j,k)) + (h(i,j+1,k)*T(i,j+1,k))) * I_2hlay;
                            /// The layer salinity at velocity points [S ~> ppt].
                            const Real S_lay = ((h(i,j,k)*S(i,j,k)) + (h(i,j+1,k)*S(i,j+1,k))) * I_2hlay;
                            if (nonBous_ML) {
                                gHprime = (g_Earth * H_to_RZ) * (dSpV_dT * (Thtot - T_lay*htot) +
                                                                 dSpV_dS * (Shtot - S_lay*htot));
                            } else {
                                gHprime = g_H_Rho0 * (dR_dT * (T_lay*htot - Thtot) +
                                                      dR_dS * (S_lay*htot - Shtot));
                            }
                        } else {
                            gHprime = g_H_Rho0 * (Rlay(k,0,0)*htot - Rhtot);
                        }

                        if (gHprime > 0.0_rt) {
                            /// The bulk Richardson number below which water is in the
                            /// viscous mixed layer, including reduction for turbulent decay [nondim]
                            const Real RiBulk = CS.bulk_Ri_ML * std::exp(-htot * Idecay_len_TKE);
                            if (RiBulk * Uh2 <= (htot*htot) * gHprime) {
                                nkml_visc(i,j,0) = Real(k_massive);
                                do_i = false;
                            } else if (RiBulk * Uh2 <= ((htot + hlay)*(htot + hlay)) * gHprime) {
                                nkml_visc(i,j,0) = Real(k) +
                                    ( std::sqrt(RiBulk * Uh2 / gHprime) - htot ) / hlay;
                                do_i = false;
                            }
                        }
                        k_massive = k+1;
                    } // hlay > h_tiny

                    if (!do_i) break; // This column is done.
                }

                if (in_search) {
                    htot = htot + 0.5_rt * (h(i,j,k) + h(i,j+1,k));
                    vhtot = vhtot + 0.5_rt * (h(i,j,k) + h(i,j+1,k)) * v(i,j,k);
                    uhtot = uhtot + 0.25_rt * ((h(i,j,k) * (u(i-1,j,k) + u(i,j,k))) +
                                               (h(i,j+1,k) * (u(i-1,j+1,k) + u(i,j+1,k))));
                    if constexpr (form != 0) {
                        Thtot = Thtot + 0.5_rt * ((h(i,j,k)*T(i,j,k)) + (h(i,j+1,k)*T(i,j+1,k)));
                        Shtot = Shtot + 0.5_rt * ((h(i,j,k)*S(i,j,k)) + (h(i,j+1,k)*S(i,j+1,k)));
                    } else {
                        Rhtot = Rhtot + 0.5_rt * (h(i,j,k) + h(i,j+1,k)) * Rlay(k,0,0);
                    }
                }
            }
        }

        if (do_i && in_search) {
            nkml_visc(i,j,0) = k_massive;
        }
    });
}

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
                       Array4<const Real> const& Rlay)
{
    BL_PROFILE("set_viscous_ML_TR");

    /// The index of the bottom layer
    const int nz = bxH0.bigEnd(2);
    const int is = bxH0.smallEnd(0) ; const int ie = bxH0.bigEnd(0);
    const int js = bxH0.smallEnd(1) ; const int je = bxH0.bigEnd(1);
    const int Isq = bxH0.smallEnd(0)-1 ; const int Ieq = bxQ0.bigEnd(0);
    const int Jsq = bxH0.smallEnd(1)-1 ; const int Jeq = bxQ0.bigEnd(1);
    /// u points [isc-1:iec, jsc:jec, 1:nz]: the u-point columns searched for nkml_visc_u
    const Box bxUnkml = amrex::growLo(bxH0, 0, 1);

    /// If true, density is calculated from T & S using an equation of state.
    const bool use_EOS = (EOS.form_of_EOS != 0);
    /// If true, use the non-Boussinesq form of some energy and
    /// stratification calculations.
    const bool nonBous_ML = (SpV_avg.p != nullptr);
    /// The time step divided by the conversion from the layer
    /// thickness to layer mass [T H Z-1 R-1 ~> s m3 kg-1 or s].
    const Real dt_Rho0 = dt / H_to_RZ;
    /// A thickness that is so small it is usually lost
    /// in roundoff and can be neglected [H ~> m or kg m-2].
    const Real h_neglect = H_subroundoff;
    /// A very small thickness [H ~> m or kg m-2]. Layers that are less than
    /// h_tiny can not be the deepest in the viscous mixed layer.
    const Real h_tiny = 2.0_rt*Angstrom_H + h_neglect;
    ///   The gravitational acceleration times the conversion from H to m divided
    /// by the mean density [L2 T-2 H-1 R-1 ~> m4 s-2 kg-1 or m7 s-2 kg-2].
    const Real g_H_Rho0 = (g_Earth*H_to_Z) / (Rho0);

    /// The parameters of the Wright equations of state
    EOS_density_coeffs dc;
    dc.wright      = eos_wright_coeffs();
    dc.wright_full = eos_wright_full_coeffs();
    dc.wright_red  = eos_wright_red_coeffs();

    if (CS.dynamic_viscous_ML) {
        const Box u_2d(IntVect(Isq, js, 0), IntVect(Ieq, je, 0));
        const Box v_2d(IntVect(is, Jsq, 0), IntVect(ie, Jeq, 0));

        // u-point loop
        if (use_EOS) {
            dispatch_EOS_form("set_viscous_ML_TR", EOS.form_of_EOS, false, [&](auto form_c, auto)
            {
                constexpr int form = decltype(form_c)::value;
                SVML_u<form>(u_2d, bxUnkml.smallEnd(0), bxUnkml.bigEnd(0), nz, nkml, u, v, h, T, S, p_surf, taux,
                             tauy, U_star_2d, mask2dCu, CoriolisBu, Rlay, EOS, dc, CS, nonBous_ML, dt_Rho0, h_neglect,
                             h_tiny, g_H_Rho0, H_to_RZ, g_Earth, nkml_visc_u);
            });
        } else {
            SVML_u<0>(u_2d, bxUnkml.smallEnd(0), bxUnkml.bigEnd(0), nz, nkml, u, v, h, T, S, p_surf, taux, tauy,
                      U_star_2d, mask2dCu, CoriolisBu, Rlay, EOS, dc, CS, nonBous_ML, dt_Rho0, h_neglect, h_tiny,
                      g_H_Rho0, H_to_RZ, g_Earth, nkml_visc_u);
        }

        // v-point loop
        if (use_EOS) {
            dispatch_EOS_form("set_viscous_ML_TR", EOS.form_of_EOS, false, [&](auto form_c, auto)
            {
                constexpr int form = decltype(form_c)::value;
                SVML_v<form>(v_2d, bxH0.smallEnd(0), bxH0.bigEnd(0), nz, nkml, u, v, h, T, S, p_surf, taux,
                             tauy, U_star_2d, mask2dCv, CoriolisBu, Rlay, EOS, dc, CS, nonBous_ML, dt_Rho0, h_neglect,
                             h_tiny, g_H_Rho0, H_to_RZ, g_Earth, nkml_visc_v);
            });
        } else {
            SVML_v<0>(v_2d, bxH0.smallEnd(0), bxH0.bigEnd(0), nz, nkml, u, v, h, T, S, p_surf, taux, tauy,
                      U_star_2d, mask2dCv, CoriolisBu, Rlay, EOS, dc, CS, nonBous_ML, dt_Rho0, h_neglect, h_tiny,
                      g_H_Rho0, H_to_RZ, g_Earth, nkml_visc_v);
        }
    } // dynamic_viscous_ML
}

/// @brief The arrays read and written by the stages of set_viscous_BBL_TR.
struct SVBBL_arrays {
    Array4<const Real> u;                ///< The zonal velocity [L T-1 ~> m s-1].
    Array4<const Real> v;                ///< The meridional velocity [L T-1 ~> m s-1].
    Array4<const Real> h;                ///< Layer thicknesses [H ~> m or kg m-2].
    Array4<const Real> dz;               ///< Height change across layers [Z ~> m]
    Array4<const Real> T;                ///< Potential temperature [C ~> degC].
    Array4<const Real> S;                ///< Salinity [S ~> ppt].
    Array4<const Real> p_surf;           ///< The ocean surface pressure [R L2 T-2 ~> Pa]
    Array4<const Real> SpV_avg;          ///< The layer averaged in situ specific volume [R-1 ~> m3 kg-1]
    Array4<Real> Ray_u;                  ///< The Rayleigh drag velocity at u-points [H T-1 ~> m s-1 or Pa s m-1]
    Array4<Real> Ray_v;                  ///< The Rayleigh drag velocity at v-points [H T-1 ~> m s-1 or Pa s m-1]
    Array4<Real> bbl_thick_u;            ///< The bottom boundary layer thickness at u-points [Z ~> m]
    Array4<Real> bbl_thick_v;            ///< The bottom boundary layer thickness at v-points [Z ~> m]
    Array4<Real> kv_bbl_u;               ///< The bottom boundary layer viscosity at u-points
                                         ///< [H Z T-1 ~> m2 s-1 or Pa s]
    Array4<Real> kv_bbl_v;               ///< The bottom boundary layer viscosity at v-points
                                         ///< [H Z T-1 ~> m2 s-1 or Pa s]
    Array4<const Real> CoriolisBu;       ///< The Coriolis parameter at corner points [T-1 ~> s-1]
    Array4<const Real> mask2dCu;         ///< Land mask at u-points [nondim]
    Array4<const Real> mask2dCv;         ///< Land mask at v-points [nondim]
    Array4<const Real> mask2dT;          ///< Land mask at tracer points [nondim]
    Array4<const Real> dx_Cv;            ///< The unblocked lengths of the v-faces [L ~> m]
    Array4<const Real> dy_Cu;            ///< The unblocked lengths of the u-faces [L ~> m]
    Array4<const Real> cdrag_u;          ///< The spatially varying quadratic drag coefficient at u-points [nondim]
    Array4<const Real> cdrag_v;          ///< The spatially varying quadratic drag coefficient at v-points [nondim]
    Array4<const Real> tideamp;          ///< RMS tidal amplitude at h points [Z T-1 ~> m s-1]
    Array4<const Real> Rlay;             ///< The target coordinate value (potential density) in each layer
                                         ///< [R ~> kg m-3]
    Array4<Real> bbl_u;                  ///< BBL mean U current [L T-1 ~> m s-1]
    Array4<Real> bbl_v;                  ///< BBL mean V current [L T-1 ~> m s-1]
    Array4<const Real> por_face_areaU;   ///< fractional open area of U-faces [nondim]
    Array4<const Real> por_face_areaV;   ///< fractional open area of V-faces [nondim]
    Array4<const Real> por_layer_widthU; ///< fractional open width of U-faces [nondim]
    Array4<const Real> por_layer_widthV; ///< fractional open width of V-faces [nondim]
    Array4<Real> D_u;                    ///< Bottom depth linearly interpolated to u points [Z ~> m].
    Array4<Real> mask_u;                 ///< A mask that disables any contributions from u points that
                                         ///< are land or past open boundary conditions [nondim], 0 or 1.
    Array4<Real> D_v;                    ///< Bottom depth linearly interpolated to v points [Z ~> m].
    Array4<Real> mask_v;                 ///< A mask that disables any contributions from v points that
                                         ///< are land or past open boundary conditions [nondim], 0 or 1.
    Array4<Real> Rml;                    ///< The mixed layer coordinate density [R ~> kg m-3].
    Array4<Real> h_at_vel;               ///< Layer thickness at a velocity point, using an upwind-biased
                                         ///< second order accurate estimate based on the previous velocity
                                         ///< direction [H ~> m or kg m-2].
    Array4<Real> h_vel;                  ///< Arithmetic mean of the layer thicknesses adjacent to a
                                         ///< velocity point [H ~> m or kg m-2].
    Array4<Real> dz_at_vel;              ///< Vertical extent of a layer, using an upwind-biased
                                         ///< second order accurate estimate based on the previous velocity
                                         ///< direction [Z ~> m].
    Array4<Real> dz_vel;                 ///< Arithmetic mean of the difference in across the layers adjacent
                                         ///< to a velocity point [Z ~> m].
    Array4<Real> T_vel;                  ///< Arithmetic mean of the layer temperatures adjacent to a
                                         ///< velocity point [C ~> degC].
    Array4<Real> S_vel;                  ///< Arithmetic mean of the layer salinities adjacent to a
                                         ///< velocity point [S ~> ppt].
    Array4<Real> SpV_vel;                ///< Arithmetic mean of the layer averaged specific volumes adjacent to a
                                         ///< velocity point [R-1 ~> m3 kg-1].
    Array4<Real> Rml_vel;                ///< Arithmetic mean of the layer coordinate densities adjacent
                                         ///< to a velocity point [R ~> kg m-3].
    Array4<Real> ustar;                  ///< The bottom friction velocity [H T-1 ~> m s-1 or kg m-2 s-1].
    Array4<Real> T_EOS;                  ///< The temperature used to calculate the partial derivatives
                                         ///< of density with T and S [C ~> degC].
    Array4<Real> S_EOS;                  ///< The salinity used to calculate the partial derivatives
                                         ///< of density with T and S [S ~> ppt].
    Array4<Real> dR_dT;                  ///< Partial derivative of the density in the bottom boundary
                                         ///< layer with temperature [R C-1 ~> kg m-3 degC-1].
    Array4<Real> dR_dS;                  ///< Partial derivative of the density in the bottom boundary
                                         ///< layer with salinity [R S-1 ~> kg m-3 ppt-1].
    Array4<Real> press;                  ///< The pressure at which dR_dT and dR_dS are evaluated [R L2 T-2 ~> Pa].
    Array4<Real> umag_avg;               ///< The average magnitude of velocities in the bottom boundary layer
                                         ///< [L T-1 ~> m s-1].
    Array4<Real> h_bbl_drag;             ///< The thickness over which to apply drag as a body force
                                         ///< [H ~> m or kg m-2].
    Array4<Real> dz_bbl_drag;            ///< The vertical height over which to apply drag as a body force [Z ~> m].
    Array4<Real> u2_bg;                  ///< The square of an assumed background velocity, for calculating the
                                         ///< mean magnitude near the bottom for use in the quadratic bottom drag
                                         ///< [L2 T-2 ~> m2 s-2].
    Array4<Real> vol_below;              ///< The volume below each interface, normalized by the full
                                         ///< horizontal area of a velocity cell [Z ~> m].
    Array4<Real> L;                      ///< The fraction of the full cell width that is open at
                                         ///< the depth of each interface [nondim].
    Array4<Real> L_trig;                 ///< The fraction of the full cell width that is open at
                                         ///< the depth of each interface from trigonometric expressions [nondim].
    Array4<Real> vol_err_trig;           ///< The error in the volume below based on L_trig [Z ~> m]
    Array4<Real> vol_err_iter;           ///< The error in the volume below based on L_iter [Z ~> m]
};

/// @brief The scalars read by the stages of set_viscous_BBL_TR.
struct SVBBL_scalars {
    int  nz;                 ///< The index of the bottom layer
    int  nkmb;               ///< The number of layers at the top where the density does not track any
                             ///< target density.
    int  nkml;               ///< The number of layers at the top that should be treated as parts of a
                             ///< homogeneous region.
    int  K2;                 ///< The index of the shallowest interior layer whose target density is used
    bool use_BBL_EOS;        ///< If true, use the equation of state in determining the BBL properties.
    bool use_SpV;            ///< If true, the layer averaged in situ specific volume is in use.
    bool debug;              ///< If true, write verbose checksums for debugging purposes.
    Real h_neglect;          ///< A thickness that is so small it is usually lost
                             ///< in roundoff and can be neglected [H ~> m or kg m-2].
    Real dz_neglect;         ///< A vertical distance that is so small it is usually lost
                             ///< in roundoff and can be neglected [Z ~> m].
    Real Angstrom_H;         ///< A one-Angstrom thickness in the model thickness units [H ~> m or kg m-2].
    Real Angstrom_Z;         ///< A one-Angstrom thickness in the model depth units [Z ~> m].
    Real dZ_subroundoff;     ///< A thickness in height units that is so small that it can be added to a
                             ///< vertical distance of Angstrom_Z or 1e-17 m without changing it at the
                             ///< bit level [Z ~> m].
    Real H_to_RZ;            ///< A constant that translates thickness units to the units of mass per
                             ///< unit area [R Z H-1 ~> kg m-3 or 1].
    Real RZ_to_H;            ///< A constant that translates mass per unit area units to thickness units
                             ///< [H R-1 Z-1 ~> m3 kg-2 or 1].
    Real m_to_H;             ///< A constant that translates distances in m to the units of thickness
                             ///< [H m-1 ~> 1 or kg m-3].
    Real g_Earth;            ///< The gravitational acceleration [L2 Z-1 T-2 ~> m s-2].
    Real L_to_m;             ///< A constant that translates lengths in the units of horizontal lengths to
                             ///< meters [m L-1 ~> 1]
    Real L_to_Z;             ///< Convert lateral lengths to vertical distances [Z L-1 ~> 1]
    Real Z_to_m;             ///< A constant that translates distances in the units of depth to meters
                             ///< [m Z-1 ~> 1]
    Real Rho0x400_G;         ///< 400*Rho0/G_Earth, times unit conversion factors
                             ///< [R T2 H-1 ~> kg s2 m-4 or s2 m-1].
                             ///< The 400 is a constant proposed by Killworth and Edwards, 1999.
    Real tideampfac2_x_0p5;  ///< tideampfac2 multiplied by the c-grid averaging factor of 0.5
    Real cdrag_sqrt;         ///< Square root of the drag coefficient [nondim].
    Real cdrag_sqrt_H;       ///< Square root of the drag coefficient, times a unit conversion factor
                             ///< from lateral lengths to layer thicknesses [H L-1 ~> nondim or kg m-3].
    Real cdrag_sqrt_H_RL;    ///< Square root of the drag coefficient, times a unit conversion factor from
                             ///< density times lateral lengths to layer thicknesses [H L-1 R-1 ~> m3 kg-1 or nondim]
    Real cdrag_L_to_H;       ///< The drag coefficient times conversion factors from lateral
                             ///< distance to thickness units [H L-1 ~> nondim or kg m-3]
    Real cdrag_RL_to_H;      ///< The drag coefficient times conversion factors from density times lateral
                             ///< distance to thickness units [H L-1 R-1 ~> m3 kg-1 or nondim]
    Real BBL_thick_max;      ///< A huge upper bound on the boundary layer thickness [Z ~> m].
};

///
/// @brief Calculates the mixed layer coordinate density.
///
/// @tparam form  The equation of state to use
/// @param bx     The h-points of the reference pressure, in a single layer
/// @param nkmb   The number of layers at the top where the density does not track any target density.
/// @param T      Potential temperature [C ~> degC].
/// @param S      Salinity [S ~> ppt].
/// @param P_Ref  The pressure used to calculate the coordinate density [R L2 T-2 ~> Pa]
/// @param EOS    Equation of state structure
/// @param dc     The parameters of the Wright equations of state
/// @param Rml    The mixed layer coordinate density [R ~> kg m-3].
///
template <int form>
void SVBBL_Rml(const Box& bx, const int nkmb, Array4<const Real> const& T, Array4<const Real> const& S,
               const Real P_Ref, const EOS_C& EOS, const EOS_density_coeffs& dc, Array4<Real> const& Rml)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        for (int k = 0; k < nkmb; ++k) {
            Rml(i,j,k) = calculate_density_point<form, false>(T(i,j,k), S(i,j,k), P_Ref, 0.0_rt, EOS, dc);
        }
    });
}

///
/// @brief Calculates the thickness at velocity points (u or v depending on value of m), and also
///        interpolates the ML density or T/S properties.
///
/// @tparam m    1 for u-points, 2 for v-points
/// @param bxVel The velocity-point columns of this pass of the m loop
/// @param bxMl  The velocity points in the layers whose density varies
/// @param a     The arrays read and written by the stages of set_viscous_BBL_TR
/// @param s     The scalars read by the stages of set_viscous_BBL_TR
///
template <int m>
void SVBBL_layers(const Box& bxVel, const Box& bxMl, const SVBBL_arrays& a, const SVBBL_scalars& s)
{
    /// The offsets to the h-point on the far side of the velocity point
    constexpr int di = (m == 1) ? 1 : 0;
    /// The offsets to the h-point on the far side of the velocity point
    constexpr int dj = (m == 1) ? 0 : 1;
    const SVBBL_arrays A = a;
    const Real h_neglect = s.h_neglect;
    const Real dz_neglect = s.dz_neglect;

    ParallelFor(bxVel, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
    {
        Array4<const Real> const& h = A.h;
        Array4<const Real> const& dz = A.dz;
        /// The velocity at this point [L T-1 ~> m s-1]
        Real vel;
        /// True if this velocity point is not masked
        bool do_i;
        if constexpr (m == 1) {
            do_i = (A.mask2dCu(i,j,0) > 0.0_rt) ; vel = A.u(i,j,k);
        } else {
            do_i = (A.mask2dCv(i,j,0) > 0.0_rt) ; vel = A.v(i,j,k);
        }
        if (do_i) {
            if (vel * (h(i+di,j+dj,k) - h(i,j,k)) >= 0.0_rt) {
                // If the flow is from thin to thick then bias towards the thinner thickness
                A.h_at_vel(i,j,k) = 2.0_rt*h(i,j,k)*h(i+di,j+dj,k) /
                                (h(i,j,k) + h(i+di,j+dj,k) + h_neglect);
                A.dz_at_vel(i,j,k) = 2.0_rt*dz(i,j,k)*dz(i+di,j+dj,k) /
                                (dz(i,j,k) + dz(i+di,j+dj,k) + dz_neglect);
            } else {
                // If the flow is from thick to thin then use the simple average thickness
                A.h_at_vel(i,j,k) = 0.5_rt * (h(i,j,k) + h(i+di,j+dj,k));
                A.dz_at_vel(i,j,k) = 0.5_rt * (dz(i,j,k) + dz(i+di,j+dj,k));
            }
        }
        A.h_vel(i,j,k) = 0.5_rt * (h(i,j,k) + h(i+di,j+dj,k));
        A.dz_vel(i,j,k) = 0.5_rt * (dz(i,j,k) + dz(i+di,j+dj,k));
    });
    if (s.use_BBL_EOS) {
        ParallelFor(bxVel, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            // Perhaps these should be thickness weighted.
            A.T_vel(i,j,k) = 0.5_rt * (A.T(i,j,k) + A.T(i+di,j+dj,k));
            A.S_vel(i,j,k) = 0.5_rt * (A.S(i,j,k) + A.S(i+di,j+dj,k));
        });
    } else if (bxMl.ok()) {
        ParallelFor(bxMl, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            A.Rml_vel(i,j,k) = 0.5_rt * (A.Rml(i,j,k) + A.Rml(i+di,j+dj,k));
        });
    }
    if (s.use_SpV) {
        ParallelFor(bxVel, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            A.SpV_vel(i,j,k) = 0.5_rt * (A.SpV_avg(i,j,k) + A.SpV_avg(i+di,j+dj,k));
        });
    }
}

///
/// @brief Sets the background friction velocity scale and the bottom friction velocity, and the
///        pressure at which the density derivatives are evaluated, at velocity points.
///
/// @tparam m    1 for u-points, 2 for v-points
/// @param bx    The velocity-point columns of this pass of the m loop, in a single layer
/// @param a     The arrays read and written by the stages of set_viscous_BBL_TR
/// @param s     The scalars read by the stages of set_viscous_BBL_TR
/// @param CS    The options and parameters read by the set_viscous_BBL call tree
/// @param OBC   Open boundaries control structure
///
template <int m>
void SVBBL_ustar(const Box& bx, const SVBBL_arrays& a, const SVBBL_scalars& s, const BBL_opts_CS_C& CS,
                 OceanOBC* OBC)
{
    /// The offsets to the h-point on the far side of the velocity point
    constexpr int di = (m == 1) ? 1 : 0;
    /// The offsets to the h-point on the far side of the velocity point
    constexpr int dj = (m == 1) ? 0 : 1;
    const SVBBL_arrays A = a;
    const SVBBL_scalars P = s;
    const BBL_opts_CS_C C = CS;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        /// True if this velocity point is not masked
        bool do_i;
        if constexpr (m == 1) {
            do_i = (A.mask2dCu(i,j,0) > 0.0_rt);
        } else {
            do_i = (A.mask2dCv(i,j,0) > 0.0_rt);
        }

        // Set the "back ground" friction velocity scale to either the tidal amplitude or place-holder constant
        if (C.BBL_use_tidal_bg) {
            if (do_i) {
                A.u2_bg(i,j,0) = P.tideampfac2_x_0p5 * ( A.mask2dT(i,j,0)*(A.tideamp(i,j,0)*A.tideamp(i,j,0))+
                                 A.mask2dT(i+di,j+dj,0)*(A.tideamp(i+di,j+dj,0)*A.tideamp(i+di,j+dj,0)) );
            }
        } else {
            if (do_i) A.u2_bg(i,j,0) = C.drag_bg_vel * C.drag_bg_vel;
        }

        if (P.use_BBL_EOS || C.body_force_drag || !C.linear_drag) {
            // Calculate the mean velocity magnitude over the bottommost CS%Hbbl of
            // the water column for determining the quadratic bottom drag.
            // Used in ustar(i,j)
            if (do_i) {
                /// Sum of the layer thicknesses up to some point [H ~> m or kg m-2].
                Real htot_vel = 0.0_rt;
                /// Sum of the thicknesses used to calculate
                /// the near-bottom velocity magnitude [H ~> m or kg m-2].
                Real hwtot = 0.0_rt;
                /// Running sum of thicknesses times the velocity
                /// magnitudes [H L T-1 ~> m2 s-1 or kg m-1 s-1].
                Real hutot = 0.0_rt;
                /// Distance from the bottom up to some point [Z ~> m].
                Real dztot_vel = 0.0_rt;
                /// The vertical extent of the region used to calculate
                /// the near-bottom velocity magnitude [Z ~> m].
                Real dzwtot = 0.0_rt;
                /// Running sum of thickness times temperature [C H ~> degC m or degC kg m-2].
                Real Thtot = 0.0_rt;
                /// Running sum of thickness times salinity [S H ~> ppt m or ppt kg m-2].
                Real Shtot = 0.0_rt;
                /// Running sum of thickness times specific volume [H R-1 ~> m4 kg-1 or m]
                Real SpV_htot = 0.0_rt;
                /// Square root of the drag coefficient, times a unit conversion factor
                /// from lateral lengths to layer thicknesses [H L-1 ~> nondim or kg m-3].
                Real cdrag_sqrt_H = P.cdrag_sqrt_H;
                /// Square root of the drag coefficient, times a unit conversion factor from
                /// density times lateral lengths to layer thicknesses [H L-1 R-1 ~> m3 kg-1 or nondim]
                Real cdrag_sqrt_H_RL = P.cdrag_sqrt_H_RL;

                if (C.bottomdragmap) {
                    /// Square root of the drag coefficient [nondim].
                    Real cdrag_sqrt;
                    if constexpr (m == 1) {
                        cdrag_sqrt = std::sqrt(A.cdrag_u(i,j,0));
                    } else {
                        cdrag_sqrt = std::sqrt(A.cdrag_v(i,j,0));
                    }
                    cdrag_sqrt_H = cdrag_sqrt * P.L_to_m * P.m_to_H;
                    cdrag_sqrt_H_RL = cdrag_sqrt * P.L_to_Z * P.RZ_to_H;
                }

                for (int k = P.nz; k >= 0; --k) {
                    if (htot_vel>=C.Hbbl) break; // terminate the k loop

                    /// The thickness of a layer that is within Hbbl
                    /// of the bottom [H ~> m or kg m-2].
                    const Real hweight = amrex::min(C.Hbbl - htot_vel, A.h_at_vel(i,j,k));
                    if (hweight < 1.5_rt*P.Angstrom_H + P.h_neglect) continue;
                    /// The counterpart of hweight in height units [Z ~> m].
                    const Real dzweight = amrex::min(C.dz_bbl - dztot_vel, A.dz_at_vel(i,j,k));

                    htot_vel = htot_vel + A.h_at_vel(i,j,k);
                    hwtot = hwtot + hweight;
                    dztot_vel = dztot_vel + A.dz_at_vel(i,j,k);
                    dzwtot = dzwtot + dzweight;

                    if ((!C.linear_drag) && (hweight >= 0.0_rt)) {
                        if constexpr (m == 1) {
                            /// v at a u point [L T-1 ~> m s-1].
                            const Real v_at_u = set_v_at_u_point(A.v, A.h, i, j, k, A.mask_v, OBC);
                            hutot = hutot + hweight * std::sqrt(A.u(i,j,k)*A.u(i,j,k) + v_at_u*v_at_u + A.u2_bg(i,j,0));
                        } else {
                            /// u at a v point [L T-1 ~> m s-1].
                            const Real u_at_v = set_u_at_v_point(A.u, A.h, i, j, k, A.mask_u, OBC);
                            hutot = hutot + hweight * std::sqrt(A.v(i,j,k)*A.v(i,j,k) + u_at_v*u_at_v + A.u2_bg(i,j,0));
                        }
                    }

                    if (P.use_BBL_EOS && (hweight >= 0.0_rt)) {
                        Thtot = Thtot + hweight * A.T_vel(i,j,k);
                        Shtot = Shtot + hweight * A.S_vel(i,j,k);
                    }
                    if (P.use_SpV && (hweight >= 0.0_rt)) {
                        SpV_htot = SpV_htot + hweight * A.SpV_vel(i,j,k);
                    }
                } // end of k loop

                // Find the Adcroft reciprocal of the total thickness weights
                /// The Adcroft reciprocal of hwtot [H-1 ~> m-1 or m2 kg-1].
                Real I_hwtot = 0.0_rt ; if (hwtot > 0.0_rt) I_hwtot = 1.0_rt / hwtot;

                // Set u* based on u*^2 = Cdrag u_bbl^2
                if ((hwtot <= 0.0_rt) || (C.linear_drag && !P.use_SpV)) {
                    A.ustar(i,j,0) = cdrag_sqrt_H * C.drag_bg_vel;
                } else if (C.linear_drag && P.use_SpV) {
                    A.ustar(i,j,0) = cdrag_sqrt_H_RL * C.drag_bg_vel * (hwtot / SpV_htot);
                } else if (P.use_SpV) { // (.not.CS%linear_drag)
                    A.ustar(i,j,0) = cdrag_sqrt_H_RL * hutot / SpV_htot;
                } else { // (.not.CS%linear_drag .and. .not.allocated(tv%SpV_avg))
                    A.ustar(i,j,0) = cdrag_sqrt_H * hutot / hwtot;
                }

                A.umag_avg(i,j,0) = hutot * I_hwtot;
                A.h_bbl_drag(i,j,0) = hwtot;
                A.dz_bbl_drag(i,j,0) = dzwtot;

                if (P.use_BBL_EOS) { if (hwtot > 0.0_rt) {
                    A.T_EOS(i,j,0) = Thtot/hwtot ; A.S_EOS(i,j,0) = Shtot/hwtot;
                } else {
                    A.T_EOS(i,j,0) = 0.0_rt ; A.S_EOS(i,j,0) = 0.0_rt;
                }}

                // Diagnostic BBL flow speed at u- and v-points.
                if constexpr (m == 1) {
                    if (A.bbl_u.p != nullptr) {
                        if (hwtot > 0.0_rt) A.bbl_u(i,j,0) = hutot/hwtot;
                    }
                } else {
                    if (A.bbl_v.p != nullptr) {
                        if (hwtot > 0.0_rt) A.bbl_v(i,j,0) = hutot/hwtot;
                    }
                }
            }
        } else {
            /// Square root of the drag coefficient, times a unit conversion factor
            /// from lateral lengths to layer thicknesses [H L-1 ~> nondim or kg m-3].
            Real cdrag_sqrt_H = P.cdrag_sqrt_H;
            if (C.bottomdragmap) {
                /// Square root of the drag coefficient [nondim].
                Real cdrag_sqrt;
                if constexpr (m == 1) {
                    cdrag_sqrt = std::sqrt(A.cdrag_u(i,j,0));
                } else {
                    cdrag_sqrt = std::sqrt(A.cdrag_v(i,j,0));
                }
                cdrag_sqrt_H = cdrag_sqrt * P.L_to_m * P.m_to_H;
            }
            A.ustar(i,j,0) = cdrag_sqrt_H * C.drag_bg_vel;
        } // Not linear_drag

        if (P.use_BBL_EOS) {
            if (A.p_surf.p != nullptr) {
                A.press(i,j,0) = 0.5_rt*(A.p_surf(i,j,0) + A.p_surf(i+di,j+dj,0));
            } else {
                A.press(i,j,0) = 0.0_rt;
            }

            if (!do_i) { A.T_EOS(i,j,0) = 0.0_rt ; A.S_EOS(i,j,0) = 0.0_rt; }

            for (int k = 0; k <= P.nz; ++k) {
                A.press(i,j,0) = A.press(i,j,0) + (P.H_to_RZ*P.g_Earth) * A.h_vel(i,j,k);
            }
        }
    });
}

///
/// @brief Calculates the partial derivatives of the density in the bottom boundary layer with
///        temperature and salinity.
///
/// @tparam form  The equation of state to use
/// @param bx     The velocity-point columns of this pass of the m loop, in a single layer
/// @param a      The arrays read and written by the stages of set_viscous_BBL_TR
/// @param EOS    Equation of state structure
/// @param dc     The parameters of the Wright equations of state
///
template <int form>
void SVBBL_EOS(const Box& bx, const SVBBL_arrays& a, const EOS_C& EOS, const EOS_density_coeffs& dc)
{
    const SVBBL_arrays A = a;
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        calculate_density_derivs_point<form>(A.T_EOS(i,j,0), A.S_EOS(i,j,0), A.press(i,j,0), A.dR_dT(i,j,0),
                                             A.dR_dS(i,j,0), EOS, dc);
    });
}

///
/// @brief Finds the bottom boundary layer thickness and viscosity at velocity points, and the
///        Rayleigh drag of the channel drag and body force drag.
///
/// @tparam m    1 for u-points, 2 for v-points
/// @param bx    The velocity-point columns of this pass of the m loop, in a single layer
/// @param a     The arrays read and written by the stages of set_viscous_BBL_TR
/// @param s     The scalars read by the stages of set_viscous_BBL_TR
/// @param CS    The options and parameters read by the set_viscous_BBL call tree
/// @param OBC   Open boundaries control structure
///
template <int m>
void SVBBL_bbl(const Box& bx, const SVBBL_arrays& a, const SVBBL_scalars& s, const BBL_opts_CS_C& CS,
               OceanOBC* OBC)
{
    const SVBBL_arrays A = a;
    const SVBBL_scalars P = s;
    const BBL_opts_CS_C C = CS;

    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        const int nz = P.nz;
        /// True if this velocity point is not masked
        bool do_i;
        if constexpr (m == 1) {
            do_i = (A.mask2dCu(i,j,0) > 0.0_rt);
        } else {
            do_i = (A.mask2dCv(i,j,0) > 0.0_rt);
        }
        if (!do_i) return;

        // The 400.0 in this expression is the square of a Ci introduced in KW99, eq. 2.22.
        /// 400 times the square of ustar, times
        /// Rho0 divided by G_Earth and the conversion
        /// from m to thickness units [H R ~> kg m-2 or kg2 m-5].
        const Real ustarsq = P.Rho0x400_G * (A.ustar(i,j,0)*A.ustar(i,j,0)); // Note not in units of u*^2
        /// Sum of the layer thicknesses up to some point [H ~> m or kg m-2].
        Real htot = 0.0_rt;
        /// Distance from the bottom up to some point [Z ~> m].
        Real dztot = 0.0_rt;

        /// Square root of the drag coefficient [nondim].
        Real cdrag_sqrt = P.cdrag_sqrt;
        /// The drag coefficient times conversion factors from lateral
        /// distance to thickness units [H L-1 ~> nondim or kg m-3]
        Real cdrag_L_to_H = P.cdrag_L_to_H;
        /// The drag coefficient times conversion factors from density times lateral
        /// distance to thickness units [H L-1 R-1 ~> m3 kg-1 or nondim]
        Real cdrag_RL_to_H = P.cdrag_RL_to_H;
        if (C.bottomdragmap) {
            /// The drag coefficient [nondim].
            Real cdrag;
            if constexpr (m == 1) {
                cdrag = A.cdrag_u(i,j,0);
                cdrag_sqrt = std::sqrt(A.cdrag_u(i,j,0));
            } else {
                cdrag = A.cdrag_v(i,j,0);
                cdrag_sqrt = std::sqrt(A.cdrag_v(i,j,0));
            }
            cdrag_L_to_H = cdrag * P.L_to_m * P.m_to_H;
            cdrag_RL_to_H = cdrag * P.L_to_Z * P.RZ_to_H;
        }

        // Calculate the thickness of a stratification limited BBL ignoring rotation:
        //   h_N = Ci u* / N          (limit of KW99 eq. 2.20 for |f|->0)
        // For layer mode, N^2 = g'/h. Since (Ci u*)^2 = (h_N N)^2 = h_N g' then
        //   h_N = (Ci u*)^2 / g'     (KW99, eq, 2.22)
        // Starting from the bottom, integrate the stratification upward until h_N N balances Ci u*
        // or in layer mode
        //   h_N Delta rho ~ (Ci u*)^2 rho0 / g
        // where the rhs is stored in variable ustarsq.
        // The method was described in Stephens and Hallberg 2000 (unpublished and lost manuscript).
        /// The integrated energy required to
        /// entrain up to the bottom of the layer,
        /// divided by G_Earth [H R ~> kg m-2 or kg2 m-5].
        Real oldfn;
        /// The increment in oldfn for entraining
        /// the layer [H R ~> kg m-2 or kg2 m-5].
        Real Dfn;
        /// The increment in layer thickness from
        /// the present layer [H ~> m or kg m-2].
        Real Dh;
        /// The increment in height change from the present layer [Z ~> m].
        Real Ddz;
        /// The fraction of the present layer that contributes to Dh and Ddz [nondim]
        Real frac_used;
        if (P.use_BBL_EOS) {
            /// Running sum of thickness times temperature [C H ~> degC m or degC kg m-2].
            Real Thtot = 0.0_rt;
            /// Running sum of thickness times salinity [S H ~> ppt m or ppt kg m-2].
            Real Shtot = 0.0_rt;
            oldfn = 0.0_rt;
            for (int k = nz; k >= 1; --k) {
                if (A.h_at_vel(i,j,k) <= 0.0_rt) continue;

                // Delta rho * h_bbl assuming everything below is homogenized
                oldfn = A.dR_dT(i,j,0)*(Thtot - A.T_vel(i,j,k)*htot) +
                        A.dR_dS(i,j,0)*(Shtot - A.S_vel(i,j,k)*htot);
                if (oldfn >= ustarsq) break;

                // Local Delta rho * h_bbl  at interface
                Dfn = (A.dR_dT(i,j,0)*(A.T_vel(i,j,k) - A.T_vel(i,j,k-1)) +
                       A.dR_dS(i,j,0)*(A.S_vel(i,j,k) - A.S_vel(i,j,k-1))) *
                      (A.h_at_vel(i,j,k) + htot);

                if ((oldfn + Dfn) <= ustarsq) {
                    // Use whole layer
                    Dh = A.h_at_vel(i,j,k);
                    Ddz = A.dz_at_vel(i,j,k);
                } else {
                    // Use only part of the layer
                    frac_used = std::sqrt((ustarsq-oldfn) / (Dfn));
                    Dh = A.h_at_vel(i,j,k) * frac_used;
                    Ddz = A.dz_at_vel(i,j,k) * frac_used;
                }

                // Increment total BBL thickness and cumulative T and S
                htot = htot + Dh;
                dztot = dztot + Ddz;
                Thtot = Thtot + A.T_vel(i,j,k)*Dh ; Shtot = Shtot + A.S_vel(i,j,k)*Dh;
            }
            if ((oldfn < ustarsq) && A.h_at_vel(i,j,0) > 0.0_rt) {
                // Layer 1 might be part of the BBL.
                if (A.dR_dT(i,j,0) * (Thtot - A.T_vel(i,j,0)*htot) +
                    A.dR_dS(i,j,0) * (Shtot - A.S_vel(i,j,0)*htot) < ustarsq) {
                    htot = htot + A.h_at_vel(i,j,0);
                    dztot = dztot + A.dz_at_vel(i,j,0);
                }
            } // Examination of layer 1.
        } else {  // Use Rlay and/or the coordinate density as density variables.
            /// Running sum of thicknesses times the layer potential
            /// densities [H R ~> kg m-2 or kg2 m-5].
            Real Rhtot = 0.0_rt;
            for (int k = nz; k >= P.K2-1; --k) {
                oldfn = Rhtot - A.Rlay(k,0,0)*htot;
                Dfn = (A.Rlay(k,0,0) - A.Rlay(k-1,0,0))*(A.h_at_vel(i,j,k)+htot);

                if (oldfn >= ustarsq) {
                    continue;
                } else if ((oldfn + Dfn) <= ustarsq) {
                    Dh = A.h_at_vel(i,j,k);
                    Ddz = A.dz_at_vel(i,j,k);
                } else {
                    frac_used = std::sqrt((ustarsq-oldfn) / (Dfn));
                    Dh = A.h_at_vel(i,j,k) * frac_used;
                    Ddz = A.dz_at_vel(i,j,k) * frac_used;
                }

                htot = htot + Dh;
                dztot = dztot + Ddz;
                Rhtot = Rhtot + A.Rlay(k,0,0)*Dh;
            }
            if (P.nkml>0) {
                for (int k = P.nkmb-1; k >= 1; --k) {
                    oldfn = Rhtot - A.Rml_vel(i,j,k)*htot;
                    Dfn = (A.Rml_vel(i,j,k) - A.Rml_vel(i,j,k-1)) * (A.h_at_vel(i,j,k)+htot);

                    if (oldfn >= ustarsq) {
                        continue;
                    } else if ((oldfn + Dfn) <= ustarsq) {
                        Dh = A.h_at_vel(i,j,k);
                        Ddz = A.dz_at_vel(i,j,k);
                    } else {
                        frac_used = std::sqrt((ustarsq-oldfn) / (Dfn));
                        Dh = A.h_at_vel(i,j,k) * frac_used;
                        Ddz = A.dz_at_vel(i,j,k) * frac_used;
                    }

                    htot = htot + Dh;
                    dztot = dztot + Ddz;
                    Rhtot = Rhtot + A.Rml_vel(i,j,k)*Dh;
                }
                if (Rhtot - A.Rml_vel(i,j,0)*htot < ustarsq) {
                    htot = htot + A.h_at_vel(i,j,0);
                    dztot = dztot + A.dz_at_vel(i,j,0);
                }
            } else {
                if (Rhtot - A.Rlay(0,0,0)*htot < ustarsq) {
                    htot = htot + A.h_at_vel(i,j,0);
                    dztot = dztot + A.dz_at_vel(i,j,0);
                }
            }
        } // use_BBL_EOS

        // Value of 2*f at u- or v-points.
        /// C2f = 2*f at velocity points [T-1 ~> s-1].
        Real C2f;
        if constexpr (m == 1) { C2f = A.CoriolisBu(i,j-1,0) + A.CoriolisBu(i,j,0);
        } else { C2f = A.CoriolisBu(i-1,j,0) + A.CoriolisBu(i,j,0); }

        // The thickness of a rotation limited BBL ignoring stratification is
        //   h_f ~ Cn u* / f        (limit of KW99 eq. 2.20 for N->0).
        // The buoyancy limit of BBL thickness (h_N) is already in the variable htot from above.
        // Substituting x = h_N/h into KW99 eq. 2.20 yields the quadratic
        //   x^2 - x = (h_N / h_f)^2
        // for which the positive root is
        //   xp = 1/2 + sqrt( 1/4 + (h_N/h_f)^2 )
        // and thus h_bbl = h_N / xp . Since h_f = Cn u*/f and Cn=0.5
        //   xp = 1/2 + sqrt( 1/4 + (2 f h_N/u*)^2 )
        // To avoid dividing by zero if u*=0 then
        //   xp u* = 1/2 u* + sqrt( 1/4 u*^2 + (2 f h_N)^2 )
        /// The thickness of the bottom boundary layer [Z ~> m].
        Real bbl_thick;
        if (C.cdrag * A.u2_bg(i,j,0) <= 0.0_rt) {
            // This avoids NaNs and overflows, and could be used in all cases,
            // but is not bitwise identical to the current code.
            /// ustar converted to units of H T-1 [H T-1 ~> m s-1 or kg m-2 s-1].
            const Real ustH = A.ustar(i,j,0);
            /// A temporary variable [H T-1 ~> m s-1 or kg m-2 s-1].
            const Real root = std::sqrt(0.25_rt*(ustH*ustH) + (htot*C2f)*(htot*C2f));
            if (dztot*ustH <= (C.BBL_thick_min+P.dz_neglect) * (0.5_rt*ustH + root)) {
                bbl_thick = C.BBL_thick_min;
            } else {
                // The following expression reads
                //   h_bbl = h_N u* / ( 1/2 u* + sqrt( 1/4 u*^2 + ( 2 f h_N )^2 ) )
                // which is h_bbl = h_N u*/(xp u*) as described above.
                bbl_thick = (dztot * ustH) / (0.5_rt*ustH + root);
            }
        } else {
            // The following expression reads
            //   h_bbl = h_N / ( 1/2 + sqrt( 1/4 + ( 2 f h_N / u* )^2 ) )
            // which is h_bbl = h_N/xp as described above.
            bbl_thick = dztot / (0.5_rt + std::sqrt(0.25_rt + htot*htot*C2f*C2f / (A.ustar(i,j,0)*A.ustar(i,j,0)) ) );

            if (bbl_thick < C.BBL_thick_min) bbl_thick = C.BBL_thick_min;
        }

        // Store the normalized bottom boundary layer volume.
        /// The volume of the bottom boundary layer as used in the channel
        /// drag parameterization, normalized by the full horizontal area
        /// of the velocity cell [Z ~> m].
        Real Vol_bbl_chan = 0.0_rt;
        if (C.Channel_drag) Vol_bbl_chan = bbl_thick;

        // If there is Richardson number dependent mixing, that determines
        // the vertical extent of the bottom boundary layer, and there is no
        // need to set that scale here.  In fact, viscously reducing the
        // shears over an excessively large region reduces the efficacy of
        // the Richardson number dependent mixing.
        // In other words, if using RiNo_mix then CS%dz_bbl acts as an upper bound on
        // bbl_thick.
        if ((bbl_thick > 0.5_rt*C.dz_bbl) && (C.RiNo_mix)) bbl_thick = 0.5_rt*C.dz_bbl;

        // If drag is a body force, bbl_thick is HBBL
        if (C.body_force_drag) bbl_thick = A.dz_bbl_drag(i,j,0);

        /// The bottom boundary layer viscosity [H Z T-1 ~> m2 s-1 or Pa s]
        Real kv_bbl;
        if (C.Channel_drag) {
            Array4<Real> const& vol_below = A.vol_below;
            Array4<Real> const& L = A.L;

            vol_below(i,j,nz+1) = 0.0_rt;
            for (int K = nz; K >= 0; --K) {
                vol_below(i,j,K) = vol_below(i,j,K+1) + A.dz_vel(i,j,K);
            }

            // Find the bathymetry at adjacent points relative to the shelf break.  For now this
            // shelf break depth is set with a global constant, but it could vary in space.
            /// The bottom depth relative to the shelfbreak depth at a velocity point [Z ~> m].
            Real D_vel;
            /// The bottom depths in adjacent velocity points relative to the
            /// shelfbreak depth [Z ~> m].
            Real D_vel_p, D_vel_m;
            if constexpr (m == 1) {
                D_vel = A.D_u(i,j,0) - C.channel_break_depth;
                D_vel_p = A.mask2dCu(i,j+1,0) * (A.D_u(i,j+1,0) - C.channel_break_depth);
                D_vel_m = A.mask2dCu(i,j-1,0) * (A.D_u(i,j-1,0) - C.channel_break_depth);
            } else {
                D_vel = A.D_v(i,j,0) - C.channel_break_depth;
                D_vel_p = A.mask2dCv(i+1,j,0) * (A.D_v(i+1,j,0) - C.channel_break_depth);
                D_vel_m = A.mask2dCv(i-1,j,0) * (A.D_v(i-1,j,0) - C.channel_break_depth);
            }
            // This profile uses a harmonic mean bottom depth below some reference value to
            // roughly mimic the topographic shape at and beneath a continental shelf break.
            // Above this a simple arithmetic mean is used.
            /// The bottom depths at the edges of a velocity cell relative to the
            /// shelfbreak depth [Z ~> m].
            Real Dp, Dm;
            if ((D_vel > 0.0_rt) && (D_vel_p > 0.0_rt)) {
                Dp = 2.0_rt * D_vel * D_vel_p / (D_vel + D_vel_p);
            } else {  // This is above the shelf-break, noting that D is positive downward.
                Dp = 0.5_rt * (amrex::min(D_vel, 0.0_rt) + amrex::min(D_vel_p, 0.0_rt));
            }
            if ((D_vel > 0.0_rt) && (D_vel_m > 0.0_rt)) {
                Dm = 2.0_rt * D_vel * D_vel_m / (D_vel + D_vel_m);
            } else {  // This is above the shelf-break, noting that D is positive downward.
                Dm = 0.5_rt * (amrex::min(D_vel, 0.0_rt) + amrex::min(D_vel_m, 0.0_rt));
            }
            if (Dm > Dp) {
                /// A temporary variable, sometimes in [Z ~> m]
                const Real tmp = Dp ; Dp = Dm ; Dm = tmp;
            }
            /// crv is the curvature of the bottom depth across a
            /// cell, times the cell width squared [Z ~> m].
            Real crv = 3.0_rt*(Dp + Dm - 2.0_rt*D_vel);
            /// The absolute value of the bottom depth slope across
            /// a cell times the cell width [Z ~> m].
            const Real slope = Dp - Dm;

            // If the curvature is small enough, there is no reason not to assume
            // a uniformly sloping or flat bottom.
            if (std::abs(crv) < 1e-2_rt*(slope + C.BBL_thick_min)) crv = 0.0_rt;

            // Determine the normalized open length (L) at each interface.
            if (crv == 0.0_rt) {
                find_L_open_uniform_slope_point(vol_below, Dp, Dm, L, i, j, nz);
            } else if (crv > 0.0_rt) {
                if (C.concave_trigonometric_L) {
                    find_L_open_concave_trigonometric_point(vol_below, D_vel, Dp, Dm, L, i, j, nz);
                } else {
                    find_L_open_concave_iterative_point(vol_below, D_vel, Dp, Dm, L, i, j, nz);
                    if (P.debug) {
                        // The tests in this block reveal that the iterative and trigonometric solutions are
                        // mathematically equivalent, but in some cases the iterative solution is consistent
                        // at roundoff, but that the trigonmetric solutions have errors that can be several
                        // orders of magnitude larger in some cases.
                        find_L_open_concave_trigonometric_point(vol_below, D_vel, Dp, Dm, A.L_trig, i, j, nz);
                        test_L_open_concave_point(vol_below, D_vel, Dp, Dm, A.L_trig, A.vol_err_trig, i, j, nz);
                        test_L_open_concave_point(vol_below, D_vel, Dp, Dm, L, A.vol_err_iter, i, j, nz);
                        /// The largest difference between L and L_trig, for debugging [nondim]
                        Real max_dL_trig_itt = 0.0_rt;
                        /// The largest magnitude value of norm_err_trig in a column [nondim]
                        Real max_norm_err_trig = 0.0_rt;
                        /// The largest magnitude value of norm_err_iter in a column [nondim]
                        Real max_norm_err_iter = 0.0_rt;
                        for (int K = 0; K <= nz+1; ++K) {
                            /// The difference between estimates of the fraction of the full cell
                            /// width that is open at the depth of each interface [nondim].
                            const Real dL_trig_itt = A.L_trig(i,j,K) - L(i,j,K);
                            if (std::abs(dL_trig_itt) > std::abs(max_dL_trig_itt)) max_dL_trig_itt = dL_trig_itt;
                            /// vol_err_trig normalized by vol_below [nondim]
                            const Real norm_err_trig = A.vol_err_trig(i,j,K) / (vol_below(i,j,K) + P.dz_neglect);
                            /// vol_err_iter normalized by vol_below [nondim]
                            const Real norm_err_iter = A.vol_err_iter(i,j,K) / (vol_below(i,j,K) + P.dz_neglect);
                            if (std::abs(norm_err_trig) > std::abs(max_norm_err_trig))
                                max_norm_err_trig = norm_err_trig;
                            if (std::abs(norm_err_iter) > std::abs(max_norm_err_iter))
                                max_norm_err_iter = norm_err_iter;
                        }
                        /// An interface index that is here only to use as a break point for a debugger.
                        [[maybe_unused]] int K_brk = 0;
                        if (std::abs(max_dL_trig_itt) > 1.0e-13_rt)
                            K_brk = nz+1;   // This is here only to use as a break point for a debugger.
                        if (std::abs(max_norm_err_trig) > 1.0e-13_rt)
                            K_brk = nz+1;   // This is here only to use as a break point for a debugger.
                        if (std::abs(max_norm_err_iter) > 1.0e-13_rt)
                            K_brk = nz+1;   // This is here only to use as a break point for a debugger.
                    }
                }
            } else { // crv < 0.0
                find_L_open_convex_point(vol_below, D_vel, Dp, Dm, L, i, j, nz, P.Angstrom_Z,
                                         P.dZ_subroundoff, P.Z_to_m, C.answer_date);
            } // end of crv<0 cases.

            // Determine the Rayleigh drag contributions.

            // The drag within the bottommost Vol_bbl_chan is applied as a part of an enhanced bottom
            // viscosity, while above this the drag is applied directly to the layers in question as a
            // Rayleigh drag term.

            // Restrict the volume over which the channel drag is applied from the previously determined value.
            if (C.Chan_drag_max_vol >= 0.0_rt) Vol_bbl_chan = amrex::min(Vol_bbl_chan, C.Chan_drag_max_vol);

            /// The fraction of all the drag that is expressed as
            /// a viscous bottom boundary layer [nondim].
            Real BBL_visc_frac = 0.0_rt;
            for (int K = nz; K >= 0; --K) {
                //modify L(K) for porous barrier parameterization
                if constexpr (m == 1) { L(i,j,K) = L(i,j,K)*A.por_layer_widthU(i,j,K);
                } else { L(i,j,K) = L(i,j,K)*A.por_layer_widthV(i,j,K); }

                // Determine the drag contributing to the bottom boundary layer
                // and the Rayleigh drag that acts on each layer.
                /// A factor that is multiplied by the layer's velocity magnitude
                /// to give the Rayleigh drag velocity, times a lateral distance to
                /// thickness conversion factor [H L-1 ~> nondim or kg m-3].
                Real Rayleigh;
                if (L(i,j,K) > L(i,j,K+1)) {
                    /// The fraction of a layer's drag that goes into the
                    /// viscous bottom boundary layer [nondim].
                    Real BBL_frac;
                    if (vol_below(i,j,K+1) < Vol_bbl_chan) {
                        BBL_frac = (1.0_rt-vol_below(i,j,K+1)/Vol_bbl_chan)*(1.0_rt-vol_below(i,j,K+1)/Vol_bbl_chan);
                        BBL_visc_frac = BBL_visc_frac + BBL_frac*(L(i,j,K) - L(i,j,K+1));
                    } else {
                        BBL_frac = 0.0_rt;
                    }

                    /// The drag coefficient times a combination of static conversion factors and in
                    /// situ density or Boussinesq reference density [H L-1 ~> nondim or kg m-3]
                    Real cdrag_conv;
                    if (P.use_SpV) {
                        cdrag_conv = cdrag_RL_to_H / A.SpV_vel(i,j,K);
                    } else {
                        cdrag_conv = cdrag_L_to_H;
                    }

                    /// The arithmetic mean thickness at a velocity point
                    /// plus H_neglect to avoid 0 values [H ~> m or kg m-2].
                    const Real h_vel_pos = A.h_vel(i,j,K) + P.h_neglect;
                    /// The transverse width of the velocity cell [L ~> m].
                    Real Cell_width;
                    if constexpr (m == 1) { Cell_width = A.dy_Cu(i,j,0)*A.por_face_areaU(i,j,K);
                    } else { Cell_width = A.dx_Cv(i,j,0)*A.por_face_areaV(i,j,K); }
                    /// The ratio of the change in the open interface width
                    /// to the open interface width atop a cell [nondim].
                    const Real gam = 1.0_rt - L(i,j,K+1)/L(i,j,K);
                    Rayleigh = cdrag_conv * (L(i,j,K)-L(i,j,K+1)) * (1.0_rt-BBL_frac) *
                        (12.0_rt*C.c_Smag*h_vel_pos) /  (12.0_rt*C.c_Smag*h_vel_pos +
                         cdrag_conv * gam*(1.0_rt-gam)*(1.0_rt-1.5_rt*gam) * (L(i,j,K)*L(i,j,K)) * Cell_width);
                } else { // This layer feels no drag.
                    Rayleigh = 0.0_rt;
                }

                if constexpr (m == 1) {
                    if (Rayleigh > 0.0_rt) {
                        /// v at a u point [L T-1 ~> m s-1].
                        const Real v_at_u = set_v_at_u_point(A.v, A.h, i, j, K, A.mask_v, OBC);
                        A.Ray_u(i,j,K) = Rayleigh * std::sqrt(A.u(i,j,K)*A.u(i,j,K) + v_at_u*v_at_u + A.u2_bg(i,j,0));
                    } else { A.Ray_u(i,j,K) = 0.0_rt; }
                } else {
                    if (Rayleigh > 0.0_rt) {
                        /// u at a v point [L T-1 ~> m s-1].
                        const Real u_at_v = set_u_at_v_point(A.u, A.h, i, j, K, A.mask_u, OBC);
                        A.Ray_v(i,j,K) = Rayleigh * std::sqrt(A.v(i,j,K)*A.v(i,j,K) + u_at_v*u_at_v + A.u2_bg(i,j,0));
                    } else { A.Ray_v(i,j,K) = 0.0_rt; }
                }

            } // k loop to determine visc%Ray_[uv].

            // Set the near-bottom viscosity to a value which will give
            // the correct stress when the shear occurs over bbl_thick.
            // See next block for explanation.
            if (C.correct_BBL_bounds &&
                cdrag_sqrt*A.ustar(i,j,0)*bbl_thick*BBL_visc_frac <= C.KV_BBL_min) {
                // If the bottom stress implies less viscosity than Kv_BBL_min then
                // set kv_bbl to the bound and recompute bbl_thick to be consistent
                // but with a ridiculously large upper bound on thickness (for Cd u*=0)
                kv_bbl = C.KV_BBL_min;
                if ((cdrag_sqrt*A.ustar(i,j,0))*BBL_visc_frac*P.BBL_thick_max > kv_bbl) {
                    bbl_thick = kv_bbl / ( (cdrag_sqrt*A.ustar(i,j,0)) * BBL_visc_frac );
                } else {
                    bbl_thick = P.BBL_thick_max;
                }
            } else {
                kv_bbl = (cdrag_sqrt*A.ustar(i,j,0)) * bbl_thick*BBL_visc_frac;
            }

        } else { // Not Channel_drag.
            // Set the near-bottom viscosity to a value which will give
            // the correct stress when the shear occurs over bbl_thick.
            // - The bottom stress is tau_b = Cdrag * u_bbl^2
            // - u_bbl was calculated by averaging flow over CS%Hbbl
            //   (and includes unresolved tidal components)
            // - u_bbl is embedded in u* since u*^2 = Cdrag u_bbl^2
            // - The average shear in the BBL is du/dz = 2 * u_bbl / h_bbl
            //   (which assumes a linear profile, hence the "2")
            // - bbl_thick was bounded to <= 0.5 * CS%dz_bbl
            // - The viscous stress kv_bbl du/dz should balance tau_b
            //      Cdrag u_bbl^2 = kv_bbl du/dz
            //                    = 2 kv_bbl u_bbl
            // so
            //      kv_bbl = 0.5 h_bbl Cdrag u_bbl
            //             = 0.5 h_bbl sqrt(Cdrag) u*
            if (C.correct_BBL_bounds &&
                cdrag_sqrt*A.ustar(i,j,0)*bbl_thick <= C.KV_BBL_min) {
                // If the bottom stress implies less viscosity than Kv_BBL_min then
                // set kv_bbl to the bound and recompute bbl_thick to be consistent
                // but with a ridiculously large upper bound on thickness (for Cd u*=0)
                kv_bbl = C.KV_BBL_min;
                if ((cdrag_sqrt*A.ustar(i,j,0))*P.BBL_thick_max > kv_bbl) {
                    bbl_thick = kv_bbl / ( cdrag_sqrt*A.ustar(i,j,0) );
                } else {
                    bbl_thick = P.BBL_thick_max;
                }
            } else {
                kv_bbl = (cdrag_sqrt*A.ustar(i,j,0)) * bbl_thick;
            }
        }

        if (C.body_force_drag) { if (A.h_bbl_drag(i,j,0) > 0.0_rt) {
            // Increment the Rayleigh drag as a way introduce the bottom drag as a body force.
            /// The sum of the thicknesses of the layers below the one being
            /// worked on [H ~> m or kg m-2].
            Real h_sum = 0.0_rt;
            /// The inverse of the thickness over which to apply drag as a body force [H-1 ~> m-1 or m2 kg-1].
            const Real I_hwtot = 1.0_rt / A.h_bbl_drag(i,j,0);
            for (int k = nz; k >= 0; --k) {
                /// The fraction of the bottom boundary layer in a layer [nondim].
                const Real h_bbl_fr = amrex::min(A.h_bbl_drag(i,j,0) - h_sum, A.h_at_vel(i,j,k)) * I_hwtot;
                /// The drag coefficient times a combination of static conversion factors and in
                /// situ density or Boussinesq reference density [H L-1 ~> nondim or kg m-3]
                Real cdrag_conv;
                if (P.use_SpV) {
                    cdrag_conv = cdrag_RL_to_H / A.SpV_vel(i,j,k);
                } else {
                    cdrag_conv = cdrag_L_to_H;
                }
                if constexpr (m == 1) {
                    A.Ray_u(i,j,k) = A.Ray_u(i,j,k) + (cdrag_conv * A.umag_avg(i,j,0)) * h_bbl_fr;
                } else {
                    A.Ray_v(i,j,k) = A.Ray_v(i,j,k) + (cdrag_conv * A.umag_avg(i,j,0)) * h_bbl_fr;
                }
                h_sum = h_sum + A.h_at_vel(i,j,k);
                if (h_sum >= A.h_bbl_drag(i,j,0)) break; // The top of this layer is above the drag zone.
            }
            // Do not enhance the near-bottom viscosity in this case.
            kv_bbl = C.KV_BBL_min;
        }}

        kv_bbl = amrex::max(C.KV_BBL_min, kv_bbl);
        if constexpr (m == 1) {
            A.bbl_thick_u(i,j,0) = bbl_thick;
            if (A.kv_bbl_u.p != nullptr) A.kv_bbl_u(i,j,0) = kv_bbl;
        } else {
            A.bbl_thick_v(i,j,0) = bbl_thick;
            if (A.kv_bbl_v.p != nullptr) A.kv_bbl_v(i,j,0) = kv_bbl;
        }
    });
}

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
                        Array4<const Real> const& por_layer_widthV)
{
    BL_PROFILE("set_viscous_BBL_TR");

    // NOTE: OBC support temporarily disabled.
    // OceanOBC is forward-declared only.
    if (OBC != nullptr) {
        AMREX_ABORT_LOC("OBC pointer provided but not yet implemented");
    }

    /// The index of the bottom layer
    const int nz = bxH0.bigEnd(2);
    const int is = bxH0.smallEnd(0) ; const int ie = bxH0.bigEnd(0);
    const int js = bxH0.smallEnd(1) ; const int je = bxH0.bigEnd(1);
    const int Isq = bxH0.smallEnd(0)-1 ; const int Ieq = bxQ0.bigEnd(0);
    const int Jsq = bxH0.smallEnd(1)-1 ; const int Jeq = bxQ0.bigEnd(1);
    const auto box2d = [](int ilo, int jlo, int ihi, int jhi) {
        return Box(IntVect(ilo, jlo, 0), IntVect(ihi, jhi, 0));
    };
    const auto box3d = [](int ilo, int jlo, int klo, int ihi, int jhi, int khi) {
        return Box(IntVect(ilo, jlo, klo), IntVect(ihi, jhi, khi));
    };
    /// h points [isc-1:iec+1, jsc-1:jec+1]: the reference pressure p_ref for Rml, which
    /// the u- and v-point columns read on both of their sides
    const Box bxHpref = box2d(is-1, js-1, ie+1, je+1);
    /// v points [isc-1:iec+1, jsc-1:jec]: D_v and mask_v, one point beyond the v-point
    /// columns in i for the channel drag's D_v(i+-1,J)
    const Box bxVdepth = box2d(is-1, js-1, ie+1, je);
    /// u points [isc-1:iec, jsc-1:jec+1]: D_u and mask_u, one point beyond the u-point
    /// columns in j for the channel drag's D_u(I,j+-1)
    const Box bxUdepth = box2d(is-1, js-1, ie, je+1);
    /// The number of layers at the top where the density does not track any target density
    const int nkmb = nk_rho_varies;
    /// u points [isc-1:iec, jsc:jec, 1:nz]: the u-point columns of the BBL calculation (m=1)
    const Box bxUbbl = box3d(is-1, js, 0, ie, je, nz);
    /// v points [isc:iec, jsc-1:jec, 1:nz]: the v-point columns of the BBL calculation (m=2)
    const Box bxVbbl = box3d(is, js-1, 0, ie, je, nz);
    /// u points [isc-1:iec, jsc:jec, 1:nkmb]: the interpolated ML densities Rml_vel
    /// in the layers whose density varies
    const Box bxUml = box3d(is-1, js, 0, ie, je, nkmb-1);
    /// v points [isc:iec, jsc-1:jec, 1:nkmb]: the interpolated ML densities Rml_vel
    /// in the layers whose density varies
    const Box bxVml = box3d(is, js-1, 0, ie, je, nkmb-1);

    /// The scalars read by the stages of set_viscous_BBL_TR
    SVBBL_scalars s{};
    s.nz = nz ; s.nkmb = nkmb ; s.nkml = nkml;
    s.h_neglect = H_subroundoff;
    s.dz_neglect = dZ_subroundoff;
    s.Angstrom_H = Angstrom_H ; s.Angstrom_Z = Angstrom_Z ; s.dZ_subroundoff = dZ_subroundoff;
    s.H_to_RZ = H_to_RZ ; s.RZ_to_H = RZ_to_H ; s.m_to_H = m_to_H ; s.g_Earth = g_Earth;
    s.L_to_m = L_to_m ; s.L_to_Z = L_to_Z ; s.Z_to_m = Z_to_m;
    s.debug = debug;

    s.Rho0x400_G = 400.0_rt*(H_to_RZ / g_Earth_Z_T2);
    s.tideampfac2_x_0p5 = CS.tideampfac2*0.5_rt;

    s.use_BBL_EOS = (EOS.form_of_EOS != 0) && CS.BBL_use_EOS;
    s.use_SpV = (SpV_avg.p != nullptr);

    if (!CS.bottomdragmap) {
        s.cdrag_sqrt = std::sqrt(CS.cdrag);
        s.cdrag_sqrt_H = s.cdrag_sqrt * L_to_m * m_to_H;
        s.cdrag_sqrt_H_RL = s.cdrag_sqrt * L_to_Z * RZ_to_H;
        s.cdrag_L_to_H = CS.cdrag * L_to_m * m_to_H;
        s.cdrag_RL_to_H = CS.cdrag * L_to_Z * RZ_to_H;
    }
    s.BBL_thick_max = Rad_Earth_L * L_to_Z;
    s.K2 = amrex::max(nkmb+1, 2);

    /// The parameters of the Wright equations of state
    EOS_density_coeffs dc;
    dc.wright      = eos_wright_coeffs();
    dc.wright_full = eos_wright_full_coeffs();
    dc.wright_red  = eos_wright_red_coeffs();

    const Box h_bx = Box(h);
    const Box u_bx = Box(u);
    const Box v_bx = Box(v);
    /// The velocity points of both staggers, in a single layer
    const Box vel_2d = box2d(u_bx.smallEnd(0), v_bx.smallEnd(1), u_bx.bigEnd(0), v_bx.bigEnd(1));
    /// The velocity points of both staggers, in every layer
    const Box vel_3d = box3d(u_bx.smallEnd(0), v_bx.smallEnd(1), 0, u_bx.bigEnd(0), v_bx.bigEnd(1), nz);
    /// The velocity points of both staggers, at every interface
    const Box vel_int = box3d(u_bx.smallEnd(0), v_bx.smallEnd(1), 0, u_bx.bigEnd(0), v_bx.bigEnd(1), nz+1);

    /// The arrays read and written by the stages of set_viscous_BBL_TR
    SVBBL_arrays a{};
    a.u = u ; a.v = v ; a.h = h ; a.dz = dz ; a.T = T ; a.S = S ; a.p_surf = p_surf ; a.SpV_avg = SpV_avg;
    a.Ray_u = Ray_u ; a.Ray_v = Ray_v ; a.bbl_thick_u = bbl_thick_u ; a.bbl_thick_v = bbl_thick_v;
    a.kv_bbl_u = kv_bbl_u ; a.kv_bbl_v = kv_bbl_v ; a.CoriolisBu = CoriolisBu;
    a.mask2dCu = mask2dCu ; a.mask2dCv = mask2dCv ; a.mask2dT = mask2dT ; a.dx_Cv = dx_Cv ; a.dy_Cu = dy_Cu;
    a.cdrag_u = cdrag_u ; a.cdrag_v = cdrag_v ; a.tideamp = tideamp ; a.Rlay = Rlay;
    a.bbl_u = bbl_u ; a.bbl_v = bbl_v;
    a.por_face_areaU = por_face_areaU ; a.por_face_areaV = por_face_areaV;
    a.por_layer_widthU = por_layer_widthU ; a.por_layer_widthV = por_layer_widthV;

    /// Bottom depth linearly interpolated to u points [Z ~> m].
    FArrayBox D_u_fab(box2d(u_bx.smallEnd(0), h_bx.smallEnd(1), u_bx.bigEnd(0), h_bx.bigEnd(1)), 1,
                      The_Async_Arena());
    a.D_u = D_u_fab.array();
    /// A mask that disables any contributions from u points that
    /// are land or past open boundary conditions [nondim], 0 or 1.
    FArrayBox mask_u_fab(D_u_fab.box(), 1, The_Async_Arena());
    a.mask_u = mask_u_fab.array();
    /// Bottom depth linearly interpolated to v points [Z ~> m].
    FArrayBox D_v_fab(box2d(h_bx.smallEnd(0), v_bx.smallEnd(1), h_bx.bigEnd(0), v_bx.bigEnd(1)), 1,
                      The_Async_Arena());
    a.D_v = D_v_fab.array();
    /// A mask that disables any contributions from v points that
    /// are land or past open boundary conditions [nondim], 0 or 1.
    FArrayBox mask_v_fab(D_v_fab.box(), 1, The_Async_Arena());
    a.mask_v = mask_v_fab.array();
    /// The mixed layer coordinate density [R ~> kg m-3].
    FArrayBox Rml_fab(box3d(h_bx.smallEnd(0), h_bx.smallEnd(1), 0, h_bx.bigEnd(0), h_bx.bigEnd(1),
                            amrex::max(nkmb,1)-1), 1, The_Async_Arena());
    a.Rml = Rml_fab.array();
    /// Layer thickness at a velocity point, using an upwind-biased
    /// second order accurate estimate based on the previous velocity
    /// direction [H ~> m or kg m-2].
    FArrayBox h_at_vel_fab(vel_3d, 1, The_Async_Arena());
    a.h_at_vel = h_at_vel_fab.array();
    /// Arithmetic mean of the layer thicknesses adjacent to a
    /// velocity point [H ~> m or kg m-2].
    FArrayBox h_vel_fab(vel_3d, 1, The_Async_Arena());
    a.h_vel = h_vel_fab.array();
    /// Vertical extent of a layer, using an upwind-biased
    /// second order accurate estimate based on the previous velocity
    /// direction [Z ~> m].
    FArrayBox dz_at_vel_fab(vel_3d, 1, The_Async_Arena());
    a.dz_at_vel = dz_at_vel_fab.array();
    /// Arithmetic mean of the difference in across the layers adjacent
    /// to a velocity point [Z ~> m].
    FArrayBox dz_vel_fab(vel_3d, 1, The_Async_Arena());
    a.dz_vel = dz_vel_fab.array();
    /// Arithmetic mean of the layer temperatures adjacent to a
    /// velocity point [C ~> degC].
    FArrayBox T_vel_fab(vel_3d, 1, The_Async_Arena());
    a.T_vel = T_vel_fab.array();
    /// Arithmetic mean of the layer salinities adjacent to a
    /// velocity point [S ~> ppt].
    FArrayBox S_vel_fab(vel_3d, 1, The_Async_Arena());
    a.S_vel = S_vel_fab.array();
    /// Arithmetic mean of the layer averaged specific volumes adjacent to a
    /// velocity point [R-1 ~> m3 kg-1].
    FArrayBox SpV_vel_fab(vel_3d, 1, The_Async_Arena());
    a.SpV_vel = SpV_vel_fab.array();
    /// Arithmetic mean of the layer coordinate densities adjacent
    /// to a velocity point [R ~> kg m-3].
    FArrayBox Rml_vel_fab(vel_3d, 1, The_Async_Arena());
    a.Rml_vel = Rml_vel_fab.array();
    ///   The bottom friction velocity [H T-1 ~> m s-1 or kg m-2 s-1].
    FArrayBox ustar_fab(vel_2d, 1, The_Async_Arena());
    a.ustar = ustar_fab.array();
    ///   The temperature used to calculate the partial derivatives
    /// of density with T and S [C ~> degC].
    FArrayBox T_EOS_fab(vel_2d, 1, The_Async_Arena());
    a.T_EOS = T_EOS_fab.array();
    ///   The salinity used to calculate the partial derivatives
    /// of density with T and S [S ~> ppt].
    FArrayBox S_EOS_fab(vel_2d, 1, The_Async_Arena());
    a.S_EOS = S_EOS_fab.array();
    ///   Partial derivative of the density in the bottom boundary
    /// layer with temperature [R C-1 ~> kg m-3 degC-1].
    FArrayBox dR_dT_fab(vel_2d, 1, The_Async_Arena());
    a.dR_dT = dR_dT_fab.array();
    ///   Partial derivative of the density in the bottom boundary
    /// layer with salinity [R S-1 ~> kg m-3 ppt-1].
    FArrayBox dR_dS_fab(vel_2d, 1, The_Async_Arena());
    a.dR_dS = dR_dS_fab.array();
    ///   The pressure at which dR_dT and dR_dS are evaluated [R L2 T-2 ~> Pa].
    FArrayBox press_fab(vel_2d, 1, The_Async_Arena());
    a.press = press_fab.array();
    /// The average magnitude of velocities in the bottom boundary layer [L T-1 ~> m s-1].
    FArrayBox umag_avg_fab(vel_2d, 1, The_Async_Arena());
    a.umag_avg = umag_avg_fab.array();
    /// The thickness over which to apply drag as a body force [H ~> m or kg m-2].
    FArrayBox h_bbl_drag_fab(vel_2d, 1, The_Async_Arena());
    a.h_bbl_drag = h_bbl_drag_fab.array();
    /// The vertical height over which to apply drag as a body force [Z ~> m].
    FArrayBox dz_bbl_drag_fab(vel_2d, 1, The_Async_Arena());
    a.dz_bbl_drag = dz_bbl_drag_fab.array();
    /// The square of an assumed background velocity, for calculating the mean
    /// magnitude near the bottom for use in the quadratic bottom drag [L2 T-2 ~> m2 s-2].
    FArrayBox u2_bg_fab(vel_2d, 1, The_Async_Arena());
    a.u2_bg = u2_bg_fab.array();
    /// The volume below each interface, normalized by the full
    /// horizontal area of a velocity cell [Z ~> m].
    FArrayBox vol_below_fab;
    /// The fraction of the full cell width that is open at
    /// the depth of each interface [nondim].
    FArrayBox L_fab;
    if (CS.Channel_drag) {
        vol_below_fab.resize(vel_int, 1, The_Async_Arena());
        L_fab.resize(vel_int, 1, The_Async_Arena());
        a.vol_below = vol_below_fab.array();
        a.L = L_fab.array();
    }
    // The next 3 variables are only used for debugging.
    /// The fraction of the full cell width that is open at
    /// the depth of each interface from trigonometric expressions [nondim].
    FArrayBox L_trig_fab;
    /// The error in the volume below based on L_trig [Z ~> m]
    FArrayBox vol_err_trig_fab;
    /// The error in the volume below based on L_iter [Z ~> m]
    FArrayBox vol_err_iter_fab;
    if (CS.Channel_drag && debug) {
        L_trig_fab.resize(vel_int, 1, The_Async_Arena());
        vol_err_trig_fab.resize(vel_int, 1, The_Async_Arena());
        vol_err_iter_fab.resize(vel_int, 1, The_Async_Arena());
        a.L_trig = L_trig_fab.array();
        a.vol_err_trig = vol_err_trig_fab.array();
        a.vol_err_iter = vol_err_iter_fab.array();
    }

    //  With a linear drag law, the friction velocity is already known.
    //  if (CS%linear_drag) ustar(:) = cdrag_sqrt_H*CS%drag_bg_vel

    if ((nkml>0) && !s.use_BBL_EOS) {
        dispatch_EOS_form("set_viscous_BBL_TR", EOS.form_of_EOS, false, [&](auto form_c, auto)
        {
            constexpr int form = decltype(form_c)::value;
            SVBBL_Rml<form>(bxHpref, nkmb, T, S, P_Ref, EOS, dc, a.Rml);
        });
    }

    {
        Array4<Real> const& D_v = a.D_v;
        Array4<Real> const& mask_v = a.mask_v;
        ParallelFor(bxVdepth, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            D_v(i,j,0) = 0.5_rt*(bathyT(i,j,0) + bathyT(i,j+1,0));
            mask_v(i,j,0) = mask2dCv(i,j,0);
        });
        Array4<Real> const& D_u = a.D_u;
        Array4<Real> const& mask_u = a.mask_u;
        ParallelFor(bxUdepth, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            D_u(i,j,0) = 0.5_rt*(bathyT(i,j,0) + bathyT(i+1,j,0));
            mask_u(i,j,0) = mask2dCu(i,j,0);
        });
    }

    /*
    if ((OBC != nullptr) && CS.Channel_drag) {
        Array4<Real> const& D_u = a.D_u;
        Array4<Real> const& mask_u = a.mask_u;
        Array4<Real> const& D_v = a.D_v;
        Array4<Real> const& mask_v = a.mask_v;
        auto const segnum_u = OBC->segnum_u;
        auto const segnum_v = OBC->segnum_v;
        // Use a one-sided projection of bottom depths at OBC points.
        if (OBC->v_N_OBCs_on_PE) {
            const int Js_OBC = amrex::max(js-1, OBC->Js_v_N_obc) ; const int Je_OBC = amrex::min(je, OBC->Je_v_N_obc);
            const int is_OBC = amrex::max(is-1, OBC->is_v_N_obc) ; const int ie_OBC = amrex::min(ie+1, OBC->ie_v_N_obc);
            ParallelFor(box2d(is_OBC, Js_OBC, ie_OBC, Je_OBC), [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                if (segnum_v(i,j,0) > 0) D_v(i,j,0) = bathyT(i,j,0); //  OBC_DIRECTION_N
            });
        }
        if (OBC->v_S_OBCs_on_PE) {
            const int Js_OBC = amrex::max(js-1, OBC->Js_v_S_obc) ; const int Je_OBC = amrex::min(je, OBC->Je_v_S_obc);
            const int is_OBC = amrex::max(is-1, OBC->is_v_S_obc) ; const int ie_OBC = amrex::min(ie+1, OBC->ie_v_S_obc);
            ParallelFor(box2d(is_OBC, Js_OBC, ie_OBC, Je_OBC), [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                if (segnum_v(i,j,0) < 0) D_v(i,j,0) = bathyT(i,j+1,0); //  OBC_DIRECTION_S
            });
        }
        if (OBC->u_E_OBCs_on_PE) {
            const int js_OBC = amrex::max(js-1, OBC->js_u_E_obc) ; const int je_OBC = amrex::min(je+1, OBC->je_u_E_obc);
            const int Is_OBC = amrex::max(is-1, OBC->Is_u_E_obc) ; const int Ie_OBC = amrex::min(ie, OBC->Ie_u_E_obc);
            ParallelFor(box2d(Is_OBC, js_OBC, Ie_OBC, je_OBC), [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                if (segnum_u(i,j,0) > 0) D_u(i,j,0) = bathyT(i,j,0); //  OBC_DIRECTION_E
            });
        }
        if (OBC->u_W_OBCs_on_PE) {
            const int js_OBC = amrex::max(js-1, OBC->js_u_W_obc) ; const int je_OBC = amrex::min(je+1, OBC->je_u_W_obc);
            const int Is_OBC = amrex::max(is-1, OBC->Is_u_W_obc) ; const int Ie_OBC = amrex::min(ie, OBC->Ie_u_W_obc);
            ParallelFor(box2d(Is_OBC, js_OBC, Ie_OBC, je_OBC), [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                if (segnum_u(i,j,0) < 0) D_u(i,j,0) = bathyT(i+1,j,0); //  OBC_DIRECTION_W
            });
        }

        for (int n = 0; n < OBC->number_of_segments; ++n) {
            // Now project bottom depths across cell-corner points in the OBCs.  The two
            // projections have to occur in sequence and can not be combined easily.
            if (!OBC->segment[n].on_pe) continue;
            // Use a one-sided projection of bottom depths at OBC points.
            const int I = OBC->segment[n].HI.IsdB ; const int J = OBC->segment[n].HI.JsdB;
            const int direction = OBC->segment[n].direction;
            if (OBC->segment[n].is_N_or_S && (J >= js-1) && (J <= je)) {
                const int ilo = amrex::max(is-1, OBC->segment[n].HI.IsdB);
                const int ihi = amrex::min(ie, OBC->segment[n].HI.IedB);
                ParallelFor(box2d(ilo, J, ihi, J), [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                {
                    if (direction == OBC_DIRECTION_N) {
                        D_u(i,j+1,0) = D_u(i,j,0) ;  mask_u(i,j+1,0) = 0.0_rt;
                    } else if (direction == OBC_DIRECTION_S) {
                        D_u(i,j,0) = D_u(i,j+1,0) ; mask_u(i,j,0) = 0.0_rt;
                    }
                });
            } else if (OBC->segment[n].is_E_or_W && (I >= is-1) && (I <= ie)) {
                const int jlo = amrex::max(js-1, OBC->segment[n].HI.JsdB);
                const int jhi = amrex::min(je, OBC->segment[n].HI.JedB);
                ParallelFor(box2d(I, jlo, I, jhi), [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                {
                    if (direction == OBC_DIRECTION_E) {
                        D_v(i+1,j,0) = D_v(i,j,0) ; mask_v(i+1,j,0) = 0.0_rt;
                    } else if (direction == OBC_DIRECTION_W) {
                        D_v(i,j,0) = D_v(i+1,j,0) ;  mask_v(i,j,0) = 0.0_rt;
                    }
                });
            }
        }
    }
    */

    if (!s.use_BBL_EOS) {
        Rml_vel_fab.setVal<RunOn::Device>(0.0_rt);
    }

    // Resetting Ray_[uv] is required by body force drag.
    if (Ray_u.p != nullptr) {
        FArrayBox(Ray_u).setVal<RunOn::Device>(0.0_rt, box3d(u_bx.smallEnd(0), h_bx.smallEnd(1), 0,
                                                              u_bx.bigEnd(0), h_bx.bigEnd(1), nz));
    }
    if (Ray_v.p != nullptr) {
        FArrayBox(Ray_v).setVal<RunOn::Device>(0.0_rt, box3d(h_bx.smallEnd(0), v_bx.smallEnd(1), 0,
                                                              h_bx.bigEnd(0), v_bx.bigEnd(1), nz));
    }

    if (CS.Channel_drag && debug && !CS.concave_trigonometric_L) {
        AMREX_ABORT_LOC("set_viscous_BBL_TR: debug not yet implemented");
    }

    for (int m = 1; m <= 2; ++m) {
        /// The first and last velocity-point indices of this pass of the m loop
        int ism, iem, jstart;
        /// The velocity-point columns of this pass of the m loop
        Box bxVel;
        /// The velocity points in the layers whose density varies
        Box bxMl;
        if (m==1) {
            // m=1 refers to u-points
            ism = Isq ; iem = Ieq;
            jstart = js;
            bxVel = bxUbbl ; bxMl = bxUml;
        } else {
            // m=2 refers to v-points
            ism = is ; iem = ie;
            jstart = Jsq;
            bxVel = bxVbbl ; bxMl = bxVml;
        }
        const Box bxVel_2d = box2d(bxVel.smallEnd(0), bxVel.smallEnd(1), bxVel.bigEnd(0), bxVel.bigEnd(1));
        const Box col_2d = box2d(ism, jstart, iem, Jeq);

        // Calculate thickness at velocity points (u or v depending on value of m).
        // Also interpolate the ML density or T/S properties.
        if (m==1) { SVBBL_layers<1>(bxVel, bxMl, a, s);
        } else { SVBBL_layers<2>(bxVel, bxMl, a, s); }

        /*
        if (OBC != nullptr) { if (OBC->number_of_segments > 0) {
            // Apply a zero gradient projection of thickness across OBC points.
            const SVBBL_arrays A = a;
            const bool use_BBL_EOS = s.use_BBL_EOS;
            const bool use_SpV = s.use_SpV;
            const int kml_hi = bxMl.bigEnd(2);
            auto const segnum_u = OBC->segnum_u;
            auto const segnum_v = OBC->segnum_v;
            if (m==1) {
                ParallelFor(bxVel_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                {
                    if (!((A.mask2dCu(i,j,0) > 0.0_rt) && (segnum_u(i,j,0) != 0))) return;
                    if (segnum_u(i,j,0) > 0) {  // OBC_DIRECTION_E
                        for (int k = 0; k <= nz; ++k) {
                            A.h_at_vel(i,j,k) = A.h(i,j,k) ; A.h_vel(i,j,k) = A.h(i,j,k);
                            A.dz_at_vel(i,j,k) = A.dz(i,j,k) ; A.dz_vel(i,j,k) = A.dz(i,j,k);
                        }
                        if (use_BBL_EOS) {
                            for (int k = 0; k <= nz; ++k) { A.T_vel(i,j,k) = A.T(i,j,k) ; A.S_vel(i,j,k) = A.S(i,j,k); }
                        } else {
                            for (int k = 0; k <= kml_hi; ++k) { A.Rml_vel(i,j,k) = A.Rml(i,j,k); }
                        }
                        if (use_SpV) { for (int k = 0; k <= nz; ++k) { A.SpV_vel(i,j,k) = A.SpV_avg(i,j,k); } }
                    } else if (segnum_u(i,j,0) < 0) {  // OBC_DIRECTION_W
                        for (int k = 0; k <= nz; ++k) {
                            A.h_at_vel(i,j,k) = A.h(i+1,j,k) ; A.h_vel(i,j,k) = A.h(i+1,j,k);
                            A.dz_at_vel(i,j,k) = A.dz(i+1,j,k) ; A.dz_vel(i,j,k) = A.dz(i+1,j,k);
                        }
                        if (use_BBL_EOS) {
                            for (int k = 0; k <= nz; ++k) {
                                A.T_vel(i,j,k) = A.T(i+1,j,k) ; A.S_vel(i,j,k) = A.S(i+1,j,k);
                            }
                        } else {
                            for (int k = 0; k <= kml_hi; ++k) { A.Rml_vel(i,j,k) = A.Rml(i+1,j,k); }
                        }
                        if (use_SpV) { for (int k = 0; k <= nz; ++k) { A.SpV_vel(i,j,k) = A.SpV_avg(i+1,j,k); } }
                    }
                });
            } else {
                ParallelFor(bxVel_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
                {
                    if (!((A.mask2dCv(i,j,0) > 0.0_rt) && (segnum_v(i,j,0) != 0))) return;
                    if (segnum_v(i,j,0) > 0) {  // OBC_DIRECTION_N
                        for (int k = 0; k <= nz; ++k) {
                            A.h_at_vel(i,j,k) = A.h(i,j,k) ; A.h_vel(i,j,k) = A.h(i,j,k);
                            A.dz_at_vel(i,j,k) = A.dz(i,j,k) ; A.dz_vel(i,j,k) = A.dz(i,j,k);
                        }
                        if (use_BBL_EOS) {
                            for (int k = 0; k <= nz; ++k) { A.T_vel(i,j,k) = A.T(i,j,k) ; A.S_vel(i,j,k) = A.S(i,j,k); }
                        } else {
                            for (int k = 0; k <= kml_hi; ++k) { A.Rml_vel(i,j,k) = A.Rml(i,j,k); }
                        }
                        if (use_SpV) { for (int k = 0; k <= nz; ++k) { A.SpV_vel(i,j,k) = A.SpV_avg(i,j,k); } }
                    } else if (segnum_v(i,j,0) < 0) {  // OBC_DIRECTION_S
                        for (int k = 0; k <= nz; ++k) {
                            A.h_at_vel(i,j,k) = A.h(i,j+1,k) ; A.h_vel(i,j,k) = A.h(i,j+1,k);
                            A.dz_at_vel(i,j,k) = A.dz(i,j+1,k) ; A.dz_vel(i,j,k) = A.dz(i,j+1,k);
                        }
                        if (use_BBL_EOS) {
                            for (int k = 0; k <= nz; ++k) {
                                A.T_vel(i,j,k) = A.T(i,j+1,k) ; A.S_vel(i,j,k) = A.S(i,j+1,k);
                            }
                        } else {
                            for (int k = 0; k <= kml_hi; ++k) { A.Rml_vel(i,j,k) = A.Rml(i,j+1,k); }
                        }
                        if (use_SpV) { for (int k = 0; k <= nz; ++k) { A.SpV_vel(i,j,k) = A.SpV_avg(i,j+1,k); } }
                    }
                });
            }
        }}
        */

        if (m==1) { SVBBL_ustar<1>(bxVel_2d, a, s, CS, OBC);
        } else { SVBBL_ustar<2>(bxVel_2d, a, s, CS, OBC); }

        if (s.use_BBL_EOS) {
            dispatch_EOS_form("set_viscous_BBL_TR", EOS.form_of_EOS, false, [&](auto form_c, auto)
            {
                constexpr int form = decltype(form_c)::value;
                SVBBL_EOS<form>(col_2d, a, EOS, dc);
            });
        }

        // Find a BBL thickness given by equation 2.20 of Killworth and Edwards, 1999:
        //    ( f h / Cn u* )^2 + ( N h / Ci u* ) = 1
        // where Cn=0.5 and Ci=20 (constants suggested by Zilitinkevich and Mironov, 1996).
        // Eq. 2.20 can be expressed in terms of boundary layer thicknesses limited by
        // rotation (h_f) and stratification (h_N):
        //    ( h / h_f )^2 + ( h / h_N ) = 1
        // When stratification dominates h_N<<h_f, and vice versa.
        if (m==1) { SVBBL_bbl<1>(col_2d, a, s, CS, OBC);
        } else { SVBBL_bbl<2>(col_2d, a, s, CS, OBC); }
    } // end of m loop
}

} // namespace MOM
