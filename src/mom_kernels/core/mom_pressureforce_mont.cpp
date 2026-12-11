// SKILLS: 0.3.3
///
/// @file mom_pressureforce_mont.cpp
/// @brief Box-level AMReX kernels for the MOM6 Montgomery potential form of the pressure
///        gradient.
///
#include <AMReX.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>

#include "mom_pressureforce_mont.hpp"
#include "mom_density_integrals.hpp"
#include "mom_eos_wright.hpp"
#include "mom_eos_wright_full.hpp"
#include "mom_eos_wright_red.hpp"

#include <string>

/// @brief Abort with @p msg annotated by the source file and line number.
/// @param msg Message to report before aborting.
#define AMREX_ABORT_LOC(msg) \
	amrex::Abort(std::string(msg) + " [" + __FILE__ + ":" + std::to_string(__LINE__) + "]")

using namespace amrex;
using namespace amrex::literals;

namespace MOM {

///
/// @brief Sets pbce from the layer densities times g/rho_0, rho_star.
///
/// @param bx        The h-points on both sides of the u and v faces, in a single layer
/// @param nz        The index of the bottom layer
/// @param e         Interface height [Z ~> m].
/// @param rho_star  The layer densities (maybe compressibility compensated), times g/rho_0
///                  [L2 Z-1 T-2 ~> m s-2].
/// @param H_to_Z    A constant that translates thickness units to the units of depth
///                  [Z H-1 ~> 1 or m3 kg-1].
/// @param dz_neglect A vertical distance that is so small it is usually lost in roundoff and can
///                  be neglected [Z ~> m].
/// @param GFS_scale Ratio between gravity applied to top interface and the gravitational
///                  acceleration of the planet [nondim].
/// @param pbce      The baroclinic pressure anomaly in each layer due to free surface height
///                  anomalies [L2 T-2 H-1 ~> m s-2].
///
void Set_pbce_Bouss_rho_star(const Box& bx,
                             const int nz,
                             Array4<const Real> const& e,
                             Array4<const Real> const& rho_star,
                             const Real H_to_Z,
                             const Real dz_neglect,
                             const Real GFS_scale,
                             Array4<Real>       const& pbce)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        /// The inverse of the sum of the layer thicknesses [H-1 ~> m-1 or m2 kg-1].
        const Real Ihtot = H_to_Z / ((e(i,j,0) - e(i,j,nz+1)) + dz_neglect);
        pbce(i,j,0) = GFS_scale * rho_star(i,j,0) * H_to_Z;

        for (int k = 1; k <= nz; ++k) {
            pbce(i,j,k) = pbce(i,j,k-1) + (rho_star(i,j,k) - rho_star(i,j,k-1))
                * ((e(i,j,k) - e(i,j,nz+1)) * Ihtot);
        }
    });
}

///
/// @brief Sets pbce from the in-situ density and its derivatives with temperature and salinity.
///
/// @tparam form      The equation of state to use
/// @param bx         The h-points on both sides of the u and v faces, in a single layer
/// @param nz         The index of the bottom layer
/// @param e          Interface height [Z ~> m].
/// @param T          The potential temperature [C ~> degC].
/// @param S          The salinity [S ~> ppt].
/// @param meanSL     Spatially varying time mean sea level [Z ~> m]
/// @param EOS        Equation of state structure
/// @param dc         The parameters of the Wright equations of state
/// @param H_to_Z     A constant that translates thickness units to the units of depth
///                   [Z H-1 ~> 1 or m3 kg-1].
/// @param dz_neglect A vertical distance that is so small it is usually lost in roundoff and can
///                   be neglected [Z ~> m].
/// @param GFS_scale  Ratio between gravity applied to top interface and the gravitational
///                   acceleration of the planet [nondim].
/// @param Rho0xG     g_Earth * Rho0 [R L2 Z-1 T-2 ~> kg s-2 m-2]
/// @param G_Rho0     A scaled version of g_Earth / Rho0 [L2 Z-1 T-2 R-1 ~> m4 s-2 kg-1]
/// @param pbce       The baroclinic pressure anomaly in each layer due to free surface height
///                   anomalies [L2 T-2 H-1 ~> m s-2].
///
template <int form>
void Set_pbce_Bouss_EOS(const Box& bx,
                        const int nz,
                        Array4<const Real> const& e,
                        Array4<const Real> const& T,
                        Array4<const Real> const& S,
                        Array4<const Real> const& meanSL,
                        const EOS_C& EOS,
                        const EOS_density_coeffs& dc,
                        const Real H_to_Z,
                        const Real dz_neglect,
                        const Real GFS_scale,
                        const Real Rho0xG,
                        const Real G_Rho0,
                        Array4<Real>       const& pbce)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        /// The inverse of the sum of the layer thicknesses [H-1 ~> m-1 or m2 kg-1].
        const Real Ihtot = H_to_Z / ((e(i,j,0) - e(i,j,nz+1)) + dz_neglect);
        /// Interface pressure [R L2 T-2 ~> Pa].
        Real press = -Rho0xG * (e(i,j,0) - meanSL(i,j,0));
        /// In-situ density at the top of a layer [R ~> kg m-3].
        const Real rho_in_situ = calculate_density_point<form, false>(T(i,j,0), S(i,j,0), press, 0.0_rt,
                                                                      EOS, dc);

        pbce(i,j,0) = G_Rho0 * (GFS_scale * rho_in_situ) * H_to_Z;

        for (int k = 1; k <= nz; ++k) {
            press = -Rho0xG * (e(i,j,k) - meanSL(i,j,0));
            /// Interface temperature [C ~> degC]
            const Real T_int = 0.5_rt * (T(i,j,k-1) + T(i,j,k));
            /// Interface salinity [S ~> ppt]
            const Real S_int = 0.5_rt * (S(i,j,k-1) + S(i,j,k));
            /// Partial derivative of density with temperature [R C-1 ~> kg m-3 degC-1]
            Real dR_dT;
            /// Partial derivative of density with salinity [R S-1 ~> kg m-3 ppt-1].
            Real dR_dS;
            calculate_density_derivs_point<form>(T_int, S_int, press, dR_dT, dR_dS, EOS, dc);

            pbce(i,j,k) = pbce(i,j,k-1) + G_Rho0 *
               ((e(i,j,k) - e(i,j,nz+1)) * Ihtot) *
               (dR_dT * (T(i,j,k) - T(i,j,k-1)) +
                dR_dS * (S(i,j,k) - S(i,j,k-1)));
        }
    });
}

///
/// @brief Sets pbce from the reduced gravity at each interface.
///
/// @param bx         The h-points on both sides of the u and v faces, in a single layer
/// @param nz         The index of the bottom layer
/// @param e          Interface height [Z ~> m].
/// @param g_prime    The reduced gravity at each interface [L2 Z-1 T-2 ~> m s-2].
/// @param H_to_Z     A constant that translates thickness units to the units of depth
///                   [Z H-1 ~> 1 or m3 kg-1].
/// @param dz_neglect A vertical distance that is so small it is usually lost in roundoff and can
///                   be neglected [Z ~> m].
/// @param pbce       The baroclinic pressure anomaly in each layer due to free surface height
///                   anomalies [L2 T-2 H-1 ~> m s-2].
///
void Set_pbce_Bouss_g_prime(const Box& bx,
                            const int nz,
                            Array4<const Real> const& e,
                            Array4<const Real> const& g_prime,
                            const Real H_to_Z,
                            const Real dz_neglect,
                            Array4<Real>       const& pbce)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        /// The inverse of the sum of the layer thicknesses [H-1 ~> m-1 or m2 kg-1].
        const Real Ihtot = 1.0_rt / ((e(i,j,0) - e(i,j,nz+1)) + dz_neglect);
        pbce(i,j,0) = g_prime(0,0,0) * H_to_Z;

        for (int k = 1; k <= nz; ++k) {
            pbce(i,j,k) = pbce(i,j,k-1) + (g_prime(k,0,0) * H_to_Z)
                * ((e(i,j,k) - e(i,j,nz+1)) * Ihtot);
        }
    });
}

void Set_pbce_Bouss(const Box& bxH0,
                    const Box& bxHface,
                    Array4<const Real> const& e,
                    Array4<const Real> const& T,
                    Array4<const Real> const& S,
                    const EOS_C& EOS,
                    Array4<const Real> const& meanSL,
                    Array4<const Real> const& g_prime,
                    const Real g_Earth,
                    const Real vgrid_Rho0,
                    const Real H_to_Z,
                    const Real dZ_subroundoff,
                    const Real Rho0,
                    const Real GFS_scale,
                    Array4<Real>       const& pbce,
                    Array4<const Real> const& rho_star)
{
    BL_PROFILE("Set_pbce_Bouss");

    /// The index of the bottom layer
    const int nz = bxH0.bigEnd(2);

    const Box hface_2d(IntVect(bxHface.smallEnd(0), bxHface.smallEnd(1), 0),
                       IntVect(bxHface.bigEnd(0),   bxHface.bigEnd(1),   0));

    /// If true, density is calculated from T & S using an equation of state.
    const bool use_EOS = (EOS.form_of_EOS != 0);
    /// A vertical distance that is so small it is usually lost in roundoff and can be neglected
    /// [Z ~> m].
    const Real dz_neglect = dZ_subroundoff;

    if (use_EOS) {
        if (rho_star.p != nullptr) {
            Set_pbce_Bouss_rho_star(hface_2d, nz, e, rho_star, H_to_Z, dz_neglect, GFS_scale, pbce);
        } else {
            /// g_Earth * Rho0 [R L2 Z-1 T-2 ~> kg s-2 m-2]
            const Real Rho0xG = Rho0 * g_Earth;
            /// A scaled version of g_Earth / Rho0 [L2 Z-1 T-2 R-1 ~> m4 s-2 kg-1]
            const Real G_Rho0 = g_Earth / vgrid_Rho0;

            /// The parameters of the Wright equations of state
            EOS_density_coeffs dc;
            dc.wright      = eos_wright_coeffs();
            dc.wright_full = eos_wright_full_coeffs();
            dc.wright_red  = eos_wright_red_coeffs();

            dispatch_EOS_form("Set_pbce_Bouss", EOS.form_of_EOS, false, [&](auto form_c, auto)
            {
                constexpr int form = decltype(form_c)::value;
                Set_pbce_Bouss_EOS<form>(hface_2d, nz, e, T, S, meanSL, EOS, dc, H_to_Z, dz_neglect,
                                         GFS_scale, Rho0xG, G_Rho0, pbce);
            });
        }
    } else {
        Set_pbce_Bouss_g_prime(hface_2d, nz, e, g_prime, H_to_Z, dz_neglect, pbce);
    }
}

///
/// @brief Sets pbce from the layer specific volumes, alpha_star.
///
/// @param bx         The h-points on both sides of the u and v faces, in a single layer
/// @param nz         The index of the bottom layer
/// @param p          Interface pressures [R L2 T-2 ~> Pa].
/// @param alpha_star The layer specific volumes (maybe compressibility compensated) [R-1 ~> m3 kg-1].
/// @param dP_dH      A factor that converts from thickness to pressure times other dimensional
///                   conversion factors [R L2 T-2 H-1 ~> Pa m2 kg-1].
/// @param dp_neglect A thickness that is so small it is usually lost in roundoff and can be
///                   neglected [R L2 T-2 ~> Pa].
/// @param pbce       The baroclinic pressure anomaly in each layer due to free surface height
///                   anomalies [L2 H-1 T-2 ~> m4 kg-1 s-2].
///
void Set_pbce_nonBouss_alpha_star(const Box& bx,
                                  const int nz,
                                  Array4<const Real> const& p,
                                  Array4<const Real> const& alpha_star,
                                  const Real dP_dH,
                                  const Real dp_neglect,
                                  Array4<Real>       const& pbce)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        /// dP_dH divided by the total ocean pressure [H-1 ~> m2 kg-1].
        const Real C_htot = dP_dH / ((p(i,j,nz+1) - p(i,j,0)) + dp_neglect);
        pbce(i,j,nz) = dP_dH * alpha_star(i,j,nz);

        for (int k = nz-1; k >= 0; --k) {
            pbce(i,j,k) = pbce(i,j,k+1) + ((p(i,j,k+1) - p(i,j,0)) * C_htot) *
                (alpha_star(i,j,k) - alpha_star(i,j,k+1));
        }
    });
}

///
/// @brief Sets pbce from the in-situ density and its derivatives with temperature and salinity.
///
/// @tparam form      The equation of state to use
/// @param bx         The h-points on both sides of the u and v faces, in a single layer
/// @param nz         The index of the bottom layer
/// @param p          Interface pressures [R L2 T-2 ~> Pa].
/// @param T          The potential temperature [C ~> degC].
/// @param S          The salinity [S ~> ppt].
/// @param EOS        Equation of state structure
/// @param dc         The parameters of the Wright equations of state
/// @param dP_dH      A factor that converts from thickness to pressure times other dimensional
///                   conversion factors [R L2 T-2 H-1 ~> Pa m2 kg-1].
/// @param dp_neglect A thickness that is so small it is usually lost in roundoff and can be
///                   neglected [R L2 T-2 ~> Pa].
/// @param pbce       The baroclinic pressure anomaly in each layer due to free surface height
///                   anomalies [L2 H-1 T-2 ~> m4 kg-1 s-2].
///
template <int form>
void Set_pbce_nonBouss_EOS(const Box& bx,
                           const int nz,
                           Array4<const Real> const& p,
                           Array4<const Real> const& T,
                           Array4<const Real> const& S,
                           const EOS_C& EOS,
                           const EOS_density_coeffs& dc,
                           const Real dP_dH,
                           const Real dp_neglect,
                           Array4<Real>       const& pbce)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        /// In-situ density at an interface [R ~> kg m-3].
        Real rho_in_situ = calculate_density_point<form, false>(T(i,j,nz), S(i,j,nz), p(i,j,nz+1), 0.0_rt,
                                                                EOS, dc);
        /// dP_dH divided by the total ocean pressure [H-1 ~> m2 kg-1].
        const Real C_htot = dP_dH / ((p(i,j,nz+1) - p(i,j,0)) + dp_neglect);
        pbce(i,j,nz) = dP_dH / (rho_in_situ);

        for (int k = nz-1; k >= 0; --k) {
            /// Interface temperature [C ~> degC]
            const Real T_int = 0.5_rt * (T(i,j,k) + T(i,j,k+1));
            /// Interface salinity [S ~> ppt]
            const Real S_int = 0.5_rt * (S(i,j,k) + S(i,j,k+1));
            rho_in_situ = calculate_density_point<form, false>(T_int, S_int, p(i,j,k+1), 0.0_rt, EOS, dc);
            /// Partial derivative of density with temperature [R C-1 ~> kg m-3 degC-1]
            Real dR_dT;
            /// Partial derivative of density with salinity [R S-1 ~> kg m-3 ppt-1].
            Real dR_dS;
            calculate_density_derivs_point<form>(T_int, S_int, p(i,j,k+1), dR_dT, dR_dS, EOS, dc);

            pbce(i,j,k) = pbce(i,j,k+1) + ((p(i,j,k+1) - p(i,j,0)) * C_htot) *
                ((dR_dT * (T(i,j,k+1) - T(i,j,k)) +
                  dR_dS * (S(i,j,k+1) - S(i,j,k))) / (rho_in_situ * rho_in_situ));
        }
    });
}

///
/// @brief Sets pbce from the target potential density of each layer.
///
/// @param bx         The h-points on both sides of the u and v faces, in a single layer
/// @param nz         The index of the bottom layer
/// @param p          Interface pressures [R L2 T-2 ~> Pa].
/// @param Rlay       The target coordinate value (potential density) in each layer [R ~> kg m-3].
/// @param dP_dH      A factor that converts from thickness to pressure times other dimensional
///                   conversion factors [R L2 T-2 H-1 ~> Pa m2 kg-1].
/// @param dp_neglect A thickness that is so small it is usually lost in roundoff and can be
///                   neglected [R L2 T-2 ~> Pa].
/// @param pbce       The baroclinic pressure anomaly in each layer due to free surface height
///                   anomalies [L2 H-1 T-2 ~> m4 kg-1 s-2].
///
void Set_pbce_nonBouss_Rlay(const Box& bx,
                            const int nz,
                            Array4<const Real> const& p,
                            Array4<const Real> const& Rlay,
                            const Real dP_dH,
                            const Real dp_neglect,
                            Array4<Real>       const& pbce)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        /// dP_dH divided by the total ocean pressure [H-1 ~> m2 kg-1].
        const Real C_htot = dP_dH / ((p(i,j,nz+1) - p(i,j,0)) + dp_neglect);
        /// The specific volume of the bottom layer [R-1 ~> m3 kg-1].
        const Real alpha_Lay_nz = 1.0_rt / (Rlay(nz,0,0));
        pbce(i,j,nz) = dP_dH * alpha_Lay_nz;

        for (int k = nz-1; k >= 0; --k) {
            /// The change in specific volume across the interface below layer k [R-1 ~> m3 kg-1].
            const Real dalpha_int = (1.0_rt / (Rlay(k,0,0))) - (1.0_rt / (Rlay(k+1,0,0)));
            pbce(i,j,k) = pbce(i,j,k+1) + ((p(i,j,k+1) - p(i,j,0)) * C_htot) * dalpha_int;
        }
    });
}

///
/// @brief Adjusts the Montgomery potential to make this a reduced gravity model.
///
/// @param bx        The h-points on both sides of the u and v faces, in a single layer
/// @param ks        The index of the first layer to adjust
/// @param ke        The index of the last layer to adjust
/// @param GFS_scale Ratio between gravity applied to top interface and the gravitational
///                  acceleration of the planet [nondim].
/// @param pbce      The baroclinic pressure anomaly in each layer due to free surface height
///                  anomalies [L2 H-1 T-2 ~> m4 kg-1 s-2].
///
void Set_pbce_nonBouss_GFS(const Box& bx,
                           const int ks,
                           const int ke,
                           const Real GFS_scale,
                           Array4<Real> const& pbce)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        /// A barotropic correction to the pbce to enable the use of a reduced gravity form of the
        /// equations [L2 H-1 T-2 ~> m4 kg-1 s-2].
        const Real dpbce = (GFS_scale - 1.0_rt) * pbce(i,j,0);

        for (int k = ks; k <= ke; ++k) {
            pbce(i,j,k) = pbce(i,j,k) + dpbce;
        }
    });
}

void Set_pbce_nonBouss(const Box& bxH0,
                       const Box& bxHface,
                       Array4<const Real> const& p,
                       Array4<const Real> const& T,
                       Array4<const Real> const& S,
                       const EOS_C& EOS,
                       Array4<const Real> const& Rlay,
                       const Real g_Earth,
                       const Real H_to_RZ,
                       const Real H_subroundoff,
                       const Real GFS_scale,
                       Array4<Real>       const& pbce,
                       Array4<const Real> const& alpha_star)
{
    BL_PROFILE("Set_pbce_nonBouss");

    /// The index of the bottom layer
    const int nz = bxH0.bigEnd(2);

    const Box hface_2d(IntVect(bxHface.smallEnd(0), bxHface.smallEnd(1), 0),
                       IntVect(bxHface.bigEnd(0),   bxHface.bigEnd(1),   0));

    /// If true, density is calculated from T & S using an equation of state.
    const bool use_EOS = (EOS.form_of_EOS != 0);

    /// A factor that converts from thickness to pressure times other dimensional conversion
    /// factors [R L2 T-2 H-1 ~> Pa m2 kg-1].
    const Real dP_dH = g_Earth * H_to_RZ;
    /// A thickness that is so small it is usually lost in roundoff and can be neglected
    /// [R L2 T-2 ~> Pa].
    const Real dp_neglect = g_Earth * H_to_RZ * H_subroundoff;

    if (use_EOS) {
        if (alpha_star.p != nullptr) {
            Set_pbce_nonBouss_alpha_star(hface_2d, nz, p, alpha_star, dP_dH, dp_neglect, pbce);
        } else {
            /// The parameters of the Wright equations of state
            EOS_density_coeffs dc;
            dc.wright      = eos_wright_coeffs();
            dc.wright_full = eos_wright_full_coeffs();
            dc.wright_red  = eos_wright_red_coeffs();

            dispatch_EOS_form("Set_pbce_nonBouss", EOS.form_of_EOS, false, [&](auto form_c, auto)
            {
                constexpr int form = decltype(form_c)::value;
                Set_pbce_nonBouss_EOS<form>(hface_2d, nz, p, T, S, EOS, dc, dP_dH, dp_neglect, pbce);
            });
        }
    } else { // not use_EOS
        Set_pbce_nonBouss_Rlay(hface_2d, nz, p, Rlay, dP_dH, dp_neglect, pbce);
    } // use_EOS

    if (GFS_scale < 1.0_rt) {
        // Adjust the Montgomery potential to make this a reduced gravity model.
        Set_pbce_nonBouss_GFS(hface_2d, bxHface.smallEnd(2), bxHface.bigEnd(2), GFS_scale, pbce);
    }
}

///
/// @brief Replaces the T & S of any layers that are lighter than the buffer layer with the
///        properties of the buffer layer.
///
/// @tparam form     The equation of state to use
/// @param bx        The h-points beside the faces in the interior layers, in a single layer
/// @param klo       The topmost interior layer
/// @param khi       The bottommost interior layer
/// @param kmb       The index of the buffer layer
/// @param T         The potential temperature [C ~> degC].
/// @param S         The salinity [S ~> ppt].
/// @param P_Ref     The pressure used to calculate the coordinate density [R L2 T-2 ~> Pa]
/// @param Rlay      The target coordinate value (potential density) in each layer [R ~> kg m-3].
/// @param EOS       Equation of state structure
/// @param dc        The parameters of the Wright equations of state
/// @param T_tmp     Temporary array of temperatures where layers that are lighter than the mixed
///                  layer have the mixed layer's properties [C ~> degC].
/// @param S_tmp     Temporary array of salinities where layers that are lighter than the mixed
///                  layer have the mixed layer's properties [S ~> ppt].
///
template <int form>
void PFM_isop_TS(const Box& bx,
                 const int klo,
                 const int khi,
                 const int kmb,
                 Array4<const Real> const& T,
                 Array4<const Real> const& S,
                 const Real P_Ref,
                 Array4<const Real> const& Rlay,
                 const EOS_C& EOS,
                 const EOS_density_coeffs& dc,
                 Array4<Real>       const& T_tmp,
                 Array4<Real>       const& S_tmp)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        /// The coordinate potential density in the deepest variable density near-surface layer
        /// [R ~> kg m-3].
        const Real Rho_cv_BL = calculate_density_point<form, false>(T(i,j,kmb), S(i,j,kmb), P_Ref, 0.0_rt,
                                                                    EOS, dc);

        for (int k = klo; k <= khi; ++k) {
            if (Rlay(k,0,0) < Rho_cv_BL) {
                T_tmp(i,j,k) = T(i,j,kmb) ; S_tmp(i,j,k) = S(i,j,kmb);
            } else {
                T_tmp(i,j,k) = T(i,j,k) ; S_tmp(i,j,k) = S(i,j,k);
            }
        }
    });
}

///
/// @brief Calculates in-situ specific volumes (alpha_star).
///
/// @tparam form       The equation of state to use
/// @param bx          The h-points on both sides of the u and v faces, in a single layer
/// @param nz          The index of the bottom layer
/// @param T           The potential temperature [C ~> degC].
/// @param S           The salinity [S ~> ppt].
/// @param p_ref       The pressure used to calculate the coordinate density [R L2 T-2 ~> Pa]
/// @param EOS         Equation of state structure
/// @param dc          The parameters of the Wright equations of state
/// @param alpha_star  Compression adjusted specific volume [R-1 ~> m3 kg-1].
///
template <int form>
void PFM_alpha_star(const Box& bx,
                    const int nz,
                    Array4<const Real> const& T,
                    Array4<const Real> const& S,
                    const Real p_ref,
                    const EOS_C& EOS,
                    const EOS_density_coeffs& dc,
                    Array4<Real>       const& alpha_star)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        for (int k = 0; k <= nz; ++k) {
            /// In-situ density of a layer [R ~> kg m-3].
            const Real rho_in_situ = calculate_density_point<form, false>(T(i,j,k), S(i,j,k), p_ref, 0.0_rt,
                                                                          EOS, dc);
            alpha_star(i,j,k) = 1.0_rt / rho_in_situ;
        }
    });
}

void PressureForce_Mont_nonBouss(const Box& bxH0,
                                 const Box& bxQ0,
                                 const Box& bxU0,
                                 const Box& bxV0,
                                 const Box& bxHface,
                                 const Box& bxHbuf,
                                 const Box& bxHisop,
                                 const Box& bxHhalo,
                                 Array4<const Real> const& h,
                                 Array4<const Real> const& T,
                                 Array4<const Real> const& S,
                                 const Real P_Ref,
                                 const EOS_C& EOS,
                                 Array4<Real>       const& PFu,
                                 Array4<Real>       const& PFv,
                                 Array4<const Real> const& bathyT,
                                 Array4<const Real> const& meanSL,
                                 Array4<const Real> const& IdxCu,
                                 Array4<const Real> const& IdyCv,
                                 const Real g_Earth,
                                 const Real H_to_RZ,
                                 const Real H_subroundoff,
                                 const int nk_rho_varies,
                                 Array4<const Real> const& Rlay,
                                 const PF_Mont_opts_CS_C& CS,
                                 Array4<Real>       const& PFu_bc_diag,
                                 Array4<Real>       const& PFv_bc_diag,
                                 Array4<const Real> const& p_atm,
                                 Array4<Real>       const& e_sal,
                                 Array4<const Real> const& e_tide_eq,
                                 Array4<const Real> const& e_tide_sal,
                                 Array4<Real>       const& pbce,
                                 Array4<Real>       const& eta)
{
    BL_PROFILE("PressureForce_Mont_nonBouss");

    /// The index of the bottom layer
    const int nz = bxH0.bigEnd(2);
    /// The number of layers at the top where the density does not track any target density
    const int nkmb = nk_rho_varies;

    const Box h_bx = Box(h);
    const auto box2d = [](int ilo, int jlo, int ihi, int jhi) {
        return Box(IntVect(ilo, jlo, 0), IntVect(ihi, jhi, 0));
    };
    const auto box3d = [](int ilo, int jlo, int klo, int ihi, int jhi, int khi) {
        return Box(IntVect(ilo, jlo, klo), IntVect(ihi, jhi, khi));
    };
    const Box hface_2d = box2d(bxHface.smallEnd(0), bxHface.smallEnd(1), bxHface.bigEnd(0), bxHface.bigEnd(1));
    const Box h_2d = box2d(h_bx.smallEnd(0), h_bx.smallEnd(1), h_bx.bigEnd(0), h_bx.bigEnd(1));
    const Box h_3d = box3d(h_bx.smallEnd(0), h_bx.smallEnd(1), bxH0.smallEnd(2), h_bx.bigEnd(0), h_bx.bigEnd(1), nz);

    /// The Montgomery potential, M = (p/rho + gz)  [L2 T-2 ~> m2 s-2].
    FArrayBox M_fab(h_3d, 1, The_Async_Arena());
    Array4<Real> const M = M_fab.array();
    /// Compression adjusted specific volume [R-1 ~> m3 kg-1].
    FArrayBox alpha_star_fab(h_3d, 1, The_Async_Arena());
    Array4<Real> const alpha_star = alpha_star_fab.array();
    /// Interface pressure [R L2 T-2 ~> Pa].
    /// p may be adjusted (with a nonlinear equation of state) so that
    /// its derivative compensates for the adiabatic compressibility
    /// in seawater, but p will still be close to the pressure.
    FArrayBox p_fab(box3d(h_bx.smallEnd(0), h_bx.smallEnd(1), bxH0.smallEnd(2), h_bx.bigEnd(0), h_bx.bigEnd(1),
                          nz+1), 1, The_Async_Arena());
    Array4<Real> const p = p_fab.array();
    ///   Bottom geopotential relative to a temporally fixed reference value,
    /// including any tidal contributions [L2 T-2 ~> m2 s-2].
    FArrayBox geopot_bot_fab(h_2d, 1, The_Async_Arena());
    Array4<Real> const geopot_bot = geopot_bot_fab.array();
    /// Temporary array of temperatures where layers that are lighter
    /// than the mixed layer have the mixed layer's properties [C ~> degC].
    FArrayBox T_tmp_fab;
    /// Temporary array of salinities where layers that are lighter
    /// than the mixed layer have the mixed layer's properties [S ~> ppt].
    FArrayBox S_tmp_fab;
    /// T_tmp, or T when no layers are replaced [C ~> degC].
    Array4<const Real> T_use;
    /// S_tmp, or S when no layers are replaced [S ~> ppt].
    Array4<const Real> S_use;

    /// If true, use the atmospheric pressure.
    const bool use_p_atm = (p_atm.p != nullptr);
    /// If true, density is calculated from T & S using an equation of state.
    const bool use_EOS = (EOS.form_of_EOS != 0);

    /// The parameters of the Wright equations of state
    EOS_density_coeffs dc;
    dc.wright      = eos_wright_coeffs();
    dc.wright_full = eos_wright_full_coeffs();
    dc.wright_red  = eos_wright_red_coeffs();

    /// The inverse of g_Earth [T2 Z L-2 ~> s2 m-1]
    const Real I_gEarth = 1.0_rt / g_Earth;
    /// A thickness that is so small it is usually lost
    /// in roundoff and can be neglected [R L2 T-2 ~> Pa].
    const Real dp_neglect = g_Earth * H_to_RZ * H_subroundoff;

    if (use_p_atm) {
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            p(i,j,0) = p_atm(i,j,0);
        });
    } else {
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            p(i,j,0) = 0.0_rt;
        });
    }
    ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        for (int k = 0; k <= nz; ++k) {
            p(i,j,k+1) = p(i,j,k) + g_Earth * H_to_RZ * h(i,j,k);
        }
    });

    if (eta.p != nullptr) {
        /// A factor to convert from R L2 T-2 to the thickness units (H)
        /// [H T2 R-1 L-2 ~> m2 s2 kg-1 or s2 m-1].
        const Real Pa_to_H = 1.0_rt / (g_Earth * H_to_RZ);
        if (use_p_atm) {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                eta(i,j,0) = (p(i,j,nz+1) - p_atm(i,j,0)) * Pa_to_H; // eta has the same units as h.
            });
        } else {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                eta(i,j,0) = p(i,j,nz+1) * Pa_to_H; // eta has the same units as h.
            });
        }
    }

    ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        geopot_bot(i,j,0) = -g_Earth * bathyT(i,j,0);
    });

    // Calculate and add the self-attraction and loading geopotential anomaly.
    if (CS.calculate_SAL) {
        AMREX_ABORT_LOC("PressureForce_Mont_nonBouss: calc_SAL not yet implemented");
        /// The sea surface height anomaly, in depth units [Z ~> m].
        FArrayBox SSH_fab(h_2d, 1, The_Async_Arena());
        Array4<Real> const SSH = SSH_fab.array();
        //   Determine the sea surface height anomalies, to enable the calculation
        // of self-attraction and loading.
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            SSH(i,j,0) = amrex::min(-bathyT(i,j,0) - meanSL(i,j,0), 0.0_rt);
        });
        if (use_EOS) {
            ///   The change in geopotential across a layer [L2 T-2 ~> m2 s-2].
            FArrayBox dz_geo_fab(h_3d, 1, The_Async_Arena());
            Array4<Real> const dz_geo = dz_geo_fab.array();
            int_specific_vol_dp_tr(bxH0, bxQ0, bxU0, bxV0, bxHhalo, T, S, p, 0.0_rt, EOS, dz_geo,
                                   Array4<Real>{}, Array4<Real>{}, Array4<Real>{},
                                   Array4<const Real>{}, Array4<const Real>{}, 0.0_rt, 0, false, 0.0_rt);
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                for (int k = 0; k <= nz; ++k) {
                    SSH(i,j,0) = SSH(i,j,0) + I_gEarth * dz_geo(i,j,k);
                }
            });
        } else {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                for (int k = 0; k <= nz; ++k) {
                    /// The specific volume of each layer [R-1 ~> m3 kg-1].
                    const Real alpha_Lay = 1.0_rt / (Rlay(k,0,0));
                    SSH(i,j,0) = SSH(i,j,0) + H_to_RZ * h(i,j,k) * alpha_Lay;
                }
            });
        }

        /// call calc_SAL(bxH0, bxHface, SSH_a, e_sal_a, sal_opts, SAL_CSp, Domain, tmp_scale=Z_to_m)
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            geopot_bot(i,j,0) = geopot_bot(i,j,0) - g_Earth*e_sal(i,j,0);
        });
    }

    // Calculate and add the tidal geopotential anomaly.
    if (CS.tides) {
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            geopot_bot(i,j,0) = geopot_bot(i,j,0) - g_Earth*(e_tide_eq(i,j,0) + e_tide_sal(i,j,0));
        });
    }

    if (use_EOS) {
        //   Calculate in-situ specific volumes (alpha_star).

        //   With a bulk mixed layer, replace the T & S of any layers that are
        // lighter than the buffer layer with the properties of the buffer
        // layer.  These layers will be massless anyway, and it avoids any
        // formal calculations with hydrostatically unstable profiles.
        /// The pressure used to calculate the coordinate density [R L2 T-2 ~> Pa] (usually 2e7 Pa =
        /// 2000 dbar).
        Real p_ref = 0.0_rt;
        if (nkmb>0) {
            const Box tmp_bx = box3d(h_bx.smallEnd(0), h_bx.smallEnd(1), 0, h_bx.bigEnd(0), h_bx.bigEnd(1), nz);
            T_tmp_fab.resize(tmp_bx, 1, The_Async_Arena());
            S_tmp_fab.resize(tmp_bx, 1, The_Async_Arena());
            Array4<Real> const T_tmp = T_tmp_fab.array();
            Array4<Real> const S_tmp = S_tmp_fab.array();
            T_use = T_tmp ; S_use = S_tmp;
            p_ref = P_Ref;
            if (bxHbuf.ok()) {
                ParallelFor(bxHbuf, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    T_tmp(i,j,k) = T(i,j,k) ; S_tmp(i,j,k) = S(i,j,k);
                });
            }
            const Box isop_2d = box2d(bxHisop.smallEnd(0), bxHface.smallEnd(1), bxHisop.bigEnd(0),
                                      bxHface.bigEnd(1));
            dispatch_EOS_form("PressureForce_Mont_nonBouss", EOS.form_of_EOS, false, [&](auto form_c, auto)
            {
                constexpr int form = decltype(form_c)::value;
                PFM_isop_TS<form>(isop_2d, bxHisop.smallEnd(2), bxHisop.bigEnd(2), nkmb-1, T, S, p_ref,
                                  Rlay, EOS, dc, T_tmp, S_tmp);
            });
        } else {
            T_use = T ; S_use = S;
            p_ref = 0.0_rt;
        }
        dispatch_EOS_form("PressureForce_Mont_nonBouss", EOS.form_of_EOS, false, [&](auto form_c, auto)
        {
            constexpr int form = decltype(form_c)::value;
            PFM_alpha_star<form>(hface_2d, nz, T_use, S_use, p_ref, EOS, dc, alpha_star);
        });
    } // use_EOS

    if (use_EOS) {
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            M(i,j,nz) = geopot_bot(i,j,0) + p(i,j,nz+1) * alpha_star(i,j,nz);
            for (int k = nz-1; k >= 0; --k) {
                M(i,j,k) = M(i,j,k+1) + p(i,j,k+1) * (alpha_star(i,j,k) - alpha_star(i,j,k+1));
            }
        });
    } else { // not use_EOS
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            /// The specific volume of the bottom layer [R-1 ~> m3 kg-1].
            const Real alpha_Lay_nz = 1.0_rt / (Rlay(nz,0,0));
            M(i,j,nz) = geopot_bot(i,j,0) + p(i,j,nz+1) * alpha_Lay_nz;
            for (int k = nz-1; k >= 0; --k) {
                /// The change in specific volume across each interface [R-1 ~> m3 kg-1].
                const Real dalpha_int = (1.0_rt / (Rlay(k,0,0))) - (1.0_rt / (Rlay(k+1,0,0)));
                M(i,j,k) = M(i,j,k+1) + p(i,j,k+1) * dalpha_int;
            }
        });
    } // use_EOS

    if (CS.GFS_scale < 1.0_rt) {
        // Adjust the Montgomery potential to make this a reduced gravity model.
        const Real GFS_scale = CS.GFS_scale;
        const int ks = bxHface.smallEnd(2);
        const int ke = bxHface.bigEnd(2);
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            ///   A barotropic correction to the Montgomery potentials to enable the use
            /// of a reduced gravity form of the equations [L2 T-2 ~> m2 s-2].
            const Real dM = (GFS_scale - 1.0_rt) * M(i,j,0);
            for (int k = ks; k <= ke; ++k) {
                M(i,j,k) = M(i,j,k) + dM;
            }
        });

        //   Could instead do the following, to avoid taking small differences
        // of large numbers...
        //   do j=Jsq,Jeq+1 ; do i=Isq,Ieq+1
        //     M(i,j,1) = CS%GFS_scale * M(i,j,1)
        //   enddo ; enddo
        //   if (use_EOS) then
        //     do k=2,nz ; do j=Jsq,Jeq+1 ; do i=Isq,Ieq+1
        //       M(i,j,k) = M(i,j,k-1) - p(i,j,K) * (alpha_star(i,j,k-1) - alpha_star(i,j,k))
        //     enddo ; enddo ; enddo
        //   else ! not use_EOS
        //     do k=2,nz ; do j=Jsq,Jeq+1 ; do i=Isq,Ieq+1
        //        M(i,j,k) = M(i,j,k-1) - p(i,j,K) * dalpha_int(K)
        //     enddo ; enddo ; enddo
        //   endif ! use_EOS
    }

    // Note that ddM/dPb = alpha_star(i,j,1)
    if (pbce.p != nullptr) {
        Set_pbce_nonBouss(bxH0, bxHface, p, T_use, S_use, EOS, Rlay, g_Earth, H_to_RZ, H_subroundoff,
                          CS.GFS_scale, pbce, alpha_star);
    }

    //    Calculate the pressure force. On a Cartesian grid,
    //      PFu = - dM/dx   and  PFv = - dM/dy.
    if (use_EOS) {
        ParallelFor(bxU0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            /// Layer thickness after compensation for compressibility [R L2 T-2 ~> Pa].
            const Real dp_star_L = (p(i,j,k+1) - p(i,j,k)) + dp_neglect;
            /// Layer thickness after compensation for compressibility [R L2 T-2 ~> Pa].
            const Real dp_star_R = (p(i+1,j,k+1) - p(i+1,j,k)) + dp_neglect;
            // PFu_bc = p* grad alpha*
            /// The pressure gradient force due to along-layer
            /// compensated density gradients [L T-2 ~> m s-2]
            const Real PFu_bc = (alpha_star(i+1,j,k) - alpha_star(i,j,k)) * (IdxCu(i,j,0) *
                ((dp_star_L*dp_star_R + ((p(i,j,k)*dp_star_R) + (p(i+1,j,k)*dp_star_L))) /
                 (dp_star_L + dp_star_R)));
            PFu(i,j,k) = -(M(i+1,j,k) - M(i,j,k)) * IdxCu(i,j,0) + PFu_bc;
            if (PFu_bc_diag.p != nullptr) PFu_bc_diag(i,j,k) = PFu_bc;
        });
        ParallelFor(bxV0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            /// Layer thickness after compensation for compressibility [R L2 T-2 ~> Pa].
            const Real dp_star_L = (p(i,j,k+1) - p(i,j,k)) + dp_neglect;
            /// Layer thickness after compensation for compressibility [R L2 T-2 ~> Pa].
            const Real dp_star_R = (p(i,j+1,k+1) - p(i,j+1,k)) + dp_neglect;
            /// The pressure gradient force due to along-layer
            /// compensated density gradients [L T-2 ~> m s-2]
            const Real PFv_bc = (alpha_star(i,j+1,k) - alpha_star(i,j,k)) * (IdyCv(i,j,0) *
                ((dp_star_L*dp_star_R + ((p(i,j,k)*dp_star_R) + (p(i,j+1,k)*dp_star_L))) /
                 (dp_star_L + dp_star_R)));
            PFv(i,j,k) = -(M(i,j+1,k) - M(i,j,k)) * IdyCv(i,j,0) + PFv_bc;
            if (PFv_bc_diag.p != nullptr) PFv_bc_diag(i,j,k) = PFv_bc;
        });
    } else { // .not. use_EOS
        ParallelFor(bxU0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            PFu(i,j,k) = -(M(i+1,j,k) - M(i,j,k)) * IdxCu(i,j,0);
        });
        ParallelFor(bxV0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            PFv(i,j,k) = -(M(i,j+1,k) - M(i,j,k)) * IdyCv(i,j,0);
        });
    } // use_EOS
}

///
/// @brief Calculates in-situ densities (rho_star), times G_Earth / Rho0.
///
/// @tparam form     The equation of state to use
/// @param bx        The h-points on both sides of the u and v faces, in a single layer
/// @param nz        The index of the bottom layer
/// @param T         The potential temperature [C ~> degC].
/// @param S         The salinity [S ~> ppt].
/// @param p_ref     The pressure used to calculate the coordinate density [R L2 T-2 ~> Pa]
/// @param G_Rho0    G_Earth / Rho0 [L2 Z-1 T-2 R-1 ~> m4 s-2 kg-1].
/// @param EOS       Equation of state structure
/// @param dc        The parameters of the Wright equations of state
/// @param rho_star  In-situ density divided by the derivative with depth of the corrected e times
///                  (G_Earth/Rho0) [L2 Z-1 T-2 ~> m s-2].
///
template <int form>
void PFM_rho_star(const Box& bx,
                  const int nz,
                  Array4<const Real> const& T,
                  Array4<const Real> const& S,
                  const Real p_ref,
                  const Real G_Rho0,
                  const EOS_C& EOS,
                  const EOS_density_coeffs& dc,
                  Array4<Real>       const& rho_star)
{
    ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        for (int k = 0; k <= nz; ++k) {
            rho_star(i,j,k) = calculate_density_point<form, false>(T(i,j,k), S(i,j,k), p_ref, 0.0_rt, EOS, dc);
            rho_star(i,j,k) = G_Rho0*rho_star(i,j,k);
        }
    });
}

void PressureForce_Mont_Bouss(const Box& bxH0,
                              const Box& bxU0,
                              const Box& bxV0,
                              const Box& bxHface,
                              const Box& bxHbuf,
                              const Box& bxHisop,
                              Array4<const Real> const& h,
                              Array4<const Real> const& T,
                              Array4<const Real> const& S,
                              const Real P_Ref,
                              const EOS_C& EOS,
                              Array4<Real>       const& PFu,
                              Array4<Real>       const& PFv,
                              Array4<const Real> const& bathyT,
                              Array4<const Real> const& meanSL,
                              Array4<const Real> const& IdxCu,
                              Array4<const Real> const& IdyCv,
                              const Real g_Earth,
                              const Real vgrid_Rho0,
                              const Real H_to_Z,
                              const Real Z_to_H,
                              const Real dZ_subroundoff,
                              const int nk_rho_varies,
                              Array4<const Real> const& Rlay,
                              Array4<const Real> const& g_prime,
                              const PF_Mont_opts_CS_C& CS,
                              Array4<Real>       const& PFu_bc_diag,
                              Array4<Real>       const& PFv_bc_diag,
                              Array4<const Real> const& p_atm,
                              Array4<const Real> const& e_sal,
                              Array4<const Real> const& e_tide_eq,
                              Array4<const Real> const& e_tide_sal,
                              Array4<Real>       const& pbce,
                              Array4<Real>       const& eta)
{
    BL_PROFILE("PressureForce_Mont_Bouss");

    /// The index of the bottom layer
    const int nz = bxH0.bigEnd(2);
    /// The number of layers at the top where the density does not track any target density
    const int nkmb = nk_rho_varies;

    const Box h_bx = Box(h);
    const auto box2d = [](int ilo, int jlo, int ihi, int jhi) {
        return Box(IntVect(ilo, jlo, 0), IntVect(ihi, jhi, 0));
    };
    const auto box3d = [](int ilo, int jlo, int klo, int ihi, int jhi, int khi) {
        return Box(IntVect(ilo, jlo, klo), IntVect(ihi, jhi, khi));
    };
    const Box hface_2d = box2d(bxHface.smallEnd(0), bxHface.smallEnd(1), bxHface.bigEnd(0), bxHface.bigEnd(1));
    const Box h_3d = box3d(h_bx.smallEnd(0), h_bx.smallEnd(1), bxH0.smallEnd(2), h_bx.bigEnd(0), h_bx.bigEnd(1), nz);

    /// The Montgomery potential, M = (p/rho + gz) [L2 T-2 ~> m2 s-2].
    FArrayBox M_fab(h_3d, 1, The_Async_Arena());
    Array4<Real> const M = M_fab.array();
    /// In-situ density divided by the derivative with depth of the
    /// corrected e times (G_Earth/Rho0) [L2 Z-1 T-2 ~> m s-2].
    FArrayBox rho_star_fab(h_3d, 1, The_Async_Arena());
    Array4<Real> const rho_star = rho_star_fab.array();
    /// Interface height [Z ~> m].
    /// e may be adjusted (with a nonlinear equation of state) so that
    /// its derivative compensates for the adiabatic compressibility
    /// in seawater, but e will still be close to the interface depth.
    FArrayBox e_fab(box3d(h_bx.smallEnd(0), h_bx.smallEnd(1), bxH0.smallEnd(2), h_bx.bigEnd(0), h_bx.bigEnd(1),
                          nz+1), 1, The_Async_Arena());
    Array4<Real> const e = e_fab.array();
    /// Temporary array of temperatures where layers that are lighter
    /// than the mixed layer have the mixed layer's properties [C ~> degC].
    FArrayBox T_tmp_fab;
    /// Temporary array of salinities where layers that are lighter
    /// than the mixed layer have the mixed layer's properties [S ~> ppt].
    FArrayBox S_tmp_fab;
    /// T_tmp, or T when no layers are replaced [C ~> degC].
    Array4<const Real> T_use;
    /// S_tmp, or S when no layers are replaced [S ~> ppt].
    Array4<const Real> S_use;

    /// If true, use the atmospheric pressure.
    const bool use_p_atm = (p_atm.p != nullptr);
    /// If true, density is calculated from T & S using
    /// an equation of state.
    const bool use_EOS = (EOS.form_of_EOS != 0);

    /// The parameters of the Wright equations of state
    EOS_density_coeffs dc;
    dc.wright      = eos_wright_coeffs();
    dc.wright_full = eos_wright_full_coeffs();
    dc.wright_red  = eos_wright_red_coeffs();

    /// A vertical distance that is so small it is usually lost
    /// in roundoff and can be neglected [Z ~> m].
    const Real dz_neglect = dZ_subroundoff;
    /// 1/Rho0 [R-1 ~> m3 kg-1].
    const Real I_Rho0 = 1.0_rt/CS.Rho0;
    /// G_Earth / Rho0 [L2 Z-1 T-2 R-1 ~> m4 s-2 kg-1].
    const Real G_Rho0 = g_Earth / vgrid_Rho0;
    /// Ratio between gravity applied to top interface and the gravitational acceleration of the
    /// planet [nondim].
    const Real GFS_scale = CS.GFS_scale;

    ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        e(i,j,nz+1) = -bathyT(i,j,0);
    });

    // Calculate and add the self-attraction and loading geopotential anomaly.
    if (CS.calculate_SAL) {
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            e(i,j,nz+1) = e(i,j,nz+1) - e_sal(i,j,0);
        });
    }

    // Calculate and add the tidal geopotential anomaly.
    if (CS.tides) {
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            e(i,j,nz+1) = e(i,j,nz+1) - (e_tide_eq(i,j,0) + e_tide_sal(i,j,0));
        });
    }

    ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
    {
        for (int k = nz; k >= 0; --k) {
            e(i,j,k) = e(i,j,k+1) + h(i,j,k)*H_to_Z;
        }
    });

    if (use_EOS) {
        //   Calculate in-situ densities (rho_star).

        // With a bulk mixed layer, replace the T & S of any layers that are
        // lighter than the buffer layer with the properties of the buffer
        // layer.  These layers will be massless anyway, and it avoids any
        // formal calculations with hydrostatically unstable profiles.

        /// The pressure used to calculate the coordinate density [R L2 T-2 ~> Pa] (usually 2e7 Pa =
        /// 2000 dbar).
        Real p_ref = 0.0_rt;
        if (nkmb>0) {
            const Box tmp_bx = box3d(h_bx.smallEnd(0), h_bx.smallEnd(1), 0, h_bx.bigEnd(0), h_bx.bigEnd(1), nz);
            T_tmp_fab.resize(tmp_bx, 1, The_Async_Arena());
            S_tmp_fab.resize(tmp_bx, 1, The_Async_Arena());
            Array4<Real> const T_tmp = T_tmp_fab.array();
            Array4<Real> const S_tmp = S_tmp_fab.array();
            T_use = T_tmp ; S_use = S_tmp;

            p_ref = P_Ref;
            if (bxHbuf.ok()) {
                ParallelFor(bxHbuf, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    T_tmp(i,j,k) = T(i,j,k) ; S_tmp(i,j,k) = S(i,j,k);
                });
            }
            const Box isop_2d = box2d(bxHisop.smallEnd(0), bxHface.smallEnd(1), bxHisop.bigEnd(0),
                                      bxHface.bigEnd(1));
            dispatch_EOS_form("PressureForce_Mont_Bouss", EOS.form_of_EOS, false, [&](auto form_c, auto)
            {
                constexpr int form = decltype(form_c)::value;
                PFM_isop_TS<form>(isop_2d, bxHisop.smallEnd(2), bxHisop.bigEnd(2), nkmb-1, T, S, p_ref,
                                  Rlay, EOS, dc, T_tmp, S_tmp);
            });
        } else {
            T_use = T ; S_use = S;
            p_ref = 0.0_rt;
        }

        // This no longer includes any pressure dependency, since this routine
        // will come down with a fatal error if there is any compressibility.
        dispatch_EOS_form("PressureForce_Mont_Bouss", EOS.form_of_EOS, false, [&](auto form_c, auto)
        {
            constexpr int form = decltype(form_c)::value;
            PFM_rho_star<form>(hface_2d, nz, T_use, S_use, p_ref, G_Rho0, EOS, dc, rho_star);
        });
    } // use_EOS

    //    Here the layer Montgomery potentials, M, are calculated.
    if (use_EOS) {
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            M(i,j,0) = GFS_scale * (rho_star(i,j,0) * e(i,j,0));
            if (use_p_atm) M(i,j,0) = M(i,j,0) + p_atm(i,j,0) * I_Rho0;
            for (int k = 1; k <= nz; ++k) {
                M(i,j,k) = M(i,j,k-1) + (rho_star(i,j,k) - rho_star(i,j,k-1)) * e(i,j,k);
            }
        });
    } else { // not use_EOS
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            M(i,j,0) = g_prime(0,0,0) * e(i,j,0);
            if (use_p_atm) M(i,j,0) = M(i,j,0) + p_atm(i,j,0) * I_Rho0;
            for (int k = 1; k <= nz; ++k) {
                M(i,j,k) = M(i,j,k-1) + g_prime(k,0,0) * e(i,j,k);
            }
        });
    } // use_EOS

    if (pbce.p != nullptr) {
        Set_pbce_Bouss(bxH0, bxHface, e, T_use, S_use, EOS, meanSL, g_prime, g_Earth, vgrid_Rho0, H_to_Z,
                       dZ_subroundoff, CS.Rho0, CS.GFS_scale, pbce, rho_star);
    }

    //    Calculate the pressure force. On a Cartesian grid,
    //      PFu = - dM/dx   and  PFv = - dM/dy.
    if (use_EOS) {
        ParallelFor(bxU0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            /// Layer thickness after compensation for compressibility [Z ~> m].
            const Real h_star_L = (e(i,j,k) - e(i,j,k+1)) + dz_neglect;
            /// Layer thickness after compensation for compressibility [Z ~> m].
            const Real h_star_R = (e(i+1,j,k) - e(i+1,j,k+1)) + dz_neglect;
            /// The pressure gradient force due to along-layer
            /// compensated density gradients [L T-2 ~> m s-2]
            const Real PFu_bc = -1.0_rt*(rho_star(i+1,j,k) - rho_star(i,j,k)) * (IdxCu(i,j,0) *
                ((h_star_L * h_star_R - ((e(i,j,k) * h_star_R) +
                (e(i+1,j,k) * h_star_L))) / (h_star_L + h_star_R)));
            PFu(i,j,k) = -(M(i+1,j,k) - M(i,j,k)) * IdxCu(i,j,0) + PFu_bc;
            if (PFu_bc_diag.p != nullptr) PFu_bc_diag(i,j,k) = PFu_bc;
        });
        ParallelFor(bxV0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            /// Layer thickness after compensation for compressibility [Z ~> m].
            const Real h_star_L = (e(i,j,k) - e(i,j,k+1)) + dz_neglect;
            /// Layer thickness after compensation for compressibility [Z ~> m].
            const Real h_star_R = (e(i,j+1,k) - e(i,j+1,k+1)) + dz_neglect;
            /// The pressure gradient force due to along-layer
            /// compensated density gradients [L T-2 ~> m s-2]
            const Real PFv_bc = -1.0_rt*(rho_star(i,j+1,k) - rho_star(i,j,k)) * (IdyCv(i,j,0) *
                ((h_star_L * h_star_R - ((e(i,j,k) * h_star_R) +
                (e(i,j+1,k) * h_star_L))) / (h_star_L + h_star_R)));
            PFv(i,j,k) = -(M(i,j+1,k) - M(i,j,k)) * IdyCv(i,j,0) + PFv_bc;
            if (PFv_bc_diag.p != nullptr) PFv_bc_diag(i,j,k) = PFv_bc;
        });
    } else { // .not. use_EOS
        ParallelFor(bxU0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            PFu(i,j,k) = -(M(i+1,j,k) - M(i,j,k)) * IdxCu(i,j,0);
        });
        ParallelFor(bxV0, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
        {
            PFv(i,j,k) = -(M(i,j+1,k) - M(i,j,k)) * IdyCv(i,j,0);
        });
    } // use_EOS

    if (eta.p != nullptr) {
        // eta is the sea surface height relative to a time-invariant geoid, for
        // comparison with what is used for eta in btstep.  See how e was calculated
        // about 200 lines above.
        ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
        {
            eta(i,j,0) = e(i,j,0)*Z_to_H;
        });
        if (CS.tides) {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                eta(i,j,0) = eta(i,j,0) + (e_tide_eq(i,j,0)+e_tide_sal(i,j,0))*Z_to_H;
            });
        }
        if (CS.calculate_SAL) {
            ParallelFor(hface_2d, [=] AMREX_GPU_DEVICE (int i, int j, int) noexcept
            {
                eta(i,j,0) = eta(i,j,0) + e_sal(i,j,0)*Z_to_H;
            });
        }
    }
}

} // namespace MOM
