// SKILLS: 0.3.3
///
/// @file mom_pressureforce.cpp
/// @brief Box-level AMReX kernel for the root of the MOM6 pressure force call tree.
///
#include <AMReX.H>

#include "mom_pressureforce.hpp"

using namespace amrex;

namespace MOM {

void PressureForce_TR(const Box& bxH0,
                      const Box& bxQ0,
                      const Box& bxU0,
                      const Box& bxV0,
                      const Box& bxHface,
                      const Box& bxHbuf,
                      const Box& bxHisop,
                      const Box& bxHhalo,
                      const Box& bxUintf,
                      const Box& bxVintf,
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
                      Array4<const Real> const& mask2dCu,
                      Array4<const Real> const& mask2dCv,
                      const Real Z_ref,
                      const bool Boussinesq,
                      const bool Analytic_FV_PGF,
                      const Real FV_g_Earth,
                      const Real FV_Rho0,
                      const Real FV_H_to_Z,
                      const Real FV_Z_to_H,
                      const Real FV_H_to_RZ,
                      const Real FV_H_subroundoff,
                      const Real FV_dZ_subroundoff,
                      const int FV_nk_rho_varies,
                      const bool FV_semi_Boussinesq,
                      Array4<const Real> const& FV_Rlay,
                      Array4<const Real> const& FV_g_prime,
                      const PF_FV_opts_CS_C& FV_opts,
                      const Real Mont_g_Earth,
                      const Real Mont_Rho0,
                      const Real Mont_H_to_Z,
                      const Real Mont_Z_to_H,
                      const Real Mont_H_to_RZ,
                      const Real Mont_H_subroundoff,
                      const Real Mont_dZ_subroundoff,
                      const int Mont_nk_rho_varies,
                      Array4<const Real> const& Mont_Rlay,
                      Array4<const Real> const& Mont_g_prime,
                      const PF_Mont_opts_CS_C& Mont_opts,
                      Array4<Real>       const& PFu_bc,
                      Array4<Real>       const& PFv_bc,
                      const bool use_tidal_sal_file,
                      const bool use_tidal_sal_prev,
                      const Real sal_scalar,
                      const int nc,
                      const Real* freq,
                      const Real* phase0,
                      const Real* amp,
                      const Real* love_no,
                      const int* tide_struct,
                      const Real* tide_fn,
                      const Real* tide_un,
                      Array4<const Real> const& sin_struct,
                      Array4<const Real> const& cos_struct,
                      Array4<const Real> const& cosphasesal,
                      Array4<const Real> const& sinphasesal,
                      Array4<const Real> const& ampsal,
                      Array4<const Real> const& cosphase_prev,
                      Array4<const Real> const& sinphase_prev,
                      Array4<const Real> const& amp_prev,
                      const Real now,
                      const bool have_ALE,
                      Array4<Real>       const& sal_u,
                      Array4<Real>       const& sal_v,
                      Array4<Real>       const& tides_u,
                      Array4<Real>       const& tides_v,
                      Array4<const Real> const& p_atm,
                      Array4<Real>       const& e_sal,
                      Array4<Real>       const& e_tidal_eq,
                      Array4<Real>       const& e_tidal_sal,
                      Array4<Real>       const& e_sal_and_tide,
                      Array4<Real>       const& e_sal_diag,
                      Array4<Real>       const& MassWt_u,
                      Array4<Real>       const& MassWt_v,
                      Array4<Real>       const& p_stanley,
                      Array4<Real>       const& T_t,
                      Array4<Real>       const& T_b,
                      Array4<Real>       const& S_t,
                      Array4<Real>       const& S_b,
                      Array4<Real>       const& pbce,
                      Array4<Real>       const& eta)
{
    BL_PROFILE("PressureForce_TR");

    if (Analytic_FV_PGF) {
        if (Boussinesq) {
            PressureForce_FV_Bouss(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, bxUintf, bxVintf, h, T, S, P_Ref,
                                   EOS, PFu, PFv, Z_ref, bathyT, meanSL, IdxCu, IdyCv, mask2dCu, mask2dCv, FV_g_Earth,
                                   FV_Rho0, FV_H_to_Z, FV_Z_to_H, FV_H_to_RZ, FV_H_subroundoff, FV_dZ_subroundoff,
                                   FV_nk_rho_varies, FV_Rlay, FV_g_prime, FV_opts, have_ALE, sal_u, sal_v, tides_u,
                                   tides_v, p_atm, e_sal, e_tidal_eq, e_tidal_sal, e_sal_and_tide, e_sal_diag, MassWt_u,
                                   MassWt_v, p_stanley, T_t, T_b, S_t, S_b, pbce, eta);
        } else {
            PressureForce_FV_nonBouss(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, bxUintf, bxVintf, h, T, S,
                                      P_Ref, EOS, PFu, PFv, Z_ref, bathyT, meanSL, IdxCu, IdyCv, mask2dCu, mask2dCv,
                                      FV_g_Earth, FV_H_to_RZ, FV_H_subroundoff, FV_semi_Boussinesq, FV_nk_rho_varies,
                                      FV_Rlay, FV_opts, use_tidal_sal_file, use_tidal_sal_prev, sal_scalar, nc, freq,
                                      phase0, amp, love_no, tide_struct, tide_fn, tide_un, sin_struct, cos_struct,
                                      cosphasesal, sinphasesal, ampsal, cosphase_prev, sinphase_prev, amp_prev, now,
                                      have_ALE, sal_u, sal_v, tides_u, tides_v, p_atm, e_tidal_eq, e_tidal_sal,
                                      e_sal_and_tide, e_sal_diag, MassWt_u, MassWt_v, T_t, T_b, S_t, S_b, pbce, eta);
        }
    } else {
        if (Boussinesq) {
            PressureForce_Mont_Bouss(bxH0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, h, T, S, P_Ref, EOS, PFu, PFv, bathyT,
                                     meanSL, IdxCu, IdyCv, Mont_g_Earth, Mont_Rho0, Mont_H_to_Z, Mont_Z_to_H,
                                     Mont_dZ_subroundoff, Mont_nk_rho_varies, Mont_Rlay, Mont_g_prime, Mont_opts,
                                     PFu_bc, PFv_bc, p_atm, e_sal, e_tidal_eq, e_tidal_sal, pbce, eta);
        } else {
            PressureForce_Mont_nonBouss(bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, bxHhalo, h, T, S, P_Ref, EOS,
                                        PFu, PFv, bathyT, meanSL, IdxCu, IdyCv, Mont_g_Earth, Mont_H_to_RZ,
                                        Mont_H_subroundoff, Mont_nk_rho_varies, Mont_Rlay, Mont_opts, PFu_bc, PFv_bc,
                                        p_atm, e_sal, e_tidal_eq, e_tidal_sal, pbce, eta);
        }
    }
}

} // namespace MOM
