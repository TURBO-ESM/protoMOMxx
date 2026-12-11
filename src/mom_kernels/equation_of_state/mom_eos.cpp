// SKILLS: 0.3.3
///
/// @file mom_eos.cpp
/// @brief Box-level AMReX kernels for the MOM6 equation of state routines that select among the
///        forms of the equation of state.
///
#include <AMReX.H>

#include "mom_eos.hpp"
#include "mom_eos_linear.hpp"
#include "mom_eos_wright.hpp"
#include "mom_eos_wright_full.hpp"
#include "mom_eos_wright_red.hpp"

using namespace amrex;
using namespace amrex::literals;

namespace MOM {

void analytic_int_density_dz(const Box& bxH0,
                             const Box& bxU0,
                             const Box& bxV0,
                             const Box& bxHface,
                             Array4<const Real> const& T,
                             Array4<const Real> const& S,
                             Array4<const Real> const& e,
                             const Real rho_ref,
                             const Real rho_0,
                             const Real G_e,
                             const EOS_C& EOS,
                             Array4<Real>       const& dpa,
                             Array4<Real>       const& intz_dpa,
                             Array4<Real>       const& intx_dpa,
                             Array4<Real>       const& inty_dpa,
                             Array4<const Real> const& bathyT,
                             Array4<const Real> const& SSH,
                             const Real dz_neglect,
                             const int MassWghtInterp,
                             Array4<const Real> const& Z_0p)
{
    BL_PROFILE("analytic_int_density_dz");

    /// A multiplicative factor by which to scale density from kg m-3 to the
    /// desired units [R m3 kg-1 ~> 1]
    Real rho_scale;
    /// A factor to convert drho_dT to the desired units [R degC m3 C-1 kg-1 ~> 1]
    Real dRdT_scale;
    /// A factor to convert drho_dS to the desired units [R ppt m3 S-1 kg-1 ~> 1]
    Real dRdS_scale;
    /// A factor to convert drho_dp to the desired units [T-2 L2 s2 m-2 ~> 1]
    Real dRdp_scale;
    /// A multiplicative factor to convert pressure into Pa [Pa T2 R-1 L-2 ~> 1]
    Real pres_scale;

    switch (EOS.form_of_EOS)
    {
        case EOS_LINEAR:
            rho_scale = EOS.kg_m3_to_R;
            dRdT_scale = EOS.kg_m3_to_R * EOS.C_to_degC;
            dRdS_scale = EOS.kg_m3_to_R * EOS.S_to_ppt;
            dRdp_scale = EOS.kg_m3_to_R * EOS.RL2_T2_to_Pa;
            if ((rho_scale != 1.0_rt) || (dRdT_scale != 1.0_rt) || (dRdS_scale != 1.0_rt) ||
                (dRdp_scale != 1.0_rt))
            {
                int_density_dz_linear(bxH0, bxU0, bxV0, bxHface, T, S, e, rho_ref, rho_0, G_e,
                                      rho_scale * EOS.Rho_T0_S0, dRdT_scale * EOS.dRho_dT,
                                      dRdS_scale * EOS.dRho_dS, dRdp_scale * EOS.dRho_dp, dpa, intz_dpa,
                                      intx_dpa, inty_dpa, bathyT, SSH, dz_neglect, MassWghtInterp, Z_0p);
            }
            else
            {
                int_density_dz_linear(bxH0, bxU0, bxV0, bxHface, T, S, e, rho_ref, rho_0, G_e, EOS.Rho_T0_S0,
                                      EOS.dRho_dT, EOS.dRho_dS, EOS.dRho_dp, dpa, intz_dpa, intx_dpa, inty_dpa,
                                      bathyT, SSH, dz_neglect, MassWghtInterp, Z_0p);
            }
            break;
        case EOS_WRIGHT:
            rho_scale = EOS.kg_m3_to_R;
            pres_scale = EOS.RL2_T2_to_Pa;
            if ((rho_scale != 1.0_rt) || (pres_scale != 1.0_rt) || (EOS.C_to_degC != 1.0_rt) ||
                (EOS.S_to_ppt != 1.0_rt))
            {
                int_density_dz_wright(bxH0, bxU0, bxV0, bxHface, T, S, e, rho_ref, rho_0, G_e, dpa, intz_dpa,
                                      intx_dpa, inty_dpa, bathyT, SSH, dz_neglect, MassWghtInterp, rho_scale,
                                      pres_scale, EOS.C_to_degC, EOS.S_to_ppt, Z_0p);
            }
            else
            {
                int_density_dz_wright(bxH0, bxU0, bxV0, bxHface, T, S, e, rho_ref, rho_0, G_e, dpa, intz_dpa,
                                      intx_dpa, inty_dpa, bathyT, SSH, dz_neglect, MassWghtInterp, 1.0_rt,
                                      1.0_rt, 1.0_rt, 1.0_rt, Z_0p);
            }
            break;
        case EOS_WRIGHT_FULL:
            rho_scale = EOS.kg_m3_to_R;
            pres_scale = EOS.RL2_T2_to_Pa;
            if ((rho_scale != 1.0_rt) || (pres_scale != 1.0_rt) || (EOS.C_to_degC != 1.0_rt) ||
                (EOS.S_to_ppt != 1.0_rt))
            {
                int_density_dz_wright_full(bxH0, bxU0, bxV0, bxHface, T, S, e, rho_ref, rho_0, G_e, dpa,
                                           intz_dpa, intx_dpa, inty_dpa, bathyT, SSH, dz_neglect,
                                           MassWghtInterp, rho_scale, pres_scale, EOS.C_to_degC, EOS.S_to_ppt,
                                           Z_0p);
            }
            else
            {
                int_density_dz_wright_full(bxH0, bxU0, bxV0, bxHface, T, S, e, rho_ref, rho_0, G_e, dpa,
                                           intz_dpa, intx_dpa, inty_dpa, bathyT, SSH, dz_neglect,
                                           MassWghtInterp, 1.0_rt, 1.0_rt, 1.0_rt, 1.0_rt, Z_0p);
            }
            break;
        case EOS_WRIGHT_REDUCED:
            rho_scale = EOS.kg_m3_to_R;
            pres_scale = EOS.RL2_T2_to_Pa;
            if ((rho_scale != 1.0_rt) || (pres_scale != 1.0_rt) || (EOS.C_to_degC != 1.0_rt) ||
                (EOS.S_to_ppt != 1.0_rt))
            {
                int_density_dz_wright_red(bxH0, bxU0, bxV0, bxHface, T, S, e, rho_ref, rho_0, G_e, dpa,
                                          intz_dpa, intx_dpa, inty_dpa, bathyT, SSH, dz_neglect,
                                          MassWghtInterp, rho_scale, pres_scale, EOS.C_to_degC, EOS.S_to_ppt,
                                          Z_0p);
            }
            else
            {
                int_density_dz_wright_red(bxH0, bxU0, bxV0, bxHface, T, S, e, rho_ref, rho_0, G_e, dpa,
                                          intz_dpa, intx_dpa, inty_dpa, bathyT, SSH, dz_neglect,
                                          MassWghtInterp, 1.0_rt, 1.0_rt, 1.0_rt, 1.0_rt, Z_0p);
            }
            break;
        default:
            amrex::Abort("analytic_int_density_dz: No analytic integration option is available with this EOS!");
    }
}

void analytic_int_specific_vol_dp(const Box& bxH0,
                                  const Box& bxQ0,
                                  const Box& bxU0,
                                  const Box& bxV0,
                                  const Box& bxHdza,
                                  Array4<const Real> const& T,
                                  Array4<const Real> const& S,
                                  Array4<const Real> const& p,
                                  const Real alpha_ref,
                                  const EOS_C& EOS,
                                  Array4<Real>       const& dza,
                                  Array4<Real>       const& intp_dza,
                                  Array4<Real>       const& intx_dza,
                                  Array4<Real>       const& inty_dza,
                                  Array4<const Real> const& bathyP,
                                  Array4<const Real> const& P_surf,
                                  const Real dP_tiny,
                                  const int MassWghtInterp)
{
    BL_PROFILE("analytic_int_specific_vol_dp");

    /// A factor to convert drho_dT to the desired units [R degC m3 C-1 kg-1 ~> 1]
    Real dRdT_scale;
    /// A factor to convert drho_dS to the desired units [R ppt m3 S-1 kg-1 ~> 1]
    Real dRdS_scale;
    /// A factor to convert drho_dp to the desired units [T-2 L2 s2 m-2 ~> 1]
    Real dRdp_scale;

    switch (EOS.form_of_EOS)
    {
        case EOS_LINEAR:
            dRdT_scale = EOS.kg_m3_to_R * EOS.C_to_degC;
            dRdS_scale = EOS.kg_m3_to_R * EOS.S_to_ppt;
            dRdp_scale = EOS.kg_m3_to_R * EOS.RL2_T2_to_Pa;
            int_spec_vol_dp_linear(bxH0, bxQ0, bxHdza, T, S, p, alpha_ref, EOS.kg_m3_to_R * EOS.Rho_T0_S0,
                                   dRdT_scale * EOS.dRho_dT, dRdS_scale * EOS.dRho_dS, dRdp_scale * EOS.dRho_dp, dza,
                                   intp_dza, intx_dza, inty_dza, bathyP, P_surf, dP_tiny, MassWghtInterp);
            break;
        case EOS_WRIGHT:
            int_spec_vol_dp_wright(bxH0, bxU0, bxV0, bxHdza, T, S, p, alpha_ref, dza, intp_dza, intx_dza, inty_dza,
                                   bathyP, P_surf, dP_tiny, MassWghtInterp, EOS.R_to_kg_m3, EOS.RL2_T2_to_Pa,
                                   EOS.C_to_degC, EOS.S_to_ppt);
            break;
        case EOS_WRIGHT_FULL:
            int_spec_vol_dp_wright_full(bxH0, bxU0, bxV0, bxHdza, T, S, p, alpha_ref, dza, intp_dza, intx_dza,
                                        inty_dza, bathyP, P_surf, dP_tiny, MassWghtInterp, EOS.R_to_kg_m3,
                                        EOS.RL2_T2_to_Pa, EOS.C_to_degC, EOS.S_to_ppt);
            break;
        case EOS_WRIGHT_REDUCED:
            int_spec_vol_dp_wright_red(bxH0, bxU0, bxV0, bxHdza, T, S, p, alpha_ref, dza, intp_dza, intx_dza,
                                       inty_dza, bathyP, P_surf, dP_tiny, MassWghtInterp, EOS.R_to_kg_m3,
                                       EOS.RL2_T2_to_Pa, EOS.C_to_degC, EOS.S_to_ppt);
            break;
        default:
            amrex::Abort("analytic_int_specific_vol_dp: No analytic integration option is available with this EOS!");
    }
}

} // namespace MOM
