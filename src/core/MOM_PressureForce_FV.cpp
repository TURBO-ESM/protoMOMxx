#include "MOM_PressureForce_FV.hpp"

#include <vector>

#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>
#include <AMReX_MFIter.H>

#include "MOM_domains.hpp"
#include "MOM_logger.hpp"

namespace MOM {

namespace {

#ifdef AMREX_USE_GPU
constexpr int default_nkblock = 0;      // Default k block size for PLM density integrals [nondim]
constexpr int default_njblock_plm = 0;  // Default j block size for PLM density integrals [nondim]
#else
constexpr int default_nkblock = 1;      // Default k block size for PLM density integrals [nondim]
constexpr int default_njblock_plm = 1;  // Default j block size for PLM density integrals [nondim]
#endif
constexpr int default_niblock_plm = 0;  // Default i block size for PLM density integrals [nondim]

/// @brief A device copy of a host vector.
/// @param host The host vector.
/// @return The device vector.
amrex::Gpu::DeviceVector<amrex::Real> to_device(const std::vector<amrex::Real> &host) {
  amrex::Gpu::DeviceVector<amrex::Real> dev(host.size());
  amrex::Gpu::copy(amrex::Gpu::hostToDevice, host.begin(), host.end(), dev.begin());
  return dev;
}

/// @brief A 1-D view of a device vector, indexed as (k,0,0) from k = 0.
/// @param v The device vector.
/// @return The view.
amrex::Array4<const amrex::Real> view_1d(const amrex::Gpu::DeviceVector<amrex::Real> &v) {
  return amrex::Array4<const amrex::Real>(v.data(), amrex::Dim3{0, 0, 0},
                                          amrex::Dim3{static_cast<int>(v.size()), 1, 1}, 1);
}

} // namespace

PressureForceFV make_pressure_force_FV(const Grid &G, const VerticalGrid &GV,
                                       RuntimeParams &params) {

  params.doc_module("MOM_PressureForce_FV", "");

  PressureForceFV PF{.G = G, .GV = GV};

  // MOM6 also reads DEBUG here, which it uses only with an equation of state.
  params.get("RHO_PGF_REF", PF.rho_ref,
             {.default_value = GV.Rho0(),
              .desc = "The reference density that is subtracted off when calculating pressure "
                      "gradient forces.  Its inverse is subtracted off of specific volumes when "
                      "in non-Boussinesq mode.  The default is RHO_0.",
              .units = "kg m-3"});
  bool enable_bugs = true;
  params.get("ENABLE_BUGS_BY_DEFAULT", enable_bugs,
             {.default_value = true, .do_not_log = true});  // MOM6 logs it from MOM.F90.
  params.get("RHO_PGF_REF_BUG", PF.rho_ref_bug,
             {.default_value = enable_bugs,
              .desc = "If true, recover a bug that RHO_0 (the mean seawater density in Boussinesq mode) "
                      "and RHO_PGF_REF (the subtracted reference density in finite volume pressure "
                      "gradient forces) are incorrectly interchanged in several instances in Boussinesq mode."});

  bool tides = false;
  params.get("TIDES", tides,
             {.default_value = false,
              .desc = "If true, apply tidal momentum forcing."});
  if (tides) {
    // defer: the tidal forcing, with TIDES_ANSWER_DATE and BOUSSINESQ_SAL_TIDES.
    logger::fatal("make_pressure_force_FV: Tidal forcing (TIDES = True) "
                  "is not implemented yet.");
  }
  bool calculate_SAL = false;
  params.get("CALCULATE_SAL", calculate_SAL,
             {.default_value = tides,
              .desc = "If true, calculate self-attraction and loading."});
  if (calculate_SAL) {
    // defer: the self-attraction and loading, with SAL_USE_BPA and
    //        BOUSSINESQ_SAL_TIDES.
    logger::fatal("make_pressure_force_FV: Self-attraction and loading "
                  "(CALCULATE_SAL = True) is not implemented yet.");
  }

  bool use_temperature = true;
  params.get("ENABLE_THERMODYNAMICS", use_temperature,
             {.default_value = true,
              .desc = "If true, Temperature and salinity are used as state variables.",
              .do_not_log = true});
  bool use_EOS = use_temperature;
  params.get("USE_EOS", use_EOS,
             {.default_value = use_temperature,
              .desc = "If true,  density is calculated from temperature and "
                      "salinity with an equation of state.  If USE_EOS is "
                      "true, ENABLE_THERMODYNAMICS must be true as well.",
              .do_not_log = true});
  if (use_EOS) {
    // defer: the pressure integrals with an equation of state.
    logger::fatal("make_pressure_force_FV: The pressure gradient with an equation of state "
                  "(USE_EOS = True) is not implemented yet.");
  }

  // Without an equation of state, the options from here up to USE_STANLEY_PGF
  // have no effect. They are read so that the parameter doc matches MOM6's.
  bool use_SSH_in_Z0p = false;
  params.get("SSH_IN_EOS_PRESSURE_FOR_PGF", use_SSH_in_Z0p,
             {.default_value = false,
              .desc = "If true, include contributions from the sea surface height in the height-based "
                      "pressure used in the equation of state calculations for the Boussinesq pressure "
                      "gradient forces, including adjustments for atmospheric or sea-ice pressure.",
              .do_not_log = !GV.Boussinesq()});

  bool use_ALE = false;
  params.get("USE_REGRIDDING", use_ALE,
             {.default_value = false,
              .desc = "If True, use the ALE algorithm (regridding/remapping). "
                      "If False, use the layered isopycnal algorithm.",
              .do_not_log = true});  // MOM6 logs it from MOM.F90.
  bool useMassWghtInterp = false;
  params.get("MASS_WEIGHT_IN_PRESSURE_GRADIENT", useMassWghtInterp,
             {.default_value = false,
              .desc = "If true, use mass weighting when interpolating T/S for integrals "
                      "near the bathymetry in FV pressure gradient calculations."});
  bool MassWghtInterpTop = useMassWghtInterp;
  params.get("MASS_WEIGHT_IN_PRESSURE_GRADIENT_TOP", MassWghtInterpTop,
             {.default_value = useMassWghtInterp,
              .desc = "If true and MASS_WEIGHT_IN_PRESSURE_GRADIENT is true, use mass weighting when "
                      "interpolating T/S for integrals near the top of the water column in FV "
                      "pressure gradient calculations. "});
  bool MassWghtInterp_NonBous_bug = false;
  params.get("MASS_WEIGHT_IN_PGF_NONBOUS_BUG", MassWghtInterp_NonBous_bug,
             {.default_value = false,
              .desc = "If true, use a masking bug in non-Boussinesq calculations with mass weighting "
                      "when interpolating T/S for integrals near the bathymetry in FV pressure "
                      "gradient calculations.",
              .do_not_log = GV.Boussinesq() || !useMassWghtInterp});
  bool MassWghtInterpVanOnly = false;
  params.get("MASS_WEIGHT_IN_PGF_VANISHED_ONLY", MassWghtInterpVanOnly,
             {.default_value = false,
              .desc = "If true, use mass weighting when interpolating T/S for integrals "
                      "only if one side is vanished according to RESET_INTXPA_H_NONVANISHED. "});

  bool correction_intxpa = false;
  params.get("CORRECTION_INTXPA", correction_intxpa,
             {.default_value = false,
              .desc = "If true, use a correction for surface pressure curvature in intx_pa.",
              .do_not_log = !use_EOS});
  bool reset_intxpa_integral = false;
  params.get("RESET_INTXPA_INTEGRAL", reset_intxpa_integral,
             {.default_value = false,
              .desc = "If true, reset INTXPA to match pressures at first nonvanished cell. "
                      "Includes pressure correction.",
              .do_not_log = !use_EOS});
  bool reset_intxpa_flattest = false;
  params.get("RESET_INTXPA_INTEGRAL_FLATTEST", reset_intxpa_flattest,
             {.default_value = false,
              .desc = "If true, use flattest interface as reference interface where there is no "
                      "better choice for RESET_INTXPA_INTEGRAL. Otherwise, use surface interface.",
              .do_not_log = !use_EOS});
  // MOM6 turns these three off without an equation of state.
  correction_intxpa = false;
  reset_intxpa_integral = false;
  reset_intxpa_flattest = false;
  amrex::Real h_nonvanished = 0.0;
  params.get("RESET_INTXPA_H_NONVANISHED", h_nonvanished,
             {.default_value = 1.0e-6,
              .desc = "A minimal layer thickness that indicates that a layer is thick enough to usefully "
                      "reestimate the pressure integral across the interface below.",
              .units = "m",
              .do_not_log = !reset_intxpa_integral});
  bool use_inaccurate_pgf_rho_anom = false;
  params.get("USE_INACCURATE_PGF_RHO_ANOM", use_inaccurate_pgf_rho_anom,
             {.default_value = false,
              .desc = "If true, use a form of the PGF that uses the reference density "
                      "in an inaccurate way. This is not recommended."});
  bool reconstruct = use_ALE;
  params.get("RECONSTRUCT_FOR_PRESSURE", reconstruct,
             {.default_value = use_ALE,
              .desc = "If True, use vertical reconstruction of T & S within "
                      "the integrals of the FV pressure gradient calculation. "
                      "If False, use the constant-by-layer algorithm. "
                      "The default is set by USE_REGRIDDING."});
  int recon_scheme = 1;
  params.get("PRESSURE_RECONSTRUCTION_SCHEME", recon_scheme,
             {.default_value = 1,
              .desc = "Order of vertical reconstruction of T/S to use in the "
                      "integrals within the FV pressure gradient calculation.\n"
                      " 0: PCM or no reconstruction.\n"
                      " 1: PLM reconstruction.\n"
                      " 2: PPM reconstruction.\n"
                      " 3: PLM with least squares slope."});
  bool boundary_extrap = true;
  params.get("BOUNDARY_EXTRAPOLATION_PRESSURE", boundary_extrap,
             {.default_value = true,
              .desc = "If true, the reconstruction of T & S for pressure in "
                      "boundary cells is extrapolated, rather than using PCM "
                      "in these cells. If true, the same order polynomial is "
                      "used as is used for the interior cells."});
  bool use_stanley_pgf = false;
  params.get("USE_STANLEY_PGF", use_stanley_pgf,
             {.default_value = false,
              .desc = "If true, turn on Stanley SGS T variance parameterization "
                      "in PGF code."});
  if (use_stanley_pgf) {
    // defer: the Stanley parameterization, with STANLEY_COEFF.
    logger::fatal("make_pressure_force_FV: The Stanley parameterization "
                  "(USE_STANLEY_PGF = True) is not implemented yet.");
  }

  PF.GFS_scale = 1.0;
  if (GV.g_prime()[0] != GV.g_Earth()) PF.GFS_scale = GV.g_prime()[0] / GV.g_Earth();
  // defer: MOM6 writes GFS / G_EARTH to the log here (log_param).

  // The options in the form the kernel takes.
  PF_FV_opts_CS_C &opts = PF.opts;
  opts.calculate_SAL = calculate_SAL;
  opts.sal_use_bpa = false;
  opts.tides = tides;
  opts.rho_ref = PF.rho_ref;
  opts.rho_ref_bug = PF.rho_ref_bug;
  opts.GFS_scale = PF.GFS_scale;
  opts.MassWghtInterp = 0;
  if (useMassWghtInterp) opts.MassWghtInterp |= 1;
  if (MassWghtInterpTop) opts.MassWghtInterp |= 2;
  if (!GV.Boussinesq() && MassWghtInterp_NonBous_bug) opts.MassWghtInterp |= 8;
  opts.correction_intxpa = correction_intxpa;
  opts.reset_intxpa_integral = reset_intxpa_integral;
  opts.MassWghtInterpVanOnly = MassWghtInterpVanOnly;
  opts.reset_intxpa_flattest = reset_intxpa_flattest;
  // m_to_H is 1 in the Boussinesq mode.
  opts.h_nonvanished = h_nonvanished;
  opts.use_inaccurate_pgf_rho_anom = use_inaccurate_pgf_rho_anom;
  opts.reconstruct = reconstruct;
  opts.Recon_Scheme = recon_scheme;
  opts.debug = false;
  opts.use_SSH_in_Z0p = use_SSH_in_Z0p;
  opts.use_stanley_pgf = use_stanley_pgf;
  opts.bq_sal_tides = false;
  opts.tides_answer_date = 99991231;
  // defer: PGF_PLM_NKBLOCK, PGF_PLM_NIBLOCK and PGF_PLM_NJBLOCK, which only
  //        the pressure integrals with an equation of state read. Their
  //        defaults are used.
  opts.nkblock = default_nkblock;
  opts.niblock_plm = default_niblock_plm;
  opts.njblock_plm = default_njblock_plm;
  // defer: the diagnostics, so none is requested.
  opts.do_MassWt_diag = false;
  opts.do_e_tide_diag = false;
  opts.do_e_sal_diag = false;
  opts.do_p_stanley_diag = false;
  opts.do_rho_pgf_diag = false;
  opts.do_rho_stanley_pgf_diag = false;

  PF.Rlay = to_device(GV.Rlay());
  PF.g_prime = to_device(GV.g_prime());
  amrex::Gpu::streamSynchronize();

  return PF;
}

void PressureForceFV::PressureForce_FV_Bouss(const amrex::MultiFab &h, amrex::MultiFab &PFu,
                                             amrex::MultiFab &PFv) const {
  // MOM6 finds the interface heights one point into the halo, so h needs 1
  // ghost cell.
  check_field(h, Stagger::Cell, 1, "PressureForce_FV_Bouss", "h");
  check_field(PFu, Stagger::XFace, 0, "PressureForce_FV_Bouss", "PFu");
  check_field(PFv, Stagger::YFace, 0, "PressureForce_FV_Bouss", "PFv");

  const int nk = GV.nk();
  const int nk_rho_varies = GV.nk_rho_varies();

  // The coordinate-density reference pressure [R L2 T-2 ~> Pa]. MOM6's
  // default, which only an equation of state reads.
  const amrex::Real P_Ref = 2.0e7;
  // There is no equation of state (form_of_EOS = 0).
  const EOS_C EOS{};
  // defer: G%Z_ref (REFERENCE_HEIGHT, read by MOM6's MOM_grid_init), which is
  //        0 at its default.
  const amrex::Real Z_ref = 0.0;
  // There is no ALE control structure.
  const bool have_ALE = false;

  const amrex::Array4<const amrex::Real> Rlay_a = view_1d(Rlay);
  const amrex::Array4<const amrex::Real> g_prime_a = view_1d(g_prime);
  // The arguments that are absent here: T and S without an equation of
  // state, the acceleration diagnostics, the tidal fields, the atmospheric
  // pressure, and pbce and eta, which only the split time stepping asks for.
  const amrex::Array4<const amrex::Real> T{}, S{}, p_atm{}, e_tidal_eq{}, e_tidal_sal{};
  const amrex::Array4<amrex::Real> sal_u{}, sal_v{}, tides_u{}, tides_v{}, pbce{}, eta{};

  // The loop doesn't use tiling, because the kernel extends its loops into the
  // halo itself.
  for (amrex::MFIter mfi(h); mfi.isValid(); ++mfi) {
    // The h-point box of the whole column, [isc:iec, jsc:jec, 1:nz]. h is an
    // h field, so its boxes already use MOM6's numbering.
    const amrex::Box bxH0 = mfi.validbox();
    // The B-grid-index box of the whole column, [IscB:IecB, JscB:JecB, 1:nz].
    const amrex::Box bxQ0 = mom_grow(bxH0, 1, 0);
    // The u-point box of the whole column, [IscB:IecB, jsc:jec, 1:nz].
    const amrex::Box bxU0 = amrex::growLo(bxH0, 0, 1);
    // The v-point box of the whole column, [isc:iec, JscB:JecB, 1:nz].
    const amrex::Box bxV0 = amrex::growLo(bxH0, 1, 1);
    // h-points on both sides of the u and v faces, [IscB:IecB+1, JscB:JecB+1, 1:nz].
    const amrex::Box bxHface = mom_grow(bxH0, 1, 1);
    // h-points beside the faces in the mixed and buffer layers,
    // [IscB:IecB+1, JscB:JecB+1, 1:nk_rho_varies].
    const amrex::Box bxHbuf = amrex::growHi(bxHface, 2, nk_rho_varies - nk);
    // h-points beside the faces in the interior layers,
    // [IscB:IecB+1, JscB:JecB+1, nk_rho_varies+1:nz].
    const amrex::Box bxHisop = amrex::growLo(bxHface, 2, -nk_rho_varies);
    // u- and v-points at every interface, [IscB:IecB, jsc:jec, 1:nz+1] and
    // [isc:iec, JscB:JecB, 1:nz+1].
    const amrex::Box bxUintf = amrex::growHi(bxU0, 2, 1);
    const amrex::Box bxVintf = amrex::growHi(bxV0, 2, 1);

    // MOM6's local work arrays, over the points with a halo of one point.
    const amrex::Box bx3d = mom_grow(bxH0, 1, 1);
    const amrex::Box bx2d(bx3d.smallEnd(), amrex::IntVect(bx3d.bigEnd(0), bx3d.bigEnd(1), 0));
    // The bottom geopotential anomalies due to self-attraction and loading
    // and the tides [Z ~> m], which stay zero without them.
    amrex::FArrayBox e_sal(bx2d, 1, amrex::The_Async_Arena());
    amrex::FArrayBox e_sal_and_tide(bx2d, 1, amrex::The_Async_Arena());
    amrex::FArrayBox e_sal_diag(bx2d, 1, amrex::The_Async_Arena());
    // The fractional mass weighting at u and v points [nondim].
    amrex::FArrayBox MassWt_u(bx3d, 1, amrex::The_Async_Arena());
    amrex::FArrayBox MassWt_v(bx3d, 1, amrex::The_Async_Arena());
    // Pressure [R L2 T-2 ~> Pa] estimated with Rho_0.
    amrex::FArrayBox p_stanley(bx3d, 1, amrex::The_Async_Arena());
    // Top and bottom edge values for linear reconstructions of temperature
    // [C ~> degC] and salinity [S ~> ppt] within each layer.
    amrex::FArrayBox T_t(bx3d, 1, amrex::The_Async_Arena());
    amrex::FArrayBox T_b(bx3d, 1, amrex::The_Async_Arena());
    amrex::FArrayBox S_t(bx3d, 1, amrex::The_Async_Arena());
    amrex::FArrayBox S_b(bx3d, 1, amrex::The_Async_Arena());
    for (amrex::FArrayBox *fab : {&e_sal, &e_sal_and_tide, &e_sal_diag, &MassWt_u, &MassWt_v,
                                  &p_stanley, &T_t, &T_b, &S_t, &S_b}) {
      fab->setVal<amrex::RunOn::Device>(0.0);
    }

    MOM::PressureForce_FV_Bouss(
        bxH0, bxQ0, bxU0, bxV0, bxHface, bxHbuf, bxHisop, bxUintf, bxVintf,
        mom_const_array(h, mfi), T, S, P_Ref, EOS, mom_array(PFu, mfi), mom_array(PFv, mfi), Z_ref,
        mom_const_array(G.bathyT(), mfi), mom_const_array(G.meanSL(), mfi),
        mom_const_array(G.IdxCu(), mfi), mom_const_array(G.IdyCv(), mfi),
        mom_const_array(G.mask2dCu(), mfi), mom_const_array(G.mask2dCv(), mfi), GV.g_Earth(),
        GV.Rho0(), GV.H_to_Z(), GV.Z_to_H(), GV.H_to_RZ(), GV.H_subroundoff(),
        GV.dZ_subroundoff(), nk_rho_varies, Rlay_a, g_prime_a, opts, have_ALE, sal_u, sal_v,
        tides_u, tides_v, p_atm, e_sal.array(), e_tidal_eq, e_tidal_sal, e_sal_and_tide.array(),
        e_sal_diag.array(), MassWt_u.array(), MassWt_v.array(), p_stanley.array(), T_t.array(),
        T_b.array(), S_t.array(), S_b.array(), pbce, eta);
  }
}

} // namespace MOM
