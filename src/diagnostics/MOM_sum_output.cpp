/// @file MOM_sum_output.cpp
/// @brief Implementation of the integrated diagnostics. Ported from MOM6's
///        MOM_sum_output.F90; the arithmetic follows MOM6 operation for
///        operation, and the text output follows its format statements.

#include "MOM_sum_output.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <iostream>

#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>
#include <AMReX_GpuContainers.H>
#include <AMReX_MFIter.H>
#include <AMReX_MultiFab.H>

#include "MOM_fortran_format.hpp"
#include "MOM_logger.hpp"
#include "MOM_string_utils.hpp"
#include "mom_sum_output.hpp"

namespace MOM {

namespace {

namespace ff = fortran_format;

// defer: G%Z_ref (REFERENCE_HEIGHT, read by MOM6's MOM_grid_init), which is
//        0 by default. MOM6 adds it to the bottom depth.
constexpr double Z_ref = 0.0;

/// @brief A string of n spaces, for Fortran's nX edit descriptor.
std::string sp(const int n) { return std::string(n, ' '); }

/// @brief Collect the bottom depths and the ocean areas of the whole domain,
/// sort them, and build the depth list from them. MOM6's create_depth_list.
/// @param domain The domain, for its global extents and decomposition.
/// @param G The horizontal grid.
/// @param min_depth_inc The smallest difference between the depths of
///        neighboring entries [Z ~> m].
/// @return The depth list.
DepthList create_depth_list(const Domain &domain, const Grid &G, const double min_depth_inc) {
  const int mls = domain.ni_global() * domain.nj_global();
  if (mls < 2) {
    // MOM6's heap sort reads out of bounds for a single point.
    logger::fatal("create_depth_list: the domain has ", mls, " points, and needs at least 2.");
  }

  // The bottom depths (component 0) and the ocean areas (component 1) at
  // h points, on each PE's own boxes.
  amrex::MultiFab local =
      domain.make_h_field({.nk = 1, .ncomp = 2, .nghost_i = 0, .nghost_j = 0});
  for (amrex::MFIter mfi(local); mfi.isValid(); ++mfi) {
    const amrex::Array4<amrex::Real> out = mom_array(local, mfi);
    const amrex::Array4<const amrex::Real> bathyT = mom_const_array(G.bathyT(), mfi);
    const amrex::Array4<const amrex::Real> mask2dT = mom_const_array(G.mask2dT(), mfi);
    const amrex::Array4<const amrex::Real> areaT = mom_const_array(G.areaT(), mfi);
    amrex::ParallelFor(mfi.validbox(), [=] AMREX_GPU_DEVICE(int i, int j, int) {
      out(i, j, 0, 0) = bathyT(i, j, 0) + Z_ref;
      out(i, j, 0, 1) = mask2dT(i, j, 0) * areaT(i, j, 0);
    });
  }

  // Gather the whole domain onto every PE, which MOM6 does by summing lists
  // that are nonzero on one PE each. A copy needs no arithmetic, so it
  // reproduces across PE counts and layouts by construction. The pinned
  // arena lets copyTo's device kernels write the FAB and the host read it.
  //
  // The FAB stores i fastest, then j, so its point n (from 0) is MOM6's list
  // position (j-1)*niglobal + i, minus one.
  const amrex::Box domain_box = domain.box_array(1).minimalBox();
  AMREX_ALWAYS_ASSERT(domain_box.numPts() == mls);
  amrex::FArrayBox lists(domain_box, 2, amrex::The_Pinned_Arena());
  local.copyTo(lists);

  // MOM6's Dlist(n) and AreaList(n), 1-based. MOM6 allocates one more entry,
  // n = mls+1, which it never reads.
  const double *const D = lists.dataPtr(0);
  const double *const A = lists.dataPtr(1);
  const auto Dlist = [D](const int n) { return D[n - 1]; };
  const auto AreaList = [A](const int n) { return A[n - 1]; };

  // A heap sort of the indices of the entries by depth, shallowest last.
  // Ported as is from MOM6, since the order of equal depths changes the
  // order of the area sums below. The sort only reads indx2(1:mls); MOM6
  // also initializes indx2(mls+1).
  std::vector<int> indx2(mls + 1);
  for (int j = 1; j <= mls; ++j) indx2[j] = j;
  int k = mls / 2 + 1;
  int ir = mls;
  while (true) {
    int indxt = 0;
    double Dnow = 0.0;
    if (k > 1) {
      k = k - 1;
      indxt = indx2[k];
      Dnow = Dlist(indxt);
    } else {
      indxt = indx2[ir];
      Dnow = Dlist(indxt);
      indx2[ir] = indx2[1];
      ir = ir - 1;
      if (ir == 1) {
        indx2[1] = indxt;
        break;
      }
    }
    int i = k;
    int j = k * 2;
    while (j <= ir) {
      if (j < ir && Dlist(indx2[j]) < Dlist(indx2[j + 1])) j = j + 1;
      if (Dnow < Dlist(indx2[j])) {
        indx2[i] = indx2[j];
        i = j;
        j = j + i;
      } else {
        j = ir + 1;
      }
    }
    indx2[i] = indxt;
  }

  // Count the entries: the deepest and the shallowest depths, and the depths
  // that are more than min_depth_inc shallower than the last one counted.
  double D_list_prev = Dlist(indx2[mls]);
  int list_size = 2;
  for (int kk = mls - 1; kk >= 1; --kk) {
    if (Dlist(indx2[kk]) < D_list_prev - min_depth_inc) {
      list_size = list_size + 1;
      D_list_prev = Dlist(indx2[kk]);
    }
  }

  const int listsize = list_size + 1;
  // 1-based, as in MOM6; entry 0 is unused.
  std::vector<double> depth(listsize + 1, 0.0), area_l(listsize + 1, 0.0),
      vol_below(listsize + 1, 0.0);

  double vol = 0.0;
  double area = 0.0;
  double Dprev = Dlist(indx2[mls]);
  D_list_prev = Dprev;

  int kl = 0;
  for (int kk = mls; kk >= 1; --kk) {
    const int i = indx2[kk];
    vol = vol + area * (Dprev - Dlist(i));
    area = area + AreaList(i);

    bool add_to_list = false;
    if ((kl == 0) || (kk == 1)) {
      add_to_list = true;
    } else if (Dlist(indx2[kk - 1]) < D_list_prev - min_depth_inc) {
      add_to_list = true;
      D_list_prev = Dlist(indx2[kk - 1]);
    }

    if (add_to_list) {
      kl = kl + 1;
      depth[kl] = Dlist(i);
      area_l[kl] = area;
      vol_below[kl] = vol;
    }
    Dprev = Dlist(i);
  }

  while (kl + 1 < listsize) {
    // MOM6's comment: "I don't understand why this is needed... RWH"
    kl = kl + 1;
    vol_below[kl] = vol_below[kl - 1] * 1.000001;
    area_l[kl] = area_l[kl - 1];
    depth[kl] = depth[kl - 1];
  }

  vol_below[listsize] = vol_below[listsize - 1] * 1000.0;
  area_l[listsize] = area_l[listsize - 1];
  depth[listsize] = depth[listsize - 1];

  DepthList DL;
  DL.depth.assign(depth.begin() + 1, depth.end());
  DL.area.assign(area_l.begin() + 1, area_l.end());
  DL.vol_below.assign(vol_below.begin() + 1, vol_below.end());
  return DL;
}

/// @brief Set up the depth list: read it from DEPTH_LIST_FILE, or create it
/// and write it there, or only create it. MOM6's depth_list_setup.
/// @param domain The domain.
/// @param G The horizontal grid.
/// @param read_depth_list If true, use DEPTH_LIST_FILE.
/// @param depth_list_file The path of DEPTH_LIST_FILE.
/// @param min_depth_inc The smallest difference between the depths of
///        neighboring entries [Z ~> m].
/// @return The depth list.
/// @throws logger::FatalError if read_depth_list is true and the file
///         exists, since reading it is not implemented yet.
DepthList depth_list_setup(const Domain &domain, const Grid &G, const bool read_depth_list,
                           const std::string &depth_list_file, const double min_depth_inc) {
  if (!read_depth_list) return create_depth_list(domain, G, min_depth_inc);

  if (std::filesystem::exists(depth_list_file)) {
    // defer: read_depth_list, which reads the list and the checksums of the
    //        depths and the areas (REQUIRE_DEPTH_LIST_CHECKSUMS,
    //        UPDATE_DEPTH_LIST_CHECKSUMS) from the netCDF file, once TIM has
    //        a netCDF reader.
    logger::fatal("depth_list_setup: Reading the depth list from ", depth_list_file,
                  " (READ_DEPTH_LIST = True) is not implemented yet. Remove the file "
                  "or set READ_DEPTH_LIST = False.");
  }
  if (is_root_pe()) {
    logger::note("depth_list_setup: ", depth_list_file, " does not exist.  Creating a new file.");
  }

  DepthList DL = create_depth_list(domain, G, min_depth_inc);
  // defer: write_depth_list, which writes the list and the checksums of the
  //        depths and the areas (get_depth_list_checksums) to the netCDF
  //        file, once TIM has a netCDF writer. The list is the same either
  //        way, so only the file is missing.
  if (is_root_pe()) {
    logger::warning("depth_list_setup: Writing the depth list to ", depth_list_file,
                    " is not implemented yet, so the file is not written.");
  }
  return DL;
}

} // namespace

SumOutput::SumOutput(const Domain &domain, const Grid &G, const VerticalGrid &GV,
                     RuntimeParams &params, const std::string &directory, const Time start_time,
                     const Calendar calendar)
  : domain_(domain), G_(G), GV_(GV), start_time_(start_time), calendar_(calendar) {

  params.doc_module("MOM_sum_output", "");

  params.get("CALCULATE_APE", do_APE_calc_,
             {.default_value = true,
              .desc = "If true, calculate the available potential energy of "
                      "the interfaces.  Setting this to false reduces the "
                      "memory footprint of high-PE-count models dramatically."});
  params.get("WRITE_STOCKS", write_stocks_,
             {.default_value = true,
              .desc = "If true, write the integrated tracer amounts to stdout "
                      "when the energy files are written."});
  params.get("ENABLE_THERMODYNAMICS", use_temperature_,
             {.default_value = true,
              .desc = "If true, Temperature and salinity are used as state "
                      "variables."});
  if (use_temperature_) {
    // defer: the totals of heat and salt, their changes and their anomalies,
    //        the mean temperature and salinity, and their extrema
    //        (array_global_min_max), which need the thermodynamic variables (tv).
    logger::fatal("MOM_sum_output: Temperature and salinity as state variables "
                  "(ENABLE_THERMODYNAMICS = True) are not implemented yet.");
  }
  params.get("WRITE_TRACER_MIN_MAX", write_min_max_,
             {.default_value = false,
              .desc = "If true, write the maximum and minimum values of temperature, salinity and "
                      "some tracer concentrations to stdout when the energy files are written.",
              .do_not_log = !write_stocks_,
              .debugging_param = true});
  params.get("WRITE_TRACER_MIN_MAX_LOC", write_min_max_loc_,
             {.default_value = false,
              .desc = "If true, write the locations of the maximum and minimum values of "
                      "temperature, salinity and some tracer concentrations to stdout when the "
                      "energy files are written.",
              .do_not_log = !write_min_max_,
              .debugging_param = true});
  params.get("DT", dt_in_T_,
             {.desc = "The (baroclinic) dynamics time step.",
              .units = "s",
              .fail_if_missing = true});
  params.get("MAXTRUNC", maxtrunc_,
             {.default_value = 0,
              .desc = "The run will be stopped, and the day set to a very "
                      "large value if the velocity is truncated more than "
                      "MAXTRUNC times between energy saves.  Set MAXTRUNC to 0 "
                      "to stop if there is any truncation of velocities.",
              .units = "truncations save_interval-1"});

  params.get("MAX_ENERGY", max_Energy_,
             {.default_value = 0.0,
              .desc = "The maximum permitted average energy per unit mass; the "
                      "model will be stopped if there is more energy than "
                      "this.  If zero or negative, this is set to 10*MAXVEL^2.",
              .units = "m2 s-2"});
  if (max_Energy_ <= 0.0) {
    amrex::Real maxvel = 3.0e8;
    params.get("MAXVEL", maxvel,
               {.default_value = 3.0e8,
                .desc = "The maximum velocity allowed before the velocity "
                        "components are truncated.",
                .units = "m s-1"});
    max_Energy_ = 10.0 * (maxvel * maxvel);
    // MOM6 logs this to its log file only, not to the parameter docs.
    logger::info("  MOM_sum_output MAX_ENERGY as used: ", max_Energy_);
  }

  std::string energyfile = "ocean.stats";
  params.get("ENERGYFILE", energyfile,
             {.default_value = std::string("ocean.stats"),
              .desc = "The file to use to write the energies and globally "
                      "summed diagnostics."});
  // defer: the filename appendix of an ensemble member (get_filename_appendix),
  //        with the ensemble manager, and the compile-time STATSLABEL suffix.
  energyfile_ = string_utils::slasher(directory) + energyfile;
  // MOM6 logs this to its log file only, not to the parameter docs.
  logger::info("  MOM_sum_output output_path/ENERGYFILE: ", energyfile_);

  params.get("DATE_STAMPED_STDOUT", date_stamped_output_,
             {.default_value = true,
              .desc = "If true, use dates (not times) in messages to stdout"});
  params.get("ISO_DATE_STAMPED_STDOUT", ISO_date_stamped_output_,
             {.default_value = false,
              .desc = "If true, use ISO formatted dates in messages to stdout"});
  // Note that the units of timeunit_ are the MKS units of [s].
  params.get("TIMEUNIT", timeunit_,
             {.default_value = 86400.0,
              .desc = "The time unit in seconds a number of input fields",
              .units = "s"});
  if (timeunit_ < 0.0) timeunit_ = 86400.0;

  if (do_APE_calc_) {
    bool read_depth_list = false;
    params.get("READ_DEPTH_LIST", read_depth_list,
               {.default_value = false,
                .desc = "Read the depth list from a file if it exists or "
                        "create that file otherwise."});
    double D_list_min_inc = 1.0e-10;
    params.get("DEPTH_LIST_MIN_INC", D_list_min_inc,
               {.default_value = 1.0e-10,
                .desc = "The minimum increment between the depths of the "
                        "entries in the depth-list file.",
                .units = "m"});
    std::string depth_list_file;
    if (read_depth_list) {
      params.get("DEPTH_LIST_FILE", depth_list_file,
                 {.default_value = std::string("Depth_list.nc"),
                  .desc = "The name of the depth list file."});
      if (depth_list_file.find('/') == std::string::npos) {
        depth_list_file = string_utils::slasher(directory) + depth_list_file;
      }

      // These only matter when the file is read, which is not implemented
      // yet. They are read so that they are logged.
      bool require_depth_list_chksum = true;
      params.get("REQUIRE_DEPTH_LIST_CHECKSUMS", require_depth_list_chksum,
                 {.default_value = true,
                  .desc = "Require that matching checksums be in Depth_list.nc "
                          "when reading the file."});
      if (!require_depth_list_chksum) {
        bool update_depth_list_chksum = false;
        params.get("UPDATE_DEPTH_LIST_CHECKSUMS", update_depth_list_chksum,
                   {.default_value = false,
                    .desc = "Automatically update the Depth_list.nc file if the "
                            "checksums are missing or do not match current values."});
      }
    }

    DL_ = depth_list_setup(domain_, G_, read_depth_list, depth_list_file, D_list_min_inc);
    lH_.assign(GV_.nk(), DL_.listsize() - 1);
  }

  double energysavedays = 0.0;
  params.get("ENERGYSAVEDAYS", energysavedays,
             {.default_value = 86400.0 / timeunit_,
              .desc = "The interval in units of TIMEUNIT between saves of the "
                      "energies of the run and other globally summed diagnostics.",
              .units = time_units(timeunit_)});
  energysavedays_ = real_to_time(energysavedays * timeunit_);
  double energysavedays_geometric = 0.0;
  params.get("ENERGYSAVEDAYS_GEOMETRIC", energysavedays_geometric,
             {.default_value = 0.0,
              .desc = "The starting interval in units of TIMEUNIT for the first call "
                      "to save the energies of the run and other globally summed diagnostics. "
                      "The interval increases by a factor of 2. after each call to write_energy.",
              .units = time_units(timeunit_)});
  energysavedays_geometric_ = real_to_time(energysavedays_geometric * timeunit_);

  // MOM6 does not check this, and divides by it in write_energy.
  if (energysavedays_ <= Duration{0}) {
    logger::fatal("MOM_sum_output: ENERGYSAVEDAYS must be at least one second.");
  }

  energysave_geometric_ = (energysavedays_geometric_ > Duration{0}) &&
                          (energysavedays_geometric_ < energysavedays_);
}

std::optional<EnergyStats> SumOutput::write_energy(const amrex::MultiFab &u,
                                                   const amrex::MultiFab &v,
                                                   const amrex::MultiFab &h, const Time day,
                                                   const int n, int &ntrunc,
                                                   const std::optional<Duration> dt_forcing) {
  // write_energy_time_ is the next integral multiple of energysavedays_.
  const Duration dt_force = dt_forcing.value_or(Duration{2});
  if (previous_calls_ == 0) {
    if (energysave_geometric_) {
      if (energysavedays_geometric_ < energysavedays_) {
        write_energy_time_ = day + energysavedays_geometric_;
        geometric_end_time_ =
            start_time_ + energysavedays_ * (1 + (day - start_time_) / energysavedays_);
      } else {
        write_energy_time_ =
            start_time_ + energysavedays_ * (1 + (day - start_time_) / energysavedays_);
      }
    } else {
      write_energy_time_ =
          start_time_ + energysavedays_ * (1 + (day - start_time_) / energysavedays_);
    }
  } else if (day + (dt_force / 2) < write_energy_time_) {
    return std::nullopt;  // Do not write this step.
  } else {
    // Determine the next write time before proceeding.
    if (energysave_geometric_) {
      if (write_energy_time_ + energysavedays_geometric_ >= geometric_end_time_) {
        write_energy_time_ = geometric_end_time_;
        energysave_geometric_ = false;  // Stop the geometric progression.
      } else {
        write_energy_time_ = write_energy_time_ + energysavedays_geometric_;
      }
      energysavedays_geometric_ = energysavedays_geometric_ * 2;
    } else {
      write_energy_time_ = write_energy_time_ + energysavedays_;
    }
  }

  // defer: the variable descriptions of ocean.stats.nc (var_desc), with the
  //        netCDF energy file.

  const int nz = GV_.nk();

  if (!GV_.Boussinesq()) {
    // defer: the volumes of the layers from the interface heights (find_eta),
    //        and the semi-Boussinesq and non-Boussinesq APE.
    logger::fatal("write_energy: The non-Boussinesq mode is not implemented yet.");
  }
  // MOM6's GV%H_to_RZ and GV%H_to_Z. In the Boussinesq mode, without unit
  // scaling and at the default H_TO_M, they are Rho0 and 1 exactly.
  // todo: take them from the vertical grid once it has the thickness-unit
  //       conversion factors.
  const double H_to_RZ = GV_.Rho0();
  const double H_to_Z = 1.0;
  const double Rho0 = GV_.Rho0();

  // The work field, over the computational domain only. The per-cell terms
  // come from the box-level kernels in src/mom_kernels/diagnostics/mom_sum_output, which
  // MOM6 also calls through turbotmp_mom_sum_output_bridge. Each kernel
  // forms MOM6's masked area, areaTm = mask2dT * areaT, in place.
  amrex::MultiFab tmp1 = domain_.make_h_field({.nk = nz, .nghost_i = 0, .nghost_j = 0});

  // The mass of each layer [R Z L2 ~> kg].
  for (amrex::MFIter mfi(tmp1); mfi.isValid(); ++mfi) {
    sum_output_layer_mass(mfi.validbox(), mom_array(tmp1, mfi), mom_const_array(h, mfi),
                          mom_const_array(G_.mask2dT(), mfi), mom_const_array(G_.areaT(), mfi),
                          H_to_RZ);
  }
  const ReproducingSum mass = reproducing_sum(tmp1);
  const double mass_tot = mass.sum;
  const EFP mass_EFP = mass.efp_sum;

  // The volume of each layer [Z L2 ~> m3]. Boussinesq only (see the guard above).
  std::vector<double> vol_lay(nz);
  for (int k = 0; k < nz; ++k) vol_lay[k] = (1.0 / Rho0) * mass.sums[k];

  // defer: the tracer stocks (call_tracer_stocks) and their extrema, which
  //        need the tracer packages. There are none, so nothing is written
  //        for them, as in MOM6 without tracers.

  if (previous_calls_ == 0) {
    mass_prev_EFP_ = mass_EFP;
    fresh_water_in_EFP_ = real_to_EFP(0.0);

    // Reopen or create a text output file, with an explanatory header line.
    // 1 on the root PE if the file could not be opened, 0 otherwise.
    int open_failed = 0;
    if (is_root_pe()) {
      if (day > start_time_) {
        fileenergy_ascii_.open(energyfile_, std::ios::out | std::ios::app);
      } else {
        fileenergy_ascii_.open(energyfile_, std::ios::out | std::ios::trunc);
      }
      if (!fileenergy_ascii_) {
        open_failed = 1;
      } else if (!(day > start_time_)) {
        // The headers without temperature and salinity, which are guarded in
        // the constructor.
        std::ostream &f = fileenergy_ascii_;
        if (std::abs(timeunit_ - 86400.0) < 1.0) {
          f << "  Step," << sp(7)
            << "Day,  Truncs,      Energy/Mass,      Maximum CFL,  Mean sea level,   "
               "Total Mass,    Frac Mass Err\n";
          f << sp(12) << "[days]" << sp(17) << "[m2 s-2]" << sp(11) << "[Nondim]" << sp(8)
            << "[m]" << sp(13) << "[kg]" << sp(11) << "[Nondim]\n";
        } else {
          // Each version of time_units is 25 characters, as Fortran's A25 writes it.
          std::string time_units_str;
          if ((timeunit_ >= 0.99) && (timeunit_ < 1.01)) {
            time_units_str = "           [seconds]     ";
          } else if ((timeunit_ >= 3599.0) && (timeunit_ < 3601.0)) {
            time_units_str = "            [hours]      ";
          } else if ((timeunit_ >= 86399.0) && (timeunit_ < 86401.0)) {
            time_units_str = "             [days]      ";
          } else if ((timeunit_ >= 3.0e7) && (timeunit_ < 3.2e7)) {
            time_units_str = "            [years]      ";
          } else {
            time_units_str = sp(9) + "[" + ff::es(timeunit_, 8, 2) + " s]    ";
          }
          f << "  Step," << sp(7)
            << "Time, Truncs,      Energy/Mass,      Maximum CFL,  Mean sea level,   "
               "Total Mass,    Frac Mass Err\n";
          f << time_units_str << sp(10) << "[m2 s-2]" << sp(11) << "[Nondim]" << sp(8) << "[m]"
            << sp(13) << "[kg]" << sp(11) << "[Nondim]\n";
        }
        f.flush();
      }
      // defer: create or reopen the netCDF energy file (energyfile_ + ".nc"),
      //        once TIM has a netCDF writer.
    }
    // MOM6's FATAL on the root PE aborts the whole run, and so would
    // logger::fatal. The root PE's result is still shared, so that every PE
    // stops with the same message, and so the tests, whose fatal handler
    // throws instead, throw on every PE: had the root PE thrown alone, the
    // others would be left waiting in the reproducing sums below.
    sum_across_PEs(open_failed);
    if (open_failed > 0) logger::fatal("write_energy: Unable to open ", energyfile_, ".");
  }

  // The depth of each interface that has the same volume below it as the
  // ocean at rest would have, and the available potential energy.
  std::vector<double> PE(nz + 1, 0.0);
  std::vector<double> Z_0APE(nz + 1, 0.0);
  double PE_tot = 0.0;
  if (do_APE_calc_) {
    // The entries of the depth list, 1-based as in MOM6.
    const auto depth = [&](const int l) { return DL_.depth[l - 1]; };
    const auto area = [&](const int l) { return DL_.area[l - 1]; };
    const auto vol_below = [&](const int l) { return DL_.vol_below[l - 1]; };

    // MOM6's k runs over the layers from the bottom up. Layer k (1-based) is
    // vol_lay[k-1], and its top interface K is Z_0APE[k-1].
    int lbelow = 1;
    double volbelow = 0.0;
    for (int k = nz; k >= 1; --k) {
      volbelow = volbelow + vol_lay[k - 1];
      int li = 0;
      const int lH = lH_[k - 1];
      if ((volbelow >= vol_below(lH)) && (volbelow < vol_below(lH + 1))) {
        li = lH;
      } else {
        int labove = DL_.listsize();
        li = (labove + lbelow) / 2;
        while (li > lbelow) {
          if (volbelow < vol_below(li)) {
            labove = li;
          } else {
            lbelow = li;
          }
          li = (labove + lbelow) / 2;
        }
        lH_[k - 1] = li;
      }
      lbelow = li;
      Z_0APE[k - 1] = depth(li) - (volbelow - vol_below(li)) / area(li);
    }
    Z_0APE[nz] = depth(2);

    // Calculate the Available Potential Energy integrated over each
    // interface. With a nonlinear equation of state or with a bulk mixed
    // layer this calculation is only approximate. With an ALE model this
    // does not make sense and should be revisited. (MOM6's comment.)
    amrex::Gpu::DeviceVector<double> d_Z_0APE(nz + 1);
    amrex::Gpu::DeviceVector<double> d_g_prime(nz + 1);
    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, Z_0APE.begin(), Z_0APE.end(),
                          d_Z_0APE.begin());
    amrex::Gpu::copyAsync(amrex::Gpu::hostToDevice, GV_.g_prime().begin(), GV_.g_prime().end(),
                          d_g_prime.begin());
    amrex::Gpu::streamSynchronize();
    const double *const Z0 = d_Z_0APE.data();
    const double *const g_prime = d_g_prime.data();

    // The potential energy at each point [R Z L4 T-2 ~> J]. The bottom
    // interface stays 0.
    amrex::MultiFab PE_pt = domain_.make_h_field({.nk = nz + 1, .nghost_i = 0, .nghost_j = 0});
    PE_pt.setVal(0.0);
    // Boussinesq only (see the guard above).
    for (amrex::MFIter mfi(G_.bathyT()); mfi.isValid(); ++mfi) {
      sum_output_PE_Boussinesq(mfi.validbox(), mom_array(PE_pt, mfi), mom_const_array(h, mfi),
                               mom_const_array(G_.mask2dT(), mfi),
                               mom_const_array(G_.areaT(), mfi),
                               mom_const_array(G_.bathyT(), mfi), Z0, g_prime, nz, Rho0, H_to_Z,
                               Z_ref);
    }

    const ReproducingSum PE_sum = reproducing_sum(PE_pt);
    PE_tot = PE_sum.sum;
    PE = PE_sum.sums;
  }

  // Calculate the Kinetic Energy integrated over each layer.
  for (amrex::MFIter mfi(tmp1); mfi.isValid(); ++mfi) {
    sum_output_KE(mfi.validbox(), mom_array(tmp1, mfi), mom_const_array(h, mfi),
                  mom_const_array(u, mfi), mom_const_array(v, mfi),
                  mom_const_array(G_.mask2dT(), mfi), mom_const_array(G_.areaT(), mfi), H_to_RZ);
  }
  const ReproducingSum KE_sum = reproducing_sum(tmp1);
  const double KE_tot = KE_sum.sum;

  // Use reproducing sums to do global integrals related to the heat, salinity
  // and water budgets. Temperature and salinity are guarded in the
  // constructor, so only the fresh water is summed.
  EFP_sum_across_PEs(fresh_water_in_EFP_);

  // Calculate the maximum CFL numbers.
  amrex::Vector<amrex::Real> max_CFL{0.0, 0.0};
  for (amrex::MFIter mfi(tmp1); mfi.isValid(); ++mfi) {
    // The cells of the box, and its u and v faces as in MOM6's loops,
    // I = Isq..Ieq and J = Jsq..Jeq.
    const amrex::Box bx = mfi.validbox();
    const std::array<double, 2> box_CFL = sum_output_max_CFL(
        amrex::growLo(bx, 0, 1), amrex::growLo(bx, 1, 1), mom_const_array(u, mfi),
        mom_const_array(v, mfi), mom_const_array(G_.IareaT(), mfi),
        mom_const_array(G_.dy_Cu(), mfi), mom_const_array(G_.IdxCu(), mfi),
        mom_const_array(G_.dx_Cv(), mfi), mom_const_array(G_.IdyCv(), mfi), dt_in_T_);
    max_CFL[0] = std::max(max_CFL[0], box_CFL[0]);
    max_CFL[1] = std::max(max_CFL[1], box_CFL[1]);
  }

  sum_across_PEs(ntrunc);

  max_across_PEs(max_CFL);

  const EFP mass_chg_EFP = mass_EFP - mass_prev_EFP_;
  const EFP mass_anom_EFP = mass_chg_EFP - fresh_water_in_EFP_;
  const double mass_anom = EFP_to_real(mass_anom_EFP);
  const double mass_chg = EFP_to_real(mass_chg_EFP);

  const double toten = KE_tot + PE_tot;
  const double En_mass = toten / mass_tot;

  // MOM6's get_time: the whole days since the calendar base, and the seconds
  // into the day.
  const std::int64_t since_base = day.since_base().count();
  const std::int64_t num_days =
      since_base / 86400 - ((since_base % 86400 < 0) ? 1 : 0);
  const std::int64_t start_of_day = since_base - num_days * 86400;
  const bool date_stamped = date_stamped_output_ && (calendar_ != Calendar::NoCalendar);
  const bool ISO_date_stamped = ISO_date_stamped_output_ && (calendar_ != Calendar::NoCalendar);
  Date date;
  if (date_stamped || ISO_date_stamped) date = day.to_date(calendar_);

  double reday = 0.0;
  std::string mesg_intro;
  if (std::abs(timeunit_ - 86400.0) < 1.0) {
    reday = static_cast<double>(num_days) + (static_cast<double>(start_of_day) / 86400.0);
    mesg_intro = "MOM Day";
  } else {
    reday = static_cast<double>(num_days) * (86400.0 / timeunit_) +
            static_cast<double>(start_of_day) / std::abs(timeunit_);
    mesg_intro = "MOM Time";
  }
  std::string day_str;
  if (reday < 1.0e8) {
    day_str = ff::f(reday, 12, 3);
  } else if (reday < 1.0e11) {
    day_str = ff::f(reday, 15, 3);
  } else {
    day_str = ff::es(reday, 15, 9);
  }

  const std::string n_str = (n < 1000000) ? ff::i(n, 6) : std::to_string(n);

  // The trailing blank of MOM6's mesg_intro is trimmed before day_str, which
  // keeps its leading blanks.
  std::string date_str = mesg_intro + day_str;
  if (date_stamped) {
    date_str = "MOM Date" + ff::i(date.year, 7) + "/" + ff::i(date.month, 2, 2) + "/" +
               ff::i(date.day, 2, 2) + " " + ff::i(date.hour, 2, 2) + ":" +
               ff::i(date.minute, 2, 2) + ":" + ff::i(date.second, 2, 2);
  }
  std::string ISO_date_str;
  if (ISO_date_stamped) {
    ISO_date_str = ff::i(date.year, 7, 4) + ff::i(date.month, 2, 2) + ff::i(date.day, 2, 2) +
                   "T" + ff::i(date.hour, 2, 2) + ff::i(date.minute, 2, 2) +
                   ff::i(date.second, 2, 2);
  }

  if (is_root_pe()) {  // Only the root PE actually writes anything.
    // The lines without temperature and salinity, which are guarded in the
    // constructor.
    std::cout << date_str << " " << n_str << ": En " << ff::es(En_mass, 12, 6) << ", MaxCFL "
              << ff::f(max_CFL[0], 8, 5) << ", Mass " << ff::es(mass_tot, 18, 12) << "\n";

    fileenergy_ascii_ << n_str << "," << (ISO_date_stamped ? ISO_date_str : day_str) << ","
                      << ff::i(ntrunc, 6) << ", En " << ff::es(En_mass, 22, 16) << ", CFL "
                      << ff::f(max_CFL[0], 8, 5) << ", SL " << ff::es(-Z_0APE[0], 11, 4)
                      << ", Mass " << ff::es(mass_tot, 11, 5) << ", Me "
                      << ff::es(mass_anom / mass_tot, 9, 2) << "\n";
    fileenergy_ascii_.flush();

    if (ntrunc > 0) {
      std::cout << date_str << " Energy/Mass:" << ff::es(En_mass, 12, 5) << " Truncations "
                << ntrunc << "\n";
    }

    if (write_stocks_) {
      std::cout << "    Total Energy: " << ff::z16(toten) << ff::es(toten, 24, 16) << "\n";
      std::cout << "    Total Mass: " << ff::es(mass_tot, 24, 16) << ", Change: "
                << ff::es(mass_chg, 24, 16) << " Error: " << ff::es(mass_anom, 12, 5) << " ("
                << ff::es(mass_anom / mass_tot, 8, 1) << ")\n";
      // defer: the totals and the extrema of the tracer stocks, with the
      //        tracer packages.
    }
    std::cout.flush();

    // defer: write ntrunc, toten, PE, KE, Z_0APE, mass_lay, mass_tot,
    //        mass_chg, mass_anom and max_CFL to ocean.stats.nc at time reday,
    //        once TIM has a netCDF writer. write_energy returns them meanwhile.
  }

  if (std::isnan(En_mass)) {
    logger::fatal("write_energy : NaNs in total model energy forced model termination.");
  } else if (En_mass > max_Energy_) {
    logger::fatal("write_energy : Excessive energy per unit mass forced model termination. "
                  "Energy per unit mass of ", ff::es(En_mass, 11, 4), " exceeds ",
                  ff::es(max_Energy_, 11, 4));
  }
  if (ntrunc > maxtrunc_) {
    logger::fatal("write_energy : Ocean velocity has been truncated too many times.");
  }

  EnergyStats stats;
  stats.reday = reday;
  stats.ntrunc = ntrunc;
  stats.toten = toten;
  stats.PE = PE;
  stats.KE = KE_sum.sums;
  stats.Z_0APE = Z_0APE;
  stats.mass_lay = mass.sums;
  stats.mass_tot = mass_tot;
  stats.mass_chg = mass_chg;
  stats.mass_anom = mass_anom;
  stats.max_CFL = {max_CFL[0], max_CFL[1]};
  stats.En_mass = En_mass;

  ntrunc = 0;
  previous_calls_ = previous_calls_ + 1;

  mass_prev_EFP_ = mass_EFP;
  fresh_water_in_EFP_ = real_to_EFP(0.0);

  return stats;
}

} // namespace MOM
