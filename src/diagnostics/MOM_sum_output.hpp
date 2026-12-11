#pragma once
/// @file MOM_sum_output.hpp
/// @brief The globally integrated diagnostics of the model state: the
///        energies, the mass and the CFL numbers, written to stdout and to
///        the energy file (ocean.stats) at a regular interval, and the checks
///        that stop a run whose energy or velocity truncations get out of
///        hand. The analogue of MOM6's MOM_sum_output.

#include <array>
#include <fstream>
#include <optional>
#include <string>
#include <vector>

#include <AMReX_MultiFab.H>
#include <AMReX_REAL.H>

#include "MOM_coms.hpp"
#include "MOM_domain_infra.hpp"
#include "MOM_file_parser.hpp"
#include "MOM_grid.hpp"
#include "MOM_time_manager.hpp"
#include "MOM_vertical_grid.hpp"

namespace MOM {

// A note on unit descriptions in comments: MOM6 rescales units at runtime for
// dimensional consistency testing and annotates them like "[L T-1 ~> m s-1]".
// protoMOMxx doesn't implement a unit scaling yet, so all values are in the
// MKS units on the right-hand side of "~>". MOM6's write_energy multiplies by
// unit conversion factors (US%RZL2_to_kg, US%L_T_to_m_s**2, ...) that are all
// exactly 1 without the scaling. They are left out here, which changes no bits.

/// @brief A sorted list of the bottom depths of the domain, with the ocean
/// area at each depth and the ocean volume below it. The available potential
/// energy is measured against it. The analogue of MOM6's Depth_List.
///
/// The entries are sorted from the deepest to the shallowest. Index 0 here is
/// MOM6's entry 1.
struct DepthList {
  std::vector<double> depth;      ///< The depths, deepest first [Z ~> m].
  std::vector<double> area;       ///< The ocean area at each depth [L2 ~> m2].
  std::vector<double> vol_below;  ///< The ocean volume below each depth [Z L2 ~> m3].

  /// @brief The number of entries. MOM6's listsize.
  /// @return The length of the list.
  int listsize() const { return static_cast<int>(depth.size()); }
};

/// @brief The integrated quantities of one call of write_energy: those that
/// MOM6 writes to the netCDF energy file (ocean.stats.nc), and the
/// energy per unit mass that it checks.
///
/// todo: write these to ocean.stats.nc, as MOM6 does, once TIM has a netCDF
///       writer. Until then they are only returned.
struct EnergyStats {
  double reday = 0.0;     ///< The model time, in units of TIMEUNIT (often days).
  int ntrunc = 0;         ///< The number of velocity truncations since the last call,
                          ///< summed over the PEs.
  double toten = 0.0;     ///< The total kinetic and available potential energy
                          ///< [R Z L4 T-2 ~> J].
  std::vector<double> PE;      ///< The available potential energy of each interface,
                               ///< top first [R Z L4 T-2 ~> J].
  std::vector<double> KE;      ///< The kinetic energy of each layer, top first
                               ///< [R Z L4 T-2 ~> J].
  std::vector<double> Z_0APE;  ///< The depth of each interface with no available
                               ///< potential energy, top first [Z ~> m].
  std::vector<double> mass_lay;  ///< The mass of each layer, top first [R Z L2 ~> kg].
  double mass_tot = 0.0;   ///< The total mass of the ocean [R Z L2 ~> kg].
  double mass_chg = 0.0;   ///< The change in the total mass since the last call
                           ///< [R Z L2 ~> kg].
  double mass_anom = 0.0;  ///< The change in the total mass that the surface fluxes
                           ///< don't account for [R Z L2 ~> kg].
  std::array<double, 2> max_CFL{};  ///< The largest finite-volume (transport) and
                                    ///< finite-difference (linear) CFL numbers [nondim].
  double En_mass = 0.0;    ///< The total energy per unit mass [L2 T-2 ~> m2 s-2].
};

/// @brief The integrated diagnostics: their options, the depth list, the
/// schedule of the writes, and the totals carried from one write to the
/// next. The constructor reads the parameters and sets up the depth list,
/// and write_energy() writes the diagnostics when they are due. The analogue
/// of MOM6's sum_output_CS and the routines that take it.
///
/// It refers to the domain and the grids, so they must outlive it.
///
/// Not implemented yet, each with its guard or its defer note in the source:
/// the temperature and salinity terms (ENABLE_THERMODYNAMICS), the
/// non-Boussinesq mode, the tracer stocks, accumulate_net_input (the surface
/// fluxes of fresh water, salt and heat, which need the buoyancy forcing),
/// and the netCDF files (ocean.stats.nc and reading or writing
/// DEPTH_LIST_FILE).
class SumOutput {
public:
  /// @brief Read the parameters and set up the depth list. The analogue of
  /// MOM6's MOM_sum_output_init.
  /// @param domain The domain, for the work fields and the global extents.
  /// @param G The horizontal grid.
  /// @param GV The vertical grid.
  /// @param params Runtime parameters.
  /// @param directory The directory the energy file goes in.
  /// @param start_time The start time of the simulation.
  /// @param calendar The calendar, for the dates in the messages. MOM6 takes
  ///        it from the time manager's global state.
  /// @throws logger::FatalError if ENABLE_THERMODYNAMICS is true, if
  ///         READ_DEPTH_LIST is true and DEPTH_LIST_FILE exists, which are
  ///         not implemented yet, or if ENERGYSAVEDAYS is not positive.
  SumOutput(const Domain &domain, const Grid &G, const VerticalGrid &GV, RuntimeParams &params,
            const std::string &directory, Time start_time, Calendar calendar);

  // The energy file can't be shared, and the references can't be reseated.
  SumOutput(const SumOutput &) = delete;
  SumOutput &operator=(const SumOutput &) = delete;
  /// @brief Move the diagnostics into a new object, which takes over the
  /// energy file, the depth list, the schedule and the totals. It refers to
  /// the same domain and grids, which must outlive it. The moved-from object
  /// must not be used again.
  /// @param other The diagnostics to move from.
  SumOutput(SumOutput &&other) = default;
  SumOutput &operator=(SumOutput &&) = delete;

  /// @brief Compute the integrated diagnostics, if they are due, write them
  /// to stdout and the energy file, and stop the run if the energy or the
  /// number of truncations is too large. The analogue of MOM6's
  /// write_energy. A collective call.
  ///
  /// The first call always writes, and sets the schedule of the next writes.
  /// @param u The zonal velocity [L T-1 ~> m s-1], at u points. Only the
  ///        valid points are read.
  /// @param v The meridional velocity [L T-1 ~> m s-1], at v points. Only the
  ///        valid points are read.
  /// @param h The layer thickness [H ~> m or kg m-2], at h points. Only the
  ///        valid points are read.
  /// @param day The current model time.
  /// @param n The time step number of the current run.
  /// @param ntrunc The number of velocity truncations on this PE since the
  ///        last write. When the diagnostics are written, it is summed over the
  ///        PEs, and then set to 0. MOM6 keeps a pointer to it instead.
  /// @param dt_forcing The forcing time step. A write is due when the next
  ///        write time is less than half of it away. 2 s by default, as in MOM6.
  /// @return The diagnostics, or nullopt if no write is due.
  /// @throws logger::FatalError if the energy per unit mass is a NaN or
  ///         larger than MAX_ENERGY, if the number of truncations is
  ///         larger than MAXTRUNC, or, at the first call, if the root PE
  ///         can't open the energy file. Each is thrown on every PE.
  std::optional<EnergyStats> write_energy(const amrex::MultiFab &u, const amrex::MultiFab &v,
                                          const amrex::MultiFab &h, Time day, int n, int &ntrunc,
                                          std::optional<Duration> dt_forcing = std::nullopt);

  /// @brief The path of the ASCII energy file.
  /// @return The path.
  const std::string &energyfile() const { return energyfile_; }

  /// @brief The depth list. Empty if CALCULATE_APE is false.
  /// @return The depth list.
  const DepthList &depth_list() const { return DL_; }

private:
  const Domain &domain_;    ///< The domain, for the work fields.
  const Grid &G_;           ///< The horizontal grid.
  const VerticalGrid &GV_;  ///< The vertical grid.

  DepthList DL_;  ///< The sorted depth list.
  /// For each layer, the entry of DL_ (1-based, as in MOM6) whose volume was
  /// just below the volume beneath the layer's top interface at the last
  /// write. It starts the search at the next write.
  std::vector<int> lH_;

  bool do_APE_calc_ = true;      ///< If true, calculate the available potential energy.
  bool use_temperature_ = true;  ///< If true, temperature and salinity are state variables.
  /// The fresh water added by the surface fluxes on this PE since the last
  /// write [kg]. Nothing adds to it until accumulate_net_input is ported.
  EFP fresh_water_in_EFP_;
  EFP mass_prev_EFP_;  ///< The total mass of the ocean at the last write [kg].
  // defer: net_salt_in_EFP, net_heat_in_EFP, heat_prev_EFP and salt_prev_EFP,
  //        with the temperature and salinity terms.

  amrex::Real dt_in_T_ = 0.0;  ///< The baroclinic dynamics time step [T ~> s].

  Duration energysavedays_{};            ///< The interval between writes.
  Duration energysavedays_geometric_{};  ///< The current interval of the geometric
                                         ///< progression of writes, which doubles after
                                         ///< each write.
  bool energysave_geometric_ = false;    ///< If true, the writes follow a geometric progression.
  Time write_energy_time_;               ///< The time of the next write.
  Time geometric_end_time_;              ///< The time to end the geometric progression and
                                         ///< go back to the interval energysavedays_.

  double timeunit_ = 86400.0;  ///< The length of the time unit of the time axis and
                               ///< of ENERGYSAVEDAYS [s].
  bool date_stamped_output_ = true;       ///< If true, use dates (not times) in messages to stdout.
  bool ISO_date_stamped_output_ = false;  ///< If true, use ISO formatted dates in messages to stdout.
  Time start_time_;     ///< The start time of the simulation.
  Calendar calendar_;   ///< The calendar of the dates in the messages.

  amrex::Real max_Energy_ = 0.0;  ///< The largest energy per unit mass allowed
                                  ///< [L2 T-2 ~> m2 s-2].
  int maxtrunc_ = 0;              ///< The number of truncations per write interval
                                  ///< at which the run is stopped.
  bool write_stocks_ = true;      ///< If true, write the integrated amounts to stdout.
  bool write_min_max_ = false;    ///< If true, write the extrema of the tracers to stdout.
  bool write_min_max_loc_ = false;  ///< If true, write the locations of the extrema too.

  int previous_calls_ = 0;   ///< The number of writes so far.
  std::string energyfile_;   ///< The path of the ASCII energy file.
  std::ofstream fileenergy_ascii_;  ///< The ASCII energy file. Open on the root PE only.
};

} // namespace MOM
