#pragma once
/// @file MOM.hpp
/// @brief Main header for the Modular Ocean Model (MOM) core.

#include <optional>
#include <string>

#include <AMReX_REAL.H>

#include "MOM_domain_infra.hpp"
#include "MOM_dynamics_unsplit_RK2.hpp"
#include "MOM_file_parser.hpp"
#include "MOM_forcing_type.hpp"
#include "MOM_grid.hpp"
#include "MOM_porous_barrier.hpp"
#include "MOM_set_viscosity.hpp"
#include "MOM_state.hpp"
#include "MOM_sum_output.hpp"
#include "MOM_time_manager.hpp"
#include "MOM_vertical_grid.hpp"

namespace MOM {

/// @brief The Model class is the main interface of the MOM core: it owns the
/// model state and subsystems and provides the entry points the driver calls.
///
/// The constructor performs the full initialization. It is the analogue of
/// MOM6's initialize_MOM (src/core/MOM.F90). The constructor is decomposed
/// into phases that mirror the topology of MOM6's initialize_MOM.
class Model {
public:
  /// @brief Scalar configuration switches of the model (the analogue of the
  /// scalar members of MOM6's MOM_control_struct).
  struct Config {
    bool split = true;            ///< Use split time stepping.
    bool use_alt_split = false;   ///< Use the split_RK2b variant of the split scheme.
    bool use_RK2 = false;         ///< Use RK2 (not RK3) in unsplit stepping.
    bool fpmix = false;           ///< Use the FPMIX algorithm.
    bool debug = false;           ///< Write verbose debugging data.
    amrex::Real dt = 0.0;         ///< The baroclinic dynamics time step [T ~> s].
    amrex::Real dt_therm = 0.0;   ///< The thermodynamic time step [T ~> s].
    int first_direction = 0;      ///< Which direction goes first in directionally
                                  ///< split updates: x if even, y if odd. MOM6
                                  ///< keeps it in G%first_direction.
  };

  /// @brief Initialize the model (the analogue of MOM6's initialize_MOM).
  /// @param params Runtime parameters. Injected by the driver.
  /// @param output_directory The directory the model's output files go in
  ///        (MOM6's dirs%output_directory).
  /// @param time_init The start time of the whole simulation (MOM6's
  ///        Time_init).
  /// @param calendar The calendar of the run. MOM6 takes it from the time
  ///        manager's global state.
  /// @pre The infrastructure layer (AMReX) is initialized.
  Model(RuntimeParams &params,
        const std::string &output_directory,
        Time time_init,
        Calendar calendar);

  // The time stepper refers to the model's own domain, grids and open face
  // fractions. A copy or a move would leave it pointing at the original's.
  Model(const Model &) = delete;
  Model &operator=(const Model &) = delete;
  Model(Model &&) = delete;
  Model &operator=(Model &&) = delete;

  /// @brief Finish the initialization once the forcing is set, and write the
  /// integrated diagnostics of the initial state (the analogue of MOM6's
  /// finish_MOM_initialization).
  /// @param time The model time.
  /// @throws logger::FatalError if the initial state fails the energy checks
  ///         of SumOutput::write_energy.
  void finish_initialization(Time time);

  /// @brief Advance the model over a time interval (the analogue of MOM6's
  /// step_MOM). As in MOM6, the interval is split into equal dynamics steps
  /// no longer than DT, and each step dispatches on the time stepping scheme.
  /// At the end, the integrated diagnostics are written when they are due.
  /// The force terms of the unsplit RK2 step are stubs for now, so a state at
  /// rest stays at rest.
  /// @param forces The mechanical forcing over the interval.
  /// @param time_start The model time at the start of the interval.
  /// @param time_interval The time interval covered by this call [T ~> s].
  /// @throws logger::FatalError for currently unsupported schemes, and when
  ///         the state fails the energy checks of SumOutput::write_energy.
  void step(const MechForcing &forces, Time time_start, amrex::Real time_interval);

  /// @brief Read-only access to the model configuration switches.
  /// @return Const reference to the model configuration switches.
  const Config &config() const { return config_; }

  /// @brief Read-only access to the computational domain.
  /// @return Const reference to the model's domain.
  const Domain &domain() const { return domain_; }

  /// @brief Read-only access to the horizontal grid.
  /// @return Const reference to the model's horizontal grid.
  const Grid &grid() const { return grid_; }

  /// @brief Read-only access to the vertical grid.
  /// @return Const reference to the model's vertical grid.
  const VerticalGrid &vertical_grid() const { return vgrid_; }

  /// @brief Read-only access to the prognostic state.
  /// @return Const reference to the model's prognostic state.
  const State &state() const { return state_; }

private:
  // config_ initialization must precede domain_: its initializer sets the log 
  // verbosity in effect for the later initializers' messages.
  Config config_;

  /// @brief The computational domain: global extents, connectivity, halo
  /// metadata, and the horizontal decomposition.
  Domain domain_;

  /// @brief The horizontal grid: metric fields at the h/q/u/v points and the
  /// Coriolis parameter, on domain_'s decomposition.
  Grid grid_;

  /// @brief The vertical grid and its coordinate: the layer count, the reduced
  /// gravities across the interfaces, and the layer target densities.
  VerticalGrid vgrid_;

  /// @brief The prognostic state: the velocities and the layer thicknesses,
  /// on domain_'s decomposition with vgrid_'s layers.
  State state_;

  /// @brief The open fractions of the cell faces, 1 everywhere without
  /// porous barriers.
  PorousBarrier pbv_;

  /// @brief The viscosities and bottom boundary layer properties, which
  /// set_visc_ creates and sets and the dynamics read (MOM6's visc).
  ViscFields visc_;

  /// @brief The setup of the vertical viscosities.
  SetVisc set_visc_;

  /// @brief The unsplit RK2 time stepper. Set only when SPLIT is false and
  /// USE_RK2 is true. It refers to domain_, grid_, vgrid_, pbv_ and set_visc_.
  std::optional<DynUnsplitRK2> dyn_unsplit_RK2_;

  /// @brief The number of velocity truncations since the last write of the
  /// integrated diagnostics (MOM6's CS%ntrunc).
  /// defer: MOM6's vertvisc counts the truncations. vertvisc keeps its
  ///        count local for now (MOM_vert_friction.cpp), so this stays 0.
  int ntrunc_ = 0;

  /// @brief The total number of dynamics steps taken (MOM6's CS%nstep_tot).
  int nstep_tot_ = 0;

  /// @brief The integrated diagnostics (the energy file). Set at the end of
  /// the constructor, as MOM6 sets them up at the end of initialize_MOM. It
  /// refers to domain_, grid_ and vgrid_, which are declared before it so
  /// that they outlive it.
  std::optional<SumOutput> sum_output_;

  /// @brief Whether all phases of the update are at the same time (MOM6's
  /// MOM_state_is_synchronized). The integrated diagnostics are written
  /// only then.
  /// @return True if the state is synchronized.
  bool state_is_synchronized() const;

  /// @brief Read the scalar configuration switches into a Config object.
  static Config read_config_switches(RuntimeParams &params);

  /// @brief Initialize the dynamics for the configured time stepping scheme,
  /// with MOM6's four-way dispatch of register_restarts_dyn_* and
  /// initialize_dyn_* (split_RK2b, split_RK2, unsplit_RK2, unsplit).
  /// @param params Runtime parameters.
  /// @throws logger::FatalError for currently unsupported schemes.
  void initialize_dynamics(RuntimeParams &params);
};

} // namespace MOM
