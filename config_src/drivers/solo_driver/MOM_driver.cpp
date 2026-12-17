/**
 * @file MOM_driver.cpp
 * @brief Driver program for protoMOMxx
 */

#include <exception>

#include "MOM.hpp"
#include "MOM_directories.hpp"
#include "MOM_forcing_type.hpp"
#include "MOM_infra.hpp"
#include "MOM_logger.hpp"
#include "MOM_run_control.hpp"
#include "MOM_surface_forcing.hpp"
#include "MOM_time_manager.hpp"

/// @brief Main entry point for the protoMOMxx driver program.
/// @param argc Number of arguments including binary name.
/// @param argv Parameter command line as array pointers.
/// @return Exit code (0 for success, non-zero for failure)
int main(int argc, char* argv[]) {
  MOM::logger::info("Hello C++ world. This is protoMOMxx!");

  // Initialize the infrastructure layer via MOM::Infra, a wrapper
  // around TIM::Runtime. This initializes MPI and AMReX, which are
  // finalized automatically when this scope exits. It is outside the try
  // block, so MPI is still running when an exception is caught below.
  const MOM::Infra infra(argc, argv);

  try {

    // todo: ensemble manager (from the infrastructure layer.)
    const int ensemble_num = -1;

    // Read input.nml to determine input/output directories and param file names
    const MOM::Directories directories(ensemble_num);

    // RuntimeParams reads the parameter files specified in input.nml.
    MOM::RuntimeParams params(directories.parameter_filenames(), "MOM_parameters_doc");

    // The calendar and the start time of the run, from ocean_solo_nml.
    const MOM::RunStart start = MOM::read_ocean_solo_nml("input.nml", directories.restart_input_dir());
    // defer: time_interp_external_init()

    // Initialize the core MOM object (the analogue of MOM6's initialize_MOM).
    MOM::Model model(params, directories.output_directory(), start.start_time, start.calendar);

    // defer: extract_surface_state(), the surface state, which nothing reads
    //        yet. MOM6's set_forcing passes it to the forcing configurations,
    //        and the 2-gyre winds do not use it.

    // The surface forcing (the analogue of MOM6's surface_forcing_init).
    MOM::SurfaceForcing surface_forcing(params);

    bool use_waves = false;
    params.get("USE_WAVES", use_waves,
               {.default_value = false,
                .desc = "If true, enables surface wave modules."});
    if (use_waves) {
      // defer: MOM_wave_interface_init()
      MOM::logger::fatal("MOM_driver: The surface wave modules (USE_WAVES = True) are not "
                         "implemented yet.");
    }
    // defer: data_override_init(), ice shelf hooks

    // The run-control parameters: the forcing time step and the end time.
    const MOM::RunControl run = MOM::read_run_control(params, start.start_time);
    // todo: close_param_file() (the unused-parameter check)
    // defer: write_time_stamp_file(), MOM_write_cputime_init(), the restart schedule

    // The mechanical forcing, which set_forcing sets for each forcing step.
    MOM::MechForcing forces = MOM::make_mech_forcing(model.domain());

    // The main loop, one forcing time step per pass.
    MOM::Time time = start.start_time;
    bool first_pass = true;
    while (time < run.time_end) {
      surface_forcing.set_forcing(forces, model.grid());
      // todo: the forcing checksums (MOM_mech_forcing_chksum) when DEBUG is
      //       true, with the checksum oracle.
      if (first_pass) {
        // The first energy output. MOM6's finish_MOM_initialization also
        // writes the initial conditions and sets up the particles, which are
        // not implemented yet.
        model.finish_initialization(time);
        first_pass = false;
      }
      model.step(forces, time, MOM::time_to_real(run.time_step_ocean));
      time += run.time_step_ocean;
      // defer: mech_forcing_diags(), forcing_diagnostics(), incremental restarts
    }

    // defer: save_MOM_restart(), write_ocean_solo_res(), diag_mediator_end()
    // todo: MOM_end()

    return 0;

  } catch (const std::exception& e) {
    // Errors stop the run through logger::fatal, which aborts every PE. An
    // exception that gets here (e.g., from the standard library) may have
    // been thrown on this PE alone, and returning would leave the other PEs
    // waiting in their next collective, so it stops the run the same way.
    MOM::logger::fatal("protoMOMxx terminated with an unhandled exception: ", e.what());
  }
}
