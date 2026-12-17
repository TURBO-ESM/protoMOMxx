find_package(GTest QUIET)
if(NOT GTest_FOUND)
  if(PROTOMOM_FETCH_DEPS)
    include(FetchContent)
    FetchContent_Declare(
      googletest
      URL https://github.com/google/googletest/archive/refs/tags/v1.14.0.zip
      DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    )
    FetchContent_MakeAvailable(googletest)
  else()
    message(FATAL_ERROR
      "GTest not found. Install GoogleTest or set CMAKE_PREFIX_PATH "
      "to include its install location, or configure with "
      "-DPROTOMOM_FETCH_DEPS=ON to download it automatically.")
  endif()
endif()
enable_testing()

include(GoogleTest)

# MOM C++ kernel tests (mom_kernels only; no TIM or model sources needed).
add_subdirectory(test_mom)

# The remaining tests need the model targets, which a kernels-only configure
# does not define.
if(PROTOMOM_KERNELS_ONLY)
  return()
endif()

# Every test below, here and in the subdirectories, links the throwing fatal
# handler, so logger::fatal throws FatalError instead of stopping the run.
add_library(MOM_test_fatal_handler OBJECT support/MOM_test_fatal_handler.cpp)
target_link_libraries(MOM_test_fatal_handler PRIVATE MOM_src_framework)
link_libraries(MOM_test_fatal_handler)

# Output directories, unique to each run, for the tests that write files.
add_library(MOM_test_output_dir STATIC support/MOM_test_output_dir.cpp)
target_include_directories(MOM_test_output_dir PUBLIC support)
target_link_libraries(MOM_test_output_dir PUBLIC GTest::gtest MOM_config_src_infra)

add_executable(test_MOM_logger MOM_logger/test_MOM_logger.cpp)
add_executable(test_MOM_nml_parser MOM_nml_parser/test_MOM_nml_parser.cpp)
add_executable(test_MOM_io MOM_io/test_MOM_io.cpp)
add_executable(test_MOM_directories MOM_directories/test_MOM_directories.cpp)
add_executable(test_MOM_file_parser MOM_file_parser/test_MOM_file_parser.cpp)
add_executable(test_MOM_document MOM_document/test_MOM_document.cpp)
add_executable(test_MOM_model MOM_model/test_MOM_model.cpp)
add_executable(test_MOM_domains MOM_domains/test_MOM_domains.cpp)
add_executable(test_MOM_grid MOM_grid/test_MOM_grid.cpp)
add_executable(test_MOM_fixed_initialization MOM_fixed_initialization/test_MOM_fixed_initialization.cpp)
add_executable(test_MOM_vertical_grid MOM_vertical_grid/test_MOM_vertical_grid.cpp)
add_executable(test_MOM_state MOM_state/test_MOM_state.cpp)
target_link_libraries(test_MOM_logger GTest::gtest_main MOM_src_framework)
target_link_libraries(test_MOM_nml_parser GTest::gtest_main MOM_src_framework)
target_link_libraries(test_MOM_io GTest::gtest_main MOM_src_framework)
target_link_libraries(test_MOM_directories GTest::gtest_main MOM_src_framework)
target_link_libraries(test_MOM_file_parser GTest::gtest_main MOM_src_framework)
target_link_libraries(test_MOM_document GTest::gtest_main MOM_src_framework)
target_link_libraries(test_MOM_model GTest::gtest MOM_src_core MOM_config_src_infra
                      MOM_test_output_dir)
target_link_libraries(test_MOM_domains GTest::gtest MOM_src_framework MOM_config_src_infra)
target_link_libraries(test_MOM_grid GTest::gtest MOM_src_initialization MOM_config_src_infra)
target_link_libraries(test_MOM_fixed_initialization GTest::gtest MOM_src_initialization MOM_config_src_infra)
target_link_libraries(test_MOM_vertical_grid GTest::gtest_main MOM_src_types)
target_link_libraries(test_MOM_state GTest::gtest MOM_src_initialization MOM_config_src_infra)

gtest_discover_tests(test_MOM_logger PROPERTIES LABELS "unit")
gtest_discover_tests(test_MOM_nml_parser PROPERTIES LABELS "unit")
gtest_discover_tests(test_MOM_io PROPERTIES LABELS "unit")
gtest_discover_tests(test_MOM_directories PROPERTIES LABELS "unit")
gtest_discover_tests(test_MOM_file_parser PROPERTIES LABELS "unit")
gtest_discover_tests(test_MOM_document PROPERTIES LABELS "unit")
gtest_discover_tests(test_MOM_model PROPERTIES LABELS "unit")
gtest_discover_tests(test_MOM_domains PROPERTIES LABELS "unit")
gtest_discover_tests(test_MOM_grid PROPERTIES LABELS "unit")
gtest_discover_tests(test_MOM_fixed_initialization PROPERTIES LABELS "unit")
gtest_discover_tests(test_MOM_vertical_grid PROPERTIES LABELS "unit")
gtest_discover_tests(test_MOM_state PROPERTIES LABELS "unit")

add_test(NAME test_MOM_domains_mpi
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_MOM_domains> ${MPIEXEC_POSTFLAGS})
set_tests_properties(test_MOM_domains_mpi PROPERTIES LABELS "mpi" PROCESSORS 2)

add_test(NAME test_MOM_grid_mpi
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_MOM_grid> ${MPIEXEC_POSTFLAGS})
set_tests_properties(test_MOM_grid_mpi PROPERTIES LABELS "mpi" PROCESSORS 2)

add_test(NAME test_MOM_fixed_initialization_mpi
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_MOM_fixed_initialization> ${MPIEXEC_POSTFLAGS})
set_tests_properties(test_MOM_fixed_initialization_mpi PROPERTIES LABELS "mpi" PROCESSORS 2)

add_test(NAME test_MOM_state_mpi
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_MOM_state> ${MPIEXEC_POSTFLAGS})
set_tests_properties(test_MOM_state_mpi PROPERTIES LABELS "mpi" PROCESSORS 2)

# Tests the continuity solver.
add_executable(test_MOM_continuity MOM_continuity/test_MOM_continuity.cpp)
target_link_libraries(test_MOM_continuity GTest::gtest MOM_src_core MOM_config_src_infra)
gtest_discover_tests(test_MOM_continuity PROPERTIES LABELS "unit")
add_test(NAME test_MOM_continuity_mpi
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_MOM_continuity> ${MPIEXEC_POSTFLAGS})
set_tests_properties(test_MOM_continuity_mpi PROPERTIES LABELS "mpi" PROCESSORS 2)

# Tests the Coriolis and momentum advection terms.
add_executable(test_MOM_CoriolisAdv MOM_CoriolisAdv/test_MOM_CoriolisAdv.cpp)
target_link_libraries(test_MOM_CoriolisAdv GTest::gtest MOM_src_core MOM_config_src_infra)
gtest_discover_tests(test_MOM_CoriolisAdv PROPERTIES LABELS "unit")
add_test(NAME test_MOM_CoriolisAdv_mpi
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_MOM_CoriolisAdv> ${MPIEXEC_POSTFLAGS})
set_tests_properties(test_MOM_CoriolisAdv_mpi PROPERTIES LABELS "mpi" PROCESSORS 2)

# Tests the pressure gradient acceleration.
add_executable(test_MOM_PressureForce MOM_PressureForce/test_MOM_PressureForce.cpp)
target_link_libraries(test_MOM_PressureForce GTest::gtest MOM_src_core MOM_config_src_infra)
gtest_discover_tests(test_MOM_PressureForce PROPERTIES LABELS "unit")

# Tests the horizontal viscosity.
add_executable(test_MOM_hor_visc MOM_hor_visc/test_MOM_hor_visc.cpp)
target_link_libraries(test_MOM_hor_visc GTest::gtest MOM_src_core MOM_config_src_infra)
gtest_discover_tests(test_MOM_hor_visc PROPERTIES LABELS "unit")
add_test(NAME test_MOM_hor_visc_mpi
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_MOM_hor_visc> ${MPIEXEC_POSTFLAGS})
set_tests_properties(test_MOM_hor_visc_mpi PROPERTIES LABELS "mpi" PROCESSORS 2)

# Tests the setup of the vertical viscosities.
add_executable(test_MOM_set_viscosity MOM_set_viscosity/test_MOM_set_viscosity.cpp)
target_link_libraries(test_MOM_set_viscosity GTest::gtest MOM_src_core MOM_config_src_infra)
gtest_discover_tests(test_MOM_set_viscosity PROPERTIES LABELS "unit")

# Tests the vertical viscosity and the wind stress.
add_executable(test_MOM_vert_friction MOM_vert_friction/test_MOM_vert_friction.cpp)
target_link_libraries(test_MOM_vert_friction GTest::gtest MOM_src_core MOM_config_src_infra)
gtest_discover_tests(test_MOM_vert_friction PROPERTIES LABELS "unit")
add_test(NAME test_MOM_vert_friction_mpi
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_MOM_vert_friction> ${MPIEXEC_POSTFLAGS})
set_tests_properties(test_MOM_vert_friction_mpi PROPERTIES LABELS "mpi" PROCESSORS 2)

# Tests the vertical extent of the layers.
add_executable(test_MOM_interface_heights MOM_interface_heights/test_MOM_interface_heights.cpp)
target_link_libraries(test_MOM_interface_heights GTest::gtest MOM_src_core MOM_config_src_infra)
gtest_discover_tests(test_MOM_interface_heights PROPERTIES LABELS "unit")

# Tests the unsplit RK2 time stepper's setup.
add_executable(test_MOM_dynamics_unsplit_RK2
  MOM_dynamics_unsplit_RK2/test_MOM_dynamics_unsplit_RK2.cpp)
target_link_libraries(test_MOM_dynamics_unsplit_RK2 GTest::gtest MOM_src_core MOM_config_src_infra)
gtest_discover_tests(test_MOM_dynamics_unsplit_RK2 PROPERTIES LABELS "unit")
add_test(NAME test_MOM_dynamics_unsplit_RK2_mpi
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_MOM_dynamics_unsplit_RK2> ${MPIEXEC_POSTFLAGS})
set_tests_properties(test_MOM_dynamics_unsplit_RK2_mpi PROPERTIES LABELS "mpi" PROCESSORS 2)

# Tests the Fortran edit descriptor formatting.
add_executable(test_MOM_fortran_format MOM_fortran_format/test_MOM_fortran_format.cpp)
target_link_libraries(test_MOM_fortran_format GTest::gtest_main MOM_src_framework)
gtest_discover_tests(test_MOM_fortran_format PROPERTIES LABELS "unit")

# Tests the reductions across PEs and the reproducing sums.
add_executable(test_MOM_coms MOM_coms/test_MOM_coms.cpp)
target_link_libraries(test_MOM_coms GTest::gtest MOM_src_framework MOM_config_src_infra)
gtest_discover_tests(test_MOM_coms PROPERTIES LABELS "unit")
add_test(NAME test_MOM_coms_mpi
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_MOM_coms> ${MPIEXEC_POSTFLAGS})
set_tests_properties(test_MOM_coms_mpi PROPERTIES LABELS "mpi" PROCESSORS 2)

# Tests the integrated diagnostics (the energy file).
add_executable(test_MOM_sum_output MOM_sum_output/test_MOM_sum_output.cpp)
target_link_libraries(test_MOM_sum_output GTest::gtest MOM_src_diagnostics
                      MOM_src_initialization MOM_config_src_infra MOM_test_output_dir)
gtest_discover_tests(test_MOM_sum_output PROPERTIES LABELS "unit")
add_test(NAME test_MOM_sum_output_mpi
         COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2
                 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:test_MOM_sum_output> ${MPIEXEC_POSTFLAGS})
set_tests_properties(test_MOM_sum_output_mpi PROPERTIES LABELS "mpi" PROCESSORS 2)

add_subdirectory(config_src)

# System/regression test: run the full protoMOMxx executable against the double_gyre example
# and confirm its MOM_parameters_doc.* output matches the golden copies committed under
# double_gyre/.
set(DOUBLE_GYRE_SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/double_gyre)
set(DOUBLE_GYRE_RUN_DIR ${CMAKE_CURRENT_BINARY_DIR}/double_gyre)
file(COPY ${DOUBLE_GYRE_SOURCE_DIR}/ DESTINATION ${DOUBLE_GYRE_RUN_DIR}
     PATTERN "MOM_parameters_doc.*" EXCLUDE)

add_test(NAME double_gyre_smoke
         COMMAND $<TARGET_FILE:protoMOMxx>
         WORKING_DIRECTORY ${DOUBLE_GYRE_RUN_DIR})
set_tests_properties(double_gyre_smoke PROPERTIES
  LABELS doubleGyreFileSetup
  FIXTURES_SETUP DoubleGyreDataGen)

add_test(NAME double_gyre_regression
         COMMAND ${CMAKE_COMMAND}
                 -DEXPECTED_DIR=${DOUBLE_GYRE_SOURCE_DIR}
                 -DACTUAL_DIR=${DOUBLE_GYRE_RUN_DIR}
                 -P ${DOUBLE_GYRE_SOURCE_DIR}/check_regression.cmake)
set_tests_properties(double_gyre_regression PROPERTIES
  LABELS system
  FIXTURES_REQUIRED DoubleGyreDataGen)
