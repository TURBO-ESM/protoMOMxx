# CMake configuration for src/diagnostics
add_library(MOM_src_diagnostics
  MOM_sum_output.cpp
)

target_include_directories(MOM_src_diagnostics
  PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}
)

# The per-cell terms of write_energy are the box-level kernels in
# src/mom_kernels (mom_sum_output), shared with the MOM6 bridge.
target_link_libraries(MOM_src_diagnostics
  PUBLIC
    MOM_src_types
  PRIVATE
    mom_kernels
)
add_amrex_to_protomom_target(MOM_src_diagnostics)
