# CMake configuration for the solo driver

# The driver's time setup and surface forcing, in a library so that they can be
# unit tested.
add_library(MOM_config_src_solo_driver
  MOM_run_control.cpp
  MOM_surface_forcing.cpp
)

target_include_directories(MOM_config_src_solo_driver
  PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}
)

target_link_libraries(MOM_config_src_solo_driver
  PUBLIC
    MOM_src_framework
    MOM_src_initialization
    MOM_config_src_infra
)
add_amrex_to_protomom_target(MOM_config_src_solo_driver)

if(PROTOMOM_CUDA)
  # This library has no CUDA sources of its own, but links two in-project CUDA
  # targets, so CUDA_RESOLVE_DEVICE_SYMBOLS can default ON for it. That makes
  # CMake perform a premature, partial device link and embed the resulting
  # (already-resolved) cmake_device_link.o inside its archive, which corrupts
  # nvlink's module-id table ("unexpected data in module_ids") when later
  # mixed with raw relocatable device objects at protoMOMxx's real device
  # link. Only that final executable should resolve device symbols.
  set_target_properties(MOM_config_src_solo_driver PROPERTIES CUDA_RESOLVE_DEVICE_SYMBOLS OFF)
endif()

add_executable(protoMOMxx MOM_driver.cpp)
set_target_properties(protoMOMxx PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

target_link_libraries(protoMOMxx PRIVATE
    MOM_config_src_solo_driver
    MOM_src_framework
    MOM_src_core
    MOM_config_src_infra
)
add_amrex_to_protomom_target(protoMOMxx)
