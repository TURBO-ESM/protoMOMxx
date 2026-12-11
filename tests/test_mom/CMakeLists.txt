# CMake project for the MOM C++ kernel unit tests (target: mom_kernels).
#
# Three ways to build it:
#
#   1. Inside protoMOMxx, with -DPROTOMOM_ADD_TEST_TARGETS=ON. protoMOMxx
#      supplies AMReX, GoogleTest and mom_kernels. The executable is always
#      built; its tests are registered with ctest only when TEST_MOM_DATA_DIR
#      is set, so a plain test configure does not need the fixtures.
#
#   2. Standalone, against an installed AMReX (point CMAKE_PREFIX_PATH at it):
#        cmake -S tests/test_mom -B build/test_mom -DTEST_MOM_DATA_DIR=...
#        cmake --build build/test_mom
#        ctest --test-dir build/test_mom --output-on-failure
#
#   3. Standalone, building AMReX from source. With no installed AMReX, the
#      tree at AMREX_SOURCE_DIR is added as a subdirectory. It defaults to the
#      turbo-stack submodule (../../../amrex relative to this file, i.e.
#      submodules/amrex seen from submodules/protoMOMxx/tests/test_mom).
#      Override with -DAMREX_SOURCE_DIR=...
#
# Standalone builds bring in ../../src/mom_kernels with PROTOMOM_MOM_BRIDGE=OFF,
# so only mom_kernels is defined and TIM is not needed.
#
# Captured Fortran I/O data is consumed via the `--data-dir=PATH` CLI flag on
# the test executable. ctest invocations get it injected from
# TEST_MOM_DATA_DIR (CMake cache variable) -- override on the configure line
# to point at a different capture directory.

cmake_minimum_required(VERSION 3.20)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    set(TEST_MOM_STANDALONE ON)
else()
    set(TEST_MOM_STANDALONE OFF)
endif()

if(TEST_MOM_STANDALONE)
    project(test_mom CXX)

    set(CMAKE_CXX_STANDARD 17)
    set(CMAKE_CXX_STANDARD_REQUIRED ON)
    set(CMAKE_CXX_EXTENSIONS OFF)

    # An installed AMReX built with AMReX_FORTRAN=ON requires Fortran to be
    # enabled before find_package (AMReXConfig.cmake hard-errors otherwise).
    # A no-op without a Fortran compiler.
    include(CheckLanguage)
    check_language(Fortran)
    if(CMAKE_Fortran_COMPILER)
        enable_language(Fortran)
    endif()

    # --- AMReX ------------------------------------------------------------
    # Prefer an installed AMReX if available; otherwise build the in-tree source.
    set(AMREX_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../../../amrex"
        CACHE PATH "Path to the AMReX source tree")

    find_package(AMReX QUIET)
    # Check after find_package: an installed AMReX sets AMReX_GPU_BACKEND from
    # its config. A from-source build reads it from the user's -D value. CUDA
    # must be on before mom_kernels and the tests mark sources LANGUAGE CUDA.
    if(AMReX_GPU_BACKEND STREQUAL "CUDA")
        enable_language(CUDA)
    endif()
    if(NOT AMReX_FOUND)
        if(NOT EXISTS "${AMREX_SOURCE_DIR}/CMakeLists.txt")
            message(FATAL_ERROR
                "AMReX not found via find_package and AMREX_SOURCE_DIR "
                "('${AMREX_SOURCE_DIR}') does not contain a CMakeLists.txt.")
        endif()
        message(STATUS "Building AMReX from source at ${AMREX_SOURCE_DIR}")
        set(AMReX_SPACEDIM 3 CACHE STRING "" FORCE)
        add_subdirectory(${AMREX_SOURCE_DIR}
                         ${CMAKE_CURRENT_BINARY_DIR}/_amrex)
    endif()

    # --- GTest ------------------------------------------------------------
    option(TEST_MOM_FETCH_GTEST
           "Download GoogleTest via FetchContent if find_package fails" ON)

    find_package(GTest QUIET)
    if(NOT GTest_FOUND)
        if(TEST_MOM_FETCH_GTEST)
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
                "-DTEST_MOM_FETCH_GTEST=ON to download it automatically.")
        endif()
    endif()

    enable_testing()
endif()

include(GoogleTest)

# --- Captured-data directory (used by --data-dir CLI flag) ---------------
set(TEST_MOM_DATA_DIR ""
    CACHE PATH "Directory containing the captured Fortran I/O .bin/.meta files")
if(TEST_MOM_STANDALONE AND NOT TEST_MOM_DATA_DIR)
    message(FATAL_ERROR
        "TEST_MOM_DATA_DIR is not set. Pass\n"
        "  -DTEST_MOM_DATA_DIR=/path/to/captured/fixtures\n"
        "on the cmake configure line.")
endif()

# --- MOM C++ kernels library (target: mom_kernels) ------------------------
if(TEST_MOM_STANDALONE)
    set(PROTOMOM_MOM_BRIDGE OFF)
    add_subdirectory(${CMAKE_CURRENT_SOURCE_DIR}/../../src/mom_kernels
                     ${CMAKE_CURRENT_BINARY_DIR}/mom_kernels)
endif()

# --- mom_continuity_ppm test ----------------------------------------------
add_executable(test_mom_continuity_ppm
    test_mom_main.cpp
    common/captured_io.cpp
    common/amrex_assertions.cpp
    mom_continuity_ppm/test_mom_continuity_ppm.cpp
)

# Every source in this target includes AMReX headers. With the CUDA backend
# those headers use __host__/__device__ qualifiers and CUDA kernel-launch
# syntax, so nvcc must compile them. CMake won't infer this from .cpp, so we
# set the language explicitly.
if(AMReX_GPU_BACKEND STREQUAL "CUDA")
    set_source_files_properties(
        test_mom_main.cpp
        common/captured_io.cpp
        common/amrex_assertions.cpp
        mom_continuity_ppm/test_mom_continuity_ppm.cpp
        PROPERTIES LANGUAGE CUDA)
endif()

target_include_directories(test_mom_continuity_ppm
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/common
)
target_link_libraries(test_mom_continuity_ppm
    PRIVATE
        mom_kernels
        GTest::gtest
)

if(TEST_MOM_DATA_DIR)
    gtest_discover_tests(test_mom_continuity_ppm
        EXTRA_ARGS --data-dir=${TEST_MOM_DATA_DIR}
        PROPERTIES LABELS "test_mom"
        # Discover at test-run time rather than build time. With the CUDA backend
        # the binary calls amrex::Initialize() which aborts on hosts without a GPU
        # (e.g. Derecho login nodes), so running it at POST_BUILD would break the
        # build.
        DISCOVERY_MODE PRE_TEST
    )
else()
    message(STATUS
        "TEST_MOM_DATA_DIR is not set: building test_mom_continuity_ppm without "
        "registering it with ctest. Pass -DTEST_MOM_DATA_DIR=/path/to/captured/fixtures "
        "to run it.")
endif()

# --- mom_coriolisadv test -------------------------------------------------
add_executable(test_mom_coriolisadv
    test_mom_main.cpp
    common/captured_io.cpp
    common/amrex_assertions.cpp
    mom_coriolisadv/test_mom_coriolisadv.cpp
)

# Every source in this target includes AMReX headers. With the CUDA backend
# those headers use __host__/__device__ qualifiers and CUDA kernel-launch
# syntax, so nvcc must compile them. CMake won't infer this from .cpp, so we
# set the language explicitly.
if(AMReX_GPU_BACKEND STREQUAL "CUDA")
    set_source_files_properties(
        test_mom_main.cpp
        common/captured_io.cpp
        common/amrex_assertions.cpp
        mom_coriolisadv/test_mom_coriolisadv.cpp
        PROPERTIES LANGUAGE CUDA)
endif()

target_include_directories(test_mom_coriolisadv
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/common
)
target_link_libraries(test_mom_coriolisadv
    PRIVATE
        mom_kernels
        GTest::gtest
)

if(TEST_MOM_DATA_DIR)
    gtest_discover_tests(test_mom_coriolisadv
        EXTRA_ARGS --data-dir=${TEST_MOM_DATA_DIR}
        PROPERTIES LABELS "test_mom"
        # Discover at test-run time rather than build time. With the CUDA backend
        # the binary calls amrex::Initialize() which aborts on hosts without a GPU
        # (e.g. Derecho login nodes), so running it at POST_BUILD would break the
        # build.
        DISCOVERY_MODE PRE_TEST
    )
else()
    message(STATUS
        "TEST_MOM_DATA_DIR is not set: building test_mom_coriolisadv without "
        "registering it with ctest. Pass -DTEST_MOM_DATA_DIR=/path/to/captured/fixtures "
        "to run it.")
endif()

# --- mom_vert_friction test -----------------------------------------------
add_executable(test_mom_vert_friction
    test_mom_main.cpp
    common/captured_io.cpp
    common/amrex_assertions.cpp
    mom_vert_friction/test_mom_vert_friction.cpp
)

# Every source in this target includes AMReX headers. With the CUDA backend
# those headers use __host__/__device__ qualifiers and CUDA kernel-launch
# syntax, so nvcc must compile them. CMake won't infer this from .cpp, so we
# set the language explicitly.
if(AMReX_GPU_BACKEND STREQUAL "CUDA")
    set_source_files_properties(
        test_mom_main.cpp
        common/captured_io.cpp
        common/amrex_assertions.cpp
        mom_vert_friction/test_mom_vert_friction.cpp
        PROPERTIES LANGUAGE CUDA)
endif()

target_include_directories(test_mom_vert_friction
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/common
)
target_link_libraries(test_mom_vert_friction
    PRIVATE
        mom_kernels
        GTest::gtest
)

if(TEST_MOM_DATA_DIR)
    gtest_discover_tests(test_mom_vert_friction
        EXTRA_ARGS --data-dir=${TEST_MOM_DATA_DIR}
        PROPERTIES LABELS "test_mom"
        # Discover at test-run time rather than build time. With the CUDA backend
        # the binary calls amrex::Initialize() which aborts on hosts without a GPU
        # (e.g. Derecho login nodes), so running it at POST_BUILD would break the
        # build.
        DISCOVERY_MODE PRE_TEST
    )
else()
    message(STATUS
        "TEST_MOM_DATA_DIR is not set: building test_mom_vert_friction without "
        "registering it with ctest. Pass -DTEST_MOM_DATA_DIR=/path/to/captured/fixtures "
        "to run it.")
endif()

# --- mom_hor_visc test ----------------------------------------------------
add_executable(test_mom_hor_visc
    test_mom_main.cpp
    common/captured_io.cpp
    common/amrex_assertions.cpp
    mom_hor_visc/test_mom_hor_visc.cpp
)

# Every source in this target includes AMReX headers. With the CUDA backend
# those headers use __host__/__device__ qualifiers and CUDA kernel-launch
# syntax, so nvcc must compile them. CMake won't infer this from .cpp, so we
# set the language explicitly.
if(AMReX_GPU_BACKEND STREQUAL "CUDA")
    set_source_files_properties(
        test_mom_main.cpp
        common/captured_io.cpp
        common/amrex_assertions.cpp
        mom_hor_visc/test_mom_hor_visc.cpp
        PROPERTIES LANGUAGE CUDA)
endif()

target_include_directories(test_mom_hor_visc
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/common
)
target_link_libraries(test_mom_hor_visc
    PRIVATE
        mom_kernels
        GTest::gtest
)

if(TEST_MOM_DATA_DIR)
    gtest_discover_tests(test_mom_hor_visc
        EXTRA_ARGS --data-dir=${TEST_MOM_DATA_DIR}
        PROPERTIES LABELS "test_mom"
        # Discover at test-run time rather than build time. With the CUDA backend
        # the binary calls amrex::Initialize() which aborts on hosts without a GPU
        # (e.g. Derecho login nodes), so running it at POST_BUILD would break the
        # build.
        DISCOVERY_MODE PRE_TEST
    )
else()
    message(STATUS
        "TEST_MOM_DATA_DIR is not set: building test_mom_hor_visc without "
        "registering it with ctest. Pass -DTEST_MOM_DATA_DIR=/path/to/captured/fixtures "
        "to run it.")
endif()

# --- mom_eos_linear test ---------------------------------------------------
add_executable(test_mom_eos_linear
    test_mom_main.cpp
    common/captured_io.cpp
    common/amrex_assertions.cpp
    mom_eos_linear/test_mom_eos_linear.cpp
)

# Every source in this target includes AMReX headers. With the CUDA backend
# those headers use __host__/__device__ qualifiers and CUDA kernel-launch
# syntax, so nvcc must compile them. CMake won't infer this from .cpp, so we
# set the language explicitly.
if(AMReX_GPU_BACKEND STREQUAL "CUDA")
    set_source_files_properties(
        test_mom_main.cpp
        common/captured_io.cpp
        common/amrex_assertions.cpp
        mom_eos_linear/test_mom_eos_linear.cpp
        PROPERTIES LANGUAGE CUDA)
endif()

target_include_directories(test_mom_eos_linear
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/common
)
target_link_libraries(test_mom_eos_linear
    PRIVATE
        mom_kernels
        GTest::gtest
)

if(TEST_MOM_DATA_DIR)
    gtest_discover_tests(test_mom_eos_linear
        EXTRA_ARGS --data-dir=${TEST_MOM_DATA_DIR}
        PROPERTIES LABELS "test_mom"
        # Discover at test-run time rather than build time. With the CUDA backend
        # the binary calls amrex::Initialize() which aborts on hosts without a GPU
        # (e.g. Derecho login nodes), so running it at POST_BUILD would break the
        # build.
        DISCOVERY_MODE PRE_TEST
    )
else()
    message(STATUS
        "TEST_MOM_DATA_DIR is not set: building test_mom_eos_linear without "
        "registering it with ctest. Pass -DTEST_MOM_DATA_DIR=/path/to/captured/fixtures "
        "to run it.")
endif()

# --- mom_eos_wright test ---------------------------------------------------
add_executable(test_mom_eos_wright
    test_mom_main.cpp
    common/captured_io.cpp
    common/amrex_assertions.cpp
    mom_eos_wright/test_mom_eos_wright.cpp
)

# Every source in this target includes AMReX headers. With the CUDA backend
# those headers use __host__/__device__ qualifiers and CUDA kernel-launch
# syntax, so nvcc must compile them. CMake won't infer this from .cpp, so we
# set the language explicitly.
if(AMReX_GPU_BACKEND STREQUAL "CUDA")
    set_source_files_properties(
        test_mom_main.cpp
        common/captured_io.cpp
        common/amrex_assertions.cpp
        mom_eos_wright/test_mom_eos_wright.cpp
        PROPERTIES LANGUAGE CUDA)
endif()

target_include_directories(test_mom_eos_wright
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/common
)
target_link_libraries(test_mom_eos_wright
    PRIVATE
        mom_kernels
        GTest::gtest
)

if(TEST_MOM_DATA_DIR)
    gtest_discover_tests(test_mom_eos_wright
        EXTRA_ARGS --data-dir=${TEST_MOM_DATA_DIR}
        PROPERTIES LABELS "test_mom"
        # Discover at test-run time rather than build time. With the CUDA backend
        # the binary calls amrex::Initialize() which aborts on hosts without a GPU
        # (e.g. Derecho login nodes), so running it at POST_BUILD would break the
        # build.
        DISCOVERY_MODE PRE_TEST
    )
else()
    message(STATUS
        "TEST_MOM_DATA_DIR is not set: building test_mom_eos_wright without "
        "registering it with ctest. Pass -DTEST_MOM_DATA_DIR=/path/to/captured/fixtures "
        "to run it.")
endif()

# --- mom_eos_wright_full test --------------------------------------------------
add_executable(test_mom_eos_wright_full
    test_mom_main.cpp
    common/captured_io.cpp
    common/amrex_assertions.cpp
    mom_eos_wright_full/test_mom_eos_wright_full.cpp
)

# Every source in this target includes AMReX headers. With the CUDA backend
# those headers use __host__/__device__ qualifiers and CUDA kernel-launch
# syntax, so nvcc must compile them. CMake won't infer this from .cpp, so we
# set the language explicitly.
if(AMReX_GPU_BACKEND STREQUAL "CUDA")
    set_source_files_properties(
        test_mom_main.cpp
        common/captured_io.cpp
        common/amrex_assertions.cpp
        mom_eos_wright_full/test_mom_eos_wright_full.cpp
        PROPERTIES LANGUAGE CUDA)
endif()

target_include_directories(test_mom_eos_wright_full
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/common
)
target_link_libraries(test_mom_eos_wright_full
    PRIVATE
        mom_kernels
        GTest::gtest
)

if(TEST_MOM_DATA_DIR)
    gtest_discover_tests(test_mom_eos_wright_full
        EXTRA_ARGS --data-dir=${TEST_MOM_DATA_DIR}
        PROPERTIES LABELS "test_mom"
        # Discover at test-run time rather than build time. With the CUDA backend
        # the binary calls amrex::Initialize() which aborts on hosts without a GPU
        # (e.g. Derecho login nodes), so running it at POST_BUILD would break the
        # build.
        DISCOVERY_MODE PRE_TEST
    )
else()
    message(STATUS
        "TEST_MOM_DATA_DIR is not set: building test_mom_eos_wright_full without "
        "registering it with ctest. Pass -DTEST_MOM_DATA_DIR=/path/to/captured/fixtures "
        "to run it.")
endif()

# --- mom_eos_wright_red test --------------------------------------------------
add_executable(test_mom_eos_wright_red
    test_mom_main.cpp
    common/captured_io.cpp
    common/amrex_assertions.cpp
    mom_eos_wright_red/test_mom_eos_wright_red.cpp
)

# Every source in this target includes AMReX headers. With the CUDA backend
# those headers use __host__/__device__ qualifiers and CUDA kernel-launch
# syntax, so nvcc must compile them. CMake won't infer this from .cpp, so we
# set the language explicitly.
if(AMReX_GPU_BACKEND STREQUAL "CUDA")
    set_source_files_properties(
        test_mom_main.cpp
        common/captured_io.cpp
        common/amrex_assertions.cpp
        mom_eos_wright_red/test_mom_eos_wright_red.cpp
        PROPERTIES LANGUAGE CUDA)
endif()

target_include_directories(test_mom_eos_wright_red
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/common
)
target_link_libraries(test_mom_eos_wright_red
    PRIVATE
        mom_kernels
        GTest::gtest
)

if(TEST_MOM_DATA_DIR)
    gtest_discover_tests(test_mom_eos_wright_red
        EXTRA_ARGS --data-dir=${TEST_MOM_DATA_DIR}
        PROPERTIES LABELS "test_mom"
        # Discover at test-run time rather than build time. With the CUDA backend
        # the binary calls amrex::Initialize() which aborts on hosts without a GPU
        # (e.g. Derecho login nodes), so running it at POST_BUILD would break the
        # build.
        DISCOVERY_MODE PRE_TEST
    )
else()
    message(STATUS
        "TEST_MOM_DATA_DIR is not set: building test_mom_eos_wright_red without "
        "registering it with ctest. Pass -DTEST_MOM_DATA_DIR=/path/to/captured/fixtures "
        "to run it.")
endif()

# --- mom_density_integrals test --------------------------------------------------
add_executable(test_mom_density_integrals
    test_mom_main.cpp
    common/captured_io.cpp
    common/amrex_assertions.cpp
    mom_density_integrals/test_mom_density_integrals.cpp
)

# Every source in this target includes AMReX headers. With the CUDA backend
# those headers use __host__/__device__ qualifiers and CUDA kernel-launch
# syntax, so nvcc must compile them. CMake won't infer this from .cpp, so we
# set the language explicitly.
if(AMReX_GPU_BACKEND STREQUAL "CUDA")
    set_source_files_properties(
        test_mom_main.cpp
        common/captured_io.cpp
        common/amrex_assertions.cpp
        mom_density_integrals/test_mom_density_integrals.cpp
        PROPERTIES LANGUAGE CUDA)
endif()

target_include_directories(test_mom_density_integrals
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/common
)
target_link_libraries(test_mom_density_integrals
    PRIVATE
        mom_kernels
        GTest::gtest
)

if(TEST_MOM_DATA_DIR)
    gtest_discover_tests(test_mom_density_integrals
        EXTRA_ARGS --data-dir=${TEST_MOM_DATA_DIR}
        PROPERTIES LABELS "test_mom"
        # Discover at test-run time rather than build time. With the CUDA backend
        # the binary calls amrex::Initialize() which aborts on hosts without a GPU
        # (e.g. Derecho login nodes), so running it at POST_BUILD would break the
        # build.
        DISCOVERY_MODE PRE_TEST
    )
else()
    message(STATUS
        "TEST_MOM_DATA_DIR is not set: building test_mom_density_integrals without "
        "registering it with ctest. Pass -DTEST_MOM_DATA_DIR=/path/to/captured/fixtures "
        "to run it.")
endif()

# --- mom_pressureforce_mont test --------------------------------------------------
add_executable(test_mom_pressureforce_mont
    test_mom_main.cpp
    common/captured_io.cpp
    common/amrex_assertions.cpp
    mom_pressureforce_mont/test_mom_pressureforce_mont.cpp
)

# Every source in this target includes AMReX headers. With the CUDA backend
# those headers use __host__/__device__ qualifiers and CUDA kernel-launch
# syntax, so nvcc must compile them. CMake won't infer this from .cpp, so we
# set the language explicitly.
if(AMReX_GPU_BACKEND STREQUAL "CUDA")
    set_source_files_properties(
        test_mom_main.cpp
        common/captured_io.cpp
        common/amrex_assertions.cpp
        mom_pressureforce_mont/test_mom_pressureforce_mont.cpp
        PROPERTIES LANGUAGE CUDA)
endif()

target_include_directories(test_mom_pressureforce_mont
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/common
)
target_link_libraries(test_mom_pressureforce_mont
    PRIVATE
        mom_kernels
        GTest::gtest
)

if(TEST_MOM_DATA_DIR)
    gtest_discover_tests(test_mom_pressureforce_mont
        EXTRA_ARGS --data-dir=${TEST_MOM_DATA_DIR}
        PROPERTIES LABELS "test_mom"
        # Discover at test-run time rather than build time. With the CUDA backend
        # the binary calls amrex::Initialize() which aborts on hosts without a GPU
        # (e.g. Derecho login nodes), so running it at POST_BUILD would break the
        # build.
        DISCOVERY_MODE PRE_TEST
    )
else()
    message(STATUS
        "TEST_MOM_DATA_DIR is not set: building test_mom_pressureforce_mont without "
        "registering it with ctest. Pass -DTEST_MOM_DATA_DIR=/path/to/captured/fixtures "
        "to run it.")
endif()

# --- mom_tidal_forcing test --------------------------------------------------
add_executable(test_mom_tidal_forcing
    test_mom_main.cpp
    common/captured_io.cpp
    common/amrex_assertions.cpp
    mom_tidal_forcing/test_mom_tidal_forcing.cpp
)

# Every source in this target includes AMReX headers. With the CUDA backend
# those headers use __host__/__device__ qualifiers and CUDA kernel-launch
# syntax, so nvcc must compile them. CMake won't infer this from .cpp, so we
# set the language explicitly.
if(AMReX_GPU_BACKEND STREQUAL "CUDA")
    set_source_files_properties(
        test_mom_main.cpp
        common/captured_io.cpp
        common/amrex_assertions.cpp
        mom_tidal_forcing/test_mom_tidal_forcing.cpp
        PROPERTIES LANGUAGE CUDA)
endif()

target_include_directories(test_mom_tidal_forcing
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/common
)
target_link_libraries(test_mom_tidal_forcing
    PRIVATE
        mom_kernels
        GTest::gtest
)

if(TEST_MOM_DATA_DIR)
    gtest_discover_tests(test_mom_tidal_forcing
        EXTRA_ARGS --data-dir=${TEST_MOM_DATA_DIR}
        PROPERTIES LABELS "test_mom"
        # Discover at test-run time rather than build time. With the CUDA backend
        # the binary calls amrex::Initialize() which aborts on hosts without a GPU
        # (e.g. Derecho login nodes), so running it at POST_BUILD would break the
        # build.
        DISCOVERY_MODE PRE_TEST
    )
else()
    message(STATUS
        "TEST_MOM_DATA_DIR is not set: building test_mom_tidal_forcing without "
        "registering it with ctest. Pass -DTEST_MOM_DATA_DIR=/path/to/captured/fixtures "
        "to run it.")
endif()

# --- mom_pressureforce_fv test --------------------------------------------------
add_executable(test_mom_pressureforce_fv
    test_mom_main.cpp
    common/captured_io.cpp
    common/amrex_assertions.cpp
    mom_pressureforce_fv/test_mom_pressureforce_fv.cpp
)

# Every source in this target includes AMReX headers. With the CUDA backend
# those headers use __host__/__device__ qualifiers and CUDA kernel-launch
# syntax, so nvcc must compile them. CMake won't infer this from .cpp, so we
# set the language explicitly.
if(AMReX_GPU_BACKEND STREQUAL "CUDA")
    set_source_files_properties(
        test_mom_main.cpp
        common/captured_io.cpp
        common/amrex_assertions.cpp
        mom_pressureforce_fv/test_mom_pressureforce_fv.cpp
        PROPERTIES LANGUAGE CUDA)
endif()

target_include_directories(test_mom_pressureforce_fv
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/common
)
target_link_libraries(test_mom_pressureforce_fv
    PRIVATE
        mom_kernels
        GTest::gtest
)

if(TEST_MOM_DATA_DIR)
    gtest_discover_tests(test_mom_pressureforce_fv
        EXTRA_ARGS --data-dir=${TEST_MOM_DATA_DIR}
        PROPERTIES LABELS "test_mom"
        # Discover at test-run time rather than build time. With the CUDA backend
        # the binary calls amrex::Initialize() which aborts on hosts without a GPU
        # (e.g. Derecho login nodes), so running it at POST_BUILD would break the
        # build.
        DISCOVERY_MODE PRE_TEST
    )
else()
    message(STATUS
        "TEST_MOM_DATA_DIR is not set: building test_mom_pressureforce_fv without "
        "registering it with ctest. Pass -DTEST_MOM_DATA_DIR=/path/to/captured/fixtures "
        "to run it.")
endif()

# --- mom_pressureforce test --------------------------------------------------
add_executable(test_mom_pressureforce
    test_mom_main.cpp
    common/captured_io.cpp
    common/amrex_assertions.cpp
    mom_pressureforce/test_mom_pressureforce.cpp
)

# Every source in this target includes AMReX headers. With the CUDA backend
# those headers use __host__/__device__ qualifiers and CUDA kernel-launch
# syntax, so nvcc must compile them. CMake won't infer this from .cpp, so we
# set the language explicitly.
if(AMReX_GPU_BACKEND STREQUAL "CUDA")
    set_source_files_properties(
        test_mom_main.cpp
        common/captured_io.cpp
        common/amrex_assertions.cpp
        mom_pressureforce/test_mom_pressureforce.cpp
        PROPERTIES LANGUAGE CUDA)
endif()

target_include_directories(test_mom_pressureforce
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/common
)
target_link_libraries(test_mom_pressureforce
    PRIVATE
        mom_kernels
        GTest::gtest
)

if(TEST_MOM_DATA_DIR)
    gtest_discover_tests(test_mom_pressureforce
        EXTRA_ARGS --data-dir=${TEST_MOM_DATA_DIR}
        PROPERTIES LABELS "test_mom"
        # Discover at test-run time rather than build time. With the CUDA backend
        # the binary calls amrex::Initialize() which aborts on hosts without a GPU
        # (e.g. Derecho login nodes), so running it at POST_BUILD would break the
        # build.
        DISCOVERY_MODE PRE_TEST
    )
else()
    message(STATUS
        "TEST_MOM_DATA_DIR is not set: building test_mom_pressureforce without "
        "registering it with ctest. Pass -DTEST_MOM_DATA_DIR=/path/to/captured/fixtures "
        "to run it.")
endif()

# --- mom_set_viscosity test --------------------------------------------------
add_executable(test_mom_set_viscosity
    test_mom_main.cpp
    common/captured_io.cpp
    common/amrex_assertions.cpp
    mom_set_viscosity/test_mom_set_viscosity.cpp
)

# Every source in this target includes AMReX headers. With the CUDA backend
# those headers use __host__/__device__ qualifiers and CUDA kernel-launch
# syntax, so nvcc must compile them. CMake won't infer this from .cpp, so we
# set the language explicitly.
if(AMReX_GPU_BACKEND STREQUAL "CUDA")
    set_source_files_properties(
        test_mom_main.cpp
        common/captured_io.cpp
        common/amrex_assertions.cpp
        mom_set_viscosity/test_mom_set_viscosity.cpp
        PROPERTIES LANGUAGE CUDA)
endif()

target_include_directories(test_mom_set_viscosity
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/common
)
target_link_libraries(test_mom_set_viscosity
    PRIVATE
        mom_kernels
        GTest::gtest
)

if(TEST_MOM_DATA_DIR)
    gtest_discover_tests(test_mom_set_viscosity
        EXTRA_ARGS --data-dir=${TEST_MOM_DATA_DIR}
        PROPERTIES LABELS "test_mom"
        # Discover at test-run time rather than build time. With the CUDA backend
        # the binary calls amrex::Initialize() which aborts on hosts without a GPU
        # (e.g. Derecho login nodes), so running it at POST_BUILD would break the
        # build.
        DISCOVERY_MODE PRE_TEST
    )
else()
    message(STATUS
        "TEST_MOM_DATA_DIR is not set: building test_mom_set_viscosity without "
        "registering it with ctest. Pass -DTEST_MOM_DATA_DIR=/path/to/captured/fixtures "
        "to run it.")
endif()
