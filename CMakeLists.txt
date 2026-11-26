cmake_minimum_required(VERSION 3.20)
project(dopamine LANGUAGES Fortran)

#------------------------------------------------------------------------------
# Testing (CTest) -- `ctest` after building runs the verify_* unit drivers
# plus the tgv_small MPI-rank-count parity regression (see tests/regression/),
# the same harness later reused for CPU-vs-GPU and 1-GPU-vs-N-GPU parity.
#------------------------------------------------------------------------------
enable_testing()

set(CMAKE_INSTALL_RPATH_USE_LINK_PATH ON)

#------------------------------------------------------------------------------
# GPU (OpenACC via nvfortran) — optional, off by default; CPU build is untouched
#------------------------------------------------------------------------------
option(ENABLE_GPU "Build with OpenACC GPU offload (requires nvfortran)" OFF)
if(ENABLE_GPU AND NOT CMAKE_Fortran_COMPILER_ID MATCHES "NVHPC")
    message(FATAL_ERROR "ENABLE_GPU requires nvfortran: configure with -DCMAKE_Fortran_COMPILER=nvfortran")
endif()
# cc86 = compute capability 8.6 (RTX A6000/3090/A40 etc.); override with
# -DCMAKE_CUDA_ARCHITECTURES=<cc> for other GPUs. Feeds both this project's
# own -gpu=cc<N> nvfortran flag below and 2decomp&fft's gpu-target sub-build.
# Optional CUDA toolkit pin for nvfortran (-gpu=cudaX.Y). Needed when the
# installed NVIDIA driver is older than the toolkit NVHPC bundles by default
# (e.g. driver 535 supports CUDA <=12.2 only; the 12.9 default segfaults in
# cuModuleLoad at startup). Empty = use nvfortran's default toolkit.
set(GPU_CUDA_VERSION "" CACHE STRING "CUDA toolkit version for nvfortran -gpu=cudaX.Y, e.g. 12.2 (empty = compiler default)")
option(DECOMP2D_GPU "With ENABLE_GPU, build 2decomp&fft in its GPU (CUDA-aware transpose) mode" ON)
if(ENABLE_GPU AND NOT CMAKE_CUDA_ARCHITECTURES)
    set(CMAKE_CUDA_ARCHITECTURES "86" CACHE STRING "CUDA compute capabilities (no dots; a list such as 80;90 is allowed)")
endif()
if(ENABLE_GPU)
    if(NOT CMAKE_CUDA_ARCHITECTURES MATCHES "^[0-9]+(;[0-9]+)*$")
        message(FATAL_ERROR "CMAKE_CUDA_ARCHITECTURES='${CMAKE_CUDA_ARCHITECTURES}': give compute capabilities without dots, e.g. 80 or 80;90")
    endif()
    message(STATUS "GPU compute capability: ${CMAKE_CUDA_ARCHITECTURES} (override with -DCMAKE_CUDA_ARCHITECTURES=<cc>)")
    set(_gpu_cc "${CMAKE_CUDA_ARCHITECTURES}")
    list(TRANSFORM _gpu_cc PREPEND cc)
    list(JOIN _gpu_cc "," _gpu_cc)
endif()

#------------------------------------------------------------------------------
# MPI
#------------------------------------------------------------------------------
find_package(MPI REQUIRED COMPONENTS Fortran)

#------------------------------------------------------------------------------
# BLAS / LAPACK
#------------------------------------------------------------------------------
find_package(LAPACK REQUIRED)
find_package(BLAS   REQUIRED)

#------------------------------------------------------------------------------
# FFTW3 (local single-rank transforms/DCT only -- MPI-parallel transforms go
# through 2decomp&fft's pencil transposes instead, see src/projection.f90)
#------------------------------------------------------------------------------
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
find_package(FFTW REQUIRED COMPONENTS DOUBLE)

#------------------------------------------------------------------------------
# 2decomp&fft (2D pencil decomposition), vendored as a configure-time
# sub-build rather than FetchContent+add_subdirectory: 2decomp&fft's own
# CMakeLists.txt hardcodes ${CMAKE_SOURCE_DIR} (not
# ${CMAKE_CURRENT_SOURCE_DIR}/${PROJECT_SOURCE_DIR}) for its own module path
# and config-file templates, which resolves to *our* source tree rather than
# theirs when embedded via add_subdirectory -- breaks its include(D2D_MPI)
# and configure_file(.../decomp2d-config.cmake.in) calls. Building it as an
# independent CMake invocation (its own CMAKE_SOURCE_DIR) sidesteps that;
# this mirrors the same synchronous configure+build pattern 2decomp&fft's
# own cmake/fft/fft.cmake uses to fetch+build its FindFFTW.cmake dependency.
#------------------------------------------------------------------------------
set(DECOMP2D_TAG        "v2.1.0")
set(DECOMP2D_SRC_DIR    "${CMAKE_BINARY_DIR}/_deps/2decomp_fft-src")
set(DECOMP2D_BIN_DIR    "${CMAKE_BINARY_DIR}/_deps/2decomp_fft-build")
set(DECOMP2D_INSTALL_DIR "${CMAKE_BINARY_DIR}/_deps/2decomp_fft-install")

set(DECOMP2D_SRC "" CACHE PATH "Existing 2decomp&fft source tree to use instead of cloning it (for hosts without internet access)")

if(NOT EXISTS "${DECOMP2D_SRC_DIR}/CMakeLists.txt")
    file(REMOVE_RECURSE "${DECOMP2D_SRC_DIR}")
    if(DECOMP2D_SRC)
        file(COPY "${DECOMP2D_SRC}/" DESTINATION "${DECOMP2D_SRC_DIR}")
    else()
        execute_process(
            COMMAND git clone --branch ${DECOMP2D_TAG} --depth 1
                    https://github.com/2decomp-fft/2decomp-fft.git "${DECOMP2D_SRC_DIR}"
            RESULT_VARIABLE _d2d_clone_result
        )
        if(_d2d_clone_result)
            file(REMOVE_RECURSE "${DECOMP2D_SRC_DIR}")
            message(FATAL_ERROR "Failed to clone 2decomp&fft ${DECOMP2D_TAG}. On a host without internet access, clone it elsewhere "
                                "and configure with -DDECOMP2D_SRC=<path to the clone>.")
        endif()
    endif()
    if(NOT EXISTS "${DECOMP2D_SRC_DIR}/CMakeLists.txt")
        message(FATAL_ERROR "DECOMP2D_SRC=${DECOMP2D_SRC} is not a 2decomp&fft source tree")
    endif()
endif()

# 2decomp&fft's fft.cmake git-clones a FindFFTW.cmake from GitHub at configure time, but our own
# cmake/FindFFTW.cmake precedes it on CMAKE_MODULE_PATH and is the one used; drop the download so the
# sub-build needs no network access.
file(READ "${DECOMP2D_SRC_DIR}/cmake/fft/fft.cmake" _d2d_fft_cmake)
string(FIND "${_d2d_fft_cmake}" "configure_file(\${CMAKE_SOURCE_DIR}/cmake/fft/downloadFindFFTW" _d2d_dl_begin)
set(_d2d_dl_end_marker "set(CMAKE_MODULE_PATH \${CMAKE_MODULE_PATH} \"\${findFFTW_DIR}\")")
string(FIND "${_d2d_fft_cmake}" "${_d2d_dl_end_marker}" _d2d_dl_end)
if(NOT _d2d_dl_begin EQUAL -1 AND NOT _d2d_dl_end EQUAL -1)
    string(LENGTH "${_d2d_dl_end_marker}" _d2d_dl_end_len)
    math(EXPR _d2d_dl_end "${_d2d_dl_end} + ${_d2d_dl_end_len}")
    string(SUBSTRING "${_d2d_fft_cmake}" 0 ${_d2d_dl_begin} _d2d_fft_head)
    string(SUBSTRING "${_d2d_fft_cmake}" ${_d2d_dl_end} -1 _d2d_fft_tail)
    file(WRITE "${DECOMP2D_SRC_DIR}/cmake/fft/fft.cmake" "${_d2d_fft_head}${_d2d_fft_tail}")
endif()

# A sub-build from a different compiler/MPI/GPU/build-type configuration must not be reused.
set(_d2d_stamp_file "${CMAKE_BINARY_DIR}/_deps/2decomp_fft.stamp")
set(_d2d_stamp "${DECOMP2D_TAG}|${CMAKE_Fortran_COMPILER}|${CMAKE_Fortran_COMPILER_VERSION}|${MPI_Fortran_COMPILER}|${CMAKE_BUILD_TYPE}|${ENABLE_GPU}|${DECOMP2D_GPU}|${GPU_CUDA_VERSION}|${CMAKE_CUDA_ARCHITECTURES}|${FFTW_LIBRARIES}")
if(EXISTS "${_d2d_stamp_file}")
    file(READ "${_d2d_stamp_file}" _d2d_stamp_old)
    if(NOT _d2d_stamp_old STREQUAL _d2d_stamp)
        message(STATUS "2decomp&fft configuration changed: rebuilding it")
        file(REMOVE_RECURSE "${DECOMP2D_BIN_DIR}" "${DECOMP2D_INSTALL_DIR}")
    endif()
endif()

if(NOT EXISTS "${DECOMP2D_INSTALL_DIR}/lib/decomp2d/decomp2d-config.cmake")
    # ENABLE_GPU: build 2decomp&fft's own gpu target (BUILD_TARGET=gpu,
    # ENABLE_CUDA=ON) instead of mpi -- its transpose_x_to_y/y_to_z/etc.
    # (the same calls src/projection.f90 and, from here on, src/poisson_gpu.f90
    # use) compile to CUDA-aware-MPI device-to-device transposes under
    # `#if defined(_GPU)` (see its src/transpose_*.f90), instead of the host
    # staging path -- this is what makes a >nprocs=1 GPU build possible at
    # all without hand-writing our own GPU-aware pencil transpose code.
    set(_d2d_target_args -DBUILD_TARGET=mpi -DFFT_Choice=fftw)
    set(_d2d_fc "${CMAKE_Fortran_COMPILER}")
    if(ENABLE_GPU AND DECOMP2D_GPU)
        set(_d2d_target_args -DBUILD_TARGET=gpu -DENABLE_CUDA=ON -DFFT_Choice=fftw
                              "-DCMAKE_CUDA_ARCHITECTURES=${CMAKE_CUDA_ARCHITECTURES}")
        # 2decomp&fft replaces CMAKE_Fortran_FLAGS with its own D2D_FFLAGS, so extra
        # -gpu options can't be passed as flags; inject them via a compiler wrapper.
        # rdc must match this project's own -gpu=...,rdc: a non-rdc lib linked into an
        # rdc app crashes at startup, and the lib's CUDA version must not exceed ours.
        set(_d2d_gpu_opts "rdc")
        if(GPU_CUDA_VERSION)
            set(_d2d_gpu_opts "cuda${GPU_CUDA_VERSION},rdc")
        endif()
        set(_d2d_fc_wrapper "${CMAKE_BINARY_DIR}/nvfortran_d2d.sh")
        file(WRITE "${_d2d_fc_wrapper}" "#!/bin/sh\nexec ${CMAKE_Fortran_COMPILER} \"$@\" -gpu=${_d2d_gpu_opts}\n")
        file(CHMOD "${_d2d_fc_wrapper}" PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE GROUP_READ GROUP_EXECUTE WORLD_READ WORLD_EXECUTE)
        set(_d2d_fc "${_d2d_fc_wrapper}")
    endif()
    # User search paths and toolchain are not inherited by the independent sub-build
    set(_d2d_fwd_args "")
    foreach(_v FFTW_ROOT CMAKE_PREFIX_PATH CMAKE_TOOLCHAIN_FILE)
        if(${_v})
            list(APPEND _d2d_fwd_args "-D${_v}=${${_v}}")
        endif()
    endforeach()
    include(ProcessorCount)
    ProcessorCount(_d2d_jobs)
    if(DEFINED ENV{CMAKE_BUILD_PARALLEL_LEVEL})
        set(_d2d_jobs $ENV{CMAKE_BUILD_PARALLEL_LEVEL})
    elseif(_d2d_jobs EQUAL 0 OR _d2d_jobs GREATER 8)
        set(_d2d_jobs 8)
    endif()
    execute_process(
        COMMAND ${CMAKE_COMMAND}
                -S "${DECOMP2D_SRC_DIR}" -B "${DECOMP2D_BIN_DIR}"
                -DCMAKE_INSTALL_PREFIX=${DECOMP2D_INSTALL_DIR}
                -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE}
                -DCMAKE_Fortran_COMPILER=${_d2d_fc}
                -DMPI_Fortran_COMPILER=${MPI_Fortran_COMPILER}
                ${_d2d_target_args} -DBUILD_TESTING=OFF
                -DCMAKE_MODULE_PATH=${CMAKE_CURRENT_SOURCE_DIR}/cmake
                -DCMAKE_INSTALL_LIBDIR=lib
                ${_d2d_fwd_args}
        RESULT_VARIABLE _d2d_cfg_result
    )
    if(_d2d_cfg_result)
        message(FATAL_ERROR "2decomp&fft configure failed")
    endif()
    execute_process(
        COMMAND ${CMAKE_COMMAND} --build "${DECOMP2D_BIN_DIR}" --target install -j ${_d2d_jobs}
        RESULT_VARIABLE _d2d_build_result
    )
    if(_d2d_build_result)
        message(FATAL_ERROR "2decomp&fft build/install failed")
    endif()
endif()
file(WRITE "${_d2d_stamp_file}" "${_d2d_stamp}")

find_package(decomp2d REQUIRED CONFIG
    PATHS "${DECOMP2D_INSTALL_DIR}/lib/decomp2d"
    NO_DEFAULT_PATH
)

#------------------------------------------------------------------------------
# Compiler flags
#------------------------------------------------------------------------------
option(ENABLE_NATIVE_ARCH "Tune for the build machine's CPU (-march=native / -xHost); turn OFF when the login and compute nodes differ" ON)
set(_native_flag "")
if(ENABLE_NATIVE_ARCH)
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "ppc64")
        set(_native_flag "-mcpu=native")
    else()
        set(_native_flag "-march=native")
    endif()
endif()
if(CMAKE_Fortran_COMPILER_ID MATCHES "GNU")
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -cpp -O3 ${_native_flag} -funroll-loops -std=gnu -fconvert=big-endian")
    # the mpif.h calls pass mixed types to the same argument; the flag exists from GCC 10 on
    if(CMAKE_Fortran_COMPILER_VERSION VERSION_GREATER_EQUAL 10)
        set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -fallow-argument-mismatch")
    endif()
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
    set(_intel_native "")
    if(ENABLE_NATIVE_ARCH)
        set(_intel_native "-xHost")
    endif()
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -fpp -O3 ${_intel_native} -ipo -convert big_endian")
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "NVHPC")
    set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -cpp -O3 -Mbyteswapio")
    if(ENABLE_GPU)
        # GPU_POISSON: single-GPU cuFFT periodic Poisson solve (nprocs==1 only), see
        # docs/Installation.md#building-single-gpu-openacc--cufft--cusparse
        # rdc (relocatable device code): required so nvlink can resolve cross-procedure
        # !$acc routine seq calls (e.g. wallmodel/ibm device-callable helpers)
        set(_gpu_cuda_flag "")
        # 2decomp&fft's GPU lib is CUDA Fortran (-cuda); the app must link with the same language mode
        set(_gpu_cuda_lang_flag "")
        if(DECOMP2D_GPU)
            set(_gpu_cuda_lang_flag "-cuda ")
        endif()
        if(GPU_CUDA_VERSION)
            set(_gpu_cuda_flag "cuda${GPU_CUDA_VERSION},")
        endif()
        set(CMAKE_Fortran_FLAGS "${CMAKE_Fortran_FLAGS} -acc ${_gpu_cuda_lang_flag}-gpu=${_gpu_cuda_flag}${_gpu_cc},rdc -Minfo=accel -DGPU_POISSON -cudalib=cufft,cusparse")
    endif()
endif()

if(NOT CMAKE_Fortran_COMPILER_ID MATCHES "GNU|Intel|NVHPC")
    option(ALLOW_UNSUPPORTED_COMPILER "Build with an untested Fortran compiler; CMAKE_Fortran_FLAGS must then provide preprocessing and big-endian unformatted I/O" OFF)
    if(NOT ALLOW_UNSUPPORTED_COMPILER)
        message(FATAL_ERROR "Fortran compiler '${CMAKE_Fortran_COMPILER_ID}' is not supported: the sources need the C preprocessor and "
                            "big-endian unformatted I/O (gfortran -cpp -fconvert=big-endian). Use GNU, Intel or NVHPC, or pass "
                            "-DALLOW_UNSUPPORTED_COMPILER=ON with the equivalent flags in CMAKE_Fortran_FLAGS.")
    endif()
endif()

#------------------------------------------------------------------------------
# Source files  (order must respect Fortran module USE dependencies)
#------------------------------------------------------------------------------
set(SRCS
    src/mpi.f90
    src/profiler.f90
    src/global.f90
    src/decomp.f90
    src/halo_pad.f90
    src/waves.f90
    src/uav_actuator.f90
    src/interpolation.f90
    src/sem.f90
    src/hit.f90
    src/particles.f90
    src/boundary_conditions.f90
    src/sgs_model.f90
    src/adv_hybrid.f90
    src/equations.f90
    src/morpho_bed.f90
    src/ibm.f90
    src/scalar_transport.f90
    src/thermal_transport.f90
    src/vof_plic.f90
    src/vof_normals.f90
    src/vof_advect.f90
    src/genGridandIC.f90
    src/input_output.f90
    src/debug_trace.f90
)

if(ENABLE_GPU)
    # gpu_device.f90 before initialization.f90: initialization.f90's
    # `Use gpu_device` sits inside an #ifdef GPU_POISSON block (like
    # projection.f90's `Use poisson_gpu` below), so it must precede
    # initialization.f90 in SRCS for the (preprocessor-blind) module scanner
    # to order the build correctly; see the matching OBJECT_DEPENDS below.
    list(APPEND SRCS src/gpu_device.f90)
endif()

list(APPEND SRCS
    src/initialization.f90
    src/wallmodel.f90
    src/ibm_stress.f90
    src/finalization.f90
)

if(ENABLE_GPU)
    list(APPEND SRCS src/poisson_gpu.f90)
endif()

list(APPEND SRCS
    src/projection.f90
    src/mom_recon.f90
    src/vof_mg.f90
    src/vof_pressure.f90
    src/morpho_geometry.f90
    src/morpho_exner.f90
    src/vof_state.f90
    src/vof_curv.f90
    src/monitor.f90
    src/vof_ibm.f90
    src/vof_twofluid.f90
    src/time_integration.f90
    src/reynolds_stress_budget.f90
    src/time_stats.f90
    src/restart_output.f90
    src/probe_output.f90
    src/main.f90
)

add_executable(dopamine ${SRCS})

# Fortran module output directory: dopamine and the verify_* targets below
# compile their own copies of src/mpi.f90, src/global.f90 and src/sem.f90, so
# without a per-target Fortran_MODULE_DIRECTORY they'd all write .mod files
# into the same shared build directory -- a parallel-build (-j) race ("Error
# copying Fortran module ...") since two targets' compiles of the same source
# can interleave writes to the same .mod path.
set_target_properties(dopamine PROPERTIES Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mod/dopamine")

if(ENABLE_GPU)
    # projection.f90's `Use poisson_gpu` sits inside an #ifdef GPU_POISSON block;
    # CMake's Fortran dependency scanner doesn't run the preprocessor, so it never
    # sees this and won't order poisson_gpu.f90 before projection.f90 -- a -j race
    # ("Unable to open MODULE file poisson_gpu.mod") when they land in the same
    # parallel batch. State the dependency explicitly.
    set_source_files_properties(src/projection.f90 PROPERTIES
        OBJECT_DEPENDS "${CMAKE_CURRENT_BINARY_DIR}/CMakeFiles/dopamine.dir/src/poisson_gpu.f90.o")
    set_source_files_properties(src/initialization.f90 PROPERTIES
        OBJECT_DEPENDS "${CMAKE_CURRENT_BINARY_DIR}/CMakeFiles/dopamine.dir/src/gpu_device.f90.o")
endif()

target_include_directories(dopamine PRIVATE
    ${FFTW_INCLUDE_DIRS}
)

# BEFORE: our own src/mpi.f90 module is named 'mpi', same as OpenMPI's real
# Fortran module -- gfortran searches -I paths in command-line order, so this
# must precede MPI::MPI_Fortran's include dir or 'Use mpi' resolves to the
# system module instead of ours (and none of our declared symbols exist there).
target_include_directories(dopamine BEFORE PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/mod/dopamine"
)

target_link_libraries(dopamine
    MPI::MPI_Fortran
    ${FFTW_LIBRARIES}          # fftw3 (local single-rank transforms/DCT only)
    LAPACK::LAPACK
    BLAS::BLAS
    decomp2d
)

#------------------------------------------------------------------------------
# Standalone verification driver for the divergence-free SEM construction
# (src/sem.f90's raw_eddy_curl_sum, sem_divergence_free=1); not part of the dopamine
# executable, see docs/Numerics.md#111-inlet--constant-or-synthetic-eddy-method
#------------------------------------------------------------------------------
add_executable(verify_sem_divergence_free
    src/mpi.f90
    src/global.f90
    src/sem.f90
    tests/verify_sem_divergence_free.f90
)

set_target_properties(verify_sem_divergence_free PROPERTIES Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mod/verify_sem_divergence_free")

target_include_directories(verify_sem_divergence_free PRIVATE
    ${FFTW_INCLUDE_DIRS}
)

target_include_directories(verify_sem_divergence_free BEFORE PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/mod/verify_sem_divergence_free"
)

target_link_libraries(verify_sem_divergence_free
    MPI::MPI_Fortran
    ${FFTW_LIBRARIES}
    LAPACK::LAPACK
    BLAS::BLAS
)

#------------------------------------------------------------------------------
# Standalone check of the wave generators (src/waves.f90): dispersion, stream-function surface conditions, JONSWAP Hs
#------------------------------------------------------------------------------
add_executable(verify_waves
    src/mpi.f90
    src/global.f90
    src/waves.f90
    tests/verify_waves.f90
)
set_target_properties(verify_waves PROPERTIES Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mod/verify_waves")
target_include_directories(verify_waves PRIVATE ${FFTW_INCLUDE_DIRS})
target_include_directories(verify_waves BEFORE PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/mod/verify_waves")
target_link_libraries(verify_waves MPI::MPI_Fortran ${FFTW_LIBRARIES} LAPACK::LAPACK BLAS::BLAS)
add_test(NAME waves_generators COMMAND $<TARGET_FILE:verify_waves>)

#------------------------------------------------------------------------------
# Standalone verification driver for the wind-tunnel TI inflow profile parser
# (src/sem.f90's read_mean_profile_TI); not part of the dopamine executable, see
# docs/Numerics.md#111-inlet--constant-or-synthetic-eddy-method
#------------------------------------------------------------------------------
add_executable(verify_ti_profile
    src/mpi.f90
    src/global.f90
    src/sem.f90
    tests/verify_ti_profile.f90
)

set_target_properties(verify_ti_profile PROPERTIES Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mod/verify_ti_profile")

target_include_directories(verify_ti_profile PRIVATE
    ${FFTW_INCLUDE_DIRS}
)

target_include_directories(verify_ti_profile BEFORE PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/mod/verify_ti_profile"
)

target_link_libraries(verify_ti_profile
    MPI::MPI_Fortran
    ${FFTW_LIBRARIES}
    LAPACK::LAPACK
    BLAS::BLAS
)

#------------------------------------------------------------------------------
# dopamine-ESEM: standalone ESEM inflow precursor generator (precomputes an
# x-normal donor slice time series in probe_output.f90's format, consumed by
# a separate inflow_type=2 run -- see src/dopamine_esem_main.f90). Needs the
# real domain decomposition (decomp.f90/2decomp&fft) for MPI-parallel z-slab
# generation, and genGridAndIC/input_output for the same grid + namelist
# reading a live solver run uses; does not need equations/sgs/ibm/poisson.
#------------------------------------------------------------------------------
add_executable(dopamine-ESEM
    src/mpi.f90
    src/profiler.f90
    src/global.f90
    src/decomp.f90
    src/halo_pad.f90
    src/morpho_bed.f90
    src/sem.f90
    src/particles.f90
    src/hit.f90
    src/genGridandIC.f90
    src/reynolds_stress_budget.f90
    src/time_stats.f90
    src/input_output.f90
    src/dopamine_esem_main.f90
)

set_target_properties(dopamine-ESEM PROPERTIES Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mod/dopamine-ESEM")

target_include_directories(dopamine-ESEM PRIVATE
    ${FFTW_INCLUDE_DIRS}
)

target_include_directories(dopamine-ESEM BEFORE PRIVATE
    "${CMAKE_CURRENT_BINARY_DIR}/mod/dopamine-ESEM"
)

target_link_libraries(dopamine-ESEM
    MPI::MPI_Fortran
    ${FFTW_LIBRARIES}
    LAPACK::LAPACK
    BLAS::BLAS
    decomp2d
)

#------------------------------------------------------------------------------
# Standalone verification drivers for the VOF/PLIC geometry and advection kernels
# (src/vof_plic.f90, vof_normals.f90, vof_advect.f90); serial, no solver dependencies
#------------------------------------------------------------------------------
set(VOF_SRCS src/vof_plic.f90 src/vof_normals.f90 src/vof_advect.f90)
add_executable(test_plic_geometry src/vof_plic.f90 tests/vof/test_plic_geometry.f90)
set_target_properties(test_plic_geometry PROPERTIES Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mod/test_plic_geometry")
add_executable(test_vof_advect ${VOF_SRCS} tests/vof/test_vof_advect.f90)
set_target_properties(test_vof_advect PROPERTIES Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/mod/test_vof_advect")

#------------------------------------------------------------------------------
# Tests
#------------------------------------------------------------------------------
add_test(NAME verify_sem_divergence_free
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 $<TARGET_FILE:verify_sem_divergence_free>)
add_test(NAME verify_ti_profile
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 $<TARGET_FILE:verify_ti_profile>)
add_test(NAME vof_plic_geometry COMMAND $<TARGET_FILE:test_plic_geometry>)
add_test(NAME vof_advect_prescribed COMMAND $<TARGET_FILE:test_vof_advect>)

# Parity regressions (tests/regression/<case>): deterministic small cases whose output_monitor
# diagnostics (src/monitor.f90:61) must agree within tolerance across rank counts and, in
# ENABLE_GPU builds, between CPU and GPU. See tests/regression/compare_monitor.py.
#   tgv_small      fully periodic Taylor-Green vortex (analytic IC)
#   chan_small     periodic-x/z channel, no-slip y walls, DNS (wall-normal tridiagonal Poisson path)
#   chan_les_small same with Vreman LES + equilibrium wall model on a stretched y grid
#   duct_small     4-wall duct (z walls, alpha_grid_z stretched z), DNS+Vreman+EQWM (eigenmode Poisson path)
#   zwall_small    spanwise (z) walls alone, y periodic, stretched z, Vreman+EQWM (y-FFT + z-tridiagonal Poisson path)
#   sem_small      inflow/outflow x (DCT-IV Poisson path), uniform inflow
#   sed_small      chan_les_small + passive settling scalar (&SEDIMENT)
#   bouss_small    chan_les_small + Boussinesq temperature (&BOUSSINESQ)
#   uav_small      chan_les_small + static UAV actuator disk on the np=2 rank seam (radial loading + swirl)
#   uavpath_small  same, disk following a path across the seam with the tilt filter
#   ibm_small      LES channel + ghost-cell IBM sphere (synthetic SDF_in, 34x17x34) straddling the rank seam
#   ibm_wm_small   ibm_small with the IBM wall model on (ibm_wall_model_flag=1)
#   morph_bed_small ibm_stair_small with the bed built in the solver from a &MORPHO Gaussian bump (no SDF file)
#   morph_sed_small morph_bed_small + suspended sediment exchanging with the bed (settling, Garcia-Parker pickup)
#   morph_exner_small morph_sed_small with the bed evolving (bed load, avalanche, cells changing phase)
#   morph_exner_p2_small morph_exner_small with ibm_pressure = 2 and MORFAC 20
#   morph_tausample_small morph_exner_p2_small with the bed stress sampled one cell above the true bed (morph_tau_sample = 1)
#   morph_body_small morph_exner_p2_small + a fixed cylinder in the domain (bed under it frozen; check_exner.py body)
#   rsb_small      chan_les_small + Reynolds-stress-budget statistics (stats/rsb_*.bin compared too)
#   tavg_small     bouss_small + on-the-fly time-averaged statistics incl. T (fields/tavg.20 compared too)
#   chunk_small    bouss_small + chunked_snapshot box across the rank seams (fields/*Block.20 compared too)
# The tests also compare the final snapshot field-by-field, ghost layers excluded (compare_monitor.py --fields),
# and restart == uninterrupted (restart_check.py), not just the monitor columns. nsave=nsteps in every case.
# Every build: np=1 vs np=TEST_PARITY_NPROCS of this same executable. GPU build additionally
# compares against a CPU build if CPU_REFERENCE_EXE (+ CPU_REFERENCE_MPIRUN) point at one.
set(TEST_PARITY_NPROCS "2" CACHE STRING
    "Second rank count for the MPI parity regressions (compared against np=1)")
set(CPU_REFERENCE_EXE "" CACHE FILEPATH "CPU-build dopamine executable to compare GPU runs against (optional)")
set(CPU_REFERENCE_MPIRUN "" CACHE FILEPATH "mpirun matching CPU_REFERENCE_EXE (default: this build's mpiexec)")
set(TEST_LD_LIBRARY_PATH "" CACHE STRING "LD_LIBRARY_PATH prepended for parity tests (e.g. a matching user-space libcuda)")
find_package(Python3 COMPONENTS Interpreter)
# The regression scripts launch up to 4 ranks and some pass --oversubscribe: Open MPI needs it on nodes with fewer slots,
# MPICH/Intel MPI/Cray reject it. This wrapper adds the flag exactly where the launcher supports it.
set(TEST_MPIRUN "" CACHE FILEPATH "MPI launcher used by the regression scripts (default: generated wrapper around mpiexec)")
if(NOT TEST_MPIRUN)
    set(TEST_MPIRUN "${CMAKE_BINARY_DIR}/mpirun_wrapper.sh")
    # Several GPU ranks sharing one device are time-sliced without CUDA MPS, which makes every host-device synchronisation
    # 10-20x slower (a 4-rank case takes 10x longer than with MPS): start the user-level MPS daemon where it exists.
    set(_mps_start "")
    if(ENABLE_GPU)
        set(_mps_start "if command -v nvidia-cuda-mps-control >/dev/null 2>&1 && ! pgrep -u \"$(id -u)\" -x nvidia-cuda-mps >/dev/null 2>&1; then nvidia-cuda-mps-control -d >/dev/null 2>&1; fi\n")
    endif()
    file(WRITE "${TEST_MPIRUN}" "#!/bin/sh
${_mps_start}real='${MPIEXEC_EXECUTABLE}'
os=
if \"$real\" --help 2>&1 | grep -q oversubscribe; then os=--oversubscribe; fi
n=$#
while [ $n -gt 0 ]; do a=$1; shift; n=$((n-1)); [ \"$a\" = --oversubscribe ] || set -- \"$@\" \"$a\"; done
exec \"$real\" $os \"$@\"
")
    file(CHMOD "${TEST_MPIRUN}" PERMISSIONS OWNER_READ OWNER_WRITE OWNER_EXECUTE GROUP_READ GROUP_EXECUTE WORLD_READ WORLD_EXECUTE)
endif()
if(Python3_Interpreter_FOUND)
    foreach(case tgv_small chan_small chan_les_small chan_les_amd_small bouss_amd_small ibm_amd_small duct_small zwall_small sem_small sem_inflow_small sed_small bouss_small uav_small uavpath_small ibm_small ibm_wm_small ibm_stair_small ibm_stair_pressure_small morph_bed_small morph_sed_small morph_exner_small morph_exner_p2_small morph_body_small morph_tausample_small adv_hybrid_small adv_hybrid3_small ibm_pressure1_small rsb_small tavg_small chunk_small hit_small)
        set(_case_dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/${case})
        set(_cmp ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/compare_monitor.py
                 --case-dir ${_case_dir} --mpirun ${TEST_MPIRUN} --fields --field-tol 1e-8)
        set(_kind cpu)
        if(ENABLE_GPU)
            set(_kind gpu)
        endif()
        set(_ftol 1e-8)
        set(_rtol 1e-12)
        set(_extra "")
        if(case STREQUAL "rsb_small")
            set(_extra --files stats/rsb_*.bin)
        endif()
        if(case STREQUAL "tavg_small")
            set(_extra --files fields/*_tavg.*)
        endif()
        if(case STREQUAL "chunk_small")
            set(_extra --files fields/*Block.*)
        endif()
        if(case MATCHES "^morph_")
            set(_extra --files fields/*.bed)
        endif()
        add_test(NAME ${case}_${_kind}_np1_vs_np${TEST_PARITY_NPROCS}
            COMMAND ${_cmp} --exe-a $<TARGET_FILE:dopamine> --exe-b $<TARGET_FILE:dopamine>
                    --np-a 1 --np-b ${TEST_PARITY_NPROCS} --field-tol ${_ftol} ${_extra}
                    --label-a ${_kind}-np1 --label-b ${_kind}-np${TEST_PARITY_NPROCS})
        if(TEST_LD_LIBRARY_PATH)
            set_tests_properties(${case}_${_kind}_np1_vs_np${TEST_PARITY_NPROCS} PROPERTIES
                ENVIRONMENT "LD_LIBRARY_PATH=${TEST_LD_LIBRARY_PATH}:$ENV{LD_LIBRARY_PATH}")
        endif()
        # Explicit 4-rank pencil layouts, so the x and z halos interact (2x2: corner planes) and x is split without z (4x1);
        # duct needs p_col=1.
        set(_layouts "2,2" "4,1")
        if(case STREQUAL "duct_small")
            set(_layouts "4,1")
        endif()
        foreach(_lay ${_layouts})
            string(REPLACE "," "x" _laytag ${_lay})
            if(TRUE)
                add_test(NAME ${case}_${_kind}_np1_vs_np4_${_laytag}
                    COMMAND ${_cmp} --exe-a $<TARGET_FILE:dopamine> --exe-b $<TARGET_FILE:dopamine>
                            --np-a 1 --np-b 4 --p-grid ${_lay} --p-grid-b-only --field-tol ${_ftol} ${_extra}
                            --label-a ${_kind}-np1 --label-b ${_kind}-${_laytag})
                if(TEST_LD_LIBRARY_PATH)
                    set_tests_properties(${case}_${_kind}_np1_vs_np4_${_laytag} PROPERTIES
                        ENVIRONMENT "LD_LIBRARY_PATH=${TEST_LD_LIBRARY_PATH}:$ENV{LD_LIBRARY_PATH}")
                endif()
            endif()
            # the SEM eddy population comes from the compiler's random_number: CPU and GPU realisations differ statistically
            if(ENABLE_GPU AND CPU_REFERENCE_EXE AND NOT case STREQUAL "sem_inflow_small")
                set(_ref_mpirun_l ${TEST_MPIRUN})
                if(CPU_REFERENCE_MPIRUN)
                    set(_ref_mpirun_l ${CPU_REFERENCE_MPIRUN})
                endif()
                add_test(NAME ${case}_cpu_vs_gpu_np4_${_laytag}
                    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/compare_monitor.py
                            --case-dir ${_case_dir} --fields --field-tol 1e-8 ${_extra} --p-grid ${_lay}
                            --mpirun ${_ref_mpirun_l} --exe-a ${CPU_REFERENCE_EXE} --np-a 4
                            --mpirun-b ${TEST_MPIRUN} --exe-b $<TARGET_FILE:dopamine> --np-b 4
                            --label-a cpu-${_laytag} --label-b gpu-${_laytag})
                if(TEST_LD_LIBRARY_PATH)
                    set_tests_properties(${case}_cpu_vs_gpu_np4_${_laytag} PROPERTIES
                        ENVIRONMENT "LD_LIBRARY_PATH=${TEST_LD_LIBRARY_PATH}:$ENV{LD_LIBRARY_PATH}")
                endif()
            endif()
        endforeach()

        # hot-start restart reproduces an uninterrupted run (all field blocks incl. scalars), at np=1 and np=N
        foreach(_np 1 ${TEST_PARITY_NPROCS})
            set(_rtol 1e-12)
            add_test(NAME ${case}_${_kind}_restart_np${_np}
                COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/restart_check.py
                        --case-dir ${_case_dir} --mpirun ${TEST_MPIRUN} --exe $<TARGET_FILE:dopamine> --np ${_np}
                        --tol ${_rtol})
            if(TEST_LD_LIBRARY_PATH)
                set_tests_properties(${case}_${_kind}_restart_np${_np} PROPERTIES
                    ENVIRONMENT "LD_LIBRARY_PATH=${TEST_LD_LIBRARY_PATH}:$ENV{LD_LIBRARY_PATH}")
            endif()
        endforeach()
        if(ENABLE_GPU AND CPU_REFERENCE_EXE AND NOT case STREQUAL "sem_inflow_small")
            set(_ref_mpirun ${TEST_MPIRUN})
            if(CPU_REFERENCE_MPIRUN)
                set(_ref_mpirun ${CPU_REFERENCE_MPIRUN})
            endif()
            foreach(_np 1 ${TEST_PARITY_NPROCS})
                add_test(NAME ${case}_cpu_vs_gpu_np${_np}
                    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/compare_monitor.py
                            --case-dir ${_case_dir}
                            --mpirun ${_ref_mpirun} --exe-a ${CPU_REFERENCE_EXE} --np-a ${_np}
                            --mpirun-b ${TEST_MPIRUN} --exe-b $<TARGET_FILE:dopamine> --np-b ${_np}
                            --label-a cpu-np${_np} --label-b gpu-np${_np})
                if(TEST_LD_LIBRARY_PATH)
                    set_tests_properties(${case}_cpu_vs_gpu_np${_np} PROPERTIES
                        ENVIRONMENT "LD_LIBRARY_PATH=${TEST_LD_LIBRARY_PATH}:$ENV{LD_LIBRARY_PATH}")
                endif()
            endforeach()
        endif()
    endforeach()

    # Point-particle parity (tests/regression/compare_particles.py): final particle state by ID, np=1 vs other layouts and, in a
    # GPU build with CPU_REFERENCE_EXE, CPU vs GPU at the same layout. Deterministic cases only: Brownian motion and the SGS
    # Langevin closure draw from per-rank random streams, so their results are statistically, not bitwise, layout independent.
    set(_particle_cases part_tracer_small part_inertial_small part_bouss_small part_outflow_small part_ibm_small part_mr_small)
    set(_pkind cpu)
    if(ENABLE_GPU)
        set(_pkind gpu)
    endif()
    foreach(_pc ${_particle_cases})
        set(_pdir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/${_pc})
        set(_pcmp ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/compare_particles.py
                  --case-dir ${_pdir} --mpirun ${TEST_MPIRUN} --exe-a $<TARGET_FILE:dopamine> --exe-b $<TARGET_FILE:dopamine>)
        foreach(_lay "2:" "3:" "4:2,2" "4:4,1")
            string(REPLACE ":" ";" _lparts "${_lay}")
            list(GET _lparts 0 _lnp)
            list(LENGTH _lparts _llen)
            set(_lgrid "")
            set(_ltag np${_lnp})
            if(_llen GREATER 1)
                list(GET _lparts 1 _lgrid_raw)
                if(_lgrid_raw)
                    set(_lgrid --p-grid ${_lgrid_raw})
                    string(REPLACE "," "x" _lgt ${_lgrid_raw})
                    set(_ltag np${_lnp}_${_lgt})
                endif()
            endif()
            add_test(NAME ${_pc}_${_pkind}_np1_vs_${_ltag}
                COMMAND ${_pcmp} --np-a 1 --np-b ${_lnp} ${_lgrid})
            if(TEST_LD_LIBRARY_PATH)
                set_tests_properties(${_pc}_${_pkind}_np1_vs_${_ltag} PROPERTIES
                    ENVIRONMENT "LD_LIBRARY_PATH=${TEST_LD_LIBRARY_PATH}:$ENV{LD_LIBRARY_PATH}")
            endif()
        endforeach()
        if(ENABLE_GPU AND CPU_REFERENCE_EXE)
            set(_pref_mpirun ${TEST_MPIRUN})
            if(CPU_REFERENCE_MPIRUN)
                set(_pref_mpirun ${CPU_REFERENCE_MPIRUN})
            endif()
            foreach(_pn 1 2)
                add_test(NAME ${_pc}_cpu_vs_gpu_np${_pn}
                    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/compare_particles.py
                            --case-dir ${_pdir} --mpirun ${_pref_mpirun} --exe-a ${CPU_REFERENCE_EXE} --np-a ${_pn}
                            --mpirun-b ${TEST_MPIRUN} --exe-b $<TARGET_FILE:dopamine> --np-b ${_pn}
                            --label-a cpu --label-b gpu)
                if(TEST_LD_LIBRARY_PATH)
                    set_tests_properties(${_pc}_cpu_vs_gpu_np${_pn} PROPERTIES
                        ENVIRONMENT "LD_LIBRARY_PATH=${TEST_LD_LIBRARY_PATH}:$ENV{LD_LIBRARY_PATH}")
                endif()
            endforeach()
        endif()
    endforeach()

    # IBM ghost-cell bookkeeping must not depend on the decomposition (tests/regression/ibm_ghost_counts.py; ibm_ghost_diff.py lists
    # the cells of a DOPAMINE_TRACE_DIR run that differ). The image-point stencils use an extended halo (ibm.f90, halo_pad.f90).
    foreach(_lay 2 1x4 2x2 4x1)
        add_test(NAME ibm_small_ghost_counts_np1_vs_${_lay}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/ibm_ghost_counts.py
                    --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/ibm_small
                    --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN} --layout-a 1 --layout-b ${_lay})
        if(TEST_LD_LIBRARY_PATH)
            set_tests_properties(ibm_small_ghost_counts_np1_vs_${_lay} PROPERTIES
                ENVIRONMENT "LD_LIBRARY_PATH=${TEST_LD_LIBRARY_PATH}:$ENV{LD_LIBRARY_PATH}")
        endif()
    endforeach()

    # Erodible bed: the in-solver bed equals the SDF-file route and has the height-field column structure
    foreach(_np 1 ${TEST_PARITY_NPROCS})
        add_test(NAME morph_bed_small_sdf_np${_np}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/morph_bed_small/check_sdf.py
                    --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/morph_bed_small --exe $<TARGET_FILE:dopamine>
                    --mpirun ${TEST_MPIRUN} --np ${_np})
    endforeach()
    foreach(_np 1 2)
        add_test(NAME morph_rouse_small_np${_np}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/morph_rouse_small/check_rouse.py
                    --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/morph_rouse_small --exe $<TARGET_FILE:dopamine>
                    --mpirun ${TEST_MPIRUN} --np ${_np})
    endforeach()

    foreach(_chk relax wave aval ground)
        foreach(_np 1 2)
            add_test(NAME morph_${_chk}_small_np${_np}
                COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/check_exner.py ${_chk}
                        --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/morph_${_chk}_small --exe $<TARGET_FILE:dopamine>
                        --mpirun ${TEST_MPIRUN} --np ${_np})
        endforeach()
    endforeach()
    add_test(NAME morph_exner_small_closed
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/check_exner.py closed
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/morph_exner_small --exe $<TARGET_FILE:dopamine>
                --mpirun ${TEST_MPIRUN} --np 2)
    foreach(_np 1 2)
        add_test(NAME morph_body_small_file_np${_np}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/check_exner.py bodyfile
                    --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/morph_body_small --exe $<TARGET_FILE:dopamine>
                    --mpirun ${TEST_MPIRUN} --np ${_np})
    endforeach()
    foreach(_np 1 2)
        add_test(NAME morph_body_small_check_np${_np}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/check_exner.py body --max-div 1e-9
                    --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/morph_body_small --exe $<TARGET_FILE:dopamine>
                    --mpirun ${TEST_MPIRUN} --np ${_np})
    endforeach()
    add_test(NAME morph_tausample_small_closed
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/check_exner.py closed --max-div 1e-9
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/morph_tausample_small --exe $<TARGET_FILE:dopamine>
                --mpirun ${TEST_MPIRUN} --np 2)
    add_test(NAME morph_exner_p2_small_closed
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/check_exner.py closed --max-div 1e-9
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/morph_exner_p2_small --exe $<TARGET_FILE:dopamine>
                --mpirun ${TEST_MPIRUN} --np 2)

    # Two-fluid / VOF cases (tests/regression/vof_check.py): volume conservation, boundedness, shape error against the stored
    # bound and decomposition independence of vof_diag.dat. The reversal cases run the prescribed LeVeque/Enright fields through the
    # full solver; vof_translate_small must be identical to round-off for every layout.

    # Single-run physics checks of the two-fluid solver (limits on vof_diag.dat, see tests/regression/vof_check.py): Laplace pressure
    # jump and parasitic currents of a static cylinder, capillary-wave and gravity-wave frequencies against linear theory.
    add_test(NAME vof_drop_small_laplace
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_check.py
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_drop_small --exe $<TARGET_FILE:dopamine>
                --mpirun ${TEST_MPIRUN} --limit 29:3.96:4.04 --limit 16:0:3e-5)
    add_test(NAME vof_capwave_small_frequency
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_check.py
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_capwave_small --exe $<TARGET_FILE:dopamine>
                --mpirun ${TEST_MPIRUN} --freq 15:2.22206:0.01)
    add_test(NAME vof_slosh_small_frequency
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_check.py
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_slosh_small --exe $<TARGET_FILE:dopamine>
                --mpirun ${TEST_MPIRUN} --freq 15:7.8290:0.01 --rowmax 16:0.4)
    # Maxey-Riley particles (particle_added_mass=2): a neutrally buoyant particle released at the fluid velocity follows a tracer
    add_test(NAME mr_neutral_check
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/mr_neutral_check.py
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/part_mr_neutral --exe $<TARGET_FILE:dopamine>
                --mpirun ${TEST_MPIRUN})
    # donor slice with P: the interleaved T/C columns of an inflow_type=2 donor must be offset past P
    add_test(NAME sem_recycle_p_check
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/recycle_p_check.py
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/sem_recycle_p --exe $<TARGET_FILE:dopamine>
                --mpirun ${TEST_MPIRUN})
    # Passive scalar of the two-fluid solver: uniform stays uniform, a slab stays bounded and conserved, np1 and np4
    # (np4 variants are CPU builds only: four ranks oversubscribe the single GPU of the test machine)
    set(_sc_nps 1 4)
    if(ENABLE_GPU)
        set(_sc_nps 1)
    # HIT: IC energy, TKE budget dK/dt = eps_in - eps and divergence of the forced triply periodic box (hit_check.py)
    add_test(NAME hit_budget_check
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/hit_check.py
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/hit_budget --exe $<TARGET_FILE:dopamine>
                --mpirun ${TEST_MPIRUN})
    endif()
    foreach(_np ${_sc_nps})
        add_test(NAME vof_scalar_slosh_np${_np}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_scalar_slosh/check_scalar.py
                    --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN} --np ${_np})
    endforeach()
    # Two-fluid Boussinesq: uniform T is a no-op (bit-identical), stratified T at rest is balanced by the pressure
    foreach(_np ${_sc_nps})
        add_test(NAME vof_bouss_still_identical_np${_np}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_bouss_still/check_identical.py
                    --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN} --np ${_np})
    endforeach()
    add_test(NAME vof_bouss_strat_rest
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_check.py
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_bouss_strat --exe $<TARGET_FILE:dopamine>
                --mpirun ${TEST_MPIRUN} --max-dvol 1e-12 --rowmax 16:1e-9 --rowmax 17:1e-9)
    # Particles of the two-fluid solver are liquid-only and reflect at the free surface: tracers in a sloshing tank (np1 vs 4x1 by ID)
    # and bubbles rising to the surface of still water
    foreach(_np ${_sc_nps})
        add_test(NAME vof_part_slosh_liquid_np${_np}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_part_slosh/check_part.py
                    --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN} --np ${_np})
        add_test(NAME vof_part_buoy_surface_np${_np}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_part_buoy/check_part.py
                    --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN} --np ${_np})
        add_test(NAME vof_part_jump_free_surface_np${_np}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_part_jump/check_part.py
                    --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN} --np ${_np})
    endforeach()
    if(NOT ENABLE_GPU)
        add_test(NAME vof_part_slosh_np1_vs_np4_4x1
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/compare_particles.py
                    --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_part_slosh --mpirun ${TEST_MPIRUN}
                    --exe-a $<TARGET_FILE:dopamine> --exe-b $<TARGET_FILE:dopamine> --np-a 1 --np-b 4 --p-grid 4,1 --tol 1e-8)
    endif()
    # Scalar boundary conditions of the two-fluid solver the other scalar cases do not reach: wave-flume inflow/outflow, wall values of
    # sediment and temperature (np1 vs the x-split layout on CPU builds, CPU vs GPU below)
    if(NOT ENABLE_GPU)
        add_test(NAME vof_scalar_flume_np1_vs_np4_4x1
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/compare_monitor.py
                    --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_scalar_flume --mpirun ${TEST_MPIRUN}
                    --exe-a $<TARGET_FILE:dopamine> --exe-b $<TARGET_FILE:dopamine> --np-a 1 --np-b 4 --p-grid 4,1 --p-grid-b-only
                    --fields --field-tol 1e-6 --label-a np1 --label-b 4x1)
        # same with the AMD scalar diffusivity (kappa_t) on the sediment and temperature scalars
        add_test(NAME vof_scalar_flume_amd_np1_vs_np4_4x1
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/compare_monitor.py
                    --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_scalar_flume_amd --mpirun ${TEST_MPIRUN}
                    --exe-a $<TARGET_FILE:dopamine> --exe-b $<TARGET_FILE:dopamine> --np-a 1 --np-b 4 --p-grid 4,1 --p-grid-b-only
                    --fields --field-tol 1e-6 --label-a np1 --label-b 4x1)
    endif()
    # Feature matrix: passive / two-fluid VOF x tank / IBM body x sediment, Boussinesq, particles, all
    foreach(_np ${_sc_nps})
        add_test(NAME vof_combo_matrix_np${_np}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_combo/check_combo.py
                    --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN} --np ${_np})
    endforeach()
    if(ENABLE_GPU AND CPU_REFERENCE_EXE)
        set(_ref_mpirun_s ${TEST_MPIRUN})
        if(CPU_REFERENCE_MPIRUN)
            set(_ref_mpirun_s ${CPU_REFERENCE_MPIRUN})
        endif()
        foreach(_vc "vof_scalar_slosh|4,5,6,7" "vof_bouss_strat|4,5,6,7,16,17")
            string(REPLACE "|" ";" _vcl ${_vc})
            list(GET _vcl 0 _vname)
            list(GET _vcl 1 _vcols)
            add_test(NAME ${_vname}_cpu_vs_gpu_np1
                COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_check.py
                        --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/${_vname} --exe $<TARGET_FILE:dopamine>
                        --mpirun ${TEST_MPIRUN} --exe-ref ${CPU_REFERENCE_EXE} --mpirun-ref ${_ref_mpirun_s}
                        --np-a 1 --np-b 1 --max-dvol 1e-10 --same-tol 1e-7 --same-cols ${_vcols})
        endforeach()
        # the final snapshots (all blocks, scalars included) of the scalar boundary conditions on the device: wave-flume inflow/outflow with
        # wall values, and the IBM body ghost fills; nsave is not a monitor step, so a stale host copy of C or T shows up
        foreach(_vc vof_scalar_flume vof_scalar_ibm)
            add_test(NAME ${_vc}_cpu_vs_gpu_np1
                COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/compare_monitor.py
                        --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/${_vc} --fields --field-tol 1e-6
                        --mpirun ${_ref_mpirun_s} --exe-a ${CPU_REFERENCE_EXE} --np-a 1
                        --mpirun-b ${TEST_MPIRUN} --exe-b $<TARGET_FILE:dopamine> --np-b 1 --label-a cpu-np1 --label-b gpu-np1)
        endforeach()
        add_test(NAME vof_part_buoy_cpu_vs_gpu_np1
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/compare_particles.py
                    --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_part_buoy --mpirun ${_ref_mpirun_s}
                    --exe-a ${CPU_REFERENCE_EXE} --mpirun-b ${TEST_MPIRUN} --exe-b $<TARGET_FILE:dopamine>
                    --np-a 1 --np-b 1 --tol 1e-6)
    endif()
    # Variable-density steep wave: x rank seams cut the interface obliquely (np1 vs x-split layout, tight PCG tolerance)
    add_test(NAME vof_break_small_np1_vs_np4_4x1
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_check.py
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_break_small --exe $<TARGET_FILE:dopamine>
                --mpirun ${TEST_MPIRUN} --np-a 1 --np-b 4 --p-grid 4,1 --same-tol 1e-9
                --same-cols 4,5,6,7,11,12,13,16,26,27,29,32)
    # Snapshot pressure identical for np1 and a 2x2 layout, seam planes included
    add_test(NAME vof_pressure_seams_np1_vs_2x2
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_p_seam/check_pressure.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    # Immersed body with a free surface: still water must stay at rest with the liquid of the fluid region conserved (1 vs 2x2 ranks),
    # and the IBM load output of a submerged sphere must be the buoyancy (1 and 4 ranks)
    add_test(NAME vof_ibm_still_np1_vs_np4_2x2
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_check.py
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_ibm_still --exe $<TARGET_FILE:dopamine>
                --mpirun ${TEST_MPIRUN} --np-a 1 --np-b 4 --p-grid 2,2 --max-dvol 1e-12
                --rowmax 16:1e-8 --rowmax 17:1e-8 --same-cols 4,5,6,7)
    # Waterline on an IBM solid (cylinder cap, 10-degree beach, with and without surface tension): still water must keep a round-off gas
    # velocity (max|V| was 1e-2 while the solid cells took a mean over rows), and the cap case is the same on 1 and 2x2 ranks
    add_test(NAME vof_ibm_cap_still_np1_vs_np4_2x2
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_check.py
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_ibm_cap_still --exe $<TARGET_FILE:dopamine>
                --mpirun ${TEST_MPIRUN} --np-a 1 --np-b 4 --p-grid 2,2 --max-dvol 1e-12
                --rowmax 16:1e-10 --rowmax 17:1e-10 --same-cols 4,5,6,7)
    foreach(_vc vof_ibm_beach_still vof_ibm_beach_sigma)
        add_test(NAME ${_vc}_np1
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_check.py
                    --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/${_vc} --exe $<TARGET_FILE:dopamine>
                    --mpirun ${TEST_MPIRUN} --max-dvol 1e-12 --rowmax 16:1e-10 --rowmax 17:1e-10)
    endforeach()
    add_test(NAME vof_ibm_slosh_np1_vs_np4_2x2
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_check.py
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_ibm_slosh --exe $<TARGET_FILE:dopamine>
                --mpirun ${TEST_MPIRUN} --np-a 1 --np-b 4 --p-grid 2,2 --max-dvol 1e-12 --same-tol 1e-7
                --same-cols 4,5,6,7,11,12,13,14,16,17,18,28,32)
    foreach(_np 1 4)
        add_test(NAME vof_ibm_buoyancy_np${_np}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_ibm_buoy/check_buoyancy.py
                    --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN} --np ${_np})
    endforeach()
    # Hot-start restart of the two-fluid solver reproduces an uninterrupted run (pressure history, liquid fraction, time-dependent wave
    # inlet and relaxation zones, LES): the static drop to round-off, the wave flume to the PCG tolerance
    foreach(_np 1 4)
        add_test(NAME vof_restart_small_np${_np}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/restart_check.py
                    --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_restart_small --mpirun ${TEST_MPIRUN}
                    --exe $<TARGET_FILE:dopamine> --np ${_np} --tol 1e-12)
        if(_np EQUAL 1 OR NOT ENABLE_GPU)
            add_test(NAME vof_restart_scalar_np${_np}
                COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/restart_check.py
                        --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_restart_scalar --mpirun ${TEST_MPIRUN}
                        --exe $<TARGET_FILE:dopamine> --np ${_np} --tol 1e-7)
        endif()
        if(_np EQUAL 1 OR NOT ENABLE_GPU)
            add_test(NAME vof_restart_particles_np${_np}
                COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/restart_check.py
                        --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_part_restart --mpirun ${TEST_MPIRUN}
                        --exe $<TARGET_FILE:dopamine> --np ${_np} --tol 1e-7 --particles)
        endif()
        add_test(NAME vof_restart_flume_np${_np}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/restart_check.py
                    --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_restart_flume --mpirun ${TEST_MPIRUN}
                    --exe $<TARGET_FILE:dopamine> --np ${_np} --tol 1e-7)
    endforeach()
    # Unsupported feature combinations must abort at input
    add_test(NAME vof_input_aborts
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_input_checks/check_aborts.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    # advection_scheme = 2 with zero coefficients is advection_scheme = 0
    add_test(NAME adv_hybrid_beta0
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/adv_beta0_check.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    # Single-phase invalid inputs abort with their message
    add_test(NAME input_aborts
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/input_checks/check_aborts.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    # Single-phase staircase IBM (ibm_method = 1) on a flat plate: stream decay by the log-law stress, round-off divergence, same on 1 and 4 ranks
    add_test(NAME ibm_stair_plate
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/ibm_stair_plate/check_stair_plate.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    # Staircase IBM: walls one cell thick close their faces like thicker ones (fences of 1, 2, 3 cells)
    add_test(NAME ibm_stair_fence
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/ibm_stair_fence/check_fence.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    # ibm_pressure = 2 (incremental pressure, body faces keep the flux of the whole-box solve): fluid cells stay divergence-free
    add_test(NAME ibm_stair_pressure_divergence
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/check_div.py
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/ibm_stair_pressure_small
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN} --max-div 1e-9)
    # ibm_pressure = 2 with a 1e-9 s landing step (time-based saving): the incremental pressure must not scale with dt_prev/dt
    add_test(NAME ibm_stair_tiny_step
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/check_tiny_step.py
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/ibm_stair_tiny_step
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    # dopamine_post: every reader on a small AMD + Boussinesq case (flag autodetect, box == full snapshot, tavg), backend left alone
    add_test(NAME postprocessing_readers
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/postprocessing/check_post.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN} --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/chunk_small
                --post-dir ${CMAKE_CURRENT_SOURCE_DIR}/postProcessing)
    set_tests_properties(postprocessing_readers PROPERTIES SKIP_RETURN_CODE 77)
    # SDF cells at exactly phi = 0 are fluid in every mask (solid is phi < 0)
    add_test(NAME ibm_phi_zero
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/ibm_phi_zero/check_phi_zero.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    # Staircase IBM wall stress: the per-object roughness of a closed face does not depend on the orientation of the stream
    add_test(NAME ibm_stair_ids
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/ibm_stair_ids/check_ids.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    # Single-phase flat-wall EQWM: a uniform stream between two modelled walls decays by the log-law wall stress, same on 1 and 4 ranks
    add_test(NAME wm_stream
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/wm_stream/check_wm_stream.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    add_test(NAME wm_stream_rough
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/wm_stream/check_wm_stream.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN} --rough 1e-4 --tol 0.08)
    # Same for the spanwise (z) walls and the 4-wall duct, 1 and 4 ranks; rough EQWM is refused with z walls
    # (zv, zdiag: streams along y and the diagonal; zprof, zprof_stretch: unequal non-uniform (U,V) profile, uniform/stretched z)
    foreach(wmz IN ITEMS "wm_stream_z|" "wm_stream_duct|--duct" "wm_stream_z_rough_rejected|--reject-rough" "wm_stream_zv|--mode=v"
            "wm_stream_zdiag|--mode=diag" "wm_stream_zprof|--mode=prof" "wm_stream_zprof_stretch|--mode=prof_stretch")
        string(REPLACE "|" ";" wmz_l "${wmz}")
        list(GET wmz_l 0 wmz_name)
        list(GET wmz_l 1 wmz_arg)
        add_test(NAME ${wmz_name}
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/wm_stream_z/check_wm_stream_z.py
                    --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN} ${wmz_arg})
    endforeach()
    # Rough-wall MOST heat flux (T_bc = 2): the heat the column gains equals u_tau*theta_tau of the matching-height state, same on 1 and 4 ranks
    add_test(NAME wm_thermal
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/wm_thermal/check_wm_thermal.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    # Start-up SGS advisory lines (fine/coarse dx+, stratified AMD, wall-resolved AMD) appear exactly where the flow case warrants them
    add_test(NAME sgs_advisory
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/sgs_advisory/check_advisory.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    # Wall-modelled bed (smooth log law) under a uniform stream: wall stress rho u_tau^2, density independent, same on 1 and 4 ranks
    add_test(NAME vof_wm_stream
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_wm_stream/check_wm_stream.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    add_test(NAME vof_wm_stream_rough
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_wm_stream/check_wm_stream.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN} --rough 1e-4 --tol 0.08)
    # IBM wall model on the staircase faces of a flat plate: stream decay by the log-law stress, density independent, same on 1 and 4 ranks
    add_test(NAME vof_ibm_wm_plate
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_ibm_wm_plate/check_wm_plate.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    # Recycled-precursor turbulence at the wave inlet (synthetic donor slice), masked above the free surface
    add_test(NAME vof_wave_turb_inlet
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_wave_turb_inlet/check_turb_inlet.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    # Mean log-law current plus a small wave through the wave inlet and the relaxation zones
    add_test(NAME vof_current_flume
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_current_flume/check_current.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    # Wave on a following uniform current: Doppler-shifted wave number and gauge amplitudes
    add_test(NAME vof_wave_current
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_wave_current/check_doppler.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    # Elevation-record wave inlet (wave_type 4): FFT reconstruction error, packet arrival and amplitude at the gauges
    add_test(NAME vof_wave_series
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_wave_series/check_series.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    # Mirror symmetry of the wall padding of the momentum stencils (free-slip Taylor-Green vortex, ratio 1)
    add_test(NAME vof_tgv_mirror_symmetry
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_tgv_mirror/check_mirror.py
                --exe $<TARGET_FILE:dopamine> --mpirun ${TEST_MPIRUN})
    # LES (Vreman) + no-slip bed + wave inlet and relaxation zones: decomposition independence including the pressure checksums
    add_test(NAME vof_les_flume_small_np1_vs_np4_4x1
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_check.py
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_les_flume_small --exe $<TARGET_FILE:dopamine>
                --mpirun ${TEST_MPIRUN} --np-a 1 --np-b 4 --p-grid 4,1 --max-dvol 1e-3 --same-tol 1e-9
                --same-cols 4,5,6,7,11,12,13,16,29,31,32)
    add_test(NAME vof_les_flume_amd_small_np1_vs_np4_4x1
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_check.py
                --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_les_flume_amd_small --exe $<TARGET_FILE:dopamine>
                --mpirun ${TEST_MPIRUN} --np-a 1 --np-b 4 --p-grid 4,1 --max-dvol 1e-3 --same-tol 1e-9
                --same-cols 4,5,6,7,11,12,13,16,29,31,32)
    set(_vof_cases "vof_vortex_small|1.7e-4" "vof_deform_small|1.5e-2" "vof_translate_small|-1" "vof_ibm_small|-1" "vof_ibm_wm_small|-1")
    foreach(_vc ${_vof_cases})
        string(REPLACE "|" ";" _vcl ${_vc})
        list(GET _vcl 0 _vname)
        list(GET _vcl 1 _vl1)
        foreach(_lay "2,2" "4,1")
            string(REPLACE "," "x" _laytag ${_lay})
            add_test(NAME ${_vname}_np1_vs_np4_${_laytag}
                COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_check.py
                        --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/${_vname} --exe $<TARGET_FILE:dopamine>
                        --mpirun ${TEST_MPIRUN} --np-a 1 --np-b 4 --p-grid ${_lay} --max-l1 ${_vl1}
                        --same-cols 4,5,6,7,11,12,13,14,16,17,18,28,32)
        endforeach()
        # CPU reference vs GPU at one rank
        if(ENABLE_GPU AND CPU_REFERENCE_EXE)
            set(_ref_mpirun_v ${TEST_MPIRUN})
            if(CPU_REFERENCE_MPIRUN)
                set(_ref_mpirun_v ${CPU_REFERENCE_MPIRUN})
            endif()
            add_test(NAME ${_vname}_cpu_vs_gpu_np1
                COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_check.py
                        --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/${_vname} --exe $<TARGET_FILE:dopamine>
                        --mpirun ${TEST_MPIRUN} --exe-ref ${CPU_REFERENCE_EXE} --mpirun-ref ${_ref_mpirun_v}
                        --np-a 1 --np-b 1 --max-l1 ${_vl1} --same-cols 4,5,6,7,14,16,17,18,28)
        endif()
    endforeach()
    # the GPU uses the V-cycle preconditioner (mg_cycle = -1), the CPU the W-cycle: same PCG tolerance, different iterates
    if(ENABLE_GPU AND CPU_REFERENCE_EXE)
        set(_ref_mpirun_v ${TEST_MPIRUN})
        if(CPU_REFERENCE_MPIRUN)
            set(_ref_mpirun_v ${CPU_REFERENCE_MPIRUN})
        endif()
        foreach(_vc "vof_break_small|4,5,6,7,11,12,13,16,29" "vof_slosh_small|4,5,6,7,11,12,13,16" "vof_drop_small|4,5,6,7,29"
                    "vof_ibm_still|4,5,6,7" "vof_ibm_slosh|4,5,6,7,11,12,13,16,28")
            string(REPLACE "|" ";" _vcl ${_vc})
            list(GET _vcl 0 _vname)
            list(GET _vcl 1 _vcols)
            add_test(NAME ${_vname}_cpu_vs_gpu_np1
                COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/vof_check.py
                        --case-dir ${CMAKE_CURRENT_SOURCE_DIR}/tests/regression/${_vname} --exe $<TARGET_FILE:dopamine>
                        --mpirun ${TEST_MPIRUN} --exe-ref ${CPU_REFERENCE_EXE} --mpirun-ref ${_ref_mpirun_v}
                        --np-a 1 --np-b 1 --max-dvol 1e-10 --same-tol 1e-7 --same-cols ${_vcols})
        endforeach()
    endif()
else()
    message(STATUS "Python3 not found: the regression tests (ctest) that need it are not defined")
endif()

# One GPU: the GPU tests must never overlap under ctest -j (label gpu: ctest -L gpu)
if(ENABLE_GPU)
    get_property(_all_tests DIRECTORY PROPERTY TESTS)
    foreach(_t ${_all_tests})
        set_property(TEST ${_t} APPEND PROPERTY LABELS gpu)
        set_property(TEST ${_t} APPEND PROPERTY RESOURCE_LOCK gpu)
    endforeach()
endif()

#------------------------------------------------------------------------------
# Install
#------------------------------------------------------------------------------
install(TARGETS dopamine DESTINATION bin)
install(TARGETS dopamine-ESEM DESTINATION bin)
