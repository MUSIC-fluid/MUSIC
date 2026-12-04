cmake_minimum_required(VERSION 3.10)
project(MUSIChydro VERSION 2.0 LANGUAGES CXX)

set(libname "music")
set(exename "MUSIChydro")

# require C++11
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${CMAKE_HOME_DIRECTORY}")

set(CMAKE_INSTALL_RPATH ${CMAKE_HOME_DIRECTORY})
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)

# Find GSL and openMP for this project:
find_package(GSL)
if (GSL_FOUND)
    message("Found GSL library ${GSL_INCLUDE_DIR}, will build MUSIC with GSL")
    include_directories(${GSL_INCLUDE_DIR})
else()
    message("Did not find GSL library, will build MUSIC alone")
endif()

if ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU")
    if (CMAKE_CXX_COMPILER_VERSION VERSION_LESS 6.0)
        message(FATAL_ERROR "Insufficient gcc version")
    endif()
endif()

# OpenMP parallelises the host code, also when the hydro runs on a GPU
# (the freeze-out finder, the beastMode regrid, the outputs)
option (openmp "Use OpenMP on the host when the compiler supports it" ON)
set(OPENMP_LIBS "")
if (NOT openmp)
    set(OpenMP_CXX_FLAGS "")
    message("OpenMP: OFF")
elseif ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "AppleClang")
    # Apple clang compiles OpenMP but has no runtime: use libomp
    # (brew install libomp, or LIBOMP_ROOT=<prefix>)
    find_path(LIBOMP_INCLUDE_DIR omp.h
        HINTS $ENV{LIBOMP_ROOT}/include /opt/homebrew/opt/libomp/include
              /usr/local/opt/libomp/include)
    find_library(LIBOMP_LIBRARY omp
        HINTS $ENV{LIBOMP_ROOT}/lib /opt/homebrew/opt/libomp/lib
              /usr/local/opt/libomp/lib)
    if (LIBOMP_INCLUDE_DIR AND LIBOMP_LIBRARY)
        set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp -I${LIBOMP_INCLUDE_DIR}")
        set(OPENMP_LIBS ${LIBOMP_LIBRARY})
        message("OpenMP: Apple clang with ${LIBOMP_LIBRARY}")
    else ()
        set(OpenMP_CXX_FLAGS "")
        message("OpenMP: not found for Apple clang (brew install libomp), "
                "building without OpenMP parallelization")
    endif ()
else ()
    find_package(OpenMP)
    if (OpenMP_FOUND)
        set(CMAKE_CXX_COMPILE_FLAGS ${CMAKE_CXX_COMPILE_FLAGS} ${OpenMP_CXX_FLAGS})
        set(CMAKE_CXX_LINK_FLAGS ${CMAKE_CXX_LINK_FLAGS} ${OpenMP_EXE_LINKER_FLAGS})
    endif ()
endif()

# default build type: Release
if (NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release")
endif()

if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
    set(CMAKE_INSTALL_PREFIX "${CMAKE_HOME_DIRECTORY}/"
        CACHE PATH "Install path prefix, prepended onto install directories."
        FORCE)
endif()

message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")
message(STATUS "Install prefix: ${CMAKE_INSTALL_PREFIX}")

option (KNL "Build executable on KNL" OFF)
option (unittest "Build Unit tests" OFF)
option (link_with_lib "Link executable with the libarary" ON)
option (metal "Build the Metal GPU backend, gpu_backend = 2 (macOS)" OFF)
if (metal)
    if (NOT APPLE)
        message(FATAL_ERROR "metal=ON needs macOS")
    endif ()
    # metal_backend.m is Objective-C, compiled by clang whatever compiles
    # the C++
    enable_language(OBJC)
    message(STATUS "Metal GPU backend: ON (${CMAKE_OBJC_COMPILER})")
endif ()
option (cuda "Build the CUDA GPU backend, gpu_backend = 3 (needs nvcc)" OFF)
if (cuda)
    enable_language(CUDA)
    find_package(CUDAToolkit REQUIRED)
    if (NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
        set(CMAKE_CUDA_ARCHITECTURES native)
    endif ()
    message(STATUS "CUDA GPU backend: ON (${CMAKE_CUDA_COMPILER}, "
                   "architectures ${CMAKE_CUDA_ARCHITECTURES})")
endif ()

if ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "Intel")
    if (KNL)
        set(CMAKE_CXX_FLAGS "-vecabi=cmdtarget -debug inline-debug-info -fimf-use-svml -xmic-avx512 -qopt-report=5 -qopt-report-phase:vec ${OpenMP_CXX_FLAGS} -std=c++11 -fma -align -finline-functions -DDOCTEST_CONFIG_DISABLE -DNDEBUG")
    else ()
        set(CMAKE_CXX_FLAGS "-ipo -qopt-report=5 -qopt-report-phase:vec ${OpenMP_CXX_FLAGS} -std=c++11 -fimf-use-svml -fma -align -finline-functions -DDOCTEST_CONFIG_DISABLE -DNDEBUG")
    endif ()
elseif ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "GNU")
    set(CMAKE_CXX_FLAGS "${OpenMP_CXX_FLAGS} -std=c++11 -DDOCTEST_CONFIG_DISABLE -DNDEBUG")
elseif ("${CMAKE_CXX_COMPILER_ID}" STREQUAL "AppleClang")
    set(CMAKE_CXX_FLAGS "${OpenMP_CXX_FLAGS} -std=c++11  -stdlib=libc++ -DDOCTEST_CONFIG_DISABLE -DNDEBUG")
endif()

if (unittest)
    set(CMAKE_CXX_FLAGS "${OpenMP_CXX_FLAGS} -std=c++11 -DDOCTEST_CONFIG_IMPLEMENT_WITH_MAIN")
    if (CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        # GCC can fuse multiply-adds differently in the implementations
        # that the unit tests compare bit for bit.
        string(APPEND CMAKE_CXX_FLAGS " -ffp-contract=off")
    endif()
endif()

string(APPEND CMAKE_CXX_FLAGS " -Wall")
set(CMAKE_CXX_FLAGS_DEBUG "-g -O0")
set(CMAKE_CXX_FLAGS_RELEASE "-g -O3")

find_package(Git)
if(Git_FOUND)
    # Get the current working branch
    execute_process(
        COMMAND git rev-parse --abbrev-ref HEAD
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        OUTPUT_VARIABLE GIT_BRANCH
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )

    # Get the latest abbreviated commit hash of the working branch
    execute_process(
        COMMAND git log -1 --format=%H
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        OUTPUT_VARIABLE GIT_COMMIT_HASH
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
    add_definitions(-DGIT_COMMIT_HASH="${GIT_COMMIT_HASH}")
    add_definitions(-DGIT_BRANCH="${GIT_BRANCH}")
else ()
    add_definitions(-DGIT_COMMIT_HASH="unknown")
    add_definitions(-DGIT_BRANCH="unknown")
endif()

configure_file(
  src/version.h.in
  ${CMAKE_BINARY_DIR}/generated/version.h
)

include_directories(${CMAKE_BINARY_DIR}/generated)
option(photon_emission "Build in-memory photon and dilepton emission" OFF)
set(PHOTON_EMISSION_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../photonEmission_hydroInterface"
    CACHE PATH "Path to the photonEmission_hydroInterface Git repository")
if (photon_emission)
    enable_language(C)
    include(cmake/PhotonEmission.cmake)
    add_photon_emission()
endif ()

add_subdirectory (src)
