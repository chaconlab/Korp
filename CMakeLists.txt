cmake_minimum_required(VERSION 3.16)

# ---------------------------------------------------------------------------
# KORP — top level.
#
#   cmake -S . -B build                          # GCC, Release (the old default)
#   cmake -S . -B build-intel -DKORP_INTEL=ON    # icpx + MKL
#   cmake --build build -j                        -> <KORP_BIN_DIR>/korpe_gcc, korp_gcc
#
# Two programs: korpe (src/korpe), which scores proteins and loops, and korp
# (src/korp), which builds the KORP potential maps. The code they stand on
# (libpdb, libtools, libenergy, libsas, libkorp, the pdb utility and the
# command-line parser) is in chaconlib, which this build fetches. korpm is a
# sibling program on the same core; neither repository uses the other.
#
# Local chaconlib checkout (no network at configure):
#   cmake -S . -B build -DFETCHCONTENT_SOURCE_DIR_CHACONLIB=/path/to/chaconlib
#
# project() must be called here, in the top-level file: CMake only honours a
# project() call in the top-level CMakeLists.txt, otherwise it silently inserts
# its own on the first line, which would run the compiler detection — and read
# $ENV{CXXFLAGS} — before the unset below could take effect.
# ---------------------------------------------------------------------------

# Ignore compiler/linker flags inherited from the shell (an active conda
# environment exports CXXFLAGS/LDFLAGS with e.g. -march=native and -rpath,
# which would silently change the binaries; the Eclipse makefiles ignored
# them).  -DKORP_USE_ENV_FLAGS=ON keeps them.
option(KORP_USE_ENV_FLAGS "Honour CXXFLAGS/CFLAGS/CPPFLAGS/LDFLAGS from the environment" OFF)
if(NOT KORP_USE_ENV_FLAGS)
  foreach(_v CXXFLAGS CFLAGS CPPFLAGS LDFLAGS)
    unset(ENV{${_v}})
  endforeach()
endif()

# KORP_INTEL has to be read before project(), which is where the compiler is
# picked. There is no KORP_MPI option: Korp never had an MPI variant.
option(KORP_INTEL "Build with the Intel compiler (icpx) and MKL" OFF)
if(KORP_INTEL AND NOT CMAKE_CXX_COMPILER MATCHES "icpx$")
  find_program(KORP_ICPX icpx)
  if(NOT KORP_ICPX)
    message(FATAL_ERROR "KORP_INTEL=ON needs the Intel oneAPI compiler icpx, which was not "
                        "found in PATH. Source the oneAPI environment first, e.g. "
                        "'source /opt/intel/oneapi/setvars.sh', or pass "
                        "-DCMAKE_CXX_COMPILER=<path/to/icpx>.")
  endif()
  set(CMAKE_CXX_COMPILER "${KORP_ICPX}")
endif()

project(KORP VERSION 1.28 LANGUAGES CXX)

# KORP_WERROR=ON turns every compiler warning into an error, chaconlib included (it is
# fetched below, so it gets the flag too). The sources build without a warning under
# gcc 13 with the flags of this file; off by default so a newer compiler that adds a
# warning does not break the build. Verification builds should turn it on.
option(KORP_WERROR "Treat compiler warnings as errors" OFF)
if(KORP_WERROR)
  add_compile_options(-Werror)
endif()

if(KORP_INTEL AND NOT CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
  message(FATAL_ERROR "KORP_INTEL=ON requires icpx (compiler id IntelLLVM) but CMake is using "
                      "'${CMAKE_CXX_COMPILER}' (${CMAKE_CXX_COMPILER_ID}). Use a fresh build "
                      "directory, or pass -DCMAKE_CXX_COMPILER=<path-to-icpx>.")
endif()
# icpx defaults to -fp-model=fast, which reorders floating-point arithmetic and
# changes results; precise keeps the IEEE semantics the gcc build has.
if(KORP_INTEL)
  add_compile_options(-fp-model=precise)
endif()

# --- what KORP builds -------------------------------------------------------
option(KORP_BUILD_PDBTOOL "Also build the pdb utility (chaconlib apps/pdb)" ON)
option(KORP_BUILD_KORP "Build korp, the potential-map builder" ON)
set(KORP_BIN_DIR "${CMAKE_SOURCE_DIR}/sbg/bin" CACHE PATH
    "Where the executables are written (the old makefiles wrote to sbg/bin)")

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()
# Every flag is spelled out per target below, as in the old makefiles. CMake's
# own Release flags (-O3 -DNDEBUG) would add -DNDEBUG, so they are cleared.
set(CMAKE_CXX_FLAGS_RELEASE "")
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/lib")
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${KORP_BIN_DIR}")

# --- chaconlib: the shared code ---------------------------------------------
set(KORP_CHACONLIB_TAG "ef65f4cb42d8996ff93ac88614259bb863d631a6" CACHE STRING "chaconlib commit or tag to build against")
include(FetchContent)
FetchContent_Declare(chaconlib
  GIT_REPOSITORY https://github.com/chaconlab/chaconlib.git
  GIT_TAG        ${KORP_CHACONLIB_TAG})
FetchContent_MakeAvailable(chaconlib)

# Old naming scheme: the GCC products carry a _gcc suffix, the Intel ones none.
if(KORP_INTEL)
  set(_sfx "")
  set(_f_tools  -O3 -inline-level=2 -qmkl=parallel)
  set(_f_pdb2   -g -O3 -inline-level=2 -qmkl=parallel)
  set(_f_energy -g -O3 -inline-level=2 -qmkl=parallel)
else()
  set(_sfx "_gcc")
  set(_f_tools  -O2 -Wall -Wextra -fmessage-length=0 -fno-omit-frame-pointer)
  set(_f_pdb2   -O2 -g -Wall -Wextra -fmessage-length=0)
  set(_f_energy -O3 -Wall -Wextra -fmessage-length=0)
endif()

# The chaconlib libraries, compiled here with KORP's historical flags.
chacon_add_library(tools  libtools  OUTPUT_NAME tools${_sfx}  COMPILE_OPTIONS ${_f_tools})
chacon_add_library(pdb2   libpdb    OUTPUT_NAME pdb2${_sfx}   COMPILE_OPTIONS ${_f_pdb2})
chacon_add_library(energy libenergy OUTPUT_NAME energy${_sfx} COMPILE_OPTIONS ${_f_energy})

# --- korpe: the KORP energy scorer ------------------------------------------
add_executable(korpe "${CMAKE_SOURCE_DIR}/src/korpe/korpe.cpp")
target_include_directories(korpe PRIVATE "${CHACONLIB_SRC}")
if(KORP_INTEL)
  target_compile_options(korpe PRIVATE -O3 -qmkl=parallel)
  target_link_options(korpe  PRIVATE -qmkl=parallel)
else()
  target_compile_options(korpe PRIVATE -O3 -g -Wall -Wextra -fmessage-length=0)
endif()
target_link_libraries(korpe PRIVATE energy pdb2 tools chacon::cli rt)
set_target_properties(korpe PROPERTIES OUTPUT_NAME korpe${_sfx})

# --- pdb utility, from chaconlib's apps/ (pdbtool_gcc with GCC, pdb with icpx)
if(KORP_BUILD_PDBTOOL)
  add_executable(pdbtool "${CHACONLIB_APPS}/pdb/pdb.cpp")
  target_include_directories(pdbtool PRIVATE "${CHACONLIB_SRC}")
  if(KORP_INTEL)
    target_compile_options(pdbtool PRIVATE -O3 -inline-level=2 -qmkl=parallel)
    target_link_options(pdbtool PRIVATE -O3 -qmkl=parallel)
    set_target_properties(pdbtool PROPERTIES OUTPUT_NAME pdb)
  else()
    target_compile_options(pdbtool PRIVATE -O2 -g -Wall -Wextra -fmessage-length=0)
    set_target_properties(pdbtool PROPERTIES OUTPUT_NAME pdbtool_gcc)
  endif()
  target_link_libraries(pdbtool PRIVATE pdb2 tools chacon::cli)
endif()

# ---------------------------------------------------------------------------
# korp: builds the KORP potential maps. src/korp holds the program (korp.cpp,
# korp_fram.h); the rest of the old sbg/src/korp directory is chaconlib's
# libkorp. The old makefiles compiled all of them into the one program with
# the flags below, and so does this target. libsas is built here with the
# flags of its old Release_gcc makefile (without -U_FORTIFY_SOURCE, as in
# every chaconlab migration: the libpdb overflow that needed it is fixed).
# ---------------------------------------------------------------------------
if(KORP_BUILD_KORP)
  set(_libkorp "${CHACONLIB_SRC}/libkorp")
  add_library(korp_sas STATIC "${CHACONLIB_SRC}/libsas/sas.cpp")
  target_include_directories(korp_sas PRIVATE "${CHACONLIB_SRC}/libsas/include" "${CHACONLIB_SRC}")
  add_executable(korp "${CMAKE_SOURCE_DIR}/src/korp/korp.cpp"
    "${_libkorp}/korp_core.cpp" "${_libkorp}/korp_io.cpp"
    "${_libkorp}/korp_math.cpp" "${_libkorp}/korp_mem.cpp" "${_libkorp}/quicksort.cpp"
    "${_libkorp}/rtime.cpp")
  target_include_directories(korp PRIVATE "${CMAKE_SOURCE_DIR}/src/korp" "${_libkorp}"
    "${CHACONLIB_SRC}")
  if(KORP_INTEL)
    target_compile_options(korp_sas PRIVATE -O3)
    target_compile_options(korp PRIVATE -g -O3 -inline-level=2 -qmkl=parallel -fopenmp)
    target_link_options(korp PRIVATE -qmkl=parallel -O3)
    set(_korp_name korp)
  else()
    target_compile_options(korp_sas PRIVATE -O3 -g -Wall -Wextra -fmessage-length=0 -fno-omit-frame-pointer)
    target_compile_options(korp PRIVATE -O3 -Wall -Wextra -fmessage-length=0 -fopenmp)
    target_link_options(korp PRIVATE -fopenmp)
    set(_korp_name korp_gcc)
  endif()
  # link order of the old makefile: pdb2 tools sas rt
  target_link_libraries(korp PRIVATE pdb2 tools korp_sas chacon::cli rt)
  set_target_properties(korp PROPERTIES
    OUTPUT_NAME "${_korp_name}"
    RUNTIME_OUTPUT_DIRECTORY "${KORP_BIN_DIR}")
endif()

message(STATUS "KORP: ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}, "
               "build type ${CMAKE_BUILD_TYPE}, chaconlib at ${chaconlib_SOURCE_DIR}, binaries -> ${KORP_BIN_DIR}")
