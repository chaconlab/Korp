cmake_minimum_required(VERSION 3.16)

# ---------------------------------------------------------------------------
# KORP — top level.
#
#   cmake -S . -B build                          # GCC, Release (the old default)
#   cmake -S . -B build-intel -DKORP_INTEL=ON    # icpx + MKL
#   cmake --build build -j
#
# The build definition itself (one target per former Eclipse module, with the
# flags copied from that module's subdir.mk) is in sbg/CMakeLists.txt; this
# file holds only what has to run before project().  project() must be called
# here, in the top-level file: CMake only honours a project() call in the
# top-level CMakeLists.txt, otherwise it silently inserts its own on the first
# line, which would run the compiler detection — and read $ENV{CXXFLAGS} —
# before the unset below could take effect.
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

# ---------------------------------------------------------------------------
# Flavors.  KORP_INTEL has to be read before project(), which is where the
# compiler is picked.  There is no KORP_MPI option: the old build never had a
# Release_MPI_* configuration, so Korp has no MPI variant to preserve.
#   KORP_INTEL  OFF (default): the compiler CMake finds (GNU g++), as the old
#                   Release_gcc configs did.
#                   ON: Intel oneAPI icpx + MKL, as the old Release_intel /
#                   Release2_intel configs did (their icpc -mkl=parallel
#                   becomes icpx -qmkl=parallel).
# ---------------------------------------------------------------------------
option(KORP_INTEL "Build with the Intel compiler (icpx) and MKL" OFF)

# Pick icpx unless the caller already selected a compiler whose name ends in
# icpx (CMake pre-seeds CMAKE_CXX_COMPILER with the default, so test the value,
# not just whether it is set).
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

if(KORP_INTEL AND NOT CMAKE_CXX_COMPILER_ID STREQUAL "IntelLLVM")
  message(FATAL_ERROR "KORP_INTEL=ON requires icpx (compiler id IntelLLVM) but CMake is using "
                      "'${CMAKE_CXX_COMPILER}' (${CMAKE_CXX_COMPILER_ID}). Use a fresh build "
                      "directory, or pass -DCMAKE_CXX_COMPILER=<path/to/icpx>.")
endif()

# The build lives in sbg/ (that is where bin/, src/ and includes/ are).
add_subdirectory(sbg)
