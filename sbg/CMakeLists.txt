# ---------------------------------------------------------------------------
# KORP (korpe + pdbtool + rmsd) build definition.
#
# The KORP_USE_ENV_FLAGS / KORP_INTEL options, the environment-flag unset and
# project() live in the repo-root CMakeLists.txt: project() must run in the
# top-level file, before CMake's compiler detection reads $ENV{CXXFLAGS}.
# This file replaces the Eclipse CDT managed-build makefiles (Release_gcc/,
# Release_intel/, Release2_*/ in every src/<module>) and is added through
# add_subdirectory(sbg); always configure from the repo root:
#
#   cmake -S . -B build-gcc                   && cmake --build build-gcc -j  -> sbg/bin/korpe_gcc
#   cmake -S . -B build-intel -DKORP_INTEL=ON && cmake --build build-intel -j -> sbg/bin/korpe
#
# There was no MPI build in the old makefiles, so there is no KORP_MPI option.
# ---------------------------------------------------------------------------
option(KORP_BUILD_PDBTOOL "Also build the pdb tool (src/pdb)" ON)
option(KORP_BUILD_RMSD "Also build the rmsd tool (src/rmsd); needs the TCLAP headers" OFF)
set(KORP_TCLAP_INCLUDE_DIR "" CACHE PATH
    "Directory that contains tclap/CmdLine.h (only used when KORP_BUILD_RMSD=ON)")
set(KORP_BIN_DIR "${CMAKE_CURRENT_SOURCE_DIR}/bin" CACHE PATH
    "Where the executables are written (the old makefiles wrote to sbg/bin)")

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "" FORCE)
endif()

# The optimisation level of every target is spelled out per target below,
# exactly as in the old makefiles. CMake's own Release flags (-O3 -DNDEBUG)
# would add -DNDEBUG, which the old build never defined (it would disable
# asserts), so they are cleared.
set(CMAKE_CXX_FLAGS_RELEASE "")

# Output layout as before: executables in sbg/bin, static libraries in <build>/lib.
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/lib)
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${KORP_BIN_DIR})

set(KORP_SRC ${CMAKE_CURRENT_SOURCE_DIR}/src)

# Old naming: *_gcc for the GNU build, no suffix for the Intel build; it is
# spelled out per target below (OUTPUT_GCC / OUTPUT_INTEL).

# --- helper to define one target -------------------------------------------
#   korp_add(<target> [EXE]
#            SOURCES <paths relative to src/>
#            INCLUDES <absolute -I dirs, in order>
#            GCC_OPTIONS ... INTEL_OPTIONS ...      compile options per toolchain
#            INTEL_LINK_OPTIONS ...                 extra link options (Intel)
#            OUTPUT_GCC <name> OUTPUT_INTEL <name>  file name (libraries: without lib/.a)
#            LIBS ...)                              link line, in order (EXE only)
# Include directories are PRIVATE on purpose: each old module had its own -I
# list, and the executables did not see the library include directories.
function(korp_add target)
  cmake_parse_arguments(A "EXE"
    "OUTPUT_GCC;OUTPUT_INTEL"
    "SOURCES;INCLUDES;GCC_OPTIONS;INTEL_OPTIONS;INTEL_LINK_OPTIONS;LIBS" ${ARGN})

  list(TRANSFORM A_SOURCES PREPEND "${KORP_SRC}/")
  if(A_EXE)
    add_executable(${target} ${A_SOURCES})
  else()
    # The old Intel configs archived with Intel's `xiar`; CMake uses the plain
    # `ar` in every flavor. Archive members are identical either way, so the
    # Intel-specific archiver is deliberately dropped.
    add_library(${target} STATIC ${A_SOURCES})
  endif()

  if(A_INCLUDES)
    target_include_directories(${target} PRIVATE ${A_INCLUDES})
  endif()

  if(KORP_INTEL)
    set(_out "${A_OUTPUT_INTEL}")
    target_compile_options(${target} PRIVATE ${A_INTEL_OPTIONS})
    if(A_INTEL_LINK_OPTIONS)
      target_link_options(${target} PRIVATE ${A_INTEL_LINK_OPTIONS})
    endif()
  else()
    set(_out "${A_OUTPUT_GCC}")
    target_compile_options(${target} PRIVATE ${A_GCC_OPTIONS})
  endif()
  set_target_properties(${target} PROPERTIES OUTPUT_NAME "${_out}")

  if(A_LIBS)
    target_link_libraries(${target} PRIVATE ${A_LIBS})
  endif()
endfunction()

# --- libtools  (old: Release_gcc -> libtools_gcc.a, Release_intel -> libtools.a)
# Note: the old makefiles gave libtools only -I libtools/include (no -I src).
korp_add(korp_tools
  SOURCES libtools/Io.cpp libtools/Memstuff.cpp libtools/Surface.cpp
  INCLUDES ${KORP_SRC}/libtools/include
  GCC_OPTIONS   -O2 -U_FORTIFY_SOURCE -Wall -fmessage-length=0 -fno-omit-frame-pointer
  INTEL_OPTIONS -O3 -inline-level=2
  OUTPUT_GCC tools_gcc OUTPUT_INTEL tools)

# --- libpdb2  (old: libpdb/Release2_gcc -> libpdb2_gcc.a, Release2_intel -> libpdb2.a)
# This is the library the executables link. The other libpdb configuration
# (Release_gcc/Release_intel, -DVOLUME_INCLUDED -> libpdb[_gcc].a) is NOT built:
# it needs libvolume/include/vlvolume.h, which is not part of this repository
# (the old makefile fails with "No such file or directory"), and nothing linked it.
korp_add(korp_pdb2
  SOURCES
    libpdb/Atomo.cpp libpdb/Chain.cpp libpdb/Condition.cpp libpdb/Fragment.cpp
    libpdb/MacroAccess.cpp libpdb/MacroConst.cpp libpdb/MacroInfo.cpp
    libpdb/MacroModif.cpp libpdb/MacroOI.cpp libpdb/MacroS.cpp libpdb/MacroV.cpp
    libpdb/Molecule.cpp libpdb/NAcid.cpp libpdb/Nucleotide.cpp libpdb/Protein.cpp
    libpdb/ResIni.cpp libpdb/Rotamer.cpp libpdb/SMol.cpp libpdb/Segment.cpp
    libpdb/atomoperator.cpp libpdb/container.cpp libpdb/pdbIter.cpp
    libpdb/residue.cpp
  INCLUDES ${KORP_SRC}/libpdb/include ${KORP_SRC}
  GCC_OPTIONS   -O2 -U_FORTIFY_SOURCE -g -Wall -fmessage-length=0 -fpermissive
                -Wno-maybe-uninitialized -Wno-unused-but-set-variable
  INTEL_OPTIONS -g -O3 -inline-level=2
  OUTPUT_GCC pdb2_gcc OUTPUT_INTEL pdb2)

# --- libenergy  (old: libenergy_gcc.a / libenergy.a)
korp_add(korp_energy
  SOURCES libenergy/icosa.cpp libenergy/korpe.cpp libenergy/pd2.cpp
          libenergy/rama.cpp libenergy/tobi.cpp
  INCLUDES ${KORP_SRC}/libenergy/include ${KORP_SRC}
  GCC_OPTIONS   -O3 -Wall -fmessage-length=0 -fpermissive
  INTEL_OPTIONS -g -O3 -inline-level=2
  OUTPUT_GCC energy_gcc OUTPUT_INTEL energy)

# --- korpe  (old: energy/Release_gcc -> bin/korpe_gcc, Release_intel -> bin/korpe)
# Intel: icpc -mkl=parallel (compile and link) becomes icpx -qmkl=parallel.
korp_add(korpe EXE
  SOURCES energy/korpe.cpp
  INCLUDES ${KORP_SRC}
  GCC_OPTIONS   -O3 -g -Wall -fmessage-length=0
  INTEL_OPTIONS -O3 -qmkl=parallel
  INTEL_LINK_OPTIONS -qmkl=parallel
  OUTPUT_GCC korpe_gcc OUTPUT_INTEL korpe
  LIBS korp_energy korp_pdb2 korp_tools rt)

# --- pdb tool  (old: pdb/Release_gcc -> bin/pdbtool_gcc, Release_intel -> bin/pdb)
if(KORP_BUILD_PDBTOOL)
  korp_add(pdbtool EXE
    SOURCES pdb/pdb.cpp
    INCLUDES ${KORP_SRC}
    GCC_OPTIONS   -O2 -g -Wall -fmessage-length=0
    INTEL_OPTIONS -O3 -inline-level=2
    OUTPUT_GCC pdbtool_gcc OUTPUT_INTEL pdb
    LIBS korp_pdb2 korp_tools)
endif()

# --- rmsd tool  (old: rmsd/Release_gcc -> bin/rmsd_gcc, Release_intel -> bin/rmsd)
# rmsd.cpp includes <tclap/CmdLine.h>. The old makefiles expected it at src/tclap
# (includes/tclap -> ../src/tclap is a dangling link), which is not in the repo,
# so the old rmsd build failed. It is therefore OFF by default here.
if(KORP_BUILD_RMSD)
  find_path(KORP_TCLAP_INCLUDE_DIR tclap/CmdLine.h
            HINTS "${KORP_TCLAP_INCLUDE_DIR}" "${KORP_SRC}")
  if(NOT KORP_TCLAP_INCLUDE_DIR)
    message(FATAL_ERROR "KORP_BUILD_RMSD=ON needs the TCLAP headers (tclap/CmdLine.h), which are "
                        "not shipped in this repository. Install them, e.g. "
                        "'sudo apt install libtclap-dev', or point CMake to them with "
                        "-DKORP_TCLAP_INCLUDE_DIR=<dir containing tclap/>, or drop "
                        "-DKORP_BUILD_RMSD=ON.")
  endif()
  korp_add(rmsd EXE
    SOURCES rmsd/rmsd.cpp
    INCLUDES ${KORP_SRC} ${KORP_TCLAP_INCLUDE_DIR}
    GCC_OPTIONS   -O3 -U_FORTIFY_SOURCE -g -Wall -fmessage-length=0 -fpermissive
    INTEL_OPTIONS -g -O3 -inline-level=2
    OUTPUT_GCC rmsd_gcc OUTPUT_INTEL rmsd
    LIBS korp_pdb2 korp_tools)
endif()

message(STATUS "KORP: ${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_VERSION}, "
               "build type ${CMAKE_BUILD_TYPE}, executables -> ${KORP_BIN_DIR}")
