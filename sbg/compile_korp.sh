#!/bin/bash
# Compile KORP (korpe + pdbtool) with CMake.
#
# This replaces the old loop over the Eclipse CDT Release_* makefile
# directories, which no longer exist. The build definition now lives in
# sbg/CMakeLists.txt (the repo-root CMakeLists.txt just adds sbg/).
#
# Usage:
#   ./compile_korp.sh                  # GNU/g++ build (old Release_gcc) -> sbg/bin/korpe_gcc
#   ./compile_korp.sh -DKORP_INTEL=ON  # Intel oneAPI icpx build (old Release_intel) -> sbg/bin/korpe
#   KORP_BUILD_DIR=/path/to/build ./compile_korp.sh   # choose the build directory
#
# Extra arguments are passed through to `cmake` at configure time.
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
BUILD_DIR="${KORP_BUILD_DIR:-$HERE/../build}"

# Honour a -DKORP_BIN_DIR=... pass-through for the final message.
BIN_DIR="$HERE/bin"
for arg in "$@"; do
  case "$arg" in
    -DKORP_BIN_DIR=*) BIN_DIR="${arg#-DKORP_BIN_DIR=}" ;;
  esac
done

echo "COMPILING KORP (CMake build)"
cmake -S "$HERE/.." -B "$BUILD_DIR" "$@"
cmake --build "$BUILD_DIR" -j"$(nproc)"
echo
echo "Executables: $BIN_DIR/   (korpe_gcc, pdbtool_gcc)"
echo "Libraries:   $BUILD_DIR/lib/"
