#!/bin/sh
# Builds AMD's BLAS and LAPACK (AOCL) for BLAS=aocl, see makefile_common.
#   ./build_aocl.sh [DIRECTORY]      default: ~/opt/aocl/6.0.0
# Needs git, cmake (3.26 or later), gcc, g++ and python3, but no sudo.
# JOBS=n: number of compilations at a time, default 8.
# AOCL_SRC=dir: use the sources in dir/blis, dir/libflame, dir/aocl-utils.
#
# ENABLE_THREADING=no: a call of the BLAS uses one thread. The threads of CQL3D each
# call it for another flux surface. AMD's guide advises other memory switches for this
# (ENABLE_PBA_POOLS=OFF, ENABLE_SBA_POOLS=OFF, ENABLE_AOCL_ALLOC=ON), but with them
# the sparse LU was up to 20 percent slower, see audit/performance.md.
# "amdzen" has the code for all Zen processors, and takes the right one at run time.
set -eu
VERSION=6.0.0
PREFIX=${1:-$HOME/opt/aocl/$VERSION}
JOBS=${JOBS:-8}
mkdir -p "$PREFIX"
PREFIX=$(cd "$PREFIX" && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
SRC=${AOCL_SRC:-$WORK}

# run NAME COMMAND...: output goes to a file, which is shown if the command fails
run() {
  log=$WORK/$1.log; shift
  "$@" >> "$log" 2>&1 || { tail -n 40 "$log"; echo "FAILED: $*"; exit 1; }
}

# build NAME SOURCE OPTIONS...
build() {
  name=$1; src=$2; shift 2
  echo "$name ..."
  run "$name" cmake -S "$src" -B "$WORK/build_$name" -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++ \
      -DCMAKE_INSTALL_PREFIX="$PREFIX" -DCMAKE_INSTALL_LIBDIR=lib "$@"
  run "$name" cmake --build "$WORK/build_$name" -j "$JOBS"
  run "$name" cmake --install "$WORK/build_$name"
}

for r in blis libflame aocl-utils; do
  [ -d "$SRC/$r" ] || run "git_$r" git clone --depth 1 -b $VERSION https://github.com/amd/$r.git "$SRC/$r"
done

build AOCL-BLAS "$SRC/blis" -DBLIS_CONFIG_FAMILY=amdzen -DENABLE_THREADING=no \
    -DBLAS_INT_SIZE=32 -DENABLE_CBLAS=ON
build AOCL-Utils "$SRC/aocl-utils"
build AOCL-LAPACK "$SRC/libflame" -DENABLE_AMD_FLAGS=ON -DAOCL_ROOT="$PREFIX" \
    -DLIBAOCLUTILS_LIBRARY_PATH="$PREFIX/lib/libaoclutils.so" \
    -DLIBAOCLUTILS_INCLUDE_PATH="$PREFIX/include"

for l in blis flame aoclutils; do
  [ -e "$PREFIX/lib/lib$l.so" ] || { echo "FAILED: no lib$l.so in $PREFIX/lib"; exit 1; }
done
echo "AOCL is in $PREFIX. Build CQL3D with BLAS=aocl AOCLROOT=$PREFIX"
