#!/bin/sh
# Builds OpenBLAS for BUILD=perlmutter-gnu, see make/perlmutter-gnu.mk.
#   make/build_openblas.sh [DIRECTORY]      default: ~/opt/openblas/0.3.34
# Needs git, gcc and gfortran, but no sudo. JOBS=n: number of compilations at a time,
# default 8. With JOBS=64 on a compute node it takes 1.5 minutes. OPENBLAS_SRC=dir: use the sources in dir. The work is done in TMPDIR or /tmp:
# not on scratch, where many small files are slow.
#
# USE_THREAD=0: a call uses one thread. USE_LOCKING=1: but several threads may call it at
# the same time, as those of CQL3D do, each for another flux surface. Without this, results
# can be wrong. TARGET=ZEN is also right for the EPYC 7763 (Zen 3) of Perlmutter.
set -eu
VERSION=0.3.34
PREFIX=${1:-$HOME/opt/openblas/$VERSION}
JOBS=${JOBS:-8}
mkdir -p "$PREFIX"
PREFIX=$(cd "$PREFIX" && pwd)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
SRC=${OPENBLAS_SRC:-https://github.com/OpenMathLib/OpenBLAS.git}
case $SRC in /*) SRC=file://$SRC;; esac
git -c advice.detachedHead=false clone -q --depth 1 -b v$VERSION "$SRC" "$WORK/OpenBLAS"
cd "$WORK/OpenBLAS"
OPTIONS="TARGET=ZEN USE_THREAD=0 USE_LOCKING=1 CC=gcc FC=gfortran"
for step in "libs netlib shared" "PREFIX=$PREFIX install"; do
  # shellcheck disable=SC2086
  make -j"$JOBS" $OPTIONS $step > make.log 2>&1 || { tail -n 40 make.log; echo "FAILED: make $step"; exit 1; }
done
[ -e "$PREFIX/lib/libopenblas.so" ] || { echo "FAILED: no libopenblas.so in $PREFIX/lib"; exit 1; }
echo "OpenBLAS is in $PREFIX. Build CQL3D with BLAS=openblas OPENBLASROOT=$PREFIX"
