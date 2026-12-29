## CQL3D Turbo
##
##   make -j8 cql3d [BUILD=...] [OPTION=...]     build exec/xcql3d_BUILD
##   make test  [BUILD=...] [NP=2] [THREADS=4]   build, run the regression tests in TESTDIR
##                                               and compare with the references
##   make clean [BUILD=...]                      remove the objects and executable of one build
##   make cleanall                               the same for all builds
##
## BUILD   mpi               MPI and threads, gfortran and Open MPI (default)
##         serial            one process, gfortran; gives the reference results
##         intel             MPI and threads, Intel ifx and Intel MPI
##         perlmutter-gnu    MPI and threads, Perlmutter (NERSC)
##         perlmutter-intel
##         Packages, modules and flags of each: make/BUILD.mk
##
## Options
##   DEBUG=1       bounds checks, no optimization: exec/xcql3d_BUILD_debug
##   BLAS=         openblas (default for mpi and intel), reference (default for serial;
##                 slower, needs no library), system (default on Perlmutter), aocl, mkl
##   OPENMP=0      without threads (default: 1 with MPI, 0 for serial)
##   OPTIMIZE=-O2  other optimization flags
##   LTO=0|1       link-time optimization, for BUILD=mpi (default: 1 on AMD processors, else 0)
## After a change of options everything is compiled again.

BUILD    ?= mpi
TESTDIR  ?= $(HOME)/cql3d_tests
NP       ?= 2
THREADS  ?= 4
PYTHON    = python3
SHELL     = /bin/sh
BUILDS    = $(filter-out common,$(basename $(notdir $(wildcard make/*.mk))))

ifeq ($(filter $(BUILD),$(BUILDS)),)
$(error No BUILD=$(BUILD). There are: $(BUILDS))
endif

.PHONY: help cql3d test clean cleanall
help:
	@sed -n 's/^## \{0,1\}//p' Makefile

include make/$(BUILD).mk
include make/common.mk

cql3d: $(EXE)

test: $(EXE)
	$(PYTHON) python/dev/run_cases.py --exe $(EXE) --out $(TESTDIR) \
	  $(if $(filter yes,$(MPI)),--np $(NP) --threads $(THREADS),--jobs 4)
	$(PYTHON) 00_Cql3d_Regression_Tests/check_results.py $(TESTDIR)

clean:
	rm -rf $(OBJDIR) $(EXE)

cleanall:
	rm -rf obj exec/xcql3d_*
