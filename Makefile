## CQL3D Turbo
##
##   make -j8 cql3d [BUILD=...] [OPTION=...]     build exec/xcql3d_BUILD
##   make test  [BUILD=...] [NP=2] [THREADS=4]   build, run the regression tests in TESTDIR
##                                               and compare with the references
##   make check [BUILD=...] [NP=2] [THREADS=2]   all tests that end with PASSED or FAILED, and the
##                                               checks of the source; make -k check goes on after
##                                               a failure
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
##                 slower, needs no library), aocl, mkl, system (default for perlmutter-intel)
##   OPENMP=0      without threads (default: 1 with MPI, 0 for serial)
##   OPTIMIZE=-O2  other optimization flags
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

# The other tests need MPI
CHECKS    = $(addprefix check-,source trial terminal error \
	$(if $(filter yes,$(MPI)),freya diffusion tolerance))
.PHONY: help cql3d test check $(CHECKS) clean cleanall
help:
	@sed -n 's/^## \{0,1\}//p' Makefile

include make/$(BUILD).mk
include make/common.mk

cql3d: $(EXE)

test: $(EXE)
	$(PYTHON) python/dev/run_cases.py --exe $(EXE) --out $(TESTDIR) \
	  $(if $(filter yes,$(MPI)),--np $(NP) --threads $(THREADS),--jobs 4)
	$(PYTHON) 00_Cql3d_Regression_Tests/check_results.py $(TESTDIR)

# Each of these uses most of about 20 cores, so they run one after the other, also with -j.
check: $(EXE)
	@$(MAKE) --no-print-directory -j1 $(CHECKS)
	@echo All checks passed

check-source:
	$(PYTHON) python/dev/shared_writes.py
	$(PYTHON) python/dev/error_sites.py
	$(PYTHON) python/dev/check_help.py

check-trial: $(EXE)
	$(PYTHON) python/dev/trial_runs.py --exe $(EXE) --out $(TESTDIR)/trial \
	  $(if $(filter yes,$(MPI)),--np $(NP) --threads 2 --jobs 5,--jobs 10)

check-terminal: check-trial
	$(PYTHON) python/dev/terminal_test.py $(TESTDIR)/trial

check-error: $(EXE)
	$(PYTHON) python/dev/error_test.py --exe $(EXE) --obj $(OBJDIR) --fc $(COMPILER) \
	  $(if $(filter yes,$(MPI)),--np $(NP) --threads 2)

check-freya: $(EXE)
	$(PYTHON) python/dev/freya_test.py --exe $(EXE) --obj $(OBJDIR) --fc $(COMPILER)

check-diffusion check-tolerance: check-%: $(EXE)
	$(PYTHON) python/dev/$*_test.py --exe $(EXE)

clean:
	rm -rf $(OBJDIR) $(EXE)

cleanall:
	rm -rf obj exec/xcql3d_*
