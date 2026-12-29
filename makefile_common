# Source list and build rules shared by all makefiles. Not used directly; run
#   make -j8 -f makefile_gfortran64.Ubuntu      serial, gfortran
#   make -j8 -f makefile_mpi.wsl_gfortran       MPI, WSL2/Ubuntu, gfortran
#   make -j8 -f makefile_mpi.wsl_intel          MPI, WSL2/Ubuntu, Intel ifx
#   make -j8 -f makefile_mpi_gnu.perl           MPI, Perlmutter (NERSC), GNU
#   make -j8 -f makefile_mpi_intel.perl         MPI, Perlmutter (NERSC), Intel
#
# Options on the command line, for any of them:
#   DEBUG=1            bounds checks and no optimization; separate objects and
#                      executable (name ending in _debug)
#   BLAS=              see below
#   OPENMP=0           without threads (default 1 with MPI, 0 for the serial version)
#   clean              remove the objects and the executable
#
# The including makefile sets NAME, OBJDIR, MPI (yes or no), COMPILER, CSPECIAL,
# OPTIMIZE, DEBUGFLAGS and, if needed, BLAS, INCLUDE, NETCDF,
# LDSPECIAL and EXTRALIBS.
#
# MPI=yes takes mpi_m.f90, and MPI=no the serial version of this module,
# mpi_none.f90. Objects go in OBJDIR, so different builds do not mix.

SHELL     = /bin/sh
PYTHON    = python3

ifeq ($(filter yes no,$(MPI)),)
$(error The makefile must set MPI to yes or no)
endif
MPISRC    = $(if $(filter yes,$(MPI)),mpi_m.f90,mpi_none.f90)
ifeq ($(DEBUG),1)
NAME     := $(NAME)_debug
OBJDIR   := $(OBJDIR)_debug
OPTIMIZE  = $(DEBUGFLAGS)
endif

# Threads, see threads_m.f90. Run "make clean" when changing it.
OPENMP   ?= $(if $(filter yes,$(MPI)),1,0)
OMPFLAG   = $(if $(filter 1,$(OPENMP)),$(if $(findstring real-size,$(CSPECIAL)),-qopenmp,-fopenmp))

ifneq ($(MAKECMDGOALS),clean)
ifeq ($(shell command -v $(COMPILER) 2>/dev/null),)
$(error $(COMPILER) not found. See the notes at the top of $(firstword $(MAKEFILE_LIST)))
endif
endif

# BLAS and LAPACK. Run "make clean" when changing it.
#   openblas    tuned; sudo apt install libopenblas-dev
#   aocl        from AMD, for AMD processors, in AOCLROOT: run ./build_aocl.sh
#   mkl         Intel MKL, in MKLROOT
#   system      whatever the compiler links by itself, such as LibSci with ftn
#   reference   r8blas.f, included here; no library needed, but 5-50 times
#               slower for matrix products
BLAS     ?= openblas
MKLROOT  ?= /opt/intel/oneapi/mkl/latest
AOCLROOT ?= $(HOME)/opt/aocl/6.0.0
ifeq ($(BLAS),openblas)
BLASSRC   = blas_openblas.f90
BLASLIB   = -lopenblas
else ifeq ($(BLAS),aocl)
BLASSRC   = blas_system.f90
# Only libflame uses libaoclutils; without no-as-needed it is not found at run time.
BLASLIB   = -L$(AOCLROOT)/lib -Wl,-rpath,$(AOCLROOT)/lib -lflame -lblis \
	-Wl,--push-state,--no-as-needed -laoclutils -Wl,--pop-state
ifneq ($(MAKECMDGOALS),clean)
ifeq ($(and $(wildcard $(AOCLROOT)/lib/libblis.so),$(wildcard $(AOCLROOT)/lib/libflame.so)),)
$(error BLAS=aocl: no libblis.so and libflame.so in $(AOCLROOT)/lib. Run ./build_aocl.sh, or set AOCLROOT)
endif
endif
else ifeq ($(BLAS),mkl)
BLASSRC   = blas_system.f90
# ifx has another convention for some arguments than gfortran
BLASLIB   = -L$(MKLROOT)/lib -Wl,-rpath,$(MKLROOT)/lib \
	-lmkl_$(if $(findstring real-size,$(CSPECIAL)),intel,gf)_lp64 \
	-lmkl_sequential -lmkl_core -lpthread -lm -ldl
else ifeq ($(BLAS),system)
BLASSRC   = blas_system.f90
BLASLIB   =
else ifeq ($(BLAS),reference)
BLASSRC   = r8blas.f
BLASLIB   =
else
$(error BLAS must be openblas, aocl, mkl, system or reference)
endif

# A new file must be added here. The .f files are libraries by others, left in
# fixed form; the code itself is free-form .f90. The *_m.f90 files are modules
# with the shared data.
SOURCES  = param_m.f90  const_m.f90  input_m.f90  mesh_m.f90  species_m.f90  \
	surf_m.f90  adc_m.f90  ampf_m.f90  cqlp_m.f90  diag_m.f90  dist_m.f90  \
	equil_m.f90  fpcoef_m.f90  fr_input_m.f90  fr_m.f90  freya_m.f90  \
	impur_m.f90  $(MPISRC)  plot_m.f90  sigma_m.f90  solver_m.f90  it3dlu_m.f90 \
	error_m.f90  source_m.f90  sxr_m.f90  threads_m.f90  timers_m.f90  trans_m.f90  urf_m.f90  work_m.f90  \
	adcbrm.f90  adcdo.f90  adcdrc.f90  adce.f90  adcei.f90  \
	adcerc.f90  adcexc.f90  adcfnm.f90  adcinit.f90  adcout.f90  adcrrc.f90  \
	adcset.f90  adcstd.f90  adctip.f90  adcxxs.f90  \
	a_cqlp.f90  abchief.f90  achiefn.f90  aclear.f90  ainalloc.f90  \
	aindflt.f90  aindflt1.f90 aindfpa.f90  aingeom.f90  ainitial.f90   \
	ainpla.f90  \
	ainsetpa.f90  ainsetva.f90  ainspec.f90  ainvnorm.f90 ampfar.f90 \
	aminmx.f90 bavdens.f90  bavgmax.f90  baviorbt.f90   \
	bcast.f90  bsl.f90  bsu.f90  cfpcoefc.f90  cfpcoefn.f90  \
	cfpcoefr.f90  cfpgamma.f90  cfpleg.f90 cfpsumlm.f90     \
	cfpmodbe.f90  cfpsymt.f90  coefefad.f90  coefefld.f90  coefegad.f90  \
	coeffpad.f90  coefload.f90  coefmidt.f90  coefmidv.f90   \
	coefrfad.f90  coefstup.f90  coefsyad.f90  coefwti.f90  \
	coefwtj.f90  diag.f90  diagcfac.f90   \
	diagdens.f90  diagdenz.f90  diagentr.f90  diagescl.f90  diaggnde.f90  \
	diaggnde2.f90  diagimpd.f90  diagscal.f90  diagxswt.f90   \
	diagxswx.f90  dsk_gr.f90 dskout.f90  efield.f90  eflditer.f90 eqalloc.f90   \
	eqcoord.f90  eqelpse.f90  eqflxavg.f90  eqfn.f90  \
	eqfndpsi.f90  eqfpsi.f90   \
	eqindflt.f90  eqinitl.f90  eqjac.f90  eqonovrp.f90  \
	eqorbit.f90  eqrhopsi.f90  eqrhs.f90   \
	eqtopeol.f90  equilib.f90  eqvolpsi.f90  \
	exlin.f90  exsweep.f90  exsweept.f90   \
	exsweepx.f90  finit.f90  firstdrv.f90  fle.f90 flxfn.f90  \
	freya.f90  freyasou.f90    \
	frinitl.f90  frinitz.f90  frnfreya.f90  \
	frset.f90 frsmooth.f90  frsplft.f90   \
	frstup.f90  frsubs.f90  \
	impavnc0.f90  impchk.f90  impnorm.f90  it3dcrs.f90 it3dlu.f90 \
	lookup.f90  losscone.f90  lossegy.f90  lossorbm.f90  \
	losstor.f90  micgetr.f90   \
	micgmbnd.f90  micgnbnd.f90  micxinil.f90  micxinim.f90  micxinit.f90  \
	micxiniz.f90  netcdfrf.f90  netcdfrw2.f90 ntdstore.f90   \
	ntloop.f90  ownsurf.f90  pack21.f90  \
	\
	pltfile.f90  \
	\
	\
	profaxis.f90  profiles.f90 prppr.f90   \
	psif.f90  psifp.f90  \
	r8lsode.f  r8subs.f $(BLASSRC) lusp.f90  lu_grid.f90  rdc_multi.f90 rdc_read.f90 restcon.f90 resthks.f90  runaout.f90  \
	restvty.f90  sigalloc.f90  sigmax.f90  sigsetup.f90  \
	sigv5d.f90 sigfn.f90      sigv.f90  \
	soucrit.f90 sounorm.f90  soup.f90  soup0.f90  \
	sourc0.f90  sourcee.f90  sourcef.f90  sourceko.f90 sourcpwr.f90   \
	synchrad.f90  timers.f90  tdbootst.f90 tdboothi.f90  tdchief.f90  tddiag.f90  \
	tddsig.f90  tdeqdsk.f90  tdfinterp.f90  tdinitl.f90  tdinlegw.f90  \
	tdinterp.f90  tdnflxs.f90  tdnpa.f90  tdnpadiag.f90  tdnpa0.f90  \
	tdnpalam.f90  tdnpabscs.f90  tdoutput.f90   \
	tdpro.f90  \
	tdreadf.f90  tdrmshst.f90  tdsetnpa.f90  tdsetsxr.f90   \
	tdstin.f90  tdsxr.f90  tdsxr0.f90  tdsxray.f90  \
	tdtloop.f90  tdtoarad.f90   \
	tdtoaray.f90  tdtraloc.f90  tdtransp.f90  tdtranspn.f90  tdtravct.f90  \
	tdtrchk.f90  tdtrchkd.f90  tdtrcon.f90   \
	tdtrdfus.f90  tdtrfcop.f90  tdtrflg.f90  tdtrflx.f90  \
	tdtrmuy.f90  tdtrrsou.f90  tdtrrtov.f90   \
	tdtrrtov2.f90  tdtrsavf.f90  tdtrsweep.f90  tdtrsym.f90  tdtrvint.f90  \
	tdtrvsou.f90  tdtrvtor.f90  tdtrvtor2.f90   \
	tdtrvtor3.f90  tdtrwtl.f90  tdtry.f90  tdtscinp.f90  tdtscout.f90  \
	tdxin13d.f90   \
	tdxin23d.f90  tdxin33d.f90  tdxinitl.f90  urfalloc.f90  \
	urfavg.f90  urfb0.f90  urfbes.f90   \
	urfchief.f90  urfdamp0.f90  urfdamp1.f90  \
	urfdamp2.f90  urfdampa.f90 urfedge.f90   \
	urffflx.f90  urfindfl.f90  urfinitl.f90  urfmidv.f90  \
	urfpack.f90  urfpackm.f90  urfrays.f90  urfread.f90   \
	urfread_.f90  urfsetup.f90  urfwrite.f90  urfwrite_.f90  \
	urfwr0.f90  urfwr0c.f90 \
	vlf.f90 vlfalloc.f90 vlfsetup.f90 vlh.f90  vlhd.f90  \
	wpalloc.f90  wparsou.f90  wpavg.f90  wpbdry.f90  \
	wpcheck.f90  wpchgdy.f90 wpelecf.f90   \
	wpinitl.f90  wploweq.f90  wpsavf.f90  wptrafx.f90  wptramu.f90  \
	wptrmuy.f90  wpvptb.f90  wpmshchk.f90 workalloc.f90 \
	zcunix.f  zfreya.f90    znonsym.f

OBJECTS   = $(patsubst %.f,$(OBJDIR)/%.o,$(SOURCES:%.f90=%.f))

# -I. finds the headers from OBJDIR; /usr/include has netcdf.inc.
INCLUDE  ?= -I. -I/usr/include
NETCDF   ?= -lnetcdff -lnetcdf
LIBS      = $(NETCDF) $(BLASLIB) $(EXTRALIBS)
# Module files go with the objects, so that builds do not mix them up.
MODDIR    = $(if $(findstring real-size,$(CSPECIAL)),-module ,-J)$(OBJDIR)
COMPILE   = $(COMPILER) -c $(CSPECIAL) $(OMPFLAG) $(OPTIMIZE) $(INCLUDE) $(MODDIR)
LOAD      = $(COMPILER) -o $(NAME) $(OMPFLAG) $(LDSPECIAL)

.SUFFIXES:
.DELETE_ON_ERROR:

$(NAME): $(OBJECTS)
	$(LOAD) $(OBJECTS) $(LIBS)

$(OBJDIR)/%.o: %.f | $(OBJDIR)
	$(COMPILE) $< -o $@

$(OBJDIR)/%.o: %.f90 | $(OBJDIR)
	$(COMPILE) $< -o $@

# Optimization above -O1 has broken the construction of the adas_dir file names
# in zfreya.f90 (BH180825).
ifneq ($(DEBUG),1)
$(OBJDIR)/zfreya.o: OPTIMIZE = -O1
endif

# The order of compilation: modules before the files that use them.
$(OBJDIR)/depend.mk: moddep.py makefile_common $(SOURCES) | $(OBJDIR)
	$(PYTHON) moddep.py $(OBJDIR) $(SOURCES) > $@
ifneq ($(MAKECMDGOALS),clean)
include $(OBJDIR)/depend.mk
endif

$(OBJDIR):
	mkdir -p $@

.PHONY: clean
clean:
	rm -rf $(OBJDIR) $(NAME)
