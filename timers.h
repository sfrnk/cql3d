c
c     timers.h
c     IDs and storage for the wall-clock timers in timers.f.
c     To add a timer: add a kt_ name here, raise ntimers, and give
c     its label in the same position in tmr_names in timers.f.
c
      integer ntimers, ntmrstk
      parameter(ntimers=55, ntmrstk=40)
      integer kt_total
      parameter(kt_total=1)          ! whole run, abchief
      integer kt_init
      parameter(kt_init=2)           ! tdinitl, except the parts below
      integer kt_iniequil
      parameter(kt_iniequil=3)       ! aingeom, micxiniz: equilibrium, flux surfaces
      integer kt_inimesh
      parameter(kt_inimesh=4)        ! micxinit, micxinil, bounce times
      integer kt_inisurf
      parameter(kt_inisurf=5)        ! ainitial, urfsetup for each surface
      integer kt_step
      parameter(kt_step=6)           ! one time step, except the parts below
      integer kt_profil
      parameter(kt_profil=7)         ! profiles, impurity_update
      integer kt_copyf
      parameter(kt_copyf=8)          ! copies of the whole distribution f
      integer kt_achiefn
      parameter(kt_achiefn=9)        ! achiefn(0) and (3), except the parts below
      integer kt_source
      parameter(kt_source=10)        ! sourcee: particle sources, knock-on
      integer kt_cfpmaxw
      parameter(kt_cfpmaxw=11)       ! cfpcoefn/r: setup and Maxwellian background
      integer kt_cfpleg
      parameter(kt_cfpleg=12)        ! cfpleg: Legendre moments of f
      integer kt_cfpint
      parameter(kt_cfpint=13)        ! cfpcoefn/r: velocity integrals, potentials
      integer kt_cfpsumm
      parameter(kt_cfpsumm=14)       ! cfpcoefn/r: sum over Legendre order
      integer kt_cfpbavg
      parameter(kt_cfpbavg=15)       ! cfpcoefn/r: scaling and bounce average
      integer kt_impavnc
      parameter(kt_impavnc=16)       ! impavnc0, except the parts below
      integer kt_coefstup
      parameter(kt_coefstup=17)      ! coefstup in impavnc0: collect coefficients
      integer kt_coefmid
      parameter(kt_coefmid=18)       ! coefmid*, coefwt* in impavnc0
      integer kt_assemble
      parameter(kt_assemble=19)      ! impavnc0: matrix and right-hand side
      integer kt_dgbtrf
      parameter(kt_dgbtrf=20)        ! banded LU factorization
      integer kt_dgbtrs
      parameter(kt_dgbtrs=21)        ! banded triangular solves
      integer kt_ilut
      parameter(kt_ilut=22)          ! incomplete LU for GMRES
      integer kt_gmres
      parameter(kt_gmres=23)         ! pgmres
      integer kt_unpack
      parameter(kt_unpack=24)        ! impavnc0: copy solution to f
      integer kt_tdtranspn
      parameter(kt_tdtranspn=25)     ! radial transport matrix for it3drv
      integer kt_ampfsoln
      parameter(kt_ampfsoln=26)      ! Ampere-Faraday field solution
      integer kt_frstup
      parameter(kt_frstup=27)        ! frnfreya, except the parts below
      integer kt_freya
      parameter(kt_freya=28)         ! freya: beam deposition
      integer kt_freyasou
      parameter(kt_freyasou=29)      ! freyasou: beam source on the FP mesh
      integer kt_urfchief
      parameter(kt_urfchief=30)      ! urfchief, except the parts below
      integer kt_urfread
      parameter(kt_urfread=31)       ! urfread, urffflx, urfbes: ray data, tables
      integer kt_urfpack
      parameter(kt_urfpack=32)       ! urfpack: resonance regions of ray elements
      integer kt_urfdamp0
      parameter(kt_urfdamp0=33)      ! urfdamp0, except the parts below
      integer kt_urfdamp1
      parameter(kt_urfdamp1=34)      ! urfdamp1: ray damping
      integer kt_urfdamp2
      parameter(kt_urfdamp2=35)      ! urfdamp2: ray damping
      integer kt_urfb0
      parameter(kt_urfb0=36)         ! urfb0: quasilinear coefficients
      integer kt_diagscal
      parameter(kt_diagscal=37)      ! rescale f after the solve
      integer kt_diagcoef
      parameter(kt_diagcoef=38)      ! coefficients computed again for diagnostics
      integer kt_diagimpd
      parameter(kt_diagimpd=39)      ! diagimpd, diagentr: power balance
      integer kt_diagnde
      parameter(kt_diagnde=40)       ! achiefn(1): density, energy, currents
      integer kt_efiter
      parameter(kt_efiter=41)        ! eflditer: electric field iteration
      integer kt_tdtransp
      parameter(kt_tdtransp=42)      ! radial transport by splitting
      integer kt_wptrans
      parameter(kt_wptrans=43)       ! CQLP parallel transport, wpelecf
      integer kt_diagtr
      parameter(kt_diagtr=44)        ! diagnostics after transport
      integer kt_fusion
      parameter(kt_fusion=45)        ! sigv: fusion rates
      integer kt_sxr
      parameter(kt_sxr=46)           ! tdsxray: soft X-ray diagnostic
      integer kt_npa
      parameter(kt_npa=47)           ! tdnpadiag: neutral particle diagnostic
      integer kt_plots
      parameter(kt_plots=48)         ! PGPLOT output
      integer kt_output
      parameter(kt_output=49)        ! tdoutput, dskout, f4dwrite and similar
      integer kt_netcdf
      parameter(kt_netcdf=50)        ! netCDF output
      integer kt_mpibcast
      parameter(kt_mpibcast=51)      ! MPI broadcasts
      integer kt_mpisend
      parameter(kt_mpisend=52)       ! MPI send, with packing
      integer kt_mpirecv
      parameter(kt_mpirecv=53)       ! MPI receive on rank 0, with waiting
      integer kt_mpibarr
      parameter(kt_mpibarr=54)       ! MPI barriers (load imbalance)
      integer kt_lusymb
      parameter(kt_lusymb=55)        ! sparse LU: ordering, once per surface
c     tmr_excl, tmr_incl: seconds without/with nested timers.
c     tmr_flop: floating-point operations reported by tmr_flops.
      integer*8 ktmr_tick(ntmrstk), ktmr_last, ktmr_rate
      integer ktmr_stk(ntmrstk), ktmr_deep, ktmr_bad
      real*8 tmr_excl(ntimers), tmr_incl(ntimers)
      real*8 tmr_flop(ntimers), tmr_ncal(ntimers)
      common /tmrcom/ tmr_excl, tmr_incl, tmr_flop, tmr_ncal,
     +  ktmr_tick, ktmr_last, ktmr_rate, ktmr_stk, ktmr_deep, ktmr_bad
