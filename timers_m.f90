! Wall-clock timers. [SF, 2026-12-27]
!
! Timers nest: time inside an inner timer is counted in the inclusive but not in
! the exclusive time of the outer one, so exclusive times add up to the time of
! kt_total. If code jumps out of a timed block, the next tmr_stop of an outer
! timer also closes the inner one, and the event is counted and reported by
! tmr_report (timers.f90).
module timers_m
  use param_m
  implicit none

  !     To add a timer: add a kt_ name here, raise ntimers, and give
  !     its label in the same position in tmr_names in timers.f90.

  integer, parameter :: ntimers = 63, ntmrstk = 40
  integer, parameter :: kt_total = 1  ! whole run, abchief
  integer, parameter :: kt_init = 2  ! tdinitl, except the parts below
  integer, parameter :: kt_iniequil = 3  ! aingeom, micxiniz: equilibrium, flux surfaces
  integer, parameter :: kt_inimesh = 4  ! micxinit, micxinil, bounce times
  integer, parameter :: kt_inisurf = 5  ! ainitial, urfsetup for each surface
  integer, parameter :: kt_step = 6  ! one time step, except the parts below
  integer, parameter :: kt_profil = 7  ! profiles, impurity_update
  integer, parameter :: kt_copyf = 8  ! copies of the whole distribution f
  integer, parameter :: kt_achiefn = 9  ! achiefn(0) and (3), except the parts below
  integer, parameter :: kt_source = 10  ! sourcee: particle sources, knock-on
  integer, parameter :: kt_cfpmaxw = 11  ! cfpcoefn/r: setup and Maxwellian background
  integer, parameter :: kt_cfpleg = 12  ! cfpleg: Legendre moments of f
  integer, parameter :: kt_cfpint = 13  ! cfpcoefn/r: velocity integrals, potentials
  integer, parameter :: kt_cfpsumm = 14  ! cfpcoefn/r: sum over Legendre order
  integer, parameter :: kt_cfpbavg = 15  ! cfpcoefn/r: scaling and bounce average
  integer, parameter :: kt_impavnc = 16  ! impavnc0, except the parts below
  integer, parameter :: kt_coefstup = 17  ! coefstup in impavnc0: collect coefficients
  integer, parameter :: kt_coefmid = 18  ! coefmid*, coefwt* in impavnc0
  integer, parameter :: kt_assemble = 19  ! impavnc0: matrix and right-hand side
  integer, parameter :: kt_dgbtrf = 20  ! banded LU factorization
  integer, parameter :: kt_dgbtrs = 21  ! banded triangular solves
  integer, parameter :: kt_ilut = 22  ! incomplete LU for GMRES
  integer, parameter :: kt_gmres = 23  ! pgmres, or it3dslv except the parts below
  integer, parameter :: kt_unpack = 24  ! impavnc0: copy solution to f
  integer, parameter :: kt_tdtranspn = 25  ! radial transport matrix for it3drv
  integer, parameter :: kt_ampfsoln = 26  ! Ampere-Faraday field solution
  integer, parameter :: kt_frstup = 27  ! frnfreya, except the parts below
  integer, parameter :: kt_freya = 28  ! freya: beam deposition
  integer, parameter :: kt_freyasou = 29  ! freyasou: beam source on the FP mesh
  integer, parameter :: kt_urfchief = 30  ! urfchief, except the parts below
  integer, parameter :: kt_urfread = 31  ! urfread, urffflx, urfbes: ray data, tables
  integer, parameter :: kt_urfpack = 32  ! urfpack: resonance regions of ray elements
  integer, parameter :: kt_urfdamp0 = 33  ! urfdamp0, except the parts below
  integer, parameter :: kt_urfdamp1 = 34  ! urfdamp1: ray damping
  integer, parameter :: kt_urfdamp2 = 35  ! urfdamp2: ray damping
  integer, parameter :: kt_urfb0 = 36  ! urfb0: quasilinear coefficients
  integer, parameter :: kt_diagscal = 37  ! rescale f after the solve
  integer, parameter :: kt_diagcoef = 38  ! coefficients computed again for diagnostics
  integer, parameter :: kt_diagimpd = 39  ! diagimpd, diagentr: power balance
  integer, parameter :: kt_diagnde = 40  ! achiefn(1): density, energy, currents
  integer, parameter :: kt_efiter = 41  ! eflditer: electric field iteration
  integer, parameter :: kt_tdtransp = 42  ! radial transport by splitting
  integer, parameter :: kt_wptrans = 43  ! CQLP parallel transport, wpelecf
  integer, parameter :: kt_diagtr = 44  ! diagnostics after transport
  integer, parameter :: kt_fusion = 45  ! sigv: fusion rates
  integer, parameter :: kt_sxr = 46  ! tdsxray: soft X-ray diagnostic
  integer, parameter :: kt_npa = 47  ! tdnpadiag: neutral particle diagnostic
  integer, parameter :: kt_plots = 48  ! PGPLOT output
  integer, parameter :: kt_output = 49  ! tdoutput, dskout, f4dwrite and similar
  integer, parameter :: kt_netcdf = 50  ! netCDF output
  integer, parameter :: kt_mpibcast = 51  ! MPI broadcasts
  integer, parameter :: kt_mpisend = 52  ! MPI send, with packing
  integer, parameter :: kt_mpirecv = 53  ! MPI receive on rank 0, with waiting
  integer, parameter :: kt_mpibarr = 54  ! MPI barriers (load imbalance)
  integer, parameter :: kt_lusymb = 55  ! sparse LU: ordering, once per surface
  integer, parameter :: kt_thrwait = 56  ! end of parallel loops, waiting for other threads
  integer, parameter :: kt_alloc = 57  ! ainalloc, ownalloc: allocate and clear arrays
  integer, parameter :: kt_rdcmulti = 58  ! rdc_multi: RF coefficients from files
  integer, parameter :: kt_sigsetup = 59  ! sigsetup: tables for the fusion rates
  integer, parameter :: kt_gmsolve = 60  ! it3dlu: solutions with the LU
  integer, parameter :: kt_gmmat = 61  ! it3dlu: product of matrix and vector
  integer, parameter :: kt_gmortho = 62  ! it3dlu: scalar products, Gram-Schmidt
  integer, parameter :: kt_gmcoar = 63  ! it3dcrs: coarse equations of it3dlu

  !     tmr_excl, tmr_incl: seconds without/with nested timers.
  !     tmr_flop: floating-point operations reported by tmr_flops.
  integer(i8) :: ktmr_tick(ntmrstk), ktmr_last, ktmr_rate
  integer :: ktmr_stk(ntmrstk), ktmr_deep, ktmr_bad
  real(dp) :: tmr_excl(ntimers), tmr_incl(ntimers), tmr_flop(ntimers), &
    tmr_ncal(ntimers)


  ! Each thread has its own timers
  !$omp threadprivate(ktmr_tick, ktmr_last, ktmr_stk, ktmr_deep, ktmr_bad, tmr_excl, &
  !$omp&  tmr_incl, tmr_flop, tmr_ncal)
contains

subroutine tmr_init
!     Called by all threads.
  integer(i8) :: now
  tmr_excl=0.d0
  tmr_incl=0.d0
  tmr_flop=0.d0
  tmr_ncal=0.d0
  ktmr_deep=0
  ktmr_bad=0
  call system_clock(now,ktmr_rate)
  ktmr_last=now
end subroutine tmr_init

subroutine tmr_start(id)
  integer :: id, ko
  integer(i8) :: now, krate
  call system_clock(now,krate)
  if (ktmr_deep > 0) then
    ko=ktmr_stk(ktmr_deep)
    tmr_excl(ko)=tmr_excl(ko)+dble(now-ktmr_last)/dble(krate)
  endif
  if (ktmr_deep >= ntmrstk) stop 'tmr_start: increase ntmrstk'
  ktmr_deep=ktmr_deep+1
  ktmr_stk(ktmr_deep)=id
  ktmr_tick(ktmr_deep)=now
  ktmr_last=now
  tmr_ncal(id)=tmr_ncal(id)+1.d0
end subroutine tmr_start

subroutine tmr_stop(id)
  integer :: id, ko, i, ifound
  integer(i8) :: now, krate
  call system_clock(now,krate)
  ifound=0
  do i=ktmr_deep,1,-1
    if (ktmr_stk(i) == id) then
      ifound=i
      exit
    endif
  enddo
  if (ifound == 0) then  ! never started: ignore, but count it
    ktmr_bad=ktmr_bad+1
    return
  endif
  if (ifound /= ktmr_deep) ktmr_bad=ktmr_bad+1
  ko=ktmr_stk(ktmr_deep)
  tmr_excl(ko)=tmr_excl(ko)+dble(now-ktmr_last)/dble(krate)
  do i=ktmr_deep,ifound,-1
    ko=ktmr_stk(i)
    tmr_incl(ko)=tmr_incl(ko)+dble(now-ktmr_tick(i))/dble(krate)
  enddo
  ktmr_deep=ifound-1
  ktmr_last=now
end subroutine tmr_stop

subroutine tmr_flops(id,flops)
!     Add flops operations to timer id.
  integer :: id
  real(dp) :: flops
  tmr_flop(id)=tmr_flop(id)+flops
end subroutine tmr_flops

subroutine tmr_flops_gbtrf(id,n,kl,ku,ipiv)
!     Operations done by dgbtrf, from the pivots it returned.
  integer :: id, n, kl, ku, ipiv(n), j, ju, km
  real(dp) :: flops
  flops=0.d0
  ju=1
  do j=1,n
    km=min(kl,n-j)
    ju=max(ju,min(ipiv(j)+ku,n))
    flops=flops+dble(km)*(1.d0+2.d0*dble(ju-j))
  enddo
  call tmr_flops(id,flops)
end subroutine tmr_flops_gbtrf

end module timers_m
