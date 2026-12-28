module achiefn_mod
  use cfpcoefc_mod, only: cfpcoefc
  use cfpgamma_mod, only: cfpgamma
  use diag_mod, only: diag
  use diaggnde_mod, only: diaggnde
  use dskout_mod, only: dskout
  use efield_mod, only: efield
  use exsweep_mod, only: exsweep
  use finit_mod, only: finit
  use impavnc0_mod, only: impavnc0
  use netcdfrw2_mod, only: netcdfmain
  use ntdstore_mod, only: ntdstore
  use ntloop_mod, only: ntloop
  use pltmain_mod, only: pltmain
  use pltrun_mod, only: pltrun
  use restvty_mod, only: restvty
  use sourcee_mod, only: sourcee
  use tdoutput_mod, only: tdoutput
  implicit none
  private
  public :: achiefn

contains

subroutine achiefn(kopt)
  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use mpi_m
  use plot_m
  use timers_m
  use trans_m
  integer :: kopt
  integer :: i
  real(dp) :: zdttot
  save

!..................................................................
!     kopt=0: This routine advances the  equations in momemtum space
!             over time-step n (or if cqlpmod.eq.'disabled',
!             transp='enabled',soln_method.eq.'it3drv', then only
!             calc coeffs until at last flux surface.
!     kopt=1: Compute plasma density and energy transfer
!             based on new f (after solution is obtained);
!             when kopt=1, impavnc0 is not called.
!     kopt=3: Calculate h and g functions, for time-advancing of electric
!             field according to Ampere-Faraday equations.
!             Iteration on Kupfer's g and h functions is used in
!             obtaining the implicit toroidal electric field.
!             BH131104, with help from YuP.
!
!..................................................................

  character(80) :: cptline
  integer :: getpid
  real(dp) :: cputime

  if (kopt == 0) then

!..................................................
!     bring background profiles up to time step n
!..................................................

!.....................................................................
!     compute electric field either according to direct specification,
!     or to maintain a target toroidal current.
!.....................................................................
    if(ampfmod /= "enabled") call efield
       !YuP[2019-10-29]With ampfmod='enabled', we could skip calling efield.
       !Presently it is called, but has no effect on value of elecfld()
       !because of eoved=0.0 setting (see efield.f, Line~22 and 180).
       !But: Need to be sure to set eoved=0.0 (with efswtch="method1")
       !in cqlinput. For safety, added if(ampfmod.ne."enabled") condition.

      ! Start time advancement:
    if(nefiter == 1) then
      n=n+1
      n_(l_)=n ! new time-step for this flux surface
      ! for 2-d (v_par,v_perp) calculation ntloop controls
      ! end of run or restart.
      ! Also updates time.
      call ntloop
    endif

!..................................................
!     determine coulomb log...
!..................................................
    if(nefiter == 1) call cfpgamma

!....................................................
!     Apply additional preloading to f, if n=nfpld
!     (If only initial loading is used, then nfpld=0)
!....................................................
    if (n == nfpld .and. nefiter == 1) then
      call finit ! Note: at n=0 finit is called from ainitial.
    endif          ! First call to achiefn is with n=0, then advanced.

    if (lown_) then ! this MPI rank does surface l_, see ownsurf.f
    !YuP[2020-02-06] Moved call_sourcee into MPI (at each ll index)
    !Determine particle sources...
!YuP[2020-02-11] no need in n.ne.1   if (n.ne.1 .and. nefiter.eq.1) call sourcee
      if (nefiter == 1) then
        call tmr_start(kt_source)
        if (l_ == lmdpln_) call sourcee !after[2022-02-11]
        call tmr_stop(kt_source)
      endif
      ! Note: at n=0 sourcee is called from ainitial
      ! First call to achiefn is with n=0, then advanced in tdchief.
      !generate collisional F.P. coefficients...
      call tmr_start(kt_cfpmaxw)
      call cfpcoefc ! time-consuming calculations
      call tmr_stop(kt_cfpmaxw)
      !call implicit time advancement routine if implct.eq."enabled"
      call tmr_start(kt_impavnc)
      if (implct == "enabled") call impavnc0(kopt)
      call tmr_stop(kt_impavnc)
!...........................................................
!     call splitting time advancement if implct = "disabled"
!...........................................................
      call tmr_start(kt_impavnc)
      if (implct /= "enabled") call exsweep
      call tmr_stop(kt_impavnc)
    endif ! lown_

    go to 999 !-> return/end

  endif ! kopt=0

!..................................................................
!     Simultaneous FP and Ampere-Faraday Eqns solution, kopt=3
!     Following above coding for kopt=0.
!..................................................................
  if (kopt == 3) then
    n=n+1  ! n is used by logics in cfpcoefn, impavnc0, etc.
    zdttot=one
    if (adimeth == "enabled" .and. transp == "enabled" &
         .and. n >= nonadi) zdttot=2.0
    timet=timet+zdttot*dtreff
   ! n and time are not really updated yet -
   ! n and time are updated after n_ and time_ are updated.
!BH131107:  NEED to check this n=0 issue.

   !YuP[2020-11-15] Moved calls to cfpgamma and finit out of MPIWORKER,
   ! and added it_ampf.eq.1 condition (= reuse values from 1st iteration)
    if (it_ampf == 1) call cfpgamma  !determine coulomb log...   But called 6 lines above?
    ! Apply additional preloading to f, if n=nfpld
    ! (If only initial loading is used, then nfpld=0)
    if (n == nfpld .and. it_ampf == 1) then
      call finit
    endif
    ! Note: at n=0 finit is called from ainitial.
    ! First call to achiefn is with n=0, then advanced.

    if (lown_) then ! this MPI rank does surface l_, see ownsurf.f

!YuP[2020-02-11] no need in n.ne.1  if (n.ne.1 .and.(it_ampf.eq.1)) call sourcee !determine particle sources..(sourceko)
      call tmr_start(kt_source)
      if (it_ampf == 1) call sourcee !determine particle sources..(sourceko)
      call tmr_stop(kt_source)
        !YuP[2020-01] Added (it_ampf.eq.1): Reuse sources from 1st iteration.
        ! Note: at n=0 sourcee is called from ainitial
        ! First call to achiefn is with n=0, then advanced in tdchief.
        ! MPI is in ll index.
        !collisional F.P. coefficients:
      call tmr_start(kt_cfpmaxw)
      if (it_ampf == 1) call cfpcoefc ! time-consuming calculations
      call tmr_stop(kt_cfpmaxw)
        !YuP[2020-01] Added (it_ampf.eq.1): Reuse coll.coeffs from 1st iteration.
        !call implicit time advancement:
      call tmr_start(kt_impavnc)
      if (implct == "enabled") call impavnc0(kopt) ! kopt=3
      call tmr_stop(kt_impavnc)
    endif ! lown_
  endif  !On kopt.eq.3

  if (kopt == 1) then
!..................................................
!     Compute plasma energy and density and energy transfer
!     rate terms...
!     Diagnostics ONLY COMPUTED for cases where transport
!     is not considered (transp="disabled")
!..................................................

!YuP/was      if (transp.eq."disabled" .or.
!YuP/was     +  (cqlpmod.eq."enabled".and.n.ge.nontran)) then
    if (transp == "disabled") then
      !YuP[2021-03-12]Why special treatment of CQLP here?
      !The problem is : In CQLP, when transp='enable',
      !subr.ntdstore is called twice - here and in tdchief[line~1003].
      !Then, nch(l_)=nch(l_)+1 in ntdstore is advanced at double pace.
      !Commenting  .or.(cqlpmod.eq."enabled".and.n.ge.nontran)
      call diaggnde
!..................................................
!     Compute plasma resistivity for electron runs..
!..................................................
      call restvty
!..................................................
!     Compute various diagnostics...
!..................................................
      call diag
!..................................................
!     Obtain data for time dependent plots
!..................................................
      call ntdstore
    endif  !On transp.eq."disabled" ....

!..................................................
!     plotting logic for 2-D (v-theta) code...
!..................................................
    iplot=0  !Index for nonzero values of increasing nplot(1:nplota)
    nplott=0 !Total nplot(i).ge.0 and .le.nstop
    do i=1,nplota
      if (nplot(i) >= 0 .and. nplot(i) <= nstop) &
          nplott=nplott+1 !YuP:could do this counting in ainsetva?
    enddo
    if (noplots /= "enabled1") then
      do i=1,nplott
        if(n == nplot(i)) then
          iplot=i
          tplot(i)=timet ! to be printed in plots (sub.pltrun)
        endif
      enddo
    endif

    !YuP was: if (lrzmax.eq.1) then
    if (lrzmax == 1 .and.(cqlpmod /= "enabled") ) then
       !YuP[2021-02-26] added (cqlpmod.ne."enabled")
      call tmr_start(kt_output)
      if (n == nstop .or. iplot /= 0) call tdoutput(2) !here: lrzmax=1
      call tmr_stop(kt_output)
      call tmr_start(kt_plots)
      if (n == nstop .or. iplot /= 0) call pltmain !here: lrzmax=1
      call tmr_stop(kt_plots)
      if (n == nstop.and.pltra == "enabled") then
        call tmr_start(kt_plots)
        call pltrun  !here: lrzmax=1
        call tmr_stop(kt_plots)
      endif
      if(n == nstop) then
        call tmr_start(kt_output)
        call dskout(l_)
        call tmr_stop(kt_output)
        call pgend
        call cpu_time(cputime)
        if (lserial) write (*,*) 'achiefn/lrzmax=1: CPU time (seconds)', cputime
        if (ichkpnt /= "disabled") then
          write(cptline,100) i,ichkpnt
100       format("chkpnt -p ",i5," -f ",a8)
          if (lserial) print *,cptline
        endif
      endif ! n.eq.nstop
    endif ! lrzmax=1

!..................................................
!     plotting (and netcdf store) logic for 3-D code ..
!     Used if transp="disabled".
!..................................................
    if (transp == "disabled" .and. noplots /= "enabled1") then
      if ((lrzmax > 1).or.(cqlpmod == "enabled")) then
      !YuP[2021-03-03] added .or.(cqlpmod.eq."enabled")
      !For CQLP, lrzmax is set to 1, but ls (where FPE is solved) is not 1
        if (n >= nstop) then
          call tmr_start(kt_plots)
          call pltmain !here:(lrzmax.gt.1)or(cqlpmod.eq."enabled"), nstop
          call tmr_stop(kt_plots)
          call tmr_start(kt_netcdf)
          call netcdfmain
          call tmr_stop(kt_netcdf)
          go to 999 !-> return/end
        endif
        if (iplot /= 0) then ! iplot>0 when n=nplot(i) for some i
          call tmr_start(kt_plots)
          call pltmain !here (lrzmax.gt.1)or(cqlpmod.eq."enabled"), n<nstop
          call tmr_stop(kt_plots)
        endif
      endif
    endif

    go to 999 !-> return/end

  endif ! if kopt=1

999 return

end subroutine achiefn

end module achiefn_mod
