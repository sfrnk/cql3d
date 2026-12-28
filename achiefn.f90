module achiefn_mod
  use cfpcoefc_mod, only: cfpcoefc
  use cfpgamma_mod, only: cfpgamma
  use coefmidt_mod, only: coefmidt
  use coefmidv_mod, only: coefmidv
  use coefstup_mod, only: coefstup
  use coefwti_mod, only: coefwti
  use coefwtj_mod, only: coefwtj
  use diag_mod, only: diag
  use diaggnde_mod, only: diaggnde
  use diagimpd_mod, only: diagimpd
  use diagscal_mod, only: diagscal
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
  public :: achief_diag, achief_power, achief_scale, achief_solve, achief_time

contains

!     The time step for one flux surface, in the order of the calls from
!     tdchief. tdnflxs(ll) must be called before each of them.
!       achief_time    electric field and time, for all surfaces in order
!       achief_solve   sources, coefficients, and the new f
!       achief_scale   scaling of the new f
!       achief_power   power transfer diagnostics
!       achief_diag    density, energy, currents, and plots
!     achief_solve, _scale and _power are for the surfaces which belong to
!     the MPI rank only (ownsurf), and threads call them at the same time
!     for different surfaces: see audit/shared_writes.py.

subroutine achief_time
  use input_m
  use surf_m

!.....................................................................
!     compute electric field either according to direct specification,
!     or to maintain a target toroidal current.
!.....................................................................
  if(ampfmod /= "enabled") call efield
     !YuP[2019-10-29]With ampfmod='enabled', we could skip calling efield.
     !Presently it is called, but has no effect on value of elecfld()
     !because of eoved=0.0 setting (see efield.f90, Line~22 and 180).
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

!....................................................
!     Apply additional preloading to f, if n=nfpld
!     (If only initial loading is used, then nfpld=0)
!     Note: at n=0 finit is called from ainitial.
!     First call here is with n=0, then advanced.
!....................................................
  if (n == nfpld .and. nefiter == 1) then
    call cfpgamma
    call finit
  endif
end subroutine achief_time

subroutine achief_solve(kopt)
!..................................................................
!     kopt=0: This routine advances the  equations in momemtum space
!             over time-step n (or if cqlpmod.eq.'disabled',
!             transp='enabled',soln_method.eq.'it3drv', then only
!             calc coeffs until at last flux surface.
!     kopt=3: Calculate h and g functions, for time-advancing of electric
!             field according to Ampere-Faraday equations.
!             Iteration on Kupfer's g and h functions is used in
!             obtaining the implicit toroidal electric field.
!             BH131104, with help from YuP.
!..................................................................
  use param_m
  use const_m
  use input_m
  use trans_m
  use surf_m
  use timers_m
  integer :: kopt
  real(dp) :: zdttot

  if (kopt == 3) then
    n=n+1  ! n is used by logics in cfpcoefn, impavnc0, etc.
    zdttot=one
    if (adimeth == "enabled" .and. transp == "enabled" &
         .and. n >= nonadi) zdttot=2.0
    timet=timet+zdttot*dtreff
   ! n and time are not really updated yet -
   ! n and time are updated after n_ and time_ are updated.
!BH131107:  NEED to check this n=0 issue.
    !YuP[2020-02] For it_ampf>1: Reuse sources and coll.coeffs from
    !the 1st iteration.
    if (it_ampf == 1) call cfpgamma  !determine coulomb log...
  else
    call cfpgamma  !determine coulomb log...
  endif

  !Determine particle sources... Note: at n=0 sourcee is called from ainitial
  call tmr_start(kt_source)
  if (kopt == 3) then
    if (it_ampf == 1) call sourcee
  else
    if (nefiter == 1 .and. l_ == lmdpln_) call sourcee
  endif
  call tmr_stop(kt_source)
  !generate collisional F.P. coefficients...
  call tmr_start(kt_cfpmaxw)
  if (kopt /= 3 .or. it_ampf == 1) call cfpcoefc ! time-consuming calculations
  call tmr_stop(kt_cfpmaxw)
  call tmr_start(kt_impavnc)
  if (implct == "enabled") then
    call impavnc0(kopt) !implicit time advancement
  elseif (kopt == 0) then
    call exsweep        !splitting time advancement
  endif
  call tmr_stop(kt_impavnc)
end subroutine achief_solve

subroutine achief_scale
!     Re-scale f if needed; compute density gains and losses.
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use equil_m
  use fpcoef_m
  use timers_m
  use param_m, only: dp
  integer :: i, k
  real(dp) :: s, t
  call tmr_start(kt_diagscal)
  do k=1,ngen
     ! For lbdry0='disabled',  Redefine f at v=0 so it is unique:
     ! (For lbdry0='enabled', coeff matrix is set up
     !   to automatically maintain unicity.)
    if (lbdry0 /= "enabled") then !-YuP: moved here from impavnc0
      call dcopy(iyjx2,f(0,0,k,l_),1,fxsp(0,0,k,lfxsp_),1)
      s=0.
      t=0.
      do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
        s=s+vptb(i,lr_)*cynt2(i,l_)
        t=t+vptb(i,lr_)*cynt2(i,l_)*f(i,1,k,l_)
      end do
      do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
        f(i,1,k,l_)=t/s
      end do
    endif
    !YuP-101227: Skip diagnostics here; It is done in achief_power.
    !(to skip, set lbdry(1)='fixed'):
    call diagscal(k) !YuP! renorm f if lbdry(k)=scale/consscal
  enddo ! k
  call tmr_stop(kt_diagscal)
end subroutine achief_scale

subroutine achief_power
!     Power transfer diagnostics: the coefficients are set up again.
  use input_m
  use timers_m
  use work_m
  integer :: k
  call cfpgamma ! Re-calc. Coul.Log for the new distr.func.
  do k=1,ngen  ! Compute density gains and losses, and powers.
    call tmr_start(kt_diagcoef)
    call coefstup(k) ! To define da...df coeffs, gon(i,j), etc
    call coefmidv(da,1)
    call coefmidv(db,2)
    call coefmidv(dc,3)
    call coefmidt(dd,1)
    call coefmidt(de,2)
    call coefmidt(df,3)
    call coefwtj(k)
    call coefwti(k)
    call tmr_stop(kt_diagcoef)
    call tmr_start(kt_diagimpd)
    call diagimpd(k) !->diagentr , get sgain(1:8,k)
    call tmr_stop(kt_diagimpd)
  enddo ! k
end subroutine achief_power

subroutine achief_diag
!     Compute plasma density and energy transfer
!     based on new f (after solution is obtained)
  use input_m
  use surf_m
  use mpi_m
  use plot_m
  use timers_m
  integer :: i
  character(80) :: cptline
  integer :: getpid
  real(dp) :: cputime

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
        return
      endif
      if (iplot /= 0) then ! iplot>0 when n=nplot(i) for some i
        call tmr_start(kt_plots)
        call pltmain !here (lrzmax.gt.1)or(cqlpmod.eq."enabled"), n<nstop
        call tmr_stop(kt_plots)
      endif
    endif
  endif


end subroutine achief_diag

end module achiefn_mod
