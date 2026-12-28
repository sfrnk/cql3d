module achief1_mod
  use achiefn_mod, only: achief_diag, achief_solve, achief_time
  use ainalloc_mod, only: ainalloc
  use aindflt1_mod, only: aindflt1
  use aindflt_mod, only: aindflt
  use aindfpa_mod, only: ain_transcribe
  use aingeom_mod, only: aingeom
  use ainitial_mod, only: ainitial
  use ainpla_mod, only: ainpla
  use ainsetva_mod, only: ainsetva
  use ainspec_mod, only: ainspec
  use ainvnorm_mod, only: ainvnorm
  use baviorbt_mod, only: baviorbt, baviorbto
  use cfpgamma_mod, only: cfpgamma
  use coefmidt_mod, only: coefmidt
  use coefmidv_mod, only: coefmidv
  use coefstup_mod, only: coefstup
  use coefwti_mod, only: coefwti
  use coefwtj_mod, only: coefwtj
  use diagimpd_mod, only: diagimpd
  use diagscal_mod, only: diagscal
  use eqindflt_mod, only: eqindflt
  use eqinitl_mod, only: eqinitl
  use frinitl_mod, only: frinitl
  use frset_mod, only: frset
  use it3dlu_mod, only: it3dslv
  use micxinil_mod, only: micxinil, micxtab
  use micxinit_mod, only: micxinit
  use micxiniz_mod, only: micxiniz
  use netcdfrw2_mod, only: netcdfrw2
  use ntloop_mod, only: ntloop
  use ownsurf_mod, only: ownalloc
  use pltmain_mod, only: pltmain
  use profiles_mod, only: profiles
  use tdnflxs_mod, only: tdnflxs
  use wploweq_mod, only: wploweq
  implicit none
  private
  public :: achief1

contains

subroutine achief1
  use param_m
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use solver_m
  use trans_m
  use work_m
  use mpi_m
  integer :: i, ieq_tot, k
  real(dp) :: s, t
  save

!..................................................................
!     This routine directs the calculation for lrzmax=1
!..................................................................

!.......................................................................

!..................................................................
!     Set defaults - for main code + "eq" module.
!..................................................................
  call aindflt
  call eqindflt
  call aindflt1

!.....................................................................
!     Read in driver input namelist setup
!.....................................................................
  open(unit=2,file="cqlinput",status="old")
  read(2,setup)
  read(2,trsetup)
  read(2,sousetup)
  read(2,eqsetup)
  read(2,rfsetup)
  close(2)

!..................................................................
!     Call routine which finds electron and ion species indices.
!..................................................................

  call ainspec

!.......................................................................
!     set variables dependent on input variables
!.......................................................................

  call ainsetva(1)

!..................................................................
!     Allocate arrays , if required
!..................................................................

  call ainalloc

!.......................................................................
!     print namelists
!.......................................................................

  if (nmlstout == "enabled") then
    if (lserial) write(6,*)'  In achief1: '
    if (lserial) write(6,setup0)
    if (lserial) write(6,setup)
    if (lserial) write(6,trsetup)
    if (lserial) write(6,sousetup)
    if (lserial) write(6,eqsetup)
    if (lserial) write(6,rfsetup)
  elseif (nmlstout == "trnscrib") then
    if (lserial) write(6,*)'  In achief1: '
    call ain_transcribe("cqlinput")
  else
    if (lserial) write(6,*)
    if (lserial) write(6,*) 'mnemonic = ',mnemonic
    if (lserial) write(6,*)
  endif

!.....................................................................
!     Determine mesh normalization constant vnorm.
!.....................................................................

  call ainvnorm

!.....................................................................
!     Call the initialization routines for the appended modules..
!.....................................................................

  call eqinitl
  call frinitl

  open(unit=2,file="cqlinput",delim='apostrophe',status="old")
  call frset(lrz,noplots,nmlstout,ngen,kfrsou(1:kb))   ! Uses unit 2
  close(2)

!..................................................................
!     Call an initialization routine which determines flux surface
!     geometry and magnetic field structure.
!..................................................................

  call aingeom

!.......................................................................
!     Initialize mesh along magnetic field line
!.......................................................................

  if (cqlpmod == "enabled" .and. numclas == 1 .and. ls == lsmax)then
    lz=lz/2+1
    lsmax=lsmax/2+1
    ls=ls/2+1
  endif

  call micxiniz

  if (cqlpmod == "enabled" .and. numclas == 1 .and. ls == lsmax)then
    lz=2*(lz-1)
    lsmax=2*(lsmax-1)
    ls=2*(ls-1)
    call wploweq
  endif

!.......................................................................
!     Initialize some plasma parameters
!.......................................................................

  call ainpla

!.......................................................................
!     call a routine to determine meshes y, x and related quantities
!.......................................................................

  call micxinit

  ieq_tot=inewjx_(1) ! inewjx_() is defined in micxinit
  ieq_(1)=1 ! Eqn no. at beginning of each flux surface
  ieq_(lrors+1)=ieq_tot ! lrors+1 should be 2 here
  call ownalloc

!     Coefficients along the field line, and bounce times. These calls
!     were missing: runs with lrzmax=1 stopped with zero density.
!     !SF[2026-12-27]
  call tdnflxs(1)
  call micxtab
  call micxinil
  if (taunew == "enabled") then
    call baviorbt
  else
    call baviorbto
  endif

!............................................................
!     call main initialization routine.
!............................................................

  call ainitial

  if (nstop == 0) then
    call pltmain
    if (ioutput(1) >= 2) then !YuP[2020] diagnostic printout
      if (lserial) write(*,*) 'In ACHIEF1, before call pgend'
    endif
    call pgend
    stop 'achief1: nstop=0'
  endif

!..................................................................
!     Initialize main netCDF write, if netcdfnm.ne."disabled"
!..................................................................

  if (netcdfnm /= "disabled") then
    call netcdfrw2(0)
  endif

!.......................................................................
!     Solve equations on the flux surface
!.......................................................................

  call tdnflxs(1)
!     Copy current distribution f into f_
  call dcopy(iyjx2*ngen*lrors,f(0,0,1,1),1,f_(0,0,1,1),1)
!     bring background profiles up to time step n
  if(nefiter == 1) call profiles
  ! Reset time step if (n+1).eq.nondtr1(i). .AND. LRZMAX=1
  do i=1,ndtr1a
    if ((n+1) == nondtr1(i)) then
      dtr=dtr1(i)
      dtreff=dtr
      dttr=dtr*nrstrt
    endif
  enddo
  !-------------------------------------------!
  call achief_time
  if (lown_) call achief_solve(0) ! get solution for new f. !
!-------------------------------------------!
  if (precond == "lu" .and. (soln_method == "it3dv" .or. &
    soln_method == "it3drv")) call it3dslv(1,l1own,l2own,.true.)
  ! Start time advancement:
  if(nefiter == 1) then
    n=n+1
    n_(1)=n ! new time-step for this flux surface
    ! for 2-d (v_par,v_perp) calculation ntloop controls
    ! end of run or restart.
    ! Also updates time.
    call ntloop
  endif

  call tdnflxs(1)
  call cfpgamma ! Re-calc. Coul.Log for the new distr.func.
  do k=1,ngen  ! Compute density gains and losses, and powers.
     ! For lbdry0='disabled',  Redefine f at v=0 so it is unique:
     ! (For lbdry0='enabled', coeff matrix is set up
     !   to automatically maintain unicity.)
    if (lbdry0 /= "enabled") then !-YuP: moved here from impavnc0
      call dcopy(iyjx2,f(0,0,k,l_),1,fxsp(0,0,k,lfxsp_),1)
      s=0.
      t=0.
      do i=1,iy
        s=s+vptb(i,lr_)*cynt2(i,l_)
        t=t+vptb(i,lr_)*cynt2(i,l_)*f(i,1,k,l_)
      end do
      do i=1,iy
        f(i,1,k,l_)=t/s
      end do
    endif
    call diagscal(k) !-> renorm f() if lbdry(k)="scale"
    call coefstup(k) ! To define da...df coeffs, gon(i,j), etc
    call coefmidv(da,1)
    call coefmidv(db,2)
    call coefmidv(dc,3)
    call coefmidt(dd,1)
    call coefmidt(de,2)
    call coefmidt(df,3)
    call coefwtj(k)
    call coefwti(k)
    call diagimpd(k)
  enddo ! k
  call achief_diag  !Compute plasma energy, density and energy transfer

  return
end subroutine achief1

end module achief1_mod
