module frset_mod
  use bcast_mod, only: bcast
  use frinitz_mod, only: frinitz
  use zfreya_mod, only: random_my
  implicit none
  private
  public :: frset

contains

subroutine frset(lrz,noplots,nmlstout,ngen,kfrsou)
  use param_m
  use fr_input_m
  use fr_m
  use mpi_m
  integer :: lrz, ngen
  integer :: ib, istat, j, k
  real(dp) :: dummy, fd

  character(1024) :: t_
  character(8) :: noplots,nmlstout
  real(sp) :: R40=0.,R45=5.

  real(sp) :: RILIN

  integer :: kfrsou(kb)

!..................................................................
!     frset initializes non-namelist variables.
!BH081020c     Also, resets namelist variable nprim=1, if not =1.
!BH170807:  nprim can be greater than 1, for beams with
!BH170807:  different species.
!..................................................................

!..................................................................
!     Jump out if lrz=1
!..................................................................

  if (lrz == 1) then
    ranseed=dble(7**7) !YuP[2021-01-10] Added dble
    read(2,frsetup)
    if (lserial .and. nmlstout == "enabled") write(6,frsetup)
    dummy=RANDOM_my(ranseed)
    goto 300 !-> allocate vars. and return
  endif

  ncorin=75
  do j=1,kprim
    znipm(j)=0.0d0
    atwpm(j)=0.0d0
  end do
  do j=1,kimp
    iz(j)=0
    atwim(j)=0.0d0
    zniim(j)=0.0d0
  end do

  ncont=30

!..................................................................
!     Set defaults for beam smoothing (none)...
!..................................................................

  smooth=.05

!..................................................................

!..................................................................
!     Read in data for NFREYA
!..................................................................

  read(2,frsetup)
  if (lserial .and. nmlstout == "enabled") write(6,frsetup)

  if (frmod == "disabled") return

!BH171014  Check nprim=ngen.  ALSO, should have nimp.ne.0 if impurities
!BH171014  (non gen species ions contributing to charage balance)
!BH171014  are in the plasma.  ADD LATER.
!YuP[2023] Actually, it is not always nprim=ngen.
!Example:   { D_gen(k=1),       T_gen(k=2),       e_gen(k=3);  some Maxw species}
!Set kfrsou={ kfrsou(beam#1)=1, kfrsou(beam#2)=2, kfrsou(3:kb)=0 }
!In the above, nbeams=2 (D+T beams), (nbeams must be set in cqlinput).
!The scan below will give nprim=2 ("Two primary ionic species"),
!even when nprim is set to 1 in cqlinput (by mistake).

  if (nprim > ngen) then !YuP[2023-01-09] added this basic check
    if (lroot) write(*,*)'frset: Check nprim in cqlinput. Should not exceed ngen'
    STOP 'nprim>ngen  Check cqlinput'
  endif

     !YuP[2022-06-30] Added a scan over gen.species, to determine nprim
  do k=1,ngen
    do ib=1,nbeams !nbeams is from cqlinput
      if(kfrsou(ib) == k)then
        nprim=max(nprim,k)
      endif
    enddo
  enddo
  if (lroot) write(*,*)'frset: Number of primary ionic species nprim=',nprim

!     Check nbeams not too large.
  if (nbeams > kb) then
    if (lroot) then
      write(*,*)
      write(*,*)'Namelist nbeams.gt.kb:  increase parameter kb'
    endif
    stop 'frset: increase kb in param_m.f90'
  endif

  if (multiply /= "disabled".and.multiplyn == 0) then
    write(*,214)
214 format(//,'Must set multiplyn, if multiply.ne.disabled',//)
    stop 'frset: Must set multiplyn'
  endif

  if((ne_tk /= 0) .and. (ksge <= 2))then !YuP[2023-01-24] added check/stop
    if (lroot) then
      write(*,*)
      write(*,*) &
        'frset: For ne_tk>0 (tor.rotation) increase ksge to 20 or more'
    endif
    stop 'frset: ksge is too low'
  endif

!
!     ION PARAMETERS
!--------------------------------------------------------------------
!     nprim       Number of primary ion species
!     nimp        Number of impurity ion species
!     namep(i)    Name of ith primary ion species
!     'h' , protons
!     'd' , deuterons
!     't' , tritons
!     'dt', mixture of d and t
!     'he', thermal alphas
!     namei(i)    Name of ith impurity ion species
!     'he', helium
!     'c' , carbon
!     'o' , oxygen
!     'si', silicon
!     'ar', argon
!     'ti', titanium
!     'cr', chromium
!     'fe', iron
!     'ni', nickel
!     'kr', krypton
!     'mo', molybdenum
!     'w' , tungsten
!     fd          Number fraction of deuterons in d-t mixture
!--------------------------------------------------------------------
  fd=.5d0   !No longer namelist input

!..................................................................
!     Call subroutine linked to CQL3D modules for more initializat
!..................................................................

  call frinitz(nprim,nimp,nion,ibion,namep,namei,atw,fd,smooth, &
               nbeams)

!..................................................................
!     Initiate random number generator for NFREYA
!..................................................................
!     See comments in freyasou.f90/subroutine frnnoa.

!BH131015: ranseed is initialized in frinitl to 7**7
!BH131015: This call to RANDOM_my initialized a RN sequence.
  dummy=RANDOM_my(ranseed)

!     Reset npart, for nubeam list case
  if (read_birth_pts == "enabled") npart=nbirth_pts

  if (lroot) then
    ! make plots on mpirank.eq.0 only
    if (noplots /= "enabled1") then
    !YuP[2021-01-10] No need to call PGPAGE.
    !Continue on same page as "PARAMETER VALUES"
      write(t_,1000)
1000 format("FR (freya beam deposition) model parameters:")
      RILIN=11.
      CALL PGMTXT('T',-RILIN,R40,R40,t_)

      write(t_,1001)
1001 format("npart is the number of ions launched")
      RILIN=12.
      CALL PGMTXT('T',-RILIN,R40,R40,t_)

      write(t_,1002) npart
1002 format("====>npart = ",i7)
      RILIN=13.
      CALL PGMTXT('T',-RILIN,R40,R40,t_)
    endif
  endif

!..................................................................
!     Set constants (for real*8)
!..................................................................
300 continue

  zero=0.d0
  one=1.d0
  two=2.d0
  half=0.5d0
  pi=atan2(zero,-one)

  allocate(rpts(npart),STAT=istat)
  if (lserial) write(*,*)'frset  rpts: istat=',istat
  if(istat == 0) call bcast(rpts,zero,npart)

  allocate(xpts(npart),STAT=istat)
  if (lserial) write(*,*)'frset  xpts: istat=',istat
  if(istat == 0) call bcast(xpts,zero,npart)

  allocate(ypts(npart),STAT=istat)
  if (lserial) write(*,*)'frset  ypts: istat=',istat
  if(istat == 0) call bcast(ypts,zero,npart)

  allocate(zpts(npart),STAT=istat)
  if (lserial) write(*,*)'frset  zpts: istat=',istat
  if(istat == 0) call bcast(zpts,zero,npart)

  allocate(vx(npart),STAT=istat)
  if (lserial) write(*,*)'frset  vx: istat=',istat
  if(istat == 0) call bcast(vx,zero,npart)

  allocate(vy(npart),STAT=istat)
  if (lserial) write(*,*)'frset  vy: istat=',istat
  if(istat == 0) call bcast(vy,zero,npart)

  allocate(vz(npart),STAT=istat)
  if (lserial) write(*,*)'frset  vz: istat=',istat
  if(istat == 0) call bcast(vz,zero,npart)

  return
end subroutine frset

end module frset_mod
