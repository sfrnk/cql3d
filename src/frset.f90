module frset_mod
  use error_m, only: input_check, input_error, nml_check, txt
  use frinitz_mod, only: frinitz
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
  integer :: i, ib, k
  real(dp) :: fd
  integer :: ios
  character(200) :: msg

  character(8) :: noplots,nmlstout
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
    read(2,frsetup,iostat=ios,iomsg=msg)
    call nml_check('frsetup',ios,msg)
    if (lserial .and. nmlstout == "enabled") write(6,frsetup)
    call birthpts
    return
  endif

!..................................................................
!     Set defaults for beam smoothing (none)...
!..................................................................

  smooth=.05

!..................................................................

!..................................................................
!     Read in data for NFREYA
!..................................................................

  read(2,frsetup,iostat=ios,iomsg=msg)
  call nml_check('frsetup',ios,msg)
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
    call input_error('frset','nprim='//txt(nprim)//' is larger than ngen='//txt(ngen))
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
    call input_error('frset','nbeams='//txt(nbeams)//' is larger than kb='//txt(kb)// &
      ' in param_m.f90')
  endif

  if (multiply /= "disabled" .and. multiplyn <= 0) then
    call input_error('frset','multiply needs multiplyn')
  endif

  if (naptr < 0 .or. naptr > nap) then
    call input_error('frset','naptr='//txt(naptr)//' is not in 0 to nap='//txt(nap)// &
      ' in param_m.f90')
  else
    do ib=1,min(nbeams,kb)
      do i=1,naptr
        if (.not.any(['s-circ  ','s-rect  ','s-vert  ','s-horiz ','b-circ  ','b-rect  ', &
          'b-vert  ','b-horiz ','b-d3d   '] == ashape(i,ib))) call input_error('frset', &
          'ashape('//txt(i)//','//txt(ib)//')="'//trim(ashape(i,ib))//'" is not known')
      enddo
    enddo
  endif

  call input_check  ! frinitz needs correct input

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

  call birthpts
end subroutine frset

subroutine birthpts
! Memory for the birth points
  use fr_input_m
  use fr_m
  allocate(xpts(npart),ypts(npart),zpts(npart),rpts(npart),wpts(npart))
  allocate(vx(npart),vy(npart),vz(npart))
end subroutine birthpts

end module frset_mod
