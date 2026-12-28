module ainsetpa_mod
  implicit none
  private
  public :: ainsetpa

contains

subroutine ainsetpa
  use param_m
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use mpi_m
  use source_m
  integer :: istat, l, ll
  real(dp) :: alp, r0
  save

!..................................................................
!     This routine should be called after (first) namelist setup0 is read.
!     Determines values of lrz, lrors, and ls according to model
!     if lrzdiff.eq."enabled":
!     lrindx: index of radial surface on which equations are solved
!     indxlr: index of array lrindx giving lr_=> indxlr(lrindx(l=1,lrz))=l.
!     indxlr used to save space (arrays source, gone, egylosa,..)
!     (indxlr labels the radial surfaces from 1 to lrz)
!     if lsdiff.eq."enabled" (operative for cqlpmod="enabled"):
!     lsindx: index of orbit position s on which equ. are solved
!     indxls: index of array lsindx giving ls_=> indxls(lsindx(l=1,ls))=l.
!     (indxls labels the orbit position from 1 to ls).
!     lrindx(1)=namelist input
!     lrindx(2:ls)=lrindx(1), indxlr(lrindx(1))=1
!
!     Also sets values of some physical constants,
!     and some real*8 numbers used in subroutine arguments.
!..................................................................

!.......................................................................
!l    0. Restart options
!.......................................................................

  if (nlwritf == "enabled") then
    if (lroot) then
      write(*,*)'WARNING: nlwritf="enabled" is reset to "ncdfdist".'
      write(*,*)'         The text file distrfunc is not written any'
      write(*,*)'         more. Use the .nc file for a restart.'
    endif
    nlwritf="ncdfdist"
  endif
  if (nlrestrt /= "disabled" .and. nlrestrt /= "ncdfdist" .and. &
      nlrestrt /= "ncregrid") then
    if (lroot) then
      write(*,*)'STOP: nlrestrt must be "disabled", "ncdfdist" or'
      write(*,*)'      "ncregrid". "enabled", the restart from the'
      write(*,*)'      text file distrfunc, has been removed.'
    endif
    stop 'ainsetpa: check nlrestrt'
  endif
  if (nlrestrt /= "disabled" .and. cqlpmod == "enabled") then
    if (lroot) write(*,*)'STOP: no restart with cqlpmod="enabled".'
    stop 'ainsetpa: nlrestrt is not available for cqlpmod'
  endif

!.......................................................................
!l    1. General specification
!.......................................................................

  if (lrz == 0) lrz=lrza
  if (lrza < lrz) stop 'ainsetpa: lrz.lt.lrza'
  if (lrzmax > lrza) stop 'ainsetpa: lrzmax.gt.lrza'
  if (ls == 0) ls=lsa
  if(lsa < ls)stop 'ainsetpa: ls>lsa; Increase lsa in param_m.f90'
  if(lsmax > lsa) stop 'ainsetpa: lsmax>lsa; Increase lsa'

  if (lrzdiff /= "enabled") lrzmax=lrz

  if (lrzmax <= lrz) then
    lrzdiff="disabled"
    lrzmax=lrz
    do l=1,lrz
      lrindx(l)=l
    end do
  endif

  if (lsdiff /= "enabled") lsmax=ls
  if (lsmax <= ls) then
    lsdiff="disabled"
    lsmax=ls
    do l=1,ls
      lsindx(l)=l
    end do
  endif

  if (lrzdiff == "enabled") then

!     shift lrindx if lrindx(0).ne.0
!     (assume error in namelist:lrindx=... instead of lrindx(1)=...)
    if (lrindx(0) /= 0) then
      if (lroot) write(*,'(/"  WARNING: lrindx has been shifted by one index"  &
      &      ," as lrindx(0).ne.0",/)')
!dir$ novector
      do ll=lrz,1,-1
        lrindx(ll) = lrindx(ll-1)
      end do
      lrindx(0)=0
    endif
  endif
  do l=1,lrz
    indxlr(lrindx(l))=l
  end do

  if (cqlpmod /= "enabled") then

!.......................................................................
!l    2. CQL3D: CQL or CQL3D (radial coordinate as variable)
!.......................................................................

    lrors=lrz ! CQL3D (FPE radial grid)
    ls=1
    lsmax=1
    lsdiff="disabled"
    lsindx(1)=1

  else ! (cqlpmod.eq."enabled")

!.......................................................................
!     3. CQLP (parallel): coordinate s along B is variable
!        instead of radius
!.......................................................................
300 continue

    lrors=ls ! CQLP (FPE grid along field line)
    if (lsdiff /= "enabled") then
      do ll=1,ls
        lsindx(ll)=ll
      end do
    endif
    do l=1,ls
      indxls(lsindx(l))=l
    end do

!     so far, CQLP can only treat one flux surface
!     (need 4D storage arrays)
    lrz=1
    if (lrzdiff == "disabled") then
      lrzmax=lrz
      lrindx(1)=1
      indxlr(1)=1
    endif
    do l=1,ls
      lrindx(l)=lrindx(1)
    end do

  endif

  !YuP[2021-03-18] Added more pointers over lrors FPE grid.
  !(Previously, these were statically dimensioned in the data modules).
  !Note: aclear,aindflt1 are called before ainalloc, so -
  !need to do some allocation here.
  !(just after lrors is defined, see above)
  if(.NOT.allocated(itl_))then
    allocate(itl_(lrors),STAT=istat)
    allocate(itu_(lrors),STAT=istat)
    allocate(iy_(lrors),STAT=istat)
    allocate(iyh_(lrors),STAT=istat)
    allocate(iyjx_(lrors),STAT=istat)
    allocate(n_(lrors),STAT=istat)
    allocate(nch(lrors),STAT=istat)
    allocate(time_(lrors),STAT=istat)
  endif
  itl_(:)=0
  itu_(:)=0
  iy_(:)=0
  iyh_(:)=0
  iyjx_(:)=0
  n_(:)=0
  nch(:)=0
  time_(:)=0.d0

!.......................................................................
!l    Set some physical, numerical and normalization constants.
!l    Numerical constants set to help maintain real*8 arithmetic.
!.......................................................................
  zero=0.d0
  one=1.d0
  two=2.d0
  three=3.d0
  four=4.d0
  sevenhun=700.d0
  one_=1.d0
  em6=1.d-6
  em8=1.d-8
  em10=1.d-10
  em12=1.d-12
  em14=1.d-14
  em37=1.d-37
  em40=1.d-40
  em90=1.d-90
  em100=1.d-100
  em120=1.d-120
  em300=1.d-300
  ep37=1.e+37
  ep90=1.d+90
  ep100=1.d+100
  half=one/two
  third=one/three

  pi=atan2(zero,-one)
  pio180=pi/180.d0
  twopi=two*pi
  fourpi=4.0*pi
  stopm=-sqrt(two/pi)
  charge=4.8032d-10
  alp=7.2974d-3
  r0=2.817940285d-13
  pio2=pi*half
  ergtkev=1.6022d-09  !energy(ergs) associated with 1 keV
  clight=2.99792458d10
  clite2=clight**2
  proton=1.67262158d-24
  restmkev=510.998902d0

!.......................................................................
!     Additional variable initialization
!.......................................................................

  do ll=0,lrza
    lmdpln(ll)=ll !radial index in CQL3D; For CQLP, it is reset to 1
  end do

  nonch=nstop+1 !!! Before 101220: nonch=noncha (==2000)

  it_ampf=0

  return
end subroutine ainsetpa

end module ainsetpa_mod
