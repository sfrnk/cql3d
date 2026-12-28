module diagwrng_mod
  implicit none
  private
  public :: diagwrng

contains

subroutine diagwrng(kerr)
  use input_m
  use mesh_m
  use surf_m
  use mpi_m
  integer :: kerr
  integer :: i

!...
!
!mnt  diagnostic error messages  + chkpnt if ichkpnt.ne."disabled"
!
!...

  character(80) :: cptline
  integer :: getpid

  if (lroot) then
! Print-out from id=0 only:

    if (kerr == 1) then
      write(*,10010)
    elseif (kerr == 2) then
      write(*,10020)
    elseif (kerr == 3) then
      write(*,10030)
    elseif (kerr == 4) then
      write(*,10040)
    elseif (kerr == 5) then
      write(*,10050)
    elseif (kerr == 6) then
      write(*,10060)
    elseif (kerr == 7) then
      write(*,10070)
    elseif (kerr == 8) then
      write(*,10080)
    elseif (kerr == 9) then
      write(*,10090)
    elseif (kerr == 10) then
      write(*,10100)
    elseif (kerr == 11) then
      write(*,10110)
    elseif (kerr == 12) then
      write(*,10120)
    elseif(kerr == 13) then
      write(*,10130)
    elseif(kerr == 14) then
      write(*,10140)
    elseif(kerr == 15) then
      write(*,10150)
    elseif(kerr == 16) then
      write(*,10160)
    elseif (kerr == 17) then
      write(*,10170)
    elseif (kerr == 18) then
      write(*,10180)
    elseif (kerr == 19) then
      write(*,10190)
    elseif (kerr == 20) then
      write(*,10200) iyh,iy,l_
    elseif (kerr == 21) then
      write(*,10210) itu,iy,itl,l_
    elseif (kerr == 22) then
      write(*,10220)
    elseif (kerr == 99) then
      write(*,10990)
    else
      write(*,10990)
    endif

!..................................................................
!     Check-point this job, if ichkpnt.ne."disabled" into file ichkpnt.
!..................................................................
    if (ichkpnt /= "disabled") then
      i=getpid()
      write(cptline,100) i,ichkpnt
100 format("chkpnt -p ",i5," -f ",a8)
      print *,cptline
    endif

    write(*,*) 'diagwrng: kerr=',kerr

  endif

  stop    ! can be stopped by any core
  return

10010 format("velocity normalization error called from ainitial")
10020 format("iteration non-convergence subroutine psiinv")
10030 format("machine type parameters not properly specified in input")
10040 format("arrays avar, ja, ia, rhs given insufficient space" &
    ,/," icrease their size in advnce")
10050 format("subroutine diagwrng: lefct out of range")
10060 format("function psifppy not equipped for non-extrema")
10070 format("out of range error, subroutine psiinv")
10080 format("error called from routine micgetr")
10090 format("Code demands at least 1 electron and 1 ion species")
10100 format("Negative density computed in diaggnde")
10110 format("implct must be <enabled> for sweep option")
10120 format("namelist error:ngen(nmax).gt.nmax(nmaxa)")
10130 format("subroutine micxinit: failure in y mesh")
10140 format("namelist error: ylower < y(itl,l_) < yupper")
10150 format("iactst = abort forces stop, error > 1.e-8")
10160 format("njene must be less than njenea")
10170 format("(lrzdiff=enabled .and. radial transport) not allowed")
10180 format("(lrzdiff=enabled .and. frmod=enabled) not allowed")
10190 format("(urfmod=enabled .and. meshy=fixed_mu) not allowed")
10200 format("iyh .ne. iy/2, iyh=",i4,"  iy=",i4,"  l_=",i4)
10210 format("itu .ne. iy-itl+1, itu=",i4,"  iy=",i4,"  itl=",i4, &
    "  l_=",i4)
10220 format("(urfmod=enabled.and.iy.gt.255)not allowed. urfpack:ilim1")
10990 format("unspecified")

end subroutine diagwrng

end module diagwrng_mod
