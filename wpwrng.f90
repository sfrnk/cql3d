module wpwrng_mod
  implicit none
  private
  public :: wpwrng

contains

subroutine wpwrng(kerr)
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

! print error messages - on mpirank.eq.0 only
  if (lroot) then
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
    elseif (kerr == 13) then
      write(*,10130)
    elseif (kerr == 14) then
      write(*,10140)
    elseif (kerr == 15) then
      write(*,10150)
    elseif (kerr == 16) then
      write(*,10160)
    elseif (kerr == 17) then
      write(*,10170)
    elseif (kerr == 99) then
      write(*,10990)
    else
      write(*,10990)
    endif

!..................................................................
!     Check-point this job, if ichkpnt.ne."disabled" into file ichkpnt.
!..................................................................
    if (ichkpnt /= "disabled") then
      write(cptline,100) i,ichkpnt
100 format("chkpnt -p ",i5," -f ",a8)
      print *,cptline
    endif
  endif

  stop 'wpwrng:' ! stop at all MPI cores

10010 format(" cqlpmod and colmodl=4 not allowed")
10020 format(" Cannot have periodic mesh along B and non full l mesh " &
    ,"for some pitch-angle")
10030 format(" lmidpln .ne. 1 not yet valid with CQLP")
10040 format(" Cannot run parallel transport with lsdiff=enabled")
10050 format(" error in micxinil in calculating imax")
10060 format(" error in micxinil in calculating ill and cosz")
10070 format(" updown .ne. symmetry with 9<nummods<20")
10080 format(" sbdry .ne. periodic with 9<nummods<20")
10090 format(" ls odd with 9<nummods<20")
10100 format(" lz odd with 9<nummods<20")
10110 format(" iymax .ne. iy_(1)")
10120 format(" l_lower(i).ne.1")
10130 format(" l_upper(i).ne.ls for i<itl_(1) or i>itu_(1)")
10140 format(" i.ne.iyh_(l_upper(i))")
10150 format(" wptrafx called with a non-constant y mesh")
10160 format(" numixts should equal +1 or -1 with numindx=2 option")
10170 format(" lmidvel should equal 0 with numindx=4 (centered scheme)")
10990 format(" unspecified in wpwrng")

end subroutine wpwrng

end module wpwrng_mod
