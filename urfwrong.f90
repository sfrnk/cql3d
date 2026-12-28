module urfwrong_mod
  implicit none
  private
  public :: urfwrong

contains

subroutine urfwrong(kerr)
  use mpi_m
  integer :: kerr

!..................................................................
!     Flags errors in urf model - and terminates execution.
!..................................................................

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
    elseif(kerr == 7) then
      write(*,10070)
    else
      write(*,10990)
    endif
  endif

  stop 'urfwrong:' ! stop at all MPI cores

10010 format("subroutine urfbes: insufficient elements -  Bessel table")
10020 format("harmonic number...nharm(k) must be .le. nharma")
10030 format("subroutine urfb0 - unable to determine poloidal angle.")
10040 format("subroutine urfb0 - cannot locate the resonance region", &
    "for v-perp=0")
10050 format(" ")
10060 format("subroutine urfread: too many ray elements provided by", &
    /, "ray tracing code for some ray. Not enough RAM memory")
10070 format("failure in urfpack, can't find resonance region..")
10990 format("unspecified error originating from urf module.")
  return
end subroutine urfwrong

end module urfwrong_mod
