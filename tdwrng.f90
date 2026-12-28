!-----------------------------------------------------------------
module tdwrng_mod
  implicit none
  private
  public :: tdwrng

contains

subroutine tdwrng(kerr)
  use mpi_m
  integer :: kerr
  save

!...
!
!mnt  diagnostic error messages
!
!...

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
    else
      write(*,10990)
    endif
  endif

  stop  ! stop at all MPI cores

10010 format("machine = toroidal only  for 3-d calc. in cqlinput")
10020 format("wdmodel =ech1 only for 3-d calc. in cqlinput")
10030 format("rya(ll).lt.rya(ll-1) for an ll; rzset error (cqlinput)")
10040 format ("subroutine tdsxr - thpol out of bounds")
10050 format("subroutine tdsxr - field line does not intersect viewing", &
    " angle")
10060 format("subroutine tdtodskr - hpdealc returns error message")
10070 format("subroutine ???? - iostatus returns error message")
10080 format("transport model- meshy=fixed_mu.  Insufficient resolution" &
    "in the trapped region for some l. Set tfac larger")
10090 format("transport model - transport mesh falls EXACTLTY on p/t",/, &
    "boundary. Perturb tfac")
10100 format("STOP in tdtry: iactst=abort forces stop. error>1.e-8")
10990 format("unspecified")
  return
end subroutine tdwrng

end module tdwrng_mod
