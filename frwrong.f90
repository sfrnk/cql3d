module frwrong_mod
  implicit none
  private
  public :: frwrong

contains

subroutine frwrong(kerr)
  use mesh_m
  use surf_m
  use mpi_m
  integer :: kerr

! print error messages - on mpirank.eq.0 only
  if (lroot) then
    if (kerr == 1 .or. kerr == 2) then
      write(*,10010)
    elseif (kerr == 3) then
      write(*,10030)
    elseif (kerr == 4) then
      write(*,10040)
    elseif (kerr == 5) then
      write(*,10050)
    else
      write(*,10990)
    endif
  endif

10010 format("kspeci not properly input for use with fr-module")
10030 format("subroutine freyasou - loop 110")
10040 format("subroutine freyasou - rcon iteration -meth2")
10050 format("subroutine freyasou - luf failure i.gt.iy")
10990 format( "fr module-unspecified")
  stop 'frwrong:' ! stop at all MPI cores
end subroutine frwrong

end module frwrong_mod
