module tdtloop_mod
  use error_m, only: warn_report
  use tdeqdsk_mod, only: tdeqdsk
  use tdtscout_mod, only: tdtscout
  implicit none
  private
  public :: tdtloop

contains

subroutine tdtloop
  use input_m
  use mesh_m
  use surf_m
  use mpi_m
  use param_m, only: dp
  integer :: itloop
  save

!..................................................................
!     Determines whether or not it is time to halt execution.
!..................................................................


  real(dp) :: cputime

  if (n >= nstop) go to 20 ! Finished; Finalize and Stop program.
  go to 30 ! Not finished yet; Proceed to return/end, next time step

10 itloop=1
20 continue
  call tdtscout
  call tdeqdsk

!.......................................................................
!     cputime, STOP
!.......................................................................

  call mpi_sync
  call warn_report

  call cpu_time(cputime)
  if (lroot) then
    print *, 'tdtloop: >>> END OF CQL3D PROGRAM <<<'
    print *, 'tdtloop: Execution time (seconds)', cputime
  endif

30 continue
  return
end subroutine tdtloop

end module tdtloop_mod
