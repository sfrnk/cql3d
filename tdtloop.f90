module tdtloop_mod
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
  integer :: i, itloop
  save

!..................................................................
!     Determines whether or not it is time to halt execution.
!..................................................................

  character(80) :: cptline
  integer :: getpid
  real(dp) :: cputime

  if (n >= nstop) go to 20 ! Finished; Finalize and Stop program.
  go to 30 ! Not finished yet; Proceed to return/end, next time step

10 itloop=1
20 continue
  call tdtscout
  call tdeqdsk

  if (lroot) then
    ! make plots on mpirank.eq.0 only
    if (noplots /= "enabled1") then
      call pgclos  ! PGCLOS
      print *,'PGPLOT CLOSED at time step n=',n
    endif
  endif

!..................................................................
!     Check-point this job, if ichkpnt.ne."disabled" into file ichkpnt.
!     This has been disabled, due to lack of generality of dropfile().
!..................................................................
  if (ichkpnt /= "disabled") then
    i=9999               !Dummy value
    write(cptline,100) i,ichkpnt
100 format("chkpnt -p ",i5," -f ",a8)
    if (lserial) print *,cptline
  endif

!.......................................................................
!     cputime, STOP
!.......................................................................

  call mpi_sync

  call cpu_time(cputime)
  if (lroot) then
    print *, 'tdtloop: >>> END OF CQL3D PROGRAM <<<'
    print *, 'tdtloop: Execution time (seconds)', cputime
  endif

30 continue
  return
end subroutine tdtloop

end module tdtloop_mod
