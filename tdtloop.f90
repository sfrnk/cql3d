!
!
subroutine tdtloop
  use input_m
  use mesh_m
  use surf_m
  use mpi_m
  use param_m, only: dp
  implicit none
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

!MPIINSERT_IF_RANK_EQ_0
  ! make plots on mpirank.eq.0 only
  if (noplots /= "enabled1") then
    call pgclos  ! PGCLOS
    PRINT *,'PGPLOT CLOSED at time step n=',n
  endif
!MPIINSERT_ENDIF_RANK

!..................................................................
!     Check-point this job, if ichkpnt.ne."disabled" into file ichkpnt.
!     This has been disabled, due to lack of generality of dropfile().
!..................................................................
  if (ichkpnt /= "disabled") then
    i=9999               !Dummy value
    write(cptline,100) i,ichkpnt
100 format("chkpnt -p ",i5," -f ",a8)
    print *,cptline
  endif

!.......................................................................
!     cputime, STOP
!.......................................................................

!MPIINSERT_BARRIER

  call cpu_time(cputime)
!MPIINSERT_IF_RANK_EQ_0
  PRINT *, 'tdtloop: >>> END OF CQL3D PROGRAM <<<'
  PRINT *, 'tdtloop: Execution time (seconds)', cputime
!MPIINSERT_ENDIF_RANK


30 continue
  return
end
