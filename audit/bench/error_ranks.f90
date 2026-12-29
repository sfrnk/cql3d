! Test of error_m: an error on one rank in one thread, on all ranks, and warnings.
! error_test.py builds and runs it. By hand, after building the code (for the serial version
! gfortran, and OBJ=obj_gfortran64):
!   OBJ=obj_wsl_gfortran
!   mpifort.openmpi -fopenmp -fdefault-real-8 -fdefault-double-8 -I$OBJ -J/tmp -o error_ranks \
!     audit/bench/error_ranks.f90 $OBJ/{error,surf,param,threads,timers}_m.o $OBJ/mpi_*.o -lnetcdff
!   mpirun -np 2 ./error_ranks one       (or: all, warn, input)
program error_ranks
  use mpi_m
  use threads_m
  use surf_m
  use error_m
  implicit none
  character(8) :: what
  integer :: i, k
  call mpi_start
  call get_command_argument(1,what)
  n=3
  select case (what)
  case ('one')                    ! the last rank, its last thread; the others are busy
    !$omp parallel do schedule(static,1) private(k)
    do i=1,nthreads
      n=3
      l_=10*mpirank+i
      if (mpirank == mpisize-1 .and. i == nthreads) call run_error('error_ranks','only here')
      do k=1,30
        call execute_command_line('sleep 1')
      enddo
    enddo
  case ('all')                    ! all ranks and threads
    !$omp parallel
    l_=1
    call run_error('error_ranks','everywhere, x='//txt(1.5d0))
    !$omp end parallel
  case ('input')
    call input_error('error_ranks','first')
    call input_error('error_ranks','second')
    call input_check
  case ('warn')
    do i=1,8
      call warn('error_ranks','on all ranks','i='//txt(i))
    enddo
    if (mpirank == mpisize-1) call warn('error_ranks','on the last rank')
    call warn_report
  end select
  call mpi_finish
  if (lroot) print *,'normal end'
end program error_ranks
