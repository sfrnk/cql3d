! OpenMP threads. The loops over flux surfaces and rays that belong to an MPI
! rank are divided over its threads. MPI calls are made by the master thread only,
! outside of the parallel regions. Without OpenMP (OPENMP=0) there is one thread.
!
! nthreads   number of threads of this rank: OMP_NUM_THREADS, or 1 if not set
! ithread()  the present thread, 1 to nthreads
!
! Parallel regions must have nthreads threads, or one: with another number, OpenMP
! does not keep the threadprivate data of the threads.
!
! What each thread has for itself is given by the threadprivate directives in the
! data modules. python/dev/shared_writes.py lists what the threads would share.
module threads_m
!$ use omp_lib
  implicit none
  integer, protected :: nthreads = 1
  integer, save, private :: mythread = 1
  !$omp threadprivate(mythread)

contains

subroutine threads_start
! Called once, at the start.
  character(32) :: val
  integer :: lval, ierr
  call get_environment_variable('OMP_NUM_THREADS',val,lval,ierr)
  ! Without this, each MPI rank would start as many threads as there are cores.
  !$ if (ierr /= 0 .or. lval == 0) call omp_set_num_threads(1)
  !$ call omp_set_dynamic(.false.)
  !$ nthreads=omp_get_max_threads()
  !$omp parallel
  !$ mythread=omp_get_thread_num()+1
  !$omp end parallel
  !$ if (nthreads > omp_get_num_procs()) write(*,*) &
  !$   'WARNING: ',nthreads,' threads, but this process can only use', &
  !$   omp_get_num_procs(),' cores. With Open MPI, use mpirun --bind-to none.'
end subroutine threads_start

integer function ithread()
! (omp_get_thread_num would be 0 in a parallel region inside of another one.)
  ithread=mythread
end function ithread

subroutine threads_wait
! At the end of a parallel region, after "end do nowait": measures the time for
! which this thread has no work.
  use timers_m
  call tmr_start(kt_thrwait)
  !$omp barrier
  call tmr_stop(kt_thrwait)
end subroutine threads_wait

end module threads_m
