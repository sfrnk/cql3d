!
!     blas_openblas.f90: use of the OpenBLAS library instead of r8blas.f.
!     !SF[2026-12-27]
!
subroutine blasinit
  implicit none
!     Called once, at the start.
!     One thread, unless OPENBLAS_NUM_THREADS is set by user. The work
!     is distributed with MPI; without this, each rank would start as
!     many threads as there are cores.
  character(32) :: val
  integer :: lval,ierr
  call get_environment_variable('OPENBLAS_NUM_THREADS',val,lval, &
    ierr)
  if (ierr /= 0 .or. lval == 0) call openblas_set_num_threads(1)
  return
end
