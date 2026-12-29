!
!
!     blas_system.f90: use of a BLAS and LAPACK library which the compiler
!     links by itself, such as LibSci with the Cray compiler wrappers,
!     or of AOCL or MKL, instead of r8blas.f.
!     !SF[2026-12-27]
!
subroutine blasinit
  implicit none
!     Called once, at the start. Nothing to set. Use a library without
!     threads: the work is distributed with MPI.
  return
end
