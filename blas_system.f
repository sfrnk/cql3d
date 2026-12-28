c
c
c     blas_system.f: use of a BLAS and LAPACK library which the compiler
c     links by itself, such as LibSci with the Cray compiler wrappers,
c     instead of r8blas.f.
c     !SF[2026-12-27]
c
      subroutine blasinit
c     Called once, at the start. Nothing to set. Use a library without
c     threads: the work is distributed with MPI.
      return
      end
