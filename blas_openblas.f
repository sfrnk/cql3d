c
c     blas_openblas.f: use of the OpenBLAS library instead of r8blas.f.
c     !SF[2026-12-27]
c
      subroutine blasinit
c     Called once, at the start.
c     One thread, unless OPENBLAS_NUM_THREADS is set by user. The work 
c     is distributed with MPI; without this, each rank would start as 
c     many threads as there are cores.
      character*32 val
      integer lval,ierr
      call get_environment_variable('OPENBLAS_NUM_THREADS',val,lval,
     +  ierr)
      if (ierr.ne.0 .or. lval.eq.0) call openblas_set_num_threads(1)
      return
      end
