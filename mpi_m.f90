! MPI: this rank, and the number of ranks. Without MPI there is one rank, 0.
module mpi_m
  implicit none
!MPIINSERT_MPIF
  integer :: mpirank = 0, mpisize = 1, mpiierr, mpiworker
  real(kind(1.d0)) :: mpitime
end module mpi_m
