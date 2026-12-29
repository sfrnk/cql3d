! MPI calls. mpi_none.f90 has the same module for the serial version, with one
! rank and nothing to communicate; the makefile takes one of the two files.
!
! mpirank, mpisize   this rank (0 to mpisize-1) and the number of ranks
! lroot              .true. on rank 0, which does the output
! lserial            .true. in the serial version, for output that all ranks
!                    would write
module mpi_m
  use param_m, only: dp
  use threads_m, only: nthreads, threads_start
  use timers_m
  implicit none
  private
  include 'mpif.h'
  integer, public, protected :: mpirank = 0, mpisize = 1
  logical, public, protected :: lroot = .true.
  logical, public, parameter :: lserial = .false.
  public :: mpi_start, mpi_finish, mpi_stop, mpi_sync, mpi_worker
  public :: mpi_share_r, mpi_share_i, mpi_share_c, mpi_share_n
  public :: mpi_send_r, mpi_recv_r, mpi_halo_r
  public :: mpi_sum_r, mpi_gather_r, mpi_gather_c, mpi_allgatherv_r
  integer :: mpiierr, mpithread, mpistatus(MPI_STATUS_SIZE)
  real(dp) :: tstart

contains

subroutine mpi_start
  ! MPI calls are made by the master thread, outside of parallel regions
  call MPI_INIT_THREAD(MPI_THREAD_FUNNELED,mpithread,mpiierr)
  call MPI_COMM_SIZE(MPI_COMM_WORLD,mpisize,mpiierr)
  call MPI_COMM_RANK(MPI_COMM_WORLD,mpirank,mpiierr)
  lroot=mpirank == 0
  if (lroot) print *,'MPISIZE ===',mpisize
  call threads_start
  if (lroot) print *,'threads for each MPI rank:',nthreads
  tstart=MPI_WTIME()
end subroutine mpi_start

subroutine mpi_finish
  if (lroot) write(*,*) 'MPI Full time =',MPI_WTIME()-tstart
  call MPI_FINALIZE(mpiierr)
end subroutine mpi_finish

subroutine mpi_stop
! End all ranks after an error, with exit status 1. Only run_error (error_m) calls this.
! It is the one MPI call that a thread may make, since nothing follows it.
  call MPI_ABORT(MPI_COMM_WORLD,1,mpiierr)
  call exit(1)
end subroutine mpi_stop

subroutine mpi_sync
! Wait for all ranks.
  call tmr_start(kt_mpibarr)
  call MPI_BARRIER(MPI_COMM_WORLD,mpiierr)
  call tmr_stop(kt_mpibarr)
end subroutine mpi_sync

integer function mpi_worker(i)
! The rank which does part i=1,2,... of a loop that is divided over all ranks.
  integer, intent(in) :: i
  mpi_worker=mod(i-1,mpisize)
end function mpi_worker

subroutine mpi_share_r(a,n,ifrom)
! Copy a(1:n) from rank ifrom to all ranks: real(dp).
  integer, intent(in) :: n, ifrom
  real(dp), intent(inout) :: a(*)
  call tmr_start(kt_mpibcast)
  call MPI_BCAST(a,n,MPI_DOUBLE_PRECISION,ifrom,MPI_COMM_WORLD,mpiierr)
  call tmr_stop(kt_mpibcast)
end subroutine mpi_share_r

subroutine mpi_share_i(a,n,ifrom)
! The same for integers,
  integer, intent(in) :: n, ifrom
  integer, intent(inout) :: a(*)
  call tmr_start(kt_mpibcast)
  call MPI_BCAST(a,n,MPI_INTEGER,ifrom,MPI_COMM_WORLD,mpiierr)
  call tmr_stop(kt_mpibcast)
end subroutine mpi_share_i

subroutine mpi_share_n(n,ifrom)
! for one integer,
  integer, intent(in) :: ifrom
  integer, intent(inout) :: n
  call tmr_start(kt_mpibcast)
  call MPI_BCAST(n,1,MPI_INTEGER,ifrom,MPI_COMM_WORLD,mpiierr)
  call tmr_stop(kt_mpibcast)
end subroutine mpi_share_n

subroutine mpi_share_c(a,n,ifrom)
! and for complex(dp).
  integer, intent(in) :: n, ifrom
  complex(dp), intent(inout) :: a(*)
  call tmr_start(kt_mpibcast)
  call MPI_BCAST(a,n,MPI_DOUBLE_COMPLEX,ifrom,MPI_COMM_WORLD,mpiierr)
  call tmr_stop(kt_mpibcast)
end subroutine mpi_share_c

subroutine mpi_send_r(a,n,ito,itag)
  integer, intent(in) :: n, ito, itag
  real(dp), intent(in) :: a(*)
  call tmr_start(kt_mpisend)
  call MPI_SEND(a,n,MPI_DOUBLE_PRECISION,ito,itag,MPI_COMM_WORLD,mpiierr)
  call tmr_stop(kt_mpisend)
end subroutine mpi_send_r

subroutine mpi_recv_r(a,n,ifrom,itag)
  integer, intent(in) :: n, ifrom, itag
  real(dp), intent(inout) :: a(*)
  call tmr_start(kt_mpirecv)
  call MPI_RECV(a,n,MPI_DOUBLE_PRECISION,ifrom,itag,MPI_COMM_WORLD, &
    mpistatus,mpiierr)
  call tmr_stop(kt_mpirecv)
end subroutine mpi_recv_r

subroutine mpi_halo_r(p,m,irank,isend,nsend,itsend,irecv,nrecv,itrecv)
! Exchange with m<=2 other ranks irank(1:m) at the same time: send
! p(isend(i):isend(i)+nsend(i)-1) with tag itsend(i), and receive
! p(irecv(i):...) with tag itrecv(i).
  real(dp), intent(inout) :: p(*)
  integer, intent(in) :: m
  integer, intent(in), dimension(m) :: irank,isend,nsend,itsend,irecv, &
    nrecv,itrecv
  integer :: i, mreq(4), mstat(MPI_STATUS_SIZE,4)
  call tmr_start(kt_mpirecv)
  do i=1,m
    call MPI_IRECV(p(irecv(i)),nrecv(i),MPI_DOUBLE_PRECISION,irank(i), &
      itrecv(i),MPI_COMM_WORLD,mreq(2*i-1),mpiierr)
    call MPI_ISEND(p(isend(i)),nsend(i),MPI_DOUBLE_PRECISION,irank(i), &
      itsend(i),MPI_COMM_WORLD,mreq(2*i),mpiierr)
  enddo
  call MPI_WAITALL(2*m,mreq,mstat,mpiierr)
  call tmr_stop(kt_mpirecv)
end subroutine mpi_halo_r

subroutine mpi_sum_r(a,n)
! Sum of a(1:n) over the ranks, on all ranks.
  integer, intent(in) :: n
  real(dp), intent(inout) :: a(*)
  call tmr_start(kt_mpibcast)
  call MPI_ALLREDUCE(MPI_IN_PLACE,a,n,MPI_DOUBLE_PRECISION,MPI_SUM, &
    MPI_COMM_WORLD,mpiierr)
  call tmr_stop(kt_mpibcast)
end subroutine mpi_sum_r

subroutine mpi_gather_r(a,n,b)
! Rank 0 gets a(1:n) of all ranks in b(1:n,0:mpisize-1).
  integer, intent(in) :: n
  real(dp), intent(in) :: a(*)
  real(dp), intent(inout) :: b(*)
  call MPI_GATHER(a,n,MPI_DOUBLE_PRECISION,b,n,MPI_DOUBLE_PRECISION,0, &
    MPI_COMM_WORLD,mpiierr)
end subroutine mpi_gather_r

subroutine mpi_gather_c(a,n,b)
! The same for n characters
  integer, intent(in) :: n
  character(*), intent(in) :: a(*)
  character(*), intent(inout) :: b(*)
  call MPI_GATHER(a,n,MPI_CHARACTER,b,n,MPI_CHARACTER,0,MPI_COMM_WORLD,mpiierr)
end subroutine mpi_gather_c

subroutine mpi_allgatherv_r(a,n,m)
! Each rank has the part a(m(rank)+1:m(rank)+n(rank)). All get all parts.
  real(dp), intent(inout) :: a(*)
  integer, intent(in) :: n(0:*), m(0:*)
  call tmr_start(kt_mpibcast)
  call MPI_ALLGATHERV(MPI_IN_PLACE,0,MPI_DOUBLE_PRECISION,a,n,m, &
    MPI_DOUBLE_PRECISION,MPI_COMM_WORLD,mpiierr)
  call tmr_stop(kt_mpibcast)
end subroutine mpi_allgatherv_r

end module mpi_m
