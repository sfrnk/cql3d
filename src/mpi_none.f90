! Serial version of mpi_m.f90: one rank, nothing to communicate.
module mpi_m
  use param_m, only: dp
  implicit none
  integer, parameter :: mpirank = 0, mpisize = 1
  logical, parameter :: lroot = .true., lserial = .true.

contains

subroutine mpi_start
  use threads_m, only: threads_start
  call threads_start
end subroutine mpi_start

subroutine mpi_finish
end subroutine mpi_finish

subroutine mpi_stop
  call exit(1)
end subroutine mpi_stop

subroutine mpi_sync
end subroutine mpi_sync

integer function mpi_worker(i)
  integer, intent(in) :: i
  mpi_worker=0
end function mpi_worker

subroutine mpi_share_r(a,n,ifrom)
  integer, intent(in) :: n, ifrom
  real(dp), intent(inout) :: a(*)
end subroutine mpi_share_r

subroutine mpi_share_i(a,n,ifrom)
  integer, intent(in) :: n, ifrom
  integer, intent(inout) :: a(*)
end subroutine mpi_share_i

subroutine mpi_share_n(n,ifrom)
  integer, intent(in) :: ifrom
  integer, intent(inout) :: n
end subroutine mpi_share_n

subroutine mpi_share_c(a,n,ifrom)
  integer, intent(in) :: n, ifrom
  complex(dp), intent(inout) :: a(*)
end subroutine mpi_share_c

subroutine mpi_send_r(a,n,ito,itag)
  integer, intent(in) :: n, ito, itag
  real(dp), intent(in) :: a(*)
end subroutine mpi_send_r

subroutine mpi_recv_r(a,n,ifrom,itag)
  integer, intent(in) :: n, ifrom, itag
  real(dp), intent(inout) :: a(*)
end subroutine mpi_recv_r

subroutine mpi_halo_r(p,m,irank,isend,nsend,itsend,irecv,nrecv,itrecv)
  real(dp), intent(inout) :: p(*)
  integer, intent(in) :: m
  integer, intent(in), dimension(m) :: irank,isend,nsend,itsend,irecv, &
    nrecv,itrecv
end subroutine mpi_halo_r

subroutine mpi_sum_r(a,n)
  integer, intent(in) :: n
  real(dp), intent(inout) :: a(*)
end subroutine mpi_sum_r

subroutine mpi_gather_r(a,n,b)
  integer, intent(in) :: n
  real(dp), intent(in) :: a(*)
  real(dp), intent(inout) :: b(*)
end subroutine mpi_gather_r

subroutine mpi_gather_c(a,n,b)
  integer, intent(in) :: n
  character(*), intent(in) :: a(*)
  character(*), intent(inout) :: b(*)
end subroutine mpi_gather_c

subroutine mpi_allgatherv_r(a,n,m)
  real(dp), intent(inout) :: a(*)
  integer, intent(in) :: n(0:*), m(0:*)
end subroutine mpi_allgatherv_r

end module mpi_m
