!     LU for lu_method="grid" in impavnc0, and for the iterative solvers (it3dlu):
!     the sparse LU of lu_grid.f90. If that finds only very small pivots, the
!     banded LU of LAPACK is used for this matrix. It is slow and needs much
!     memory, but can exchange any rows. !SF[2026-12-28]
!
module lusp_mod
  use lu_grid_mod, only: lgrfac, lgrini, lgrsol
  use param_m, only: dp
  implicit none
  private
  public :: luspfac, luspini, luspsol
  type banded
    integer :: ml=0, mu=0                ! rows below and above the diagonal
    integer, allocatable :: ipiv(:)
    real(dp), allocatable :: ab(:,:)     ! allocated if LAPACK was used
  end type
  type(banded), allocatable :: band(:)   ! for each factorization

contains

subroutine luspini(nnum)
!     Called once, before the first luspfac.
!     nnum: how many factorizations can be in use at a time.
  integer :: nnum
  if (.not.allocated(band)) allocate(band(nnum))
  call lgrini(nnum)
end subroutine luspini

subroutine luspfac(key,knum,n,iap,ja,aa,flop,info,rhs)
!     Factor the matrix with rows i=1,n: columns ja(k), values aa(k),
!     k=iap(i)+1,iap(i+1). ja counts from 0, and increases in a row.
!     key is the flux surface. The factorization is kept with the number
!     knum, until the next call with the same knum. Threads can call this
!     at the same time, with different key and knum.
!     flop= number of operations. info.ne.0: failed or singular.
!     rhs, if present: the factorization is for one call of luspsol only,
!     with this right-hand side. This saves time and memory.
  integer :: key, knum, n, iap(n+1), ja(*), info
  real(dp) :: aa(*), flop
  real(dp), optional :: rhs(n)
  if (allocated(band(knum)%ab)) deallocate(band(knum)%ab,band(knum)%ipiv)
  call lgrfac(key,knum,n,iap,ja,aa,flop,info,rhs)
  if (info == 0) return
  write(*,*)'luspfac: small pivots, now with LAPACK. l_=',key
  call bandfac(band(knum),n,iap,ja,aa,flop,info)
end subroutine luspfac

subroutine luspsol(knum,n,rhs,flop,info)
!     Solve with factorization knum. rhs is replaced by the solution.
  integer :: knum, n, info
  real(dp) :: rhs(n), flop
  if (allocated(band(knum)%ab)) then
    associate(b => band(knum))
      call dgbtrs('n',n,b%ml,b%mu,1,b%ab,size(b%ab,1),b%ipiv,rhs,n,info)
      flop=2.d0*n*(2*b%ml+b%mu)
    end associate
  else
    call lgrsol(knum,n,rhs,flop,info)
  endif
end subroutine luspsol

subroutine bandfac(b,n,iap,ja,aa,flop,info)
!     Banded LU, arguments as for luspfac
  type(banded) :: b
  integer :: n, iap(n+1), ja(*), info
  real(dp) :: aa(*), flop
  integer :: i, k, md
  b%ml=0
  b%mu=0
  do i=1,n
    if (iap(i+1) == iap(i)) cycle
    b%ml=max(b%ml,i-1-ja(iap(i)+1))
    b%mu=max(b%mu,ja(iap(i+1))+1-i)
  enddo
  md=b%ml+b%mu+1
  allocate(b%ab(md+b%ml,n),b%ipiv(n))
  b%ab=0.d0
  do i=1,n
    do k=iap(i)+1,iap(i+1)
      b%ab(md+i-ja(k)-1,ja(k)+1)=aa(k)
    enddo
  enddo
  call dgbtrf(n,n,b%ml,b%mu,b%ab,size(b%ab,1),b%ipiv,info)
  flop=2.d0*n*b%ml*(b%ml+b%mu)
end subroutine bandfac

end module lusp_mod
