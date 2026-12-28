!     Sparse LU for the velocity-space equations with PARDISO, from the
!     Intel MKL library. For lu_method="pardiso", see lusp.f90. !SF[2026-12-28]
!
!     PARDISO keeps about 110 MB of analysis for a 300 x 600 mesh. So it
!     is not kept for each flux surface, but only for the factorizations
!     in use. For each surface just the ordering of the unknowns is kept,
!     which is what takes most of the time; the pattern of nonzeros is
!     the same at each time step.
!     Pivots are taken within blocks of columns only. If that fails for
!     a surface, its matrices are permuted and scaled first, from then on.
!
module lu_pardiso_mod
  use param_m, only: dp, i8
  use lu_pattern_mod, only: lupattern
  use timers_m
  implicit none
  private
  public :: pdsfac, pdsini, pdssol
  logical, parameter, public :: lpardiso=.true.

  type pdsnum                  ! a factorization
    integer(i8) :: pt(64)=0    ! data of PARDISO
    integer :: iparm(64)=0
    integer :: key=0           ! surface for which the analysis was made
    integer(i8) :: kpat=0      ! and its pattern
  end type
  type pdskey                  ! a flux surface
    integer(i8) :: kpat=0
    integer, allocatable :: iperm(:)
    logical :: lmatch=.false.  ! permute and scale first
  end type
  type(pdsnum), allocatable, target :: pnum(:)
  type(pdskey), allocatable, target :: pkey(:)

  integer, parameter :: mtype=11  ! real, not symmetric

  interface
    subroutine pardiso(pt,maxfct,mnum,mtype,iphase,n,a,ia,ja,perm, &
                       nrhs,iparm,msglvl,b,x,ierr)
      import :: dp, i8
      integer(i8) :: pt(64)
      integer :: maxfct, mnum, mtype, iphase, n, ia(*), ja(*), perm(*), &
        nrhs, iparm(64), msglvl, ierr
      real(dp) :: a(*), b(*), x(*)
    end subroutine pardiso
  end interface

contains

subroutine pdsini(nkeys,nnum)
!     nkeys flux surfaces, and up to nnum factorizations at a time.
  integer :: nkeys, nnum
  if (.not.allocated(pnum)) allocate(pkey(nkeys),pnum(nnum))
end subroutine pdsini

subroutine pdsfac(key,knum,n,iap,ja,aa,flop,info)
!     Arguments: see luspfac.
  integer :: key, knum, n, iap(n+1), ja(*), info
  real(dp) :: aa(*), flop
  integer(i8) :: ksum
  type(pdsnum), pointer :: p
  type(pdskey), pointer :: s
  p => pnum(knum)
  s => pkey(key)
  info=0
  flop=0.d0
  ksum=lupattern(n,iap,ja)
  if (allocated(s%iperm) .and. s%kpat /= ksum) then
    deallocate(s%iperm)
    s%lmatch=.false.
  endif
  do
    if (p%key /= key .or. p%kpat /= ksum .or. s%lmatch) &
      call pdsana(p,s,key,ksum,n,iap,ja,aa,info)
    if (info /= 0) return
    call pdscall(p,22,n,iap,ja,aa,s%iperm,aa,aa,info)
    flop=1.d6*p%iparm(19)
    ! iparm(14): pivots that were too small, and were changed
    if (info == 0 .and. p%iparm(14) == 0) exit
    if (s%lmatch) exit
    s%lmatch=.true.
    write(*,*)'pdsfac: small pivots, now with scaling. l_,info=',key,info
  enddo
end subroutine pdsfac

subroutine pdsana(p,s,key,ksum,n,iap,ja,aa,info)
!     Analysis: ordering if there is none yet, and structure of L and U.
  type(pdsnum) :: p
  type(pdskey) :: s
  integer :: key, n, iap(n+1), ja(*), info
  integer(i8) :: ksum
  real(dp) :: aa(*)
  call tmr_start(kt_lusymb)
  if (p%key /= 0) call pdscall(p,-1,n,iap,ja,aa,s%iperm,aa,aa,info)
  p%pt=0
  p%iparm=0
  p%iparm(1)=1     ! values are given here
  p%iparm(2)=0     ! ordering: minimum degree
  p%iparm(10)=13   ! smallest pivot, 1.e-13 of the norm of the matrix
  p%iparm(19)=-1   ! give the number of operations
  p%iparm(35)=1    ! rows and columns count from 0
  if (s%lmatch) then
    p%iparm(11)=1
    p%iparm(13)=1
  elseif (allocated(s%iperm)) then
    p%iparm(5)=1   ! use the ordering iperm
  else
    p%iparm(5)=2   ! put the ordering in iperm
    allocate(s%iperm(n))
    s%kpat=ksum
  endif
  call pdscall(p,11,n,iap,ja,aa,s%iperm,aa,aa,info)
  p%key=key
  p%kpat=ksum
  call tmr_stop(kt_lusymb)
end subroutine pdsana

subroutine pdssol(knum,n,iap,ja,aa,rhs,flop,info)
!     Arguments: see luspsol.
  integer :: knum, n, iap(n+1), ja(*), info
  real(dp) :: aa(*), rhs(n), flop
  real(dp), allocatable :: x(:)
  type(pdsnum), pointer :: p
  p => pnum(knum)
  info=-1
  if (p%key == 0) return
  allocate(x(n))
  call pdscall(p,33,n,iap,ja,aa,pkey(p%key)%iperm,rhs,x,info)
  flop=4.d0*p%iparm(18)  ! iparm(18): nonzeros in L and U
  rhs=x
end subroutine pdssol

subroutine pdscall(p,iphase,n,iap,ja,aa,iperm,b,x,info)
  type(pdsnum) :: p
  integer :: iphase, n, iap(n+1), ja(*), iperm(*), info
  real(dp) :: aa(*), b(*), x(*)
  call pardiso(p%pt,1,1,mtype,iphase,n,aa,iap,ja,iperm,1,p%iparm,0, &
               b,x,info)
end subroutine pdscall

end module lu_pardiso_mod
