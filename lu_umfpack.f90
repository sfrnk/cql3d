!     Sparse LU for the velocity-space equations with the UMFPACK library
!     (SuiteSparse). For lu_method="umfpack", see lusp.f90. !SF[2026-12-27]
!
!     The matrix is given by rows. UMFPACK takes columns, so it gets
!     the transposed matrix, and solves with the transposed factors.
!     The nonzero pattern of a flux surface is the same at each time
!     step, so the ordering (symbolic analysis) is saved for each
!     surface, and redone only if the pattern changes.
!
module lu_umfpack_mod
  use param_m, only: dp, i8
  use lu_pattern_mod, only: lupattern
  use timers_m
  use iso_c_binding
  implicit none
  private
  public :: umffac, umfini, umfsol
  logical, parameter, public :: lumfpack=.true.

  type(c_ptr), allocatable :: psymb(:)   ! ordering, for each surface
  integer(i8), allocatable :: kpat(:)    ! and its pattern
  type(c_ptr), allocatable :: pnum(:)    ! factorizations
  real(c_double) :: cntl(20)
  integer(c_int), parameter :: iat=1     ! UMFPACK_At: solve A'x=b

  interface
    subroutine umfpack_di_defaults(c) bind(C)
      import
      real(c_double) :: c(*)
    end subroutine
    integer(c_int) function umfpack_di_symbolic(m,n,ap,ai,ax,ps, &
      c,u) bind(C)
      import
      integer(c_int), value :: m,n
      integer(c_int) :: ap(*),ai(*)
      real(c_double) :: ax(*),c(*),u(*)
      type(c_ptr) :: ps
    end function
    integer(c_int) function umfpack_di_numeric(ap,ai,ax,ps,pn, &
      c,u) bind(C)
      import
      integer(c_int) :: ap(*),ai(*)
      real(c_double) :: ax(*),c(*),u(*)
      type(c_ptr), value :: ps
      type(c_ptr) :: pn
    end function
    integer(c_int) function umfpack_di_solve(isys,ap,ai,ax,x,b, &
      pn,c,u) bind(C)
      import
      integer(c_int), value :: isys
      integer(c_int) :: ap(*),ai(*)
      real(c_double) :: ax(*),x(*),b(*),c(*),u(*)
      type(c_ptr), value :: pn
    end function
    subroutine umfpack_di_free_symbolic(ps) bind(C)
      import
      type(c_ptr) :: ps
    end subroutine
    subroutine umfpack_di_free_numeric(pn) bind(C)
      import
      type(c_ptr) :: pn
    end subroutine
  end interface

contains

subroutine umfini(nkeys,nnum)
!     nkeys flux surfaces, and up to nnum factorizations at a time.
  integer :: nkeys, nnum
  if (allocated(psymb)) return
  allocate(psymb(nkeys),kpat(nkeys),pnum(nnum))
  psymb=c_null_ptr
  pnum=c_null_ptr
  call umfpack_di_defaults(cntl)
  ! Positions in Control(), counted from 1; see umfpack.h.
  cntl(6)=3.d0  ! UMFPACK_STRATEGY= symmetric: pattern is nearly
                ! symmetric. Pivots off the diagonal are still
                ! taken when needed for stability.
  cntl(8)=0.d0  ! UMFPACK_IRSTEP: no iterative refinement; the
                ! error is the same as with the LAPACK band solver.
end subroutine umfini

subroutine umffac(key,knum,n,iap,ja,aa,flop,info)
!     Arguments: see luspfac.
  integer :: key, knum, n, iap(n+1), ja(*), info
  real(dp) :: aa(*), flop
  integer(i8) :: ksum
  real(c_double) :: uinfo(90)
  flop=0.d0
  ksum=lupattern(n,iap,ja)
  if (c_associated(psymb(key)) .and. kpat(key) /= ksum) &
    call umfpack_di_free_symbolic(psymb(key))
  if (.not.c_associated(psymb(key))) then
    call tmr_start(kt_lusymb)
    info=umfpack_di_symbolic(n,n,iap,ja,aa,psymb(key),cntl,uinfo)
    call tmr_stop(kt_lusymb)
    kpat(key)=ksum
    if (info /= 0) return
  endif
  if (c_associated(pnum(knum))) call umfpack_di_free_numeric(pnum(knum))
  info=umfpack_di_numeric(iap,ja,aa,psymb(key),pnum(knum),cntl,uinfo)
  flop=uinfo(43)  ! UMFPACK_FLOPS
end subroutine umffac

subroutine umfsol(knum,n,iap,ja,aa,rhs,flop,info)
!     Arguments: see luspsol. The matrix is not used: no refinement.
  integer :: knum, n, iap(n+1), ja(*), info
  real(dp) :: aa(*), rhs(n), flop
  real(dp), allocatable :: x(:)
  real(c_double) :: uinfo(90)
  info=-1
  if (.not.c_associated(pnum(knum))) return
  allocate(x(n))
  info=umfpack_di_solve(iat,iap,ja,aa,x,rhs,pnum(knum),cntl,uinfo)
  flop=uinfo(85)  ! UMFPACK_SOLVE_FLOPS
  rhs=x
end subroutine umfsol

end module lu_umfpack_mod
