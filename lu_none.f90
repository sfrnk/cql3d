!
!
!     lu_none.f: compiled instead of lu_umfpack.f when no sparse
!     solver library is used. Then lu_method="lapack" in impavnc0.
!     !SF[2026-12-27]
!
integer function lusphave()
!     1 if a sparse solver is available, else 0.
  implicit none
  lusphave=0
  return
end
!
!
subroutine luspfac(key,nkeys,knum,n,iap,ja,aa,flop,info)
  use param_m, only: dp
  implicit none
  integer :: key,nkeys,knum,n,iap(*),ja(*),info
  real(dp) :: aa(*),flop
  STOP 'luspfac: compiled without sparse solver'
end
!
!
subroutine luspsol(knum,n,iap,ja,aa,rhs,flop,info)
  use param_m, only: dp
  implicit none
  integer :: knum,n,iap(*),ja(*),info
  real(dp) :: aa(*),rhs(*),flop
  STOP 'luspsol: compiled without sparse solver'
end
