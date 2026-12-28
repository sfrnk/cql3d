!     Compiled instead of lu_grid.f90 with SPARSELU=none, or without "grid".
module lu_grid_mod
  use param_m, only: dp
  implicit none
  private
  public :: lgrfac, lgrini, lgrsol
  logical, parameter, public :: lgrid=.false.

contains

subroutine lgrini(nnum)
  integer :: nnum
end subroutine lgrini

subroutine lgrfac(key,knum,n,iap,ja,aa,flop,info,rhs)
  integer :: key, knum, n, iap(n+1), ja(*), info
  real(dp) :: aa(*), flop
  real(dp), optional :: rhs(n)
  STOP 'lgrfac: compiled without lu_grid'
end subroutine lgrfac

subroutine lgrsol(knum,n,rhs,flop,info)
  integer :: knum, n, info
  real(dp) :: rhs(n), flop
  STOP 'lgrsol: compiled without lu_grid'
end subroutine lgrsol

end module lu_grid_mod
