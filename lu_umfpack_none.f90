!     Compiled instead of lu_umfpack.f90 without the UMFPACK library.
module lu_umfpack_mod
  use param_m, only: dp
  implicit none
  private
  public :: umffac, umfini, umfsol
  logical, parameter, public :: lumfpack=.false.

contains

subroutine umfini(nkeys,nnum)
  integer :: nkeys, nnum
end subroutine umfini

subroutine umffac(key,knum,n,iap,ja,aa,flop,info)
  integer :: key, knum, n, iap(n+1), ja(*), info
  real(dp) :: aa(*), flop
  STOP 'umffac: compiled without UMFPACK'
end subroutine umffac

subroutine umfsol(knum,n,iap,ja,aa,rhs,flop,info)
  integer :: knum, n, iap(n+1), ja(*), info
  real(dp) :: aa(*), rhs(n), flop
  STOP 'umfsol: compiled without UMFPACK'
end subroutine umfsol

end module lu_umfpack_mod
