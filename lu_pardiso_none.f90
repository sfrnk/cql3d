!     Compiled instead of lu_pardiso.f90 without the MKL library.
module lu_pardiso_mod
  use param_m, only: dp
  implicit none
  private
  public :: pdsfac, pdsini, pdssol
  logical, parameter, public :: lpardiso=.false.

contains

subroutine pdsini(nkeys,nnum)
  integer :: nkeys, nnum
end subroutine pdsini

subroutine pdsfac(key,knum,n,iap,ja,aa,flop,info)
  integer :: key, knum, n, iap(n+1), ja(*), info
  real(dp) :: aa(*), flop
  STOP 'pdsfac: compiled without MKL'
end subroutine pdsfac

subroutine pdssol(knum,n,iap,ja,aa,rhs,flop,info)
  integer :: knum, n, iap(n+1), ja(*), info
  real(dp) :: aa(*), rhs(n), flop
  STOP 'pdssol: compiled without MKL'
end subroutine pdssol

end module lu_pardiso_mod
