!     Sparse LU for the velocity-space equations: lu_method="pardiso" or
!     "umfpack" in impavnc0, and precond="lu" (it3dlu). !SF[2026-12-28]
!     Each library has a file, lu_pardiso.f90 and lu_umfpack.f90, with a
!     replacement (*_none.f90) for when it is not used.
!
module lusp_mod
  use param_m, only: dp
  use lu_pardiso_mod, only: lpardiso, pdsfac, pdsini, pdssol
  use lu_umfpack_mod, only: lumfpack, umffac, umfini, umfsol
  implicit none
  private
  public :: luspfac, lusphave, luspini, luspsol
  logical :: lpds=lpardiso  ! PARDISO, or else UMFPACK

contains

logical function lusphave(method)
!     Is this solver available? method=" ": any of them.
  character(*) :: method
  lusphave=((method == "pardiso" .or. method == " ") .and. lpardiso) .or. &
           ((method == "umfpack" .or. method == " ") .and. lumfpack)
end function lusphave

subroutine luspini(method,nkeys,nnum)
!     Called once, before the first luspfac.
!     nkeys: number of flux surfaces.
!     nnum: how many factorizations can be in use at a time.
  character(*) :: method
  integer :: nkeys, nnum
  if (method == "pardiso") lpds=.true.
  if (method == "umfpack") lpds=.false.
  if (.not.lusphave(" ")) return
  if (lpds) then
    call pdsini(nkeys,nnum)
  else
    call umfini(nkeys,nnum)
  endif
end subroutine luspini

subroutine luspfac(key,knum,n,iap,ja,aa,flop,info)
!     Factor the matrix with rows i=1,n: columns ja(k), values aa(k),
!     k=iap(i)+1,iap(i+1). ja counts from 0, and increases in a row.
!     key is the flux surface: work that is the same at each time step is
!     saved for it. The factorization is kept with the number knum, until
!     the next call with the same knum. Threads can call this at the same
!     time, with different key and knum.
!     flop= number of operations. info.ne.0: failed or singular.
  integer :: key, knum, n, iap(n+1), ja(*), info
  real(dp) :: aa(*), flop
  if (lpds) then
    call pdsfac(key,knum,n,iap,ja,aa,flop,info)
  else
    call umffac(key,knum,n,iap,ja,aa,flop,info)
  endif
end subroutine luspfac

subroutine luspsol(knum,n,iap,ja,aa,rhs,flop,info)
!     Solve with factorization knum. rhs is replaced by the solution.
  integer :: knum, n, iap(n+1), ja(*), info
  real(dp) :: aa(*), rhs(n), flop
  if (lpds) then
    call pdssol(knum,n,iap,ja,aa,rhs,flop,info)
  else
    call umfsol(knum,n,iap,ja,aa,rhs,flop,info)
  endif
end subroutine luspsol

end module lusp_mod
