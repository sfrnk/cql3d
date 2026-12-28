!     Sparse LU for the velocity-space equations: lu_method="grid",
!     "pardiso" or "umfpack" in impavnc0, and precond="lu" (it3dlu).
!     !SF[2026-12-28]
!     Each has a file, lu_grid.f90, lu_pardiso.f90 and lu_umfpack.f90, with
!     a replacement (*_none.f90) for when it is not used. The last two need
!     a library.
!
module lusp_mod
  use param_m, only: dp
  use lu_grid_mod, only: lgrid, lgrfac, lgrini, lgrsol
  use lu_pardiso_mod, only: lpardiso, pdsfac, pdsini, pdssol
  use lu_umfpack_mod, only: lumfpack, umffac, umfini, umfsol
  implicit none
  private
  public :: luspfac, lusphave, luspini, luspsol
  character(8) :: methlu=" "              ! the solver in use
  character(8), allocatable :: methnum(:) ! and for each factorization

contains

logical function lusphave(method)
!     Is this solver available? method=" ": any of them.
  character(*) :: method
  lusphave=((method == "grid" .or. method == " ") .and. lgrid) .or. &
           ((method == "pardiso" .or. method == " ") .and. lpardiso) .or. &
           ((method == "umfpack" .or. method == " ") .and. lumfpack)
end function lusphave

subroutine luspini(method,nkeys,nnum)
!     Called once, before the first luspfac.
!     nkeys: number of flux surfaces.
!     nnum: how many factorizations can be in use at a time.
  character(*) :: method
  integer :: nkeys, nnum
  if (.not.lusphave(" ")) return
  if (lumfpack) methlu="umfpack"
  if (lpardiso) methlu="pardiso"
  if (lgrid) methlu="grid"
  if (lusphave(method) .and. method /= " ") methlu=method
  if (.not.allocated(methnum)) allocate(methnum(nnum))
  methnum=methlu
  if (methlu == "grid") call lgrini(nnum)
!     With "grid" the others are for matrices with very small pivots
  if (lpardiso .and. methlu /= "umfpack") call pdsini(nkeys,nnum)
  if (methlu == "umfpack" .or. (methlu == "grid" .and. .not.lpardiso)) &
    call umfini(nkeys,nnum)
end subroutine luspini

subroutine luspfac(key,knum,n,iap,ja,aa,flop,info,rhs)
!     Factor the matrix with rows i=1,n: columns ja(k), values aa(k),
!     k=iap(i)+1,iap(i+1). ja counts from 0, and increases in a row.
!     key is the flux surface: work that is the same at each time step is
!     saved for it. The factorization is kept with the number knum, until
!     the next call with the same knum. Threads can call this at the same
!     time, with different key and knum.
!     flop= number of operations. info.ne.0: failed or singular.
!     rhs, if present: the factorization is for one call of luspsol only,
!     with this right-hand side. This saves time and memory for "grid".
  integer :: key, knum, n, iap(n+1), ja(*), info
  real(dp) :: aa(*), flop
  real(dp), optional :: rhs(n)
  methnum(knum)=methlu
  if (methlu == "grid") then
    call lgrfac(key,knum,n,iap,ja,aa,flop,info,rhs)
    if (info == 0 .or. .not.(lpardiso .or. lumfpack)) return
    methnum(knum)="umfpack"
    if (lpardiso) methnum(knum)="pardiso"
    write(*,*)'luspfac: small pivots, now with ',methnum(knum),' l_=',key
  endif
  if (methnum(knum) == "pardiso") then
    call pdsfac(key,knum,n,iap,ja,aa,flop,info)
  else
    call umffac(key,knum,n,iap,ja,aa,flop,info)
  endif
end subroutine luspfac

subroutine luspsol(knum,n,iap,ja,aa,rhs,flop,info)
!     Solve with factorization knum. rhs is replaced by the solution.
  integer :: knum, n, iap(n+1), ja(*), info
  real(dp) :: aa(*), rhs(n), flop
  if (methnum(knum) == "grid") then
    call lgrsol(knum,n,rhs,flop,info)
  elseif (methnum(knum) == "pardiso") then
    call pdssol(knum,n,iap,ja,aa,rhs,flop,info)
  else
    call umfsol(knum,n,iap,ja,aa,rhs,flop,info)
  endif
end subroutine luspsol

end module lusp_mod
