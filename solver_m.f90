! Matrices of the iterative solvers (it3dalloc).
module solver_m
  use param_m
  implicit none

  !..................................................................
  !     Allocatable arrays allocated in subroutine it3dalloc
  !     used after subroutine execution.
  !..................................................................

  integer :: lapacki, lapackj, icsrij, icsrip, icsri2, krylov, icsrikry, iwk_ilu, &
    icsrijr, icsrijc

  real(dp), allocatable :: abd_lapack(:,:), a_csr(:), alu(:), w_ilu(:), rhs0(:), &
    sol(:), vv(:), ar_csr(:), ac_csr(:)
  integer, allocatable :: ja_csr(:), ia_csr(:), jlu(:), ju(:), jw_ilu(:), jar_csr(:), &
    iar_csr(:), ipofi(:,:), jac_csr(:), iac_csr(:)

  !..................................................................

  real(dp) :: anecc(nrada), tekev(nrada), tikev(nint1a,nrada), anicc(nint1a,nrada), &
    amass(nint1a), achrg(nint1a), elecf(nrada), rho_(nrada), psiar_(nrada), &
    fpsiar_(nrada), pary(nrada), ppary(nrada), gpary(nrada), ztop_, zbot_, rleft, &
    rright
  integer :: names(10), nspc, ialign9, nx, nz, npsitm

  !-----------------------------------------------------------------------
  !     BEGIN variables for WP... modules for CQLP case
  !-----------------------------------------------------------------------

  character(8) :: analegco

  integer :: iymax, numclas, numindx

  !YuP[2021-02-26] I think lsbptopr,...,sz,...,elparol,elparnw
  !could be dimensioned over 0:ls+1 grid (FPE grid).
  !See below, now in /wp_ls/
  !The other arrays in /wpvec/ are over full lsmax grid (can be larger than ls)
  real(dp) :: enrgypa(ntotala,0:lsa1), vthpar(ntotala,0:lsa1)
end module solver_m
