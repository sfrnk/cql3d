! State of the current surface: tdnflxs(ll) sets l_, lr_, itl, itu, n, ... for it. Also the time step
! and the surfaces that belong to this MPI rank (ownsurf).
module surf_m
  use param_m
  implicit none

  !.......................................................................
  !     variables that take on the values assigned to parameters.
  !.......................................................................

  integer :: iyjx
  integer, allocatable :: n_(:)
  real(dp), allocatable :: time_(:)

  integer, allocatable :: nefiter_(:)  !(lrors)! counts iterations of el.field for each flux surface
  integer :: iyh, itl, itu, l_, lr_, indxlr_, indxls_, lmdpln_, ls_, n
  real(dp) :: rovsf, rovscf, rbgn, tei, timet
  integer :: nefiter  ! counts iterations for el.field (efswtch="method5")
  integer :: it_ampf  !iteraction counter for ampfmod case

  !     Surfaces owned by this MPI rank, see ownsurf.f
  logical :: lown_
  integer :: iowner(lrorsa), l1own, l2own

  !     Surface for which cet, cex and synca, syncd were computed
  integer :: lcetx, lsync

  !     Arrays of options which are off have one surface, which is used
  !     for all: gone(i,j,k,lgone(l)), and spasou(i,j,k,lspas_), with
  !     lspas_=min(l_,nspas) set in tdnflxs.
  integer :: lgone(lrorsa), lspas_, nspas

  ! Surface index of the coefficients: cal ... cfl, eal, ebl, scal and di have
  ! lcof_, dj has ldj_, and fxsp has lfxsp_. It is l_ if the array is kept for all
  ! surfaces of this rank (lkeepc, lkeepdj, lkeepfx, set by ownalloc). Otherwise it
  ! is the number of the thread: only the surface which it works on is stored.
  integer :: lcof_, ldj_, lfxsp_
  logical :: lkeepc = .true., lkeepdj = .true., lkeepfx = .true.

  ! Each thread can work on another surface. At the start of a parallel region
  ! these are undefined, except on the master thread: call tdnflxs.
  !$omp threadprivate(iyjx, iyh, itl, itu, l_, lr_, indxlr_, indxls_, lmdpln_, ls_, n, &
  !$omp&  rovsf, rovscf, rbgn, tei, timet, lown_, lcetx, lsync, lspas_, lcof_, ldj_, lfxsp_)
end module surf_m
