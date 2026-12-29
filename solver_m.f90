! Radial coupling for the iterative solver it3drv, and other data.
module solver_m
  use param_m
  implicit none

  !..................................................................
  !     Radial terms of the equations for soln_method="it3drv", by rows
  !     (tdtranspn), and the place of each pitch angle in the equations.
  !     Allocated in it3dslv for the surfaces of this rank.
  !..................................................................

  real(dp), allocatable :: ar_csr(:)
  integer, allocatable :: jar_csr(:), iar_csr(:), ipofi(:,:)

  !..................................................................

  real(dp) :: anecc(nrada), tekev(nrada), tikev(nint1a,nrada), anicc(nint1a,nrada), &
    amass(nint1a), achrg(nint1a), elecf(nrada), rho_(nrada), psiar_(nrada), &
    fpsiar_(nrada), pary(nrada), ppary(nrada), gpary(nrada), ztop_, zbot_, rleft, &
    rright
  integer :: names(10), nspc, nx, nz, npsitm

  !-----------------------------------------------------------------------
  !     BEGIN variables for WP... modules for CQLP case
  !-----------------------------------------------------------------------

  character(8) :: analegco

  integer :: iymax, numclas, numindx

  !Over the full lsmax grid (can be larger than ls)
  real(dp) :: enrgypa(ntotala,0:lsa1), vthpar(ntotala,0:lsa1)
end module solver_m
