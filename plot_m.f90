! Variables of the plot routines.
module plot_m
  use param_m
  implicit none

  integer :: ncplt, nflux, nframe, npltmx, iplot, nplott, isave, nsavet, nirzplt

  character(8) :: mplot(lrorsa)

  real(dp) :: tplot(nplota), tsave(nsavea), tplt3d(nplota)
  real(dp), allocatable :: vpov(:,:), xpar(:), xperp(:), xl(:), xlm(:), dxl(:), &
    ppars(:,:), pprps(:,:), faci(:,:), pparea(:,:), wtfl0(:,:,:), wtflm(:,:,:)
  integer, allocatable :: jmaxxl(:), jflbin(:,:,:)
  integer :: ncount, iplt3d, ipacktp

  !These variables are set to frmod,fr_gyro,
  !beamplse,beampon,beampoff,nbeams
  !from frmod namelist.
  !The namelist is declared in frname.h and
  !passed to the comm.h related subroutines
  !as arguments of subroutine frnfreya
  !Similarly, hibrzp and mfmp1 are from freya
  !routines through frnfreya arguments.
  !Purpose is communication with cql3d.

  !     Contour levels
  real(dp) :: cont(nconta), tempcntr(nconta)

  !     Type of axes: "linlin$", "linlog$", "loglin$" or "loglog$"
  character(7) :: pgscale
  character(8) :: textt(200)

  !     Grid for PGFUNC1, which is called by PGPLOT: v and theta
  real(sp), allocatable :: wxpg(:), wypg(:)
  integer :: iypg, jxpg
end module plot_m
