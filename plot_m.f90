! When to write data for plots (pltfile.f90), and the mesh of fl.
module plot_m
  use param_m
  implicit none

  integer :: iplot, nplott, isave, nsavet, nirzplt

  character(8) :: mplot(lrorsa)

  real(dp) :: tplot(nplota), tsave(nsavea), tplt3d(nplota)
  real(dp), allocatable :: vpov(:,:), xpar(:), xperp(:), xl(:), xlm(:), dxl(:), &
    ppars(:,:), pprps(:,:), faci(:,:), pparea(:,:), wtfl0(:,:,:), wtflm(:,:,:)
  integer, allocatable :: jmaxxl(:), jflbin(:,:,:)
  integer :: ncount, iplt3d, ipacktp

  !These variables are set to frmod,fr_gyro,
  !beamplse,beampon,beampoff,nbeams
  !from frmod namelist.
  !The namelist is declared in fr_input_m.f90 and
  !passed on as arguments of subroutine frnfreya
  !Similarly, hibrzp and mfmp1 are from freya
  !routines through frnfreya arguments.
  !Purpose is communication with cql3d.
end module plot_m
