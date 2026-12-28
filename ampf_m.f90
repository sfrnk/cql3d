! Ampere-Faraday equations.
module ampf_m
  use param_m
  implicit none

  real(dp) :: elecfldc, elecfldb  !V/cm, Added for ampfmod case
  real(dp), allocatable :: elecfldn(:,:,:), delecfld0n(:,:,:), elecn(:,:,:), &
    delecfld0(:,:), psi0bar(:,:)

  !.......................................................................
  !     Arrays allocated in ampfalloc
  !.......................................................................

  real(dp), allocatable :: ampfln(:), ampflh(:), ampflg(:), ampfa(:,:), ampfb(:,:), &
    ampfaa(:,:), ampfc(:), ampf2ebar(:)
end module ampf_m
