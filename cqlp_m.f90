! CQLP: transport along the magnetic field line.
module cqlp_m
  use param_m
  implicit none

  !YuP: other arrays over full grid (over 1:lsmax or over 1:lrzmax):
  !  tauee,taueeh,starnue, zeff, zeff4, etc.

  !YuP[2021-03-18] Made these arrays into pointers
  !(main reason: more chances to detect out-of-bounds errors)
  ! All these arrays are allocated with (0:ls+1) [ls is FPE grid]
  integer, allocatable :: lsbtopr(:), lsprtob(:)
  real(dp), allocatable :: sz(:), dsz(:), dszm5(:), dszp5(:), eszm5(:), eszp5(:), &
    psis(:), psisp(:), psipols(:), solrs(:), solzs(:), elparol(:), elparnw(:)
  integer, allocatable :: lpm1eff(:,:)  !(0:ls+1,-1:+1)

  !.......................................................................
  !     Arrays allocated in subroutine wpalloc for CQLP
  !.......................................................................

  integer, allocatable :: l_upper(:)  !!! (1:iy)
  integer, allocatable :: ilpm1ef(:,:,:)  !!! (0:iy+1,0:ls+1,-1:+1)  !YuP[2021-03-05] was not added

  real(dp), allocatable :: fnhalf(:,:,:,:)  !(0:iymax+1,0:jx+1,ngen,0:ls+1)
  real(dp), allocatable :: fnp0(:,:,:,:)  !(0:iymax+1,0:jx+1,ngen,0:ls+1)
  real(dp), allocatable :: fnp1(:,:,:,:)  !(0:iymax+1,0:jx+1,ngen,0:ls+1)
  real(dp), allocatable :: dls(:,:,:,:)  !(0:iymax+1,0:jx+1,ngen,0:ls+1)
  real(dp), allocatable :: fedge(:,:,:,:), rhspar(:,:,:), bndmats(:,:,:,:), &
    wcqlb(:,:,:,:), wcqlc(:,:,:,:), wcqle(:,:,:,:), wcqlf(:,:,:,:)
end module cqlp_m
