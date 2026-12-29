module wpchgdy_mod
  implicit none
  private
  public :: wpchgdy

contains

subroutine wpchgdy
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use param_m, only: dp
  integer :: i, ilref
  real(dp) :: zsum0, zsuml

!.......................................................................
!     Adapt dyp5(iyh) and dy(iyh) and related quantities, such that
!
!     sum(i=1,iyh) [cynt2(i,l_)] = sum(i=1,iyh) [cynt2(i,ll)]
!     where ll=1 for CQLP and lrz for CQL3D. This may be useful for
!     meshy=fixed_mu option
!.......................................................................

!.......................................................................
!l    1. Re-define dyp5(iyh,l_)
!.......................................................................

  ilref=1
  if (cqlpmod /= "enabled") ilref=lrz
  if (l_ == ilref) go to 999

  zsum0=0.0
  do i=1,iyh_(ilref)
    zsum0=zsum0+cynt2(i,ilref)/twopi
  end do
  zsuml=0.0
  do i=1,iyh-1
    zsuml=zsuml+cynt2(i,l_)/twopi
  end do
  dyp5(iyh,l_)=2.*(zsum0-zsuml)/sinn(iyh,l_) - dym5(iyh,l_)

!.......................................................................
!l    2. Correct related quantities
!.......................................................................

  dy(iyh,l_)=0.5*(dym5(iyh,l_)+dyp5(iyh,l_))
  dy(iyh+1,l_)=dy(iyh,l_)
  eyp5(iyh,l_)=1./dyp5(iyh,l_)
  dym5(iyh+1,l_)=dyp5(iyh,l_)
  eym5(iyh+1,l_)=eyp5(iyh,l_)
  cynt2(iyh,l_)=dy(iyh,l_)*twopi*sinn(iyh,l_)
  cynt2(iyh+1,l_)=cynt2(iyh,l_)
  twoint(l_)=0.
  do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
    twoint(l_)=twoint(l_)+cynt2(i,l_)
  end do

999 return
end subroutine wpchgdy

end module wpchgdy_mod
