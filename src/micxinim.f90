module micxinim_mod
  implicit none
  private
  public :: micxinim

contains

subroutine micxinim
  use mesh_m
  use surf_m
  integer :: i

!......................................................................
!     Creates a single integration coefficient. (if l_.eq.lmdpln_):
!     2*pi*sin(theta0)*|cos(theta0)|*tau*d(theta0), tau with no v.
!......................................................................

        !This subr. is only called when if l_=lmdpln_
        !For CQLP, l_=lmdpln_=1

  do i=1,iy_(l_)
    vpint(i,lr_)=cynt2(i,l_)*abs(coss(i,l_))*tau(i,lr_)
  end do

  return
end subroutine micxinim

end module micxinim_mod
