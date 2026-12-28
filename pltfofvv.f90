module pltfofvv_mod
  implicit none
  private
  public :: fofv

contains

subroutine fofv(target,action)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use work_m
  integer :: ip, ip1, jp
  character(*) :: target,action
  save

!...............................................................
!mnt  This routine takes data stored in temp3 in (y,x) coordinates
!     and integrates over theta0 to get tam1 which is, in this case,
!     the isotropized distribution; Int(tam1*2*pi*vnorm**3*x**2*dx) is
!     the density.
!     SCChiu  10/7/94
!      xul,xuu: lower and upper values of x (normalized u)
!      ytl,ytu:  "     "   "      "    "  y (theta0)
!...............................................................

  logical :: trnsfm
  trnsfm=(target == "velocity".and. relativ /= "disabled")

  do jp=1,jx
    tam2(jp)=0.
    do ip=1,iy_(l_)-1  !YuP[2021-03-11] iy-->iy_(l_)
      ip1=ip+1
      tam2(jp)=tam2(jp)+cynt2(ip,l_)*(temp3(ip,jp) &
               +temp3(ip1,jp))
    enddo
    tam1(jp)=tam2(jp)/twopi
  enddo

  return
end subroutine fofv

end module pltfofvv_mod
