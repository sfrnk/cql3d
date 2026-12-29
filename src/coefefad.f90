module coefefad_mod
  use coefefld_mod, only: coefefld
  implicit none
  private
  public :: coefefad

contains

subroutine coefefad(k)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use cqlp_m
  use fpcoef_m
  use work_m
  use param_m, only: dp
  integer :: k
  integer :: i, j
  real(dp) :: ztrda, ztrdd

!..................................................................
!     This routine adds in the contribution of the D.C. electric
!     field to the coefficients used for time advancement.
!..................................................................

!.......................................................................
!l    Include electrostatic field
!.......................................................................

  if (lcetx /= l_) call coefefld
  do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
    if(cqlpmod == "enabled") then !YuP[2021-03-18] Added
      ztrda=-elparnw(l_)*charge/vnorm*coss(i,l_) !elparnw(): only for CQLP
      ztrdd= elparnw(l_)*charge/vnorm*sinn(i,l_)**2
    else
      ztrda=0.d0
      ztrdd=0.d0
    endif
    do j=1,jx
      da(i,j)=da(i,j)+bnumb(k)/fmass(k)*(elecfld(lr_)*cex(i,j)+ &
        ztrda*xsq(j))
      dd(i,j)=dd(i,j)+bnumb(k)/fmass(k)*(elecfld(lr_)*cet(i,j)+ &
        ztrdd*x(j))
    end do
  end do

  return
end subroutine coefefad

end module coefefad_mod
