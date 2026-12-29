module lossorbm_mod
  implicit none
  private
  public :: lossorbm

contains

subroutine lossorbm(ephi,ksp)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use source_m
  use work_m
  use param_m, only: dp
  integer :: ksp
  real(dp) :: ephi
  integer :: i, j, jsink
  real(dp) :: v02, vd2, vp02, vp2

!..................................................................
!     Mirror loss cone calculation.
!..................................................................

  save

  vp2=2.*ephi*ergtkev/fmass(ksp)
  do i=1,iy
    do j=1,jx
      v02=(vnorm*x(j))**2
      vp02=v02*(coss(i,l_)**2+(1.-psimx(lr_))*sinn(i,l_)**2)
      vd2=vp2-vp02
      if(vd2 < 0.d0) then
        temp1(i,j)=-one
      else
        temp1(i,j)=zero
      endif
    end do
  end do

!..................................................................
!     For case "mirrsnk" f_ in loss hole near x=0.
!..................................................................

  if (lossmode(ksp) == "mirrorcc") then
    call dcopy(iyjx2,temp1(0,0),1,gone(0,0,ksp,indxlr_),1)
  elseif (lossmode(ksp) == "mirrsnk") then
    do i=1,iy
      do j=1,jx
        if(gone(i,j,ksp,lr_) >= -em90  .and. temp1(i,j) == 0.) then
          gone(i,j,ksp,indxlr_)=zero
        else
          gone(i,j,ksp,indxlr_)=-one
        endif
      end do
    end do
  elseif (lossmode(ksp) == "mirrsnk1") then
    do j=2,jx
      if (x(j) >= xsink) go to 50
    enddo
50  continue
    jsink=min(j,jx)
    do i=1,iy
      do j=1,jx
        if(gone(i,j,ksp,lr_) >= -em90  .and. temp1(i,j) == 0.) then
          gone(i,j,ksp,indxlr_)=zero
        elseif(gone(i,j,ksp,lr_) >= -em90  .and. temp1(i,j) == -one &
               .and. j < jsink ) then
          gone(i,j,ksp,indxlr_)=zero
        else
          gone(i,j,ksp,indxlr_)=-one
        endif
      enddo
    enddo

  endif
  return
end subroutine lossorbm

end module lossorbm_mod
