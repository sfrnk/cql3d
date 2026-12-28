module pltlosc_mod
  use pltcont_mod, only: pltcont
  implicit none
  private
  public :: pltlosc

contains

subroutine pltlosc
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use source_m
  use work_m
  use param_m, only: dp
  integer :: i, j, k
  real(dp) :: suu
!
!     Plot contours of the loss region..
!
!     Modified from Graflib to pgplot calls by Yuri Petrov, 090727,
!     using PGPLOT + GRAFLIBtoPGPLOT.f routines (put in pltmain.f90).
!

  if (noplots == "enabled1") return

  do k=1,ngen
    suu=0.
    do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
      do j=1,jx
        if(gone(i,j,k,lgone(indxlr_)) < -.9) then
          temp1(i,j)=vnorm*x(j)*f(i,j,k,l_)/tau(i,lr_)
        elseif (gone(i,j,k,lgone(indxlr_)) > 0.) then
          temp1(i,j)=0.
        elseif (gone(i,j,k,lgone(indxlr_)) <= 0.) then
          temp1(i,j)=vnorm*x(j)*f(i,j,k,l_) &
            *(-gone(i,j,k,lgone(indxlr_)))/tau(i,lr_)
        else
          temp1(i,j)=gone(i,j,k,lgone(indxlr_))*f(i,j,k,l_)
        endif
        if (temp1(i,j) /= zero) suu=temp1(i,j)
      end do
    end do
    if (suu == 0.) go to 92003

    write(t_,588) k
588 format("Loss due to lossmode(k) and torloss(k), k=",i5)
    CALL PGPAGE
    call pltcont(k,1,t_,8) ! itype=8 for pltlosc
92003 continue
  end do
  return
end subroutine pltlosc

end module pltlosc_mod
