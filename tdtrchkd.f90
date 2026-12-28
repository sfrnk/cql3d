module tdtrchkd_mod
  use bcast_mod, only: bcast
  implicit none
  private
  public :: tdtrchkd

contains

subroutine tdtrchkd(f1,vp,densty)
  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use work_m
  integer :: i, j, k, l

!.............................................................
!     This routine computes the density of species f1, given
!     that vpint=vp(lrindx). This will work for arrays defined on
!     radial as well as the velocity mesh.
!.............................................................

  real(dp) :: f1(0:iyp1,0:jxp1,ngen,0:*),vp(iy,lrza)
  real(dp) :: densty(ngen,lrza)
  if (iactst == "disabled") return

  do k=1,ngen
    do l=1,lrors
      call bcast(tam1,zero,jx)
      do i=1,iy_(l)
        do j=1,jx
          tam1(j)=tam1(j)+f1(i,j,k,l)*vp(i,lrindx(l))
        end do
      end do
      densty(k,l)=0.
      do j=1,jx
        densty(k,l)=densty(k,l)+tam1(j)*cint2(j)
      end do
    end do
  end do
  return
end subroutine tdtrchkd

end module tdtrchkd_mod
