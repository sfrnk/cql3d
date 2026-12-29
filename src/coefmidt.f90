module coefmidt_mod
  implicit none
  private
  public :: coefmidt

contains

subroutine coefmidt(c,nn)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use solver_m
  use work_m
  use param_m, only: dp
  integer :: nn
  integer :: i, iyl, j
  real(dp) :: clm, clp, cup, xx

!..................................................................
!     This routine redefines the theta coefficients at the half
!     mesh points (i+1/2). nn=1 means dd; nn=2 means de;
!     nn=3 means df.
!     They are zero near pi and 0 to force zero flux there, at v=0,
!     and at pi/2 with symtrap="enabled".
!..................................................................

  real(dp) :: c(0:iymax,jx)  !YuP[2021-03-12] iy-->iymax

  iyl=iy_(l_) ! For meshy="fixed_mu" iy_(l_) can be less than iy
  xx=-one
  if (nn == 3) xx=one
  c(0:iyl,1)=zero
  do j=2,jx
    clm=c(itl-1,j)
    clp=c(itl+1,j)
    cup=c(itu+1,j)
    do i=1,iyl-1
      c(i,j)=(c(i+1,j)+c(i,j))*.5
    end do
    c(iyl,j)=zero
    c(0,j)=zero
    if (cqlpmod /= "enabled") then  ! near pass/trapped boundary
      c(itl-1,j)=clm
      c(itl,j)=clp
      c(itu-1,j)=xx*clp
      c(itu,j)=cup
    endif
  end do
  if (symtrap == "enabled") c(iyh,1:jx)=zero

  return
end subroutine coefmidt

end module coefmidt_mod
