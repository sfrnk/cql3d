module coefmidt_mod
  use bcast_mod, only: bcast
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
  integer :: i, j
  real(dp) :: xx

!..................................................................
!     This routine redefines the theta coefficients at the half
!     mesh points (i+1/2). nn=1 means dd; nn=2 means de;
!     nn=3 means df.
!..................................................................

  real(dp) :: c(0:iymax,jx)  !YuP[2021-03-12] iy-->iymax

!.......................................................................

  do j=1,jx
    do i=1,iy_(l_)-1  !YuP[2021-03-11] iy-->iy_(l_) here and below
      temp1(i,j)=(c(i+1,j)+c(i,j))*.5
    end do
  end do

!..................................................................
!     set coefficients to zero near pi and 0 to force zero flux there.
!..................................................................

  do j=1,jx
    temp1(iy_(l_),j)=zero !YuP[] was 0.
    temp1(0,j)=zero !YuP[] was 0.
  end do

!..................................................................
!     redefine fluxes near pass/trapped boundary
!..................................................................

  if (cqlpmod /= "enabled") then
    xx=-one !YuP[] was 1.
    if (nn == 3) xx=one !YuP[] was 1 (integer)
    do j=1,jx
      temp1(itl-1,j)=c(itl-1,j)
      temp1(itl,j)=c(itl+1,j)
      temp1(itu-1,j)=xx*temp1(itl,j)
      temp1(itu,j)=c(itu+1,j)
    end do
  endif

!..................................................................
!     set flux=0. at v=0.
!..................................................................

!**Changed 8/19/94, for consistency (bh):      do 6 i=1,iy
  do i=0,iy_(l_)
    temp1(i,1)=zero !YuP[] was 0.
    do j=1,jx
      c(i,j)=temp1(i,j)
    end do
  end do

!..................................................................
!     force 0 theta flux at pi/2.
!..................................................................

  if (symtrap == "enabled") then
    do j=1,jx
      c(iyh,j)=zero !YuP[] was 0.
    end do
  endif

  if (nn /= 3) return

!     minimum of |F| is set to 1.e-40
!YuP[2019-07-08] Why do we need to impose a lower limit on |df(i,j)| ?
! In case of no-RF run, all db,dc,...,df coeffs are zero initially,
! but this resetting below, c(i,j)=em40, makes df(i,j) [and dff()] a non-zero value.
! yup      do 7 j=1,jx
! yup        do 71 i=0,iy
! yup          if(abs(c(i,j)) .le. em40) then
! yup            c(i,j)= sign(em40,c(i,j))
! yup          endif
! yup 71     continue
! yup 7    continue

  call bcast(temp1(0,0),zero,iyjx2)
  return
end subroutine coefmidt

end module coefmidt_mod
