module cfpsymt_mod
  implicit none
  private
  public :: cfpsymt

contains

subroutine cfpsymt
  use input_m
  use mesh_m
  use surf_m
  use fpcoef_m
  integer :: i, ii, j, k

!..................................................................
!     Symmetrize about pi/2  (f.p. coefficients)
!..................................................................


  do k=1,ngen
    do i=1,iyh
      ii=iy_(l_)+1-i !!YuP[2021-03-11] iy-->iy_(l_)
      do j=1,jx
        cal(ii,j,k,lcof_)=cal(i,j,k,lcof_)
        cbl(ii,j,k,lcof_)=cbl(i,j,k,lcof_)
        cfl(ii,j,k,lcof_)=cfl(i,j,k,lcof_)
        ccl(ii,j,k,lcof_)=-ccl(i,j,k,lcof_)
        cdl(ii,j,k,lcof_)=-cdl(i,j,k,lcof_)
        cel(ii,j,k,lcof_)=-cel(i,j,k,lcof_)
      end do
    end do
  end do
  return
end subroutine cfpsymt

end module cfpsymt_mod
