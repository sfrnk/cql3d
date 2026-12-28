!
!
subroutine cfpsymt
  implicit integer (i-n), real*8 (a-h,o-z)

!..................................................................
!     Symmetrize about pi/2  (f.p. coefficients)
!..................................................................

  save
  include 'param.h'
  include 'comm.h'


  do k=1,ngen
    do i=1,iyh
      ii=iy_(l_)+1-i !!YuP[2021-03-11] iy-->iy_(l_)
      do j=1,jx
        cal(ii,j,k,l_)=cal(i,j,k,l_)
        cbl(ii,j,k,l_)=cbl(i,j,k,l_)
        cfl(ii,j,k,l_)=cfl(i,j,k,l_)
        ccl(ii,j,k,l_)=-ccl(i,j,k,l_)
        cdl(ii,j,k,l_)=-cdl(i,j,k,l_)
        cel(ii,j,k,l_)=-cel(i,j,k,l_)
      end do
    end do
  end do
  return
end
