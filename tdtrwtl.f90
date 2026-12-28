!
!
subroutine tdtrwtl
  implicit integer (i-n), real*8 (a-h,o-z)

!..............................................................
!     Computes the Chang-Cooper weights for the transport
!     calculation.
!..............................................................

  include 'param.h'
  include 'comm.h'

  do k=1,ngen
    do j=1,jx
      do l=0,lrors-1
        do i=1,iymax
          dl(i,j,k,l)=.5
        end do
      end do
    end do
  end do

  return
end
