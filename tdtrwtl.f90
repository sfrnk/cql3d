!
!
subroutine tdtrwtl
  use input_m
  use mesh_m
  use surf_m
  use solver_m
  use trans_m
  implicit none
  integer :: i, j, k, l

!..............................................................
!     Computes the Chang-Cooper weights for the transport
!     calculation.
!..............................................................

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
