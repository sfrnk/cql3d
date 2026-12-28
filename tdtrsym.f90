!
!
subroutine tdtrsym
  use input_m
  use mesh_m
  use surf_m
  use trans_m
  implicit none
  integer :: i, i_, j, k, l

  do k=1,ngen
    do l=1,lrors-1
      do i=itl_(l),iyh_(l)
        i_=iy_(l)+1-i
        do j=1,jx
          frn(i,j,k,l)=(frn(i,j,k,l)+frn(i_,j,k,l))*.5
          frn(i_,j,k,l)=frn(i,j,k,l)
        end do
      end do
    end do
  end do
  return
end
