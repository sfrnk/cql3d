module pack21_mod
  implicit none
  private
  public :: ipack21, pack21, unpack21

contains

subroutine pack21(a,ibot,itop,jbot,jtop,b,iy,jx)
  use param_m, only: dp
  integer :: ibot, itop, jbot, jtop, iy, jx
  integer :: i1, j

!.......................................................................
!     It sometimes becomes necessary to take a
!     2-D array dimensioned ibot:itop by jbot:jtop
!     and repack it as though it were
!     dimensioned 1:iy by 1:jx, starting at a(1,1).
!     This routine does this, transfering relevant data
!     from array a to b.
!.......................................................................

  save
  real(dp) :: a(ibot:itop,jbot:jtop)
  real(dp) :: b(iy*jx)
  b=0.d0
  do j=1,jx
    i1=(j-1)*iy+1
    call dcopy(iy,a(1:iy,j),1,b(i1:i1+iy-1),1) ! a-->b
  end do
  return
end subroutine pack21

subroutine unpack21(a,ibot,itop,jbot,jtop,b,iy,jx)
  use param_m, only: dp
  integer :: ibot, itop, jbot, jtop, iy, jx
  integer :: i1, j

!.......................................................................
!     This is the inverse of subroutine pack21.
!     It sometimes becomes necessary to take a
!     2-D array b dimensioned 1:iy,1:jx starting at b(1,1)
!     and repack it as though it were dimensioned
!     ibot:itop by jbot:jtop starting at a(ibot,jbot).
!     This routine does this, transfering relevant data
!     from array b to a.
!.......................................................................

  save
  real(dp) :: a(ibot:itop,jbot:jtop)
  real(dp) :: b(iy*jx)
  a=0.d0 !YuP[2019-06-08]was call bcast(a,zero,(itop-ibot+1)*(jtop-jbot+1))
  do j=1,jx
    i1=(j-1)*iy+1
    call dcopy(iy,b(i1:i1+iy-1),1,a(1:iy,j),1) ! b-->a
  end do
  return
end subroutine unpack21

subroutine ipack21(ia,ibot,itop,jbot,jtop,ib,iy,jx)
  integer :: ibot, itop, jbot, jtop, iy, jx
  integer :: i, i1, j

!.......................................................................
!     It sometimes becomes necessary to take a
!     2-D array dimensioned ibot:itop by jbot:jtop
!     and repack it as though it were
!     dimensioned 1:iy by 1:jx, starting at a(1,1).
!     This routine does this, transfering relevant data
!     from array a to b.
!     This routine does this, transfering relevant data from
!     array ia to ib.
!.......................................................................

  save
  integer :: ia(ibot:itop,jbot:jtop)
  integer :: ib(iy*jx)
  do j=1,jx
    i1=(j-1)*iy+1
    do i=0,iy-1
      ib(i1+i)=ia(1+i,j)
    enddo
  enddo
  return
end subroutine ipack21

end module pack21_mod
