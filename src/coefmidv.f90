module coefmidv_mod
  implicit none
  private
  public :: coefmidv

contains

subroutine coefmidv(c,nn)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use solver_m
  use work_m
  use param_m, only: dp
  integer :: nn
  integer :: i, iyl, j

!..................................................................
!     This routine redefines the velocity mesh points at the
!     half mesh points (j+1/2) so that the fluxes are defined
!     conveniently for differencing. (nn=1 means da; nn=2 means db
!     nn=3 means dc)
!..................................................................

  real(dp) :: c(iymax,0:jx)  !YuP[2021-03-11] iy-->iymax

  iyl=iy_(l_) ! For meshy="fixed_mu" iy_(l_) can be less than iy

!..................................................................
!     special averaging for da and db; accounts for the
!     fact that near v=0, da is proportional to x**3 and
!     db is proportional to x**2. See also the end of this routine.
!..................................................................

  if (nn == 1) then
    do j=2,jx-1
      c(:,j)=x3i(j)*c(:,j) !Note: x3i(j)=one/x(j)**3
    end do
    c(:,1)=c(:,2)
  elseif (nn == 2) then
    do j=2,jx-1
      c(:,j)=x2i(j)*c(:,j) !Note: x2i(j)=one/x(j)**2
    end do
    c(:,1)=c(:,2)
  endif

  c(1:iyl,0)=0.
  do j=1,jx-1
    do i=1,iyl
      c(i,j)=(c(i,j)+c(i,j+1))*.5
    end do
  end do

!..................................................................
!     redefine da at jx+1/2..  note: x(jx)=1.
!..................................................................

  do i=1,iyl
    if (nn /= 1 .or. .not.(c(i,jx) < 0.)) c(i,jx)=zero
  end do

  do j=1,jx
    if (nn /= 3 .and. cqlpmod /= "enabled") then
      c(itl,j)=.25*( c(itl-1,j)/vptb(itl-1,lr_)+ &
                  2.*c(itl+1,j)/vptb(itl+1,lr_)+ &
                     c(itu+1,j)/vptb(itu+1,lr_) &
                                        )*vptb(itl,lr_)
      c(itu,j)=c(itl,j)
    else if (nn == 3) then
      c(1,j)=zero
      c(iyl,j)=zero
    endif
  end do

  if (nn == 3 .and. lbdry0 == "enabled" .and. .not.(advectr > 10.)) &
    c(1:iyl,1)=zero

!..................................................................
!     Back from the special averaging
!..................................................................

  if (nn == 1) then
    do j=1,jx-1
      c(:,j)=xcent3(j)*c(:,j) ! xcent3(j)=xcenter(j)**3
    end do
  elseif (nn == 2) then
    do j=1,jx-1
      c(:,j)=xcensq(j)*c(:,j) ! xcensq(j)=xcenter(j)**2
    end do
  endif

  return
end subroutine coefmidv

end module coefmidv_mod
