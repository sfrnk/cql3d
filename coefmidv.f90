module coefmidv_mod
  use bcast_mod, only: bcast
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
  integer :: i, j
  save

!..................................................................
!     This routine redefines the velocity mesh points at the
!     half mesh points (j+1/2) so that the fluxes are defined
!     conveniently for differencing. (nn=1 means da; nn=2 means db
!     nn=3 means dc)
!..................................................................

  real(dp) :: c(iymax,0:jx)  !YuP[2021-03-11] iy-->iymax

!..................................................................
!     special averaging for da and db; accounts for the
!     fact that near v=0, da is proportional to x**3 and
!     db is proportional to x**2. also see loops 210, 220 at
!     the end of this routine.
!..................................................................

  if (nn == 1) then
!     note: x(jx)=1.
    do j=2,jx-1
      call dscal(iymax,x3i(j),c(1,j),1) !Note: x3i(j)=one/x(j)**3
    end do
    call dcopy(iymax,c(1,2),1,c(1,1),1)
  elseif (nn == 2) then
    do j=2,jx-1
      call dscal(iymax,x2i(j),c(1,j),1) !Note: x2i(j)=one/x(j)**2
    end do
    call dcopy(iymax,c(1,2),1,c(1,1),1)
  endif
  do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_) here and below
    do j=1,jx-1
      temp1(i,j)=(c(i,j)+c(i,j+1))*.5
    end do
  end do

!..................................................................
!     redefine da at jx+1/2..
!..................................................................

  if (nn == 1) then
    do i=1,iy_(l_)
      if(c(i,jx) < 0.) then
        temp1(i,jx)=c(i,jx)
      else
        temp1(i,jx)=zero
      endif
    end do

!..................................................................
!     redefine db and dc to zero near j=jx
!..................................................................

  else
    do i=1,iy_(l_)
      temp1(i,jx)=zero !YuP[] was 0.
    end do
  endif

!..................................................................
!     Redefine da and db at the pass-trapped boundaries
!..................................................................

  if (nn /= 3 .and. cqlpmod /= "enabled") then
    do j=1,jx
      temp1(itl,j)=.25*( temp1(itl-1,j)/vptb(itl-1,lr_)+ &
                      2.*temp1(itl+1,j)/vptb(itl+1,lr_)+ &
                         temp1(itu+1,j)/vptb(itu+1,lr_) &
                                            )*vptb(itl,lr_)
      temp1(itu,j)=temp1(itl,j)
    end do

!..................................................................
!     Set dc=0 at pi and 0
!     Effectively implements bc df/d(theta) = 0 at pi and 0
!..................................................................

  else if (nn == 3) then
    do j=1,jx
      temp1(1,j)=zero !YuP[] was 0.
      temp1(iy_(l_),j)=zero !YuP[] was 0.
    end do
  endif

!..................................................................
!     set value of coefficients near zero to force zero flux at v=0
!..................................................................

  do i=1,iy_(l_)
    c(i,0)=0.
    if (nn <= 2 .or. lbdry0 /= "enabled" .or. advectr > 10.) then
      c(i,1)=temp1(i,1)
    else
      c(i,1)=zero !YuP[] was 0.
    endif
    do j=2,jx
      c(i,j)=temp1(i,j)
    end do
  end do
  if (nn /= 2) goto 9
!YuP[2019-07-08] Why do we need to impose a lower limit on abs(b(i,j))?
! In case of no-RF run, all db,dc coeffs are zero initially,
! but this resetting below, c(i,j)=em40, makes db(i,j) a non-zero value,
! and it results in non-zero values of RF power in diagentr(*,lefct=3)
9 continue

!..................................................................
!     special averaging for da,db
!..................................................................

  if (nn == 1) then
    do j=1,jx-1
      call dscal(iymax,xcent3(j),c(1,j),1) ! xcent3(j)=xcenter(j)**3
    end do
  elseif (nn == 2) then
    do j=1,jx-1
      call dscal(iymax,xcensq(j),c(1,j),1) ! xcensq(j)=xcenter(j)**2
    end do
  endif

  call bcast(temp1(0,0),zero,iyjx2)

  return
end subroutine coefmidv

end module coefmidv_mod
