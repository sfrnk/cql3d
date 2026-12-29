module tdinterp_mod
  use error_m, only: run_error, txt
  implicit none
  private
  public :: tdinterp

contains

subroutine tdinterp(ilow,iup,x,y,nold,xnew,ynew,nnew)
  use mpi_m
  use param_m, only: dp
  integer :: nold, nnew
  integer :: i, iord

!..................................................................
!     This subroutine uses the NCAR cubic spline routines to calculate
!     ynew as a function of xnew given y as a function of x.  The
!     boundary conditions are specified as follows:
!     ilow : 'zero', set derivative at lower x value to zero
!     'free', let derivative at lower x value be free
!     iup  : 'zero', set derivative at upper x value to zero
!     'free', let derivative at upper x value be free
!..................................................................
! YuP[2018-09-19] Noticed that sometimes Te is getting to
! negative values at plasma edge.
! It is related to interpolation by subroutine tdinterp().
! When tdinterp() is called by profiles.f90,
! at the last (upper) point in ryain-coordinate,
! it uses iup="free" boundary condition, which means
! the first derivative is calculated by fitting a cubic to 4 last points
! in original arrays. This procedure may give the interpolated value
! of Te() at the last point in rya() a zero or negative value.
! To avoid such condition, an additional option is added
! for calling tdinterp() with iup="linear",
! which means that the derivative
! is set from the last two points in original array,
!   cd2(nold)= (y(nold)-y(nold-1))/(x(nold)-x(nold-1)),
! where x() corresponds to ryain() array, nold==njene.

  integer, parameter :: kjx = 5000
  integer, parameter :: kjx3p1 = 3*kjx+1
  real(dp) :: xnew(nnew),ynew(nnew),x(nold),y(nold)
  real(dp) :: tab(3), d2(kjx), work(kjx3p1)
  integer :: itab(3), i0p(2)
  real(dp) :: xt(kjx),yt(kjx)
  character(*) :: ilow,iup

!..................................................................
!     must assure that x(1).le.x(2)....
!..................................................................

  if(x(2) <= x(1)) go to 10
  iord=0
  if(nold > kjx) go to 100
60 continue

  if(ilow == "zero") then
    i0p(1)=2
    d2(1)=0.d0
  elseif(ilow == "free") then
    ! i0p(1)= 4  the first derivative at x(1) is
    ! calculated by fitting a cubic to points
    ! x(1) through x(4).
    i0p(1)=4
  else ! "linear" !YuP[2018-09-19] added
    i0p(1)=2
    ! i0p(1)= 2  first derivative given at x(1).
    ! Get it from first two points in (x,y) arrays:
    d2(1)=(y(2)-y(1))/(x(2)-x(1))
  endif

  if (iup == "zero") then
    i0p(2)=2
    d2(nold)=0.d0 ! zero deriv.
  elseif(iup == "free") then
    ! i0p(2)= 4  the first derivative at x(iup) is
    ! calculated by fitting a cubic to points
    ! x(iup-3) through x(iup).
    i0p(2)=4
  else ! "linear" !YuP[2018-09-19] added
    i0p(2)=2
    ! i0p(2)= 2  first derivative given at x(iup).
    ! Get it from last two points in (x,y) arrays:
    d2(nold)=(y(nold)-y(nold-1))/(x(nold)-x(nold-1))
  endif

  call coeff1(nold,x,y,d2,i0p,1,work)
  itab(1)=1
  itab(2)=0
  itab(3)=0
  do i=1,nnew
    call terp1(nold,x,y,d2,xnew(i),1,tab,itab)
    ynew(i)=tab(1)
  end do
  if(iord == 0) return
  do i=1,nold
    x(i)=xt(i)
    y(i)=yt(i)
  end do
  return
10 continue
  iord=1
  do i=1,nold
    xt(i)=x(i)
    yt(i)=y(i)
  end do
  do i=1,nold
    x(i)=xt(nold+1-i)
    y(i)=yt(nold+1-i)
  end do
  go to 60
100 call run_error('tdinterp','error in the program: more points than kjx='//txt(kjx))
end subroutine tdinterp

end module tdinterp_mod
