module urfwr0c_mod
  implicit none
  private
  public :: urfwr0c

contains

subroutine urfwr0c(x,nrayelt,nray,nrayelts)
  use param_m, only: dp
  integer :: nray, nrayelts
  integer :: iray, is
  real(dp) :: deps, z16i, z16r, zero
  complex(dp) :: c16i
  complex(dp) :: x(nrayelts,*)
  integer :: nrayelt(*)
!....................................................................
!     For formatted o/p purposes, values of abs(x) .lt. 1.e-300
!     are set equal to 0. (Actually, .gt.1.e-999 OK for format,
!     but some fortrans restricted to .lt.1.e-37).
!....................................................................

  c16i=(0.d0,1.d0)
  deps=1.d-300
  zero=0.d0
  do iray=1,nray
    do is=1,nrayelt(iray)

      z16r=0.5*(x(is,iray)+conjg(x(is,iray)))
      z16i=-c16i*0.5*(x(is,iray)-conjg(x(is,iray)))
      if (abs(z16r) < deps) &
           x(is,iray)=cmplx(zero, z16i)

      if (abs(z16i) < deps) &
           x(is,iray)=cmplx(z16r, zero)

      if (abs(z16r) < deps .and. abs(z16i) < deps) &
           x(is,iray)=cmplx(zero, zero)

    end do
  end do

  return
end subroutine urfwr0c

end module urfwr0c_mod
