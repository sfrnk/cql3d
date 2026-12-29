module urfwr0_mod
  implicit none
  private
  public :: urfwr0

contains

subroutine urfwr0(x,nrayelt,nray,nrayelts)
  use param_m, only: dp
  integer :: nray, nrayelts
  integer :: iray, is
  real(dp) :: em300
  real(dp) :: x(nrayelts,*)
  integer :: nrayelt(*)
  save em300
  data em300 /1.d-300/
!....................................................................
!     For formatted o/p purposes, values of abs(x) .lt. 1.e-300
!     are set equal to 0. (Formats ok to 1.e-999, but real*8
!     restricted to .gt. 1.e-327 in some fortrans).
!....................................................................

  do iray=1,nray
    do is=1,nrayelt(iray)
      if (abs(x(is,iray)) < em300)  x(is,iray)=0.0
    end do
  end do

  return
end subroutine urfwr0

end module urfwr0_mod
