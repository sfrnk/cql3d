module impnorm_mod
  implicit none
  private
  public :: impnorm

contains

subroutine impnorm(xnorm,a,rhs,nn)
  use param_m, only: dp
  integer :: nn
  real(dp) :: xnorm, rhs
  integer :: i

!..................................................................
!     This routine normalizes the matrix a so that the maximum
!     coefficient for each equation is of order 1.
!..................................................................
  real(dp) :: a(nn)

  xnorm=0.d0
  do i=1,nn
    xnorm=xnorm+dabs(a(i))
  end do

  if (xnorm > 0.d0) then
    rhs=rhs/xnorm
    do i=1,nn
      a(i)=a(i)/xnorm
    end do
  endif

  return
end subroutine impnorm

end module impnorm_mod
