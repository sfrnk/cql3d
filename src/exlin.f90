module exlin_mod
  implicit none
  private
  public :: exlin

contains

real(dp) function exlin(y1,y2,x1,x2,xx)
  use param_m, only: dp
  real(dp) :: y1, y2, x1, x2, xx
  save
!
!mnt  linear interpolation.
!
  exlin=(y2-y1)/(x2-x1)*(xx-x1)+y1
  return
end function exlin

end module exlin_mod
