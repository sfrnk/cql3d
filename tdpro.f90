module tdpro_mod
  implicit none
  private
  public :: tdpro

contains

real(dp) function tdpro(psi,rplasm,acoef)
  use param_m, only: dp
  real(dp) :: psi, rplasm
  integer :: i
  real(dp) :: arg, x, x2
!..................................................................
!     Calculate ASDEX YAG1 type profiles.
!     acoef(i),i=1,4  must be specified.
!..................................................................

  real(dp) :: acoef(4)

  x = rplasm*psi
  x2=x*x
  arg = acoef(4)
  do i=1,3
    arg = arg*x2 + acoef(4-i)
  end do
  tdpro = exp(arg)
  return
end function tdpro

end module tdpro_mod
