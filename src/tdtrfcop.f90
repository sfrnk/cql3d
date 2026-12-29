module tdtrfcop_mod
  implicit none
  private
  public :: tdtrfcop

contains

subroutine tdtrfcop(kopt)
  use input_m
  use mesh_m
  use surf_m
  use cqlp_m
  use dist_m
  use trans_m
  integer :: kopt

!..............................................................
!     copy a distribution function to another dist. function
!     Used for different diagnostics.
!
!     CQL3D:
!     kopt= 1: f -> f_ and frn -> f, (before first call to diaggnde)
!     2: fvn -> f (before second call to diaggnde)
!     3: f_ -> f (before third call to diaggnde)
!     CQLP:
!     kopt= 1: f -> f_
!     2: fvn -> f
!     3: f_ -> f (=> 1 and 3 give same f)
!..............................................................

  if (cqlpmod /= "enabled") then
    if (kopt == 1) then
      call dcopy(iyjx2*ngen,f(0,0,1,l_),1,f_(0,0,1,l_),1)
      call dcopy(iyjx2*ngen,frn(0,0,1,l_),1,f(0,0,1,l_),1)
    else if (kopt == 2) then
      call dcopy(iyjx2*ngen,fvn(0,0,1,l_),1,f(0,0,1,l_),1)
    else if (kopt == 3) then
      call dcopy(iyjx2*ngen,f_(0,0,1,l_),1,f(0,0,1,l_),1)
    endif
  else ! (cqlpmod.eq."enabled")
    if (kopt == 1) then
      call dcopy(iyjx2*ngen,f(0,0,1,l_),1,f_(0,0,1,l_),1)
      call dcopy(iyjx2*ngen,fnp1(0,0,1,l_),1,f(0,0,1,l_),1)
    else if (kopt == 2) then
      call dcopy(iyjx2*ngen,fnhalf(0,0,1,l_),1,f(0,0,1,l_),1)
    else if (kopt == 3) then
      call dcopy(iyjx2*ngen,f_(0,0,1,l_),1,f(0,0,1,l_),1)
    endif
  endif
  return
end subroutine tdtrfcop

end module tdtrfcop_mod
