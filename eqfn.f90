module eqfn_mod
  use eqwrng_mod, only: eqwrng
  implicit none
  private
  public :: eqfn

contains

real(dp) function eqfn(e,scalfct)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use param_m, only: dp
  real(dp) :: e, scalfct

!..................................................................
!     This routine returns ad-hoc psi as a function of e.
!..................................................................

  if (eqmodel == "power") then
    if (e == zero) then
      eqfn=one
    else
      eqfn=scalfct*e**eqpower
    endif
  else
    call eqwrng(5)
  endif
  return
end function eqfn

end module eqfn_mod
