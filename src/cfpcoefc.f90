module cfpcoefc_mod
  use cfpcoefn_mod, only: cfpcoefn
  use cfpcoefr_mod, only: cfpcoefr
  implicit none
  private
  public :: cfpcoefc

contains

subroutine cfpcoefc
  use input_m
  use mesh_m
  use surf_m
  save
!..................................................................
!     Subroutine to handle coefc subroutines
!..................................................................
!
!
  if(relativ == "fully") then
    call cfpcoefr
  else
    call cfpcoefn
  endif
!
  return
end subroutine cfpcoefc

end module cfpcoefc_mod
