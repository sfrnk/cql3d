!
!
subroutine cfpcoefc
  use input_m
  use mesh_m
  use surf_m
  implicit none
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
end
