module adcerc_mod
  use adcbrm_mod, only: adcbrem
  use adcdrc_mod, only: adcdrec
  use adcei_mod, only: adceci
  use adcexc_mod, only: adcecex
  use adcrrc_mod, only: adcrrec
  implicit none
  private
  public :: adcerc

contains

SUBROUTINE ADCERC(PTE,PNE)
!
!**********************************************
!     CALL ELECTRON RATE COEFFICIENT ROUTINES
!**********************************************
!
  use param_m, only: dp
  real(dp) :: pte, pne
!
  CALL ADCECI(PTE,PNE)
  CALL ADCDREC(PTE,PNE)
  CALL ADCRREC(PTE,PNE)
  CALL ADCECEX(PTE,PNE)
  CALL ADCBREM(PTE,PNE)
!
  RETURN
end subroutine adcerc

end module adcerc_mod
