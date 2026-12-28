SUBROUTINE ADCERC(PTE,PNE)
!
!**********************************************
!     CALL ELECTRON RATE COEFFICIENT ROUTINES
!**********************************************
!
  use param_m, only: dp
  implicit none
  real(dp) :: pte, pne
!
  CALL ADCECI(PTE,PNE)
  CALL ADCDREC(PTE,PNE)
  CALL ADCRREC(PTE,PNE)
  CALL ADCECEX(PTE,PNE)
  CALL ADCBREM(PTE,PNE)
!
  RETURN
END
