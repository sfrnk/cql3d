
SUBROUTINE ADCALC(INUCZ,TE,DENSE,TA,DENSA)
!
!
!**********************************************
!      PERFORM MAIN CALCULATIONS
!**********************************************
!
!
  use param_m, only: dp
  implicit none
  integer :: inucz
  real(dp) :: te, dense, ta, densa
  real(dp) :: zna, zne, zta, zte
!
!----sequre the input
!
  ZTE=TE/1000.
  ZNE=DENSE
  ZTA=TA/1000.
  ZNA=DENSA
!
!----ADCINIT initialize the code
!
  CALL ADCINIT
!
!-----ADCSET sets up the energy levels
!
  CALL ADCSET(INUCZ)
!
!-----ADCERC computes the electron rates
!
  CALL ADCERC(ZTE,ZNE)
!
!-----ADCXR  computes the charge exchange rates
!
  CALL ADCXR(ZNA,ZTA)
!
!-----ADCE computes coronal equilibrium rates and charge state fractions
!
  CALL ADCE(ZTE,ZNE,ZTA,ZNA)
!
  RETURN
END



SUBROUTINE ADCDO(INUCZ,TE,DENSE,TA,DENSA, &
                 ZS,Z2S, EZRAD, EZLOSS, ZDISTR)
!
!*******************************************************
!    CALCULATES AND PUT OURPUT DATA INTO USER ARRAYS
!*******************************************************
!
  use param_m, only: dp
  implicit none
  integer :: inucz
  real(dp) :: te, dense, ta, densa, zs, z2s, ezrad, ezloss
!
  real(dp) :: ZDISTR(*)
!
!-----DO THE CALCULATIONS
!
  CALL ADCALC(INUCZ,TE,DENSE,TA,DENSA)
!
!-----ADCOUT FILLS UP THE USER OUTPUT DATA
!
  CALL ADCOUT(ZS,Z2S,EZRAD,EZLOSS,ZDISTR)
!
  RETURN
END
