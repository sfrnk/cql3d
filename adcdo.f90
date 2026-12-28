
SUBROUTINE ADCALC(INUCZ,TE,DENSE,TA,DENSA)
!
!
!**********************************************
!      PERFORM MAIN CALCULATIONS
!**********************************************
!
!
  IMPLICIT REAL*8 (A-H,O-Z)
  IMPLICIT INTEGER (I-N)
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
  IMPLICIT REAL*8 (A-H,O-Z)
  IMPLICIT INTEGER (I-N)
!
  DIMENSION ZDISTR(*)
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
