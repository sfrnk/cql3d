module adce_mod
  implicit none
  private
  public :: adce

contains

SUBROUTINE ADCE(ZTE,ZNE,ZTA,ZNA)
!
!*************************************************************
!     CALCULATE CORONAL EQUILIBRIUM (INCLUDING CHARGE
!     EXCHANGE RECOMBINATION, IF PRESENT) USING THE IONIZATION,
!     RECOMBINATION, AND RADIATION RATES
!     STORED IN THE APPROPRIATE ARRAYS BY PREVIOUS CALLS
!     TO ADCSET, ADCERC, AND ADCBCXR.
!*************************************************************
!

  use adc_m
  use param_m, only: dp
  real(dp) :: zte, zne, zta, zna
  integer :: icntr, ii, ipass, iqfrac, j, jq, jspc
  real(dp) :: rosml, s, zfrcmx, zg, zpsum
!
!
!
!
!
  real(dp) :: ZIONT(100), ZRECT(100), ZRADT(100)
  real(dp) :: ZI(1), ZRE(1), ZRA(1)
!
  ROSML=1.d-37
!
!     FILL TOTAL IONIZATION, RECOMBINATION, AND RADIATION ARRAYS
!
  DO JSPC = 1, NSPC
    ZIONT(JSPC) = RCLION(JSPC)
    ZRECT(JSPC) = RRAREC(JSPC) + RDIREC(JSPC) + RCXREC(JSPC)
    ZRADT(JSPC) = RADRRC(JSPC) + RADDRC(JSPC) + RADCLX(JSPC) &
                               + RADBRM(JSPC) + RADBCX(JSPC)
  end do
!
!
!     FIRST GUESS AT MAXIMUM SPECIES
!
15 DO JQ = 1 , NSPC
    IF(ZRECT(JQ) >= ZIONT(JQ))GO TO 21
  end do
  JQ = NSPC
21 ICNTR = JQ
  IPASS = 1
!
!     INITIALIZE CEFRAC ARRAY
!
25 DO JQ = 1,NSPC
    CEFRAC(JQ) = 0.
  end do
  CEFRAC(ICNTR) = 1.
!
!     IF ICNTR IS FULLY STRIPPED WORK DOWN IN IONIZ ONLY
!
  IF(ICNTR == NSPC)GO TO 35
!
!     WORK UP FROM ICNTR SPECIES (TOWARDS HIGHER IONIZ STATES)
!
  II = ICNTR + 1
!
  DO JQ = II,NSPC
    CEFRAC(JQ) = CEFRAC(JQ-1) * ZIONT(JQ-1) / ZRECT(JQ)
    IF(CEFRAC(JQ) < 1.E-10*CEFRAC(ICNTR)) GO TO 32
  end do
!
!     IF ICNTR IS NEUTRAL WE'RE DONE
!
32 IF(ICNTR == 1)GO TO 42
!
!     WORK DOWN FROM ICNTR SPECIES
!
35 II = ICNTR - 1
  DO J = 1,II
    JQ = II - J + 1
    CEFRAC(JQ) = CEFRAC(JQ+1) * ZRECT(JQ+1) / ZIONT(JQ)
    IF(CEFRAC(JQ) < 1.E-10*CEFRAC(ICNTR)) GO TO 42
  end do
!
!
42 IF(IPASS == 2)GO TO 49
!
!     END OF FIRST PASS - FIND NEW MAX SPECIES AND ITERATE
!
  IPASS = 2
  ZFRCMX = 0.
  DO JQ = 1, NSPC
    IF(CEFRAC(JQ) < ZFRCMX)cycle
    ZFRCMX = CEFRAC(JQ)
    IQFRAC = JQ
  end do
  ICNTR = IQFRAC
  GO TO 25
!
!
49 ZPSUM = 0.
  DO JQ = 1, NSPC
    ZPSUM = ZPSUM + CEFRAC(JQ)
  end do
!
!     NORMALIZE SPECIES FRACTIONS
!
  DO JQ = 1, NSPC
    CEFRAC(JQ) = CEFRAC(JQ) / ZPSUM
  end do

!
!     COMPUTE RADIATION RATE
!
  CERAD = 0.
  DO JQ = 1, NSPC
    IF(ZRADT(JQ) <= ROSML) cycle
    IF(CEFRAC(JQ) > ROSML / ZRADT(JQ)) THEN
      CERAD = CERAD + CEFRAC(JQ) * ZRADT(JQ)
    END IF
  end do
  CERAD=CERAD/ZNE
!
!     COMPUTE ELECTRON LOSS RATE
!
  CELOS = 0.
  DO JQ = 1, NSPC-1
    IF(ZRADT(JQ) <= ROSML) cycle
    CELOS = CELOS + CEFRAC(JQ) * CIZLOS(JQ)
  end do
  CELOS=CELOS/ZNE
!
!     COMPUTE <Z> and <Z2>
!
  CEAVGZ = 0.
  CEAVGZ2 = 0.
  DO JQ = 2,NSPC
    ZG=DBLE(JQ-1)
    CEAVGZ = CEAVGZ + ZG * CEFRAC(JQ)
    CEAVGZ2 = CEAVGZ2 + ZG*ZG * CEFRAC(JQ)
  end do
!
!----TOTAL RECOMBINATION
!
  DO JQ = 1 , NSPC
    S = RCLION(JQ)
    TOTION(JQ) = S/ZNE
    S = RRAREC(JQ) + RDIREC(JQ) + RCXREC(JQ)
    TOTREC(JQ) = S/ZNE
    S = RADRRC(JQ) + RADDRC(JQ) + RADCLX(JQ) + &
        RADBRM(JQ) + RADBCX(JQ)
    TOTRAD(JQ)=S/ZNE
  end do
!
  RETURN
end subroutine adce

end module adce_mod
