REAL*8 FUNCTION ADCFCHI(PCHI, PA, PB, PC, PD)
!
  IMPLICIT REAL*8 (A-H,O-Z)
  IMPLICIT INTEGER (I-N)
!
  Z1 = PA + PB * (1.d0 + 1.d0 / PCHI)
  Z2 = PC - (PA + 2.d0*PB + PB/PCHI)/PCHI
  Z3 = PD / PCHI

  ZCHISQ = PCHI * PCHI
  ZCHICB = ZCHISQ * PCHI

  ZALPHA = (.001193 + .9764*PCHI +.6604*ZCHISQ + &
            .02590*ZCHICB) / (1.0 + 1.488*PCHI + &
            .2972*ZCHISQ + .004925*ZCHICB)
  ZBETA = (-.0005725 + .01345*PCHI +.8691*ZCHISQ + &
           .03404*ZCHICB) / (1.0 + 2.197*PCHI + &
           .2454*ZCHISQ + .002053*ZCHICB)

  ADCFCHI = (3.0d13 / PCHI) * (Z1 + Z2 * ZALPHA + Z3 * ZBETA)
  RETURN

END FUNCTION ADCFCHI



REAL*8 FUNCTION ADCEXPE1(PX)
!
!****************************************************************
!     CALCULATE EXP(PX) * E1(PX), WHERE THE EXPONENTIAL INTEGRAL
!     E1(X) = INTEGRAL FROM X TO INFINITY OF (EXP(-T)/T)DT.
!
!     REFERENCE: 'HANDBOOK OF MATHEMATICAL FUNCTIONS', ABRAMOWITZ
!     AND STEGUN, NATIONAL BUREAU OF STANDARDS
!****************************************************************
!
  IMPLICIT REAL*8 (A-H,O-Z)
  IMPLICIT INTEGER (I-N)

  IF(PX >= 1.d0) GO TO 2
  IF(PX > 1.d-4) GO TO 1
!
  ADCEXPE1 = DEXP(PX) * ( - DLOG(PX) - .57721566 + PX )
  RETURN
!
!
1 ADCEXPE1 = DEXP(PX) * ( - DLOG(PX) - .57721566 + .99999193*PX &
           - .24991055*PX**2 + .05519968*PX**3 - .00976004*PX**4 &
           + .00107857*PX**5 )
!
  RETURN
!
!
2 ADCEXPE1 = (PX + 2.334733 + .250621/PX) / &
           (PX**2 + 3.330657*PX + 1.681534)
!
  RETURN
END FUNCTION ADCEXPE1





REAL*8 FUNCTION ADCEUND(PX,PCHK)
!
!**********************************************************
!     PREVENT UNDERFLOWS IN RATE CALCULATIONS BY RETURNING
!     0. FOR EXP(PX) IF PX < PCHK.
!**********************************************************
!
  IMPLICIT REAL*8 (A-H,O-Z)
  IMPLICIT INTEGER (I-N)

  IF( PX - PCHK ) 1 , 1 , 2
1 ADCEUND = 0.d0
  RETURN
!
2 ADCEUND = DEXP(PX)
  RETURN
!
END FUNCTION ADCEUND
