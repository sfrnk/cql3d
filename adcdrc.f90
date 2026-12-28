module adcdrc_mod
  use adcstd_mod, only: adceund
  implicit none
  private
  public :: adcdrec

contains

SUBROUTINE ADCDREC(PTE, PNE)
!
!************************************************************************
!
!     COMPUTES DIELECTRONIC RECOMBINATION RATE RDIREC(JQ)
!     FOR A GIVEN ELECTRON TEMPERATURE PTE (KEV) AND ELECTRON
!     DENSITY PNE (CM-3), WHERE JQ = (IONIC CHARGE +1).
!     THESE RATES HAVE THE UNITS (SEC-1).  SINCE
!     THE RATE COEFF DEPEND ON NE, THE TOTAL RECOMBINATION RATE
!     PER ION IS NOT STRICTLY A LINEAR FUNCTION OF NE.  HOWEVER,
!     THE DIELECTRONIC COLLISIONAL-INTERRUPTION CORRECTION IS
!     ONLY WEAKLY DEPENDENT ON THE DENSITY, AND THUS THE NON-LINEARITY
!     IS GENERALLY SMALL.
!
!     ALSO COMPUTED ARE THE RADIATION RATES ASSOCIATED WITH THIS
!     PROCESS, RADDRC(JQ), WHICH INCLUDE CONTRIBUTIONS FROM
!     THE RADIATIVE DECAYS OF BOTH THE EXCITED AND CAPTURED ELECTRONS.
!     THESE RATES ARE IN JOULES/SEC.
!
!     NOTES:
!
!     1) ELECTRONS ARE ASSUMED TO FILL IONIC SHELLS IN SIMPLE ASCENDING
!        ORDER.  THIS IS ASSUMED BOTH EXPLICITLY (THE APN ARRAY)
!        AS WELL AS IMPLICITLY THROUGH THE USE OF NVALNC VALUES
!        IN LOOP INDICES, ETC.
!     2) THROUGH USE OF THE FUNCTION EXPUND, EXP(X) IS SET EQUAL TO
!        ZERO IN THE RATE EQUATIONS FOR VALUES OF X < -45.
!     3) RATES FOR THE SPECIES JQ REFER TO TRANSFORMATIONS OF
!        THAT SPECIES INTO ADJACENT IONIZATION STATES, NOT THE
!        RATES AT WHICH THAT SPECIES IS FORMED.
!
!
!     PRINCIPAL PHYSICS REFERENCES:
!
!     1) POST, JENSEN, TARTER, GRASBERGER, LOKKE, 'STEADY STATE
!        RADIATIVE COOLING RATES FOR LOW-DENSITY HIGH-TEMPERATURE
!        PLASMAS', CORRECTED PPPL-1352 (SUB. TO N.F.)
!     2) BURGESS, 'A GENERAL FORMULA FOR THE ESTIMATION OF
!        DIELECTRONIC RECOMBINATION COEFFICIENTS IN LOW-DENSITY
!        PLASMAS', AP.J. 141, 1588 (1965).
!     3) GRASBERGER, XSNQ - TOKAMAK MEMORANDUM #1, 2/11/76
!     4) GRASBERGER, XSNQ - TOKAMAK MEMORANDUM #4, 7/29/76
!     5) GRASBERGER, XSNQ - TOKAMAK MEMORANDUM #10, 1/5/77
!     6) MERTS, COWAN, MAGEE, 'THE CALCULATED POWER OUTPUT
!        FROM A THIN IRON-SEEDED PLASMA', LOS ALAMOS REPORT LA-6220-MS
!     7) XSNQ FORTRAN LISTING
!     8) ANSARI, ELWERT AND MUCKLICH, 'ON DIELECTRONIC RECOMBINATION',
!        ZEITSCHRIFT NATURFORSCHUNG 25A, 1781 (1970).
!
!***************************************************************************
!
!
  use adc_m
  use param_m, only: dp
  real(dp) :: pte, pne
  integer :: iijm, itemp, ivalnc, jm, jn, jq
  real(dp) :: esml, zay, zaynn, zbq, zchg, zdnm, zdnmrt, zdnn, zdnnrt, zdsum, zdsum0, &
    zdsumr, zdtemp, zeij, zeijnn, ziq, zjlkev, zne, znt, znuc, zq, zqp1, zte, ztemp, &
    zy, zynn, zzz, zzza, zzzet, zzznm, zzznn
!
!
!

!
!
  ESML=-45.d0
  ZJLKEV = 1.6021d-16
!
!     CALL ADCDRCC TO FILL CDNN AND CDNM MULTIPICATIVE CONSTANT ARRAYS
!
  CALL ADCDRC
!
  ZTE = PTE
  ZNE = PNE
!
  ZNUC = DBLE(NUCZ)
!
  RDIREC(1) = 0.
  RADDRC(1) = 0.
  RDIREC(NSPC) = 0.
  RADDRC(NSPC) = 0.
!
  IF(NUCZ == 1) RETURN
!
!
!     ********** LOOP FOR ALL SPECIES EXCEPT NEUTRAL **********
!              ********** AND FULLY IONIZED **********
!
  DO JQ = 2 , NUCZ
!
!
    ZCHG = DBLE(JQ-1)
    IVALNC = NVALNC(JQ)
!
!
!
!     ************* DIELECTRONIC RECOMBINATION RATE *************
!
!     (EQUATIONS AND VARIABLES FOLLOW PPPL-1352/BURGESS FORMALISM)
!
!
!
    ZQ = ZCHG
    ZQP1 = ZCHG + 1
!
    ZBQ = DSQRT(  (ZQ * (ZQ+1.)**5) / (ZQ*ZQ + 13.4)  )
    ZNT = (4.77E+18 * (ZQ**6) * DSQRT(ZTE) / ZNE)**0.142857143
    ZDNN = .0068 * ZNT * (1.+.001*ZNT) / (1.+.00002*ZNT*ZNT)
    ZZZ = .0015 * ( (ZQ+1.) * ZNT )**2
    ZDNM = ZZZ / (1. + ZZZ)
    ZZZNN = 7.59E-14 * ZBQ * ZDNN / (ZTE**1.5)
    ZZZNM = 7.59E-14 * ZBQ * ZDNM / (ZTE**1.5)
    ZZZA = 1. + .015 * (ZQ**3) / ( (ZQ+1.)**2 )
    ZZZET = ( (ZQ + 1.)**2 ) / (73.5 * ZZZA * ZTE)
!
!
!     COMPUTE N - N CONTRIBUTION TO SUM FIRST
!
!
    ZEIJNN = ENN(JQ) / (.0136 * ZQP1 * ZQP1)
    ZYNN = (ZQ + 1.) * ZEIJNN
    ZAYNN = DSQRT(ZYNN) / (1. + .105 * ZYNN + .015 * ZYNN**2)
!
    ZDSUM0 = FNN(JQ) * ZAYNN * ADCEUND(-ZZZET*ZEIJNN , ESML)
!
!
!     SUM OVER N - M TRANSITIONS (NOTE THAT TRANSITIONS FROM
!     INNER SHELLS TO THE VALENCE SHELL AND ABOVE ARE INCLUDED)
!
!
    ZDSUM = 0.
    ZDSUMR = 0.
!
    DO JN = 1 , IVALNC
      IIJM = IVALNC
      IF(JN == IVALNC .OR. &
                AQN(JQ,IVALNC) == 0.) IIJM = IVALNC + 1
!
      DO JM = IIJM , 10
!
        ZEIJ = ENM(JQ,JN,JM) / (.0136 * ZQP1**2)
        ZY = (ZQ + 1.) * ZEIJ
        ZAY = DSQRT(ZY) / (2. + .420 * ZY + .06 * ZY**2)
!
        ZDTEMP = FNM(JQ,JN,JM) * ZAY * ADCEUND(-ZZZET*ZEIJ , ESML)
!
        ZDSUM = ZDSUM + ZDTEMP
        ZDSUMR = ZDSUMR + ENM(JQ,JN,JM) * ZDTEMP
      end do
    end do
!
    ZDNNRT = ZZZNN * ZDSUM0
    ZDNMRT = ZZZNM * ZDSUM
!W    WRITE(109,909)JQ,ZDNNRT,ZDNMRT
!W  909 FORMAT(1X,'JQ =',I3,3X,'ZDNNRT =',1PE12.2,'  ZDNMRT =',E12.2)
    RDIREC(JQ) = PNE * (CDNN(JQ) * ZDNNRT + CDNM(JQ) * ZDNMRT)
!
    ITEMP = NVALNC(JQ-1)
    ZIQ = EN(JQ,ITEMP)
    ZTEMP = CDNN(JQ) * (ZIQ + ENN(JQ)) * ZDNNRT + &
                  CDNM(JQ) * (ZIQ * ZDNMRT + ZZZNM * ZDSUMR)
    IF(ZTEMP < 1.E-21) ZTEMP = 0.
    RADDRC(JQ) = PNE * ZJLKEV * ZTEMP
!
!
  end do
!
!
  RETURN
end subroutine adcdrec

SUBROUTINE ADCDRC
!
!*************************************************************
!     SETUP THE DIELECTRONIC RECOMBINATION RATE COEFFICIENT
!     MULTIPLICATIVE CONSTANT ARRAYS CDNN AND CDNM ACCORDING
!     TO THE LDRMLT SWITCH.
!
!     LDRMLT = 0     USE CDNN, CDNM ARRAYS AS GIVEN
!     LDRMLT = 1     CDNN, CDNM ARRAYS SET TO 1.0
!     LDRMLT = 2     USE Y. HAHN FACTORS TO SETUP CDNN, CDNM
!**************************************************************
!
  use adc_m
  use param_m, only: dp
  integer :: jspc
  real(dp) :: znelec
!
!
!
!
  IF(LDRMLT == 0) RETURN
!
  DO JSPC = 1, 100
    CDNN(JSPC) = 1.0
    CDNM(JSPC) = 1.0
  end do
!
  IF(LDRMLT == 1) RETURN
!
!
  DO JSPC = 2, NUCZ
!
    ZNELEC = DBLE(NUCZ - JSPC + 1)
!
    CDNN(JSPC) = YHNNA * DEXP(-YHNNB*DSQRT(ZNELEC) ) * &
                      (DBLE(NUCZ)**YHNNC)
!
    CDNM(JSPC) = YHNMA * DEXP(-YHNMB*DSQRT(ZNELEC)) * &
                      (DBLE(NUCZ)**YHNMC)
  end do
!
  RETURN
end subroutine adcdrc

end module adcdrc_mod
