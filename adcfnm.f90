SUBROUTINE ADCFNM
!
!****************************************************************
!
!     INPUT : NUCZ, APN, AQN, NVALNC, ENM
!     OUTPUT : FNM, FNN, ENN
!
!     CALCULATES ABSORPTION OSCILLATOR STRENGTHS FOR TRANSITIONS
!     FROM SHELL IN TO SHELL IM FOR EACH SPECIES JQ AND STORES THEM
!     IN THE ARRAY FNM(JQ,IN,IM).  F(N,M) = (HYDROGENIC VALUE,
!     TABULATED FOR LOW N,M CALCULATED OTHERWISE) X (CORRECTION
!     FACTOR(S)) X (ELECTRON POPULATION OF SHELL IN) X (VACANY
!     FRACTION OF SHELL IM).
!
!     FOR N - N (E.G. DELTA N EQUAL ZERO) TRANSITIONS WE HAVE
!     F(N,N) = ANN + BNN/ZNUC, WHICH REPRESENTS A FIT TO THE
!     'EQUIVALENT' SINGLE TRANSITION USED TO MODEL ALL THE PHYSICAL
!     N - N TRANSITIONS.  ALSO COMPUTED IS E(N,N), THE 'EQUIVALENT'
!     ENERGY, E(N,N) = EPSILONNN * (ZCHG+1) ** ALPHANN.  THE ZANN, ETC.
!     ARRAYS ARE INDEXED BY THE TOTAL NUMBER OF BOUND ELECTRONS
!     IN THEIR ELECTRONIC CONFIGURATIONS (SEE REFERENCE (1)).
!
!     NOTE THAT HERE, AS IN OTHER ROUTINES, THE FILLING OF SHELLS
!     IN SIMPLE ASCENDING ORDER IS ASSUMED BOTH EXPLICITLY
!     (E.G., IN THE APN ARRAY CONTENTS) AS WELL AS IMPLICITY (THROUGH
!     THE USE OF NVALNC, ETC.).  ALSO, THE ANN, BNN, ETC.
!     COEFFICIENTS ARE DEFINED SPECIFICALLY FOR SUCH STATES.
!
!
!     REFERENCES:
!     1) POST ET AL., PPPL-1352 (WITH CORRECTIONS)
!     2) GRASBERGER, XSNQ - TOKAMAK MEMORANDUM #4, 7/29/76
!     3) GRASBERGER, XSNQ - TOKAMAK MEMORANDUM #10, 1/5/77
!     4) LOKKE & GRASBERGER, 'XSNQ-U A NON-LTE EMISSION AND
!        ABSORPTION COEFFICIENT SUBROUTINE', LLL REPORT UCRL-52276
!     5) MERTS ET AL., 'THE CALCULATED POWER OUTPUT FROM
!        A THIN IRON-SEEDED PLASMA', LOS ALAMOS REPORT LA-6220-MS
!     6) XSNQ FORTRAN LISTING
!
!********************************************************************
!
  IMPLICIT REAL*8 (A-H,O-Z)
  IMPLICIT INTEGER (I-N)
!
  COMMON / ADSDAT / NUCZ, NSPC, APN(100,10), AQN(100,10), &
                    NVALNC(100), SIGMA(10,10), QN(100,10), &
                    EN(100,10), EIN(100,5), ENM(100,5,10), &
                    FNM(100,5,10), FNN(100), ENN(100)
!
!
  COMMON / FNMDAT / ZANN(60), ZBNN(60), ZEPSNN(60), ZALPNN(60), &
            ZY0(10), ZY1(10), ZY2(10)
!
!
  DATA (ZANN(J),J=1,60) / 0., 0., &
    -.02, -.01, -.04, .04, -.01, -.01, .01, 0., &
    .01, .1, .25, .17, .08, -.02, -.14, -.27, &
    -.29, -.3, -.3, -.29, -.27, -.24, -.2, -.14, &
    -.08, 0., .97, 1.96, 1.92, 1.89, 1.86, 1.83, &
    1.78, 1.73, 1.41, 1.05, .674, .261, -.167, &
    -.637, -1.14, -1.67, -2.26, -2.88, -2.9, &
    -2.83, -2.72, -2.61, -2.45, -2.27, -2.05, -1.81, &
    -1.55, -1.25, -.94, -.63, -.31, 0. /
!
!
  DATA (ZBNN(J),J=1,60) / 0., 0., &
    2., 4.33, 4.68, 3.6, 2.85, 2.4, 1.3, 0., &
    10.5, 20., 16.4, 24.7, 34.1, 44.8, 56.8, 70.3, &
    68.6, 65.8, 61.9, 56.9, 50.7, 45.5, 34.4, &
    24.2, 12.8, 0., -25.8, -53.1, -28.1, -2.97, &
    23., 50.3, 79.1, 109.2, 141.7, 176., 213.9, &
    256.6, 299.6, 348.2, 400.5, 456.6, 518.1, &
    584.0, 571.9, 550.7, 524.9, 496.8, 463.4, &
    427., 385.3, 339.8, 291.3, 237.4, 181.3, 122.9, &
    62.2, 0. /
!
!
  DATA (ZEPSNN(J),J=1,28) / 0., 0., &
    2.04E-3, 4.49E-3, 6.8E-3, 8.16E-3, 6.80E-3, &
    1.06E-2, 1.31E-2, 0., 2.3E-3, 3.88E-3, &
    5.71E-3, 5.44E-3, 8.16E-3, 6.8E-3, 8.3E-3, &
    4.32E-3, 5.11E-3, 6.04E-3, 7.08E-3, &
    8.12E-3, 9.69E-3, 1.13E-2, 1.37E-2, 1.49E-2, &
    1.71E-2, 0. /
!
  DATA (ZEPSNN(J),J=29,60) / 1.52E-5, 1.93E-5, &
    5.62E-5, 1.20E-4, 2.13E-4, 3.34E-4, 4.66E-4, &
    6.66E-4, 9.10E-4, 1.25E-3, 1.69E-3, 1.98E-3, &
    3.03E-3, 3.92E-3, 5.19E-3, 6.40E-3, 8.05E-3, &
    9.80E-3, 1.08E-2, 1.19E-2, 1.32E-2, 1.47E-2, &
    1.59E-2, 1.81E-2, 1.92E-2, 2.10E-2, 2.33E-2, &
    2.57E-2, 2.82E-2, 3.10E-2, 3.43E-2, 0. /
!
!
  DATA (ZALPNN(J),J=1,60) / 1.0, 1.0, &
    1.0, .93, .86, .80, .87, .77, .77, 1.0, &
    .99, .90, .83, .87, .77, .82, .79, 1.06, &
    1.03, 1., .97, .94, .91, .88, .85, &
    .83, .80, 1.0, 2.46, 2.4, 2.14, 1.96, &
    1.83, 1.72, 1.64, 1.57, 1.49, 1.41, 1.34, &
    1.30, 1.19, 1.13, 1.06, 1.01, .95, .91, &
    .89, .87, .85, .83, .82, .80, .78, .76, &
    .74, .72, .70, .68, .66, 1.0 /
!
!
  DATA (ZY0(J),J=1,10) / 1.0, .511, .400, 7*.230 /
!
  DATA (ZY1(J),J=1,10) / 0., .116, .0228, 7*.00844 /
!
  DATA (ZY2(J),J=1,10) / 0., -.00689, .000596, 7*.000488 /
!
!
!
!     ZERO OSCILLATOR STRENGTH ARRAYS AND ENN ARRAY
!
  DO JQ = 1 , 100
    FNN(JQ) = 0.
    ENN(JQ) = 0.
    DO JN = 1 , 5
      DO JM = 1 , 10
        FNM(JQ,JN,JM) = 0.
      end do
    end do
  end do
!
  ZNUC = DBLE ( NUCZ )
!
!
!     ******************************************************
!     ***** LOOP FOR ALL SPECIES EXCEPT FULLY STRIPPED *****
!     ******************************************************
!
!
  DO JQ = 1 , NUCZ
!
    ZCHG = DBLE(JQ-1)
    IBOUND = NUCZ - JQ + 1
    IVALNC = NVALNC(JQ)
!
!
!     ********** CALCULATE F(N,M) ( M > N ) **********
!
!
!     BEGIN BY EVALUTING HYDROGENIC F(N,M) EQUATION, WITH
!     EXPLICIT VALUES SUBSTITUTED FOR N < 5, M <= 5.
!
!
    DO JN = 1 , IVALNC
      IIJM = MAX0 ( JN + 1 , IVALNC )
      ZN = DBLE(JN)
!
      DO JM = IIJM , 10
        ZM = DBLE(JM)
        FNM(JQ,JN,JM) = 1.96 * ZN * ( ( ZM/(ZM*ZM - ZN*ZN) )**3 )
      end do
    end do
!
!     SUBSTITUTE TABLED VALUES FOR LOW N , M AS PER REF #4
!
    FNM(JQ,1,2) = 0.4161
    FNM(JQ,1,3) = 0.0792
    FNM(JQ,1,4) = 0.0290
    FNM(JQ,1,5) = 0.0139
    FNM(JQ,2,3) = 0.6370
    FNM(JQ,2,4) = 0.1190
    FNM(JQ,2,5) = 0.0443
    FNM(JQ,3,4) = 0.8408
    FNM(JQ,3,5) = 0.1499
    FNM(JQ,4,5) = 1.037
!
!     MODIFY NONZERO F(N,N+1) VALUES FOR N > 1 AS PER REF #3
!
    DO J = 1 , 2
      JN = IVALNC + J - 2
      IF(JN <= 1) cycle
      JM = JN + 1
      IF(AQN(JQ,JM) == 0.) cycle
!
      ZNCHG = ZCHG + APN(JQ,JM)
      ZEHYDR = .0136 * ((ZNCHG+1.)**2) * &
                         ( 1./DBLE(JN)**2 - 1./DBLE(JM)**2 )
      ZRATIO = ZEHYDR / ENM(JQ,JN,JM)
      IF(ZRATIO > 1.0) ZRATIO = 1.0
      ZYNPN = ZY0(JN) + ZY1(JN) * APN(JQ,JN) + ZY2(JN) * APN(JQ,JN)**2
!
      FNM(JQ,JN,JM) = FNM(JQ,JN,JM) * ZRATIO * ZYNPN
!
    end do
!
!
!     MULTIPLY BY ELECTRON POPULATION OF SHELL N AND FRACTIONAL
!     VACANCY OF SHELL M
!
!
    DO JN = 1 , 5
      DO JM = 1 , 10
        FNM(JQ,JN,JM) = APN(JQ,JN) * AQN(JQ,JM) * FNM(JQ,JN,JM)
      end do
    end do
!
!
!
!     ***** CALCULATE N - N 'EFFECTIVE' OSCILLATOR STRENGTHS *****
!                   ***** AND TRANSITION ENERGIES *****
!
!
!
    INDEX = IBOUND
!     IF MORE THAN 60 BOUND ELECTRONS USE CONSTANTS FOR ION WITH
!     32 FEWER ELECTRONS
    IF(INDEX > 60)INDEX = INDEX - 32
    IF(INDEX > 60)INDEX = INDEX - 32
!
    FNN(JQ) = ZANN(INDEX) + ZBNN(INDEX) / ZNUC
!
    ENN(JQ) = ZEPSNN(INDEX) * (ZCHG + 1.)**ZALPNN(INDEX)
!
!
!
!
!     CHECK TO INSURE ALL F VALUES ARE POSITIVE
!
    IF(FNN(JQ) >= 0.) GO TO 40
    FNN(JQ) = 0.
    WRITE(10,900) JQ , IVALNC , IVALNC
900 FORMAT(1X,26H***** NEGATIVE F VALUE AT ,3I4,6H *****)
40  DO JN = 1 , 5
      DO JM = 1 , 10
        IF(FNM(JQ,JN,JM) >= 0.) cycle
        FNM(JQ,JN,JM) = 0.
        WRITE(10,900) JQ , JN , JM
      end do
    end do
!
!     DIAGNOSTIC WRITE STATMENTS TO DISPLAY F VALUES
!
!W    WRITE(10,901)JQ,FNN(JQ),ENN(JQ)
!W  901 FORMAT(/1X,'SETFNM: JQ =',I3,'  FNN =',1PE9.2,'  ENN =',E9.2)
!W    WRITE(10,902)( JN,(FNM(JQ,JN,JM),JM=1,10),JN=1,5)
!W  902 FORMAT(1X,'JN =',I2,10F6.1)
!
!
!     *************** END OF JQ SPECIES LOOP ***************
!
!
  end do
!
  RETURN
END
