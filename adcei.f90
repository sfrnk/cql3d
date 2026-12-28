SUBROUTINE ADCECI(PTE, PNE)
!
!*********************************************************************
!     CALCULATE THE ELECTRON COLLISIONAL IONIZATION RATE USING
!     THE FORMULAS SELECTED BY THE LECI SWITCH.  LECIOK RETURNS
!     THE RATE FORMULAS ACTUALLY USED, WHICH MAY DIFFER FROM
!     LECI IF LECI WAS SET INAPPROPRIATELY FOR THE GIVEN ELEMENT.
!*********************************************************************
!
  use adc_m
  use param_m, only: dp
  implicit none
  real(dp) :: pte, pne
  integer :: iflag, ilmax

!
!
!
  EXTERNAL ADCXECI,ADCBFI,ADCYGR
!
!     ILMAX = CURRENT MAXIMUM NUMBER OF RATE OPTIONS
!
  ILMAX = 3
!
!     CHECK FOR VALID LECI; RETURN LECI = 1 OPTION IF NOT VALID
!
  IF(LECI < 1 .OR. LECI > ILMAX) GO TO 10
!
  GO TO (10, 20, 30) LECI
!
!     LECI = 1; USE XSNQ DERIVED IONIZATION RATE CALCULATION
!
10 CALL ADCXECI(PTE, PNE)
  LECIOK = 1
  RETURN
!
!     LECI = 2; USE BELFAST GROUP LIGHT ELEMENT RATE FITS
!
20 CALL ADCBFI(NUCZ, PTE, PNE, RCLION, CIZLOS, IFLAG)
  IF(IFLAG /= 0) GO TO 10
  LECIOK = 2
  RETURN
!
!     LECI = 3; USE YOUNGER'S RATES FOR AVAILABLE ELEMENTS AND SHELLS,
!               XSNQ RATES OTHERWISE ON A CHARGE STATE-BY-CHARGE STATE
!               BASIS
!
30 CALL ADCXECI(PTE, PNE)
  CALL ADCYGR(NUCZ, PTE, PNE, RCLION, CIZLOS, IFLAG)
  LECIOK = 3
  IF(IFLAG /= 0) LECIOK = 1
  RETURN

END



SUBROUTINE ADCXECI(PTE, PNE)
!
!
!***********************************************************************
!     REV: 6/15/78
!
!     COMPUTES THE XSNQ-DERIVED COLLISIONAL IONIZATION RATES RCLION
!     AT THE ELECTRON TEMPERATURE PTE (KEV), WHERE JQ=(IONIC CHARGE+1).
!     THESE RATES HAVE THE UNITS (SEC-1).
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
!        PLASMAS', PPPL-1352 (SUB. TO N.F.) (WITH CORRECTIONS)
!     2) LOKKE AND GRASBERGER, 'XSNQ-U A NON-LTE EMISSION AND
!        ABSORPTION COEFFICIENT SUBROUTINE', LLL REPORT UCRL-52276
!        (WITH CORRECTIONS).
!     3) XSNQ FORTRAN LISTING
!
!*************************************************************************
!
!
  use adc_m
  use mpi_m
  use param_m, only: dp
  implicit none
  real(dp) :: pte, pne
  integer :: ivalnc, jn, jq
  real(dp) :: adceund, zchg, zesum, zfy, zgaunt, zisum, zitemp, zjlkev, zjn, zte, zxn, &
    zy
!
!
!
  EXTERNAL ADCEUND
!
  ZJLKEV = 1.6021E-16
!
!
  ZTE = PTE
!
  DO JQ = 1 , NUCZ
!
    ZCHG = DBLE(JQ - 1)
    IVALNC = NVALNC(JQ)
!
!
!
!     ******************** IONIZATION RATE ********************
!
!
!     CALCULATE ELECTRON COLLISIONAL IONIZATION RATES PER SHELL
!     AND SUM FOR ALL POPULATED SHELLS. ALSO COMPUTE
!     IONIZATION ENERGY LOSS RATE CIZLOS.
!
    ZISUM = 0.d0 !0.
    ZESUM = 0.d0 !0.0
!
    DO JN = 1 , IVALNC
      ZJN = JN
      ZXN = EIN(JQ,JN)/ZTE
!
      ZY = DLOG10(ZXN/4.)
      ZFY = .23 + .046 * ZY + .1074 * ZY**2 &
                - .0459 * ZY**3 - .01505 * ZY**4
      ZGAUNT = 12.18 * DEXP(-ZJN / (ZJN+5.)) * (1. + .0335*ZJN) &
               * (1. - .622/(ZCHG+1.) - .0745/(ZCHG+1.)**2) &
               * DABS(ZFY)
      ZITEMP = APN(JQ,JN) * ADCEUND(-ZXN,-45.d0) * &
               (1.-ADCEUND(-ZXN,-45.d0)) * ZGAUNT / EIN(JQ,JN)**2
      !YuP[2020-11-16] Fixed BUG: Cannot use 45. in ADCEUND(-ZXN,-45.)
      !The argument should be real*8 !!!
      ZISUM = ZISUM + ZITEMP
      ZESUM = ZESUM + EIN(JQ,JN) * ZITEMP
    end do
!
    ZISUM = ZISUM * DSQRT(ZTE)
    ZESUM = ZESUM * DSQRT(ZTE)
    IF(ZISUM < 1.d-26) ZISUM = 0.d0 !0.
    IF(ZESUM < 1.d-26) ZESUM = 0.d0 !0.0
    RCLION(JQ) = (PNE*3.44E-11) * ZISUM
    CIZLOS(JQ) = (PNE*3.44E-11) * ZJLKEV * ZESUM
!
!
  end do
!--CMPIINSERT_IF_RANK_EQ_0
!--CMPIINSERT_ENDIF_RANK
!
!
  RCLION(NUCZ + 1) = 0.
  CIZLOS(NUCZ + 1) = 0.0
!
!
  RETURN
END SUBROUTINE ADCXECI



SUBROUTINE ADCBFI(KNUCZ, PTE, PNE, PBFI, PBFIL, KFLAG)
!
!*********************************************************************
!     CALCULATE THE ELECTRON COLLISIONAL IONIZATION RATE COEFFICIENTS
!     USING FITTING FORMULAS FROM THE BELFAST GROUP, CULHAM
!     REPORT CLM-R216 (DECEMBER 1981):
!
!          ATOMIC AND MOLECULAR DATA FOR FUSION, PART I
!
!          RECOMMENDED CROSS SECTIONS AND RATES FOR ELECTRON
!          IONISATION OF LIGHT ATOMS AND IONS
!
!          K L BELL, H B GILBODY, J G HUGHES, A E KINGSTON, F J SMITH
!          THE QUEEN'S UNIVERSITY OF BELFAST, BELFAST, N IRELAND
!
!     KNUCZ = ELEMENT ATOMIC NUMBER ( Z=1 TO Z=8 ONLY)
!     PTE = ELECTRON TEMPERATURE (KEV)
!     PNE = ELECTRON DENSITY (CM-3)
!
!     PBFI = IONIZATION RATES FOR THE Z+1 CHARGE STATES (SEC-1)
!     PBFIL = ARRAY OF IONIZATION ENERGY LOSS RATES (WATTS/ION)
!     KFLAG = 0 FOR O.K., = 1 FOR INVALID ELEMENT
!
!**********************************************************************
!
  use param_m, only: dp
  implicit none
  integer :: knucz, kflag
  real(dp) :: pte, pne
  integer :: inspc, jspc
!
  real(dp), save :: EH(1), AH(6,1), AAH(1), BTH(3,1), EHE(2), AHE(6,2), AAHE(2), &
    BTHE(3,2), ELI(3), ALI(6,3), AALI(3), BTLI(3,3), EBE(4), ABE(6,4), AABE(4), &
    BTBE(3,4), EB(5), AB(6,5), AAB(5), BTB(3,5), EC(6), AC(6,6), AAC(6), BTC(3,6), &
    EN(7), AN(6,7), AAN(7), BTN(3,7), EO(8), AO(6,8), AAO(8), BTO(3,8)
!
!
  real(dp) :: PBFI(*), PBFIL(*)
!
!
!     HYDROGEN
!
  DATA EH / 13.60 /
  DATA AH / 2.3742E-8, -3.6866E-9, -1.0366E-8, &
           -3.8010E-9,  3.4159E-9,  1.6834E-9 /
  DATA AAH / 2.4617E-8 /
  DATA BTH / 9.5986E-8, -9.2463E-7, 3.9973E-6 /
!
!     HELIUM
!
  DATA EHE / 24.6, 54.42 /
  DATA AHE / 1.4999E-8, 5.6656E-10, -6.0821E-9, &
            -3.5894E-9, 1.5529E-9,   1.3207E-9, &
             3.4356E-9, -1.6865E-9, -6.9236E-10, &
             9.7863E-11, 1.5591E-10, 6.2236E-11 /
  DATA AAHE / 3.1373E-8, 3.0772E-9 /
  DATA BTHE / 4.7893E-8, -7.7359E-7, 3.7366E-6, &
              1.1902E-8, -1.1514E-7, 5.0489E-7 /
!
!     LITHIUM
!
  DATA ELI / 5.39, 75.64, 122.45 /
  DATA ALI / 9.9655E-8, -5.5941E-8, -5.5228E-8, &
             4.0589E-8, 1.4800E-8, -1.3120E-8, &
             3.4023E-9, -7.6588E-10, -8.6078E-10, &
             -8.9748E-10, 4.1661E-10, 3.3188E-10, &
             1.1786E-9, -8.7637E-10, -9.3373E-11, &
             2.1137E-10, 1.9017E-11, -4.0679E-11 /
  DATA AALI / 4.5456E-8, 7.3504E-9, 1.9767E-9 /
  DATA BTLI / 2.7800E-7, -1.5830E-6, 5.4650E-6, &
              5.3459E-10, -5.6387E-8, 2.9577E-7, &
             -1.0926E-9, 8.8700E-10, 6.0764E-9 /
!
!     BERYLLIUM
!
  DATA EBE / 9.32, 18.21, 153.89, 217.71 /
  DATA ABE / 7.4206E-8, -1.5520E-8, -3.9403E-8, &
             7.2155E-9, 1.1098E-8, -2.5501E-9, &
             1.7136E-8, -1.3997E-8, -2.9656E-11, &
             3.0777E-9, -1.1676E-10, -5.1930E-10, &
             1.6039E-9, -6.4336E-10, -7.7804E-10, &
             3.3527E-10, 2.1889E-10, -1.0600E-10, &
             4.9587E-10, -3.6870E-10, -3.9284E-11, &
             8.8928E-11, 8.0007E-12, -1.7114E-11 /
  DATA AABE / 2.1732E-7, 2.7494E-8, 2.7873E-9, 8.3163E-10 /
  DATA BTBE / -2.1649E-7, 2.8120E-7, 5.3031E-7, &
              -1.5900E-8, 2.5911E-8, 2.4061E-8, &
              -2.4333E-10, -9.7973E-9, 5.2094E-8, &
              -4.5966E-10, 3.7317E-10, 2.5564E-9 /
!
!     BORON
!
  DATA EB / 8.3, 25.15, 37.93, 259.37, 340.22 /
  DATA AB / 5.8365E-8, 1.0047E-8, -3.6230E-8, &
           -7.3448E-9, 1.0220E-8, 1.6951E-9, &
            2.0590E-8, -9.8899E-9, -6.0949E-9, &
            2.7762E-9, 1.6499E-9, -6.7692E-10, &
            5.7023E-9, -4.6578E-9, -9.8688E-12, &
            1.0242E-9, -3.8855E-11, -1.7281E-10, &
            7.3539E-10, -2.9498E-10, -3.5672E-10, &
            1.5372E-10, 1.0036E-10, -4.8602E-11, &
            2.5458E-10, -1.8930E-10, -2.0169E-11, &
            4.5657E-11, 4.1076E-12, -8.7867E-12 /
  DATA AAB / 3.0952E-7, 4.7980E-8, 9.1493E-9, 1.2780E-9, &
               4.2697E-10 /
  DATA BTB / -4.9240E-7, 1.3750E-6, -2.5387E-6, &
             -4.1361E-8, 5.5259E-8, 9.9841E-8, &
             -5.2910E-9, 8.6226E-9, 8.0067E-9, &
             -1.1156E-10, -4.4920E-9, 2.3885E-8, &
             -2.3600E-10, 1.9159E-10, 1.3125E-9 /
!
!     CARBON
!
  DATA EC / 11.26, 24.38, 47.89, 64.49, 392.08, 489.98 /
  DATA AC / 5.9848E-8, 1.1903E-8, -3.0140E-8, &
            -1.3693E-8, 8.3748E-9, 4.0150E-9, &
            2.8395E-8, -1.6698E-8, -2.3557E-9, &
            3.2161E-10, 9.6016E-10, 5.2713E-10, &
            9.0555E-9, -6.3206E-9, -1.3256E-9, &
            1.7441E-9, 3.2680E-10, -3.8303E-10, &
            2.7464E-9, -2.0070E-9, -2.3595E-11, &
            4.2011E-10, -8.1600E-11, -3.9729E-11, &
            3.9495E-10, -1.5842E-10, -1.9158E-10, &
            8.2555E-11, 5.3899E-11, -2.6102E-11, &
            1.4715E-10, -1.0941E-10, -1.1657E-11, &
            2.6389E-11, 2.3742E-12, -5.0786E-12 /
  DATA AAC / 3.7442E-7, 6.0150E-8, 1.4501E-8, &
             6.0330E-9, 6.8634E-10, 2.4679E-10 /
  DATA BTC / -6.5826E-7, 2.0521E-6, -4.4694E-6, &
             -4.0217E-8, -2.7908E-8, 5.5499E-7, &
             -5.3596E-9, -1.0473E-8, 1.0629E-7, &
             -5.7710E-9, 9.9302E-9, 7.4462E-9, &
             -5.9916E-11, -2.4124E-9, 1.2828E-8, &
             -1.3640E-10, 1.1074E-10, 7.5862E-10 /
!
!     NITROGEN
!
  DATA EN / 14.53, 29.60, 47.45, 77.47, 97.89, 552.06, 667.03 /
  DATA AN / 4.6209E-8, 9.2264E-9, -1.2092E-8, &
            -2.4852E-8, 5.1361E-9, 8.3068E-9, &
            2.4369E-8, -2.2155E-9, -1.4805E-8, &
            -4.4218E-10, 4.5211E-9, 1.7874E-10, &
            1.2964E-8, -8.3408E-9, -2.3684E-9, &
            2.2485E-9, 2.6234E-10, -2.6333E-10, &
            4.6322E-9, -3.4645E-9, -3.1014E-10, &
            8.0576E-10, 5.7791E-11, -1.4907E-10, &
            1.5862E-9, -9.8633E-10, 7.5130E-11, &
            3.1005E-11, -8.1970E-12, 2.6759E-11, &
            2.3635E-10, -9.4805E-11, -1.1465E-10, &
            4.9404E-11, 3.2255E-11, -1.5620E-11, &
            9.2653E-11, -6.8892E-11, -7.3402E-12, &
            1.6616E-11, 1.4949E-12, -3.1978E-12 /
  DATA AAN / 2.7367E-7, 4.4690E-8, 1.0243E-8, &
             7.9743E-9, 5.7812E-9, 4.1073E-10, &
             1.5539E-10 /
  DATA BTN / -4.2976E-7, 9.8352E-7, -9.5745E-7, &
             3.0430E-8, -5.2696E-7, 2.4863E-6, &
             3.4218E-8, -2.9155E-7, 1.2324E-6, &
             -4.9184E-9, 6.3763E-9, 1.4917E-8, &
             -8.5163E-9, 1.8527E-8, -7.8181E-9, &
             -3.5856E-11, -1.4437E-9, 7.6765E-9, &
             -8.5888E-11, 6.9728E-11, 4.7767E-10 /
!
!     OXYGEN
!
  DATA EO / 13.62, 35.12, 54.93, 77.41, 113.90, 138.12, 739.32, &
            871.39 /
  DATA AO / 3.3559E-8, 1.3449E-8, -6.7112E-9, &
            -1.9976E-8, 1.6214E-9, 6.5852E-9, &
            2.4476E-8, -5.3141E-9, -7.3316E-9, &
            -4.4515E-9, 2.4257E-9, 1.9791E-9, &
            1.4741E-8, -8.7905E-9, -8.6099E-10, &
            -2.4143E-10, 1.2598E-10, 6.4901E-10, &
            6.2130E-9, -2.5047E-9, -3.0813E-9, &
            1.3559E-9, 8.6816E-10, -4.3189E-10, &
             2.6145E-9, -2.0276E-9, -1.6569E-10, &
            5.0245E-10, 3.0067E-11, -9.8231E-11, &
            1.0099E-9, -6.5165E-10, 2.8863E-12, &
            3.0336E-11, -1.4065E-11, 4.5106E-12, &
            1.5258E-10, -6.1203E-11, -7.4014E-11, &
            3.1894E-11, 2.0823E-11, -1.0084E-11, &
            6.2090E-11, -4.6167E-11, -4.9189E-12, &
            1.1135E-11, 1.0018E-12, -2.1430E-12 /
  DATA AAO / 3.2721E-7, 4.9003E-8, 1.7523E-8, &
             1.0270E-8, 4.0023E-9, 2.6228E-9, &
             2.6516E-10, 1.0413E-10 /
  DATA BTO / -6.7484E-7, 2.3938E-6, -6.04388E-6, &
             2.1747E-8, -5.4612E-7, 2.7213E-6, &
             2.8129E-8, -3.1692E-7, 1.4381E-6, &
             4.8134E-10, -4.3936E-8, 2.1924E-7, &
             -1.5957E-9, -7.2485E-10, 1.9724E-8, &
             -2.6662E-9, 2.8968E-9, 1.7246E-8, &
             -2.3148E-11, -9.3201E-10, 4.9557E-9, &
             -5.7557E-11, 4.6727E-11, 3.2010E-10 /
!
!
  INSPC = KNUCZ + 1
!
  DO JSPC = 1, INSPC
    PBFI(JSPC) = 0.0
    PBFIL(JSPC) = 0.0
  end do
!
  KFLAG = 0
!
!     ERROR EXIT IF ELEMENT NOT AVAILABLE
!
  IF(KNUCZ >= 1 .AND. KNUCZ <= 8) GO TO 5
  KFLAG = 1
  RETURN
!
!     BRANCH ON ELEMENT TO CALL FIT EVALUATION ROUTINE WITH PROPER
!     CONSTANTS
!
5 GO TO (10, 20, 30, 40, 50, 60, 70, 80) KNUCZ
!
10 CALL ADCBFIT(KNUCZ, PTE, PNE, EH, AH, AAH, BTH, PBFI, PBFIL)
  RETURN
20 CALL ADCBFIT(KNUCZ, PTE, PNE, EHE, AHE, AAHE, BTHE, PBFI,PBFIL)
  RETURN
30 CALL ADCBFIT(KNUCZ, PTE, PNE, ELI, ALI, AALI, BTLI, PBFI,PBFIL)
  RETURN
40 CALL ADCBFIT(KNUCZ, PTE, PNE, EBE, ABE, AABE, BTBE, PBFI,PBFIL)
  RETURN
50 CALL ADCBFIT(KNUCZ, PTE, PNE, EB, AB, AAB, BTB, PBFI, PBFIL)
  RETURN
60 CALL ADCBFIT(KNUCZ, PTE, PNE, EC, AC, AAC, BTC, PBFI, PBFIL)
  RETURN
70 CALL ADCBFIT(KNUCZ, PTE, PNE, EN, AN, AAN, BTN, PBFI, PBFIL)
  RETURN
80 CALL ADCBFIT(KNUCZ, PTE, PNE, EO, AO, AAO, BTO, PBFI, PBFIL)
  RETURN
END




SUBROUTINE ADCBFIT(KNUCZ, PTE, PNE, PE, PA, PAA, &
                   PBT, PBFI, PBFIL)
!
!*******************************************************************
!     EVALUATE THE BELFAST GROUP RATE COEFFICIENT FITTING FORMULAS.
!     NOTE THAT 0 IS RETURNED FOR TE < (IONIZATION POTENTIAL / 10).
!*******************************************************************
!
  use param_m, only: dp
  implicit none
  integer :: knucz
  real(dp) :: pte, pne
  integer :: inspc, j, jspc
  real(dp) :: zirc, zjlev, zlog, zsum, zte, zx
!
  real(dp) :: PE(KNUCZ), PA(6,KNUCZ), PAA(KNUCZ), PBT(3,KNUCZ)
  real(dp) :: PBFI(1), PBFIL(1)
!
  ZJLEV = 1.6021E-19
!
!     CONVERT TE TO EV AND ZERO RETURN ARRAYS
!
  ZTE = 1000.0 * PTE
!
  INSPC = KNUCZ + 1
  DO JSPC = 1, INSPC
    PBFI(JSPC) = 0.0
    PBFIL(JSPC) = 0.0
  end do
!
!     LOOP OVER ALL SPECIES EXCEPT FULLY STRIPPED
!
  DO JSPC = 1, KNUCZ
!
!     RATE IS ZERO FOR KT < (IP/10)
!
    IF(ZTE < PE(JSPC)/10.0) cycle
!
!     BRANCH IF HIGH TEMPERATURE FIT IS REQUIRED
!
    IF(ZTE > 10.0 * PE(JSPC)) GO TO 80
!
!     (IP/10) < TE < (10*IP) FITTING FORM
!
    ZX = PE(JSPC) / ZTE
    ZLOG = DLOG10(1.0 / ZX)
!
    ZSUM = PA(1,JSPC)
    DO J = 2, 6
      ZSUM = ZSUM + PA(J,JSPC) * (ZLOG**(J-1))
    end do
!
    ZIRC = DEXP(-ZX) * DSQRT(1.0 / ZX) * ZSUM
    PBFI(JSPC) = PNE * ZIRC
    PBFIL(JSPC) = ZJLEV * PE(JSPC) * PBFI(JSPC)
    cycle
!
!     HIGH TEMPERATURE FIT FOR TE > 10*IP
!
80  ZX = PE(JSPC) / ZTE
!
    ZIRC = DSQRT(ZX) * (PAA(JSPC) * DLOG(1.0/ZX) &
         + PBT(1,JSPC) + PBT(2,JSPC) * ZX + PBT(3,JSPC) * ZX * ZX)
!
    PBFI(JSPC) = PNE * ZIRC
    PBFIL(JSPC) = ZJLEV * PE(JSPC) * PBFI(JSPC)
!
  end do
!
  RETURN
END



SUBROUTINE ADCYGR(KNUCZ, PTE, PNE, PYGRI, PYGRL, KFLAG)
!
!*****************************************************************
!     COMPUTE DIRECT ELECTRON IONIZATION RATES FOR HYDROGEN-LIKE
!     THROUGH NEON-LIKE CHARGE STATES OF CERTAIN HEAVY ELEMENTS
!     (PRESENTLY SCANDIUM AND IRON).  USES FORMULAE DUE TO
!     S. YOUNGER, NBS.  (JQSRT 29, 61 (1983) AND PRIVATE
!     COMMUNICATIONS).
!
!     KNUCZ= ELEMENT (Z=21 OR 26 FOR NOW)
!     PTE = ELECTRON TEMPERATURE(KEV)
!     PNE = ELECTRON DENSITY (CM-3)
!
!     PYGRI = ARRAY OF IONIZATION RATES (SEC-1)
!             (ONLY THE 10 STATES FROM H-LIKE TO NE-LIKE WILL BE
!              OVERWRITTEN BY THE SUBROUTINE)
!     PYGRL = ARRAY OF IONIZATION ENERGY LOSS RATES (WATTS/ION)
!     KFLAG = 0 FOR O.K.;
!           = 1 FOR INVALID ELEMENT (NO VALUES ARE RETURNED)
!******************************************************************
!
  use param_m, only: dp
  implicit none
  integer :: knucz, kflag
  real(dp) :: pte, pne
  integer :: ics, j, jbe, jss
  real(dp) :: a, adcfchi, b, c, chi, d, tev
!
  real(dp), save :: EION(10,3), EIONFE(10,3), EIONSC(10,3), RATE(10,3), CA(3), CB(3), &
    CC(3), CD(3)
  integer, save :: NSS(10,3)
!
  real(dp) :: PYGRI(1), PYGRL(1)
!
  EXTERNAL ADCFCHI
!
  DATA ((NSS(JBE,JSS),JBE=1,10),JSS=1,3)/ 1,9*2,0,0,1,7*2, &
        4*0,1,2,3,4,5,6/
!
  DATA (CA(J),J=1,3)/7.5E-14, 5.9E-14, 8.4E-14/
  DATA (CB(J), J=1,3)/ -2.605E-14, -1.635E-14, -2.68E-14/
  DATA (CC(J), J=1,3)/ 1.195E-14, 0.82E-14, 0.672E-14/
  DATA (CD(J), J=1,3)/ -6.15E-14, -3.79E-14, -5.08E-14/
!
  DATA ((EIONSC(JBE,JSS),JBE=1,10),JSS=1,3)/ 6034., 5675., &
       5566., 5491., 5318., 5204., 5095., 4990., 4890., 4794., &
       0., 0., 1288., 1213., 1135., 1068., 993.3, &
       914.0, 846.3, 769.3, 4*0., 1090., 1004., 922.4, &
       838.6, 761.8, 687.4 /
!
  DATA ((EIONFE(JBE,JSS),JBE=1,10),JSS=1,3)/ 9277., 8829., &
       8694., 8521., 8400., 8263., 8118., 7949., 7818., 7824., &
       0., 0., 2046., 1950., 1852., 1755., 1679., 1566., 1482., &
       1394., 4*0., 1789., 1678., 1583., 1463., 1366., 1266./
!
!
!
  TEV = 1000. * PTE
!
  EION(1,1) = 0.0
  DO JSS = 1, 3
    DO JBE = 1, 10
      IF(KNUCZ == 21) EION(JBE,JSS) = EIONSC(JBE,JSS)
      IF(KNUCZ == 26) EION(JBE,JSS) = EIONFE(JBE,JSS)
    end do
  end do
!
  KFLAG = 0
  IF(EION(1,1) /= 0.0)GO TO 50
  KFLAG = 1
  RETURN
!
50 DO JBE = 1, 10
    ICS = KNUCZ - JBE +1
    PYGRI(ICS) = 0.0
    PYGRL(ICS) = 0.0
!
    DO JSS = 1, 3
      RATE(JBE,JSS) = 0.0
      IF(NSS(JBE,JSS) == 0) cycle
!
      CHI = TEV / EION(JBE,JSS)
      A = CA(JSS) * DBLE(NSS(JBE,JSS))
      B = CB(JSS) * DBLE(NSS(JBE,JSS))
      C = CC(JSS) * DBLE(NSS(JBE,JSS))
      D = CD(JSS) * DBLE(NSS(JBE,JSS))
      RATE(JBE,JSS) = ADCFCHI(CHI,A,B,C,D) * (EION(JBE,JSS)**(-1.5)) * &
                      2.2E-06 * DSQRT(CHI) * DEXP(-1.0/CHI)
      PYGRI(ICS) = PYGRI(ICS) + PNE * RATE(JBE,JSS)
      PYGRL(ICS) = PYGRL(ICS) + 1.6021E-19 * PNE * EION(JBE,JSS) &
                    * RATE(JBE,JSS)
    end do
  end do
!
  RETURN
END
