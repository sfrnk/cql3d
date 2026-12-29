module adcxxs_mod
  use error_m, only: run_error, txt
  implicit none
  private
  public :: adcxr

contains

SUBROUTINE ADCXR(DENSN, TEMPN)
!
!**************************************************************************
!     COMPUTE RECOMBINATION RATE DUE TO CHARGE EXCHANGE OF IONS
!     WITH NEUTRAL SINGLE COMPONENT NEUTRAL BEAM.
!**************************************************************************
!
  use adc_m
  use param_m, only: dp
  real(dp) :: densn, tempn
!
!
  ANNEUT(1)=DENSN
  VNEUT(1)=TEMPN

  CALL ADCBCXR(ANNEUT, VNEUT, NCXB, NCXOPT, NCXERR, IVUNIT)

  IF(NCXERR == 0) GO TO 101
  PRINT 100, NCXERR, IVUNIT, NCXB, NCXOPT
100 FORMAT(1X,'NCXERR =',I3, ' IVUNIT=',I3,' NCXB=',I3,' NCXOPT=',I3)
  CALL run_error('adcxxs','no charge exchange rates: ncxerr='//txt(ncxerr))

101 RETURN
end subroutine adcxr

SUBROUTINE ADCBCXR(PNNEUT, PVNEUT, KNCXB, KCXOPT, KERR, KVUNIT)
!
!*************************************************************************
!     COMPUTE RECOMBINATION RATE DUE TO CHARGE EXCHANGE WITH NEUTRAL
!     BEAM IONS.
!
!          NPSC = NUMBER OF IMPURITY SPECIES (NUCLEAR Z + 1)
!
!          PNNEUT = ARRAY OF ANGULAR AVERAGED NEUTRAL DENSITIES FOR
!                   EACH BEAM ENERGY COMPONENT
!          PVNEUT = ARRAY OF VELOCITIES FOR EACH BEAM COMPONENT (CM/S)
!          KNCXB = NUMBER OF ENERGY COMPONENTS IN THE BEAM
!                 (KNCXB = 0 TURNS OFF RCXREC)
!          KCXOPT = 1, 2, OR 3 TO SELECT CROSS-SECTIONS TO BE USED
!          RCXREC = ARRAY OF CHARGE EXCHANGE RECOMBINATION RATES FOR
!                   EACH SPECIES, SEC-1 UNITS (E.G. RATE PER ION)
!          KERR = ERROR FLAG FROM ADCXXS ROUTINE (0 = O.K.)
!          RADBCX = RADIATION RATE DUE TO CASCADE AFTER
!                   CHARGE EXCHANGE TO EXCITED LEVEL (WATTS / ION)
!***************************************************************************
!
  use adc_m
  use param_m, only: dp
  integer :: kncxb, kcxopt, kerr, kvunit
  integer :: inspc, itemp, jb, jspc
  real(dp) :: s, zjlkev, znflux

!
!
!
  real(dp) :: PNNEUT(KNCXB), PVNEUT(KNCXB)
  real(dp) :: ZSIGMA(100)
  real(dp) :: ZVCMS
!
  ZJLKEV = 1.602E-16
!
  KERR=0
  INSPC = NSPC
!
!     ZERO RATE ARRAYS FOR ACCUMULATION OF CONTRIBUTIONS FROM EACH BEAM
!     COMPONENT
!
  DO JSPC = 1 , 100
    RCXREC(JSPC) = 0.
    RADBCX(JSPC) = 0.
  end do
!
!     KNCXB = 0 OR KCXOPT = 0 TO TURN OFF C-X RECOMBINATION
!
  IF(KNCXB == 0 .OR. KCXOPT == 0) RETURN
!
!     OBTAIN CROSS-SECTIONS FOR EACH VELOCITY (ENERGY) COMPONENT
!     IN THE BEAM AND COMPUTE TOTAL RECOMBINATION RATE.
!
  DO JB = 1 , KNCXB
!
    S=PVNEUT(JB)
    CALL ADCXXS(S, ZVCMS, ZSIGMA, INSPC, KVUNIT, KCXOPT, KERR)
    IF(KERR /= 0) GO TO 1
    ZNFLUX = ZVCMS * PNNEUT(JB)
!
    DO JSPC = 2 , INSPC
      RCXREC(JSPC) = RCXREC(JSPC) + ZNFLUX * ZSIGMA(JSPC)
    end do
!
  end do
!
  DO JSPC = 2 , INSPC
    ITEMP = NVALNC(JSPC-1)
    RADBCX(JSPC) = ZJLKEV * EN(JSPC,ITEMP) * RCXREC(JSPC)
  end do
  GO TO 2
!
1 PRINT 201, KERR, KVUNIT, KNCXB, KCXOPT,INSPC
201 FORMAT('ADCBCXR ','NCXERR =',I3, ' IVUNIT=', &
         I3,' NCXB=',I3,' NCXOPT=',I3,'NSPC=',I3)

2 RETURN
end subroutine adcbcxr

SUBROUTINE ADCXXS(PVEL, PVCMS, PSIGMA, KNSPC, KVUNIT, &
                     KOPT, KERR)
!
!********************************************************************
!     SUPPLIES CROSS-SECTIONS FOR CHARGE EXCHANGE BETWEEN NEUTRAL
!     HYDROGEN AND MULTI-CHARGED IONS.  THE VARIABLE KOPT ALLOWS
!     THE SELECTION OF RESULTS FROM ONE OF THE VARIOUS PUBLISHED
!     CALCULATIONS.
!
!     PVEL =  RELATIVE VELOCITY, UNITS AS SELECTED BY KVUNIT
!     KVUNIT = UNITS FLAG FOR INPUT VELOCITY
!                 1 = CM/SEC
!                 2 = KEV/AMU
!                 3 = ATOMIC UNITS
!     PSIGMA = ARRAY OF CROSS-SECTION VALUES RETURNED, CM**2.
!              PSIGMA(I) = CROSS-SECTION FOR ION WITH CHARGE = I-1,
!              FOR 2 <= I <= KNSPC
!     KNSPC = HIGHEST SPECIES NUMBER, = MAX Z + 1
!     KOPT = SWITCH FOR DIFFERENT RESULTS, AS FOLLOWS:
!            1 = OLSON & SALOP, PHYS. REV. A 14, 579 (1976)
!                (ABSORBING SPHERE, V <= 1.E08 CM/SEC)
!            2 = GROZDANOV & JANEV, PHYS. REV. A 17, 880 (1978)
!                (TUNNELING, 2.E06 <= V <= 8.E08 CM/SEC)
!            3 = OLSON & SALOP, PHYS. REV. A 16, 531 (1977)
!                (CLASSICAL, (2 - 7)E08 CM/SEC)
!     KERR = ERROR FLAG. 0 = O.K., <0 = INVALID INPUT, OTHERS IN TEXT
!
!*********************************************************************
!
  use param_m, only: dp
  integer :: knspc, kvunit, kopt, kerr
  real(dp) :: pvel, pvcms
  integer :: icount, ix, ixp1, jspc
  real(dp) :: z0, z3v, zagt, zalt, zc, zchg, zdiv8, zfr, zl, zr, zsig8, zslope, zvau, &
    zvcms, zvkevm

  real(dp) :: PSIGMA(*)
  real(dp), save :: ZFITV(4), ZFITLT(4), ZFITGT(4)
!
  DATA ZFITV/ 2.7E08, 3.0E08, 4.0E08, 5.0E08/
  DATA ZFITLT/1.220988, 1.277249, 1.868400, 2.575095/
  DATA ZFITGT/1.000000, 1.050777, 1.221593, 1.668531/
!
!
  KERR = 0
!
!     CONVERT INPUT VELOCITY PARAMETER
!
  IF(KVUNIT /= 1) GO TO 2
  ZVCMS = PVEL
  ZVKEVM = (ZVCMS / 4.39E+07)**2
  ZVAU = ZVCMS / 2.19E08
  GO TO 5
!
2 IF(KVUNIT /= 2) GO TO 3
  ZVKEVM = PVEL
  ZVCMS = 4.39E+07 * DSQRT(ZVKEVM)
  ZVAU = ZVCMS / 2.19E+08
  GO TO 5
!
3 IF(KVUNIT /= 3) GO TO 4
  ZVAU = PVEL
  ZVCMS = 2.19E+08 * ZVAU
  ZVKEVM = (ZVCMS / 4.39E+07)**2
  GO TO 5
!
4 KERR = - 1
  RETURN
!
!     RETURN VELOCITY IN CM/S UNITS
!
5 PVCMS = ZVCMS
!
!     NEUTRAL SPECIES CROSS-SECTION = 0
!
  PSIGMA(1) = 0.
!
  GO TO (100, 200, 300), KOPT
  KERR = -2
  RETURN
!
!
!     KOPT = 1 ; OLSON & SALOP LOW - V ABSORBING SPHERE
!     NOMINALLY VALID ONLY FOR V < 1.0E08 CM/SEC
!
100 DO JSPC = 3 , KNSPC
!
!W    WRITE(10,198)JSPC
!W  198 FORMAT(1X,/,'JSPC =',I3)
!
    ZCHG = DBLE(JSPC - 1)
    ZL = 2.648 / DSQRT(ZCHG)
    ZC = 2.864E-04 * ZCHG * (ZCHG - 1.) * ZVAU
    IF(ZC < .541341133/(ZL**2) ) GO TO 102
    KERR = 1
    RETURN
!
!     ITERATIVE SOLUTION TO EQUATION (10)
!
!     (FIRST GUESS, FROM LINEAR FIT TO FIG. 3)
!
102 ZR = 9. + 11. * ZCHG / 45.
    ZR = - DLOG( ZC / (ZR**2) ) / ZL
    ZFR = ZR * ZR * DEXP(- ZL * ZR)
    ICOUNT = 0
!
105 IF(ZR < 2./ZL) GO TO 180
    IF(ICOUNT > 100) GO TO 181
    ICOUNT = ICOUNT + 1
!
    ZR = ZR + (ZC/ZFR - 1.) / (2./ZR - ZL)
    ZFR = ZR * ZR * EXP (- ZL * ZR)
!
    IF( ABS(ZFR - ZC)/ZC >= 0.001) GO TO 105
!
!     ITERATION COMPLETE TO 0.1% IN VELOCITY; COMPUTE SIGMA
!
    PSIGMA(JSPC) = 3.14159 * (0.529E-08 * ZR)**2
  end do
!
!     FILL IN Z = 1 CROSS SECTION WITH Z = 2 VALUE
!
  PSIGMA(2) = PSIGMA(3)
  RETURN
!
180 KERR = 2
  RETURN
181 KERR = 3
  RETURN
!
!
!     KOPT = 2; GROZDANOV & JANEV
!     RESULTS SHOWN ONLY FOR Z = 10, 20, AND 30, 2.E06 < V < 8.E08
!     CM/SEC; ALL OTHER POINTS BY INTERPOLATION OR EXTRAPOLATION
!
200 DO JSPC = 2 , KNSPC
    ZCHG = DBLE(JSPC - 1)
!
!     EMPIRICAL FIT TO FIGURE 3, CENTERED AT V = 2.0E08 CM/SEC
!
    ZSLOPE = - (.25 + .04 * ZCHG) * 1.0E-14
    Z0 = .11 * ZCHG * 1.0E-14
    PSIGMA(JSPC) = DMAX1(0., Z0 + ZSLOPE * DLOG10(ZVCMS/2.E08))
!
  end do
  RETURN
!
!
!
!     KOPT = 3 ; OLSON & SALOP CLASSICAL TRAJECTORY.  USES A
!     POWER LAW FIT TO FIG. 1 AT 4 VELOCITIES IN THE RANGE
!     2.7E08 < V < 5.E08 CM/SEC.  INPUT VELOCITIES OUTSIDE THIS
!     RANGE YIELD DATA FOR THE APPROPRIATE LIMITING VELOCITY.  THE
!     LAST GIVEN DATA CURVE IS FOR Z=36, HENCE DATA FOR Z>36
!     REPRESENTS AN EXTRAPOLATION.
!
300 CONTINUE
  Z3V = DMAX1(2.7E08, ZVCMS)
  Z3V = DMIN1(5.0E08, Z3V)
!
  IX = IDINT(Z3V/1.E08) - 1
  IF(IX > 3) IX = 3
  IXP1 = IX + 1
!
!     USE LINEAR FIT TO Z=8 CURVE TO FIND X-SECTION FOR Z=8 AT GIVEN
!     VELOCITY
!
  ZSIG8 = 7.43E-15 - 1.26E-23 * Z3V
!
!     INTERPOLATE TO FIND POWER LAW EXPONENTS FOR THIS VELOCITY; ONE
!     FOR Z<8, THE OTHER FOR Z>8.
!
  ZALT = ZFITLT(IX) + (ZFITLT(IXP1) - ZFITLT(IX)) * &
                   ( (Z3V-ZFITV(IX)) / (ZFITV(IXP1) - ZFITV(IX)) )
  ZAGT = ZFITGT(IX) + (ZFITGT(IXP1) - ZFITGT(IX)) * &
                   ( (Z3V-ZFITV(IX)) / (ZFITV(IXP1)-ZFITV(IX)) )
!
!     FIT PARAMETERS FOUND FOR THIS VELOCITY; COMPUTE X-SECTIONS
!
  DO JSPC = 2 , KNSPC
    ZDIV8 = DBLE(JSPC - 1) / 8.
    IF(ZDIV8 >= 1.) GO TO 310
    PSIGMA(JSPC) = ZSIG8 * ZDIV8**ZALT
    cycle
310 PSIGMA(JSPC) = ZSIG8 * ZDIV8**ZAGT
  end do
!
  RETURN
end subroutine adcxxs

end module adcxxs_mod
