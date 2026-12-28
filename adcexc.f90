SUBROUTINE ADCECEX(PTE, PNE)
!
!**************************************************************
!     COMPUTE RADIATION RATES RADCLX(JQ) (JOULE/SEC) DUE TO
!     COLLISIONAL EXCITATION FOR EACH IONIC SPECIES JQ = (IONIC
!     CHARGE + 1).  ALL EXCITATIONS ARE ASSUMED TO RESULT IN
!     RADIATIVE DECAYS.
!
!     REFERENCES:
!     1) POST ET AL. PPPL-1352 (CORRECTED)
!**************************************************************
!
  IMPLICIT REAL*8 (A-H,O-Z)
  IMPLICIT INTEGER (I-N)
!
  COMMON / ADSDAT / NUCZ, NSPC, APN(100,10), AQN(100,10), &
                    NVALNC(100), SIGMA(10,10), QN(100,10), &
                    EN(100,10), EIN(100,5), ENM(100,5,10), &
                    FNM(100,5,10), FNN(100), ENN(100)
!
  COMMON / ADELEC / RCLION(100), RRAREC(100), RDIREC(100), &
                    CIZLOS(100), RADRRC(100), RADDRC(100), &
                    RADCLX(100), RADBRM(100), TOTREC(100), &
                    TOTRAD(100)
!
  COMMON / CEXDAT / ZDNN(28), ZGAMNN(28)
!
  EXTERNAL ADCEUND, ADCEXPE1
!
  DATA (ZDNN(J),J=1,28) / 0., 0., &
    1.2, .91, .89, .92, .86, .87, .85, 0., &
    .72, .78, .76, .78, .75, .70, .68, .65, .65, &
    8 * .70, 0. /
!
  DATA (ZGAMNN(J),J=1,28) / 0., 0., &
    .54, .77, .58, .57, .41, .63, .66, 0., &
    .97, .96, .88, .86, .87, .85, .83, .81, &
    9 * .80, 0. /
!
  ESML=-45.d0
  ZJLKEV = 1.6021E-16
!
!
!
  ZTE = PTE
  ZNUC = DBLE(NUCZ)
!
!     ******** LOOP FOR ALL SPECIES EXCEPT FULLY IONIZED ********
!
  DO JQ = 1 , NUCZ
!
    ZCHG = DBLE(JQ - 1)
    IVALNC = NVALNC(JQ)
    IBOUND = NUCZ - JQ + 1
!
!     ***** N - N RATE *****
!
    ZZNN = 0.
    IF(FNN(JQ) == 0.) GO TO 30
!
    ZXNN = ENN(JQ) / ZTE
!
    IF(JQ /= 1) GO TO 20
    ZTEMP = .06 * (DSQRT(ZXNN) - 2.) / (1. + ZXNN)
    GO TO 22
!
20  IF(IBOUND <= 28) GO TO 21
    ZTEMP = .7 * (1. - .8 / ZCHG)
    GO TO 22
!
21  ZTEMP = ZDNN(IBOUND) * (1. - ZGAMNN(IBOUND) / ZCHG)
!
22  ZGNN = ZTEMP + .276 * ADCEXPE1(ZXNN)
!
    ZZNN = FNN(JQ) * ADCEUND(-ZXNN , ESML) * ZGNN
!
!     ***** SUM N - M RATES FROM ALL OCCUPIED SHELLS *****
!
30  ZNMSUM = 0.
!
!
    DO JN = 1 , IVALNC
!
      ZJN = DBLE(JN)
      IIJM = IVALNC
      IF(JN == IVALNC .OR. &
              AQN(JQ,IVALNC) == 0.) IIJM = IVALNC + 1
!
      DO JM = IIJM , 10
        ZJM = DBLE(JM)
!
        ZXNM = ENM(JQ,JN,JM) / ZTE
        ZTEMP = ZJM * (ZJM - ZJN) * (1. + (1. - 2./ZNUC) * ZXNM) / 20.
        ZGNM = .19 * (1. + .9 * (1. + ZTEMP) * ADCEXPE1(ZXNM))
!
!     NOTE THAT FNM HAS APN AND AQN FACTORS ALREADY INCLUDED
!
        ZZNM = FNM(JQ,JN,JM) * ADCEUND(-ZXNM , ESML) * ZGNM
        ZNMSUM = ZNMSUM + ZZNM
      end do
    end do
!
!
!
    ZTEMP = (ZZNN + ZNMSUM) / DSQRT(ZTE)
    IF(ZTEMP < 1.E-10) ZTEMP = 0.
    RADCLX(JQ) = PNE * ZJLKEV * 4.99E-10 * ZTEMP
!
  end do
!
!     ***************END OF JQ SPECIES LOOP ***************
!
  RADCLX(NSPC) = 0.
!
  RETURN
END
