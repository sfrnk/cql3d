SUBROUTINE ADCINIT
!
!**********************************************
!    Initializations for atomic data sets
!**********************************************
!
  implicit none
  integer i,j,k ! local
!
  real*8 APN,AQN,SIGMA,QN,EN,EIN,ENM,FNM,FNN,ENN
  integer NUCZ, NSPC, NVALNC
  COMMON / ADSDAT / NUCZ, NSPC, APN(100,10), AQN(100,10), &
                    NVALNC(100), SIGMA(10,10), QN(100,10), &
                    EN(100,10), EIN(100,5), ENM(100,5,10), &
                    FNM(100,5,10), FNN(100), ENN(100)
!
  real*8 RCLION,RRAREC,RDIREC,CIZLOS,RADRRC,RADDRC,RADCLX,RADBRM
  COMMON / ADELEC / RCLION(100), RRAREC(100), RDIREC(100), &
                    CIZLOS(100), RADRRC(100), RADDRC(100), &
                    RADCLX(100), RADBRM(100)
!
  real*8 RCXREC,RADBCX
  COMMON / ADNEUT / RCXREC(100), RADBCX(100)
!
  real*8 CEAVGZ,CEAVGZ2,CERAD,CELOS,CEFRAC,TOTREC,TOTION,TOTRAD
  COMMON / ADCEQ / CEAVGZ, CEAVGZ2, CERAD, CELOS, &
                   CEFRAC(100),TOTREC(100),TOTION(100), &
                   TOTRAD(100)
!
  integer LADEN, LADTIP, LTIPOK, LECI, LECIOK
  COMMON / ADPARM / LADEN, LADTIP, LTIPOK, LECI, LECIOK
!
  real*8 CDNN,CDNM,YHNNA,YHNNB,YHNNC,YHNMA,YHNMB,YHNMC
  integer LDRMLT
  COMMON / ADDIEL / CDNN(100), CDNM(100), &
                    YHNNA, YHNNB, YHNNC, YHNMA, YHNMB, YHNMC, &
                    LDRMLT
!
  real*8 ANNEUT, VNEUT
  integer NCXB, NCXOPT, NCXERR, IVUNIT
  COMMON / ADCXXC / ANNEUT(5), VNEUT(5), &
                    NCXB, NCXOPT, NCXERR, IVUNIT
!
!---DIELECTRONIC MULTIPLIER (1=1.0, 2=HAHN 3=INPUT HAHN)
  LDRMLT = 2
!
!---HAHN CONSTANTS (NN A,B,C; NM A,B,C)
  IF(LDRMLT-2) 1,2,3
!
1 YHNNA = 1.0
  YHNNB = 1.0
  YHNNC = 1.0
  YHNMA = 1.0
  YHNMB = 1.0
  YHNMC = 1.0
  GO TO 4
!
2 YHNNA = 0.2
  YHNNB = 0.7
  YHNNC = 1.4
  YHNMA = 0.1
  YHNMB = 0.55
  YHNMC = 1.0
  GO TO 4
!
3 YHNNA = 1.0
  YHNNB = 1.0
  YHNNC = 1.0
  YHNMA = 1.0
  YHNMB = 1.0
  YHNMC = 1.0
!
!----MAYER(0) OR MORE(1) ENERGIES; TAB IP(YES=1)
4 LADEN = 1
  LADTIP = 1
!
!----IONIZATION RATES (XSNQ=1, BELFAST=2, YOUNGER=3)
  LECI = 2
!
!----X-S OPTION (0-NONE 1=OSAS,2=GJ,3=OSCT)
  NCXOPT=2
!
!----ENERGY UNITS(1=CM/S,2=KEV/AMU)
  IVUNIT=2
!
!----NUMBER OF NEUTRAL BEAM COMPONENTS
  NCXB=1
!
!----MISC
  NCXERR=0
!
  DO I=1,100
    CDNN(I)=0.
    CDNM(I)=0.
    NVALNC(I)=0 !YuP[2020-11-16] Fixed BUG
    FNN(I)=0.0  !YuP[2020-11-16] Fixed BUG
    ENN(I)=0.0  !YuP[2020-11-16] Fixed BUG
  end do
!
  DO J=1,10
    DO I=1,100
      APN(I,J)=0.0
      AQN(I,J)=0.0
      SIGMA(J,J)=0.0 !YuP[2020-11-16] Fixed BUG. was SIGMA(I,J)
      QN(I,J)=0.0
      EN(I,J)=0.0
    end do
  end do
!
  DO I=1,100
    DO K=1,5
      EIN(I,K)=0.0
      DO J=1,10
        ENM(I,K,J)=0.0
        FNM(I,K,J)=0.0
      end do
    end do
  end do
!
  DO I=1,100
    RCLION(I)=0.0
    RRAREC(I)=0.0
    RDIREC(I)=0.0
    CIZLOS(I)=0.0
    RADRRC(I)=0.0
    RADDRC(I)=0.0
    RADCLX(I)=0.0
    RADBRM(I)=0.0
  end do
!
  DO I=1,100
    RCXREC(I)=0.0
    RADBCX(I)=0.0
  end do
!
  CEAVGZ=0.0
  CEAVGZ2=0.0
  CERAD=0.0
  CELOS=0.0
  DO I=1,100
    TOTION(I)=0.0
    CEFRAC(I)=0.0
    TOTREC(I)=0.0
    TOTRAD(I)=0.0
  end do
!
  DO I=1,5
    ANNEUT(I)=0.0
    VNEUT(I)=0.0
  end do
!
  RETURN
END SUBROUTINE ADCINIT
