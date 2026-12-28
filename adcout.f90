SUBROUTINE ADCOUT(ZS,Z2S,EZRAD,EZLOSS,ZDISTR)
!
!**********************************************
!       PASS THE OUPUT DATA TO URER ARRAYS
!**********************************************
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
                    RADCLX(100), RADBRM(100)
!
  COMMON / ADNEUT / RCXREC(100), RADBCX(100)
!
  COMMON / ADPARM / LADEN, LADTIP, LTIPOK, LECI, LECIOK
!
  COMMON / ADDIEL / CDNN(100), CDNM(100), &
                    YHNNA, YHNNB, YHNNC, YHNMA, YHNMB, YHNMC, &
                    LDRMLT
!
  COMMON / ADCEQ / CEAVGZ, CEAVGZ2, CERAD, CELOS, &
                   CEFRAC(100),TOTREC(100),TOTION(100), &
                   TOTRAD(100)
!
  COMMON / ADCXXC / ANNEUT(5), VNEUT(5), &
                    NCXB, NCXOPT, NCXERR, IVUNIT
!
  DIMENSION ZDISTR(*)
!
  ZS=CEAVGZ
  Z2S=CEAVGZ2
  EZRAD=CERAD
  EZLOSS=CELOS

  DO I=1,NSPC
    ZDISTR(I)=CEFRAC(I)
  end do
!
  RETURN
END
