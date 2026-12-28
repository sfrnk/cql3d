module adcout_mod
  implicit none
  private
  public :: adcout

contains

SUBROUTINE ADCOUT(ZS,Z2S,EZRAD,EZLOSS,ZDISTR)
!
!**********************************************
!       PASS THE OUPUT DATA TO URER ARRAYS
!**********************************************
!
  use adc_m
  use param_m, only: dp
  real(dp) :: zs, z2s, ezrad, ezloss
  integer :: i
!
!
!
!
!
!
!
!
  real(dp) :: ZDISTR(*)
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
end subroutine adcout

end module adcout_mod
