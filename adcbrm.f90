SUBROUTINE ADCBREM(PTE, PNE)
!
!***************************************************************
!     INPUT : PTE, NUCZ, NSPC
!     OUTPUT : RADBRM
!
!     COMPUTE BREMSSTRAHLUNG RADIATION RADBRM(JQ) (JOULE/SEC)
!     FOR EACH IONIC SPECIES JQ = (IONIC CHARGE + 1).
!
!     REFERENCES:
!     1) POST ET AL. PPPL-1352 (CORRECTED)
!     2) KARZAS AND LATTER
!     3) TUCKER
!***************************************************************
!
  use adc_m
  use param_m, only: dp
  implicit none
  real(dp) :: pte, pne
  integer :: jq
  real(dp) :: zchg, zgff, zte
!
!
!
!
  ZTE = PTE
!
!     USE FIXED FREE-FREE GAUNT FACTOR ZGFF = 1.2
!
  ZGFF = 1.2
!
  DO JQ = 1 , NSPC
    ZCHG = DBLE(JQ - 1)
    RADBRM(JQ) = PNE * 4.85E-31 * ZCHG * ZCHG * DSQRT(ZTE) * ZGFF
  end do
!
  RETURN
END
