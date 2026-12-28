module adctip_mod
  implicit none
  private
  public :: adctip

contains

SUBROUTINE ADCTIP(KTIPOK)
!
!*****************************************************************
!     SUBSTITUTE TABULATED IONIZATION POTENTIALS FOR THOSE
!     CALCULATED BY SHIELDING CONSTANTS IN SETENM.  NOTE THAT THE
!     'NUMBER OF EQUIVALENT ELECTRONS' IS NOT CORRECTLY RE-DEFINED
!     TO ACCOMPANY THIS PROCEDURE, BUT THE APPROXIMATION IS STILL
!     AN IMPROVEMENT FOR NEAR-NEUTRAL SPECIES.
!*****************************************************************
!
  use adc_m
  use param_m, only: dp
  integer :: ktipok
  integer :: ivalnc, jspc, jspcp1
!
!
  real(dp) :: ZTIP(100)
!
  DO JSPC = 1, 100
    ZTIP(JSPC) = 0.0
  end do
!
  IF(NUCZ /= 2) GO TO 3
!
!     HELIUM
!
  ZTIP(1) = 24.58E-3
  ZTIP(2) = 54.4E-3
!
  GO TO 100
3 IF(NUCZ /= 3) GO TO 4
!
!     LITHIUM
!
  ZTIP(1) = 5.4E-3
  ZTIP(2) = 75.6E-3
  ZTIP(3) = 122.4E-3
!
  GO TO 100
!
4 IF(NUCZ /= 4) GO TO 5
!
!     BERYLLIUM
!
  ZTIP(1) = 9.32E-3
  ZTIP(2) = 18.2E-3
  ZTIP(3) = 153.9E-3
  ZTIP(4) = 217.6E-3
!
  GO TO 100
!
5 IF(NUCZ /= 5) GO TO 6
!
!     BORON
!
  ZTIP(1) = 8.296E-3
  ZTIP(2) = 25.15E-3
  ZTIP(3) = 37.9E-3
  ZTIP(4) = 259.3E-3
  ZTIP(5) = 340.0E-3
!
  GO TO 100
!
6 IF(NUCZ /= 6) GO TO 8
!
!     CARBON
!
  ZTIP(1) = 11.3E-3
  ZTIP(2) = 24.4E-3
  ZTIP(3) = 47.9E-3
  ZTIP(4) = 64.5E-3
  ZTIP(5) = 0.392
  ZTIP(6) = 0.490
!
  GO TO 100
8 IF(NUCZ /= 8) GO TO 10
!
!     OXYGEN
!
  ZTIP(1) = 13.6E-3
  ZTIP(2) = 35.1E-3
  ZTIP(3) = 54.9E-3
  ZTIP(4) = 77.4E-3
  ZTIP(5) = 0.114
  ZTIP(6) = 0.138
  ZTIP(7) = 0.739
  ZTIP(8) = 0.871
!
  GO TO 100
10 IF(NUCZ /= 10) GO TO 13
!
!     NEON
!
  ZTIP(1) = 21.6E-3
  ZTIP(2) = 41.0E-3
  ZTIP(3) = 63.5E-3
  ZTIP(4) = 97.1E-3
  ZTIP(5) = 0.126
  ZTIP(6) = 0.158
  ZTIP(7) = 0.207
  ZTIP(8) = 0.239
  ZTIP(9) = 1.196
  ZTIP(10) = 1.362
!
  GO TO 100
13 IF(NUCZ /= 13) GO TO 18
!
!     ALUMINUM
!
  ZTIP(1) = 5.99E-3
  ZTIP(2) = 18.8E-3
  ZTIP(3) = 28.4E-3
  ZTIP(4) = 0.120
  ZTIP(5) = 0.154
  ZTIP(6) = 0.190
  ZTIP(7) = 0.241
  ZTIP(8) = 0.285
  ZTIP(9) = 0.330
  ZTIP(10) = 0.399
  ZTIP(11) = 0.442
  ZTIP(12) = 2.086
  ZTIP(13) = 2.304
!
  GO TO 100
18 IF(NUCZ /= 18) GO TO 22
!
!     ARGON
!
  ZTIP(1) = 15.8E-3
  ZTIP(2) = 27.6E-3
  ZTIP(3) = 40.7E-3
  ZTIP(4) = 59.8E-3
  ZTIP(5) = 75.0E-3
  ZTIP(6) = 91.0E-3
  ZTIP(7) = 0.124
  ZTIP(8) = 0.143
  ZTIP(9) = 0.422
  ZTIP(10) = 0.479
  ZTIP(11) = 0.539
  ZTIP(12) = 0.618
  ZTIP(13) = 0.686
  ZTIP(14) = 0.756
  ZTIP(15) = 0.855
  ZTIP(16) = 0.918
  ZTIP(17) = 4.121
  ZTIP(18) = 4.426
!
  GO TO 100
22 IF(NUCZ /= 22) GO TO 26
!
!     TITANIUM
!
  ZTIP(1) = 6.82E-3
  ZTIP(2) = 13.6E-3
  ZTIP(3) = 27.5E-3
  ZTIP(4) = 43.3E-3
  ZTIP(5) = 99.2E-3
  ZTIP(6) = 0.119
  ZTIP(7) = 0.141
  ZTIP(8) = 0.169
  ZTIP(9) = 0.193
  ZTIP(10) = 0.216
  ZTIP(11) = 0.265
  ZTIP(12) = 0.292
  ZTIP(13) = 0.787
  ZTIP(14) = 0.861
  ZTIP(15) = 0.940
  ZTIP(16) = 1.042
  ZTIP(17) = 1.131
  ZTIP(18) = 1.220
  ZTIP(19) = 1.342
  ZTIP(20) = 1.425
  ZTIP(21) = 6.249
  ZTIP(22) = 6.626
!
  GO TO 100
26 IF(NUCZ /= 26) GO TO 100
!
!     IRON
!
  ZTIP(1) = 7.87E-3
  ZTIP(2) = 16.2E-3
  ZTIP(3) = 30.7E-3
  ZTIP(4) = 54.8E-3
  ZTIP(5) = 75.0E-3
  ZTIP(6) = 99.0E-3
  ZTIP(7) = 0.125
  ZTIP(8) = 0.151
  ZTIP(9) = 0.235
  ZTIP(10) = 0.262
  ZTIP(11) = 0.290
  ZTIP(12) = 0.331
  ZTIP(13) = 0.361
  ZTIP(14) = 0.392
  ZTIP(15) = 0.457
  ZTIP(16) = 0.490
  ZTIP(17) = 1.265
  ZTIP(18) = 1.358
  ZTIP(19) = 1.456
  ZTIP(20) = 1.582
  ZTIP(21) = 1.689
  ZTIP(22) = 1.799
  ZTIP(23) = 1.950
  ZTIP(24) = 2.045
  ZTIP(25) = 8.828
  ZTIP(26) = 9.278
!
!     END OF CURRENT TABULATION; RETURN IF SELECTED
!     ELEMENT NOT PRESENT AND SET FLAG.
!
100 KTIPOK = 0
  IF(ZTIP(1) == 0.0) RETURN
!
  KTIPOK = 1
!
  DO JSPC = 1, NUCZ
    IVALNC = NVALNC(JSPC)
    JSPCP1 = JSPC + 1
!
    EIN(JSPC,IVALNC) = ZTIP(JSPC)
    EN(JSPCP1,IVALNC) = ZTIP(JSPC)
  end do
!
  RETURN
end subroutine adctip

end module adctip_mod
