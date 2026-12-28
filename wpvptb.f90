!
!
subroutine wpvptb
  implicit integer (i-n), real*8 (a-h,o-z)

!..................................................................
!     Reset some bounce average quantities for CQLP run
!..................................................................

  include 'param.h'
  include 'comm.h'

!.......................................................................
!     1. Set lambda=vptb=cos(theta_0)*tau to 1.0
!.......................................................................

  vptb(:,:)=1.d0 !YuP: all indexes, to be sure

  return
end
