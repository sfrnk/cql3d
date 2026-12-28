!
!
subroutine wpvptb
  use mesh_m
  use surf_m
  implicit none

!..................................................................
!     Reset some bounce average quantities for CQLP run
!..................................................................

!.......................................................................
!     1. Set lambda=vptb=cos(theta_0)*tau to 1.0
!.......................................................................

  vptb(:,:)=1.d0 !YuP: all indexes, to be sure

  return
end
