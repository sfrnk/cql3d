!
!
      subroutine tdxin33d(a,rya,klrz,expn1,expm1)
      implicit integer (i-n), real*8 (a-h,o-z)
      save

!..................................................................
!     Fill in input arrays between center and edge parabolically.
!..................................................................

      dimension rya(0:klrz), a(0:klrz)
      e0=a(0) !YuP[2019-12-29]
      e1=a(1) !YuP[2019-12-29]
      do ll=1,klrz
        call profaxis1(e_out,expn1,expm1,e0,e1,rya(ll)) !YuP[2019-12-29]
        a(ll)=e_out !YuP[2019-12-29]      
      enddo
      return
      end subroutine tdxin33d
