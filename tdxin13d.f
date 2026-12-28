
!
!
      subroutine tdxin13d(a,rya,klrz,m,k,expn1,expm1)
      implicit integer (i-n), real*8 (a-h,o-z)
      save

!.............................................................
!     this is a utility parabolic "fill in" routine
!.............................................................

      dimension rya(0:klrz), a(m,0:klrz)
      e0=a(k,0) !YuP[2019-12-29]
      e1=a(k,1) !YuP[2019-12-29]
      do ll=1,klrz
        call profaxis1(e_out,expn1,expm1,e0,e1,rya(ll)) !YuP[2019-12-29]
        a(k,ll)=e_out !YuP[2019-12-29]
      enddo
      return
      end subroutine tdxin13d
