!
!
subroutine micxinim
  implicit integer (i-n), real*8 (a-h,o-z)

!......................................................................
!     Creates a single integration coefficient. (if l_.eq.lmdpln_):
!     2*pi*sin(theta0)*|cos(theta0)|*tau*d(theta0), tau with no v.
!......................................................................

  include 'param.h'
  include 'comm.h'

        !This subr. is only called when if l_=lmdpln_
        !For CQLP, l_=lmdpln_=1

  do i=1,iy_(l_)
    vpint(i,lr_)=cynt2(i,l_)*abs(coss(i,l_))*tau(i,lr_)
  end do

  return
end
