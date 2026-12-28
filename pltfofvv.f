

c
c
      subroutine fofv(target,action)
      implicit integer (i-n), real*8 (a-h,o-z)
      character*(*) target,action
      save

c...............................................................
cmnt  This routine takes data stored in temp3 in (y,x) coordinates
c     and integrates over theta0 to get tam1 which is, in this case,
c     the isotropized distribution; Int(tam1*2*pi*vnorm**3*x**2*dx) is
c     the density.
c     SCChiu  10/7/94
c      xul,xuu: lower and upper values of x (normalized u)
c      ytl,ytu:  "     "   "      "    "  y (theta0)
c...............................................................

      include 'param.h'
      include 'comm.h'

      logical trnsfm
      trnsfm=(target.eq."velocity".and. relativ .ne. "disabled")

        do jp=1,jx
          tam2(jp)=0.
          do ip=1,iy_(l_)-1  !YuP[2021-03-11] iy-->iy_(l_)
            ip1=ip+1
            tam2(jp)=tam2(jp)+cynt2(ip,l_)*(temp3(ip,jp)
     1               +temp3(ip1,jp))
          enddo
          tam1(jp)=tam2(jp)/twopi
        enddo

      return
      end
