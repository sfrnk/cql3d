c
c
      subroutine coefsyad(k)
      implicit integer (i-n), real*8 (a-h,o-z)
      save

c..................................................................
c     Adds in contribution of synchrotron radiation to coefficients..
c..................................................................

      include 'param.h'
      include 'comm.h'

      if (k .ne. kelecg .or. syncrad .eq. "disabled") return
c     synca and syncd are for one surface, lsync, and do not change
c     during the run.
      if (lsync.ne.l_) then
        call synchrad
        lsync=l_
      endif
      do 20 i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
        do 21 j=1,jx
          da(i,j)=da(i,j)+synca(i,j)
          dd(i,j)=dd(i,j)+syncd(i,j)
 21     continue
 20   continue
      return
      end
