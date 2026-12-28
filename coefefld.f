c
c
c
c
      subroutine coefefld
      implicit integer (i-n), real*8 (a-h,o-z)

c..................................................................
c     compute coefficients required to represent parallel
c     electric field (flux surface averaged) due to ohmic current.
c     cex and cet are for one surface, lcetx, and do not change during
c     the run: call this again only if lcetx.ne.l_.
c..................................................................

      include 'param.h'
      include 'comm.h'

      lcetx=l_
      cex=zero
      cet=zero
c     Division by 300. below is conversion to cgs: 300 volts/statvolt.
      if (cqlpmod .ne. "enabled") then
         if (efflag .eq. "toroidal") then
            coefld=-rmag*fpsi(lr_)*onovrp(2,lr_)*flxavgd(lr_)
     +           *charge/300./vnorm
cBH000926 Adding option for specification electric field parallel to B.
         elseif (efflag .eq. "parallel") then
            coefld=-r0drdz(lr_)*charge/300./vnorm  
         endif
      endif
      if (cqlpmod.eq."enabled") then
        if (mod(nummods,10).le.4 .or. transp.ne."enabled" .or. 
     +    lmidvel.eq.0) then
          coefld=-rmag*fpsi(lr_)/solrs(l_)**2
     +      /psis(l_)/bmidplne(lr_)*charge/300./vnorm
        else
          coefld=-rmag*fpsi(lr_)/0.125/(solrs(l_)+solrs(l_+1))**2
     +      /(psis(l_)+psis(l_+1))/bmidplne(lr_)*charge/300./vnorm
        endif
      endif

      iend=itl-1
      if (cqlpmod.eq."enabled" .and. symtrap.ne."enabled") iend=iyh

      do 40 i=1,iend
        ii=iy_(l_)+1-i !YuP[2021-03-11] iy-->iy_(l_)
        do 50 j=1,jx
          cex(i,j)=coefld*coss(i,l_)*xsq(j)
          cex(ii,j)=-cex(i,j)
          cet(i,j)=-coefld*sinn(i,l_)**2*x(j)
          cet(ii,j)=cet(i,j)
 50     continue
 40   continue
      return
      end
