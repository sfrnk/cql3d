c
c
      subroutine cfpsumlm(k,madd,nlm,llm,mlm,ndj,ndlm,tt)
      implicit integer (i-n), real*8 (a-h,o-z)

c..................................................................
c     Contribution of general species k (as the background species)
c     to the collisional coefficients cal,...,cfl of all general 
c     species at the present surface l_: sum over the Legendre order m
c     and bounce average (sum over the poloidal position l).
c     Called from cfpcoefn and cfpcoefr.
c
c     All sums have the form
c       C(i,j) = sum over (l,m) of W(i,lm)*T(j,lm),
c     where W has the Legendre functions ss, ssy, ssyy at the local 
c     pitch angle and the weights of the bounce average, and T has the 
c     velocity integrals. They are done as matrix products, with dgemm.
c     W=0 where the orbit i does not reach the position l.
c     The coefficients for species kk differ by a constant factor only.
c
c     Input:
c       madd=   2 for machine="mirror", else 1
c       nlm=    number of (l,m) pairs
c       llm(n),mlm(n)= l and m of the pair n. CQLP: llm=ls_
c       ndj,ndlm= first two dimensions of tt (ndlm.ge.nlm)
c       tt(j,n,1:6)= velocity-dependent factors of ca [ss], cb [ss], 
c               cc and ce [ssy], cd [ssy], cf [ss], cf [ssyy], 
c               including gamefac(j,k).
c
c     !SF[2026-12-27] Replaces the loops over i,j for each l and m in 
c     cfpcoefn and cfpcoefr; same result to roundoff.
c..................................................................

      include 'param.h'
      include 'comm.h'
      include 'timers.h'

      integer k,madd,nlm,ndj,ndlm,llm(ndlm),mlm(ndlm)
      real*8 tt(ndj,ndlm,6)

      real*8, allocatable, save :: ww(:,:,:), bb(:,:,:)
      integer nwsav, ntsav
      save nwsav, ntsav
      data nwsav/0/, ntsav/0/
      logical lsymm

      if (nlm.eq.0) return
      iiy=iy_(l_)
      if (nlm.gt.nwsav .or. iymax.gt.ntsav) then
        if (allocated(ww)) deallocate(ww,bb)
        allocate(ww(iymax,nlm,5),bb(iymax,jx,6))
        nwsav=nlm
        ntsav=iymax
      endif

      call tmr_start(kt_cfpsumm)
c..................................................................
c     Weights, W. ww(,,1): ca,cb; 2: cc; 3: cd,ce; 4,5: cf
c..................................................................
      lsymm= symtrap.eq."enabled" .and. madd.ne.2
      do 100 ilm=1,nlm
        l=llm(ilm)
        m=mlm(ilm)
        do iw=1,5
          do i=1,iymax
            ww(i,ilm,iw)=zero
          enddo
        enddo
        imx=imax(l,lr_)
        !In trapped region: no contribution from m=1,3,5... to the
        !bounce average (YuP-111202). Not for CQLP, which has
        !symtrap="disabled".
        if (symtrap.eq."enabled" .and. mod(m,2).eq.1) imx=min(imx,itl)
        do 90 i=1,imx
          ii=iiy+1-i
          s1=ss(i,l,m,lr_)
          s1i=ss(ii,l,m,lr_)
          s2=ssy(i,l,m,lr_)
          s2i=ssy(ii,l,m,lr_)
          s3=sinz(i,l,lr_)*s2
          s3i=sinz(ii,l,lr_)*s2i
          s4=sinz(i,l,lr_)*s1
          s4i=sinz(ii,l,lr_)*s1i
          s5=sinz(i,l,lr_)*ssyy(i,l,m,lr_)
          s5i=sinz(ii,l,lr_)*ssyy(ii,l,m,lr_)
          if (lsymm .and. i.ge.itl+1 .and. i.le.iyh) then
            !Symmetrize in trapped region: ca,cb,cf are even around 
            !pi/2, and cc,cd,ce are odd. 
            s1=half*(s1+s1i)
            s1i=s1
            s2=half*(s2-s2i)
            s2i=-s2
            s3=half*(s3-s3i)
            s3i=-s3
            s4=half*(s4+s4i)
            s4i=s4
            s5=half*(s5+s5i)
            s5i=s5
          endif
          if (cqlpmod.eq."enabled") then
            a1=one
            a2=one
            a2i=one
            a3=one
            a4=one
          else
            !Weights of the bounce average
            ax=abs(coss(i,l_))*dtau(i,l,lr_)
            ay=tot(i,l,lr_)/sqrt(bbpsi(l,lr_))
            a1=ax
            if (eqsym.ne."none") then    !i.e. up-down symm
              !bounce interval: additional contribution
              if (l.ne.lz .and. l.eq.lmax(i,lr_))
     +          a1=ax+dtau(i,l+1,lr_)*abs(coss(i,l_))
            else                         !eqsym="none"
              if (l.lt.lz_bmax(lr_) .and. l.eq.lmax(i,lr_)) then
                !trapped, with tips between l and l+1 (above midplane)
                a1=ax+dtau(i,l+1,lr_)*abs(coss(i,l_)) 
              elseif (l.gt.lz_bmax(lr_).and.l.eq.lmax(i+iyh,lr_)) then 
                !trapped, with tips between l and l-1 (below midplane)
                a1=ax+dtau(i,l-1,lr_)*abs(coss(i,l_))
              endif
            endif
            a2=ax*tot(i,l,lr_)
            a2i=ax*tot(ii,l,lr_)
            a3=ax*ay
            a4=ax*ay*tot(i,l,lr_)
          endif
          ww(i,ilm,1)=a1*s1
          ww(i,ilm,2)=a2*s2
          ww(i,ilm,3)=a3*s3
          ww(i,ilm,4)=a4*s4
          ww(i,ilm,5)=a4*s5
          if (madd.ne.2 .or. cqlpmod.eq."enabled") then
            ww(ii,ilm,1)=a1*s1i
            ww(ii,ilm,2)=a2i*s2i
            ww(ii,ilm,3)=a3*s3i
            ww(ii,ilm,4)=a4*s4i
            ww(ii,ilm,5)=a4*s5i
          endif
 90     continue
 100  continue

c..................................................................
c     Matrix products. bb(,,1:6)= ca,...,cf, for j=2,jx
c..................................................................
      nj=jx-1
      call dgemm('N','T',iiy,nj,nlm,one,ww(1,1,1),iymax,tt(2,1,1),ndj,
     +  zero,bb(1,2,1),iymax)
      call dgemm('N','T',iiy,nj,nlm,one,ww(1,1,1),iymax,tt(2,1,2),ndj,
     +  zero,bb(1,2,2),iymax)
      call dgemm('N','T',iiy,nj,nlm,one,ww(1,1,2),iymax,tt(2,1,3),ndj,
     +  zero,bb(1,2,3),iymax)
      call dgemm('N','T',iiy,nj,nlm,one,ww(1,1,3),iymax,tt(2,1,4),ndj,
     +  zero,bb(1,2,4),iymax)
      call dgemm('N','T',iiy,nj,nlm,one,ww(1,1,3),iymax,tt(2,1,3),ndj,
     +  zero,bb(1,2,5),iymax)
      call dgemm('N','T',iiy,nj,nlm,one,ww(1,1,4),iymax,tt(2,1,5),ndj,
     +  zero,bb(1,2,6),iymax)
      call dgemm('N','T',iiy,nj,nlm,one,ww(1,1,5),iymax,tt(2,1,6),ndj,
     +  one,bb(1,2,6),iymax)
      call tmr_stop(kt_cfpsumm)
      call tmr_flops(kt_cfpsumm,14.d0*iiy*nj*nlm)

c..................................................................
c     Add to each general species kk, including charge, ln(Lambda) 
c     and mass coefficients.
c..................................................................
      call tmr_start(kt_cfpbavg)
      do 490 kk=1,ngen
        if (colmodl.eq.4) then
          if (kk.eq.kelecg .and. k.eq.kelecg) goto 490
          if (kk.ne.kelecg .and. k.eq.ngen) goto 490
        endif
        anr1=gama(kk,k)*satioz2(k,kk)*one_
        if (anr1.lt.em90) goto 490
        anr2=anr1*satiom(kk,k)
        do 480 j=2,jx
          do 470 i=1,iiy
            cal(i,j,kk,l_)=cal(i,j,kk,l_)+anr2*bb(i,j,1)
            cbl(i,j,kk,l_)=cbl(i,j,kk,l_)+anr1*bb(i,j,2)
            ccl(i,j,kk,l_)=ccl(i,j,kk,l_)+anr1*bb(i,j,3)
            cdl(i,j,kk,l_)=cdl(i,j,kk,l_)+anr2*bb(i,j,4)
            cel(i,j,kk,l_)=cel(i,j,kk,l_)+anr1*bb(i,j,5)
            cfl(i,j,kk,l_)=cfl(i,j,kk,l_)+anr1*bb(i,j,6)
 470      continue
 480    continue
 490  continue
      call tmr_stop(kt_cfpbavg)
      call tmr_flops(kt_cfpbavg,12.d0*nj*iiy*ngen)

      return
      end
