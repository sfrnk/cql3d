      
      subroutine chek(x,xmin,xmax,imin,imax,ick)
      implicit integer (i-n), real*8 (a-h,o-z)
      ick = 0
      if(imin.eq.0) go to 10
      if(x.ge.xmin) go to 10
      ick = 1
      return
 10   continue
      if(imax.eq.0) return
      if(x.gt.xmax) ick = 1
      return
      end subroutine chek

cKinsey substituted crsecs version below (from onetwo)
c$$$c     ONETWO DIVERGENCE
c$$$      subroutine crsecs(atw, ebkev, ibion, ke, kz, mb, mfm1,
c$$$     *  nion, vbeam, zne, zni, zte, zzi,
c$$$     *  sgvxne, sgxn, sgxnmi,iexcit,
c$$$     *  dtemax,dnemax,dzemax)
c$$$      implicit integer (i-n), real*8 (a-h,o-z)
c$$$      save
c$$$c
c$$$c     ONETWO DIVERGENCE
c$$$
c$$$c     this subroutine calculates charge exchange, proton ionization, and
c$$$c     electron ionization cross sections from the fitted results of
c$$$c     freeman and jones, clm-r137, culham (1974) for iexcit=0.
c$$$c     But for iexcit=-1 W. Stearns simplified formula is used.
c$$$c
c$$$      dimension atw(*), ebkev(*), vbeam(ke,*),
c$$$     *  zne(*), zni(kz,*), zte(*), zzi(kz,*),
c$$$     *  sgvxne(*), sgxn(kz,ke,*), sgxnmi(ke,*)
c$$$ccc   
c$$$      dimension cfione(7),cfionp(7)
c$$$ccc   
c$$$      data cfione/-3.173850e+01,1.143818e+01,
c$$$     1  -3.833998,7.046692e-01,-7.431486e-02,4.153749e-03,
c$$$     2  -9.486967e-05/
c$$$      data cfionp/-4.203309e+01,3.557321,
c$$$     1  -1.045134,3.139238e-01,-7.454475e-02,8.459113e-03,
c$$$     2  -3.495444e-04/
c$$$ccc 
c$$$c      write(*,*) 'cfione(1),cfione(2),cfionp(1),cfionp(1)',
c$$$c     +            cfione(1),cfione(2),cfionp(1),cfionp(1)
c$$$c     ONETWO DIVERGENCE
c$$$      if (iexcit.eq.-1) go to 100
c$$$      do 10 i=1,mfm1
c$$$        alogt=0.
c$$$        teev = 1.e3*zte(i)
c$$$c990131        if(teev.gt.1.) alogt=alog(teev)
c$$$        if(teev.gt.1.) alogt=log(teev)
c$$$        if(teev.gt.1.e+05) alogt=11.51
c$$$        expo=cfione(7)
c$$$        do 11 ii=1,6
c$$$          if7=7-ii
c$$$          expo=expo*alogt+cfione(if7)
c$$$ 11     continue
c$$$        sgvxne(i)=exp(expo)*zne(i)
c$$$ 10   continue
c$$$ccc   
c$$$      do 120 ib=1,mb
c$$$        do 121 j=1,3
c$$$          veli=1./vbeam(j,ib)
c$$$          do 122 i=1,mfm1
c$$$            sgxn(i,j,ib)  = sgvxne(i)*veli
c$$$ 122      continue
c$$$ 121    continue
c$$$ 120  continue
c$$$      do 280 ib=1,mb
c$$$        do 281 ion=1,nion
c$$$          do 27 j=1,3
c$$$            if(atw(ion).gt.3.01) go to 25
c$$$            e = 1.e3*ebkev(ib)/(j*atw(ibion))
c$$$c990131            aloge=alog10(e)
c$$$            aloge=log10(e)
c$$$            sigcx=.6937e-14*(1.-.155*aloge)**2/
c$$$     1        (1.+.1112e-14*e**3.3)
c$$$            aloge=aloge*2.302585093-6.907755279
c$$$            if(aloge.le.-2.30258) go to 21
c$$$            expo=cfionp(7)
c$$$            do 22 ii=1,6
c$$$              if7=7-ii
c$$$              expo=expo*aloge+cfionp(if7)
c$$$ 22         continue
c$$$            sigi=exp(expo)
c$$$            go to 23
c$$$ 21         continue
c$$$            sigi=0.
c$$$ 23         continue
c$$$ccc   
c$$$            do 24 i=1,mfm1
c$$$              sgxncx = sigcx*zni(i,ion)
c$$$              sgxni  = sigi*zni(i,ion)
c$$$              sgxn(i,j,ib)=sgxn(i,j,ib)+sgxncx+sgxni
c$$$ 24         continue
c$$$            go to 27
c$$$c------------------------------------------------------------
c$$$c     r.e. olson et al., phys. rev. lett. 41, 163 (1978)
c$$$c------------------------------------------------------------
c$$$ 25         ebi=ebkev(ib)/(j*atw(ibion))
c$$$            do 26 i=1,mfm1
c$$$              rpath=1.0e-17*zni(i,ion)*46.*zzi(i,ion)*
c$$$     .          (32.*zzi(i,ion)/ebi)*(1.-exp(-ebi/(32.*zzi(i,ion))))
c$$$              sgxn(i,j,ib)=sgxn(i,j,ib)+rpath
c$$$ 26         continue
c$$$c------------------------------------------------------------
c$$$ 27       continue
c$$$ 281    continue
c$$$ 280  continue
c$$$ccc   
c$$$      do 38 ib=1,mb
c$$$        if(ib.gt.1 .and. ebkev(ib).eq.ebkev(1)) go to 36
c$$$        do 35 j=1,3
c$$$          sgxnm=sgxn(1,j,ib)
c$$$          do 31 i=2,mfm1
c$$$            if(sgxnm.lt.sgxn(i,j,ib)) sgxnm=sgxn(i,j,ib)
c$$$ 31       continue
c$$$          sgxnmi(j,ib)=1./sgxnm
c$$$ 35     continue
c$$$        go to 38
c$$$ 36     do 37 j=1,3
c$$$ 37     sgxnmi(j,ib) = sgxnmi(j,1)
c$$$ 38   continue
c$$$      return
c$$$ccc   
c$$$c     ONETWO DIVERGENCE
c$$$
c$$$c..................................................................
c$$$c     Stearns formula
c$$$c..................................................................
c$$$
c$$$ 100  continue
c$$$      do 112 ib=1,mb
c$$$        do 111 j=1,3
c$$$          sigeff1=7.e-19*(dzemax+.2)**.65
c$$$          sigeff2=(3.*dnemax/(2.*dtemax+1.))**.118
c$$$          tem=dfloat(j)*atw(ibion)
c$$$          tem1=-(.7+.02*dzemax)
c$$$          sigeff3=(ebkev(ib)/(1000.*tem))**tem1
c$$$          sigeff=sigeff1*sigeff2*sigeff3
c$$$          do 110 i=1,mfm1
c$$$            sgxn(i,j,ib)=sigeff*zne(i)
c$$$ 110      continue
c$$$          sgxnmi(j,ib)=1./sgxn(1,j,ib)
c$$$ 111    continue
c$$$ 112  continue
c$$$      return
c$$$      end
c
c
      subroutine crsecs(iexcit,atw,ebkev,ibion,mb,mfm1,nion,vbeam,zne,
     .                  zni,zte,zzi,dtemax,dnemax,dzemax,
     .                  sgvxne,sgxn,sgxnmi,ibstart) !for iexcit.le.0 only
      !YuP: subr.crsecs might have bugs in sgxn() array usage.
c
c     This subroutine calculates charge exchange, proton ionization, and
c     electron ionization cross sections from the fitted results of
c     freeman and jones, clm-r137, culham (1974).
c
      implicit  integer (i-n), real*8 (a-h, o-z)
c      include 'params.inc'   BH: The file is in Kinsey's cql3d update.
c                                 Not needed except in standalone freya.
      include 'param.h'
CMPIINSERT_INCLUDE
c
      integer mb, nion, ibion
      real*8 atw(kion), ebkev(kb), vbeam(ke,kb), zne(kz), zni(kz,kion),
     .    zte(kz), zzi(kz,kion), sgvxne(kz)
      real*8 sgxn(kcmp1,kz,kbe,ksge), sgxnmi(ke,kb)  ! stand alone code
c
      real*8  cfione(7), cfionp(7)
c
      data cfione / -3.173850D+01, 1.143818D+01, -3.833998D0, 
     .    7.046692D-01, -7.431486D-02, 4.153749D-03, -9.486967D-05/
      data cfionp / -4.203309D+01, 3.557321D0, -1.045134D0,
     .    3.139238D-01, -7.454475D-02, 8.459113D-03, -3.495444D-04/
c
c---:----1----:----2----:----3----:----4----:----5----:----6----:----7-c
c
c... initializations
c     
CMPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'crsecs might have a bug... Use iexcit=5' !YuP[2022-12]
      !It could be ok if only one beam is used. See "BUG?" below.
CMPIINSERT_ENDIF_RANK

      if (ibstart.eq.1) then
      do ib=1,kb
         do j=1,ke
            sgxnmi(j,ib)=0.D0
            !do i=1,kz
            !   do k=1,kcmp1 !=1:4
            !      sgxn(k,i,j,ib)=0.D0 !YuP[2022-12-15] BUG?
            !      !See above: real*8 sgxn(kcmp1,kz,kbe,ksge)
            !   enddo
            !enddo
         enddo
      enddo
      sgxn=0.d0 !!YuP[2022-12-15] Replaced the above
      endif  !On ibstart.eq.1
      do i=1,kz
       sgvxne(i)=0.D0
      enddo
c
      if (iexcit.eq.-1) go to 200
c
      do 20 i = 1, mfm1
        alogt = 0.
        teev = 1.D3 * zte(i)
        if (teev.gt.1.D0) alogt = dlog(teev)
        if (teev.gt.1.D5) alogt = 11.51D0
        expo = cfione(7)
        do 10 ii = 1, 6
          if7 = 7 - ii
          expo = expo * alogt + cfione(if7)
   10   continue
        sgvxne(i) = dexp(expo) * zne(i)
   20 continue
c
      do 50 ib=ibstart,mb
        do 40 j=1,ke !was 3
          index=ke*(ib-1)+j !YuP[2023-01-24] combined energy&beam_index
          veli= 1.0 / vbeam(j,ib)
          do 30 i=1,mfm1
            !sgxn(4,i,j,ib) = sgvxne(i) * veli  !YuP[2022-12-15] BUG?
            !See above: real*8 sgxn(kcmp1,kz,kbe,ksge)
            !YuP: Need to change j->ke*(ib-1)+j, ib->1
            sgxn(4,i,index,1) = sgvxne(i) * veli !YuP[2023-01-24]
   30     continue
   40   continue
   50 continue
c
      do 110 ib=ibstart,mb
        do 100 ion=1,nion
          do 90 j=1,ke !was 3
            index=ke*(ib-1)+j !YuP[2023-01-24] combined energy&beam_index
            if (atw(ion).le.3.01) then
              e= 1.D3 * ebkev(ib) / (j*atw(ibion))
              aloge= dlog10(e)
              sigcx= .6937D-14 * (1.D0-.155D0*aloge) ** 2 /
     .            (1.D0+.1112D-14*e**3.3D0)
              aloge= aloge * 2.302585093D0 - 6.907755279D0
              if (aloge.gt.-2.30258) then
                expo= cfionp(7)
                do 60 ii=1, 6
                  if7= 7 - ii
                  expo= expo * aloge + cfionp(if7)
   60           continue
                sigi= dexp(expo)
              else
                sigi = 0.D0  !YuP[2018-01-23] corrected sig to sigi
              endif
c
              do 70 i=1,mfm1
                sgxncx= sigcx * zni(i,ion)
                sgxni= sigi * zni(i,ion)
                !sgxn(4,i,j,ib) = sgxn(4,i,j,ib) + sgxncx + sgxni !YuP[2022-12-15] BUG?
                !      !See above: real*8 sgxn(kcmp1,kz,kbe,ksge)
                !YuP: Need to change j->ke*(ib-1)+j, ib->1
                sgxn(4,i,index,1)=sgxn(4,i,index,1)+sgxncx+sgxni !YuP[2023-01-24]
   70         continue
c
            else
c------------------------------------------------------------
c  r.e. olson et al., phys. rev. lett. 41, 163 (1978)
c------------------------------------------------------------
              ebi= ebkev(ib) / (j*atw(ibion))
              do 80 i=1,mfm1
                rpath = 1.0D-17 * zni(i,ion) * 46.D0 * zzi(i,ion) * 
     .             (32.D0*zzi(i,ion)/ebi) * 
     .             (1.D0-dexp(-ebi/(32.D0*zzi(i,ion))))
                !sgxn(4,i,j,ib) = sgxn(4,i,j,ib) + rpath !YuP[2022-12-15] BUG?
                !      !See above: real*8 sgxn(kcmp1,kz,kbe,ksge)
                !YuP: Need to change j->ke*(ib-1)+j, ib->1
                sgxn(4,i,index,1)= sgxn(4,i,index,1) +rpath !YuP[2023-01-24]
   80         continue
            endif
c------------------------------------------------------------
   90     continue
  100   continue
  110 continue
c
c         do ib=ibstart,mb
c           do j=1,3
c             do i=1,mfm1
c       write(*,'(3i3,2x,1p1e10.4,a14)') i,j,ib,sgxn(4,i,j,ib), ' sgxn'
c             enddo
c           enddo
c         enddo
c
      do 150 ib=ibstart,mb
        if (ib.le.1.or.ebkev(ib).ne.ebkev(1)) then
          do 130 j=1,ke !was 3
            index=ke*(ib-1)+j !YuP[2023-01-24] combined energy&beam_index
            !sgxnm = sgxn(4,1,j,ib) !YuP[2022-12-15] BUG?
            !See above: real*8 sgxn(kcmp1,kz,kbe,ksge)
            sgxnm = sgxn(4,1,index,1) !YuP[2023-01-24]
            do 120 i=2,mfm1
              !if (sgxnm.lt.sgxn(4,i,j,ib)) sgxnm = sgxn(4,i,j,ib) !YuP[2022-12-15] BUG?
              !See above: real*8 sgxn(kcmp1,kz,kbe,ksge)
              !YuP: Need to change j->ke*(ib-1)+j, ib->1
              if (sgxnm.lt.sgxn(4,i,index,1)) sgxnm=sgxn(4,i,index,1) !YuP[2023-01-24]
  120       continue
            sgxnmi(j,ib) = 1.D0 / sgxnm
  130     continue
        else
          do 140 j=1,ke !was 3
            sgxnmi(j,ib) = sgxnmi(j,1)
  140     continue
        endif
  150 continue
c
      return
c
c..................................................................
c     Stearns formula
c..................................................................
c
 200  continue
      do 212 ib=ibstart,mb
        do 211 j=1,ke !was 3
          index=ke*(ib-1)+j !YuP[2023-01-24] combined energy&beam_index
          sigeff1=7.D-19*(dzemax+.2)**.65
          sigeff2=(3.*dnemax/(2.*dtemax+1.))**.118
          tem=dfloat(j)*atw(ibion)
          tem1=-(.7+.02*dzemax)
          sigeff3=(ebkev(ib)/(1000.*tem))**tem1
          sigeff=sigeff1*sigeff2*sigeff3
          do 210 i=1,mfm1
            !sgxn(4,i,j,ib)=sigeff*zne(i) !YuP[2022-12-15] BUG?
            !See above: real*8 sgxn(kcmp1,kz,kbe,ksge)
            !YuP: Need to change j->ke*(ib-1)+j, ib->1
            sgxn(4,i,index,1)=sigeff*zne(i) !YuP[2023-01-24]
 210      continue
          !sgxnmi(j,ib)=1./sgxn(4,1,j,ib) !YuP[2022-12-15] BUG?
          !See above: real*8 sgxn(kcmp1,kz,kbe,ksge)
          !YuP: Need to change j->ke*(ib-1)+j, ib->1
          sgxnmi(j,ib)=1./sgxn(4,1,index,1) !YuP[2023-01-24]
 211    continue
 212  continue
c
c         do ib=ibstart,mb
c           do j=1,3
c             do i=1,mfm1
c       write(*,'(3i3,2x,1p1e10.4,a14)') i,j,ib,sgxn(4,i,j,ib), ' sgxn2'
c             enddo
c           enddo
c         enddo
c
      return
      end subroutine crsecs
c
c
      subroutine freyorb(atw, codeid, drutpi, drini, droti,
     *  ic, iskip, izi, mfm1, norb, pinsid, potsid, pzone,
     *  rinsid, rotsid, rzone, ri, zetai, v, zi,
     *  ipass, iaxis, ier, izp, wid, wt, zeta,angmtp)
      implicit integer (i-n), real*8 (a-h,o-z)
      save
c
c     This subroutine calculates the following orbit parameters for a
c     fast ion:
c     ipass : 1, particle is passing
c     0, particle is trapped
c     iaxis : 1, particle encircles the axis
c     0, particle does not encircle the axis
c     ier   : 1, routine had difficulty determining orbit
c     0, routine obtained reasonable orbit
c     izp   : outermost zone of orbit
c     wid   : weight giving approximate fraction of time spent
c     by fast ion in each zone
c     zeta  : approximate pitch angle cosine in each zone along
c     orbit
c     The fast ion is assumed to be initially traveling in the
c     co-current direction.
c
      dimension pinsid(*), potsid(*), rinsid(*), rotsid(*)
      dimension wt(*), zeta(*), angmtp(*)
      character*8 codeid,flagm,flagp
      data eoverc / 1.6e-20 /
      data xmassp / 1.673e-24 /
c
      zero=0.d0
      one=1.d0
      onem5=1.d-5
      onep5=1.d5
      onem3=1.d-3

c     initialize parameters
c
      flagp = ' '
      flagm = ' '
      ier   = 0
      itm   = 0
      izm   = izi
      psim  = 0.
      rm    = 0.
      wid   = 0.
      do 2 i=1,mfm1
        wt(i) = 0.
        angmtp(i) = 0.
c     angmtp will be used for orbit smearing aof angular momentum
c     this option will be implemented later
    2 zeta(i) = 0.
      wt(izi) = 1.
      zeta(izi) = zetai
c
c     calculate ion mass times c/e; initialize rmajor and psiax
c
      xmass  = atw*xmassp/eoverc
      rmajor = rotsid(1)
      psiax  = potsid(1)
c
c     calculate poloidal magnetic flux at the fast ion birth point
c
      psii = pzone
      if(codeid.ne.'onedee') go to 5
      call inter(droti,0,mfm1,zero,potsid,rzone,psii)
    5 continue
c
c     determine whether fast ion is passing or trapped
c
      pang = xmass*v*zetai*ri - psii
      ipass = 1
      if(abs(zetai).eq.1.) go to 40
      if(zetai.eq.zero) go to 30
      rt = (1.-zetai**2)*ri
      if(rt.gt.rmajor) go to 10
      call inter(drini,0,mfm1,rmajor,pinsid,rt,psit)
      go to 20
 10   call inter(droti,0,mfm1,rmajor,potsid,rt,psit)
 20   pangt = -psit
      if(pang.gt.pangt) go to 40
 30   ipass = 0
 40   continue
c
c     determine whether ion encircles the magnetic axis
c
      iaxis = 1
      zetax2 = 1. - (1.-zetai**2)*ri/rmajor
      if(zetax2.le.0.) go to 50
      zetax = sqrt(zetax2)
      if(ipass.eq.0) zetax = -zetax
      pangx = xmass*v*zetax*rmajor - psiax
      if(ipass.ne.0 .and. pang.lt.pangx) go to 60
      if(ipass.eq.0 .and. pang.gt.pangx) go to 60
 50   iaxis = 0
 60   continue
c
c     calculate poloidal magnetic flux and zone index at outer major
c     radius of orbit
c
      c1 = (1.-zetai**2)*ri
      c2 = 1./(xmass*v)
      c3 = zetai*ri - c2*psii
      if(codeid.ne.'onedee') go to 110
      ra = rmajor + rzone
      go to 115
 110  call inter(drutpi,1,mfm1,psiax,rotsid,psii,ra)
 115  ra = ra + 2.
      
      call scalit(ra, rp, zero, onep5, 1, 1, itp, 10,onem5,onem3,one,0,
     *  c1, c2, c3, droti, mfm1, psip, potsid, rmajor)
      if(rp.lt.ri-0.01 .or. rp.lt.rmajor .or. itp.lt.0) flagp = '*'
      if(flagp.eq.'*') go to 340
      if(codeid.ne.'onedee') go to 150
      xzp = (rp-rmajor)*droti + 1.
      go to 160
 150  xzp = sqrt(psip-psiax)*drutpi + 1.
 160  izp = xzp
      izp = max0(izp,izi)
      izp = min0(izp,mfm1+1)
      zetap = (pang+psip)/(xmass*v*rp)
c
c     determine whether ion is confined or lost; return if it is lost
c
      if(izp.gt.mfm1) go to 350
c
c     calculate poloidal magnetic flux and zone index at inner major
c     radius of orbit
c
      if(iaxis.eq.0) go to 220
      if(codeid.ne.'onedee') go to 210
      ra = rmajor - rzone
      go to 215
 210  call inter(drutpi,1,mfm1,psiax,rinsid,psii,ra)
 215  call scalit(ra, rm, zero, onep5, 1, 1, itm,10,onem5,-onem3,one,0,
     *  c1, c2, c3, drini, mfm1, psim, pinsid, rmajor)
      go to 240
 220  ra = rmajor + 0.25*(rp-rmajor)
      call scalit(ra, rm, zero, onep5, 1, 1, itm,10,onem5,onem3,one,0,
     *  c1, c2, c3, droti, mfm1, psim, potsid, rmajor)
 240  continue
      if(ipass.eq.0 .and. rm.gt.ri+0.01) flagm = '*'
      if(iaxis.ne.0 .and. rm.gt.rmajor) flagm = '*'
      if(itm.lt.0) flagm = '*'
      if(rm.gt.rp-0.01) flagm = '*'
      if(flagm.eq.'*') go to 340
      if(codeid.ne.'onedee') go to 250
      xzm = abs(rmajor-rm)*droti + 1.
      go to 260
 250  xzm = sqrt(psim-psiax)*drutpi + 1.
 260  izm = xzm
      izm = min0(izm,izi)
      zetam = (pang+psim)/(xmass*v*rm)
c
c     calculate orbit width
c
      wid = (rp-rmajor) - abs(rmajor-rm)
c990131      wid = amax1(wid,0.)
      wid = max(wid,zero)
c
c     calculate weights by zone; assume ion spends equal time in each
c     zone it fully traverses and proportionately less time in the
c     innermost and outermost zones of the orbit
c
      if(izp.eq.izm) go to 350
      wtm = 1. - (xzm - izm)
      wtp = xzp - izp
      wtx = 1./(wtm+wtp+izp-izm-1.)
      wt(izm) = wtm*wtx
      wt(izp) = wtp*wtx
      if(izp.eq.izm+1) go to 320
      do 310 i=izm+1,izp-1
 310  wt(i) = wtx
 320  continue
c
c     calculate pitch angle cosines by zone; assume cosine varies
c     linearly with zone index
c
      zdif = zetap - zetam
      zeta(izm) = zetam + 0.5*wt(izm)*zdif
      zeta(izp) = zetap - 0.5*wt(izp)*zdif
      if(izp.eq.izm+1) go to 350
      do 330 i=izm+1,izp-1
 330  zeta(i) = zeta(i-1) + wt(i)*zdif
      go to 350
c
c     set error flag if error was detected
c
 340  izp = izi
      ier = 1
c
c     print out selected results
c
 350  continue
      if(norb.eq.0) return
      nout = iabs(norb)
      if(ic.eq.1) write(nout,1010)
      if(mod(ic-1,iskip).ne.0) return
      write(nout,1020) ic, ipass, iaxis, zetai, ri, zi, psii, rp, flagp,
     *  psip, rm, flagm, psim, itp, itm, izi, izm, izp
      if(norb.lt.0) return
      if(izp.gt.mfm1) return
      write(nout,1030) (wt(i), i=1,mfm1)
      write(nout,1040) (zeta(i), i=1,mfm1)
      return
c
 1010 format(/' orbit parameters'//
     *  4x,'ic ip ix',7x,'zetai',10x,'ri',10x,'zi',8x,'psii',
     *  10x,'rp',8x,'psip',10x,'rm',8x,'psim',
     *  ' itp itm izi izm izp')
 1020 format(i6,2i3,f12.4,2f12.2,e12.3,2(f12.2,a1,e11.3),5i4)
 1030 format(' wt',f9.4,9f12.4/(10f12.4))
 1040 format(' zeta',f7.4,9f12.4/(10f12.4))
      end
c
c
c$$$ Replaced by Kinsey, when adding ADAS cross-sections to old (1990's)
c$$$ CQL3D/NFREYA  (June-July 2013).
c$$$      subroutine inject(atw, codeid, drutpi, droti, dri, dzi,
c$$$     *  elongi, ib, ie, ke, kz, kbe, ki, mfm1, mim1, mjm1,
c$$$     *  newpar, psiax, psi,
c$$$     *  r, rmajor, rin, rmax, sgxn, sgxnmi,
c$$$     *  x0, y0, z0, vx0, vy0, vz0, vbeam, z, zax, zmin, zmax,
c$$$     *  izone, pzone, rzone, rpos, xpos, ypos, zpos)
c$$$      implicit integer (i-n), real*8 (a-h,o-z)
c$$$      save
c$$$c
c$$$c     this subroutine follows the particle from the pivot point
c$$$c     into, through, or around the plasma.
c$$$c
c$$$      dimension psi(ki,*), sgxn(4,kz,kbe,*), sgxnmi(ke,*),
c$$$     *  r(*), z(*), vbeam(ke,*)
c$$$      character codeid*8
c$$$
c$$$      integer iflag
c$$$      data       seed0    /0.0d0/
c$$$
c$$$c      iflag=0
c$$$c
c$$$c%OS  
c$$$cbh   (930920) print *,' WARNING: isol not defined in inject'
c$$$c%OS  
c$$$cbh   (930920) if(newpar.eq.0 .and. isol.eq.0) go to 140
c$$$      if(newpar.eq.0) go to 100
c$$$c
c$$$c     calculate times for particle to enter and exit toroidal box
c$$$c     surrounding plasma
c$$$c
c$$$      call timtor(rin, rmax, x0, y0, z0, vx0, vy0, vz0, zmin, zmax,
c$$$     *  tenter, texit)
c$$$c      write(*,*) 'inject:rin,rmax,x0,y0,z0,vx0,vy0,vz0,zmin,zmax',
c$$$c     +     ',tenter,texit',
c$$$c     +     rin,rmax,x0,y0,z0,vx0,vy0,vz0,zmin,zmax,tenter,texit
c$$$
c$$$c      write(*,*)'inject: tenter',tenter
c$$$      if(tenter.le.-1.e10) go to 140
c$$$c      write(*,*)'inject: tenter',tenter
c$$$c
c$$$c     advance particle to edge of box
c$$$c
c$$$      x0=x0+vx0*tenter
c$$$      y0=y0+vy0*tenter
c$$$      z0=z0+vz0*tenter
c$$$c
c$$$c     set coordinates and time for entering box
c$$$c
c$$$ 100  continue
c$$$      xpos=x0
c$$$      ypos=y0
c$$$      zpos=z0
c$$$      tt=tenter
c$$$c      write(*,*)'inject:xpos,ypos,zpos,tt',xpos,ypos,zpos,tt
c$$$c
c$$$c     follow particle into plasma
c$$$c
c$$$ 110  continue
c$$$c990131      dfac=-alog(ranf())
c$$$c000114*Not portable*      dfac=-log(drand(iflag))
c$$$      dfac=-log(RANDOM_my(seed0))
c$$$      tstep=dfac*sgxnmi(ie,ib)/vbeam(ie,ib)
c$$$      tt=tt+tstep
c$$$c      write(*,*) 'dfac,ie,ib,sgxnmi(ie,ib),vbeam(ie,ib),tstep',
c$$$c     +             dfac,ie,ib,sgxnmi(ie,ib),vbeam(ie,ib),tstep  
c$$$      if(tt.ge.texit) go to 140
c$$$      xpos=xpos+vx0*tstep
c$$$      ypos=ypos+vy0*tstep
c$$$      zpos=zpos+vz0*tstep
c$$$      rpos=sqrt(xpos**2+ypos**2)
c$$$c      write(*,*)'inject:xpos,ypos,zpos,rpos',xpos,ypos,zpos,rpos
c$$$
c$$$c
c$$$c     determine zone in which particle collides for 'onedee' geometry
c$$$c
c$$$      if(codeid.ne.'onedee') go to 120
c$$$      rzone2 = (rpos-rmajor)**2 + (elongi*(zpos-zax))**2
c$$$      rzone = sqrt(rzone2)
c$$$      izone = rzone*droti + 1.
c$$$      go to 130
c$$$c
c$$$c     determine zone in which particle collides for general geometry;
c$$$c     use bilinear interpolation away from magnetic axis and
c$$$c     biquadratic interpolation near the axis
c$$$c
c$$$ 120  i=(rpos-r(1))*dri+1.
c$$$      j=(zpos-z(1))*dzi+1.
c$$$      if(i.gt.mim1) i=mim1
c$$$      if(j.gt.mjm1) j=mjm1
c$$$c990131      psix  = amin1(psi(i,j), psi(i+1,j), psi(i,j+1), psi(i+1,j+1))
c$$$      psix  = min(psi(i,j), psi(i+1,j), psi(i,j+1), psi(i+1,j+1))
c$$$      ptest = (psix-psiax)*(drutpi/mfm1)**2
c$$$      if(ptest.lt.0.02) go to 124
c$$$      area1=(rpos-r(i))*(zpos-z(j))
c$$$      area2=(r(i+1)-rpos)*(zpos-z(j))
c$$$      area3=(r(i+1)-rpos)*(z(j+1)-zpos)
c$$$      area4=(rpos-r(i))*(z(j+1)-zpos)
c$$$      pzone=(area3*psi(i,j)+area4*psi(i+1,j)+area1*psi(i+1,j+1)
c$$$     1  +area2*psi(i,j+1))*dri*dzi
c$$$      go to 126
c$$$ 124  call pfit(psi(i-1,j-1), r(i-1), z(j-1), rpos, zpos, ki, pzone,
c$$$     *  dum, dum)
c$$$c990131 126  pzone = amax1(pzone,psiax)
c$$$ 126  pzone = max(pzone,psiax)
c$$$      izone = sqrt(pzone-psiax)*drutpi + 1.
c$$$c
c$$$c     if particle has psuedo-collision, continue following particle;
c$$$c     if particle has real collision, return
c$$$c
c$$$ 130  if(izone.gt.mfm1) go to 110
c$$$c990131      if(ranf().gt.sgxn(izone,ie,ib)*sgxnmi(ie,ib))
c$$$c000114*Not portable*      if(drand(iflag).gt.sgxn(izone,ie,ib)*sgxnmi(ie,ib))
c$$$      if(RANDOM_my(seed0).gt.sgxn(4,izone,ie,ib)*sgxnmi(ie,ib))
c$$$     1  go to 110
c$$$      return
c$$$c
c$$$c     set flag to indicate that particle hit wall
c$$$c
c$$$ 140  izone = mfm1+1
c$$$      return
c$$$      end
c
c
      subroutine inter(dxi,iroot,nxm1,x0,ytab,x,y)
      implicit integer (i-n), real*8 (a-h,o-z)
c
c     this subroutine performs a fast linear interpolation (or extrapo-
c     lation) for y vs. x for either of two cases:
c     1.  if iroot.eq.0, then x is uniformly spaced with
c     spacing 1/dxi,
c     2.  if iroot.ne.0, then sqrt(x) is uniformly spaced with
c     spacing 1/dxi.
c
      dimension ytab(*)

      xtab = abs(x-x0)
      if(iroot.ne.0) xtab = sqrt(xtab)
      xx = xtab*dxi + 1.
      i  = xx
      i  = min0(i,nxm1)
      wt = xx - i
      y  = (1.-wt)*ytab(i) + wt*ytab(i+1)
      return
      end
c
c
      subroutine itorb(c1,c2,c3,drtabi,mfm1,psival,ptab,rmajor,r,fcap)
      implicit integer (i-n), real*8 (a-h,o-z)
      dimension ptab(*)
c
      call inter(drtabi,0,mfm1,rmajor,ptab,r,psival)
      fcap = r**2 - c1*r - c2**2*psival**2 - 2.*c2*c3*psival - c3**2
      fcap = fcap/r
      return
      end
c
c
      subroutine logint(x,y)
      implicit integer (i-n), real*8 (a-h,o-z)
      save
ccc   
ccc   interpolates y(x) quadratically and logarithmically
ccc   
      dimension xdat(15),ydat(15)
ccc   
      data xdat/4.,6.,8.,10.,20.,30.,40.,60.,80.,100.,
     1  200.,300.,400.,600.,800./
      data ydat/8.95D-01,8.75D-01,8.70D-01,8.65D-01,8.20D-01,
     1  7.25D-01,6.25D-01,4.40D-01,2.90D-01,1.90D-01,2.40D-02,
     2  5.25D-03,1.20D-03,1.60D-04,5.40D-05/
ccc   
      mdat=15
      mdatm=mdat-1
      do 10 i0=2,mdatm
        if(xdat(i0).ge.x) go to 11
 10   continue
 11   if(i0.gt.mdatm) i0=mdatm
      im=i0-1
      ip=i0+1
c990131      ylogp=alog(ydat(ip))
c990131      ylog0=alog(ydat(i0))
c990131      ylogm=alog(ydat(im))
      ylogp=log(ydat(ip))
      ylog0=log(ydat(i0))
      ylogm=log(ydat(im))
      dm=x-xdat(im)
      d0=x-xdat(i0)
      dp=x-xdat(ip)
      d0m=xdat(i0)-xdat(im)
      dp0=xdat(ip)-xdat(i0)
      dpm=xdat(ip)-xdat(im)
      dm0=-d0m
      d0p=-dp0
      dmp=-dpm
      facm=d0*dp/(dm0*dmp)
      fac0=dm*dp/(d0m*d0p)
      facp=dm*d0/(dpm*dp0)
      ylog=facm*ylogm+fac0*ylog0+facp*ylogp
      y=exp(ylog)
ccc   
      return
      end
c      
c
      subroutine pfit(p,x,y,xv,yv,nx,f,dfdx,dfdy)
      !YuP[2021-01-12] Commented lines related to output dfdx,dfdy.
      ! All calls to this subroutine do not need such output.
      implicit none ! integer (i-n), real*8 (a-h,o-z)
cyup/was      dimension p(nx,*),x(*),y(*)
      real*8 p(4,4),x(4),y(4) !YuP[2018-01-24] Only 4 points are used
      integer nx
      real*8 xv,yv
      real*8 cx(4),cy(4),cxp(4),cyp(4)
      real*8 c2xp(4),c2yp(4)
      real*8 a1,a2,a3,a4, b1,b2,b3,b4
      real*8 f, dfdx, dfdy, d2fdx2, d2fdy2
      integer i,j
c
c-----------------------------------------------------------------------
c
c     bi-quadratic interpolator
c
c     input
c     1.  p     - effectivly a 4x4 matrix of function values
c     but for generality the first dimension of
c     p is nx.
c     2.  x     - associates a grid to the first dimension of p
c     3.  y     - associates a grid to the second dimension of p
c     4.  xv    - location at which bi-quadratic function is evaluated
c     5.  yv    - location at which bi-quadratic function is evaluated
c     6.  nx    - first dimension of p in calling program
c
c     output
c     1.  f     - interpolated value of p at (xv,yv)
c     2.  dfdx  - interpolated value of x-partial of p at (xv,yv)
c     3.  dfdy  - interpolated value of y-partial of p at (xv,yv)
c
c-----------------------------------------------------------------------
c
c
      cx(1:4)=0.d0
      cy(1:4)=0.d0
      cxp(1:4)=0.d0
      cyp(1:4)=0.d0
      c2xp(1:4)=0.d0
      c2yp(1:4)=0.d0
      f=0.d0
      dfdx=0.d0
      dfdy=0.d0
      d2fdx2=0.d0
      d2fdy2=0.d0
      
      a1=(x(1)-x(2))*(x(1)-x(3))*(x(1)-x(4))
      a2=(x(2)-x(1))*(x(2)-x(3))*(x(2)-x(4))
      a3=(x(3)-x(1))*(x(3)-x(2))*(x(3)-x(4))
      a4=(x(4)-x(1))*(x(4)-x(2))*(x(4)-x(3))
      if(a1.eq.0.d0)write(*,*)'pfit: a1=0'
      if(a2.eq.0.d0)write(*,*)'pfit: a2=0'
      if(a3.eq.0.d0)write(*,*)'pfit: a3=0'
      if(a4.eq.0.d0)write(*,*)'pfit: a4=0'
      cx(1)=(xv-x(2))*(xv-x(3))*(xv-x(4))/a1
      cx(2)=(xv-x(1))*(xv-x(3))*(xv-x(4))/a2
      cx(3)=(xv-x(1))*(xv-x(2))*(xv-x(4))/a3
      cx(4)=(xv-x(1))*(xv-x(2))*(xv-x(3))/a4
      !write(*,*)'cx=',cx
      
!      cxp(1)=((xv-x(3))*(xv-x(4))
!     2  +      (xv-x(2))*(xv-x(3))
!     3  +      (xv-x(2))*(xv-x(4)))/a1
!      cxp(2)=((xv-x(3))*(xv-x(4))
!     2  +      (xv-x(1))*(xv-x(3))
!     3  +      (xv-x(1))*(xv-x(4)))/a2
!      cxp(3)=((xv-x(1))*(xv-x(2))
!     2  +      (xv-x(1))*(xv-x(4))
!     3  +      (xv-x(2))*(xv-x(4)))/a3
!      cxp(4)=((xv-x(1))*(xv-x(2))
!     2  +      (xv-x(1))*(xv-x(3))
!     3  +      (xv-x(2))*(xv-x(3)))/a4
!      !write(*,*)'cxp=',cxp
!      c2xp(1)=2.d0*(3.d0*xv-x(2)-x(3)-x(4))/a1
!      c2xp(2)=2.d0*(3.d0*xv-x(1)-x(3)-x(4))/a2
!      c2xp(3)=2.d0*(3.d0*xv-x(1)-x(2)-x(4))/a3
!      c2xp(4)=2.d0*(3.d0*xv-x(1)-x(2)-x(3))/a4
!      !write(*,*)'c2xp=',c2xp

      b1=(y(1)-y(2))*(y(1)-y(3))*(y(1)-y(4))
      b2=(y(2)-y(1))*(y(2)-y(3))*(y(2)-y(4))
      b3=(y(3)-y(1))*(y(3)-y(2))*(y(3)-y(4))
      b4=(y(4)-y(1))*(y(4)-y(2))*(y(4)-y(3))
      if(b1.eq.0.d0)write(*,*)'pfit: b1=0'
      if(b2.eq.0.d0)write(*,*)'pfit: b2=0'
      if(b3.eq.0.d0)write(*,*)'pfit: b3=0'
      if(b4.eq.0.d0)write(*,*)'pfit: b4=0'
      cy(1)=(yv-y(2))*(yv-y(3))*(yv-y(4))/b1
      cy(2)=(yv-y(1))*(yv-y(3))*(yv-y(4))/b2
      cy(3)=(yv-y(1))*(yv-y(2))*(yv-y(4))/b3
      cy(4)=(yv-y(1))*(yv-y(2))*(yv-y(3))/b4
      !write(*,*)'cy=',cy

!      cyp(1)=((yv-y(3))*(yv-y(4))
!     2  +      (yv-y(2))*(yv-y(3))
!     3  +      (yv-y(2))*(yv-y(4)))/b1
!      cyp(2)=((yv-y(3))*(yv-y(4))
!     2  +      (yv-y(1))*(yv-y(3))
!     3  +      (yv-y(1))*(yv-y(4)))/b2
!      cyp(3)=((yv-y(1))*(yv-y(2))
!     2  +      (yv-y(1))*(yv-y(4))
!     3  +      (yv-y(2))*(yv-y(4)))/b3
!      cyp(4)=((yv-y(1))*(yv-y(2))
!     2  +      (yv-y(1))*(yv-y(3))
!     3  +      (yv-y(2))*(yv-y(3)))/b4
!      !write(*,*)'cyp=',cyp
!     
!      c2yp(1)=2.d0*(3.d0*yv-y(2)-y(3)-y(4))/b1
!      c2yp(2)=2.d0*(3.d0*yv-y(1)-y(3)-y(4))/b2
!      c2yp(3)=2.d0*(3.d0*yv-y(1)-y(2)-y(4))/b3
!      c2yp(4)=2.d0*(3.d0*yv-y(1)-y(2)-y(3))/b4
!      !write(*,*)'c2yp=',c2yp

      do 10 i=1,4
        do 11 j=1,4
          f=f+cx(i)*cy(j)*p(i,j)
          !dfdx=dfdx+cxp(i)*cy(j)*p(i,j)
          !dfdy=dfdy+cx(i)*cyp(j)*p(i,j)
          !d2fdx2=d2fdx2+c2xp(i)*cy(j)*p(i,j)
          !d2fdy2=d2fdy2+c2yp(j)*cx(i)*p(i,j)
 11     continue
 10   continue
      !write(*,*)'pfit: exit'
      !pause
      !if (nx.gt.0) return
      !if(abs(d2fdx2).le.1.d-9)write(*,*)'pfit: d2fdx2=0, dfdx=',dfdx
      !if(abs(d2fdy2).le.1.d-9)write(*,*)'pfit: d2fdy2=0, dfdy=',dfdy
      !dfdx=dfdx/d2fdx2
      !dfdy=dfdy/d2fdy2

      return
      end subroutine pfit
c
c
      real*8 function ranorm(iseed)
      implicit integer (i-n), real*8 (a-h,o-z)
      save
c     generate one normal (0,1) pseudo random number using a method
c     based on central limit theorem and power residue method
c     output becomes truly normal as k (below) goes to infinity.
c     general formula for the deviate is
c     y=(sum of x(i),i=1,k) -k/2. )/ sqrt(k/12.)
c     where x(i) are are uniformally distributed on 0,1.
c     method is borrowed thru ibm. they use k=12.
c
c     drand(iflag) is [0.,1.] random number; iflag is real*4.
c     iflag=0 gives next number in sequence.  See Absoft f77.
c     For Cray f90: Use ranf
c     Portable: (from GA portlib.f, 000114, bh) Use RANDOM_my(seed0)
      parameter (k=12,rtkd12=1.0000000)

c      integer iflag
c      iflag=0
      data       seed0 /0.0d0/  !I.E. Continue with intialized random_my

c     rtkd12=sqrt(k/12.)
c
      a=0.
      do 10 i=1,k
c     y=ranf(iseed)
c990131        y=ranf()
c000114*Not portable*         y=drand(iflag)
      y=RANDOM_my(seed0)
 10   a=a+y
      ranorm=(a-0.5*k)/rtkd12
      return
      end function ranorm
c
c
      subroutine rotate(naptr, iatype, aheigh, awidth, alen, bhofset,
     *  bvofset, cangv, cangh, ib, isourc,
     *  costp, sintp, costpp, sintpp, blenp,
     *  nsourc, sangv, sangh, rpivot, zpivot,
     *  mlost, x0, y0, z0, vx0, vy0, vz0)
      implicit integer (i-n), real*8 (a-h,o-z)
ccc   
c     this subroutine advances a particle from source to the pivot point,
c     and transforms coordinates.
c
c     translation(s):  Particle to each aperature aligned along the souce
c     axis.  Return with mlost=1 if particle hits aperature.
c     rotations:       about y-axis so z-axis is aligned vertically;
c     about new z-axis so x-axis parallel to beamline axis.
c     translation:     coordinates to intersection of beamline axis with
c     source exit plane.
c     translation:     particles to each of beamline axis centered aperatures,
c     checking for mlost=1 condition.
c     translation:     particle and then coordinate axis to pivot point.
c     rotation:        x-axis through pivot point and torus center.
c     translation:     origin to torus center.
c
c     ONETWO DIVERGENCE
      parameter(nap=10)
      dimension iatype(nap,*), aheigh(nap,*), awidth(nap,*),
     *  alen(nap,*), bhofset(*), bvofset(*), blenp(*), cangv(*),
     *  cangh(*), sangv(*), sangh(*), rpivot(*), zpivot(*),
     *  costp(*), sintp(*), costpp(*),  sintpp(*)
ccc
      zero=0.d0

cBH110314:  Define iap for nsourc=1 case
      if(nsourc.eq.1)  then
         iap=0
         go to 19
      endif

c     Move particle to each of source-axis centered aperatures, and
c     test for particle passage.
      alen1=0.0
      alen2=0.0
c
      do 10  i=1,naptr
c     iatype.le.4 are source centered aperatures.
        if(iatype(i,ib).gt.4)  go to 11
        alen1=alen(i,ib)-alen2
        alen2=alen(i,ib)
        tpvt=-alen1/vx0
        x0=x0+vx0*tpvt
        y0=y0+vy0*tpvt
        z0=z0+vz0*tpvt
c
        mlost=0
        go to (12,13,14,15),  iatype(i,ib)
 12     if((y0**2+z0**2).le.(0.5*awidth(i,ib))**2) go to 10
        go to 16
 13     if(abs(y0).le.0.5*awidth(i,ib).and.
     1    abs(z0).le.0.5*aheigh(i,ib))  go to 10
        go to 16
 14     if(abs(z0).le.0.5*aheigh(i,ib))  go to 10
        go to 16
 15     if(abs(y0).le.0.5*awidth(i,ib))  go to 10
 16     mlost=1
        return
 10   iap=i
 11   continue
c
c     Source center is taken to lie at vertical distance
c     bvofset and horiz. distance bhofset from beam line axis.
c     Source centerline intesects beam line axis at distance
c     bleni from source.  Coords. are changed from source
c     coordinates to those with x-axis along beamline axis
c     directed in +R direction, z in the vertical direction, and
c     origin in source exit plane.
c
c     Rotate about y-axis of source coordinate system so x-axis
c     is vertical and in exit plane defined by beam axis
c     and source centers.
c      write(*,*) 'isourc = ',isourc
c      write(*,*) 'costp,sintp = ',costp(ib),sintp(ib)
c      write(*,*) 'bhofset,bvofset = ',bhofset(ib),bvofset(ib)
c      write(*,*) 'cangh,cangv = ', cangh(ib),cangv(ib)
c      write(*,*) 'sangh,sangv = ', sangh(ib),sangv(ib)
      temp=x0*costp(ib)-isourc*z0*sintp(ib)
      z0=isourc*x0*sintp(ib)+z0*costp(ib)
      x0=temp
      temp=vx0*costp(ib)-isourc*vz0*sintp(ib)
      vz0=isourc*vx0*sintp(ib)+vz0*costp(ib)
      vx0=temp
c
c     Rotate about z-axis of source system so y-axis lies
c     in source exit plane.
      temp=x0*costpp(ib)-isourc*y0*sintpp(ib)
      y0=isourc*x0*sintpp(ib)+y0*costpp(ib)
      x0=temp
      temp=vx0*costpp(ib)-isourc*vy0*sintpp(ib)
      vy0=isourc*vx0*sintpp(ib)+vy0*costpp(ib)
      vx0=temp
c
c     Translate coordinate axes to beamline axis.
      x0=x0
      y0=y0+isourc*bhofset(ib)
      z0=z0+isourc*bvofset(ib)
c
c
c     Translate particle to beamline centered aperatures and set
c     mlost=1 if particle lost.
 19   continue
      if(iap.eq.naptr)  go to 29
      alen1=0.0
      alen2=abs(x0)
      do 20  i=iap+1,naptr
        alen1=alen(i,ib)-alen2
        if(alen1.lt.0.)  stop 'zfreya: rotate'
        alen2=alen(i,ib)
        tpvt=-alen1/vx0
        x0=x0+vx0*tpvt
        y0=y0+vy0*tpvt
        z0=z0+vz0*tpvt
        mlost=0
        go to (22,23,24,25,26),  iatype(i,ib)-4
 22     if((y0**2+z0**2).le.(0.5*awidth(i,ib))**2) go to 20
        go to 27
 23     if(abs(y0).le.0.5*awidth(i,ib).and.
     1    abs(z0).le.0.5*aheigh(i,ib))  go to 20
        go to 27
 24     if(abs(z0).le.0.5*aheigh(i,ib))  go to 20
        go to 27
 25     if(abs(y0).le.0.5*awidth(i,ib))  go to 20
        go to 27
c     DIII-D  special case:
 26     if(abs(z0).gt.24.75)  go to 27
        if(abs(y0).le.13.45)  go to 20
        if(abs(y0).gt.21.7)  go to 27
        if(abs(z0).gt.24.75*((abs(y0)-13.45)/(-8.25)+1))  go to 27
        go to 20
 27     mlost=1
        return
 20   continue
 29   continue
c
c     translate particle and then coordinate axes to pivot point
c
      tpvt=-(blenp(ib)+x0)/vx0
      x0=0.0
      y0=y0+vy0*tpvt
      z0=z0+vz0*tpvt
ccc   
      if(sangv(ib).eq.zero) go to 30
      zcos=cangv(ib)
      zsin=sangv(ib)
      temp=x0*zcos+z0*zsin
      z0=-x0*zsin+z0*zcos
      x0=temp
      temp=vx0*zcos+vz0*zsin
      vz0=-vx0*zsin+vz0*zcos
      vx0=temp
 30   continue
ccc   
      if(sangh(ib).eq.0.) go to 40
      zcos=cangh(ib)
      zsin=sangh(ib)
      temp=x0*zcos+y0*zsin
      y0=-x0*zsin+y0*zcos
      x0=temp
      temp=vx0*zcos+vy0*zsin
      vy0=-vx0*zsin+vy0*zcos
      vx0=temp
 40   continue
ccc   
      x0 = x0 + rpivot(ib)
      z0 = z0 + zpivot(ib)
ccc   
      return
      end
c
c
      subroutine scalit(xa,xb,xmin,xmax,imin,imax,ifail,maxit,toler
     1  ,pertf,trans,iprint
     2  ,c1,c2,c3,drtabi,mfm1,psival,ptab,rmajor)
      implicit integer (i-n), real*8 (a-h,o-z)
      save
c
c
c*****************************************************************
c
c**   subroutine for scalar iteration.
c     scalit is a non-subscripted simplification of vectit, a more
c     general code for iteration with vectors.
c
c**   method - an extension of the secant method.  the procedure
c     resembles newton's method.  after each iteration a linear
c     extrapolation to the root is made.  the slope used for
c     extrapolation is computed by two methods.  the first
c     method is to perturb x a small amount, giving a good
c     approximation to the tangent.  this is accurate, but it
c     does not lead to productive iterations.  the second
c     method is to do one more ordinary iteration and calculate
c     a secant.  this is more productive and sufficiently
c     accurate provided one is already quite close to the
c     solution.  a transition from method 1 to method 2 is made
c     when the test quantity (dx/x) is less than a prescribed
c     value = 'trans'.  the method is quadratically convergent
c     and works even when the uncorrected iteration is
c     divergent.  as with newton's method it is not guaranteed
c     to work unless the first guess is 'sufficiently close' to
c     the desired root.  a false guess correction is provided
c     to force the root (if one exists) to lie within a given
c     interval.
c
c**   summary of arguments
c
c     name      definition
c
c     xa      - first guess - destroyed during calculation.
c     xb      - final guess (converged value if ifail > 0).
c     xmin    - allowable lower limit to x if imin.ne.0
c     xmax    - allowable upper limit to x if imax.ne.0
c     imin    - if = 0, ignore xmin criterion.
c     imax    - if = 0, ignore xmax criterion.
c     ifail   - results indicator -
c     > 0  - converged within ifail cycles,
c     = 0  - abnormal exit,
c     = -1 - failed to converge in maxit cycles.
c     maxit   - upper limit to number of iteration cycles.
c     note - 2 local iterations per cycle.
c     maxit = 10 should be sufficient.
c     toler   - convergence criterion for ratio of  abs(dx/x).
c     pertf   - perturbation factor.  deltax = pertf*abs(x).
c     see above.  typically  0.1
c     trans   - transition value of (dx/x) for solution method.
c     typically .01
c     iprint  - if ne.0, debug print of all x iterations
c     is provided in the printout.
c**   subroutines required by scalit
c
c     fortran name        description
c
c     chek      -  checks to see if a given x is between xmax and xmin.
c
c     itorb     -  a user-supplied external subroutine that defines
c     the basic uncorrected iteration. given x, calculates
c
c**   use of the program scalit
c
c     user supplies calling program.  calling program initializes xa.
c     calling program then calls scalit.  entire iteration up to point
c     of convergence is done in scalit.  scalit returns converged value
c     of x in xb.
c     basic uncorrected iteration must also be defined by user in an
c     external subroutine named 'itorb(x,dx)'.  itorb has arguments
c     x  - the input value of a guess x (must be saved)
c     dx - the output value of a change in x
c
c     p. d. smith   5/10/74
c
c***********************************************************************
c
      dimension ptab(*)
      data icall/0/
      icall = icall + 1
      iter = 0
      test = 1.0e6
      if(iprint.ne.0) write(6,800) icall
      if(iprint.ne.0) write(6,801) iter,xa
 800  format(/' debug print for call',i4,' to scalit'/
     1  ,' x value at end of each iteration printed below',/)
 801  format(' cycle',i3,3x,e15.8)
c
c*    ** now begin iteration/extrapolation cycles.
c
      ifail = 0
 200  continue
c
c*    ** start of an iteration cycle
      iter = iter + 1
c
c*    ** check to see if maximum iteration criterion is exceeded
      if(iter.le.maxit) go to 210
      ifail = -1
      return
 210  continue
c
c*    ** o k to do another cycle.
c
      if(test.lt.trans) go to 150
c
c*    ** use perturbation method to estimate slope.
c*    ** whenever the iteration is still not close to the solution.
c
c*    ** first iteration.
      call itorb(c1,c2,c3,drtabi,mfm1,psival,ptab,rmajor,xa,dxa)
      xb = xa + dxa
      xbmag = abs(xb)
      deltax = pertf*xbmag
c
c*    ** perturb xa
      xa = xa + deltax
c
c*    ** iterate using perturbed xa.
      call itorb(c1,c2,c3,drtabi,mfm1,psival,ptab,rmajor,xa,dxb)
c
c*    ** change xa back to initial value.
      xa = xa - deltax
c
c*    ** calculate slope.
      slope = (dxb - dxa)/deltax
c
c*    ** negative inverse of slope is correction factor.
      fc = -1./slope
 150  continue
c
c*    ** now begin extrapolation/iteration cycle, assuming that the
c*    ** difference method will work.  if it doesn't work, the solution
c*    ** will be cycled back to the perturbation method.
c
c
c*    ** first extrapolate previous xa and dxa to get a value for xb.
      dxb = fc*dxa
      xb = xa + dxb
      if(iprint.ne.0) write(6,801) iter,xb
c
c*    ** check limits of xb
      call chek(xb,xmin,xmax,imin,imax,ick)
      if(ick.eq.0) go to 220
c
c*    ** overshot boundary. increase effectiveness of damping.
      fc = .5*fc
c
c*    ** start iteration over again.
      go to 200
 220  continue
c
c*    ** extrapolation was successful.  continue
c
c*    ** check convergence and return if test is passed.
      xbmag = abs(xb)
      dxmag = abs(dxb)
      if(dxmag.le.0.)    go to 240
      if(xbmag.le.0.) go to 250
      test = dxmag/xbmag
      if(test.lt.trans) go to 230
c
c*    ** solution is not sufficiently close.  must use perturbation.
c*    ** update extrapolation prior to next perturbation.
      xa = xb
 225  continue
      go to 200
c
 230  continue
      if(test.gt.toler)  go to 250
 240  continue
c
c*    ** converged
      ifail = iter
      return
 250  continue
c
c*    ** no convergence - continue with calculations.
c
c*    ** perform an iteration with xb to get dxb.
      call itorb(c1,c2,c3,drtabi,mfm1,psival,ptab,rmajor,xb,dxb)
c
c*    ** calculate new secant slope
      slope = (dxb - dxa)/(xb - xa)
c
c*    ** update xa and dxa prior to next iteration/extrapolation.
      xa = xb
      dxa = dxb
c
c*    ** calculate another correction factor.
      fc = -1./slope
c
c*    ** go back and do another iteration cycle
      go to 200
      end
c
c
      subroutine setrz(ndim,rmin,rmax,zmin,zmax,dr,dz,nr,nz)
      implicit integer (i-n), real*8 (a-h,o-z)
c-----------------------------------------------------------------------
c     this subroutine sets up (r,z) grid parameters for freya when the
c     optional two-dimensional deposition calculation is used.  default
c     parameters correspond to original eqdisk grid
c-----------------------------------------------------------------------
      dimension ndim(2)
      nr=ndim(1)
      nz=ndim(2)
      dr=(rmax-rmin)/(nr-1)
      dz=(zmax-zmin)/(nz-1)
      return
      end
c
c
cBH130915:  Kinsey replaces sorspt with sorspt1
c
c$$$      subroutine sorspt(bshape, bheigh, bwidth, bhfoc, bvfoc,
c$$$     *  bhdiv, bvdiv, ib, ie, isourc, ke,
c$$$     *  nsourc, sfrac1, vbeam,
c$$$     *  x0, y0, z0, vx0, vy0, vz0)
c$$$      implicit integer (i-n), real*8 (a-h,o-z)
c$$$      save
c$$$ccc   
c$$$ccc   generates a particle at the injector surface with
c$$$ccc   coordinates and velocities x0,y0,z0,vx0,vy0,vz0
c$$$ccc   These coordinates are attached to the source center, with the
c$$$ccc   x-direction perp to the source along the source centerline.
c$$$ccc   
c$$$      character*8 bshape
c$$$      dimension bshape(*), bheigh(*), bwidth(*), bhfoc(*), bvfoc(*),
c$$$     *  bhdiv(*), bvdiv(*), sfrac1(*), vbeam(ke,*)
c$$$      integer iflag
c$$$c     drand(iflag) is real*8 [0.,1.] random number.
c$$$c     iflag=0 gives next number in the sequence.  See Absoft f77.
c$$$c     For Cray F90: use ranf.
c$$$
c$$$      data pio180/0.017453293/
c$$$      data rt2/1.414213562/
c$$$      data       seed0 /0.0d0/
c$$$ccc
c$$$
c$$$  
c$$$      x0=0.
c$$$      isourc=1
c$$$      if(nsourc.eq.1)  go to 10
c$$$c     two sources
c$$$c     sfrac1 is fraction of source current coming from source 1 (upper
c$$$c     or rightmost source, assuming positive offsets).
c$$$c990131      if(ranf().gt.sfrac1(ib))  isourc=-1
c$$$
c$$$c000114*Not portable*      if(RANDOM_my(seed0).gt.sfrac1(ib))  isourc=-1
c$$$      rv=RANDOM_my(seed0)
c$$$      if(rv.gt.sfrac1(ib))  isourc=-1
c$$$ 10   if(bshape(ib).ne."circ") go to 20
c$$$ccc   
c$$$c990131 12   y0=ranf()-0.5
c$$$c990131      z0=ranf()-0.5
c$$$
c$$$c000114*Not portable* 12   y0=drand(iflag)-0.5
c$$$c000114*Not portable*      z0=drand(iflag)-0.5
c$$$ 12   rv=RANDOM_my(seed0)
c$$$      y0=rv-0.5
c$$$      rv=RANDOM_my(seed0)
c$$$      z0=rv-0.5
c$$$
c$$$
c$$$      zsqu=y0**2+z0**2
c$$$      if(zsqu.gt.0.25) go to 12
c$$$      y0=y0*bwidth(ib)
c$$$      z0=z0*bwidth(ib)
c$$$c      write(*,*)'sorspt: rv,ib,bwidth(ib)',rv,ib,bwidth(ib)
c$$$      go to 30
c$$$ccc   
c$$$ 20   continue
c$$$c990131      y0=bwidth(ib)*(ranf()-0.5)
c$$$c990131      z0=bheigh(ib)*(ranf()-0.5)
c$$$c000114*Not portable*      y0=bwidth(ib)*(drand(iflag)-0.5)
c$$$c000114*Not portable*      z0=bheigh(ib)*(drand(iflag)-0.5)
c$$$      rv=RANDOM_my(seed0)
c$$$      y0=bwidth(ib)*(rv-0.5)
c$$$      rv=RANDOM_my(seed0)
c$$$      z0=bheigh(ib)*(rv-0.5)
c$$$
c$$$ccc   
c$$$ccc   
c$$$ccc   
c$$$ccc   
c$$$ 30   continue
c$$$c
c$$$c     Special coding for DIII-D Long Pulse Sources.
c$$$      if(bshape(ib).ne."rect-lps")  go to 32
c$$$      if(abs(z0).gt.12.)  go to 31
c$$$c
c$$$c     particle on central 2 modules
c$$$      vdx=-1.
c$$$      vdy=0.0
c$$$      vdz=0.0
c$$$      go to 33
c$$$c
c$$$c     particle on upper or lower modules
c$$$ 31   vdx=-1.
c$$$      vdy=0.0
c$$$      vdz=-z0/bvfoc(ib)
c$$$      go to 33
c$$$c
c$$$ 32   vdx=-1.
c$$$      vdy=-y0/bhfoc(ib)
c$$$      vdz=-z0/bvfoc(ib)
c$$$ 33   vsqrt=1./sqrt(vdx**2+vdy**2+vdz**2)
c$$$      vx0=vbeam(ie,ib)*vdx*vsqrt
c$$$      vy0=vbeam(ie,ib)*vdy*vsqrt
c$$$      vz0=vbeam(ie,ib)*vdz*vsqrt
c$$$ccc   
c$$$      thz=ranorm(1)*bvdiv(ib)/rt2
c$$$      thy=ranorm(1)*bhdiv(ib)/rt2
c$$$      vz0=vz0+thz*pio180*vx0
c$$$      vy0=vy0+thy*pio180*vx0
c$$$c      write(*,*)'sorspt: ie,ib,bvfoc(ib),y0,z0,vbeam(ie,ib)',
c$$$c     1                   ie,ib,bvfoc(ib),y0,z0,vbeam(ie,ib)
c$$$      return
c$$$      end
c
c
      subroutine sorspt1(nbshape,bheigh,bwidth,bhfoc,bvfoc,
     .                  bhdiv,bvdiv,ib,ie,isourc,nsourc,sfrac1,vbeam,
     .                  x0,y0,z0,vx0,vy0,vz0)

c... generates a particle at the injector surface with
c    coordinates and velocities x0,y0,z0,vx0,vy0,vz0
c    These coordinates are attached to the source center, with the
c    x-direction perp to the source along the source centerline.
c
      implicit  integer (i-n), real*8 (a-h, o-z)
c      include 'params.inc'
      include 'param.h'
c
cBH131015      external RANDOM_my  ! random number generator
      integer nsourc
      real*8  bheigh(kb), bwidth(kb), bhfoc(kb), bvfoc(kb),
     .        bhdiv(kb), bvdiv(kb), sfrac1(kb), vbeam(ke,kb)
      character*8 nbshape(kb)
c
      data pio180 /0.017453293D0/
      data rt2 /1.414213562D0/
      data seed0 /0.d0/
c
      x0 = 0.D0
      isourc=1 !YuP/note: This line changes isourc from 0 to 1 at 1st call
      if (nsourc.eq.1) goto 10
c
c     two sources (DIII-D case)
c     sfrac1 is fraction of source current coming from source 1 (upper
c     or rightmost source, assuming positive offsets).

c        if (RANF().gt.sfrac1(ib)) isourc = -1
      if (RANDOM_my(seed0).gt.sfrac1(ib)) isourc=-1 !Only if nsourc>1
   10 if (nbshape(ib).ne.'circ') go to 20
c
c   12 y0 = RANF() - 0.5D0
   12 y0 = RANDOM_my(seed0) - 0.5D0
c        z0 = RANF() - 0.5D0
      z0 = RANDOM_my(seed0) - 0.5D0
      zsqu = y0 ** 2 + z0 ** 2
      if (zsqu.gt.0.25) go to 12
      y0 = y0 * bwidth(ib)
      z0 = z0 * bwidth(ib)
      go to 30
c
  20  continue
      y0 = bwidth(ib) * (RANDOM_my(seed0)-0.5D0)
      z0 = bheigh(ib) * (RANDOM_my(seed0)-0.5D0)
c
c  Special coding for DIII-D Long Pulse Sources
c
   30 if (nbshape(ib) .ne. 'rect-lps')  go to 32
      if (   ABS (z0) .gt.  12.0     )  go to 31
c
c  particle on central 2 modules
c
      vdx = -1.0
      vdy =  0.0
      vdz =  0.0
      go to 33
c
c  particle on upper or lower modules
c
   31 vdx = -1.D0
      vdy = 0.D0
      vdz = -z0 / bvfoc(ib)
      go to 33
c
   32 vdx = -1.0
      vdy = -y0 / bhfoc(ib)
      vdz = -z0 / bvfoc(ib)
c
  33  vsqrt = 1.D0 / dsqrt(vdx**2+vdy**2+vdz**2)
      vx0 = vbeam(ie,ib) * vdx * vsqrt
      vy0 = vbeam(ie,ib) * vdy * vsqrt
      vz0 = vbeam(ie,ib) * vdz * vsqrt
c
      thz = ranorm(1) * bvdiv(ib) / rt2
      thy = ranorm(1) * bhdiv(ib) / rt2
      vz0 = vz0 + thz * pio180 * vx0
      vy0 = vy0 + thy * pio180 * vx0
c
      return
      end subroutine sorspt1
c
c
      subroutine timtor(rin, rmax, x0, y0, z0, vx0, vy0, vz0,
     *  zmin, zmax, tenter, texit)
      implicit none !integer (i-n), real*8 (a-h,o-z)
c
c     This subroutine calculates the times for a particle to enter and
c     exit a toroidal box surrounding the plasma starting from the
c     point (x0,y0,z0) and moving with velocity (vx0,vy0,vz0).
c
      real*8 rin,rmax,zmin,zmax, x0, y0, z0, vx0, vy0, vz0 !IN
      real*8 tenter, texit !OUT
      real*8 edge(4),timsol(6) !local
      real*8 zero,aa,bb,cc,arg,sqr,xx,yy,zz,rr,tt !local
      integer isol,i,iin !local
      
c
      zero=0.d0

c     specify edges of toroidal box surrounding plasma
c

c      write(*,*) 'x0,y0,z0,vx0,vy0,vz0,tenter,texit',
c     +     x0,y0,z0,vx0,vy0,vz0,tenter,texit

      edge(1)=rin
      edge(2)=rmax
      edge(3)=zmin
      edge(4)=zmax
c
c     find times for particle to intersect inside and outside of box
c
      isol=0
      aa=vx0**2+vy0**2
      if(aa.eq.zero) go to 50
      bb=2.*(vx0*x0+vy0*y0)
      do 40 i=1,2
        cc=x0**2+y0**2-edge(i)**2
        arg=bb**2-4.*aa*cc
        if(arg) 40,30,10
 10     sqr=sqrt(arg)
        tt=(-bb-sqr)/(2.*aa)
        zz=z0+vz0*tt
        if(zz.lt.zmin) go to 20
        if(zz.gt.zmax) go to 20
        isol=isol+1
        timsol(isol)=tt
 20     tt=(-bb+sqr)/(2.*aa)
        zz=z0+vz0*tt
        if(zz.lt.zmin) go to 40
        if(zz.gt.zmax) go to 40
        isol=isol+1
        timsol(isol)=tt
        go to 40
 30     tt=-bb/(2.*aa)
        zz=z0+vz0*tt
        if(zz.lt.zmin) go to 40
        if(zz.gt.zmax) go to 40
        isol=isol+1
        timsol(isol)=tt
 40   continue
c
c     find times for particle to intersect top and bottom of box
c
 50   if(vz0.eq.zero) go to 70
      do 60 i=3,4
        tt=(edge(i)-z0)/vz0
        xx=x0+vx0*tt
        yy=y0+vy0*tt
        rr=sqrt(xx**2+yy**2)
        if(rr.lt.rin) go to 60
        if(rr.gt.rmax) go to 60
        isol=isol+1
        timsol(isol)=tt
 60   continue
 70   continue
c
c     return if particle misses box
c
      tenter = -1.d10 !YuP[2022-12] was -1.e10
      if(isol.eq.0) return
      
      if(isol.gt.6)then
        WRITE(*,*)'subr.timtor: isol>6  BUG?'
        STOP
      endif
c
c     calculate times to enter and exit box
c
      tenter=timsol(1)
      iin=1
      do 80 i=2,isol
        if(timsol(i).ge.tenter) go to 80
        iin=i
        tenter=timsol(i)
 80   continue
      texit=1.d10 !YuP[2022-12] was 1.e10
      do 90 i=1,isol
        if(i.eq.iin) go to 90
        if(timsol(i).lt.texit) texit=timsol(i)
 90   continue
c      write(*,*) 'x0,y0,z0,vx0,vy0,vz0,tenter,texit',
c     +     x0,y0,z0,vx0,vy0,vz0,tenter,texit

      return
      end subroutine timtor

      real*8 function RANDOM_my(seed)
c
c --- basic uniform (0,1) pseudo-random number generator (portable) ----
c     From GA portlib.f (Jan. 14, 2000, bh).
c
c     BH131015 comment:
c     If called with seed.ne.0.d0, it will start a random number
c     sequence with the given seed.  Subsequent calls with seed=0.0d0
c     will get the ensuing RNs in a sequence.
c
      implicit none
c
      save         saved_seed
      real*8 seed, saved_seed,
     .       big,                  big_minus_1
      data   big /2147483648.0d0/, big_minus_1 /2147483647.0d0/
c
      if (seed .ne. 0.0d0)  saved_seed = seed
      saved_seed = MOD (16807.0d0*saved_seed, big_minus_1)
      RANDOM_my  = saved_seed / big
      return
c
      end

c.......................................................................
cBH130915:  Rest of this file down through spline_12 subroutine are
cBH130915:  additions per Kinsey upgrade of freya stopping.
c.......................................................................

      subroutine inject_old (atw,codeid,drutpi,droti,dri,dzi,elongi,
     .    ib,ie,mfm1,mim1,mjm1,newpar,psiax,psi,r,rmajor,rin,rmax,sgxn,
     .    sgxnmi,x0,y0,z0,vx0,vy0,vz0,vbeam,z,zax,zmin,zmax,izone,pzone,
     .    rzone,rpos,xpos,ypos,zpos) !for iexcit.le.0 only
      !YuP: subr.inject_old might have bugs in sgxn() array usage.

c     This subroutine follows the particle from the pivot point
c     into, through, or around the plasma. It is the older version
c     of sub. inject to be used when crsecs (iexcit=0) is used.
c
      implicit  integer (i-n), real*8 (a-h, o-z)
c      include 'params.inc'
      include 'param.h'
c      save
c
cBH131015      external  RANDOM_my             ! random number generator
      real*8 psi(ki,kj), sgxn(kcmp1,kz,kbe,ksge), sgxnmi(ke,kb), 
     .     r(ki), z(kj), vbeam(ke,kb)
      real*8 atw(kion), rin, rmax, zax, zmin, zmax
      character*8 codeid
      data  seed0  /0.0d0/
c
      if (newpar.ne.0.or.isol.ne.0) then
        if (newpar.ne.0) then
c
c... Calculate times for particle to enter and exit toroidal box
c    surrounding plasma:
c
c      write(*,*)
c      write(*,*) 'inside subroutine inject...',newpar
c      write(*,*) 'atw = ',atw
c      write(*,*) 'codeid = ',codeid
c      write(*,*) 'debin = ',debin
c      write(*,*) 'drutpi = ',drutpi
c      write(*,*) 'droti = ',droti
c      write(*,*) 'dri = ',dri
c      write(*,*) 'dzi = ',dzi
c      write(*,*) 'elongi = ',elongi
c      write(*,*) 'rin,rmax = ',rin,rmax
c      write(*,*) 'rmajor = ',rmajor
c      write(*,*) 'psiax = ',psiax
c      write(*,*) 'x0 = ',x0
c      write(*,*) 'y0 = ',y0
c      write(*,*) 'z0 = ',z0
c      write(*,*) 'ib,ie,kbe = ',ib,ie,kbe
c      write(*,*) 'ke,kz,ki = ',ke,kz,ki
c      write(*,*) 'mfm1,mim1,mjm1 = ',mfm1,mim1,mjm1
c      write(*,*) 'nebin = ',nebin
c      write(*,*) 'newpar = ',newpar
c
          call timtor(rin,rmax,x0,y0,z0,vx0,vy0,vz0,zmin,zmax,tenter,
     .        texit)
c      write(*,*)
c      write(*,*) 'after timtor ...'
c      write(*,*) 'rin = ',rin
c      write(*,*) 'rmax = ',rmax
c      write(*,*) 'x0 = ',x0
c      write(*,*) 'y0 = ',y0
c      write(*,*) 'z0 = ',z0
c      write(*,*) 'vx0 = ',vx0
c      write(*,*) 'vy0 = ',vy0
c      write(*,*) 'vz0 = ',vz0
c      write(*,*) 'zmin = ',zmin
c      write(*,*) 'zmax = ',zmax
c      write(*,*) 'tenter = ',tenter
          if (tenter.le.-1.d10) go to 20 
           !YuP[2022-12] was -1.e10
c
c... advance particle to edge of box
c
          x0 = x0 + vx0 * tenter
          y0 = y0 + vy0 * tenter
          z0 = z0 + vz0 * tenter
c
        endif ! newpar.ne.0
c
c... set coordinates and time for entering box
c
        xpos = x0
        ypos = y0
        zpos = z0
        tt = tenter
c
c... follow particle into plasma
c
   10   continue
c        dfac = -dlog(ranf())
        dfac = -LOG(RANDOM_my (seed0))
        tstep = dfac * sgxnmi(ie,ib) / vbeam(ie,ib)
        tt = tt + tstep
c        write(*,*) 'dfac = ',dfac
c        write(*,*) 'vbeam = ',vbeam(ie,ib)
c        write(*,*) 'sgxnmi = ',sgxnmi(ie,ib)
c        write(*,*) 'tstep = ',tstep
c        write(*,*) 'tt,texit = ',tt,texit
        if (tt.lt.texit) then
          xpos = xpos + vx0 * tstep
          ypos = ypos + vy0 * tstep
          zpos = zpos + vz0 * tstep
          rpos = dsqrt(xpos**2+ypos**2)
c
c... determine zone in which particle collides for 'onedee' geometry
c
          if (codeid.eq.'onedee') then
            rzone2 = (rpos-rmajor) ** 2 + (elongi*(zpos-zax)) ** 2
            rzone = SQRT (rzone2)
            izone= INT(rzone * droti + 1.d0)  !YuP[2022-12] INT()
          else
c
c... Determine zone in which particle collides for general geometry;
c    use bilinear interpolation away from magnetic axis and
c    biquadratic interpolation near the axis
c
            i = (rpos-r(1)) * dri + 1.
            j = (zpos-z(1)) * dzi + 1.
            if (i.gt.mim1) i = mim1
            if (j.gt.mjm1) j = mjm1
            psix = dmin1(psi(i,j),psi(i+1,j),psi(i,j+1),psi(i+1,j+1))
            ptest = (psix-psiax) * (drutpi/mfm1)
            if (ptest.ge.0.02) then
              area1 = (rpos-r(i)) * (zpos-z(j))
              area2 = (r(i+1)-rpos) * (zpos-z(j))
              area3 = (r(i+1)-rpos) * (z(j+1)-zpos)
              area4 = (rpos-r(i)) * (z(j+1)-zpos)
              pzone = (area3*psi(i,j)+area4*psi(i+1,j)+area1*
     .            psi(i+1,j+1)+area2*psi(i,j+1)) * dri * dzi
            else
              call pfit(psi(i-1,j-1),r(i-1),z(j-1),rpos,zpos,ki,pzone,
     .            dum,dum)
            endif
            pzone= MAX(pzone,psiax)
            izone= izone_psi(pzone,psiax,drutpi,mfm1) !SF[2026-12-27]
c            write(*,*) 'izone-inject = ',izone
          endif ! codeid
c
c... If particle has psuedo-collision, continue following particle;
c    If particle has real collision, return
c
          if (izone.gt.mfm1) go to 10
!YuP/was          if (RANDOM_my(seed0) .gt. 
!YuP/was     .       sgxn(4,izone,ie,ib)*sgxnmi(ie,ib))  go to 10
          !YuP[2022-12-15] BUG in inject_old?
          !See above: real*8 sgxn(kcmp1,kz,kbe,ksge)
          index=ke*(ib-1)+ie !YuP[2023-01-24] combined energy&beam_index
          !YuP[2023-01-24] Changed to:
          if (RANDOM_my(seed0) .gt. 
     .       sgxn(4,izone,index,1)*sgxnmi(ie,ib))  go to 10
          return
c
        endif ! tt.lt.texit
c
      endif  ! newpar.ne.0.or.isol.ne.0
c
c... set flag to indicate that particle hit wall
c
   20 izone= mfm1 + 1
c
      return
      end subroutine inject_old


      subroutine inject1 (atw,codeid,debin,drutpi,droti,dri,ds1,dzi,
     .                   elongi,ib,ie,kb,kbe,ksge,ke,kz,ki,mfm1,mim1,
     .                   mjm1,nebin,newpar,nout,psiax,psi,r,rmajor,rin,
     .                   rmax,sgxn,sgxnloc,sgxnmi,x0,y0,z0,vx0,vy0,vz0,
     .                   vbeam,z,zangrot,zax,zmin,zmax,izone,
     .                   pzone,rzone,rpos,xpos,ypos,zpos,tenter,
     .                   smax,texit)
c
      implicit none ! integer (i-n), real*8 (a-h, o-z)
c
c ----------------------------------------------------------------------
c  This subroutine follows the particle from the pivot point into,
c  through, or around the plasma.  note:  bilinear interpolation is
c  used to obtain psi as a function of track length along a
c  collisionless neutral trajectory (rotating discharges only).
c  bicubic spline interpolation was tested, but found to provide no
c  appreciable increase in accuracy.
c ----------------------------------------------------------------------
c
cBH131015      external  RANDOM_my             ! random number generator
      integer ib,ie,kb,kbe,ksge,ke,kz,ki,mfm1,mim1,mjm1,newpar !IN
      integer nebin !IN  nebin==ne_tk in cqlinput
      integer nout !IN
      integer izone !OUT
      integer izone_psi !external func
      real*8 x0,y0,z0,vx0,vy0,vz0 !IN/OUT
      real*8 dzi,dri,psiax,droti !IN
      real*8 debin !IN debin==de_tk in cqlinput
      real*8 ds1 !IN  ds1==ds_tk in cqlinput
      real*8 pzone,rzone,rpos,xpos,ypos,zpos !IN/OUT
      real*8 atw,zax,zmin,zmax,elongi,rmajor,rin,rmax !IN
      real*8 drutpi !IN
      real*8 smax !OUT
      real*8 texit,tenter !to be found in subr.timtor
      real*8 x1,y1,z1,delt,dt1,area1,area2,area3,area4,p1,r1,tt !local
      real*8 vrel1,ptest,smin_time,rzone2,eova,vrel2,dum,dfac,tstep !local
      real*8 psix,smin_step,xnorm,vdotu,usq !local
      integer i,j,n1,ktk,ir,iz,izone1,ne1,index !local
      real*8 cvec(200) !local
      data      cvec
     .     /  1.0,  2.0,  3.0,  4.0,  5.0,  6.0,  7.0,  8.0,  9.0, 10.0,
     .       11.0, 12.0, 13.0, 14.0, 15.0, 16.0, 17.0, 18.0, 19.0, 20.0,
     .       21.0, 22.0, 23.0, 24.0, 25.0, 26.0, 27.0, 28.0, 29.0, 30.0,
     .       31.0, 32.0, 33.0, 34.0, 35.0, 36.0, 37.0, 38.0, 39.0, 40.0,
     .       41.0, 42.0, 43.0, 44.0, 45.0, 46.0, 47.0, 48.0, 49.0, 50.0,
     .       51.0, 52.0, 53.0, 54.0, 55.0, 56.0, 57.0, 58.0, 59.0, 60.0,
     .       61.0, 62.0, 63.0, 64.0, 65.0, 66.0, 67.0, 68.0, 69.0, 70.0,
     .       71.0, 72.0, 73.0, 74.0, 75.0, 76.0, 77.0, 78.0, 79.0, 80.0,
     .       81.0, 82.0, 83.0, 84.0, 85.0, 86.0, 87.0, 88.0, 89.0, 90.0,
     .       91.0, 92.0, 93.0, 94.0, 95.0, 96.0, 97.0, 98.0, 99.0,100.0,
     .      101.0,102.0,103.0,104.0,105.0,106.0,107.0,108.0,109.0,110.0,
     .      111.0,112.0,113.0,114.0,115.0,116.0,117.0,118.0,119.0,120.0,
     .      121.0,122.0,123.0,124.0,125.0,126.0,127.0,128.0,129.0,130.0,
     .      131.0,132.0,133.0,134.0,135.0,136.0,137.0,138.0,139.0,140.0,
     .      141.0,142.0,143.0,144.0,145.0,146.0,147.0,148.0,149.0,150.0,
     .      151.0,152.0,153.0,154.0,155.0,156.0,157.0,158.0,159.0,160.0,
     .      161.0,162.0,163.0,164.0,165.0,166.0,167.0,168.0,169.0,170.0,
     .      171.0,172.0,173.0,174.0,175.0,176.0,177.0,178.0,179.0,180.0,
     .      181.0,182.0,183.0,184.0,185.0,186.0,187.0,188.0,189.0,190.0,
     .      191.0,192.0,193.0,194.0,195.0,196.0,197.0,198.0,199.0,200.0/
c
      parameter (ktk = 100)
      character*8  codeid
      integer i1(ktk) !local
      real*8 sgxn(4,kz,kbe,ksge)
      real*8 sgxnmi(ke,kb), vbeam(ke,kb)
      real*8 sgxnloc(4) !YuP[2022-12-15] Was (kbe)
      real*8 r(*), z(*), psi(ki,*)
      real*8 zangrot(kz) !INPUT
      real*8 e1(ktk), sgxntab(ktk)
      
      real*8 seed0 !local
      data   seed0 /0.d0/
      
      real*8 kevperg, xmassp
      data xmassp / 1.67262310d-24 /    ! proton   mass   (g)
      data kevperg /6.2415064d+08/
c
      real*8 wk_r(4),wk_z(4), wk_p(4,4)
      
      real*8 amaxaf,random_my !external func
      
c     the following assumes that data from previous
c     particle is saved. this ok only if passed through
c     argument list. HSJ
c
      do i=1,ktk
        i1(i)=0
        e1(i)=0.D0
        sgxntab(i)=0.D0
      enddo
      sgxnloc=0.D0 !initialize for all (:)
c
c      write(*,*)
!      if(ib.eq.2)write(*,*) 'inside subroutine inject...',newpar
c      write(*,*) 'atw = ',atw
c      write(*,*) 'codeid = ',codeid
c      write(*,*) 'debin = ',debin
c      write(*,*) 'drutpi = ',drutpi
c      write(*,*) 'droti = ',droti
c      write(*,*) 'dri = ',dri
c      write(*,*) 'ds1 = ',ds1
c      write(*,*) 'dzi = ',dzi
c      write(*,*) 'elongi = ',elongi
c      write(*,*) 'x0 = ',x0
c      write(*,*) 'y0 = ',y0
c      write(*,*) 'z0 = ',z0
c      write(*,*) 'ib,ie,kbe = ',ib,ie,kbe
c      write(*,*) 'ke,kz,ki = ',ke,kz,ki
c      write(*,*) 'mfm1,mim1,mjm1 = ',mfm1,mim1,mjm1
!      if(ib.eq.2)write(*,*) 'nebin = ',nebin
c      write(*,*) 'newpar = ',newpar
      if (newpar .eq. 0)  go to 100
c
c calculate times for particle to enter and exit toroidal box surrounding plasma
c
      call timtor(rin,rmax,x0,y0,z0,vx0,vy0,vz0,zmin,zmax,tenter,texit)
      if(tenter.le.-1.0d10)then !just a printout
        !write(*,*)
        write(*,'(a,1pe11.3,a,1p2e11.3)') 'after timtor: tenter=',
     &           tenter,' x0,vx0= ',x0,vx0
        !write(*,*) 'rin,rmax= ',rin,rmax
        !write(*,*) 'x0,vx0= ',x0,vx0
        !write(*,*) 'y0 = ',y0
        !write(*,*) 'z0 = ',z0
        !write(*,*) 'zmin,zmax= ',zmin,zmax
      endif !printout
      if (tenter .le. -1.0d10)  go to 140 !izone=mfm1+1, exit
c
c advance particle to edge of box
c
      x0 = x0 + vx0*tenter
      y0 = y0 + vy0*tenter
      z0 = z0 + vz0*tenter
c
      if (nebin .ne. 0) then !toroidal rotation (ne_tk>0)
c
c ----------------------------------------------------------------------
c follow collisionless neutral trajectory to obtain minimum mean free path.
c this is required to account for toroidal rotation.
c
c ALSO:
c    Only include those energy groups that fall in a valid flux zone,
c    (izone1 .le. mfm1) for the search in subroutine GETSGXN. The array
c    of energy values e1 is now ne1 elements long rather than n1.
c                                            Daniel Finkenthal    9-6-95
c ----------------------------------------------------------------------
c
      smax = vbeam(ie,ib) * (texit-tenter)
      n1   = 2.0 + smax/ds1 !ds1==ds_tk in cqlinput
      if (n1 .gt. ktk) then
        n1  = ktk
        ds1 = smax / dble(n1-1) !YuP[2022-12-19] was FLOAT
        write (nout, 200) ds1
      endif
      dt1 = smax / (dble(n1-1) * vbeam(ie,ib)) !YuP[2022-12-19] was FLOAT
      ne1 = 0
c
      if (codeid .eq. 'onedee') then
        do i=1,n1
          delt   = (cvec(i) - 1.0) * dt1
          x1     = x0 + delt*vx0
          y1     = y0 + delt*vy0
          z1     = z0 + delt*vz0
          r1     = SQRT (x1**2 + y1**2)
          ir     = (r1-r(1))*dri + 1.0
          iz     = (z1-z(1))*dzi + 1.0
          ir     = MIN0 (ir,mim1)
          iz     = MIN0 (iz,mjm1)
          if (ir .le. 0 .or. iz .le. 0)go to 10  !HSJ 1/28/2000
          p1     = SQRT ((r1-rmajor)**2+(elongi*(z1-zax))**2)
          izone1 = p1*droti + 1.0
          if (izone1 .le. mfm1) then
            ne1     = ne1 + 1
            i1(ne1) = izone1
            usq     = ( x1**2 + y1**2 ) * zangrot(i1(ne1))**2
            vdotu   = (x1*vy0 - y1*vx0) * zangrot(i1(ne1))
            vrel1   = vbeam(ie,ib)**2 + usq - 2.0*vdotu
            e1(ne1) = 0.5 * xmassp * vrel1 * kevperg
            e1(ne1) = ABS (e1(ne1))
          endif
        enddo
      else !(codeid .ne. 'onedee')
        do i=1,n1
          delt  = (cvec(i) - 1.0) * dt1
          x1    = x0 + delt*vx0
          y1    = y0 + delt*vy0
          z1    = z0 + delt*vz0
          r1    = SQRT (x1**2+y1**2)
          ir    = (r1-r(1))*dri + 1.0
          iz    = (z1-z(1))*dzi + 1.0
          ir    = MIN0 (ir,mim1)
          iz    = MIN0 (iz,mjm1)
          if (ir .le. 0 .or. iz .le. 0)go to 10  !HSJ 1/28/2000
          area1 = (r1-r(ir))*(z1-z(iz))
          area2 = (r(ir+1)-r1)*(z1-z(iz))
          area3 = (r(ir+1)-r1)*(z(iz+1)-z1)
          area4 = (r1-r(ir))*(z(iz+1)-z1)
          p1    = (area3*psi(ir,iz)   + area4*psi(ir+1,iz)
     .          +  area2*psi(ir,iz+1) + area1*psi(ir+1,iz+1))*dri*dzi
          p1     =  MAX (p1,psiax)
          izone1 = izone_psi(p1,psiax,drutpi,mfm1) !SF[2026-12-27]
          if (izone1 .le. mfm1) then
            ne1     = ne1 + 1
            i1(ne1) = izone1
            usq     = (x1**2+y1**2)*zangrot(i1(ne1))**2
            vdotu   = (x1*vy0-y1*vx0)*zangrot(i1(ne1))
            vrel1   = vbeam(ie,ib)**2 + usq - 2.0*vdotu
            e1(ne1) = 0.5 * xmassp * vrel1 * kevperg
            e1(ne1) = ABS (e1(ne1))
          endif
        enddo
      endif !(codeid)
c
c      write(*,*)
c       write(*,*) 'calling getsgxn ...'
c       write(*,*) 'ne1 = ',ne1
c      write(*,*) 'e1(ne1) = ',e1(ne1)
c      write(*,*) 'i1(ne1) = ',i1(ne1)
c      write(*,*) 'vrel1 = ',vrel1
c      write(*,*) 'usq = ',usq
c      write(*,*) 'vdotu = ',vdotu
c      write(*,*) 'zangrot  = ',zangrot(i1(ne1))
c      write(*,*) 'ib = ',ib
c      write(*,*) 'ie = ',ie
c      write(*,*) 'nebin = ',nebin
c      write(*,*) 'debin = ',debin,' in inject'
c      write(*,*) 'sgxn(4,22,3,2)-pre = ',sgxn(4,22,3,2)
c
 10   call getsgxn (e1, i1, ne1, ktk, ib, ie, sgxn, nebin, debin, kbe, !Tor.rot.case
     .              ksge, kz, nout, sgxntab)
      !write(*,*) 'after call to getsgxn ...'
      !write(*,*) 'ne1 = ',ne1
c      do i=1,ne1
c       write(*,*) i, sgxntab(i), ' sgxntab'
c      enddo
      xnorm         = amaxaf (sgxntab, 1, ne1)
      sgxnmi(ie,ib) = 1.0 / xnorm
c      write(*,*) 'sgxnmi(ie,ib) = ',sgxnmi(ie,ib)
      end if ! nebin.ne.0
      
      
c      stop
c
c ----------------------------------------------------------------------
c inject neutral into plasma
c ----------------------------------------------------------------------
c
c... set coordinates and time for entering box
c
  100 xpos      = x0
      ypos      = y0
      zpos      = z0
      tt        = tenter
      izone= mfm1 + 1     ! initially neutral is outside the plasma
      smin_step = 0.1                           ! 0.1 cm min step or
      smin_step = MIN (smin_step, smax/1000.0)  ! make scale-independent
      smin_time = smin_step / SQRT (vx0**2 + vy0**2 + vz0**2)
c
c... follow particle into plasma
c
  110 dfac  = -LOG(RANDOM_my(seed0))
c
c     if neutral is not yet in the plasma (izone ge mf) then take steps
c     of minimum size 1 mm until we enter the plasma. we could find the
c     exact plasma boundary but that would be overkill. with 1mm step
c     size we certainly are within any physics scales we could resolve
c     near the plasma edge. this avoids wasting a lot of steps outside
c     the plasma and will be a significant savings if the cross sections
c     are large. dfac is 1/exponentially distributed, so for large steps
c     don't modify tstep. --------------------------- 27 Oct 95 ---- HSJ
c

      if (izone .le. mfm1) then                     !  inside the plasma
        tstep =      dfac * sgxnmi(ie,ib) / vbeam(ie,ib)
      else
        tstep = MAX (dfac * sgxnmi(ie,ib) / vbeam(ie,ib),
     .               smin_time)                     ! outside the plasma
      endif
c
      tt    = tt  + tstep
      if (tt .ge. texit)  then
!       write(*,'(a,i2,i5,1p3e9.2)') 
!     &  'inject1: ie,izone,sgxnmi,vbeam,smin_time=',
!     &  ie,izone,sgxnmi(ie,ib),vbeam(ie,ib),smin_time
       go to 140 !izone=mfm1+1, exit
      endif
      xpos = xpos + vx0*tstep
      ypos = ypos + vy0*tstep
      zpos = zpos + vz0*tstep
      rpos = SQRT (xpos**2 + ypos**2)
c
c  determine zone in which particle collides for 'onedee' geometry
c
      if (codeid .eq. 'onedee') then
        rzone2 = (rpos-rmajor)**2 + (elongi*(zpos-zax))**2
        rzone= SQRT (rzone2)
        izone= INT(rzone*droti + 1.d0)  !YuP[2022-12] INT()
      else
c
c  determine zone in which particle collides for general geometry;
c     use bilinear interpolation away from magnetic axis,
c     and biquadratic interpolation near the axis.
c
        i     = (rpos-r(1))*dri+1.0
        j     = (zpos-z(1))*dzi+1.0
        i     = MIN0 (i,mim1)
        j     = MIN0 (j,mjm1)
        
        psix  = MIN  (psi(i,j),psi(i+1,j),psi(i,j+1),psi(i+1,j+1))
        ptest = (psix-psiax)*(drutpi/mfm1)**2
        
!      if(ib.eq.2)write(*,*)'ptest=',ptest

        if (ptest .ge. 0.02) then
          area1 = (rpos-r(i))*(zpos-z(j))
          area2 = (r(i+1)-rpos)*(zpos-z(j))
          area3 = (r(i+1)-rpos)*(z(j+1)-zpos)
          area4 = (rpos-r(i))*(z(j+1)-zpos)
          pzone = (area3*psi(i,j) + area4*psi(i+1,j)
     .          + area1*psi(i+1,j+1) + area2*psi(i,j+1))*dri*dzi
        else
         !YuP160330: Avoiding out of bounds occuring near R=0 for mirror geometry
         if (i.ne.1) then
           !YuP[2018-01-24] Small mod. of input for pfit:    
           ! Note: subroutine pfit(p,x,y, xv,   yv,  nx,  f,   dfdx,dfdy)
           ! It uses: p(4,4),x(4),y(4)
           dum=0.d0
           pzone=0.d0
           wk_r(1:4)=r(i-1:i+2)
           wk_z(1:4)=z(j-1:j+2)
           wk_p(1:4,1:4)=psi(i-1:i+2,j-1:j+2)
           call pfit(wk_p, wk_r, wk_z, rpos, zpos, ki, pzone, dum, dum)
!           if(ib.eq.2)write(*,*)'pzone,psiax,ki=',pzone,psiax,ki
cyup         call pfit(psi(i-1,j-1), r(i-1), z(j-1), rpos, zpos, ki, pzone,
cyup     *   dum, dum)
         else
           dum=0.d0
           pzone=0.d0
           wk_r(1:4)=r(1:4)
           wk_z(1:4)=z(j-1:j+2)
           wk_p(1:4,1:4)=psi(1:4,j-1:j+2)
           call pfit(wk_p, wk_r, wk_z, rpos, zpos, ki, pzone, dum, dum)
cyup         call pfit(psi(1,j-1), r(1), z(j-1), rpos, zpos, ki, pzone,
cyup     *   dum, dum)
         endif
     
        endif
        pzone=  MAX(pzone,psiax)
        izone= izone_psi(pzone,psiax,drutpi,mfm1) !SF[2026-12-27]
c        write(*,*) '** izone = ',izone,psiax
      endif
c
c... if particle has psuedo-collision, continue following particle.
c    if particle has real collision, return.
c

      if (izone .gt. mfm1)  go to 110 ! the particle is inside the box..
c                                     ..but still outside the plasma
      if (nebin .ne. 0) then !toroidal rotation case (ne_tk>0)
        usq   = (rpos*zangrot(izone))**2
        vdotu = (xpos*vy0-ypos*vx0)*zangrot(izone)
        vrel2 = vbeam(ie,ib)**2 + usq - 2.0*vdotu
        eova  = 0.5 * xmassp*vrel2*kevperg
        eova  = ABS (eova)
c        write(*,*) 'eova = ',eova
c        write(*,*) 'vrel2 = ',vrel2
        call getsgxn (eova, izone, 1, ktk, ib, ie, sgxn, nebin, !tor.rot.case
     .                debin, kbe, ksge, kz, nout, sgxnloc)
      else ! nebin==ne_tk=0
        index      = ke*(ib-1) + ie
        sgxnloc(1)= sgxn(1,izone,index,1) !Here: inject1(nebin=0; no rotation)
        sgxnloc(2)= sgxn(2,izone,index,1) !Here: inject1(nebin=0; no rotation)
        sgxnloc(3)= sgxn(3,izone,index,1) !Here: inject1(nebin=0; no rotation)
        !YuP[2023-01] In present logic, we only need sgxnloc(4)= sgxn(4,*)
        !In fact, other sgxnloc(1:3)=sgxn(1:3,*) are computed with old nbsgold
        !and are used for printout/comparison only]
        sgxnloc(4)= sgxn(4,izone,index,1) !Here: inject1(nebin=0; no rotation)
      end if
      if (RANDOM_my(seed0) .gt. sgxnloc(4) * sgxnmi(ie,ib))  go to 110
      return
c
c... set flag to indicate that particle hit wall
c
  140 izone= mfm1 + 1
  200 format (' WARNING from subroutine INJECT1:'                  /
     .        '         maximum number of grid elements exceeded' /
     .        '         increasing ds1 to ', e10.3, ' cm')
      return
c
      end subroutine inject1

c
c
      subroutine nbsgxn (iexcit,namep,namei,mb,mfm1,nebin,nprim,nimp,
     .                   nion,atw_beam,atw,ebkev,ebfac,ibion,vbeam,
     .                   zne,zni,zte,zti,zzi,debin,dtemax,dnemax,dzemax,
     .                   hxfrac,sgxn,sgxnmi,ibstart)
c
c ----------------------------------------------------------------------
c
c  this subroutine calculates the neutral beam attenuation array, sgxn.
c
c     input:
c          iexcit         - atomic excitation model 
c                           0=Freeman-Jones, 5=ADAS, 6=Boley parameterization
c          namei          - name of ith impurity ion species
c          nprim, nimp
c          atw(k)         - atomic mass of ion species k
c          ebkev(mb)      - maximum energy of mb-th neutral beamline
c                           (keV)
c          ebfac          - factor defining upper bound on energy bin
c                           range,  > 1.0
c                           (cqlinput: set fe_tk for ebfac)
c          atw_beam         mass no. of beam
c
c          mb             - number of beamlines modeled
c          mfm1           - number of flux zones minus one
c          nebin          - number of energy bins (rotation case only)
c                           (cqlinput: set ne_tk for nebin)
c          vbeam(ie,mb)   - speed of ie-th energy group of the mb-th
c                           beamline (cm/sec)
c          zne(mfm1)      - local electron density (cm**-3)
c          zni(mfm1,nion) - local density of nion-th ion species
c                           (cm**-3)
c          zzi(mfm1,nion) - local average charge state of nion-th ion
c                           species
c          dtemax,dnemax,dzemax - used in crsecs Stearn formula
c     ONETWO stuff:
c     input from common /io/:
c          ncrt,nout,nouthx,ncorin
c     input from common /ions/:
c          namei, atw
c     input from common /nub3/:
c          iexcit,ilorent,mstate,ncont,kdene,kdeni,kdenz,ksvi,ksvz,ksve,
c          krad,ngh,ngl,znipm,atwpm,iz,zti,izstrp
c     input from common /numbrs/:
c          nprim,nimp,nion
c     END ONETWO stuff
c
c     output:
c          sgxn(i,j,k,l)
c               i - mode index
c                   = 1, fraction of reactions producing electrons;
c                   = 2, fraction of reactions producing species 1 ion;
c                   = 3, fraction of reactions producing species 2 ion;
c                   = 4, total inverse mean free path;
c               j - FREYA zone index
c               k - beam&energy index
c                   k = ke*(ib-1) + ie, where ib is the beam index and ie
c                                      is the beam energy group index
c                                      and ke=3 (three energy groups).
c               l - index for relative energy.  bins are equispaced in
c                   delta(energy) between 0 and max(ebkev(ib))*ebfac,
c                   with bin width given by
c                             delta(energy) = ebmax*ebfac/nebin.
c                   ebfac .ge. 1.0 and nebin are user supplied namelist
c                   variables.
c          sgxnmi(ie,mb)
c                 - minimum inverse mean free path for ie-th energy
c                   group of mb-th beamline.  calculated for stationary
c                   target case only.  otherwise, calculated for each
c                   neutral trajectory in subroutine INJECT.
c          hxfrac(ie,mb)
c                 - fractional density of n = 3 excited state neutral.
c                   calculated in stationary target case only.
c          debin
c                 - width of energy bins (keV/amu)
c ----------------------------------------------------------------------
c
      implicit  integer (i-n), real*8 (a-h, o-z)
c
c      include 'params.inc'  ! both of these .inc's used in stand alone
c      include 'fileiou.inc'
      include 'param.h'
c
      parameter (ksrc = 3)
      character*8 namei(kimp), namep(kprim)   ! added for cql3d
      integer mb, mfm1, nion, nprim
      real*8  ebkev(kb), vbeam(ke,kb)
      real*8  hxfrac(ke,kb),sgxnmi(ke,kb),sgxne(kbe) !YuP[2022-12]BUG? Was sgxne(kz)
      real*8  sgvxne(kz), sgxn(kcmp1,kz,kbe,ksge)  ! stand alone code
c      real*8  sgvxne(kz), sgxn(kcmp1,kz,ke,kb)
c here, atw(kion)=atw(5), atwpm(kprim)=atwpm(3), atwim(kimp)=atwim(2)
c and iz(kimp)=iz(2) in ONETWO
c nimpeqdsk, nprimedsk, and nioneqdsk are read in in prenub.f
c kcm = 3, kcmp1 = kcm + 1 in param.i in Onetwo
c
      integer ibion, iz(kion)
      real*8 ebfac, atw_beam
      real*8 atw(kion), atwpm(kion), atwim(kion)
      real*8 znipm(kion), zniim(kion)
      real*8 zne(kz), zni(kz,kion), zte(kz), zti(kz), zzi(kz,kion)
c
c ----------------------------------------------------------------------
c Original Freeman-Jones routine (iexcit.le.0)
c   -1 for Stearn formula
c    0 for Freeman-Jones
c ----------------------------------------------------------------------
      if (iexcit.le.0) then
        write(*,*) 'Calling Freeman-Jones routine...'
        call crsecs(iexcit,atw,ebkev,ibion,mb,mfm1,nion,vbeam,
     .              zne,zni,zte,zzi,dtemax,dnemax,dzemax,
     .              sgvxne,sgxn,sgxnmi,ibstart)
c
c         do ib=ibstart,mb
c           do j=1,3
c             do i=1,mfm1
c        write(*,'(3i3,2x,1p1e10.4,a12)') i,j,ib,sgxn(4,i,j,ib), ' sgxn'
c             enddo
c           enddo
c         enddo
c        stop
        return
      endif
c ----------------------------------------------------------------------
c Use ADAS routines (iexcit = 5)
c ----------------------------------------------------------------------
      if (iexcit .eq. 5) then
        !write(*,*) 'Calling adassgxn routine...'
        !write(*,'(a,1p3e11.2)') '  bef.adassgxn sgxnmi=',sgxnmi(1:ke,1)
        call adassgxn (namep,namei,mb,mfm1,nprim,nimp,nion,atw,
     .                 ebkev,ebfac,ibion,nebin,vbeam,zne,zni,zte,
     .                 zti,zzi,debin,sgxn,sgxnmi,atw_beam,ibstart)
        !Note the flow: 
        !freya[621]
        !  |-> nbsgxn(case of nebin=0, no rotation) --> 
        !      |->adassgxn->nbsgold() where sgxn(1:4,*) are computed.
        !      |->adassgxn->adasqh6: get sgxeff(1:3)==qrat(1:3), then
        !                   sgxn(4,i,ind,1) = zne(i)*sgxeff(ie)
        !                   sgxnmi(ie,ib)= MAX(sgxnmi(ie,ib),sgxn(4,i,ind,1))
        !                   [adasqh6 only changes sgxn(4,*)]
        !write(*,'(a,1p3e11.2)') '  aft.adassgxn sgxnmi=',sgxnmi(1:ke,1)
        ! do j=1,3
        ! write(*,'(a,4f8.5)')' aft.adassgxn: sgxn(1:4,1,ie)=',sgxn(1:4,1,j,1)
        ! enddo
c
c        do ib=ibstart,mb
c          do j =1,3
c            do i=1,mfm1
c             write(*,'(3i4,2x,1p1e10.4,a16)') 
c     .         i,j,ib,sgxn(4,i,j,ib), ' sgxn-nbsgxn'
c            enddo
c          enddo
c        enddo
c        stop
c
        return !-> exit from iexcit=5 option; No further changes in sgxn()
      endif
c
c ---------------------------------------------------- HSJ-2/5/98 ------
c Boley's parametrization including MSI effects (iexcit=6)
c ----------------------------------------------------------------------
       if (iexcit .eq. 6) then
c         call wrap_xboley (atw,zzi,ebkev,ibion,mb,mfm1,nebin,ebfac,
c     .                     debin,zne,zte,zni,nion,sgxn,sgxnmi,atw_beam)
         return
       endif
c
c ----------------------------------------------------------------------
c HEXNB (iexcit.ne.0)
c ----------------------------------------------------------------------
c
      if (iexcit .ne. 0) then
        if (nouthx .gt. 0)
     .  open (unit = nouthx, file = 'hexnbout', status = 'UNKNOWN')
        istart = 1
c
c       separate primary and impurity ions
c
        do j=1,nion
          if (j .le. nprim) then
            atwpm(j) = atw(j)
          else
            k = j - nprim
            atwim(k) = atw(j)
          endif
        enddo
c
c       get atomic number of impurities
c
        do i=1,nimp
          if(trim(namei(i)).eq.'he' .or. 
     +       trim(namei(i)).eq.'HE' .or. 
     +       trim(namei(i)).eq.'He')  iz(i) =  2
     
          if(trim(namei(i)).eq.'b' .or. 
     +       trim(namei(i)).eq.'B' )  iz(i) =  5  ! YuP added [2015]
          
          if(trim(namei(i)).eq.'c' .or. 
     +       trim(namei(i)).eq.'C' )  iz(i) =  6
          
          if(trim(namei(i)).eq.'o' .or. 
     +       trim(namei(i)).eq.'O' )  iz(i) =  8
          
          if(trim(namei(i)).eq.'si' .or. 
     +       trim(namei(i)).eq.'SI' .or. 
     +       trim(namei(i)).eq.'Si')  iz(i) = 14
          
          if(trim(namei(i)).eq.'ar' .or. 
     +       trim(namei(i)).eq.'AR' .or. 
     +       trim(namei(i)).eq.'Ar')  iz(i) = 18
          
          if(trim(namei(i)).eq.'cr' .or. 
     +       trim(namei(i)).eq.'CR' .or. 
     +       trim(namei(i)).eq.'Cr')  iz(i) = 24
          
          if(trim(namei(i)).eq.'fe' .or. 
     +       trim(namei(i)).eq.'FE' .or. 
     +       trim(namei(i)).eq.'Fe')  iz(i) = 26
          
          if(trim(namei(i)).eq.'ni' .or. 
     +       trim(namei(i)).eq.'NI' .or. 
     +       trim(namei(i)).eq.'Ni')  iz(i) = 28
          
          if(trim(namei(i)).eq.'kr' .or. 
     +       trim(namei(i)).eq.'KR' .or. 
     +       trim(namei(i)).eq.'Kr')  iz(i) = 36
          
          if(trim(namei(i)).eq.'mo' .or. 
     +       trim(namei(i)).eq.'MO' .or. 
     +       trim(namei(i)).eq.'Mo')  iz(i) = 42
          
          if(trim(namei(i)).eq.'w' .or. 
     +       trim(namei(i)).eq.'W' )  iz(i) = 74
        enddo
c
c... no Lorentz ionization limit
c
        bperp = 0.0
      endif
c
c ----------------------------------------------------------------------
c stationary plasma case
c ----------------------------------------------------------------------
c
      if (nebin .eq. 0) then
      
        do ib=ibstart,mb
          do ie=1,ke
            sgxnmi(ie,ib) = 0.D0
            ind  = ke*(ib-1) + ie
            eova = 1.D3*ebkev(ib)/(dFLOAT(ie)*atw_beam) !YuP[2022-12-19] was FLOAT
            vbin = vbeam(ie,ib)
            do i=1,mfm1
              teev = 1.D3*zte(i)
              if (iexcit .ne. 0) then
                tiev = 1.D3*zti(i)
                do j=1,nion
                  if (j .le. nprim) then
                    znipm(j) = zni(i,j)
                  else
                    k = j - nprim
                    zniim(k) = zni(i,j)
                  endif
                enddo
              endif
              sgxne(ind) = fsgxne(vbin,teev,zne(i))
              sgxn(1,i,ind,1) = 0.D0
              do k=1,nion
                sgxn(1,i,ind,1) = sgxn(1,i,ind,1)
     .                          + fsgxni(atw(k),eova,zni(i,k),zzi(i,k))
                if ((k .le. nprim) .and. (k .le. 2.0))
     .            sgxn(k+1,i,ind,1) = fsgxncx(atw(k),eova,zni(i,k))
              enddo
              sgxn(1,i,ind,1) = sgxn(1,i,ind,1) + sgxne(ind)
              sgxn(4,i,ind,1) = sgxn(1,i,ind,1) + sgxn(2,i,ind,1)
     .                        + sgxn(3,i,ind,1)
              sgxn(1,i,ind,1) = sgxn(1,i,ind,1)/sgxn(4,i,ind,1)
              sgxn(2,i,ind,1) = sgxn(2,i,ind,1)/sgxn(4,i,ind,1)
              sgxn(3,i,ind,1) = sgxn(3,i,ind,1)/sgxn(4,i,ind,1)
              if (iexcit .ne. 0) then
c                call hexnb (istart, 1, ilorent, mstate, ncont, eova,
c     .                      teev, tiev, nprim, atwpm, znipm, nimp, iz,
c     .                      atwim, izstrp, zniim, bperp, kdene, kdeni,
c     .                      kdenz, ksvi, ksvz, ksve, krad, ngh, ngl,
c     .                      nouthx, ncorin, rerate, rmfp, hexfrac,
c     .                      ihxerr)
                if (ihxerr .ne. 0) write (ncrt, 1000) ihxerr
                if (ihxerr .eq. 1) then
                  write (ncrt, 1010)
                  write (nout, 1010)
                  call STOP ('subroutine NBSGXN: problem #1', 45)
                end if
                sgxn(4,i,ind,1) = 1.D0/rmfp
                if (i .eq. 1) hxfrac(ie,ib) = hexfrac
              endif
              sgxnmi(ie,ib) = MAX (sgxnmi(ie,ib),sgxn(4,i,ind,1))
            enddo
          enddo
        enddo
        do ib=ibstart,mb
          do ie=1,ke
            sgxnmi(ie,ib) = 1.D0 / sgxnmi(ie,ib)
          enddo
        enddo
        
      else !nebin>0
c
c ----------------------------------------------------------------------
c rotating plasma case
c ----------------------------------------------------------------------
c
        ebmax = 0.D0
        do ib=ibstart,mb
          ebmax = MAX (ebmax,ebkev(ib))
        enddo
        ebmax = ebmax/atw_beam
        debin = ebmax*ebfac/dFLOAT(nebin) !YuP[2022-12-19] was FLOAT
c
        do 340 i=1,mfm1
        teev = 1.D3 * zte(i)
        if (iexcit .ne. 0) then
          tiev = 1.D3 * zti(i)
          do j=1,nion
            if (j .le. nprim) then
              znipm(j) = zni(i,j)
            else
              zniim(j-nprim) = zni(i,j)
            endif
          enddo
        endif !(iexcit .ne. 0)
c
c       electron impact ionization independent of rotation speed
c
        do ib=ibstart,mb
          do ie=1,ke
            ind = ke*(ib-1) + ie
            sgxne(ind) = fsgxne(vbeam(ie,ib),teev,zne(i))
          enddo
        enddo
        !Here ind= ke*(mb-1) + ke
c
        do 340 j=1,nebin
        ebin = dFLOAT(j) * debin !YuP[2022-12-19] was FLOAT
        eova = 1.D3 * ebin
        sgxn(1,i,1,j) = 0.D0
        do kk=1,nion
          sgxn(1,i,1,j) = sgxn(1,i,1,j)
     .                  + fsgxni(atw(kk),eova,zni(i,kk),zzi(i,kk))
          if ((kk .le. nprim) .and. (kk .le. 2.0))
     .      sgxn(kk+1,i,1,j) = fsgxncx(atw(kk),eova,zni(i,kk))
        enddo
        if (iexcit .ne. 0) then
c          call hexnb (istart, 1, ilorent, mstate, ncont, eova,
c     .                teev, tiev, nprim, atwpm, znipm, nimp, iz,
c     .                atwim, izstrp, zniim, bperp, kdene, kdeni,
c     .                kdenz, ksvi, ksvz, ksve, krad, ngh, ngl, nouthx,
c     .                ncorin, rerate, rmfp, hexfrac, ihxerr)
          if (ihxerr .ne. 0) write (ncrt, 1000) ihxerr
          if (ihxerr .eq. 1) then
            write (ncrt, 1010)
            write (nout, 1010)
            call STOP ('subroutine NBSGXN: problem #2', 46)
          endif
        endif

cBH171014: Use of ind below is strange.  It has only been set in 
cBH171014: above do 320 loop, with final value ind=ke*(mb-1)+ke.
cBH171014: It's initial value is ke*(ibstart-1)+1.
cBH171014: OK, I'll take this as final value in following loop.
cBH171014        do 340 k=ind,1,-1
        do 340 k=ind,ke*(ibstart-1)+1,-1  !ind=ke*(ib-1)+ie,beam energy index
          sgxn(1,i,k,j) = sgxn(1,i,1,j) + sgxne(k)
          sgxn(4,i,k,j) = sgxn(1,i,k,j) + sgxn(2,i,1,j) + sgxn(3,i,1,j)
          sgxn(1,i,k,j) = sgxn(1,i,k,j)/sgxn(4,i,k,j)
          sgxn(2,i,k,j) = sgxn(2,i,1,j)/sgxn(4,i,k,j)
          sgxn(3,i,k,j) = sgxn(3,i,1,j)/sgxn(4,i,k,j)
          if (iexcit .ne. 0)  sgxn(4,i,k,j) = 1.D0/rmfp
  340   continue !i=1,mfm1 ; j=1,nebin ; k=ind,ke*(ibstart-1)+1,-1
        !YuP: Same label for different loops - ok?
  
      endif !nebin 
c
 1000 format (' subroutine NBSGXN reports a HEXNB return code of ', i5)
 1010 format (' ERROR: execution terminated - file "coronb" not found')
c
      return
c
      end subroutine NBSGXN
      
c=======================================================================
      real*8 function fsgxncx (atw, e, zni)
c
      implicit integer (i-n), real*8 (a-h, o-z)
c
c ----------------------------------------------------------------------
c this subprogram calculates inverse mean free path due to charge exchange
c from the fitted results of freeman and jones, clm-r137, culham (1974).
c
c     input:
c             atw - atomic weight of target ion
c             e   - relative energy of impinging neutral (ev/amu)
c             zni - density of target ion (cm**-3)
c ----------------------------------------------------------------------
c
      if (atw .gt. 3.01) then
        sigcx = 0.0
      else
        aloge = LOG10 (e)
        sigcx = 0.6937D-14 * (1.0 - 0.155*aloge)**2 /
     .                       (1.0 + 0.1112D-14*e**3.3)
      endif
      fsgxncx = sigcx*zni
c
      return
      end function fsgxncx

      real*8 function fsgxne (vb, te, zne)
c
      implicit  integer (i-n), real*8 (a-h, o-z)
c
c ----------------------------------------------------------------------
c this subprogram evaluates local inverse mean free path for electron impact
c ionization from fitted results of freeman and jones, clm-r137,culham (1974).
c
c     input:
c             vb  - speed of impinging neutral (cm/sec)
c             te  - target electron temperature (ev)
c             zne - target electron density (cm**-3)
c ----------------------------------------------------------------------
c
      dimension cfione(7)
      data      cfione /-3.173850D+01,  1.143818D+01, -3.833998    ,
     .                   7.046692D-01, -7.431486D-02,  4.153749D-03,
     .                  -9.486967D-05/
c
      alogt = 0.0
      if (te .gt. 1.0    )  alogt = LOG (te)
      if (te .gt. 1.0D+05)  alogt = 11.51
      expo = (((((cfione(7) *alogt + cfione(6))*alogt + cfione(5))*alogt
     .          + cfione(4))*alogt + cfione(3))*alogt + cfione(2))*alogt
     .          + cfione(1)
      fsgxne = EXP (expo) * zne / vb
      return
c
      end
c
      real*8 function fsgxni (atw, eova, zni, zzi)
c
      implicit  integer (i-n), real*8 (a-h, o-z)
c
c ----------------------------------------------------------------------
c  this subprogram calculates inverse mean free path due to proton and
c     impurity impact ionization.  proton impact ionization cross
c     sections from fitted results of freeman and jones,clm-r137, culham
c     (1974).  impurity impact ionization cross sections from r.e. olson
c     et al., Phys. Rev. Lett. 41, 163 (1978).
c
c     input:
c             atw  - atomic weight of target ion
c             eova - relative energy of impinging neutral (ev/amu)
c             zni  - density of target ion (cm**-3)
c             zzi  - average charge state of target ion
c ----------------------------------------------------------------------
c
      dimension cfionp(7)
      data      cfionp /-4.203309D+01,  3.557321    , -1.045134,
     .                   3.139238D-01, -7.454475D-02,  8.459113D-03,
     .                  -3.495444D-04/
c
      if (atw .le. 3.01) then
        aloge = LOG10 (eova)
        aloge = aloge * 2.302585093 - 6.907755279
        if (aloge .le. -2.30258) then
          sigi = 0.0
        else
          expo = (((((cfionp(7) *aloge + cfionp(6))*aloge
     .              + cfionp(5))*aloge + cfionp(4))*aloge
     .              + cfionp(3))*aloge + cfionp(2))*aloge
     .              + cfionp(1)
          sigi = EXP (expo)
        endif
        fsgxni = sigi*zni
      else
        ekev   = 1.0D-3*eova
        fsgxni = 1.0D-17*zni*46.0*zzi*(32.0*zzi/ekev)*
     .              (1.0 - EXP (-ekev/(32.0*zzi)))
      endif
      return
c
      end
c
c
      subroutine getsgxn (e, iz, ns, ktk, ib, ie, sgxn, nbins,
     .                    debin, kbe, ksge, kz, nout, sgxnloc)
      !Only for nebin.ne.0 (Tor. rot. case)
c
      implicit integer (i-n), real*8 (a-h, o-z)
c
c ----------------------------------------------------------------------
c this subroutine locates n*sigma in the lookup table, sgxn
c ----------------------------------------------------------------------
c
c --- input through argument list:
c          debin          - energy bin width     (keV/amu)
c          e(ns)          - energy to be located (keV/amu)
c          ib             - beam line index
c          ie             - beam energy group index
c          iz(ns)         - flux zone index
c          nbins          - total number of energy bins
c          ns             - total number of points to be evaluated
c          sgxn(i,iz,j,k) - array of neutral stopping data
c                           i  - data type index
c                                =1, fraction of interactions producing
c                                    electrons;
c                                =2, fraction of interactions producing
c                                    neutral species 1; (via CX)
c                                =3, fraction of interactions producing
c                                    neutral species 2; (via CX)
c                                =4, inverse mean free path (cm**-1)
c                           iz - flux zone index
c                           j  - beam/energy index, j = 3*(ib-1)+ie
c                           k  - energy bin index
c
c --- output through argument list:
c          sgxnloc(i=1:4) - local neutral stopping data (cm**-1)
c                           i - data type index (see above)
c                           note:  if ns>1, only the inverse mean free
c                           path is evaluated (i = 4) and ns data points
c                           are passed.  this facilitates faster
c                           execution when evaluating the max imfp along
c                           the collisionless neutral trajectory (used
c                           in rotating discharges only).  otherwise
c                           more detailed information is passed in the
c                           first four elements only (ns = 1).
c ----------------------------------------------------------------------
c
c   Created:    Glenn Sager?               Date:  ??-???-????
c
c   changes from original version:
c      1) The code will now terminate if the maximum rotational energy
c         bin is exceeded. Detailed Error message provide to both the
c         OUTONE file (nout) and the standard output device (ncrt = 6).
c      2) Fixed some math in array index calculations.
c      3) Today is the 50th Aniversary of Hiroshima. NEVER AGAIN!
c
c                                  D.F. Finkenthal 6-AUG-95
c
c ----------------------------------------------------------------------
c
      real*8 e(ns) !YuP[2019-06-17]: was e(ktk)   BUG?
      real*8 sgxn(4,kz,kbe,ksge)
      real*8 sgxnloc(4) !YuP[2022-12-15] Was (kbe)
      integer iz(ns) !YuP[2019-06-17]: was iz(ktk)   BUG?
      integer imaxa(200)
      integer,save :: imax 
c
      ncrt = 6
c
      ind = 3 * (ib - 1) + ie
      if (ns .gt. 1) then
        !note:  if ns>1, only the inverse mean free
        ! path is evaluated (i = 4) and ns data points
        ! are passed.  this facilitates faster
        ! execution when evaluating the max imfp along
        ! the collisionless neutral trajectory (used
        ! in rotating discharges only).  otherwise
        ! more detailed information is passed in the
        ! first four elements only (ns = 1).
        do i=1,ns
          ibin       = e(i) / debin + 1.0
          imaxa(i)   = ibin
          ibin       = MIN0 (ibin, nbins)
          !YuP sgxnloc(i) = sgxn (4, iz(i), ind, ibin)
          !YuP[2022-12-15] Probably a BUG? Maybe sgxnloc(4)=...
          !YuP[2023-07-11] In other parts of zfreya, the usage is
          !sgxn(1:4,1:kz,1:kbe,1:ksge), where kbe=kb*ke,ksge=20
          if(ibin.gt.ksge) then
            WRITE(*,*)'subr.getsgxn(a): ibin,ksge=',ibin,ksge
            STOP 'subr.getsgxn ibin>ksge, Increase ksge' !YuP[2023-07-11]added
          endif
          sgxnloc(4) = sgxn(4, iz(i), ind, ibin) !YuP[2023-07-11]
        end do
        imax = maxaf (imaxa, 1, ns)
      else    !ns=1    
        ibin       = e(1) / debin + 1.0
        imax       = MAX0 (ibin, imax )
        ibin       = MIN0 (ibin, nbins)
        if(ibin.gt.ksge) then
           WRITE(*,*)'subr.getsgxn(b): ibin,ksge=',ibin,ksge
           STOP 'subr.getsgxn ibin>ksge, Increase ksge' !YuP[2023-07-11]added
        endif
        !YuP[2023-07-11] In other parts of zfreya, the usage is
        !sgxn(1:4,1:kz,1:kbe,1:ksge), where kbe=kb*ke,ksge=20
        sgxnloc(1) = sgxn(1, iz(1), ind, ibin) !here: getsgxn, ns=1
        sgxnloc(2) = sgxn(2, iz(1), ind, ibin) !here: getsgxn, ns=1
        sgxnloc(3) = sgxn(3, iz(1), ind, ibin) !here: getsgxn, ns=1
        sgxnloc(4) = sgxn(4, iz(1), ind, ibin) !here: getsgxn, ns=1
      end if
c      write(*,*) 'sgxn(4,22,3,2) = ',sgxn(4,22,3,2)
c      if(ie.eq.2) stop
c
      if (imax .gt. nbins) then
        emax = amaxaf (e, 1, ns)
        write (nout, 110)  nbins * debin, emax
        write (ncrt, 110)  nbins * debin, emax
        call STOP ('subroutine GETSGXN: max bin energy exceeded', 51)
      end if
c
 110  format (/
     . ' ERROR in GETSGXN: maximum rotational energy bin exceeded'     /
     . ' The highest calculated energy bin is now ', f10.2, ' keV/amu' /
     . ' but GETSGXN tried to look up a value of  ', f10.2, ' keV/amu' /
     . ' The FE_TK input parameter must be increased to overcome',
     . ' this problem!'                                                /
     . ' ONETWO will be terminated to avoid further problems.')
c
      return
c
      end subroutine getsgxn
c
c
      subroutine adassgxn (namep,namei,mb,mfm1,nprim,nimp,nion,atw,
     .                     ebkev,ebfac,ibion,nebin,vbeam,zne,zni,zte,
     .                     zti0,zzi,debin,sgxn,sgxnmi,atw_beam,ibstart)
c
      implicit  integer (i-n), real*8 (a-h, o-z)
CMPIINSERT_INCLUDE
c
c      character what_id*45
c      save      what_id
c      data      what_id/"@(#)cray321.f      12 Feb 98  General Atomics"/
c
c ----------------------------------------------------------------------
c
c  ADASSGXN calculates the effective neutral beam stopping cross sections
c  using the JET Atomic Data and Analysis Structure (ADAS). The cross
c  sections are returned in array sgxn for each beam, beam energy
c  component, and FREYA flux zone.
c
c  The plasma ions are assumed to be fully stripped. Only ion species
c  H, He, B, Be, C, O, N, and Ne are available from ADAS. Any other ion
c  will terminate the code. This can be improved later.
c
c  The routine was made to be as compatible as possible with the existing
c  code. A call is made to the original cross section package in order to
c  determine relative deposition fractions only. The HEXNB package is
c  totally avoided.
c
c  Reference:   Finkenthal, Ph.D. Thesis, UC-Berkeley, 1994
c
c  Created  :   06-jul-1995    by  D. Finkenthal
c ----------------------------------------------------------------------
c
c  Input:
c
c     nprim,nimp,nion
c     atw
c     ebkev(mb)      - full energy of mb-th neutral beamline
c                      (keV)
c     ebfac          - factor defining upper bound on energy bin
c                      range,  .gt. 1.0 (cqlinput: set fe_tk for ebfac)
c     ibion          - index of beam ion species
c                      (e.g. atwb = atw(ibion))
c                      if ibion = -1 beam is dt mixture
c     atw_beam         (use atw_beam for mass in this case)
c     mb             - number of beamlines modeled
c     mfm1           - number of flux zones minus one
c     nebin          - number of energy bins (rotation case only)
c                      (cqlinput: set ne_tk for nebin)
c     vbeam(ie,mb)   - speed of ie-th energy group of the mb-th
c                      beamline (cm/sec)
c     zne(mfm1)      - local electron density (cm**-3)
c     zni(mfm1,nion) - local density of nion-th ion species
c                      (cm**-3)
c     zte(mfm1)      - local electron temperature (KeV)
c     zti0(mfm1)     - local ion temperature (KeV)
c     zzi(mfm1,nion) - local average charge state of nion-th ion
c                           species
c     ONETWO stuff:
c     input from common /io/:
c          ncrt,nout
c     input from common /ions/:
c          namei, atw
c     input from common /numbrs/:
c          nprim,nimp,nion
c     END ONETWO stuff
c
c  Output:
c
c      sgxn(i,j,k,l)
c        i - mode index
c            = 1, fraction of reactions producing electrons;
c            = 2, fraction of reactions producing species 1 ion;
c            = 3, fraction of reactions producing species 2 ion;
c            = 4, total inverse mean free path;
c        j - FREYA zone index
c        k - beam index
c            k = 3*(ib-1) + ie, where ib is the beam index and ie
c                is the beam energy group index
c        l - index for relative energy.  bins are equispaced in
c            delta(energy) between 0 and max(ebkev(ib))*ebfac,
c            with bin width given by
c                   delta(energy) = ebmax*ebfac/nebin.
c            ebfac.ge.1.0 and nebin are user given namelist variables.
c      sgxnmi(ie,mb)
c         - minimum inverse mean free path for ie-th energy
c           group of mb-th beamline.  calculated for stationary
c           target case only.  otherwise, calculated for each
c           neutral trajectory in subroutine INJECT.
c      debin
c         - width of energy bins (keV/amu)
c           Used only for rotatation case.
c ----------------------------------------------------------------------
c
c       include 'params.inc'
      include 'param.h'
c
      character*8 namei(kimp), namep(kprim)   ! added for cql3d
      integer mb, mfm1, nion, nprim
      real*8 ebkev(kb),vbeam(ke,kb)
      real*8 zne(kz),zni(kz,kion),zte(kz),zti0(kz),zzi(kz,kion)
      real*8 sgxn(kcmp1,kz,kbe,ksge),sgxnmi(ke,kb)  ! stand alone code
c      real*8 sgxn(kcmp1,kz,ke,kb),sgxnmi(ke,kb)
c
      real*8 ebfac, debin, atw_beam, atw(kion)
      real*8 sgxeff(3), cnz(kz,20), zeffx(kz), izatom(kion)
      save init, izatom, atwb, izbm
      data init /0/
c
      do i=1, kz
        do k=1,20
          cnz(i,k) = 0.D0
        enddo
      enddo
c
      if (ibstart.eq.1) then 
!      do i=1,kz
!       do j=1,ke
!         do k=1,kb
!          sgxn(1,i,j,k)=0.D0
!          sgxn(2,i,j,k)=0.D0
!          sgxn(3,i,j,k)=0.D0
!          sgxn(4,i,j,k)=0.D0 !YuP: BUG? 
!               !See above declaration: real*8 sgxn(kcmp1,kz,kbe,ksge)
!         enddo
!       enddo
!      enddo
          sgxn=0.d0 !YuP[2022-12-15] replaced the above.
      endif
c
      do i=1,3
       sgxeff(i)=0.D0
      enddo
      
c
      if (init .eq. 0) then
c
c ----------------------------------------------------------------------
c determine atomic number of primary ions
c ----------------------------------------------------------------------
c
      do i=1,nprim
        izatom(i) = 1 ! for H,D,T
        if (trim(namep(i)).eq.'he'   .or. 
     +      trim(namep(i)).eq.'HE'   .or. 
     +      trim(namep(i)).eq.'He') izatom(i) = 2
      enddo
c
c ----------------------------------------------------------------------
c determine atomic number of impurity ions
c ----------------------------------------------------------------------
c
      if (nimp .eq. 0)  go to 3430
      do i=1,nimp
        k = nprim + i
        izatom(k) = 0
        if(trim(namei(i)).eq.'he' .or. 
     +     trim(namei(i)).eq.'HE' .or. 
     +     trim(namei(i)).eq.'He')  izatom(k) =  2
     
        if(trim(namei(i)).eq.'b' .or. 
     +     trim(namei(i)).eq.'B' )  izatom(k) =  5  ! YuP added [2015]
        
        if(trim(namei(i)).eq.'c' .or. 
     +     trim(namei(i)).eq.'C' )  izatom(k) =  6
        
        if(trim(namei(i)).eq.'o' .or. 
     +     trim(namei(i)).eq.'O' )  izatom(k) =  8
        
        if(trim(namei(i)).eq.'si' .or. 
     +     trim(namei(i)).eq.'SI' .or. 
     +     trim(namei(i)).eq.'Si')  izatom(k) = 14
        
        if(trim(namei(i)).eq.'ar' .or. 
     +     trim(namei(i)).eq.'AR' .or. 
     +     trim(namei(i)).eq.'Ar')  izatom(k) = 18
        
        if(trim(namei(i)).eq.'cr' .or. 
     +     trim(namei(i)).eq.'CR' .or. 
     +     trim(namei(i)).eq.'Cr')  izatom(k) = 24
        
        if(trim(namei(i)).eq.'fe' .or. 
     +     trim(namei(i)).eq.'FE' .or. 
     +     trim(namei(i)).eq.'Fe')  izatom(k) = 26
        
        if(trim(namei(i)).eq.'ni' .or. 
     +     trim(namei(i)).eq.'NI' .or. 
     +     trim(namei(i)).eq.'Ni')  izatom(k) = 28
        
        if(trim(namei(i)).eq.'kr' .or. 
     +     trim(namei(i)).eq.'KR' .or. 
     +     trim(namei(i)).eq.'Kr')  izatom(k) = 36
        
        if(trim(namei(i)).eq.'mo' .or. 
     +     trim(namei(i)).eq.'MO' .or. 
     +     trim(namei(i)).eq.'Mo')  izatom(k) = 42
        
        if(trim(namei(i)).eq.'w' .or. 
     +     trim(namei(i)).eq.'W' )  izatom(k) = 74
      enddo
c
c Get beam species
c
 3430 if (ibion .gt. 0) then
        atwb = atw(ibion)
        izbm = izatom(ibion)
      else
        atwb = atw_beam
        izbm = 1
      endif
c
c ----------------------------------------------------------------------
c... Check to make sure that the impurities requested are compatable
c    with ADAS (i.e., H, He, B, Be, C, O, N, or Ne). Terminate with
c    error if an invalid impurity is listed.
c ----------------------------------------------------------------------
c
      do k=1,nion
        if (izatom(k) .gt. 10) then
          write (ncrt, 1010)
          write (nout, 1010)
          call STOP ('subroutine ADASSGXN: unallowed impurity', 181)
        end if
 1010 format
     .   (' *** Execution Terminated:'                                 /
     .    '     The ADAS database only contains atomic cross-sections' /
     .    '     for fully-stripped H, He, B, Be, C, O, N, and Ne ions.'/
     .    '     You must restrict your choice of impurity species to'  /
     .    '     these ions.')
      end do
c
      init = 1
      endif    ! init
c
c ----------------------------------------------------------------------
c... Get original cross sections-Used to determine relative deposition
c    fractions only [YuP: does it refer to sgxn(1:3)?].
c    Total [YuP:sgxn(4)?] cross section is determined using ADAS [subr.adasqh6].
c ----------------------------------------------------------------------
c
      !write(*,'(a,1p3e11.2)') '   bef.nbsgold sgxnmi=',sgxnmi(1:ke,1)
      ![Evaluate old cross sections based on Freeman&Jones,
      ! just for comparison with the newer ADAS]:
      call nbsgold (mb,mfm1,nebin,nprim,nimp,nion,atw,ebkev,
     .              ebfac,ibion,vbeam,zne,zni,zte,zzi,
     .              debin,sgxn,sgxnmi,atw_beam,ibstart)
      !write(*,'(a,1p3e11.2)') '   aft.nbsgold sgxnmi=',sgxnmi(1:ke,1)
      do j=1,3
      write(*,'(a,4f8.5)')' adassgxn/aft.nbsgold: sgxn(1:4,1,ie)=',
     &     sgxn(1:4,1,j,1) !Note: sgxn(4,*) is recomputed by adasqh6().
      enddo
c
c ----------------------------------------------------------------------
c... Set up the cnz arrays (concentrations of plasma ions) and Zeffx
c    zni and zne are the (FREYA zone) densities of electron and ions:
c ----------------------------------------------------------------------
c
      cnz= 0.D0 !YuP[2022-12-20] Initialize ALL values to 0. 
      !(was cnz(i,k)=0 inside the k=1,nion loop below, 
      !which means - not for all k=1:10)  
      do i=1, mfm1
        do k=1, nion
          !cnz(i,k)=0.D0 !YuP[2022-12-20] BUG - not all k. See above.
          if (izatom(k) .eq.  1)  cnz(i, 1) = zni(i,k)/zne(i)
          if (izatom(k) .eq.  2)  cnz(i, 2) = zni(i,k)/zne(i)
          if (izatom(k) .eq.  4)  cnz(i, 4) = zni(i,k)/zne(i)
          if (izatom(k) .eq.  5)  cnz(i, 5) = zni(i,k)/zne(i)
          if (izatom(k) .eq.  6)  cnz(i, 6) = zni(i,k)/zne(i)
          if (izatom(k) .eq.  7)  cnz(i, 7) = zni(i,k)/zne(i)
          if (izatom(k) .eq.  8)  cnz(i, 8) = zni(i,k)/zne(i)
          if (izatom(k) .eq. 10)  cnz(i,10) = zni(i,k)/zne(i)
c          write(*,*) 'cnz = ',i,k,cnz(i,k)
        enddo
c
c The Zeff(i=1,...mfm1) array has been stored in zzi(i,nion+1)
        zeffx(i) = zzi(i,nion+1)
c
      enddo
c
c ----------------------------------------------------------------------
c     stationary plasma case
c ----------------------------------------------------------------------
c
      if (nebin .eq. 0) then
        ierr = 0
        do i=1,mfm1
          do ib=ibstart,mb
            tiev = 1.D3 * zti0(i)
            ecol = 1.D3 * ebkev(ib) / (atwb)
            call adasqh6 (tiev,ecol,izbm,0,zne(i),zeffx(i),
     .                    cnz(i,2),cnz(i,4),cnz(i,5),cnz(i,6),
     .                    cnz(i,7),cnz(i,8),cnz(i,10),
     .                    sgxeff(1:3),ierr) !sgxeff(1:3)==qrat(1:3)
            if (ierr .eq. 1) then
              call STOP ('subroutine ADASSGXN: problem #1', 183)
            end if
            do ie = 1,ke
              ind  = ke*(ib-1) + ie
              sgxn(4,i,ind,1) = zne(i)*sgxeff(ie)
!              write(*,'(a,2i4,1p3e11.2)') 
!     &         '   adassgxn: i,ie,sgxnmi,zne(i),sgxeff(ie)=',
!     &          i,ie,sgxnmi(ie,ib),zne(i),sgxeff(ie)
              sgxnmi(ie,ib)= MAX(sgxnmi(ie,ib),sgxn(4,i,ind,1))
            enddo !ie
          enddo !ib
        enddo ! i
        
        !For printout of cross-sections (fractions of total)
c  sgxn(i,j,k,l)
c  i - mode index
c    = 1, fraction of reactions producing electrons 
!         (impact e+neut -> 2e+i,  impact ion+neut -> ion+ion+e)
c    = 2, fraction of reactions producing species 1 ion
!         (CX   fast_neutral+ion -> FI+slow_neut)
c    = 3, fraction of reactions producing species 2 ion;
!         (CX   fast_neutral+ion -> FI+slow_neut)
c    = 4, total inverse mean free path (normalized above to include ne)
c  j - FREYA zone index (radial)
c  k - beam&energy index = ke*(ib-1) + ie
c  l - related to nebin.ne.0 (normally nebin=0, then l=1 only)
        
CMPIINSERT_IF_RANK_EQ_0     
        !Just a printout of Impact and CX rates, for each ib and ie 
        do ib= ibstart,mb
        do ie= 1,ke
           ind= ke*(ib-1) + ie
          WRITE(*,'(a,2i2,3f8.5)')
     &    ' adassgxn/aft.adasqh6: ib,ie,sgxn(1:3,ir=1,ind,1)=',
     &                            ib,ie,sgxn(1:3,1,ind,1)
        enddo !ie
        enddo !ib
CMPIINSERT_ENDIF_RANK
c
      else !nebin>0
c
c ----------------------------------------------------------------------
c     rotating plasma case
c ----------------------------------------------------------------------
c
        ebmax = 0.D0
        do ib=ibstart,mb
          ebmax = MAX (ebmax,ebkev(ib))
        end do
        ebmax = ebmax/atwb
        debin = ebmax*ebfac/dFLOAT(nebin) !YuP[2022-12-19] was FLOAT
c
        do i=1,mfm1
          tiev  = 1.D3*zti0(i)
          jreff = 0
          do j=1,nebin
            ebin = dFLOAT(j) * debin !YuP[2022-12-19] was FLOAT
            ecol =     1.D3 *  ebin
c
c... Only call ADAS if beam energy (ecol) is greater than 5 keV/amu.
c    Skip over the energy bins that are less than 5 keV/amu. These
c    low energy bins will be calculated using the old cross sections
c    scaled to the adas data at some reference energy.
c
            if (ecol .ge. 5000.0) then
              call adasqh6 (tiev,ecol,izbm,1,zne(i),zeffx(i),
     .                      cnz(i,2),cnz(i,4),cnz(i,5),cnz(i,6),
     .                      cnz(i,7),cnz(i,8),cnz(i,10),
     .                      sgxeff,ierr)
              if (ierr .eq. 1) then
                call STOP ('subroutine ADASSGXN: problem #2', 184)
              endif
c
c... Calculate a scaling factor from the first available (ge. 5.0)
c    ADAS bin energy This will be used to scale the old cross
c    sections to fit in with ADAS for the low energy bins.
c
              if (jreff .eq. 0) then
                jreff     = j
                sgxnscale = zne(i)*sgxeff(1)/sgxn(4,i,1,j)
              endif
              !YuP/commented do k=ke*ibstart,ke*mb
              do k= ke*(ibstart-1)+1, ke*mb
              !YuP[2018-01-24] Originally (one beam species), it was k=1,ke*mb
              !Maybe now it should be ke*(ibstart-1)+1 ?
              !Then when ibstart=1, k starts with 1, as before.
              !Note: mb=(ibstart-1)+nbeams1(kbsp) 
                sgxn(4,i,k,j) = zne(i)*sgxeff(1)
              enddo
c
            endif  ! if ecol
c
          enddo ! j-loop
c
c... Now scale the old cross sections to match the first available ADAS
c    datapoint for the energy bins below 5.0 keV/amu
c
          if (jreff .gt. 1) then
            do  j=1,jreff-1
              !YuP/commented do k=ke*ibstart,ke*mb
              do k= ke*(ibstart-1)+1, ke*mb
              !YuP[2018-01-24] Originally (one beam species), it was k=1,ke*mb
              !Maybe now it should be ke*(ibstart-1)+1 ?
              !Then when ibstart=1, k starts with 1, as before.
              !Note: mb=(ibstart-1)+nbeams1(kbsp) 
               sgold=sgxn(4,i,k,j)
               sgxn(4,i,k,j) = sgxn(4,i,k,j)*sgxnscale
             enddo
            enddo
          endif
c
        enddo  ! i-loop
      endif  ! if nebin
c
c      do ib=1,10
c       do j=1,kbe
c         write(*,'(2i3,2x,1p4e12.4,a12)') ib,j,sgxn(4,ib,j,1),
c     .        sgxn(4,ib,j,2),sgxn(4,ib,j,3),sgxn(4,ib,j,4),' sgxn'
c       enddo
c      enddo
c
      return
      end subroutine adassgxn
c
c
      subroutine adasqh6 (ti,ecol,bmz,iflag,ne,zeff,conche,
     .                    concbe,concb,concc,concn,conco,concne,
     .                    qrat,ierr)
c
c  Calculate and return the rate coefficient for beam stopping
c  This routine is a modified version of L.D. Horton's (JET)
c  QHIOCH6 routine used to access and evaluate the ADAS beam
c  stopping cross sections from ion-specific effective data files.
c
c   changes from QHIOCH6:
c      1) The need for the NAG library has been eliminated using
c         the spline routines SPLINE and SEVAL.
c      2) Only the full-energy component can be calculated by
c         setting iflag=1. This allows lower energies to be
c         read from the ion-specific files.
c
c                                  D.F. Finkenthal 6-JUL-95
c
c   changes from QHIOCH5:
c      1) modified to force rereading of input files when beam
c         species has changed from the last call (using ipass)
c
c                                  L.D. Horton    2 June 92
c
c   changes from QHIOCH4:
c      1) modified to accept beam species as input and to then
c         calculate the beam stopping for either hydrogen or
c         helium beams
c
c                                  L.D. Horton   16 August 91
c
c   changes from QHIOCH3:
c      1) incorporated Fritsch's new calculation for excitation by
c         Be4+ and He2+
c      2) improved calculation of Maxwellian averages in bundled-n
c         code
c      3) proper inclusion of beam energy dependence
c          - stopping rate is now read from a matrix on beam energy
c            and target density; only the temperature dependence is
c            done separately
c      4) included boron, nitrogen and neon as input concentrations
c          - the code skips all zero concentrations
c
c                                  L.D. Horton   31 July 91
c
c   also:  back to Wilhelm's 3 energies-at-a-time so that all spline
c fits can be done at once. Only if the beam energy has changed by
c more than 1% will the density splines be redone.  Since only one
c energy is used per bank, this means that the spline will be done
c only twice per call of ATTS4.
c
c                                  L.D. Horton   14 August 91
c
c ti        : REAL   : ion temperature in eV
c ecol      : REAL   : collision (=beam) energy in eV/amu
c bmz       : INTEGER: beam nuclear charge
c iflag     : INTEGER: flag for full energy calculation only
c ne        : REAL   : electron density in m**-3
c conche    : REAL   : relative Helium concentration   ( 0 < CHE < 1)
c concbe    : REAL   : relative Beryllium concentration
c concb     : REAL   : relative Boron concentration
c concc     : REAL   : relative Carbon concentration
c concn     : REAL   : relative Nitrogen concentration
c conco     : REAL   : relative Oxygen concentration
c concne    : REAL   : relative Neon concentration
c qrat(3)   : REAL   : requested cross section m**2 for full, half,
c                      and third energy beam components
c
c
c      USE param
c      USE io 
c      USE ext_prog_info, only : nchars_12,onetwo_xsct
c
      implicit none ! integer (i-n), real*8 (a-h, o-z)
c      include 'params.inc'
       include 'param.h'
c      include 'io.i'
CMPIINSERT_INCLUDE

c
c ipass : file read switch.  Reread files if beam species has changed
c
      integer    ipass, nchars_12
      character*256 code_xsct
      character  dsn(8,2)*35
      data       ipass/0/
      data       dsn  / 'data/adas/h_h1.dat'  ,
     .                  'data/adas/h_he2.dat' ,
     .                  'data/adas/h_be4.dat' ,
     .                  'data/adas/h_b5.dat'  ,
     .                  'data/adas/h_c6.dat'  ,
     .                  'data/adas/h_n7.dat'  ,
     .                  'data/adas/h_o8.dat'  ,
     .                  'data/adas/h_ne10.dat',
     .                  'data/adas/he_h1.dat' ,
     .                  'data/adas/he_he2.dat',
     .                  'data/adas/he_be4.dat',
     .                  'data/adas/he_b5.dat' ,
     .                  'data/adas/he_c6.dat' ,
     .                  'data/adas/he_n7.dat' ,
     .                  'data/adas/he_o8.dat' ,
     .                  'data/adas/he_ne10.dat'/
c
c Physics Constants
c
      real*8 amu, eV
      parameter (amu = 1.6605D-24)
      parameter (eV  = 1.6022D-12)
c
c Local variables
c
c      integer    bmz, iflag, nebeam
      integer    bmz, iflag
      integer,save :: nebeam
      real*8     ti, ecol, ne, qrat(3)
      real*8 zeff  !IN
      real*8 zeff8 !local
      integer ncrt,nout,ierror,nunadas !local
      integer LENGTH ! integer function
      real*8     conche, concbe, concb, concc, concn, conco, concne
      integer    nsp, maxe, maxn, maxt, ierr
      parameter (nsp = 8) ! 8 different ion species available
!YuP/was      parameter (maxe=15, maxn=10, maxt=10) !Grids: energy,density,temperature
      parameter(maxe=13, maxn=10, maxt=9) !Grids: energy,density,temperature
      !From printout:
      ! ADASQH6: neb(isp)=            13
      ! ADASQH6: ndens(isp)=          10
      ! ADASQH6: ntemp(isp)=           9
      integer    isp, z(nsp), neb(nsp), ndens(nsp), ntemp(nsp), i, j, k
      real*8     eb(maxe,nsp), dens(maxn,nsp), temp(maxt,nsp)
      real*8     tref(nsp), ebref(nsp), denref(nsp), svref(nsp)
      real*8     sven(maxe,maxn,nsp), svt(maxt,nsp), seval
      character  line*80
      data       z /1, 2, 4, 5, 6, 7, 8, 10/
c
c      real*8     ti8, ecol8, ne8, qrat8(3)
      real*8     ti8, ne8, qrat8(3)
      real*8,    save  :: ecol8
      real*8     conc(nsp)
c
      integer ifail !YuP: Not really used
      real*8 be(maxe,maxn,nsp),ce(maxe,maxn,nsp),de(maxe,maxn,nsp)
      real*8 bt(maxt,nsp),ct(maxt,nsp),dt(maxt,nsp)
      real*8 bn(maxn,nsp,3),cn(maxn,nsp,3),dn(maxn,nsp,3)
      real*8 svintn(maxn,nsp,3),svintt,svtot(nsp),svtcor(nsp)
c
      real*8 zeffm1, vbeam
      save neb, ndens, ntemp !(nsp) Grids in ADAS tables
      save z, svref, tref, eb, dens, sven
      save ebref, denref, temp, svt
      save svintn !(maxn,nsp,3)  YuP[2022-12-30] added
      
      save be,ce,de !YuP[2022-12] added: save spline coeffs
      save bt,ct,dt !YuP[2022-12] added: save spline coeffs
      save bn,cn,dn !YuP[2022-12] added: save spline coeffs
c

cBH171118      code_xsct is the name of directory where ADAS directory
cBH171118      data/ is to be found. We first choose to either put this
cBH171118      directory in the local execution directory, or put a
cBH171118      link to it therein. A copy of adas_dir data comes with
cBH171118      the code distribution.
cBH171118      Alternative, cql3d will search /usr/local/ for adas_dir.
      code_xsct="./adas_dir/"
      ierr    = 0
      qrat(1) = 0.d0
      qrat(2) = 0.d0
      qrat(3) = 0.d0
      ti8     = ti
      zeff8   = zeff
      ne8     = ne * 1.0D-13
****  conc(1) = conch
      conc(2) = conche
      conc(3) = concbe
      conc(4) = concb
      conc(5) = concc
      conc(6) = concn
      conc(7) = conco
      conc(8) = concne
      nchars_12 = LENGTH(code_xsct)

      svtcor=0.d0 !YuP[2022-12] added initialization. (local array)
      svtot= 0.d0 !YuP[2022-12] added initialization. (local array)
c
c open and read input file only once
c ** need to save data

c
      ncrt=6 !YuP[2018-01-23] ncrt was not defined here
      nout=6 !YuP[2018-01-23] nout was not defined here
      !-----------
      !ipass=0 !TEST YuP[2022-11-23] - call ADAS anyway (at next freya call)
      !Note: bmz==izbm==izatom(ibion)
      !----------
      if (ipass .ne. bmz) then !YuP: This part is only called once, to read ADAS

      !OUTPUT from spline_12() / INPUT for func.seval() :
      be=0.d0 !YuP[2022-12] added initialization.
      ce=0.d0 !YuP[2022-12] added initialization.
      de=0.d0 !YuP[2022-12] added initialization.
      bt=0.d0 !YuP[2022-12] added initialization.
      ct=0.d0 !YuP[2022-12] added initialization.
      dt=0.d0 !YuP[2022-12] added initialization.
      bn=0.d0 !YuP[2022-12] added initialization.
      cn=0.d0 !YuP[2022-12] added initialization.
      dn=0.d0 !YuP[2022-12] added initialization.     

CMPIINSERT_IF_RANK_EQ_0
        write (ncrt, 1100) 
        write (nout, 1100)
CMPIINSERT_ENDIF_RANK
c
        ecol8 = ecol !saved
c
        nunadas=10001 !YuP/added: any number (except 6) within integer*4 range
        
        do isp=1,nsp
          !call getioun(nunadas,nunadas) !YuP[2022-12]: a dummy subroutine?
          print *,'file =',code_xsct(1:nchars_12)//dsn(isp,bmz) !jmp.den
          open (unit = nunadas,
     .       file = code_xsct(1:nchars_12)//dsn(isp,bmz),status='OLD',
     .       action='read',iostat=ierror)
          write(*,*)' isp=',isp,' ierror=',ierror, ' nunadas=',nunadas
          if (ierror.ne.0) then
             !call getioun(nunadas,nunadas) !YuP: a dummy subroutine?
             print *,'file = ','/usr/local/adas_dir/'//dsn(isp,bmz) !jmp.den
             open (unit = nunadas,
     .       file='/usr/local/adas_dir/'//dsn(isp,bmz),status='OLD',
     .       action='read',iostat=ierror)
             if (ierror.ne.0) then
                WRITE(*,*)
                WRITE(*,*) 'Error finding adas_dir: It is neither in'
                WRITE(*,*) 'the execution directory, or in /usr/local .'
                WRITE(*,*) 'Refer to zfreya.f for more information'
                stop
             endif
          endif
          read (nunadas,  1000) z(isp),svref(isp)
          read (nunadas, '(a)') line
          read (nunadas,  1001) neb(isp),ndens(isp),tref(isp)
          read (nunadas, '(a)') line
          read (nunadas,  1002) (eb(j,isp),j=1,neb(isp))
          read (nunadas,  1002) (dens(k,isp),k=1,ndens(isp))
          read (nunadas, '(a)') line
          do k=1,ndens(isp)
            read (nunadas, 1002) (sven(j,k,isp),j=1,neb(isp))
          end do
          read  (nunadas, '(a)') line
          read  (nunadas,  1003) ntemp(isp),ebref(isp),denref(isp)
          read  (nunadas, '(a)') line
          read  (nunadas,  1002) (temp(j,isp),j=1,ntemp(isp))
          read  (nunadas, '(a)') line
          read  (nunadas,  1002) (svt(j,isp),j=1,ntemp(isp))
          call giveupus_cql3d(nunadas)
          close (nunadas)
c
          write(*,*)'  ADASQH6: neb(isp)=  ',neb(isp) !should not exceed maxe
          write(*,*)'  ADASQH6: ndens(isp)=',ndens(isp) !should not exceed maxn
          write(*,*)'  ADASQH6: ntemp(isp)=',ntemp(isp) !should not exceed maxt
          if(neb(isp).gt.maxe)then !YuP[2022-12]added this check:
            WRITE(*,*)'  ADASQH6: neb(isp)>maxe   Increase maxe'
            STOP
          endif
          if(ndens(isp).gt.maxn)then !YuP[2022-12]added this check:
            WRITE(*,*)'  ADASQH6: ndens(isp)>maxn   Increase maxn'
            STOP
          endif
          if(ntemp(isp).gt.maxt)then !YuP[2022-12]added this check:
            WRITE(*,*)'  ADASQH6: ntemp(isp)>maxt   Increase maxt'
            STOP
          endif
          
          do k = 1, ndens(isp)
            dens(k,isp) = dens(k,isp) * 1.0D-13
          enddo
c
c spline the data on energy and temperature
c
          do k=1,ndens(isp)
            ifail = 0 !YuP: There is no ifail flag in spline_12 ???
            call spline_12 (neb(isp),eb(1,isp),sven(1,k,isp),
     .                   be(1,k,isp),ce(1,k,isp),de(1,k,isp))
            !OUT: be(maxe,maxn,nsp),ce(maxe,maxn,nsp),de(maxe,maxn,nsp)
            ![ b,c,d spline coeffs for energy grid eb(1:neb),
            !  saved for each species 'isp' and each k-grid point ] 
            if (ifail .ne. 0) then
              write (6, '(a)')  ' spline error #1 in ADASQH6'
              ierr = 1
              return
            endif
          enddo
c
          ifail = 0 !YuP: There is no ifail flag in spline_12 ???
          call spline_12 (ntemp(isp),temp(1,isp),svt(1,isp),
     .                 bt(1,isp),ct(1,isp),dt(1,isp))
            !OUT: bt(maxt,nsp),ct(maxt,nsp),dt(maxt,nsp)
            ![ b,c,d spline coeffs for T-grid temp(1:ntemp),
            !  saved for each species 'isp' ] 
          if (ifail .ne. 0) then
            write (6, '(a)')  ' spline error #2 in ADASQH6'
            ierr = 1
            return
          endif
c
c Determine if only the full energy component is requested
c Default is that all three beam energy components are to be determined
c Only the full energy component is interesting for He beams
c
          nebeam = 3
          if (iflag .gt. 0)  nebeam = 1
          if (  bmz .eq. 2)  nebeam = 1
c
c spline on density for each requested energy component (1 or all 3)
c
          do i=1,nebeam
            do k=1,ndens(isp)
              svintn(k,isp,i) = seval(neb(isp),ecol8/i,eb(1,isp),
     .             sven(1,k,isp),be(1,k,isp),ce(1,k,isp),de(1,k,isp))
            enddo
c
            ifail = 0 !YuP: There is no ifail flag in spline_12 ???
            call spline_12(ndens(isp),dens(1,isp),svintn(1,isp,i),
     .                  bn(1,isp,i),cn(1,isp,i),dn(1,isp,i))
            !OUT: bn(maxn,nsp,3),cn(maxn,nsp,3),dn(maxn,nsp,3)
            ![ b,c,d spline coeffs for density-grid dens(1:ndens),
            !  saved for each species 'isp' and each energy point 'i'] 
            if (ifail .ne. 0) then
              write (6, '(a)')  ' spline error #3 in ADASQH6'
              ierr = 1
              return
            endif
          enddo ! i (energy grid)
        enddo !isp
c
 1000   format (i5, 8x, d9.3)
 1001   format (2i5, 7x, d9.3)
 1002   format (8(1x, d9.3) / 8(1x, d9.3))
 1003   format (i5, 7x, d9.3, 7x, d9.3)
 1100   format (/
     . ' Using ADAS, the effective beam stopping cross sections:' /
     . ' ***** Opening and Reading the Atomic Data Tables *****'  /)
c
        ipass = bmz !YuP: at next call to freya, this portion will be skipped.
c
      else ! ipass
c
c  redo density splines only if beam energy has changed by more than 1%
c
        if (ABS (ecol8-ecol) / ecol8 .gt. 0.01) then
          write(*,*)'  ADASQH6: Recalc. density spline coeffs bn,cn,dn'
          do isp=1,nsp
            ecol8 = ecol
            do i=1,nebeam
              do k=1,ndens(isp)
                svintn(k,isp,i) = seval(neb(isp),ecol8/i,eb(1,isp),
     .                sven(1,k,isp),be(1,k,isp),ce(1,k,isp),de(1,k,isp))
              enddo
              ifail = 0 !YuP: There is no ifail flag in spline_12 ???
              call spline_12 (ndens(isp),dens(1,isp),svintn(1,isp,i),
     .                     bn(1,isp,i),cn(1,isp,i),dn(1,isp,i))
              if (ifail .ne. 0) then
                write (6, '(a)')  ' spline error #4 in ADASQH6'
                ierr = 1
                return
              endif
            enddo
          enddo
        endif
        
      endif ! ipass

c !YuP[2022-12] Moved conc()-related part in front of the rest.
c scale the input concentrations to match the required zeff
c
      zeffm1 = 0.d0
      do isp=2,nsp
         zeffm1 = zeffm1 +dfloat(z(isp)*(z(isp)-1))*conc(isp)
      enddo
      
      if (zeffm1 .gt. 1.0D-5) then
        do isp=2,nsp
           conc(isp) = (zeff8-1.0) / zeffm1 * conc(isp)
        enddo
      endif
      
      conc(1) = 1.d0
      do isp=2,nsp
        conc(1) = conc(1) - dfloat(z(isp))*conc(isp)
      enddo

c
c calculate correction to requested temperature
c
      do isp=1,nsp
        if(conc(isp).gt.0.d0)then !YuP[2022-12-20] added
        if (ti8 .le. temp(1,isp)) then
          svtcor(isp) = svt(1,isp)/svref(isp)
!          write(*,'(a,i3,1p2e11.2)')
!     &    '     adasqh6_a: isp,svt(1,isp),svref(isp)=',
!     &                     isp,svt(1,isp),svref(isp)
        else
          svintt      = seval(ntemp(isp),ti8,temp(1,isp),
     .                  svt(1,isp),bt(1,isp),ct(1,isp),dt(1,isp))
          svtcor(isp) = svintt/svref(isp) ! usually ~1.0
!          write(*,'(a,i3,1p2e11.2)')
!     &    '     adasqh6_b: isp,svintt,svref(isp)=',
!     &                     isp,svintt,svref(isp)
        endif
        endif !(conc(isp).gt.0.d0) !YuP[2022-12-20] added
      enddo !isp
!c
!c scale the input concentrations to match the required zeff
!c
!      zeffm1 = 0.d0
!      do isp=2,nsp
!        if(conc(isp).gt.0.d0)then !YuP[2022-12-20] added
!          zeffm1 = zeffm1 +dfloat(z(isp)*(z(isp)-1))*conc(isp)
!        endif !(conc(isp).gt.0.d0) !YuP[2022-12-20] added
!      enddo
!      
!      if (zeffm1 .gt. 1.0D-5) then
!        do isp=2,nsp
!           conc(isp) = (zeff8-1.0) / zeffm1 * conc(isp)
!        enddo
!      endif
!      
!      conc(1) = 1.d0
!      do isp=2,nsp
!        conc(1) = conc(1) - dfloat(z(isp))*conc(isp)
!      enddo
c
c evaluate at three energy components
c
      do i=1,nebeam
c
c interpolate to requested density
c
        do isp=1,nsp
          if(conc(isp).gt.0.d0)then !YuP[2022-12-20] added:
           !skip species that give no contribution.
          if (ne8 .le. dens(1,isp)) then
            svtot(isp) = seval(ndens(isp),dens(1,isp),dens(1,isp),
     .            svintn(1,isp,i),bn(1,isp,i),cn(1,isp,i),dn(1,isp,i))
          else
            svtot(isp) = seval(ndens(isp),ne8,dens(1,isp),
     .            svintn(1,isp,i),bn(1,isp,i),cn(1,isp,i),dn(1,isp,i))
          endif
          endif !(conc(isp).gt.0.d0) !YuP[2022-12-20] added
        enddo
c
c  construct the total stopping cross section
c
        qrat8(i) = 0.d0
        do isp=1,nsp
          if(conc(isp).gt. 0.d0) then !YuP[2022-12-20] added
           !skip species that give no contribution.
           qrat8(i)= qrat8(i) 
     &              +svtot(isp)*svtcor(isp)*dfloat(z(isp))*conc(isp)
!           write(*,'(a,i3,1p2e11.2)')
!     &     '     adasqh6: isp,svtot(isp),svtcor(isp)=',
!     &                    isp,svtot(isp),svtcor(isp)
          endif !(conc(isp).gt.0.d0) !YuP[2022-12-20] added
        enddo
c
c  divide by the beam speed to get a cross section and convert to m**2
c
        vbeam   = SQRT (2.0 * ecol8 / i * ev / amu)
        qrat(i) = qrat8(i) / vbeam
        !write(*,'(a,i3,1p2e11.2)')  '     adasqh6: i,qrat8(i),vbeam=',
        !&                                             i,qrat8(i),vbeam
      enddo !i=1,nebeam
c
      return
      end subroutine adasqh6
c
c
      subroutine nbsgold (mb,mfm1,nebin,nprim,nimp,nion,atw,ebkev,
     .                    ebfac,ibion,vbeam,zne,zni,zte,zzi,debin,
     .                    sgxn,sgxnmi,atw_beam,ibstart)
c
c
c ----------------------------------------------------------------------
c
c     This subroutine calculates the neutral beam attenuation array sgxn
c     using the old cross sections based on Freeman & Jones (1972).
c     No excited state effects are included. These cross sections have
c     been found to be outdated and are not to be used except for purposes
c     of comparison to the newer ADAS data.
c
c     Created:     12-JUL-1995     Daniel Finkenthal
c
c     input:
c
c          ebkev(mb)      - maximum energy of mb-th neutral beamline
c                           (keV)
c          ebfac          - factor defining upper bound on energy bin
c                           range,  > 1.0 (cqlinput: set fe_tk for ebfac)
c          ibion          - index of beam ion species
c                           (e.g., atwb = atw(ibion))
c          mb             - number of beamlines modeled
c          mfm1           - number of flux zones minus one
c          nebin          - number of energy bins (rotation case only)
c                           (cqlinput: set ne_tk for nebin)
c          vbeam(ie,mb)   - speed of ie-th energy group of the mb-th
c                           beamline (cm/sec)
c          zne(mfm1)      - local electron density (cm**-3)
c          zni(mfm1,nion) - local density of nion-th ion species
c                           (cm**-3)
c          zzi(mfm1,nion) - local average charge state of nion-th ion
c                           species
c     input from common /io/:
c          ncrt,nout,nouthx,ncorin
c     input from common /ions/:
c          namei, atw
c     input from common /numbrs/:
c          nprim,nimp,nion
c
c     output:
c          sgxn(i,j,k,l)
c               i - mode index
c                   = 1, fraction of reactions producing electrons;
c                   = 2, fraction of reactions producing species 1 ion;
c                   = 3, fraction of reactions producing species 2 ion;
c                   = 4, total inverse mean free path;
c               j - FREYA zone index
c               k - beam index
c                   k = 3*(ib-1) + ie, where ib is the beam index and ie
c                                      is the beam energy group index
c               l - index for relative energy.  bins are equispaced in
c                   delta(energy) between 0 and max(ebkev(ib))*ebfac,
c                   with bin width given by
c                             delta(energy) = ebmax*ebfac/nebin.
c                   ebfac .ge. 1.0 and nebin are user supplied namelist
c                   variables.
c          sgxnmi(ie,mb)
c                 - minimum inverse mean free path for ie-th energy
c                   group of mb-th beamline.  calculated for stationary
c                   target case only.  otherwise, calculated for each
c                   neutral trajectory in subroutine INJECT.
c          debin
c                 - width of energy bins (keV/amu)
c ----------------------------------------------------------------------
c
c 
      implicit  integer (i-n), real*8 (a-h, o-z)
c      include 'params.inc'   ! for stand alone code
      include 'param.h'
c
      integer mb, mfm1, ibion, nebin, nprim, nimp, nion
      real*8 ebfac,debin,atw(kion),ebkev(kb),vbeam(ke,kb)
      real*8 zne(kz),zni(kz,kion),zte(kz),zzi(kz,kion)
      real*8 sgxn(kcmp1,kz,kbe,ksge),sgxnmi(ke,kb)  ! stand alone code
      real*8 sgxne(kbe)
c      real*8 sgxn(kcmp1,kz,ke,kb),sgxnmi(ke,kb)
c      real*8 sgxne(ke)
c
      if (ibstart.eq.1) then
        do ib=1,kb   !YuP[07-2016] Bug: was 1,ke
        do ie=1,ke !YuP[07-2016] Bug: was 1,kb
          sgxnmi(ie,ib) = 0.D0
        enddo
        enddo
c
!      do i=1,kz
!       do j=1,ke
!         do k=1,kb
!          sgxn(1,i,j,k)=0.D0
!          sgxn(2,i,j,k)=0.D0
!          sgxn(3,i,j,k)=0.D0
!          sgxn(4,i,j,k)=0.D0 !YuP[2022-12-15]: BUG? 
!          !See above declaration: real*8 sgxn(kcmp1,kz,kbe,ksge)
!        enddo
!       enddo
!      enddo
        sgxn=0.d0 !YuP[2022-12-15] replaced the above.
      endif  !On ibstart.eq.1
c
c ----------------------------------------------------------------------
c stationary plasma case
c ----------------------------------------------------------------------
c
      if (nebin .eq. 0) then
        do 220 ib=ibstart,mb
        do 220 ie=1,ke
        sgxnmi(ie,ib) = 0.0
        ind  = ke*(ib-1) + ie
        eova = 1.0e3*ebkev(ib)/(dFLOAT(ie)*atw_beam) !YuP[2022-12-19] was FLOAT
        vbin = vbeam(ie,ib)
        do 220 i=1,mfm1
        teev = 1.0e3 * zte(i)
        sgxne(ind) = fsgxne(vbin,teev,zne(i))
        sgxn (1,i,ind,1) = 0.0
        do k=1,nion
          sgxn(1,i,ind,1) = sgxn(1,i,ind,1)
     .                    + fsgxni(atw(k),eova,zni(i,k),zzi(i,k))
          if ((k .le. nprim) .and. (k .le. 2.0))
     .      sgxn(k+1,i,ind,1) = fsgxncx(atw(k),eova,zni(i,k))
        end do
        sgxn(1,i,ind,1) = sgxn(1,i,ind,1) + sgxne(ind)
        sgxn(4,i,ind,1) = sgxn(1,i,ind,1) + sgxn(2,i,ind,1)
     .                  + sgxn(3,i,ind,1)
        sgxn(1,i,ind,1) = sgxn(1,i,ind,1)/sgxn(4,i,ind,1)
        sgxn(2,i,ind,1) = sgxn(2,i,ind,1)/sgxn(4,i,ind,1)
        sgxn(3,i,ind,1) = sgxn(3,i,ind,1)/sgxn(4,i,ind,1)
        sgxnmi(ie,ib) = MAX (sgxnmi(ie,ib),sgxn(4,i,ind,1))
  220   continue
        do ib=ibstart,mb
          do ie=1,ke
            sgxnmi(ie,ib) = 1.0 / sgxnmi(ie,ib)
          end do
        end do
        
      else !nebin>0
c
c ----------------------------------------------------------------------
c rotating plasma case
c ----------------------------------------------------------------------
c
        ebmax = 0.0
        do ib=ibstart,mb
           ebmax = MAX (ebmax,ebkev(ib))
        end do
        ebmax = ebmax/atw_beam
        debin = ebmax*ebfac/dFLOAT(nebin) !YuP[2022-12-19] was FLOAT
c
        do 340 i=1,mfm1
        teev = 1.0e3*zte(i)
        
c       electron impact ionization independent of rotation speed
        do 320 ib=ibstart,mb
        do 320 ie=1,ke
        ind=ke*(ib-1) + ie
        sgxne(ind) = fsgxne(vbeam(ie,ib),teev,zne(i))
  320   continue
        !Here ind= ke*(mb-1) + ke
  
        do 340 j=1,nebin
        ebin = dFLOAT(j)*debin !YuP[2022-12-19] was FLOAT
        eova = 1.0e3*ebin
        sgxn(1,i,1,j) = 0.0
        do 330 k=1,nion
        sgxn(1,i,1,j) = sgxn(1,i,1,j)
     .                + fsgxni(atw(k),eova,zni(i,k),zzi(i,k))
        if ((k .le. nprim) .and. (k .le. 2.0))
     .    sgxn(k+1,i,1,j) = fsgxncx(atw(k),eova,zni(i,k))
  330   continue

cBH171014: Use of ind below is strange.  It has only been set in 
cBH171014: above do 320 loop, with final value ind=ke*(mb-1)+ke.
cBH171014: It's initial value is ke*(ibstart-1)+1.
cBH171014: OK, I'll take this as final value in following loop.

cBH171014      do 340 k=ind,1,-1
        do 340 k=ind,ke*(ibstart-1)+1,-1  !ind=ke*(ib-1)+ie,beam energy index
          sgxn(1,i,k,j) = sgxn(1,i,1,j) + sgxne(k)
          sgxn(4,i,k,j) = sgxn(1,i,k,j) + sgxn(2,i,1,j) + sgxn(3,i,1,j)
          sgxn(1,i,k,j) = sgxn(1,i,k,j)/sgxn(4,i,k,j)
          sgxn(2,i,k,j) = sgxn(2,i,1,j)/sgxn(4,i,k,j)
          sgxn(3,i,k,j) = sgxn(3,i,1,j)/sgxn(4,i,k,j)
  340   continue !i=1,mfm1 ; j=1,nebin ; k=ind,ke*(ibstart-1)+1,-1
        !YuP: Same label for different loops - ok?
        
      endif !nebin
c
      return
      end subroutine nbsgold
c
c
      real*8  function AMAXAF (array, first, last)
c
c --- replacement for this LIBMATH function in UNICOS ------------------
c
      implicit none

      character what_id*45
      save      what_id
      data      what_id/"@(#)portlib.f      17 Nov 98  General Atomics"/
c
      integer   first, last, index
      real*8    array(last), maximum
c
      maximum = array(first)
c
      do index=first,last
        if (array(index) .gt. maximum)  maximum = array(index)
      end do
c
      AMAXAF = maximum
      return
c
      end
c
c
      integer function MAXAF (array, first, last)
c
c --- replacement for this LIBMATH function in UNICOS ------------------
c
      implicit none
c
      integer   first, last, index
      integer   array(last), maximum
c
      maximum = array(first)
c
      do index=first,last
        if (array(index) .gt. maximum)  maximum = array(index)
      end do
c
      MAXAF = maximum
      return
c
      end
c
c
      integer function LENGTH (string)
c
c --- return trimmed (no trailing spaces or tabs) length of a string ---
c
      implicit none
c
      character  last*1, string*(*)
c
      LENGTH = LEN (string)
      if (LENGTH .ne. 0) then
        last = string(LENGTH:LENGTH)
        do while (last .eq. ' ' .or. last .eq. '        ')
          LENGTH = LENGTH - 1
          if (LENGTH .ne. 0) then
            last = string(LENGTH:LENGTH)
          else
            last = '#'
          end if
        end do
      end if
      return
c
      end
c
      subroutine giveupus_cql3d(unitno)
      !YuP[2017] renamed to avoid conflicts with TRANSP
c dummy replacement for Basis's giveupus, which gives up io unit-no. unitno.
      integer unitno
      return
      end
c
c
      subroutine STOP (message, status)
c
c --- print specified message and then exit with the specified status --
c
      implicit none
c
      integer   status
      character message*(*)
c
      if (status .eq. 0) then
        write (*, '(/ '' STOP in '', a /)')
     .  message
      else
        write (*, '(/ '' STOP in '', a / '' EXIT status is'', i4 /)')
     .  message, status
      end if
      call EXIT (status)
c
      end
c======================================================================

      real*8 function seval (n, u, x, y, b, c, d)
      !YuP: Only used by subr. adasqh6().
      !Should be called after spline_12(), 
      !to get the b, c, d coeffs.
c
      implicit  integer (i-n), real*8 (a-h, o-z)
c.......................................................................
c      include 'fileiou.inc'
c      BH: explicitly including:
c-----Include file, FILEIOU.INC, 03/01/92
c-----This file includes the unit numbers of the different I/O files
c-----for the NFREYA project, as well as the title:

      integer ntty, nin, nout, nmhd, ngrf
      common/iou/ntty, nin, nout, nmhd, ngrf
      character*80 title
      common/titl/title
c.......................................................................
c
      integer n
      real*8 u, x(n), y(n), b(n), c(n), d(n)
c
c this subroutine evaluates the cubic spline function
c
c    seval = y(i) + b(i)*(u-x(i)) + c(i)*(u-x(i))**2 + d(i)*(u-x(i))**3
c
c    where  x(i) < u < x(i+1), using Horner's rule
c
c  if  u .lt. x(1)  then  i = 1  is used.
c  if  u .ge. x(n)  then  i = n  is used.

c  ---------------------------HSJ Modification 1/30/98------------------
c  The above two rules are not acceptible in the context in which
c  this routine is used in the ONETWO code. (actually they are not
c  acceptable in any context in my opinion.
c  Interpolating outside the cubic spline fit is totally bogus.)
c  I have changed the rules to read  
c   if u .gt. x(n) then use Y(n) as the most reasonable
c   approximation if you dont actually want to stop the code.
c   similarly if u .lt. x(1) then use y(1) as the returned value.
c  using the first or last point may not be much better in some circumstances
c  but at least we will get physically relevant values !!!!!!!!!!!HSJ
c  Note that the switch extend_seval must be set to 1 to get this
c  behavior. Otherwise an error stop is taken when trying to interpoalte
c  outside the tables.
c -----------------------------------------------------------------------
c
c  input..
c
c    n     = the number of data points
c    u     = the abscissa at which the spline is to be evaluated
c    x,y   = the arrays of data abscissas and ordinates
c    b,c,d = arrays of spline coefficients computed by subr.spline_12()
c
c  if  u  is not in the same interval as the previous call, then a
c  binary search is performed to determine the proper interval.
c
      integer i, j, k
      real*8  dx
      integer extend_seval
      data    i/1/, extend_seval/1/ ! YuP[07-2016] changed extend_seval from 0 to 1
      !YuP: Had problem with extend_seval=0 in mirror machine runs:
      ! Code quits with a message:
      !Subroutine Seval,a spline fit evaluater,
      !has detected that out of bounds interpolation
      !is occuring. The value at which the cubic spline
      !is to be evaluated is     4.16666667E+03
      !the interpolating table extends from     5.00000000E+03 to     1.00000000E+06
      !You can set extend_seval=1 in the first namelist
      !in inone if you want to ignore this problem
      !subroutine SEVAL: Bad Interpolation
c   
c
c  added  1/29/98  HSJ
c
      if (u .lt. x(1)) then
         if(extend_seval .eq. 1)then
           seval=y(1) !It means: if u is to the left of lower boundary,
           return     ! use data from {x(1),y(1)} point in ADAS table.
         else
           write(*,100)u,x(1),x(n)
            write(nout,100)u,x(1),x(n)
c           call STOP('subroutine SEVAL: Bad Interpolation', 1226)
           write(nout,*)'subroutine SEVAL: Bad Interpolation'
           STOP
         endif
      else if(u .gt. x(n)) then
         if(extend_seval .eq. 1)then
           seval=y(n)
           return
         else
           write(*,100)u,x(1),x(n)
            write(nout,100)u,x(1),x(n)
c           call STOP('subroutine SEVAL: Bad Interpolation', 1226)
           write(nout,*)'subroutine SEVAL: Bad Interpolation'
           STOP
         endif
      endif
c
      if (i .ge. n)  i = 1
      if (u .lt. x(i))  go to 10
      if (u .le. x(i+1))  go to 30
c
c  binary search
c

  10  i = 1
      j = n+1
  20  k = (i+j)/2
      if (u .lt. x(k))  j = k
      if (u .ge. x(k))  i = k
      if (j .gt. i+1 )  go to 20
c
c  evaluate spline
c
   30 dx = u - x(i)
      seval = y(i) + dx*(b(i) + dx*(c(i) + dx*d(i)))
      return
c
 100  format('Subroutine Seval,a spline fit evaluater,',/,
     .       ' has detected that out of bounds interpolation',/,
     .       ' is occuring. The value at which the cubic spline',/,
     .       ' is to be evaluated is ',1pe18.8,/,
     .       ' the interpolating table extends from ',1pe18.8,
     .       ' to ',1pe18.8,/,
     .       ' You can set extend_seval=1 in the first namelist',/,
     .       ' in inone if you want to ignore this problem')
c
      end function seval
c
c======================================================================

      subroutine spline_12 (n, x, y, b, c, d)
c
      implicit  integer (i-n), real*8 (a-h, o-z)
c
      integer n
      real*8  x(n), y(n), b(n), c(n), d(n)
c
c  the coefficients b(i), c(i), and d(i), i = 1,2,...,n are computed
c  for a cubic interpolating spline
c
c    s(x) = y(i) + b(i)*(x-x(i)) + c(i)*(x-x(i))**2 + d(i)*(x-x(i))**3
c
c    for  x(i) .le. x .le. x(i+1)
c
c  input..
c
c    n = the number of data points or knots (n .ge. 2)
c    x = the abscissas of the knots in strictly increasing order
c    y = the ordinates of the knots
c
c  output..
c
c    b, c, d  = arrays of spline coefficients as defined above.
c
c  using  p  to denote differentiation,
c
c    y(i) = s(x(i))
c    b(i) = sp(x(i))
c    c(i) = spp(x(i))/2
c    d(i) = sppp(x(i))/6  (derivative from the right)
c
c  the accompanying function subprogram  seval()  can be used
c  to evaluate the spline.
c
      integer nm1, ib, i
      real*8  t
c
      nm1 = n - 1
      if (n .lt. 2)  return
      if (n .lt. 3)  go to 50
c
c  set up tridiagonal system
c
c  b = diagonal, d = offdiagonal, c = right hand side.
c
      d(1) = x(2) - x(1)
      c(2) = (y(2) - y(1))/d(1)
      do i=2, nm1
         d(i)   = x(i+1) - x(i)
         b(i)   = 2.0 * (d(i-1) + d(i))
         c(i+1) = (y(i+1) - y(i))/d(i)
         c(i)   = c(i+1) - c(i)
      end do
c
c  end conditions.
c  third derivatives at x(1) and x(n) obtained from divided differences
c
      b(1) = -d(1)
      b(n) = -d(n-1)
      c(1) = 0.0
      c(n) = 0.0
      if (n .eq. 3)  go to 15
      c(1) = c(3)/(x(4)-x(2)) - c(2)/(x(3)-x(1))
      c(n) = c(n-1)/(x(n)-x(n-2)) - c(n-2)/(x(n-1)-x(n-3))
      c(1) = c(1)*d(1)**2/(x(4)-x(1))
      c(n) = -c(n)*d(n-1)**2/(x(n)-x(n-3))
c
c  forward elimination
c
   15 do i=2, n
        t    = d(i-1)/b(i-1)
        b(i) = b(i) - t*d(i-1)
        c(i) = c(i) - t*c(i-1)
      end do
c
c  back substitution
c
      c(n) = c(n)/b(n)
      do ib=1, nm1
         i = n-ib
         c(i) = (c(i) - d(i)*c(i+1))/b(i)
      end do
c
c  c(i) is now the sigma(i) of the text
c
c  compute polynomial coefficients
c
      b(n) = (y(n) - y(nm1))/d(nm1) + d(nm1)*(c(nm1) + 2.0*c(n))
      do i=1, nm1
         b(i) = (y(i+1) - y(i))/d(i) - d(i)*(c(i+1) + 2.0*c(i))
         d(i) = (c(i+1) - c(i))/d(i)
         c(i) = 3.0*c(i)
      end do
      c(n) = 3.0*c(n)
      d(n) = d(n-1)
      return
c
   50 b(1) = (y(2)-y(1))/(x(2)-x(1))
      c(1) = 0.0
      d(1) = 0.0
      b(2) = b(1)
      c(2) = 0.0
      d(2) = 0.0
      return
c
      end subroutine spline_12
c
c


