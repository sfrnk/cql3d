c
c
      subroutine cfpleg(m,l,jzval)
      implicit integer (i-n), real*8 (a-h,o-z)
      save

c.......................................................................
c     This routine evaluates the Legendre coefficients given that the
c     the midplane or the local distribution is stored in temp3.
c
c     Note:dcofleg is weight for interval [i-1/2,i+1/2], 
c     therefore temp3 should have the value of f on the nodes and 
c     not at i+1/2 as previously.
c
c     This will return in tam1(j) the coefficient evalutated at z(l,lr_).
c     The first non-zero coefficient will be indexed by jzval - the 
c     others presumably not being required.
c     The method for integrating over theta to obtain the Leg. coeff. 
c     depends on the value of ngauss (and subsequently of analegco)
c.......................................................................

      include 'param.h'
      include 'comm.h'

      call bcast(tam1,zero,jx) !-> Reset all Legendre coefficients to zero
      
c     Modification introduced by YuP, for relativ='fully':  There are
c     problems with subtraction of two large terms at low v for
c     nonrelativistic Te.  The following jzmin is introduced for a case
c     with jx=300, Te=5 keV.  A general solution would be to combine
c     the relativ="enabled", quasi-relativistic expressions at lower v
c     with relativ="fully" treatment at higher v  (YuP: Oct'09).
c
      jzmin = jzval  !-YuP-> first non-zero coefficient 
      !-YuP-> Keep high-m Legendre coefficients for small j (v~0) equal zero:

      if(relativ.eq."fully". and. m.ge.1) jzmin=MAX(3,jzval) ! For temp=5keV: 
                                                             ! 33 ok (10% of jx=330); 
                                                             ! 25 still bad

      !-YuP-> For high-m, first non-zero coeff. is j=33 or jzval, if jzval>33

c.......................................................................
c     dcofleg(i) is the weight between i-1/2 and i+1/2 such that the 
c     Legendre coefficients tam1(j) = sum(i) [f(i)*dcofleg(i)], i=1,imax 
c     and iy+1-imax,iy
c.......................................................................

      iend=itl
      if (cqlpmod.eq."enabled") iend=iyh
      
      if (cqlpmod.eq."enabled") then !YuP[2021-04-02] added
        iiy=iy_(l) !CQLP: iy_ at given poloidal index;
        !However, in CQLP run, cfpleg is called from 
        !loop  do 600 l=iorbstr,iorbend == l_,l_ 
        !so that l=l_ anyway.
      else !CQL3D
        iiy=iy_(l_) !CQL3D: at given radial index
      endif

c     passing particles for CQL3D (or all particles for CQLP)
      do 100 i=1,iend
        ia=iiy-i+1 !!YuP[2021-03-12] iy-->iy_(l_)
        do 110 j=jzmin,jx
          tam1(j)=tam1(j)+temp3(i,j)*dcofleg(i,l,m,indxlr_)+
     +      temp3(ia,j)*dcofleg(ia,l,m,indxlr_)
 110    continue
 100  continue

      if (cqlpmod.eq."enabled") go to 200 !skip another loop below.
      !SF[2026-12-27] Was: l.eq.lz, which is the Bmax point only for
      !eqsym.ne."none". For eqsym="none", l=lz is back near the low 
      !field side, and trapped particles do pass it.
      if (l.eq.lz_bmax(lr_) .or. imax(l,lr_).eq.itl) go to 200

c     particles in trapped region but passing poloidal position l
c     Note: dcofleg(imax) includes contribution up to turning point

      do 120 i=iend+1,imax(l,lr_)
        !CQL3D: l is index along pol.angle (field line), and l_=radial
        !CQLP:  l is along field line, and l_ is also along field line
        !But this part is skipped by CQLP anyway, because ALL particles
        !are already included in the i=1,iend loop above.
        ia=iiy-i+1 !!YuP[2021-03-12] iy-->iy_(l_)
        do 121 j=jzmin,jx
          tam1(j)=tam1(j)+temp3(i ,j)*dcofleg(i,l,m,indxlr_)+
     +      temp3(ia,j)*dcofleg(ia,l,m,indxlr_)
 121    continue
 120  continue

 200  continue
      sa=dfloat(2*m+1)*0.5  !Per Eq. 3.1.63 in Killeen book for V_m
      !call dscal(jx,sa,tam1,1) !YuP[2022-12] issues in some debug mode
      tam1=tam1*sa !YuP[2022-12-16] same as above dscal

      return
      end

c
c
      subroutine cfplegm(fdist,mu1,mu2,mu3,l1,l2,vlg)
      implicit integer (i-n), real*8 (a-h,o-z)

c.......................................................................
c     Legendre coefficients of fdist(0:iymax+1,0:jx+1), a distribution at
c     the midplane of surface l_, for all orders m=mu1,mu2,mu3 and all
c     poloidal positions l=l1,l2. Result in vlg(1:jx,n), where n counts
c     over m (inner) and l (outer).
c     Same as calling cfpleg(m,l,1) for each m and l (result in tam1),
c     but done as one matrix product.  !SF[2026-12-27]
c.......................................................................

      include 'param.h'
      include 'comm.h'
      include 'timers.h'

      real*8 fdist(0:iymax+1,0:jx+1),vlg(jx,*)
      real*8, allocatable :: ww(:,:)

      nlm=(l2-l1+1)*((mu2-mu1)/mu3+1)
      if (nlm.le.0 .or. mu2.lt.mu1) return
      call tmr_start(kt_cfpleg)
      allocate(ww(iymax,nlm))
      ilm=0
      do l=l1,l2
        iiy=iy_(l_)
        if (cqlpmod.eq."enabled") then
          iiy=iy_(l)
          iend=iyh                      !all particles
        elseif (l.eq.lz_bmax(lr_)) then
          iend=itl                      !Bmax point: passing particles
        else
          iend=max(itl,imax(l,lr_))     !particles that reach l
        endif
        do m=mu1,mu2,mu3
          ilm=ilm+1
          sa=dfloat(2*m+1)*0.5
          do i=1,iymax
            ww(i,ilm)=zero
          enddo
          do i=1,iend
            ww(i,ilm)=sa*dcofleg(i,l,m,indxlr_)
            ww(iiy+1-i,ilm)=sa*dcofleg(iiy+1-i,l,m,indxlr_)
          enddo
        enddo
      enddo
      call dgemm('T','N',jx,nlm,iymax,one,fdist(1,1),iymax+2,ww,iymax,
     +  zero,vlg,jx)
      if (relativ.eq."fully") then
        !As in cfpleg: high-m coefficients are 0 for small j
        ilm=0
        do l=l1,l2
          do m=mu1,mu2,mu3
            ilm=ilm+1
            if (m.ge.1) vlg(1:2,ilm)=zero
          enddo
        enddo
      endif
      deallocate(ww)
      call tmr_stop(kt_cfpleg)
      call tmr_flops(kt_cfpleg,2.d0*iymax*jx*nlm)
      return
      end
