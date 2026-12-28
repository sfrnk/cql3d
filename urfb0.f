c
c
      subroutine urfb0
      implicit integer (i-n), real*8 (a-h,o-z)

c..................................................................
c
c     This routine computes the volume averaged B_0(i,j,indxlr_)
c     coefficient for the ray-tracing FW/FW/EC. 
c     indxlr_ is the index of the current flux surface.
c     This model applies to electron or ions.
c
c     YuP-110222: Now includes all lr_ internally.
c                 Modification, to facilitate MPI parallelization.
cc..................................................................

      include 'param.h'
      include 'comm.h'
CMPIINSERT_INCLUDE
            
      allocatable :: urfbwk(:) ! local working array, for MPI
                  
      complex*16 cwz,cwxyp,cwxym,cei
      cei=(0.,1.)
      
      if (.NOT. ALLOCATED(urfbwk)) then
        allocate( urfbwk(iyjx*lrz*4) )  ! used for MPI send/recv
        urfbwk=zero !call bcast(urfbwk,zero,iyjx*lrz*4)
      endif
      
c..................................................................
c     Zero out the coefficients: all flux surfaces 
c..................................................................
      urfb=zero !call bcast(urfb(1,1,1,1),zero,iyjx*lrz*mrfn)
      urfc=zero !call bcast(urfc(1,1,1,1),zero,iyjx*lrz*mrfn)
!YuP[03/18/2015] urfe,urff are expressed through urfb,urfc
      
c..................................................................
c     Up-down symmetry factor symm= is defined in aingeom
c**bh050820:
c**bh050820:  Trapped-particle bounce-time factor, trapfac, here set =1., 
c**bh050820:  accounts for bounce time being twice the transitting bounce
c**bh091031:  time.  However, bounce-averages are divided by bounce times,
c**bh091031:  so this trapfac factor cancels out.
c**bh091031:  The symm factor though involves allocating half the ray power
c**bh091031:  above the midplane (and half mirrored below), for 
c**bh091031:  up-down-symmetric case.
c.......................................................................
      trapfac=one
      o65535= 1.d0/65535.d0
      vnorm4i= 1.d0/vnorm4
      vnorm2i= one/vnorm2

c..................................................................
c     Loop over excitation modes.
c..................................................................
      do 500 krf=1,mrfn
CMPIINSERT_MPIWORKER_KRF
CMPIINSERT_IF_RANK_EQ_MPIWORKER

c       k is general species to which this krf mode is to be applied:
         k=nrfspecies(krfn(krf))
         qmc= charge*bnumb(k)/(fmass(k)*clight) !store in common/orb0/
         qmca= abs(qmc) 

         alf=0.5*pi*qmca**2/symm

c..................................................................
c     Set indicators of electrons or ions
c..................................................................

         if (kiongg(k).eq.k) then
            signi=1.0
         else
            signi=0.0
         endif

         if (kelecg.eq.k) then
            signe=1.0
         else
            signe=0.0
         endif

c..................................................................
c     Loop over rays
c..................................................................

         do 10 iray=1,nray(krf)

c..................................................................
c     Loop of ray elements - jump out if ray element does not contribute
c     to current flux surface.
c     nrayelt0 contains lengths of ray in which significant power
c     remains (determined in urfdamp0).
c..................................................................

            do 20 is=1,nrayelt0(iray,krf)
cccYuP110222   Removing this if statement, all ray elements are treated
ccc            with one call to urfb0, rather than ouside loop over radius.
c..................................................................
c     Determine the poloidal angle on the flux surface where the ray
c     element contributes. pol(ll,lr_) is the poloidal angle of 
c     interest.
c     rray is the major radius R location where it contributes and
c     zray is the Z location (distance above or below the midplane).
c..................................................................

               rray=wr(is,iray,krf)  ! 
               zray=wz(is,iray,krf)  ! 
               bray=sbtot(is,iray,krf) ! B-field at the ray element
               !-> For FOW (some values at the ray-element coord):
                  R_loc= rray   !-> store in common/orb_loc/
                  Z_loc= zray   !-> store in common/orb_loc/
                  B_loc=bray    !-> store in common/orb_loc/
               !->
               ll=llray(is,iray,krf)
               lrloc=lloc(is,iray,krf) !local to ray element point.
               ! jmin and jmax are only needed for ZOW (and 1st-order)
               jmin=jminray(is,iray,krf) 
               jmax=jmaxray(is,iray,krf)
               !jmin,jmax, etc., are local to ray element point.
               anpar0=wnpar(is,iray,krf) ! n_par0
               anpar02=anpar0**2
               dnpar=wdnpar(is,iray,krf) ! delta(n_par)
               anper0=wnper(is,iray,krf) ! n_prp0
               ! Determine the length of the ray element, slngth:
               slngth=0.0
               if (is.eq.1) then
                  slngth=ws(1,iray,krf)
               elseif (is.lt.nrayelt(iray,krf)) then
                  slngth=0.5*(ws(is+1,iray,krf)-ws(is-1,iray,krf))
               elseif (is.eq.nrayelt(iray,krf)) then
                  slngth=0.5*(ws(is,iray,krf)-ws(is-1,iray,krf))
               endif
               ![YuP 08-27-2015] Added skipping condition:
               if(slngth.le.0.d0) goto 20 !-> next ray element
               ! From print-out: found that sometimes slngth=0.
               ! Obtain the polarizations:
               ! Compute the (cyclotron frequency)/omega  :
               wc_w=qmca*bray/omega(krf)
               wcn_w= nharm(krf)*wc_w
               ! Define vpar_res (resonance Vpar corresponding to npar0)
               ! Check that |vpar_res| is within u-grid 
               ! ( |vpar_res| < vnorm  ):
               if( abs(clight*(1.d0-wcn_w)).ge.abs(vnorm*anpar0)
     +             .or. jmin.gt.jx) then
                     ! Resonance is outside of u-grid.
                     ! The above condition includes the case of Npar=0.
                     jminray(is,iray,krf)=jx+1 !To indicate: out of grid
                     goto 20 !-> next ray element
               endif
               vpar_res= clight*(1.d0-wcn_w)/anpar0
               cwz=cwezde(is,iray,krf)
               cwxyp=.5*(cwexde(is,iray,krf)+cei*cweyde(is,iray,krf))
               cwxym=.5*(cwexde(is,iray,krf)-cei*cweyde(is,iray,krf))
               abssl=anper0/(wc_w*clight*bsslstp(krf))
               del_pwr=delpwr(is,iray,krf)
               scal_urf=scalurf(is,iray,krf)
               alf_rayelt=alf*urfmult*del_pwr*scal_urf
     1             *slngth*bray*clight*clight/
     1              abs(fluxn(is,iray,krf)*twopi*omega(krf)*anpar0)
               alf_rayel=alf_rayelt*(anpar02/dnpar)*abs(anpar0/clight)
c..................................................................
c     alf_rayel has in it all the leading factors in the contribution
c     to B coefficient, including the ray power and geometry, see notes.
c     For examination of possible non-quasilinear effects,
c     urfmult is a multiplier for the QL diffusion coefficients and
c     damping, defaulted to 1.0.
c..................................................................

               !--------------------------------------------------------
               !--------------------------------------------------------

c..................................................................
c     Unpack packed data - see subroutine urfpack.
c..................................................................

               ![2026-01-24] was locatn16=(jjx*(is-1)+jjx*nrayelts*(iray-1))/ibytes16+1
               !Per Grant Rutherford and John Wright, this version 
               !helps to avoid overflow when number of rays 
               !and ray elements is very large:
               !locatn16=(jjx/ibytes16)*((is-1)+nrayelts*(iray-1)) +1
               ! locatn16 specifies the storage location 
               ! in the compressed arrays.
               locatn= (jjx/ibytes16)*(is-1) +1 ![2026-01-24]
               call unpack16(ilowp(locatn,iray,krf),8,ilim1(1:jjx),jjx) ![2026-01-24]
               call unpack16( iupp(locatn,iray,krf),8,ilim2(1:jjx),jjx) ![2026-01-24]
               !BH,YuP[2020-12-18] Changed unpack-->unpack16(which uses integer*2)
               call unpack16(ifct1_(locatn,iray,krf),8,ifct1(1:jjx),jjx) ![2026-01-24]
               call unpack16(ifct2_(locatn,iray,krf),8,ifct2(1:jjx),jjx) ![2026-01-24]
                !YuP[2020-12-18] Do not use a range in the above arrays
                !in the first arguments of unpack16 subroutines!
                !The 1st argument in subr.unpack is integer*1,
                !and the 1st arg, in unpack16 is integer*2,
                ! while ilowp,iupp,ifct1_,ifct2_ are integer*4 by default.
                !This is done by design of unpack and unpack16 subroutines.

               do 40 j=jmin,jmax
                  i2=ilim2(j)
                  i1=min(iy,ilim1(j))
                  ulocg=vnorm*x(j)*gammi(j) ! V (speed, not momentum/mass)
                  ! Smooth out the diffusion coefficient in j to avoid
                  ! dividing by a near zero value in the evaluation of alfaj.
                  !YuP: This "smoothening" is useless in low-T 
                  !     non-relativ. plasma 
                  !     where gamma(j)=1 with good accuracy.
                  !     As a result, we can get a nearly 1/0 from 1/rrr term
                  !     at region of crossing the resonance wcn_w=1.
                  rrr= (1.d0-wcn_w*gammi(j))**2
                  div=1.d0
                  if (j.gt.1) then
                     div=div+1.d0
                     rrr=rrr+(1.d0-wcn_w*gammi(j-1))**2
                  endif
                  if (j.lt.jx) then
                     div=div+1.d0
                     rrr=rrr+(1.d0-wcn_w*gammi(j+1))**2
                  endif
                  rrr=rrr/div

                  !YuP[04-2016] Added averaging of rrr over [i2;i1] points.
                  !The value of sqrt(rrr) is |vpar_res*npar/c|.
                  !Instead of using |vpar_res|, we can use |v*cos(theta_loc)|
                  !and average it over few points in theta_local.
                  !YuP[04-2016] Added averaging of |upar_loc| and rrr: done
                  !This part over-writes the original definition of rrr.
                  !Same procedure could be added to urfdamp2 and vlf.

c.................................................................
c     Determine most of the argument of the Bessel functions, also
c     some leading coefficient factors.
c.................................................................
                  arg_bssl= abssl*x(j)*vnorm
c..................................................................
c     Add in the contribution to urfb (B_0,indxlr_,krf) (innermost loop)
c..................................................................

                  !-------------------------------------------ZOW
                     lr_=lrloc
                     l_=indxlr(lr_)
                     call tdnflxs(lmdpln(l_)) !Determine itl,itu,indxlr_, etc.
                     do i=i2,i1
                        temc2(i)=1.
                     enddo
                     !-> Almost identical results to the run when 
                     !-> this condition "if(i1-i2.le.1)"  is NOT imposed.
                     !-> So, these factors for i1 and i2 
                     !-> are only important when there is just
                     !-> one or two i-points within resonance strip.
                     temc2(i2)=dfloat(ifct2(j))*o65535 
                     temc2(i1)=dfloat(ifct1(j))*o65535
                     !if temc2(i2) & temc2(i1) are set to 0 => no RF pwr
                     uloc3=xcu(j)*vnorm3
                     uloc=x(j)*vnorm
                     tem=wcn_w/(gamma(j)*bbpsi(ll,lr_))
                     alfaj=alf_rayel*truncd(j)*gammi(j)*uloc3/rrr
                     do 50 i=i2,i1
                        thtf1i=1.
                        if(i.ge.itl .and. i.le.itu)then
                           thtf1i=0.5/trapfac
                        endif
                        indx=sinz(i,ll,lr_)*arg_bssl+1
                        ! Make certain indx is within table bounds
                        indx=min(indx,nbssltbl)
                        sinn0=sinn(i,l_)
                        coss0=coss(i,l_)
                        delb=alfaj*thtf1i/dpsi(lr_)
     1                     *abs(coss0)
     1                     *abs( 
     1                          cosz(i,ll,lr_)*cwz*jb0(indx,krf)
     1                         +sinz(i,ll,lr_)*
     1                         (
     1                          cwxyp*
     1                     (signe*jbp1(indx,krf)+signi*jbm1(indx,krf))
     1                         +cwxym*
     1                     (signe*jbm1(indx,krf)+signi*jbp1(indx,krf))
     1                           )
     1                           )**2
     1                      *temc2(i)
                        urfb(i,j,indxlr_,krf)=
     1                        urfb(i,j,indxlr_,krf)+delb
                        fact_e=(tem-sinn0**2)/(x(j)*coss0)
                       !YuP[03/18/2015] urfe,urff are expressed through urfb,urfc
                       ! No need to save them.
                        if(sinn0 .ne. zero) then
                          fact_c= fact_e/sinn0
                          fact_f= fact_c*fact_e
                          urfc(i,j,indxlr_,krf)=
     1                           urfc(i,j,indxlr_,krf)+fact_c*delb
                        endif
		       
 50                  continue  ! i=i2,i1
                  !-------------------------------------------ZOW
 40            continue         ! j=jmin,jmax
 20         continue            ! is=1,nrayelt0(iray,krf)
 
 10     continue ! iray=1,nray(krf)

CMPIINSERT_ENDIF_RANK
CMPIINSERT_RECV_URFB0
CMPIINSERT_SEND_URFB0

 500  continue                  !End loop on krf=1:mrfn
 
CMPIINSERT_BARRIER 
CMPIINSERT_BCAST_URFB0


      ! Renormalize urf* coeffs. 
      do krf=1,mrfn
         k=  nrfspecies(krfn(krf))
         fm= fmass(k)*symm/(vnorm*twopi)
      do ll=1,lrz
         call tdnflxs(lmdpln(ll)) !-> l_ and lr_
                  ! 2pi*R0*dR0*(Bp0/B0)=dvol/(symm*zmaxpsi)
         sum_test=0. ! for print-out of sum(i,j) of urfb
         do j=1,jx
            jp1=min(j+1,jx) ! Not exceeding jx
            jm1=max(j-1,1)  ! Not smaller than 1
            !............................................................
               !Symmetrize about pi/2 in trapped region.
               do 57 i=itl,itu
                  temp1(i,j)=urfb(i,j,indxlr_,krf)
                  temp2(i,j)=urfc(i,j,indxlr_,krf)
 57            continue
               do 70 i=itl,itu
                  ! YuP-102011 Factor 0.5 moved into thtf1i above
                  ii=iy+1-i
                  urfb(i,j,indxlr_,krf)=(temp1(i,j)+temp1(ii,j))
                  urfc(i,j,indxlr_,krf)=(temp2(i,j)-temp2(ii,j))
                  !YuP[03/18/2015] urfe,urff are expressed through urfb,urfc
 70            continue
            !............................................................
            do 55  i=1,iy  
               !Skip loss cone: 
               ip1=min(i+1,iy)
               im1=max(i-1,1)
               delbw=  urfb(i,j,indxlr_,krf)
               delcc=  urfc(i,j,indxlr_,krf)
               dele0=delcc*sinn(i,l_) !E=C*sin()
               if(delbw.ne.0.d0)then
                  delf0=(delcc*dele0)/delbw ! this is urff  ! BF-CE=0
               else
                  delf0=0.d0
               endif
               !Renormalize for code (Note: Thru x, factors of vnorm and vnorm2
               !have been introduced in above expressions for urf[c,e,f]).
               urfb(i,j,indxlr_,krf)=  delbw*vnorm4i !vnorm4i=1/vnorm4
               urfc(i,j,indxlr_,krf)=  delcc*vnorm4i
               !YuP[03/18/2015] urfe,urff are expressed through urfb,urfc
               !No need to save into (large) arrays.
               !..................................................................
 55         continue    ! i
         enddo          ! j
CMPIINSERT_IF_RANK_EQ_0   
CMPIINSERT_ENDIF_RANK
      enddo             ! ll=1,lrz
      enddo             ! krf=1,mrfn
      
CMPIINSERT_IF_RANK_EQ_0   
      WRITE(*,*)
     + 'urfb0/AFTER renorm: sum(urfb)=', n,sum(urfb)
CMPIINSERT_ENDIF_RANK

       
CMG added 11/13/2017
      if(allocated(urfbwk)) deallocate(urfbwk)
CMG end added 11/13/2017

      return
      end



c=======================================================================
c=======================================================================
c=======================================================================
c=======================================================================


      integer function luf_bin(px,parray,kn)
      implicit integer (i-n), real*8 (a-h,o-z)
c YuP-2011
c     LUF_BIN() is similar to LUF(), but with a BINARY SEARCH (faster).
c     luf_bin(px,table,kn)  is a function returning the index
c        of the first element in the parray that is greater than px.
c
c     Elements in parray must be strictly increasing !!!
c
      dimension parray(kn)
c
      if(px.lt.parray(1)) then
         luf_bin=1
         return
      endif

      if(px.ge.parray(kn)) then 
         luf_bin=kn   ! Or should we set to kn+1 ?
         return
      endif

c     find first index such that parray(luf_bin).gt.px

      k1=1
      k3=kn

5     continue
      k2= (k3-k1)/2 + k1   ! middle index between k1 and k3

      if (px.ge.parray(k1) .and. px.lt.parray(k2)) then
         ! point px is within this interval;
         if (k2.eq.k1+1) then 
             ! point px is between two adjacent indices
             luf_bin=k2
             goto 10 ! finish
         endif
         k3=k2 ! new k3  !  k1=k1 remains same
         goto 5 !-> divide this interval, and check again
      elseif(px.ge.parray(k2) .and. px.lt.parray(k3)) then
         ! point px is within this interval;
         if (k3.eq.k2+1) then 
             ! point px is between two adjacent indices
             luf_bin=k3
             goto 10 ! finish
         endif
         k1=k2 ! new k1  !  k3=k3 remains same
         goto 5 !-> divide this interval, and check again
      else  ! Neither of two intervals => no index found. 
         luf_bin=kn  ! Or should we set to kn+1 ?
         goto 10 ! finish
      endif

 10   continue
      return
      end function

