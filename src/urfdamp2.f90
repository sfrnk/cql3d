module urfdamp2_mod
  use bcast_mod, only: bcast, ibcast
  use tdnflxs_mod, only: tdnflxs
  use urfmidv_mod, only: urfmidv_db, urfmidv_dc
  use urfpackm_mod, only: unpack16
  implicit none
  private
  public :: urfdamp2

contains

subroutine urfdamp2(krf)
  use param_m
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use equil_m
  use fpcoef_m
  use mpi_m
  use threads_m
  use timers_m
  use urf_m
  use work_m
  integer :: krf
  integer :: i, i1, i2, indx, iray, is, j, jmax, jmax0, jmaxp, jmin, jminm, k, l, ll, &
    locatn, lsav, nray0
  real(dp) :: alf, alfa_work, alfaj, arg_bssl, cl_itlm1, cl_itlp1, cl_itup1, dgfp, &
    div, fppj, o65535, prf_rayel, qmc, qmca, rrr, signe, signi, sinn_, slngth, sum_i, &
    tem, thtf1i, thtf2i, trapfac, urfp1, urfp2, urfp3, urfpt, vnorm4i, wce, &
    wcen_omega, zfact

!..................................................................
!     This routine computes the damping for all
!     ray elements on all rays for UNIT power delpwr. This is put into
!     array urfpwr(is,iray,krf). The algorithm follows that of urfb0.
!
!     Power absorption for each ray element is obtained by integration
!     over the resonance region of velocity space of energy*(df/dt)_QL.
!     Local values of the distribution function are obtained from
!     midplane values.  The algorithm follows that of urfb0.
!.......................................................................

  complex(dp) :: cwz,cwxyp,cwxym,cei

                           ! that a ray element contributed any power

  logical :: lcut
  integer :: maxmodes, ktype
  real(dp) :: pleft

  real(dp) :: gftp(0:jx)  !, fppj(0:iy+1,0:jx+1) ! local working arrays

  fppj(i,j)=g_(i,j+1,k,l_)  + &
           (g_(i,j,k,l_)-g_(i,j+1,k,l_))*dj(i,j,k,ldj_)

  data nray0 /1/

  cei=(0.,1.)

!..................................................................
!     fill out increasing psi array of bin boundaries, as in urffflx.
!..................................................................
  do l=1,lrzmax
    tr2(l)=psimag-psivalm(l)
  enddo

!     k is general species which this krf mode damps on:
  k=nrfspecies(krfn(krf))
  qmc= charge*bnumb(k)/(fmass(k)*clight)
  qmca= abs(qmc)
  o65535= 1.d0/65535.d0
  vnorm4i= 1.d0/vnorm4
  !YuP-101228: Setting fppj as an array rather than a function
  !reduces cpu time - fppj does not need to be calc. along each ray

!.......................................................................
!     Up-down symmetry factor symm= is defined in aingeom
!**bh050820:
!**bh050820:  Trapped-particle bounce-time factor, trapfac=1.,
!**bh050820:  accounting for bounce time twice transitting bounce time.
!**bh091031:  Bounce-averages are divided by bounce times, so this
!**bh091031:  trapfrac factor does not enter into the problem.
!**bh091031:  symm factor though involves allocating half the ray power
!**bh091031:  above the midplane (and half mirrored below), for
!**bh091031:  up-down-symmetric case.
!..................................................................

  trapfac=one

  alf=0.5*pi*qmca**2/symm

!.......................................................................
!     Set indicators of electrons or ions
!.......................................................................

  if (kiongg(k) == k) then
    signi=1.0
  else
    signi=0.0
  endif

  if (kelecg == k) then
    signe=1.0
  else
    signe=0.0
  endif

!..................................................................
!     Loop over rays
!..................................................................

!     urfdamp0 follows a ray only until its power is 1.e-6 of the start
!     value, and does not use the elements after that. So with one mode
!     the damping is not calculated there. With several modes the power
!     is only known after the damping of all of them.
  ktype=krfn(krf)
  maxmodes=1
  if (irffile(ktype) == "separate") maxmodes=nharms(ktype)
  if (irffile(ktype) == "combine1" .or. irffile(ktype) == "combine2") maxmodes=irfm(ktype)
  lcut= maxmodes <= 1 .and. urfrstrt /= "enabled"

  lsav=l_
  !$omp parallel private(pleft,i,i1,i2,indx,iray,is,j,jmax,jmax0,jmaxp,jmin,jminm,ll, &
  !$omp&  locatn,alfa_work,alfaj,arg_bssl,cl_itlm1,cl_itlp1,cl_itup1,dgfp,div, &
  !$omp&  prf_rayel,rrr,sinn_,slngth,sum_i,tem,thtf1i,thtf2i,urfp1,urfp2,urfp3, &
  !$omp&  urfpt,wce,wcen_omega,zfact,cwz,cwxyp,cwxym,gftp)
  call tmr_start(kt_urfdamp2)
  ! db, dc and temp1 are 0 at the start of each ray element. What an
  ! element has written is set to 0 again at its end: clearing all of
  ! them for each element took most of the time
  call bcast(db(1,0),zero,iyjxp1)
  call bcast(dc(1,0),zero,iyjxp1)
  call bcast(temp1(0,0),zero,iyjx2)
  !$omp do schedule(dynamic)
  do iray=nray0,nray(krf)
    if (mpi_worker(iray+nrayn*(krf-1)) /= mpirank) cycle

!..................................................................
!     Loop of ray elements - jump out if ray element does not contribute
!     to current flux surface.
!..................................................................

    pleft=1.d0
    do is=1,nrayelt(iray,krf)

      ! power at this element, as in urfdamp0
      if (is > 1) pleft=pleft*(1.d0-(urfpwr(is-1,iray,krf) &
        +urfpwrc(is-1,iray,krf)+urfpwrl(is-1,iray,krf)))
      if (lcut .and. pleft <= 1.d-6) then
        if (iurfcoll(krfn(krf)) == "damp_out") salphac(is:nrayelt(iray,krf),iray,krf)=zero
        exit
      endif

      jmin=jminray(is,iray,krf)
      if(jmin > jx)  cycle

      lr_=lloc(is,iray,krf)
      l_=indxlr(lr_)
      call tdnflxs(lmdpln(l_)) !-> Determine itl,itu, etc.

      jmax=jmaxray(is,iray,krf)
      jmax0=min0(jmax,jx-1)
      jmaxp=min0(jmax+1,jx)
      jminm=max0(jmin-1,1)

      ! Start of ray element is in the packed arrays
      locatn=jjx*(is-1)+1
      call ibcast(ilim1d,0,jx)
      call ibcast(ilim2d,0,jx)

!..................................................................
!     Unpack stored data - see subroutine urfpack
!..................................................................
      call unpack16(ilowp(locatn,iray,krf),8,ilim1(1:jjx),jjx)
      call unpack16( iupp(locatn,iray,krf),8,ilim2(1:jjx),jjx)
      call unpack16(ifct1_(locatn,iray,krf),8,ifct1(1:jjx),jjx)
      call unpack16(ifct2_(locatn,iray,krf),8,ifct2(1:jjx),jjx)

!..................................................................
!     rr is the major radius R location of the ray element.
!     ll if the index of the array pol (poloidal angle array).
!..................................................................
      ll=llray(is,iray,krf)

!..................................................................
!     Determine the length of the ray element, slngth
!..................................................................
      slngth=0.0
      if (is == 1) then
        slngth=ws(1,iray,krf)
      elseif (is < nrayelt(iray,krf)) then
        slngth=0.5*(ws(is+1,iray,krf)-ws(is-1,iray,krf))
      elseif (is == nrayelt(iray,krf)) then
        slngth=0.5*(ws(is,iray,krf)-ws(is-1,iray,krf))
      endif
           ![YuP 08-27-2015] Added skipping condition:
      if(slngth <= 0.d0) cycle !-> next ray element
      ! From print-out: found that sometimes slngth=0.

!..................................................................
!     Obtain the polarizations..
!..................................................................
      cwz=cwezde(is,iray,krf)
      cwxyp=0.5*(cwexde(is,iray,krf)+cei*cweyde(is,iray,krf))
      cwxym=0.5*(cwexde(is,iray,krf)-cei*cweyde(is,iray,krf))

!..................................................................
!     Compute the cyclotron frequency.
!..................................................................
!**bh930729wce=charge*sbtot(is,iray,krf)/fmass(kelecg)/clight
      wce=qmca*sbtot(is,iray,krf)
      wcen_omega= nharm(krf)*wce/omega(krf)
!..................................................................
!     alfa(i) will have in it all the leading factors in the contribution
!     to the B coefficient, including ray power and geometry, see notes.
!     Here we have set what was delpwr(is,iray,krf) in subroutine urfb0
!     to 1, in order to normalize the power absorption. Later in
!     urfdamp0 we will trace the ray and compute a new
!     delpwr(is,iray,krf) and this will be used to scale what
!     is computed HERE.
!..................................................................

      alfa_work= urfmult*wnpar(is,iray,krf)**2 &
        *slngth*sbtot(is,iray,krf)/(dpsi(lr_) &
        *fluxn(is,iray,krf)*twopi*wdnpar(is,iray,krf)*omega(krf)) &
        *clight

!..................................................................
!     Determine most of the argument of the Bessel functions, also
!     some leading coefficient factors.
!..................................................................

      do j=jmin,jmax
        i2=ilim2(j)
        i1=min0(iy,ilim1(j))
        rrr= (1.d0-wcen_omega*gammi(j))**2
        div=1.
        if (j > 1) then
          div=div+1.
          rrr=rrr+(1.d0-wcen_omega*gammi(j-1))**2
        endif
        if (j < jx) then
          div=div+1.
          rrr=rrr+(1.d0-wcen_omega*gammi(j+1))**2
        endif
        rrr=rrr/div

        alfaj=alfa_work*truncd(j)*gammi(j)*xcu(j)*vnorm3/rrr
        arg_bssl=wnper(is,iray,krf)*x(j)* &
                 vnorm*omega(krf)/(wce*clight*bsslstp(krf))
!..................................................................
!     Add in the contribution to urfb (B_0,indxlr_)  (innermost loop)
!..................................................................
        do i=i2,i1
          temc2(i)=1.
        enddo
        temc2(i2)=dfloat(ifct2(j))*o65535
        temc2(i1)=dfloat(ifct1(j))*o65535
        tem=wcen_omega/(gamma(j)*bbpsi(ll,lr_))
        do i=i2,i1
          thtf1i=1.
          if (i >= itl .and. i <= itu) then
            thtf1i=.5
          endif
          indx=sinz(i,ll,lr_)*arg_bssl+1
          db(i,j)= alfaj*alf*thtf1i*abs(coss(i,l_)) &
               *abs( cosz(i,ll,lr_)*cwz*jb0(indx,krf) &
                    +sinz(i,ll,lr_)* &
            ( cwxyp*(signe*jbp1(indx,krf)+signi*jbm1(indx,krf)) &
            +cwxym*(signe*jbm1(indx,krf)+signi*jbp1(indx,krf)) ) &
                     )**2 &
                * temc2(i)
          sinn_=sinn(i,l_)
          if (sinn_ /= zero) then
            dc(i,j)=db(i,j)*(tem-sinn_**2)/(x(j)*coss(i,l_)*sinn_)
          endif
        end do

      end do ! j

!..................................................................
!     Need a slightly larger integration range...
!     This is to accomodate the interpolation that is done in
!     the local damping calculation, below.
!..................................................................

!     Account for extension of j-values by -1.
      do j=jminm,jmax0
        ilim2d(j)=min0(ilim2(j),ilim2(j+1))
        ilim1d(j)=max0(ilim1(j),ilim1(j+1))
      end do
!     Extend  i-bounds by 1
      do j=jminm,jmax
        ilim2d(j)=max0(ilim2d(j)-1,1)
        ilim1d(j)=min0(ilim1d(j)+1,iy)
      end do
      ilim2d(jmaxp)=ilim2d(jmax)
      ilim1d(jmaxp)=ilim1d(jmax)
!     Account for extension of j-values by +1.
      do j=jmin,jmaxp
        ilim2dd(j)=min0(ilim2d(j),ilim2d(j-1))
        ilim1dd(j)=max0(ilim1d(j),ilim1d(j-1))
      end do
      ilim2dd(jminm)=ilim2d(jminm)
      ilim1dd(jminm)=ilim1d(jminm)
      do j=jminm,jmaxp
        ilim2dd(j)=max0(ilim2dd(j),1)
        ilim1dd(j)=min0(ilim1dd(j),iy)
      end do

      call urfmidv_db(jmin,jmax)
      call urfmidv_dc(jmin,jmax)

      do j=jminm-1,jmaxp
     !Setting gftp as an array rather than function reduces cpu time
     ! advnce.h:  cl(i,j)=.25*vptb(itl,lr_)/vptb(i,lr_)*dc(i,j)
        cl_itlm1= .25*vptb(itl,lr_)/vptb(itl-1,lr_)*dc(itl-1,j)
        cl_itlp1= .25*vptb(itl,lr_)/vptb(itl+1,lr_)*dc(itl+1,j)
        cl_itup1= .25*vptb(itl,lr_)/vptb(itu+1,lr_)*dc(itu+1,j)
        gftp(j)= &
            +cl_itlm1*eyp5(itl-1,l_)*(fppj(itl,j)-fppj(itl-1,j)) &
          +2.*cl_itlp1*eyp5(itl,l_) * (fppj(itl+1,j)-fppj(itl,j)) &
            +cl_itup1*eyp5(itu,l_) * (fppj(itu+1,j)-fppj(itu,j))
        ! Note: cl(i,j) is proportional to dc(i,j)
      enddo

!..................................................................
!     Express the velocity flux at (i,j+1/2)
!..................................................................
!
      prf_rayel=0.d0 !sum-up contribution from a given ray element.
      do j=jminm,jmaxp
        sum_i=0.d0
        do i=ilim2dd(j),ilim1dd(j)
          dgfp= db(i,j)*exp5(j)*(g_(i,j+1,k,l_)-g_(i,j,k,l_)) &
             -db(i,j-1)*exp5(j-1)*(g_(i,j,k,l_)-g_(i,j-1,k,l_))
          if(i /= itl .and. i /= itu) then
            dgfp= dgfp &
               +dc(i,j)*0.5*dyi(i,l_)*(fppj(i+1,j)-fppj(i-1,j)) &
              -dc(i,j-1)*0.5*dyi(i,l_)*(fppj(i+1,j-1)-fppj(i-1,j-1))
          else
            dgfp= dgfp + (gftp(j)-gftp(j-1))
          endif
          thtf2i=1.
          if (i >= itl .and. i <= itu) then
            thtf2i=2.
          endif
          zfact=.5*zmaxpsii(lr_)*dvol(lr_)*fmass(k)/vnorm2
          sum_i=sum_i + thtf2i*dgfp*tcsgm1(j)*cynt2(i,l_)*zfact
        end do
        prf_rayel= prf_rayel +sum_i
      end do

      ! set to 0 what this element has written
      do j=jmin,jmax
        i1=min0(iy,ilim1(j))
        db(ilim2(j):i1,j)=zero
        dc(ilim2(j):i1,j)=zero
      end do
      do j=jminm,jmax
        db(ilim2d(j):ilim1d(j),j)=zero
        dc(ilim2d(j):ilim1d(j),j)=zero
        temp1(ilim2d(j):ilim1d(j),j)=zero
        temp1(itl,j)=zero
        temp1(itu,j)=zero
      end do
      db(1:iy,1)=zero

      urfpwr(is,iray,krf)=prf_rayel

!         See scaleurf in cqlinput_help for explanation of following
!         procedure.
      urfpt=urfpwr(is,iray,krf)+urfpwrc(is,iray,krf) &
            +urfpwrl(is,iray,krf)
      if (urfpt > one .and. scaleurf == "enabled")  then
        scalurf(is,iray,krf)=1.d0/urfpt
        urfp1=urfpwr(is,iray,krf)
        urfp2=urfpwrc(is,iray,krf)
        urfp3=urfpwrl(is,iray,krf)
        urfpwr(is,iray,krf)=urfp1/urfpt
        urfpwrc(is,iray,krf)=urfp2/urfpt
        urfpwrl(is,iray,krf)=urfp3/urfpt
      endif

!.............................................................
!     Overwrite salphac if iurfcoll.eq."damp_out".  This is added
!      for code diagnostic purposes and gives o/p to the
!      netcdf rf file.
!.............................................................
      if (iurfcoll(krfn(krf)) == "damp_out") then
        if (slngth == zero) then
          salphac(is,iray,krf)=zero
        else
          salphac(is,iray,krf)=urfpwr(is,iray,krf)/slngth
        endif
      endif

    end do ! do is=1,nrayelt(iray,krf)

  end do ! do iray=nray0,nray(krf)
  !$omp end do nowait
  call threads_wait
  call tmr_stop(kt_urfdamp2)
  !$omp end parallel
  call tdnflxs(lsav)

  return
end subroutine urfdamp2

end module urfdamp2_mod
