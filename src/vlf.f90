module vlf_mod
  use bcast_mod, only: bcast
  use error_m, only: run_error, txt, warn
  use urfedge_mod, only: urfedge
  use vlfsetup_mod, only: vlfsetup
  implicit none
  private
  public :: vlf

contains

subroutine vlf(action)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use cqlp_m
  use diag_m
  use equil_m
  use urf_m
  use work_m
  use mpi_m
  use param_m, only: dp
  integer :: i, i1, i2, ii1, ii2, iimax, iimaxp, ilwjx, indx, iupjx, j, jmax, jmin, krfmode, &
      ks, l, luf
  real(dp) :: ax, b0f0, bcnst, bf_ce, bf_ce_0, btot, c0e0, dene, diffus, &
    div, omn, omn2, omomn, r1mn12, r1mn22, rad1, rad2, rnfactor, rnpar, rnpar1, &
    rnpar2, rr, rrr, signe, signi, signn, signom, tap1, taper, taucoll, te, tem, ti, &
    trapfac, ull0, upar01, upar02, upar11, upar12, upar21, upar22, uperp0, uperpstr, &
    uu01, uu02, vl, vlfddnpa, vlfdnpar, vlfnpar, vlfnper, vparu, vres1, vres2, vu, &
    wce, wci, wx, xlog
  character(*) :: action
  save

!  *** NOTE: Bunch of write(*,*) statements related to checking
!            out effect of taunew.  For now, use taunew="disabled".
!            See comments in a_change.h.

!  *** TEST DATA NEEDED !SF[2026-12-27] No regression test uses vlfmod.
!            Setup with lower-hybrid-like input runs, but all attempts
!            for the electron cyclotron resonance stop with "the resonance region goes",
!            also with older versions. No working input is available.
!            To do: ask B.Harvey and Yu.Petrov for a cqlinput for EC,
!            and add it as a test.  See audit/coverage.md.

!.................................................................
!     subroutine vlf is a  cyclotron QL model
!     designed for electron/ion  heating and current
!     drive, according to the relativistic quasilinear operator.
!     (Stix(1993), p. 498, Eq. 41).
!
!     It is primarily adapted from urf... routines: urfbes,
!     urfpack, and urfb0.
!
!BH060314     Presently, several harmonics at a time are treated,
!BH060314     or several modes (but not both simultaneously), but
!     Presently, several harmonics at a time are treated,
!     for several wave types/modes, but
!     interaction is only with the krfmode=1-species.
!     Can be called for multiple flux surfaces.
!     It is not to be used in conjuction with urfmod="enabled",
!     since some storage is over-lapped.
!
!     Namelist inputs controlling this routine are prefixed by vlf.

!     subroutine vlf requires (nrf.eq.1 .and. vlfmod.eq."enabled")
!
!     With cqlpmod.ne."enabled", it provides bounce-averaged
!     QL Fokker-Planck coefficients.
!
!     990317:  It has been generalized to work with the
!              cqlpmod="enabled" option, to facilitate examination
!              of finite-length effects on RFCD efficiency.
!.................................................................
!
!      common/temp_imax_old/ imax_old(lza)   ;for checking taunew.

  complex(dp) :: cwz,cwxyp,cwxym,cei

  if (action /= "setup") return
  if (ngen /= 1) call run_error('vlf','vlfmod="enabled" needs ngen=1')

  call vlfsetup ! determines mrfn

  ! YuP-101220: Now mrfn is known; allocate wcqlb(), cqlb(), etc.
  if (cqlpmod == "enabled") then
    if (.not.allocated(wcqlb)) allocate(wcqlb(iy,jx,mrfn,lz)) ! ls  or lz ?
    if (.not.allocated(wcqlc)) allocate(wcqlc(iy,jx,mrfn,lz))
    if (.not.allocated(wcqle)) allocate(wcqle(iy,jx,mrfn,lz))
    if (.not.allocated(wcqlf)) allocate(wcqlf(iy,jx,mrfn,lz))
    call bcast(wcqlb,zero,SIZE(wcqlb))
    call bcast(wcqlc,zero,SIZE(wcqlc))
    call bcast(wcqle,zero,SIZE(wcqle))
    call bcast(wcqlf,zero,SIZE(wcqlf))
  endif

  if(allocated(cqlb)) then
    ! cqlb-cqlf are already allocated => do nothing
  else ! Not allocated yet
    allocate(cqlb(iy,jx,lrz,mrfn))
    allocate(cqlc(iy,jx,lrz,mrfn))
    allocate(cqle(iy,jx,lrz,mrfn))
    allocate(cqlf(iy,jx,lrz,mrfn))
    cqlb=zero
    cqlc=zero
    cqle=zero
    cqlf=zero
  endif

!.................................................................
!     Initialize some variables
!.................................................................

  cei=(0.,1.)

  ks=1
  bcnst=abs(bnumb(ks))*charge/(fmass(ks)*clight)
  wx=0.5

!.................................................................
!     Up-down symmetry factor symm: defined in aingeom
!**bh050820:
!**bh050820:  Trapped-particle bounce-time factor, trapfac=1.,
!**bh050820:  accounting for bounce time twice transitting bounce time.
!.................................................................

  trapfac=1.d0

  do i=1,iy
    alfi(i)=1.d0
  enddo
  do i=itl,itu
    alfi(i)=alfi(i)/trapfac
  enddo

!..................................................................
!     Set indicators of electrons or ions
!..................................................................

  if (kionn == 1) then
    signi=1.0
  else
    signi=0.0
  endif

  if (kelecg == 1) then
    signe=1.0
  else
    signe=0.0
  endif

!..................................................................
!     Main loop over harmonics, or modes
!..................................................................

  do krfmode=1,mrfn   ! loop over wave modes. (ends at line~921)

!..................................................................
!     Polarizations
!..................................................................

    cwxyp=vlfeplus(krfmode)
    cwxym=vlfemin(krfmode)
    cwz=sqrt(1.-abs(cwxyp**2)-abs(cwxym**2))

!.................................................................
!     The quasilinear diffusion coefficient is normalized by the
!     collisional diffusion  coefficient.
!     Thus the namelist variable
!     vlfdnorm=0.5*pi*bnumb(1)**2*charge**2/fmass(1)**2*abs(E**2)/
!              (vlfdnpar*v_te*D_coll).
!     Function taper below accounts for poloidal dependence of
!     the diffusion coefficient.
!.................................................................

    dene=reden(kelec,lr_)
    te=temp(kelec,lr_)*1.e3
    xlog=24.-log(sqrt(dene)/te)
    if (kelecg == ks) then
      taucoll=3.44074e5*te**1.5/(zeff(lr_)*dene*xlog)
    elseif (kiong(1) == ks) then
      ti=temp(kiong(1),lr_)*1.e3
      taucoll=2.08507e7*ti**1.5 &
          /(zeff(lr_)*dene*bnumb(kiong(1))**2*xlog)
    else
      call run_error('vlf','no collision time for general species '//txt(ks))
    endif

!..................................................................
!     Main loop over poloidal mesh
!..................................................................

!..................................................................
!     The coding from here down through the do 64-loop closely
!     follows subroutine urfpack.
!..................................................................
    do l=1,lz

      if (cqlpmod == "enabled")then !should be one surface: indxlr_=1
        call bcast (cqlb(1,1,indxlr_,krfmode),zero,iyjx)
        call bcast (cqlc(1,1,indxlr_,krfmode),zero,iyjx)
        call bcast (cqle(1,1,indxlr_,krfmode),zero,iyjx)
        call bcast (cqlf(1,1,indxlr_,krfmode),zero,iyjx)
      endif

      tap1=taper(pol(l,lr_),vlfpol(krfmode), &
                 vlfdpol(krfmode),vlfddpol(krfmode))

      diffus=vlfdnorm(krfmode)*vth(ks,lr_)**2/taucoll &
        *taper(pol(l,lr_),vlfpol(krfmode), &
               vlfdpol(krfmode),vlfddpol(krfmode))

      rr=solrz(l,lr_)
      btot=bbpsi(l,lr_)*bmidplne(lr_)
      wce=bcnst*btot

      if (vlfnpvar == "constant") then
        vlfnpar=vlfnp(krfmode)
        vlfdnpar=vlfdnp(krfmode)
        vlfddnpa=vlfddnp(krfmode)
        vlfnper=vlfnperp(krfmode)
      elseif (vlfnpvar == "1/R") then
        vlfnpar=vlfnp(krfmode)*rpcon(lr_)/rr
        vlfdnpar=vlfdnp(krfmode)*rpcon(lr_)/rr
        vlfddnpa=vlfddnp(krfmode)*rpcon(lr_)/rr
        vlfnper=vlfnperp(krfmode)*rpcon(lr_)/rr
      else
        call run_error('vlf','vlfnpvar="'//trim(vlfnpvar)//'" should be "constant" or "1/R"')
      endif

      signn=1.
      if (vlfnpar < 0) signn=-1.

      omomn=1.0
      signom=1.0

!..................................................................
      if (nharm(krfmode) == 0 .or. kionn == 1)  then
!..................................................................

!..................................................................
!     Lower Hybrid/Fast Wave, or non-relativistic ions
!..................................................................

!..................................................................
!     Determine the local minimum and maximum parallel speed for
!     which we assume a resonance.
!     For nharm(krfmode)=0, if vparl has opposite sign from vparu,
!     damping will be omitted.
!     Generally, this occurs when npar goes through
!     zero and hence the wave resonance is beyond the grid.
!     Sign reversal on vl,vu (and cosmz) is to accomodate luf.
!     Velocity integration limits are worked out using the
!     abs(wnpar).  Limits for negative wnpar can be obtained from
!     the abs(wnpar)-results by reflection about theta=pi/2.
!
!     The ion damping case is treated non-relativistically,
!     including the cyclotron damping.  The resonances are similar
!     to the electron case, in that the resonant velocity is
!     independent of perpendicular velocity.
!..................................................................

        if (kionn == 1) then
          wci=bcnst*btot
          omn=nharm(krfmode)*wci/omega(krfmode)
          omomn=1.0-omn
          signom=sign(one,omomn)
        endif

        vparu=clight*signom*omomn/ &
          (signn*vlfnpar-(vlfdnpar+vlfddnpa)*wx)
        vparl=clight*signom*omomn/ &
          (signn*vlfnpar+(vlfdnpar+vlfddnpa)*wx)

        if(vparl*vparu > 0.)  then
          vl=-abs(vparl/vnorm)
          vu=-abs(vparu/vnorm)
        else
          vl=-1.1
          vu=-1.2
        endif

!..................................................................
!     Determine the lowest index in the velocity mesh that experiences
!     a resonance. sx is the normalized speed mesh, whereas x in the
!     momentum mesh.
!     jmin will be .gt.1.  If abs(vl) is off the mesh, jmin=jx+1.
!
!     Max j is at edge of the mesh.
!..................................................................

        jmin=luf(-vl,sx,jx)
        jmax=jx
        if (jmin > jx) cycle
        if (jmin == 1) call run_error('vlf','no resonance region found for v_perp=0: the '// &
          'resonance is at the first momentum point')
        do j=1,jmin-1
          ilim2(j)=0
          ilim1(j)=0
        end do

!..................................................................
!     Determine the lowest(highest) theta index for which there is a
!     resonance at speed mesh sx(j)
!..................................................................

        ilim2(jmin)=luf(vu/sx(jmin),cosmz(1,l,lr_),iyh)
        ilim1(jmin)=luf(vl/sx(jmin),cosmz(1,l,lr_),iyh)
        call urfedge(ilim1(jmin),ilim2(jmin),vl/sx(jmin), &
          vu/sx(jmin),l,lr_,jmin)
        ilim2(jx)=luf(vu/sx(jx),cosmz(1,l,lr_),iyh)
        ilim1(jx)=luf(vl/sx(jx),cosmz(1,l,lr_),iyh)
        call urfedge(ilim1(jx),ilim2(jx),vl/sx(jx),vu/sx(jx), &
          l,lr_,jx)
        iupjx=ilim2(jx)
        ilwjx=ilim1(jx)
        do j=jmin+1,jx-1
          ilim2(j)=luf(vu/sx(j),cosmz(ilim2(j-1),l,lr_),iupjx- &
            ilim2(j-1))-1+ilim2(j-1)
          ilim1(j)=luf(vl/sx(j),cosmz(ilim1(j-1),l,lr_),ilwjx- &
            ilim1(j-1))-1+ilim1(j-1)
          call urfedge(ilim1(j),ilim2(j),vl/sx(j),vu/sx(j), &
            l,lr_,j)
        end do

!..................................................................
      elseif (nharm(krfmode) > 0)  then
!..................................................................

!..................................................................
!     Cyclotron damping case.  rnpar1 is the lower n_parallel and
!     rnpar2 is the upper one.  The associated resonance velocities (not
!     momentum-per-mass) are vpar1 and vpar2.  ilim1(j) and ilim2(j) are
!     the lower and upper limits of the pitch angle index.
!
!     Also, if rnpar1 and rnpar2 have opposite signs, damping is again
!       omitted.  This can give inaccuracies for very close to perpendicular
!       propagation.  It can be mitigated by choosing small
!       vlfdnpar+vlfddnpa.
!..................................................................

        rnpar1=signn*vlfnpar-wx*(vlfdnpar+vlfddnpa)
        rnpar2=signn*vlfnpar+wx*(vlfdnpar+vlfddnpa)
        r1mn12=1.-rnpar1*rnpar1
        r1mn22=1.-rnpar2*rnpar2
        omn=nharm(krfmode)*bcnst*btot/omega(krfmode)
        omn2=omn*omn
        rad1=omn2-r1mn12
        rad2=omn2-r1mn22
!
        if (rnpar1*rnpar2 <= 0.) then
          jmin=jx+1
          cycle
        endif

!..................................................................
!     Ray outside of pinch point.
!     No resonance (omega(krfmode) will be .gt. omega_ce).
!     Indicate skipping of the ray element by taking jmin=jx+1.
!..................................................................

        if (rad1 <= 0.0.and.rad2 <= 0.0)  then

!..................................................................
!     set flag to skip this ray element
!..................................................................

          jmin=jx+1
          cycle
        endif

!..................................................................
!     The following case should not be possible:
!..................................................................

        if (rad1 > 0.0.and.rad2 < 0.0) call run_error('vlf','error in the program: the ends of '// &
          'the resonance do not agree')

!..................................................................
!     Note: We let uu01 and uu02 become negative for npar**2 > 1.
!           This helps the logic go through for this case,
!           with minimum changes from the npar**2<1 case.
!..................................................................

        if (rad2 > 0.0.and.rad1 <= 0.0)  then
          upar01=0.0
          uu01=0.0
        else
          upar01=clight*omn*rnpar1/(r1mn12*vnorm)
          uu01=clight*sqrt(rad1)/(r1mn12*vnorm)
        endif
        upar02=clight*omn*rnpar2/(r1mn22*vnorm)
        uu02=clight*sqrt(rad2)/(r1mn22*vnorm)

!..................................................................
!     upar11 and upar12 are parallel momentum-per-mass limits of the
!     resonance ellipse associated with rnpar1..., upar21 and upar22,
!     associated with rnpar2.
!..................................................................

        upar11=upar01-uu01
        upar12=upar01+uu01
        upar21=upar02-uu02
        upar22=upar02+uu02

!               Set rnpar1, rnpar2 .gt.1.0, for npar**2>1 case:
        if (rnpar1 > 1.) upar12=1.1
        if (rnpar2 > 1.) upar22=1.1

        jmin=luf(abs(upar21),x,jx)
        jmax=luf(upar22,x,jx)-1
!***  if(jmin.gt.jx.or.jmin.eq.jmax)  go to 20
!***  Try a less restricted condition, compatible with urfb0,...

        if(jmin > jx)  cycle

        if(jmin == 1)  call run_error('vlf','no resonance region found for v_perp=0: the '// &
          'resonance is at the first momentum point')

        do j=1,jmin-1
          ilim1(j)=0
          ilim2(j)=0
        end do
        do j=jmax+1,jx
          ilim1(j)=0
          ilim2(j)=0
        end do

!..................................................................
!     Treat cases of (nharm(krfmode)*omega_ce/omega(krfmode)).le.1,
!     and .gt.1, separately
!..................................................................

        if (omn <= 1.)  then
!*bh*940227if(x(jmin).le.upar11)then
          if(x(jmin) <= upar11 .or. rad1 <= 0.0)  then
            vres1=clight/vnorm ! c*bh*940227
            ilim2(jmin)=1
          else
            vres1=clight*(1.-omn/gamma(jmin))/(rnpar1*vnorm)
            ilim2(jmin)=luf(-vres1/sx(jmin),cosmz(1,l,lr_),iyh)
          endif
          vres2=clight*(1.-omn/gamma(jmin))/(rnpar2*vnorm)
          ilim1(jmin)=luf(-vres2/sx(jmin),cosmz(1,l,lr_),iyh)
          ii1=ilim1(jmin)
          call urfedge(ii1,ilim2(jmin),-vres2/sx(jmin), &
            -vres1/sx(jmin),l,lr_,jmin)
          do j=jmin+1,jmax
            if(x(j) <= upar11)  then
              ilim2(j)=1
              vres2=clight*(1.-omn/gamma(j))/(rnpar2*vnorm)
              ilim1(j)=luf(-vres2/sx(j),cosmz(1,l,lr_),iyh)
            elseif (x(j) < upar12)  then
              vres1=clight*(1.-omn/gamma(j))/(rnpar1*vnorm)
              vres2=clight*(1.-omn/gamma(j))/(rnpar2*vnorm)
              ilim2(j)=luf(-vres1/sx(j),cosmz(1,l,lr_),iyh)
              ilim1(j)=luf(-vres2/sx(j),cosmz(1,l,lr_),iyh)
            else
              ilim2(j)=1
              vres2=clight*(1.-omn/gamma(j))/(rnpar2*vnorm)
              ilim1(j)=luf(-vres2/sx(j),cosmz(1,l,lr_),iyh)
            endif
            ii1=ilim1(j)
            call urfedge(ii1,ilim2(j),-vres2/sx(j),-vres1/sx(j), &
              l,lr_,j)
          end do

        else

!...............................................................
!     nharm(krfmode)*omega_ce/omega(krfmode) .gt.1 - case:
!...............................................................

          uperpstr=sqrt(omn*omn-1.)*clight/vnorm
          if(x(jmin) <= abs(upar11))  then
!bh940227
            vres1=clight*(1.-omn/gamma(jmin))/(rnpar1*vnorm)
            ilim1(jmin)=iy
          else
            vres1=clight*(1.-omn/gamma(jmin))/(rnpar1*vnorm)
            ilim1(jmin)=luf(-vres1/sx(jmin),cosmz(1,l,lr_),iy)
          endif
          vres2=clight*(1.-omn/gamma(jmin))/(rnpar2*vnorm)
          ilim2(jmin)=luf(-vres2/sx(jmin),cosmz(1,l,lr_),iy)
          ii1=ilim1(jmin)
          call urfedge(ii1,ilim2(jmin),-vres1/sx(jmin), &
            -vres2/sx(jmin),l,lr_,jmin)
          do j=jmin+1,jmax
            vres1=clight*(1.-omn/gamma(j))/(rnpar1*vnorm)
            vres2=clight*(1.-omn/gamma(j))/(rnpar2*vnorm)
            if(x(j) <= abs(upar11))  then
              ilim1(j)=iy
              ilim2(j)=luf(-vres2/sx(j),cosmz(1,l,lr_),iy)
              ii1=ilim1(j)
              call urfedge(ii1,ilim2(j),-vres1/sx(j), &
                -vres2/sx(j),l,lr_,j)
            elseif (x(j) < uperpstr)  then
              ilim2(j)=luf(-vres2/sx(j),cosmz(1,l,lr_),iy)
              ilim1(j)=luf(-vres1/sx(j),cosmz(1,l,lr_),iy)
              ii1=ilim1(j)
              call urfedge(ii1,ilim2(j),-vres1/sx(j), &
                -vres2/sx(j),l,lr_,j)
            elseif(x(j) < upar12)  then
              ilim2(j)=luf(-vres1/sx(j),cosmz(1,l,lr_),iy)
              ilim1(j)=luf(-vres2/sx(j),cosmz(1,l,lr_),iy)
              ii1=ilim1(j)
              call urfedge(ii1,ilim2(j),-vres2/sx(j), &
                -vres1/sx(j),l,lr_,j)
            elseif (x(j) < upar22)  then
              ilim2(j)=1
              ilim1(j)=luf(-vres2/sx(j),cosmz(1,l,lr_),iy)
              ii1=ilim1(j)
              call urfedge(ii1,ilim2(j),-vres2/sx(j), &
                -vres1/sx(j),l,lr_,j)
            endif

          end do

        endif

!..................................................................
!     End of nharm(krfmode) if construction:
!..................................................................

      endif

!....................................................................
!BH010316: Fix small sliver of cosmz where vres1(j)/sx or vres2(j)/sx
!BH010316: can get beyond excluded midplane region:
!....................................................................

      iimax=imax(l,lr_)
      iimaxp=iy+1-imax(l,lr_)
      do j=jmin,jmax
        ii1=ilim1(j)
        ii2=ilim2(j)
        if( (ii1 <= iyh) .and. (ii1 > iimax)) then
          ilim1(j)=iimax
        elseif( (ii1 >= iyh+1) .and. (ii1 < iimaxp) ) then
          ilim1(j)=iimaxp
        endif
        if( (ii2 <= iyh) .and. (ii2 > iimax) ) then
          ilim2(j)=iimax
        elseif( (ii2 >= iyh+1) .and. (ii2 < iimaxp) ) then
          ilim2(j)=iimaxp
        endif
      enddo

!..................................................................
!     Check for errors
!..................................................................

      do j=1,jx
        if(max(ilim1(j),ilim2(j)) > iy) call run_error('vlf', 'the resonance region goes '// &
          'beyond the pitch angle mesh at j='//txt(j))
      end do

!..................................................................
!     Reflect about pi/2 for negative k_par
!..................................................................

      if (signn*signom < 0.) then
        do j=1,jx
          iota(j)=ilim2(j)
        end do
        do j=1,jx
          ilim2(j)=iy+1-ilim1(j)
          ilim1(j)=iy+1-iota(j)
        end do
        do j=1,jx
          iota(j)=ifct1(j)
        end do
        do j=1,jx
          ifct1(j)=ifct2(j)
          ifct2(j)=iota(j)
        end do
      endif

!..................................................................
!     The coding from here down closely follows subroutine urfb0.
!..................................................................

!..................................................................
!     Compute three theta arrays which will be used in the evaluation
!     of B_0. These arrays are independent of speed.
!..................................................................

      do i=1,iy
        cosz1(i)=cosz(i,l,lr_)*cwz
        sinz1(i)=sinz(i,l,lr_)*cwxyp
        sinz2(i)=sinz(i,l,lr_)*cwxym
      end do

!..................................................................
!     Determine most of the argument of the Bessel functions, also
!     some leading coefficient factors.
!..................................................................
      do j=jmin,jmax
        i2=ilim2(j)
        i1=min0(iy,ilim1(j))
        argmnt(j)=x(j)*vnorm*omega(krfmode)/clight*vlfnper/wce

!.................................................................
!     Smooth out the diffusion coefficient in j to avoid
!     dividing by a near zero value in the evaluation of alfag.
!.................................................................

        rrr= (1.-nharm(krfmode)*wce/(omega(krfmode)*gamma(j)))**2
        div=1.
        if (j > 1) then
          div=div+1.
          rrr=rrr+ &
            (1.-nharm(krfmode)*wce/(omega(krfmode)*gamma(j-1)))**2
        endif
        if (j < jx) then
          div=div+1.
          rrr=rrr+ &
            (1.-nharm(krfmode)*wce/(omega(krfmode)*gamma(j+1)))**2
        endif
        rrr=sqrt(rrr/div)

        alfag(j)=x(j)**2*vnorm2*diffus*(vth(ks,lr_)/clight)/rrr

        tem=nharm(krfmode)*wce/ &
            (omega(krfmode)*gamma(j)*bbpsi(l,lr_))

!.......................................................................
!     Add in the contribution to urfb (B_0,indxlr_,krfmode) (innermost loop)
!.......................................................................

        do i=i2,i1
          temc2(i)=1.
        end do
        temc2(i2)=dfloat(ifct2(j))/65535.d0
        temc2(i1)=dfloat(ifct1(j))/65535.d0

        do i=i2,i1

!     Skip contribution if outside a test window in momentum-space:
          ull0=x(j)*coss(i,l_)
          uperp0=x(j)*sinn(i,l_)
          if (vlfparmn(krfmode) > ull0 .or. &
              vlfparmx(krfmode) < ull0) then
            cycle
          elseif (vlfprpmn(krfmode) > uperp0 .or. &
              vlfprpmx(krfmode) < uperp0) then
            cycle
          endif

!     Bounce average factor:  (=1. for cqlpmod.eq."enabled"? CHECK IT)
          if (cqlpmod /= "enabled") then
            if (eqsym /= "none") then       !i.e. up-down symm
               !if not bounce interval
              if(l == lz .or. l /= lmax(i,lr_)) then
                ax=dtau(i,l,lr_)/tau(i,lr_)
              else !bounce interval: additional contribution
                ax=(dtau(i,l,lr_)+dtau(i,l+1,lr_))/tau(i,lr_)
              endif
            else  !eqsym="none"
              if (l < lz_bmax(lr_) .and. l == lmax(i,lr_)) &
                 then
                 !trapped, with tips between l and l+1 (above midplane)
                ax=(dtau(i,l,lr_)+dtau(i,l+1,lr_))/tau(i,lr_)
                !-YuP  Note: dtau(i,l+1,lr_)=0
              elseif (l > lz_bmax(lr_) .and. l == lmax(i+iyh,lr_)) &
                 then
                 !trapped, with tips between l and l-1 (below midplane)
                ax=(dtau(i,l,lr_)+dtau(i,l-1,lr_))/tau(i,lr_) !NB:l-1
                !-YuP  Note: dtau(i,l-1,lr_)=0
              else
                 !passing (i<itl), or trapped but with tips at other l;
                 !also, at l=lz_bmax, includes last trapped particle i=itl
                 !(for such particle, lmax(itl)=lz_bmax; see micxinil)
                ax=dtau(i,l,lr_)/tau(i,lr_)
              endif
            endif
          elseif (cqlpmod == "enabled") then
            ax=1.
          endif

!     Npar spectrum factor:
          rnpar=clight* &
                (1.-nharm(krfmode)*wce/(omega(krfmode)*gamma(j))) &
                /(x(j)*vnorm*cosz(i,l,lr_)/gamma(j))
!              rnfactor=
!     +        taper(rnpar,signn*vlfnpar,vlfdnpar,vlfddnpar)
          rnfactor=1.0
          indx=sinz(i,l,lr_)*argmnt(j)/bsslstp(krfmode)+1
          tem1(i)=alfag(j)*alfi(i)*abs(rnpar)*vptb(i,lr_) &
            *ax*rnfactor*temc2(i) &
            *abs(cosz1(i)*jb0(indx,krfmode) &
            +sinz1(i)*(signe*jbp1(indx,krfmode) &
            +signi*jbm1(indx,krfmode)) &
            +sinz2(i)*(signe*jbm1(indx,krfmode) &
            +signi*jbp1(indx,krfmode)))**2
          cqlb(i,j,indxlr_,krfmode)=cqlb(i,j,indxlr_,krfmode) &
                                   +tem1(i)
          tem2(i)=tem1(i)/(x(j)*coss(i,l_)) &
                  *(tem-sinn(i,l_)**2)
          cqle(i,j,indxlr_,krfmode)=cqle(i,j,indxlr_,krfmode) &
                                   +tem2(i)

        end do  !i=i2,i1

!..................................................................
!     urfc and urff have special treatment for theta0=0,pi
!..................................................................

        i2=max0(2,i2)
        i1=min0(iy-1,i1)
        do i=i2,i1

!     Skip contribution if outside a test window in momentum-space:
          ull0=x(j)*coss(i,l_)
          uperp0=x(j)*sinn(i,l_)
          if (vlfparmn(krfmode) > ull0 .or. &
              vlfparmx(krfmode) < ull0) then
            cycle
          elseif (vlfprpmn(krfmode) > uperp0 .or. &
              vlfprpmx(krfmode) < uperp0) then
            cycle
          endif

          cqlc(i,j,indxlr_,krfmode)=cqlc(i,j,indxlr_,krfmode) &
                                   +tem2(i)/sinn(i,l_)
          cqlf(i,j,indxlr_,krfmode)=cqlf(i,j,indxlr_,krfmode) &
            +tem2(i)/(x(j)*sinn(i,l_)*coss(i,l_))*(tem-sinn(i,l_)**2)
        end do ! i=i2,i1
        cqlc(1,j,indxlr_,krfmode)=0.0
        cqlc(iy,j,indxlr_,krfmode)=0.0
        cqlf(1,j,indxlr_,krfmode)=0.0
        cqlf(iy,j,indxlr_,krfmode)=0.0

!..................................................................
!     Make certain indx is within table bounds
!..................................................................

        if (indx > nbssltbl) call run_error('vlf','the Bessel function table is too short: '// &
          'nbssltbl in param_m.f90')
      end do ! j loop

!..................................................................
!     Transfer coeffs to wcqlb,..., if cqlpmod.eq."enabled"
!..................................................................

      if (cqlpmod == "enabled") then ! should be one surface
        call dcopy(iyjx,cqlb(1,1,1,krfmode),1,wcqlb(1,1,krfmode,l),1)
        call dcopy(iyjx,cqlc(1,1,1,krfmode),1,wcqlc(1,1,krfmode,l),1)
        call dcopy(iyjx,cqle(1,1,1,krfmode),1,wcqle(1,1,krfmode,l),1)
        call dcopy(iyjx,cqlf(1,1,1,krfmode),1,wcqlf(1,1,krfmode,l),1)
      endif

!..................................................................
!     End of main loop over poloidal mesh (l)
!..................................................................
    end do

!..................................................................
!     Store coeffs in cqlb... or wcqlb..., depending on cqlpmod.
!..................................................................

    if (cqlpmod /= "enabled") then

!..................................................................
!     Renormalize for code.
!..................................................................

      do j=1,jx
        do i=1,iy
          cqlb(i,j,indxlr_,krfmode)=cqlb(i,j,indxlr_,krfmode)/vnorm4
          cqlc(i,j,indxlr_,krfmode)=cqlc(i,j,indxlr_,krfmode)/vnorm4
          cqle(i,j,indxlr_,krfmode)=cqle(i,j,indxlr_,krfmode)/vnorm4
          cqlf(i,j,indxlr_,krfmode)=cqlf(i,j,indxlr_,krfmode)/vnorm4
        end do
      end do

!.......................................................................
!     Symmetrize about pi/2 in trapped region.
!.......................................................................

      do j=1,jx
        do i=itl,itu
          temp1(i,j)=cqlb(i,j,indxlr_,krfmode)
          temp2(i,j)=cqlc(i,j,indxlr_,krfmode)
          temp3(i,j)=cqle(i,j,indxlr_,krfmode)
          temp4(i,j)=cqlf(i,j,indxlr_,krfmode)
        end do
      end do
      do j=1,jx
        do i=itl,itu
          cqlb(i,j,indxlr_,krfmode)=(temp1(i,j)+temp1(iy+1-i,j))*.5
          cqlc(i,j,indxlr_,krfmode)=(temp2(i,j)-temp2(iy+1-i,j))*.5
          cqle(i,j,indxlr_,krfmode)=(temp3(i,j)-temp3(iy+1-i,j))*.5
          cqlf(i,j,indxlr_,krfmode)=(temp4(i,j)+temp4(iy+1-i,j))*.5
        end do
      end do

      ! CHECK:  cqlb*cqlf-cqlc*cqle =0 or not?
      BF_CE_0=0.d0
      do j=1,jx
        do i=1,iy
          B0F0= cqlb(i,j,indxlr_,krfmode)*cqlf(i,j,indxlr_,krfmode)
          C0E0= cqlc(i,j,indxlr_,krfmode)*cqle(i,j,indxlr_,krfmode)
          BF_CE= B0F0-C0E0
          if( abs(BF_CE) > 1.e-8*(abs(B0F0)+abs(C0E0)) ) then

            BF_CE_0=BF_CE
          endif
        enddo
      enddo
      if (BF_CE_0 /= 0.d0) call warn('vlf','the RF diffusion coefficients do not have B*F=C*E', &
        'on surface '//txt(lr_))

!.......................................................................
!     Taper diffusion over last 10 point of velocity,
!     if ineg="trunc_d"
!.......................................................................

      if (ineg == "trunc_d") then
        if (jx <= 11) call run_error('vlf','ineg="trunc_d" needs jx > 11')
        do j=jx-11,jx
          do i=1,iy
            cqlb(i,j,indxlr_,krfmode)=truncd(j)*cqlb(i,j,indxlr_,krfmode)
            cqlc(i,j,indxlr_,krfmode)=truncd(j)*cqlc(i,j,indxlr_,krfmode)
            cqle(i,j,indxlr_,krfmode)=truncd(j)*cqle(i,j,indxlr_,krfmode)
            cqlf(i,j,indxlr_,krfmode)=truncd(j)*cqlf(i,j,indxlr_,krfmode)
          end do
        end do
      endif

!..................................................................
!     Store coeffs in cqlb... or wcqlb..., depending on cqlpmod.
!..................................................................

    elseif (cqlpmod == "enabled") then

!..................................................................
!     Renormalize for code.
!..................................................................
      do l=1,lz

        do j=1,jx
          do i=1,iy
            wcqlb(i,j,krfmode,l)=wcqlb(i,j,krfmode,l)/vnorm4
            wcqlc(i,j,krfmode,l)=wcqlc(i,j,krfmode,l)/vnorm4
            wcqle(i,j,krfmode,l)=wcqle(i,j,krfmode,l)/vnorm4
            wcqlf(i,j,krfmode,l)=wcqlf(i,j,krfmode,l)/vnorm4
          end do
        end do

!..................................................................
!     NO Symmetrization about the pass/trapped boundary.
!..................................................................

!..................................................................
!     Taper diffusion over last 10 point of velocity,
!     if ineg="trunc_d"
!..................................................................

        if (ineg == "trunc_d") then
          if (jx <= 11) call run_error('vlf','ineg="trunc_d" needs jx > 11')
          do j=jx-11,jx
            do i=1,iy
              wcqlb(i,j,krfmode,l)=truncd(j)*wcqlb(i,j,krfmode,l)
              wcqlc(i,j,krfmode,l)=truncd(j)*wcqlc(i,j,krfmode,l)
              wcqle(i,j,krfmode,l)=truncd(j)*wcqle(i,j,krfmode,l)
              wcqlf(i,j,krfmode,l)=truncd(j)*wcqlf(i,j,krfmode,l)
            end do
          end do
        endif

      end do

!..................................................................
!     End of if on cqlpmod
!..................................................................

    endif

!..................................................................
!     End of main loop over modes and harmonics
!..................................................................

  end do !  krfmode=1,mrfn ! loop over wave modes.

  return
end subroutine vlf

end module vlf_mod
