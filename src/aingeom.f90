module aingeom_mod
  use error_m, only: run_error

  use eqalloc_mod, only: eqalloc
  use eqcoord_mod, only: eqcoord
  use eqelpse_mod, only: eq_miller_set, eqelpse
  use equilib_mod, only: equilib
  use flxfn_mod, only: flxfn
  implicit none
  private
  public :: aingeom

contains

subroutine aingeom
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use equil_m
  use work_m
  use mpi_m
  use param_m, only: dp
  integer :: niter, nn
  real(dp) :: dum, gsa1, gsa2, gsd, gsddzb, gsdnzb, gsn, gszbcorr, gszbn, relerr, rst, &
    toll, zst

!..................................................................
!     This routine is called repeatedly from tdinitl, for the
!     range of values of lr_=lrzmax,1,-1.
!
!     aingeom controls the flux surface geometry and sets up magnetic
!     fields, bpsi=(B(z))/B(0)); it also calls the "eq"uilibrium module
!     which utilizes an MHD equilibrium code "eqdsk" file, if required.
!     A heuristic mirror scenario (supplied by Gary Smith, LLNL) is also
!     available.
!..................................................................

!..................................................................
!     Toroidal scenario first.
!..................................................................

!BH151202 Attempting to get code working with machine.eq.'mirror'
  if ((machine == "toroidal").or.(machine == "mirror")) then

!Following makes more sense[BH:990816]    if (l_.eq.lrzmax) call eqalloc
    if (lr_ == lrzmax) call eqalloc

!..................................................................
!     If the "eq"uilibrium module is utilized...
!..................................................................

    !YuP[2020-01-29] Moved definition of symm here,
    ! before "if (eqmod.eq."disabled") go to 1010"
    ! Need to check how "symm" is used in case of eqmod="disabled".
    !YuP[03/26/2015] Define symm, to be used throughout the code
    if (eqsym /= "none") then
       ! up-dn symmetry: everything is evaluated over 1/2 surface
      symm=2.d0
      ! Factor symm=2 is because solrz(l,ll),solzz(l,ll) is
      ! over half-surface, and so is ddarea,ddvol,
      ! and also vtau_fow() or tau() are evaluated over half-orbits.
    else
      symm=1.d0
    endif

    if (eqmod == "disabled") go to 1010

!..................................................................
!     Determine orbit information from equilibrium psi
!     eqsource="ellipse" provides a primitive method for forcing
!     elliptical cross sections...it is a debugging tool and not
!     a standard running mode.
!..................................................................

    if (eqsource == "ellipse") then
      call eqelpse ! Set er(ir),ez(iz) grids and epsi(ir,iz)
    elseif (eqsource == "miller") then
      call eq_miller_set ! Set er(ir),ez(iz) grids and epsi(ir,iz)
    elseif (eqsource == "mirror1") then
      call run_error('aingeom','eqsource="mirror1" is not available in this version')
    elseif (eqsource == "eqdsk"   .or. &  !Includes machine="mirror"
            eqsource == "topeol"  .or. &
            eqsource == "tsc"   ) then
      ! Set Equilibrium by reading corresponding data file:
      dum=0.d0
      call equilib(dum,dum,0,dum,dum,dum,dum) ! setup
      ! Called with index=0 for setup.
    else
      call run_error('aingeom','eqsource="'//trim(eqsource)//'" should be "ellipse", "miller", '// &
        '"eqdsk", "topeol" or "tsc"')
    endif

    call eqcoord !-> eqfndpsi -> eqorbit -> trace flux surface

!..................................................................
!     btor is the magnetic field at the nominal magnetic axis - radmaj
!     bpsi is mod B(z) / mod B (midplane)
!.....................................................................

    if (eqsym /= "none") then
       ! up-dn symmetry: everything is evaluated over 1/2 surface
      psimx(lr_)=bpsi(lorbit(lr_),lr_)
    else
      psimx(lr_)=bpsi_max(lr_)  !=bpsi(lbpsi_max(lr_))
    endif

    if (trapmod == "enabled") then
!          Reduce B/B_min by the amount trapredc*(B/B_min-1.)
!          This is for purposes of heuristic check of trapping effects.
      psimx(lr_)=psimx(lr_)-trapredc*(psimx(lr_)-1.)
    endif

!..................................................................
!     Define: On the flux surface of interest we have
!     bthr(lr_) - the poloidal magnetic field at theta-poloidal = pi/2.
!     btoru(lr_) - the toroidal magnetic field at the same position. The
!     radial coordinate erhocon(lr_)=rovera(lr_)*rhomax.
!.....................................................................

    if(machine == "mirror")then
      etll0(lr_)=1.d0 ! any number; not used.
    else
      etll0(lr_)=1./sqrt(1.+(bthr(lr_)/btoru(lr_))**2)
    endif

!..................................................................
!     btor0(lr_),bthr0(lr_), and bmod0(lr_) are the toroidal, poloidal and
!     total magnetic fields at the outer midplane of the flux
!     surface. They are defined in module "eq".
!..................................................................

    bmod0(lr_)=sqrt(btor0(lr_)**2+bthr0(lr_)**2)

    if(machine == "toroidal")then
       ! Define qsafety(lr_) == the safety factor.
!BH020914   Still very inaccurate.  Interpolate from the eqdsk data.
      itab(1)=1
      itab(2)=0
      itab(3)=0
      call terp1(nfp,psiar,qar,d2qar,epsicon(lr_),1,tab,itab)
      !sub terp1(n, x,   f,       w,        y,       int,tab,itab)
      !             x(n),f(n*int),w(n*int), y_scalar,1,  tab(3),itab(3)

      qsafety(lr_)=tab(1)
    else
      qsafety(lr_)=1.d0 ! just any value for a mirror machine
    endif

!....................................................................
!     eps0 and eps(lr_) are the inverse aspect ratios at the plasma
!     edge and for the relevant flux surface respectively.
!     old bug: eps(lr_)=rovera(lr_)*radmin/radmaj (radmin=rhomax)
!     new def: eps(lr_)=(Rmax-Rmin)/(Rmax+Rmin) of each flux surface
!.....................................................................
    if(machine == "mirror")then
      eps0= 1.d0      ! Not relevant: any number
      eps(lr_)= 1.d0  ! Not relevant: any number
    else
      eps0=rgeomp / r0geomp
      eps(lr_)=rgeom(lr_) / r0geom(lr_)
    endif
!
    go to 1011

!..................................................................
!     Below:
!     Standard toroidal circular geometry - does not utilize "eq" module
!..................................................................

1010 continue ! handle to skip lines 51-133, if(eqmod.eq."disabled")
    ! Now - the case of eqmod='disabled', up to 1011_continue
!....................................................................
!     eps0 and eps(lr_) are the inverse aspect ratios at the plasma
!     edge and for the relevant flux surface respectively.
!.....................................................................

    if(lr_ == lrzmax)then  !YuP[2020-01-29] Added, for eqmod='disabled'
      !Note: aingeom is called for each lr_, in descending order
      rmag=radmaj
      zmag=0.d0  !YuP[2020-01-29] Added, for eqmod='disabled'
      rmincon=radmaj-0.5*rbox !YuP[2020-01-29] Added, for eqmod='disabled'
      rmaxcon=radmaj+0.5*rbox !YuP[2020-01-29] Added, for eqmod='disabled'
      ! Set er() and ez() grids, for eqmod='disabled'
      zst=zbox/(nnz-1)
      rst=rbox/(nnr-1)
      er(1)=rmincon
      ez(1)=-0.5*zbox
      do nn=2,nnr
        er(nn)=er(nn-1)+rst
      enddo
      do nn=2,nnz
        ez(nn)=ez(nn-1)+zst
      enddo
      psimag=flxfn(0.d0) !YuP[2020-01-31] Added, for eqmod=disabled
      psilim=flxfn(1.d0) !YuP[2020-01-31] Added, for eqmod=disabled
    endif  !YuP[2020-01-29] Added, for eqmod='disabled'

    rhomax=radmin
    rgeomp=radmin
    rgeom(lr_)=rovera(lr_) * radmin
    zgeomp=radmin
    zgeom(lr_)=rovera(lr_) * radmin
    r0geomp=radmaj
    r0geom(lr_)=radmaj
    rpcon(lr_)=r0geom(lr_) + rgeom(lr_)
    rmcon(lr_)=r0geom(lr_) - rgeom(lr_)

    zpcon(lr_)=0.
    zmcon(lr_)=0.
    eps0=radmin/radmaj
    eps(lr_)=rovera(lr_)*radmin/radmaj

    erhocon(lr_)=rovera(lr_)*radmin
    areacon(lr_)=pi*erhocon(lr_)**2
    volcon(lr_)=2.*pi*rmag*areacon(lr_)

!.....................................................................
!     psimx(lr_) is the maximum value of bpsi (R+a/R-a)
!.....................................................................

    psimx(lr_)=(1.+eps(lr_)) / (1.-eps(lr_))
    if (trapmod == "enabled") then
!          Reduce B/B_min by the amount trapredc*(B/B_min-1.)
!          This is for purposes of heuristic check of trapping effects.
      psimx(lr_)=psimx(lr_)-trapredc*(psimx(lr_)-1.)
    endif

!.....................................................................
!     Define - On the flux surface of interest we have:
!     bthr(lr_) is the poloidal magnetic field at theta-poloidal = pi/2.
!     btoru(lr_) is the toroidal magnetic field at the same position. The
!     radial coordinate is rovera(lr_)*radmin.
!     call routine to compute bthr(lr_) btor..
!.....................................................................

    btoru(lr_)=btor
    psir=flxfn(rovera(lr_)) !-> also, get bthr(lr_) [poloidal field]
    etll0(lr_)=1./sqrt(1.+(bthr(lr_)/btoru(lr_))**2)

!.....................................................................
!     btor0(lr_), bthr0(lr_) and bmod0(lr_) are the toroidal, poloidal and
!     magnetic fields at the outer midplane of the flux surface (R+r/a
!.....................................................................

    btor0(lr_)=btor/(1.+eps(lr_))
    bthr0(lr_)=bthr(lr_)/(1.+eps(lr_)) ! bthr is from func.flxfn (in the data modules)
    bmod0(lr_)=sqrt(btor0(lr_)**2+bthr0(lr_)**2)
    bmidplne(lr_)=bmod0(lr_)

!.....................................................................
!     qsafety(lr_) is the safety factor..
!.....................................................................

    qsafety(lr_)=rgeom(lr_)*btoru(lr_) / (r0geom(lr_)*bthr(lr_))

!.....................................................................
!     zmax(lr_) is the maximum gyro-orbit field length
!.....................................................................

    zmax(lr_)=qsafety(lr_)*pi*radmaj*bmod0(lr_)/btor0(lr_)

!-----------------------------------------------------------------------
!     psiavg(i,lr_)=<bpsi**i >, onovrp(i,lr_)=<1/R**i>, fpsi(lr_)=R*B_tor
!     psiovr(lr_)=<bpsi/R> (=psifct*onovrp(1,lr_))
!     onovpsir3(lr_)=<1./(bpsi*r**3)>
!-----------------------------------------------------------------------

    psiovr(lr_)=(1.+eps(lr_)) / sqrt(1.-eps(lr_)**2)/r0geom(lr_)
    psiavg(1,lr_)=1. + eps(lr_)
    psiavg(2,lr_)=(1.+eps(lr_))**2 / sqrt(1.-eps(lr_)**2)
    onovrp(1,lr_)=1. / r0geom(lr_)
    onovrp(2,lr_)=1. / r0geom(lr_)**2 / sqrt(1.-eps(lr_)**2)
    fpsi(lr_)=r0geom(lr_) * btoru(lr_)
    flxavgd(lr_)=zmax(lr_) / bmod0(lr_) / psiavg(1,lr_)
    onovpsir3(lr_)=onovrp(2,lr_)/rpcon(lr_)
    epsicon(lr_)=psir  !YuP[2020-01-31] Added, for eqmod=disabled
    equilpsi(lr_)=psir !YuP[2020-01-31] Added, for eqmod=disabled

1011 continue

    zmaxi(lr_)=1.0/ zmax(lr_)
    pibzmax(lr_)=  pi*zmaxi(lr_)

!.....................................................................
!     If this is a mirror machine use Gary Smith's model for the
!     bpsi (magnetic field) dependence..
!.....................................................................

  else if (machine == "mirror") then

    eps(lr_)=(rmirror-1.)/(rmirror+1.)
    psimx(lr_)=(1.+eps(lr_))/(1.-eps(lr_))
    if (trapmod == "enabled") then
!          Reduce B/B_min by the amount trapredc*(B/B_min-1.)
!          This is for purposes of heuristic check of trapping effects.
      psimx(lr_)=psimx(lr_)-trapredc*(psimx(lr_)-1.)
    endif
    if (psimodel == "smith") then
      toll=1.e-12
      niter=0
      gsla2=gsla*gsla
      gslb2=gslb*gslb
      gszb=zmax(lr_)*(1.+gslb2/(zmax(lr_)**2-(rmirror-1.)*gsla2))
      gsa1=zmax(lr_)/gsla2
      gsa2=(rmirror-1.-(zmax(lr_)/gsla)**2)/gslb2
20    continue
      gszb2=gszb*gszb
      gszm=zmax(lr_)-gszb
      gszm2=gszm*gszm
      gszp=zmax(lr_)+gszb
      gszp2=gszp*gszp
      gsem=exp(-gszm2/gslb2)
      gsep=exp(-gszp2/gslb2)
      gseb=exp(-gszb2/gslb2)
      gsn=gszm*gsem+gszp*gsep
      gsdnzb=(2.*gszm2/gslb2-1.)*gsem-(2.*gszp2/gslb2-1.)*gsep
      gsd=2.*rmirror*gseb-gsem-gsep
      gsddzb=2.*(-rmirror*gszb*gseb-gszm*gsem+gszp*gsep)/gslb2
      gszbcorr=((gsa1*gsd)/(gsa2*gsn)+1.)/(gsdnzb/gsn-gsddzb/gsd)
      gszbn=gszb-gszbcorr
      relerr=abs((gszbn-gszb)/gszb)
      gszb=gszbn
      if (relerr < toll) then
        gszb2=gszb*gszb
        gszm=zmax(lr_)-gszb
        gszm2=gszm*gszm
        gszp=zmax(lr_)+gszb
        gszp2=gszp*gszp
        gsem=exp(-gszm2/gslb2)
        gsep=exp(-gszp2/gslb2)
        gseb=exp(-gszb2/gslb2)
        gsb=(1.+(zmax(lr_)/gsla)**2-rmirror)/(2.*rmirror*gseb &
          -gsem-gsep)
        gsnm=1.+2.*gsb*gseb
      else
        niter=niter+1
        if (niter > 100) call run_error('aingeom','psimodel="smith": no convergence for rmirror')
        goto 20
      endif
    endif ! (psimodel.eq."smith")

    if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
      if (lserial) write(*,*)'aingeom/psimodel=smith : gsb,gszb,gsnm=', &
          gsb,gszb,gsnm
      if (lserial) write(*,*)'aingeom/psimodel=smith : ez(1),ez(nnz)=', &
          ez(1),ez(nnz)
    endif

  else  ! machine=...

    call run_error('aingeom','machine="'//trim(machine)//'" should be "toroidal" or "mirror"')

  endif ! machine=...

  return
end subroutine aingeom

end module aingeom_mod
