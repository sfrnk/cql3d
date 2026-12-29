module micxinit_mod
  use error_m, only: run_error, txt, warn

  use micgetr_mod, only: micgetr
  use tdtry_mod, only: tdtry
  implicit none
  private
  public :: micxinit

contains

subroutine micxinit
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use cqlp_m
  use diag_m
  use equil_m
  use mpi_m
  use plot_m
  use solver_m
  use urf_m
  use param_m, only: dp
  integer :: i, ii, ilower, ilzhfs, inew, iotalim, itx, iupper, iy1, iyh1, j, &
    j_thermal, jflh, jflwr, jj, jmdl1, k, ksingul, l, ll, ntot
  real(dp) :: dypi, dyy, hm, htfg, hu, hx, hxfg, pctg, ram, sa, sb, taper, vth_l, xpi, &
    zdy, zt
  save

!..................................................................
!     Called repeatedly from tdinitl with ll=lrors,1,-1; tdnflxs(ll)
!
!     This routine determines certain constants and the fundamental
!     meshes. These meshes are x (momentum/rest mass or speed),
!     and y(pitch angle,l_).
!     These meshes are tailored to suit
!     requirements specified by the user in the namelist input.
!
!     It also defines related mesh quantities such as sinn, coss, dy,..
!..................................................................

!.......................................................................

  iotalim=jx
  if(iy > jx) iotalim=iy
  if(iotalim < 200) iotalim=200
  if(mx > iotalim) iotalim=mx
  iotalim=iotalim+2

!..................................................................
!     IOTA and REALIOTA are only dimensioned (0:750)xxx   (0:6400)
!..................................................................

  if(iotalim >= 6400) then
    call run_error('micxinit','iy, jx or mx is too large for iota(0:6400)')
  endif
  do i=0,iotalim
    iota(i)=i
  end do
  do i=0,iotalim
    realiota(i)=dfloat(i)
  end do

!..................................................................
!     Define the pitch angle mesh, y(i,l_).
!
!     itl and itu will be the indices of the lower (upper) pass/trap
!     boundary. The theta (y) mesh will have the following
!     characteristics: y(1,l_)=0. y(itl,l_)=thb(l_) (p/t bndry).
!     y(iyh,l_) last mesh pt before pi/2. No mesh pt at pi/2.
!     IF tfac.ge.0.:
!     y(itl-1,l_) and y(itl+1,l_) positioned by input tbnd(1) to be
!     very close to y(itl,l_) to create a boundary sliver region.
!     tfac is a geometric mesh factors like tfacz.
!     IF tfac.lt.0., then use |tfac| for mesh factor, and
!       DO NOT create boundary sliver region [for transp="enabled"
!                                    using soln_method.ne."direct"].
!     The y mesh can be specified in a number of ways:
!     If meshy="free" the various theta meshes on the flux surfaces
!     are independent. A number of options are available on how
!     to construct the mesh (see tfac, yreset, etc below).
!     If meshy="fixed_mu" or "fixed_y", then in the former case
!     y(i,l_) for all i have the same adiabatic invariant mu (except
!     for the complication caused by the p/t interface); in the latter
!     case y(i,l_) indep of l_  (except for the complication arising
!     from the p/t interface. See array idx(i,l_)).
!..................................................................

  if (eqsym == "none") then  !Only if eqmod.eq."enabled",
    ilzhfs=lz_bmax(lr_)
  else
    ilzhfs=lz
  endif
  if (cqlpmod == "enabled" .and. numclas == 1) ilzhfs=lz/2+1
  !YuP[2025-12-12] added cqlpmod.eq."enabled" in the above line
  tbnd(l_)=tbnd(1)

  if (meshy /= "free") then

    call tdtry !meshy "fixed_y" or "fixed_mu" (cqlpmod=enabled or disabled)
    !OUT: iyh_(l_)  iy_(l_)  itl_(l_)  itu_(l_)  iyjx_(l_)   y(i,l_)

  else if (cqlpmod /= "enabled") then  !meshy.eq."free"

!..................................................................
!     meshy=free and cqlpmod="disabled".
!     Pack in theta mesh points if yreset="enabled".
!**    [Not working at present, and if "enabled" will be reset to
!**     "disabled" in ainsetva.f90, for lrz>1.]
!..................................................................

    iyh1=iyh
    if (yreset == "enabled") iyh1=iyh-numby
    iy1=2*iyh1
    xpi=half*pi
    thb(l_)=asin(sqrt(1./bbpsi(ilzhfs,lr_)))
    pctg=2.*thb(l_)/pi
    itl=(.85*pctg+.15)*iyh1
    inew=iy/2+itl-1
    if (inew == (inew/2)*2) itl=itl-1
    if (itl >= iyh1-3) itl=iyh1-3
    if (itl < 4) itl=4
    itx=itl-1
    itu=iy1+1-itl
    y(1,l_)=0.
    htfg=abs(tfac)*(thb(l_)/(itx-1))   ! ?? or abs(tfac) ??
    y(itx,l_)=thb(l_)
    y(itx-1,l_)=thb(l_)-htfg
    call micgetr(itx,thb(l_),htfg,ram,ksingul)
    if (ksingul == 1) call run_error('micxinit','no mesh for passing particles with tfac='// &
      txt(tfac)//', iy='//txt(iy))
    do i=itx-2,2,-1
      y(i,l_)=y(i+1,l_)+ram*(y(i+1,l_)-y(i+2,l_))
    end do
    dypi=(xpi-thb(l_))*half/(iyh1-itl)
    y(itl+1,l_)=thb(l_)
    htfg=abs(tfac)*((xpi-dypi-thb(l_))/(iyh1-itl-1))   ! or abs(tfac) ??
    y(itl+2,l_)=htfg+thb(l_)
    call micgetr(iyh1-itl,xpi-dypi-thb(l_),htfg,ram,ksingul)
    if (ksingul == 1) call run_error('micxinit','no mesh for trapped particles with tfac='// &
      txt(tfac)//', iy='//txt(iy))
    do i=itl+3,iyh1
      y(i,l_)=y(i-1,l_)+ram*(y(i-1,l_)-y(i-2,l_))
    end do
    sa=y(itl+2,l_)-thb(l_)
    sb=thb(l_)-y(itx-1,l_)
    zt=sa
    if (sb < sa) zt=sb
    if (zt < tbnd(l_)) tbnd(l_)=zt*.5
    y(itl,l_)=thb(l_)
    y(itl-1,l_)=thb(l_)-tbnd(l_)
    y(itl+1,l_)=thb(l_)+tbnd(l_)

!DIR$ IVDEP
    do i=1,iyh1
      y(iy1+1-i,l_)=pi-y(i,l_)
    end do
    if (yreset == "enabled") then
      do i=1,iyh1
        if (y(i,l_) > ylower) go to 601
      end do
601   if(i > iyh1) call run_error('micxinit','yreset: ylower is beyond the pitch angle mesh')
      ilower=i
      do i=ilower,iyh
        if (y(i,l_) >= yupper) go to 603
      end do
603   continue
      if (y(i,l_) == yupper) yupper=yupper-1.e-6
      iupper=i
      if (ilower < itl-1 .and. iupper < itl-1) go to 620
      if (ilower > itl+1 .and. iupper > itl+1) go to 620
      if (yupper < y(iyh1,l_)) go to 620
      call run_error('micxinit','yreset: the trapped-passing boundary is between ylower and yupper')
620   continue
      ntot=numby+(iupper-ilower)
      dyy=(yupper-ylower)/(ntot-1)
      if(iyh1 <= iupper) then
        y(iyh,l_)=y(iyh1,l_)
      else
        do i=0,iyh1-iupper
          y(iyh-i,l_)=y(iyh1-i,l_)
        end do
      endif
      if(ilower /= (numby+iupper)) then
        y(ilower,l_)=ylower
        do i=ilower+1,ilower+ntot-1
          y(i,l_)=y(i-1,l_)+dyy
        end do
      endif
    endif  !On yreset.eq."enabled"

!DIR$ IVDEP
    do i=1,iyh
      y(iy+1-i,l_)=pi-y(i,l_)
    end do
    do i=1,iyh
      if (abs (y(i,l_)-thb(l_)) < 1.e-10) itl=iota(i)
    end do
    itu=iy+1-itl

  else  !on meshy.ne."free",etc ! (cqlpmod.eq."enabled")
!.......................................................................
!     y mesh for CQLP case, for meshy="free"
!.......................................................................

    zdy=pi/(iy-1)
    iyh=iy/2
    do i=1,iy
      y(i,l_)=dfloat(i-1)*zdy !equidistant grid that includes 0 & pi
    end do
    thb(l_)=asin(sqrt(psis(l_)/bbpsi(ilzhfs,lr_)))
    do i=1,iyh
      if (y(i,l_) > thb(l_)) go to 652
    end do
652 itl=i-1
    itu=iy+1-itl
!     tbnd set to offset from thb
    tbnd(l_)=thb(l_)-y(itl,l_)
    !default: tbnd(1)=.002, tbnd(2:lrorsa)=0.

  endif  !On meshy.ne."free",etc

  if (meshy == "free") then !YuP[2021-03-04] Added if().
   ! For meshy="fixed_mu" or "fixed_y",
   ! the following values are set inside subr. tdtry,
   ! and they can be quite different from these values:
   ! (example: iy_() can be smaller than iy for "fixed_mu")
    iy_(l_)=iy
    iyh_(l_)=iyh
    iyjx_(l_)=iy*jx
    itl_(l_)=itl
    itu_(l_)=itu
    y(1,l_)=0.d0
    y(iy,l_)=pi
  endif

  if(symtrap == "enabled") then
     !Number of indep theta pts, for symmetric trapped region
    inew_(l_)=iy_(l_)/2+itl_(l_)-1
  else
    inew_(l_)=iy_(l_) !general case (not symmetric trapped reg.)
  endif
  inewjx_(l_)=inew_(l_)*jx         !Number eqns for l_

  if(cqlpmod /= "enabled")then !YuP[2021-03-04] Added if().
  !No problem for CQLP, so - do not print this warning.
    if (itl_(l_) == iyh_(l_)) then
      call warn('micxinit','a surface has itl=iyh, for which impavnc0 and others have '// &
        'problems. Use a larger rya(1) or iy','(surface '//txt(lr_)//')')
    endif
  endif

!..................................................................
!     Create the momentum/rest mass or speed mesh x.
!..................................................................

  if (xfac >= 0.) then

    x(1)=0.
    x(jx)=xmax
    hx=xmax/(jx-1)
    hxfg=xfac*hx
    x(2)=hxfg   !Spacing between first mesh points is
                !xfac*hx, where hx is uniform spacing increment.
    call micgetr(jx,xmax,hxfg,ram,ksingul)
    if (ksingul == 1) call run_error('micxinit','no momentum mesh with xfac='//txt(xfac)// &
      ', jx='//txt(jx))
    do j=3,jx-1
      x(j)=x(j-1)+ram*(x(j-1)-x(j-2))
    end do
  else
    jlwr=xpctlwr*jx
    if(jlwr < 3) jlwr=3
    hx=xlwr/(jlwr-1)
    x(1)=0.
    do j=2,jlwr
      x(j)=hx*(j-1)
    end do
    jmdl1=xpctmdl*jx
    jmdl=jmdl1+jlwr
    if (tandem == "enabled") then
      jmdl1=jx-jlwr
      jmdl=jx
    endif
    hm=(xmdl-xlwr)/jmdl1
    do j=jlwr+1,jmdl
      x(j)=x(j-1)+hm
    end do
    if (tandem == "enabled") then
      x(jx)=xmax
      goto 203
    endif
    hu=(xmax-xmdl)/(jx-jmdl)
    do j=jmdl+1,jx
      x(j)=x(j-1)+hu
    end do
203 continue
  endif

![2022-03-19] Set up mesh for parallel momentum/mass.
!     This is only needed for plots of F_par (reduced distr func)
!     as a function of x_par; see pltf_fpar (pltfile).
!     This setup of xl() and xlm() arrays is done in fle_*** subroutines,
!     it is reproduced below.
!     Why we need it here - because not always pltf_fpar is called at n=0,
!     but the 'xl'=xlm array is saved at n=0 only.
  jflh=(jfl+1)/2 !jfl is set in namelist, then adjusted to odd value
  if(xlfac >= 0.)then !xlfac can be 1(uniform), <1, >1, etc
    xl(1)=-xmax !xmax=1. by default
    xl(jflh)=0.
    xl(jfl)=xmax
    hx=xmax/(jfl-jflh)
    hxfg=xlfac*hx
    xl(jflh+1)=hxfg
    xl(jflh-1)=-hxfg
    call micgetr(jflh,xmax,hxfg,ram,ksingul)
    if (ksingul == 1) call run_error('micxinit','no mesh for fle with xlfac='//txt(xlfac)// &
      ', jfl='//txt(jfl))
    do j=jflh+2,jfl-1
      xl(j)=xl(j-1)+ram*(xl(j-1)-xl(j-2))
      jj=jfl+1-j
      xl(jj)=-xl(j)
    enddo
  else !xlfac
    jflwr=xlpctlwr*jflh !xlpctlwr=.1 by default
    if(jflwr < 3) jflwr=3
    hx=xlwr/(jflwr-1) !xlwr=1./43. by default
    xl(jflh)=0.
    do j=jflh+1,jflh-1+jflwr
      xl(j)=hx*(j-jflh)
    enddo
    jmdl1=xlpctmdl*jflh !xlpctmdl=.4 by default
    jmdl=jmdl1+jflwr
    hm=(xlmdl-xllwr)/jmdl1 ! xlmdl=.25,xllwr=1./43. by default
    do j=jflh+jflwr,jflh-1+jmdl
      xl(j)=xl(j-1)+hm
    enddo
    hu=(xmax-xlmdl)/(jflh-jmdl)
    do j=jflh+jmdl,jfl
      xl(j)=xl(j-1)+hu
    enddo
    do j=jflh+1,jfl
      jj=jfl+1-j
      xl(jj)=-xl(j)
    enddo
  endif ! xlfac
  do j=1,jfl-1
    xlm(j)=0.5*(xl(j)+xl(j+1)) !This is used for plots Fpar(xlm)
    dxl(j)=xl(j+1)-xl(j)
  enddo
  xlm(0)=xl(1)-0.5*dxl(1)
  xlm(jfl)=xl(jfl)+0.5*dxl(jfl-1)
  dxl(0)=dxl(1)
  dxl(jfl)=dxl(jfl-1)
![2022-03-19] Done Set up mesh for parallel momentum/mass.

  !YuP [02-25-2016]
  !Check that there are sufficient number of v-grid points
  !over thermal part of the distribution (at least 3 points).
  ! If not, print warning.
  do k=1,ngen
    do j=jx,1,-1 ! scan backward
      if(cqlpmod /= "enabled")then
        vth_l= vth(k,lr_)
        ll=lr_
      else !(cqlpmod.eq."enabled") ! YuP[2021-02-26]
        vth_l= vthpar(k,ls_)
        ll=ls_
      endif
      if(vth_l <= x(j)*vnorm)then
        j_thermal=j !it is such j that v(j_thermal) is just below vth()
      endif
    enddo
    if (lroot) then
      write(*,'(a)')"=================================================="
      write(*,'(a,3i4,2f13.8)') &
        "micxinit: k,ll, j_thermal, x(j_thermal), vth/vnorm =", &
        k, ll, j_thermal, x(j_thermal), vth_l/vnorm
    endif
    if (j_thermal < 3) call warn('micxinit','the momentum mesh is too coarse for the thermal '// &
      'particles, the solution may become unstable. Consider a larger jx or xfac < 1', &
      '(species '//txt(k)//', surface '//txt(ll)//': '//txt(j_thermal)//' points)')
  enddo ! k=1,ngen

!.......................................................................
!l    3. The fundamental arrays are determined above. Derivative
!     and ancillary mesh arrays are determined below.
!     Compute arrays used in differencing.
!.......................................................................

!.......................................................................
!l    3.1 Define the mesh point centered integration coefficients
!     employed for orbit field line integrals, z mesh defined in micxiniz
!.......................................................................

  do l=2,lz-1
    dz(l,lr_)=(z(l+1,lr_)-z(l-1,lr_))*.5
  end do
  dz(1,lr_)=(z(2,lr_)-z(1,lr_))*.5
  dz(lz,lr_)=(z(lz,lr_)-z(lz-1,lr_))*.5
  if(cqlpmod == "enabled")then ! For CQLP only
    if (sbdry == "periodic")then !YuP/was: .and. transp.eq."enabled") then
      !YuP: For sbdry="periodic", we could always set this
      !(i.e., transp or no transp, should not matter):
      dz(1,lr_)=2.*dz(1,lr_)
      dz(lz,lr_)=dz(lz,lr_)+0.5*(z(2,lr_)-z(1,lr_))
    endif
  endif

!.......................................................................
!l    3.2 Define speed integration meshes dx** and their inverses ex**
!.......................................................................
!BH081018:  Using new coding from cql3d_bipointered_ngena2_multiUR,
!BH081018:  since it is a bit cleaner.
  do j=1,jxm1
    dxp5(j)=x(j+1)-x(j)
    xmidpt(j)=x(j)+dxp5(j)*.5
  end do
  xmidpt(jx)=x(jx)
  dxp5(jx)=0.
!BH080910:  Have removed equivalence of dxp5/dxm5
  dxp5(0)=0.
  do j=1,jx+1
    dxm5(j)=dxp5(j-1)
  enddo

!BH080910:  Have removed equivalence of exp5/exm5
  do j=1,jxm1
    exp5(j)=1./dxp5(j)
  end do
  exp5(jx)=0.
  exp5(0)=0.
  do j=1,jx+1
    exm5(j)=exp5(j-1)
  enddo

  do j=1,jx
    dx(j)=.5*(dxp5(j)+dxm5(j))
    dxi(j)=one/dx(j)
    xsq(j)=x(j)**2
    xcu(j)=x(j)**3
!     The following looks a little fishy to me, but check it
!     out later. Why skip j=1 case?  (BobH: 970720)
    if (j > 1) then
      xi(j)=one/x(j)
      x2i(j)=xi(j)**2
      x3i(j)=xi(j)*x2i(j)
    endif
    if (j < jx) then ! YuP-101227: modified to include j=1
      xcenter(j)=(x(j)+x(j+1))*.5
      xcensq(j)=xcenter(j)**2
      xcent3(j)=xcenter(j)**3 ! YuP-101227: added
    endif
  end do
!%OS  dx(jx) should be equal to 0.5*dxm5(jx) ? => next line commented

!..................................................................
!     determine additional arrays used for integration over velocity.
!..................................................................
  do j=1,jx
    cint2(j)=dx(j)*xsq(j)
  end do
  cint2(1)=x(2)**3/24.

!.......................................................................
!l    3.3 Define theta integration coefficients dy** and their inverses.
!.......................................................................
  iyh=iyh_(l_) !YuP[2021-03-04] iyh-->iyh_(l_)
  !For meshy="fixed_mu", iy_(l_) can be smaller than iy at some l_.
  !But don't use iy=iy_(l_) here! It will overwrite iy,
  !which is the namelist value, and iy is used to set dimensions
  !of many arrays.
  do i=1,iyh
    dyp5(i,l_)=y(i+1,l_)-y(i,l_)
    ii=i+1
    dym5(ii,l_)=y(ii,l_)-y(ii-1,l_)
  end do
  dym5(iyh,l_)=y(iyh,l_)-y(iyh-1,l_)
  dym5(1,l_)=0.
  dyp5(0,l_)=0.
  dyp5(iy_(l_),l_)=0.
  do i=1,iyh
    eyp5(i,l_)=1./dyp5(i,l_)
    ii=i+1
    eym5(ii,l_)=1./dym5(ii,l_)
  end do
  do i=iyh+1,iy_(l_)-1  !YuP[2021-03-04] iy-->iy_(l_)
    dyp5(i,l_)=dyp5(iy_(l_)-i,l_)
    eyp5(i,l_)=eyp5(iy_(l_)-i,l_)
    dym5(i,l_)=dym5(iy_(l_)-i+2,l_)
    eym5(i,l_)=eym5(iy_(l_)-i+2,l_)
  end do
  dym5(iy_(l_),l_)=y(iy_(l_),l_)-y(iy_(l_)-1,l_)
  eym5(iy_(l_),l_)=1./dym5(iy_(l_),l_)
  eyp5(0,l_)=0.
  eyp5(iy_(l_),l_)=0.
  eym5(1,l_)=0.
  do i=1,iy_(l_)
    dy(i,l_)=.5*(dym5(i,l_)+dyp5(i,l_)) !end points are 1/2 of other dy
    dyi(i,l_)=one/dy(i,l_)
!..................................................................
!     determine cosine and sine arrays.
!..................................................................
    sinn(i,l_)=sin(y(i,l_))
    coss(i,l_)=cos(y(i,l_))
    tann(i,l_)=sinn(i,l_)/coss(i,l_)
  end do
  coss(1,l_) = 1.d0
  coss(iy_(l_),l_)=-1.d0  ! YuP: Why needed?

  do i=1,iy_(l_)-1
    ymid(i,l_)=y(i,l_)+dyp5(i,l_)*.5
  end do
! ymid is used in luf (or luf_bin) searches only.
! The value of ymid(1,#) should be  0 + dyp5(1,#)*.5,
! similar to internal points.
! With ymid(1,l_)=y(1,l_)=0  as was defined above,
! the luf function can never return the value of i=1;
! it can only be 2 or larger.
  ymid(iy_(l_),l_)=y(iy_(l_),l_) !could be y(iy,#)+dym5(i,#)/2 (not important)

!..................................................................
!     determine additional arrays used for integration over theta.
!..................................................................
  do i=1,iy_(l_)-1
    cynt2(i,l_)=dy(i,l_)*twopi*sinn(i,l_)
  end do
  cynt2(1,l_)=0.25*pi*y(2,l_)**2
  cynt2(iy_(l_),l_)=cynt2(1,l_)
  twoint(l_)=0.
  do i=1,iy_(l_)
    twoint(l_)=twoint(l_)+cynt2(i,l_)
  end do

!..................................................................
!     truncd(j) array:
!     To taper RF diffusion over last 10 points of velocity,
!     if ineg="trunc_d"
!..................................................................
  if (ineg == "trunc_d") then
    if (jx <= 11) call run_error('micxinit','ineg="trunc_d" needs jx > 11')
    do j=jx-11,jx
      truncd(j)=taper(x(j),zero,2.*x(jx-11),2.*(x(jx-1)-x(jx-11)))
    enddo
  endif

  return
end subroutine micxinit

end module micxinit_mod
