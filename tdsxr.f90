module tdsxr_mod
  use bcast_mod, only: bcast
  use cfpleg_mod, only: cfpleg
  use tdnflxs_mod, only: tdnflxs
  use tdwrng_mod, only: tdwrng
  implicit none
  private
  public :: tdsxr

contains

subroutine tdsxr(ien,chi,thpol,ll,edotei,edotee)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use dist_m
  use equil_m
  use sxr_m
  use work_m
  use param_m, only: dp
  integer :: ien, ll
  real(dp) :: chi, thpol, edotei, edotee
  integer :: il, illcal, ilplus, ilrleft, ilrnear, ilrrigt, j, jzval, l, lll, lm1, m
  real(dp) :: beta0, beta1, coschi, dz1, dz2, dzz, e1, e12, ff0, ff1, p1, p12, sax, &
    zcoef, zthta, zz
!..................................................................
!     This routine computes the BREMSSTRAHLUNG contribution to the
!     SXR spectrum from e-i and e-e collisions.
!     The integration requires expansion of the
!     electron distribution function and the differential cross
!     section in Legendre polynomials - the latter calculation is
!     done in subroutine TDSETSXR.
!
!     ien is the index of photon energy of interest
!
!     chi is the angle between B and the viewing angle
!
!     thpol is the poloidal angle (representing the point of
!     intersection of the viewing angle and the relevant flux
!     surface.
!
!     ll is the index of the flux surface (rz(ll))
!..................................................................

  character(8) :: ione
  real(dp), allocatable :: plegg(:)  ! local array

  save  ! need to save plegg at least

  if (.NOT. ALLOCATED(plegg)) then
    allocate( plegg(0:msxr) )
    call bcast(plegg,zero,(msxr+1))
  endif

  if (ien > 1) go to 700 ! skip some of calc., including plegg();
                            ! They are done at first call with ien=1

!..................................................................
!     Set up variables local to flux surface ll
!     Special treatment if f not solved on ll (case lrzdiff=enabled)
!...................................................................

  if (lrzdiff /= "enabled") then
    illcal=1  ! No lrzdiff
    go to 1
  else
    illcal=0  ! lrzdiff
  endif

  do il=1,lrz
    if (lrindx(il) == ll) illcal=1  !No lrzdiff for this ll
    if (lrindx(il) > ll) go to 3
  end do
3 if (illcal == 1) go to 1
  ilplus=il-1/(lrz+2-il)
  ilrrigt=lrindx(ilplus)
  ilrleft=lrindx(ilplus-1+1/ilplus)
  if (abs(rz(ilrrigt)-rz(ll)) <= abs(rz(ilrleft)-rz(ll))) then
    ilrnear=ilrrigt
  else
    ilrnear=ilrleft
  endif

1 continue
  if (illcal == 1) then
    call tdnflxs(indxlr(ll))
  else
    call tdnflxs(indxlr(ilrnear))
    lr_=ll
  endif

!...................................................................
!     compute the legendre coefficients of f at thpol
!     sax is the field line intersection point with the viewing
!     angle.
!...................................................................

  sax=thpol*zmax(lr_)/pi
  if (abs(sax-zmax(lr_)) < 5.e-11) sax=zmax(lr_)

!....................................................................
!     Copy the electron distribution function into a temporary array
!     used for Legendre coefficient calculation, and obtain poloidal
!     bin index lll.
!     If distribution not computed (ll not in lrindx) then assume a
!     non-relativistic Maxwellian distribution function.
!....................................................................

  if (illcal == 1) then
    call dcopy(iyjx2,f(0,0,kelec,l_),1,temp2(0,0),1)
  else
    zthta=0.5*fmass(kelec)*vnorm**2/(temp(kelec,lr_)*ergtkev)
    zcoef=vnorm**3*reden(kelec,lr_)/ &
      (2.*pi*temp(kelec,lr_)*ergtkev/fmass(kelec))**1.5
    do m=0,msxr
      call bcast(feta(1,m),zero,jx)
    end do
!     Legendre-coefficient of Maxwellian is the Maxwellian for m=0
    do j=jval_(ien),jx
      feta(j,0)=zcoef*exp(-xsq(j)*zthta)
    end do
  endif

!.......................................................................
!     Loop over the Legendre index
!.......................................................................
  coschi=cos(chi)
  plegg(0)=one
  if(msxr == 0) go to 600
  plegg(1)=coschi
  do m=2,msxr
    plegg(m)=((2*m-1)*coschi*plegg(m-1)-(m-1)*plegg(m-2))/m
  end do
600 continue

!.......................................................................
!     Compute Legendre coefficient for temp2=f (if lr in lrindx only)
!.......................................................................

  if (illcal == 0) go to 700

  ione="no"
  if (thpol > pi .or. thpol < zero) call tdwrng(4)
  do l=1,lz
    lll=l
    if (abs(z(l,lr_)-sax) < 5.e-11) go to 11 !-YuP: see line 72
    if (z(l,lr_) > sax) go to 12
  end do
  call tdwrng(5)
11 ione="yes"
12 continue

!......................................................................
!     Copy the distribution into temp3 (for cfpleg)
!......................................................................

  call dcopy(iyjx2,temp2(0,0),1,temp3(0,0),1)

  do m=0,msxr
    call bcast(feta(1,m),zero,jx)
    call bcast(fetb(1,m),zero,jx)

!.......................................................................
!     Obtain Legendre coefficients (in tam1, from cfpleg)  at z(lll,lr_)
!.......................................................................

    jzval=jval_(ien)
    call cfpleg(m,lll,jzval)
    call dcopy(jx,tam1,1,feta(1,m),1)

    if (ione == "yes") go to 30

!.......................................................................
!     Obtain Legendre coefficient at z(lll-1,lr_)
!.......................................................................
    lm1=lll-1
    jzval=jval_(ien)
    call cfpleg(m,lm1,jzval)
    call dcopy(jx,tam1,1,fetb(1,m),1)

!BH110331 Checking feta/b calc in accord with msxr setting.

!.......................................................................
!     Interpolate to obtain Legendre coefficients at sax
!.......................................................................
    dz1=z(lll,lr_)-sax
    dz2=sax-z(lll-1,lr_)
    dzz=z(lll,lr_)-z(lll-1,lr_)
    dz1=dz1/dzz
    dz2=dz2/dzz
    do j=jval_(ien),jx
      feta(j,m)=feta(j,m)*dz2+fetb(j,m)*dz1
    end do
30  continue

  end do

700 continue ! skipping handle

  edotei=zero
  edotee=zero

!.......................................................................
!     do the velocity integrations
!.......................................................................

!     But first, put elwert factor adjustment for Z.eq.1 into tam6:
!     (beta0 = pre-collision elec momentum/energy in relativistic units,
!      beta1 = post-collision momentum/energy)
  call bcast(tam6,zero,jx)
  do j=jval_(ien),jx
    beta0=x(j)*gammi(j)/cnorm !YuP[07-2016] cannot have beta0=0, see below
    e1=gamma(j)-enk(ien)
    e12=e1*e1
    p12=e12-1.d0
    if (p12 <= zero) cycle
    p1=sqrt(p12)
    beta1=p1/e1
    ff0=-2.*pi/(137*beta0)
    ff1=-2.*pi/(137*beta1)
    zz=zeff(ll)
    tam6(j)=(1.-exp(ff0))*(1.-exp(zz*ff1))/ &
            ((1.-exp(zz*ff0))*(1.-exp(ff1)))
  end do

  call bcast(tam5,zero,jx)
  do m=0,msxr
    do j=jval_(ien),jx
      tam5(j)=feta(j,m)*sigsxr(j,m,ien,1)*plegg(m)+tam5(j)
    end do
  end do

  do j=jval_(ien),jx
    edotei=edotei+tam5(j)*tam6(j)
  end do

  call bcast(tam5,zero,jx)
  do m=0,msxr
    do j=jval_(ien),jx
      tam5(j)=feta(j,m)*sigsxr(j,m,ien,2)*plegg(m)+tam5(j)
    end do
  end do
  do j=jval_(ien),jx
    edotee=edotee+tam5(j)
  end do
!MG added 11/13/2017
  if(allocated(plegg) &
    .and. n == nstop .and. ien == nen) deallocate (plegg)
  ! YuP[2017-12-04] Corrected, added n.eq.nstop. .and. ien.eq.nen
  ! plegg is defined once and then re-used many times.
!MG end  added 11/13/2017

  return
end subroutine tdsxr

end module tdsxr_mod
