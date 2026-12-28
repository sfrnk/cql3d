module tdfinterp_mod
  use lookup_mod, only: lookup
  implicit none
  private
  public :: tdfinterp

contains

subroutine tdfinterp(u,pitch,rho,polang,fdist)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use equil_m
  use param_m, only: dp
  real(dp) :: u, pitch, rho, polang, fdist
  integer :: icount, ifirst, istat, iyy, iyym, jxx, k, ll, lr, lrm, lt1, lt2
  real(dp) :: bdb0, bdb01, bdb02, f000, f00m, f0m0, f0mm, fm00, fm0m, fmin, fmm0, &
    fmmm, pitch0, pweightl, pweightl1, pweightl2, pweightlm, pweightu, pweightu1, &
    pweightu2, pweightum, rweightl, rweightl_, rweightu, rweightu_, sin_pitch0, xvel, &
    xweightl, xweightu
  save

!..................................................................
!
!     Interpolate f for value at u,pitch,rho,polang ==> fdist
!          u=momentum-per-rest-mass (cm/sec)
!          pitch=pitch angle at polang [0,pi]
!          rho=normalized radial coord
!          polang=poloidal angle, in [0,2*pi)
!                                    [or [0,pi] if eqsym.ne.'none']
!
!     f will be in code units (i.e., f_cgs*vnorm**3). where
!     f_cgs is in cgs units 1/(volume*velocity**3).
!     Normalization is thus such that integral{f*d**3x}=ne(#/cm**3).
!
!     Zero-orbit-width (readily generalized).
!
!     Bob Harvey, June, 2000/April, 2010
!
!..................................................................

  real(dp), dimension(:), allocatable :: rovera_
  data ifirst/1/, icount/0/

!.......................................................................
!
!    CQL3D has a facility to computer FP solutions on a subset of
!      the full radial mesh on which plasma parameters are specified.
!
!    In the following, we are only interested in the given data
!    which is at flux surfaces numbered ll=1:lrz
!    (thus we can consider lrindx(ll)=ll).

!     distribution function normalized so that
!         integral( (dx)**3 f) = density at minumum B point.
!
!.......................................................................
!
!.......................................................................
!     Fill rovera_, containing FP'd flux surfaces (lrz.le.lrzmax).
!     f is given on this restricted set of surfaces f(,,,1:lrz).
!.......................................................................

  if (ifirst == 1 ) then
    allocate (rovera_(lrz), STAT=istat)
    do ll=1,lrz
      rovera_(ll)=rovera(lrindx(ll))
    enddo
    ifirst=0
  endif
!
!.......................................................................
!     For given poloidal angle and pitch, determine equatorial
!     plane pitch angle.
!     ll= radial index in rovera_(1:lrz) grid
!     lr= radial index in rovera(1:lrzmax) grid
!     lookup() adjusts weights for endpoints.
!.......................................................................

  call lookup(rho,rovera_,lrz,rweightu_,rweightl_,ll)
  call lookup(rho,rovera,lrzmax,rweightu,rweightl,lr)

!     Lookup polang on surrounding pol[1:lz,1:lrzmax] meshes,
!     interpolate for B/B0, and obtain equatorial plane pitch angle.

  if (eqsym /= "none" .and. polang > pi) &
       polang=2*pi-polang   !assumes up-down symm

  call lookup(polang,pol(1,lr-1),lz,pweightu1,pweightl1,lt1)
  call lookup(polang,pol(1,lr),lz,pweightu2,pweightl2,lt2)
  bdb01=pweightl1*bbpsi(lt1,lr-1)+pweightu1*bbpsi(lt1,lr-1)
  bdb02=pweightl2*bbpsi(lt2,lr)+pweightu2*bbpsi(lt2,lr)
  bdb0=rweightl*bdb01+rweightu*bdb02

!BH110817: Fix for pitch.gt.pio2.  Since tdfinterp only used so far
!BH110817: for perp viewing NPA in C-Mod, this hasn't caused a problem.
  sin_pitch0=sin(pitch)/sqrt(bdb0)
  pitch0=asin(sin_pitch0)  ! Corresponding midplane pitch
  if (pitch > pio2) pitch0=pi-pitch0

!.......................................................................
!     BEGIN: Interpolate f for value at u,pitch0,rho
!     Single species, although easy to generalize
!.......................................................................

  k=1
  xvel=u/vnorm

!     First, determine if the particle at (u,pitch0,radius)
!       is trapped.
!     Use lookup to find weights for distribution at neighboring
!       tabulated points.  Use closest pitch angle mesh to
!       determine whether trapped.

!..................................................................
!     Use lookup to find weights for distribution at neighboring
!     tabulated points.  Interpolate to velocity and pitch angle
!     to the specified (xvel,pitch) values.
!..................................................................

!     lookup pitch0 on y-grid corresponding to neighboring f()
  lrm=lrindx(ll-1)
  call lookup(pitch0,y(1,lr),iy_(lr),pweightu,pweightl,iyy)
  call lookup(pitch0,y(1,lrm),iy_(lrm),pweightum,pweightlm,iyym)
  call lookup(xvel,x,jx,xweightu,xweightl,jxx)

!     Tri-linear interpolate (Eliminate f<0 values).

!     Tri-linear interpolate log(f) (and eliminate log(f)<-200 values).
!     (The log of constant temperature distributions are linear vs vel,
!      making linear interpolation appropriate.)
  fmin= 1.383896526737250d-87  ! log(1.383896526737250d-87)= -200.
!      fmin= 3.720075976020916d-44  ! log(3.720075976020916d-44)= -100.

!     Adapt to calc of fdist from either favg or f:
  if (f4d_out == "tavg" .and. n == nstop) then
    fmmm=favg(iyym-1,jxx-1,k,ll-1)
    f0mm=favg(iyym,  jxx-1,k,ll-1)
    fm0m=favg(iyym-1,jxx,  k,ll-1)
    f00m=favg(iyym,  jxx,  k,ll-1)
    fmm0=favg(iyym-1,jxx-1,k,ll)
    f0m0=favg(iyym,  jxx-1,k,ll)
    fm00=favg(iyym-1,jxx,  k,ll)
    f000=favg(iyym,  jxx,  k,ll)
  else
    fmmm=f(iyym-1,jxx-1,k,ll-1)
    f0mm=f(iyym,  jxx-1,k,ll-1)
    fm0m=f(iyym-1,jxx,  k,ll-1)
    f00m=f(iyym,  jxx,  k,ll-1)
    fmm0=f(iyym-1,jxx-1,k,ll)
    f0m0=f(iyym,  jxx-1,k,ll)
    fm00=f(iyym-1,jxx,  k,ll)
    f000=f(iyym,  jxx,  k,ll)
  endif

  fdist= rweightl_* &
      (  pweightlm*xweightl*log(max(fmmm,fmin)) &
        +pweightum*xweightl*log(max(f0mm,fmin)) &
        +pweightlm*xweightu*log(max(fm0m,fmin)) &
        +pweightum*xweightu*log(max(f00m,fmin)) ) &
        +rweightu_* &
      (  pweightl*xweightl*log(max(fmm0,fmin)) &
        +pweightu*xweightl*log(max(f0m0,fmin)) &
        +pweightl*xweightu*log(max(fm00,fmin)) &
        +pweightu*xweightu*log(max(f000,fmin)) )
  fdist=exp(fdist)

  return
end subroutine tdfinterp

!

end module tdfinterp_mod
