! For eq_miller_rr, which is called by the root finder zbrent
module eq_miller_m
  use param_m
  implicit none
  real(dp) :: rsin, a00, delta00, drr00, rmag00, r00
end module eq_miller_m

module eqelpse_mod
  use eqfn_mod, only: eqfn
  use error_m, only: run_error, txt
  use frsubs_mod, only: zbrent
  implicit none
  private
  public :: eq_miller, eq_miller_rz_to_rpol, eq_miller_set, eqelpse

contains

subroutine eqelpse
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use param_m, only: dp
  integer :: ir, iz, nn
  real(dp) :: deriv, fhm, fhp, rst, scalfct, zst
  save
!
  character(8) :: ifirst

!..................................................................
!     This routine generates an ad-hoc psi (an "solution" to
!     the equilibrium calculation)  with elliptical contours of psi
!     centered at rmag with ellipticity = ellptcty. The funtional form
!     of psi(E,lr_) where E**2=z**2+(r-rmag)**2/(1.-ellptcty**2) is
!     arbitrary and is handled by function eqfn. The psi function
!     is normalized so that the poloidal field at r=rmag, z=radmin
!     is bth.
!..................................................................

!..................................................................
!     Create the z,r meshes..
!..................................................................

  data ifirst /"first"/
  if (lr_ /= lrzmax) return
  if (ifirst == "first") then
    zst=zbox/(nnz-1)
    rst=rbox/(nnr-1)
    er(1)=rboxdst
    ez(1)=-zbox*.5
    do nn=2,nnr
      er(nn)=er(nn-1)+rst
    end do
    do nn=2,nnz
      ez(nn)=ez(nn-1)+zst
    end do
    zmag=zero
    ifirst="notfirst"
  endif

!..................................................................
!     Set up the psi array. First determine the normalization
!     constant from the poloidal field constraint.
!..................................................................

  fhp=eqfn(radmin*1.0001,one)
  fhm=eqfn(radmin*.9999,one)
  deriv=(fhp-fhm)/(radmin*2.e-4)
  scalfct=-bth*rmag/deriv

!..................................................................
!     scalfct is the factor, now for the psi array..
!..................................................................

  do ir=1,nnr
    do iz=1,nnz
      epsi(ir,iz)=sqrt(ez(iz)**2+(er(ir)-rmag)**2/(1.-ellptcty**2))
    end do
  end do
  do ir=1,nnr
    do iz=1,nnz
      epsi(ir,iz)=eqfn(epsi(ir,iz),scalfct)
    end do
  end do
  return
end subroutine eqelpse

!======================================================================
!======================================================================

subroutine eq_miller_set
!     Setup (R,Z) grids and pol.flux array over (R,Z) for Miller equilibrium.
!     See equations (36-37) of
!     R.L. Miller et al., "Noncircular, finite aspect ratio, local
!     equilibrium model", Phys. Plasmas, Vol. 5, No. 4, April 1998.

!     INPUT: rbox,zbox,rboxdst   from namelist/setup/
!     (size of R,Z area for setting the grids, and innermost R)
!     (Note: zmag is assumed =0)

!     OUTPUT: er() and ez() arrays/grids,
!     and epsi(ir,iz) array for pol.flux
!     Store them in the data modules

  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use mpi_m
  use work_m
  integer :: i, ipestg, ipol, ir, irho, iz, j, nn
  real(dp) :: akappa, bphi, br, bz, delta_e, dpsidr, drr0, fpsieq, polang, psi, psi_m, &
    psi_n, psimx1, psimx2, psisep, rlim, rminor, rr, rs, rst, xax1, xax2, xsep, &
    ymideqd, ysep, zax1, zax2, zlim, zs, zsep, zst, zz
!

  integer, parameter :: nworka = 3*nnra+1
  character(8) :: dat ! Added for g95 compiler, Urban 110708
  character(8) :: ntitle(5)
  real(dp) :: workk(nworka)

  character(20) :: eq_miller_eqdskin ! generated data is saved to this file
  eq_miller_eqdskin='eqdskin_miller_saved'

  !--- Define commonly used values through eq_miller_*** namelist:
  !......................... Stored in the data modules:
  rmag=   eq_miller_rmag ! Magnetic axis: major radius coord [cm]
  zmag=   eq_miller_zmag ! Magnetic axis: vertical coord [cm]
  cursign=eq_miller_cursign ! Sign of Plasma Current [+1. or -1.]
  psimag= eq_miller_psimag  ! Pol.flux at magn.axis [cgs]
  psilim= eq_miller_psilim  ! Pol.flux at LCFS [cgs]
  psi_n=  eq_miller_psi_n ! n and m powers for PSI(r) profile as in
  psi_m=  eq_miller_psi_m ! for PSI(r)= psilim + (psimag-psilim)*(1-(r/a)^n)^m
  !......................... Stored in input_m.f90:
  btor=   eq_miller_btor    ! Tor field at Geom. center of LCFS [Gauss]
  bsign=  sign(1.d0,btor)   ! Sign of btor
  radmin= eq_miller_radmin  ! Plasma minor radius [cm]
  !......................... local/input:
  delta_e=eq_miller_deltaedge ! Triangularity of LCFS (at r=radmin)
  akappa= eq_miller_kappa  ! Vertical elongation (const for all surfaces)
  drr0=   eq_miller_drr0   ! dR0/dr  we assume Shafr.shift=-drr0*r

  !--- Derive other values, based on model (Miller+our_assumptions):
  !......................... Stored in input_m.f90:
  radmaj= rmag +drr0*radmin ! R at Geom. center of LCFS [cm]
                            ! Note: here, we assume Shafr.shift=-drr0*r
  !......................... local/input:
  fpsieq= btor*radmaj       ! B*R assumed constant (no depen. on r)

  rbox= 2*radmin*1.5  ! +-25% outside of LCFS
  zbox= 2*radmin*akappa*1.5  ! +-25% outside of LCFS
  ! Innermost/lowest R for the box:
  rboxdst=  max( radmaj-radmin*1.25, (radmaj-radmin)/2 )
  ymideqd=0.d0  !is the vertical shift of the rectangular box

  if (lroot) then
    write(*,*)' '
    write(*,*)'--------------------------'
    write(*,*)'eq_miller_set: rmag, zmag, radmaj, radmin,rboxdst', &
               rmag, zmag, radmaj, radmin,rboxdst
    write(*,*)'eq_miller_set: cursign, bsign, psimag, psilim', &
               cursign, bsign, psimag, psilim
  endif

  ! See subr. eq_miller() for definition of surfaces and fields.
  !------------------------------------------------------------------

!..................................................................
!     Create the (R,Z) grids.
!..................................................................
  zst=zbox/(nnz-1)  ! nnr and nnz are in the data modules
  rst=rbox/(nnr-1)
  zmag=zero
  er(1)=rboxdst   ! Innermost/lowest R for the box.
  ez(1)=-zbox*.5  ! Lowest Z for the box; Assuming zmag=0.
  do nn=2,nnr
    er(nn)=er(nn-1)+rst  ! R grid [cm]
  end do
  do nn=2,nnz
    ez(nn)=ez(nn-1)+zst  ! Z grid [cm]
  end do
  ezmin=ez(1)   ! cgs
  ezmax=ez(nnz)
  ermin=er(1)
  ermax=er(nnr)

!..................................................................
!     Set up the pol.flux array.
!..................................................................
  do ir=1,nnr
    rr=er(ir) ! R
    do iz=1,nnz
      zz=ez(iz) ! Z
      ! Convert (R,Z)->(rminor,polang)
      !New version, valid for D-shape:
      call eq_miller_RZ_to_rpol_fnd(rmag,zmag, radmin, &
                                 delta_e,akappa,drr0,rr,zz, &
                                 rminor,polang)
      ! Get PSI value:
      call eq_miller(rminor, polang, &
          rmag, zmag, cursign, bsign, radmin, psimag,psilim, &
             psi_n,psi_m, &
          delta_e, akappa, drr0, fpsieq, &
          dpsidr, Rs,Zs, PSI, BR, BPHI, BZ)
      epsi(ir,iz)=PSI  ![cgs]
    end do
  end do

  ! Set up minor-r radial grid (nnv) and psiar(nnv), fpsiar(nnv), etc.
  nnv= int(max(nnr,nnz)/2) ! r-grid is about half-size of total R-grid
  do irho=1,nnv
    rminor= radmin*(irho-1)/(nnv-1) ! minor r= [0; radmin]  [cm]
    polang= 0.d0
    ! Get PSI value:
    call eq_miller(rminor, polang, &
         rmag, zmag, cursign, bsign, radmin, psimag,psilim, &
         psi_n,psi_m, &
         delta_e, akappa, drr0, fpsieq, &
         dpsidr, Rs,Zs, PSI, BR, BPHI, BZ)
    psiar(irho)= PSI    ! Assumed linear dep. on r (for now)
    fpsiar(irho)=fpsieq ! Just a const (no dep. on r)
    prar(irho)=  0.d0   ! Undefined value, for now
    ffpar(irho)= 0.d0   ! Undefined value, for now
    ppar(irho)=  0.d0   ! Undefined value, for now
    qar(irho)=   0.d0   ! Undefined value, for now
  enddo

  ! Set LCFS : go along surface at r=radmin
  ! This routine is called for each surface, so the arrays can be there already
  ncontr=100 ! 100 points along surface is good enough
  if (.not.allocated(rcontr)) allocate(rcontr(ncontr),zcontr(ncontr))
  do ipol=1,ncontr
    rminor= radmin
    polang= twopi*(ipol-1)/(ncontr-1)
    ! Get Rs,Zs coords at this surface:
    call eq_miller(rminor, polang, &
         rmag, zmag, cursign, bsign, radmin, psimag,psilim, &
         psi_n,psi_m, &
         delta_e, akappa, drr0, fpsieq, &
         dpsidr, Rs,Zs, PSI, BR, BPHI, BZ)
    rcontr(ipol)= Rs
    zcontr(ipol)= Zs
  enddo

  ! Set limiter = LCFS+10%
  nlimiter=100
  if (.not.allocated(rlimiter)) allocate(rlimiter(nlimiter),zlimiter(nlimiter))
  do ipol=1,ncontr
    rminor= radmin*1.10  ! 10% outside of LCFS
    polang= twopi*(ipol-1)/(ncontr-1)
    ! Get Rs,Zs coords at this surface:
    call eq_miller(rminor, polang, &
         rmag, zmag, cursign, bsign, radmin, psimag,psilim, &
         psi_n,psi_m, &
         delta_e, akappa, drr0, fpsieq, &
         dpsidr, Rs,Zs, PSI, BR, BPHI, BZ)
    Rlim= min(Rs,er(nnr)) ! not to exceed the grid
    Rlim= max(Rlim,er(1)) ! not smaller than left border of R-grid
    Zlim= min(Zs,ez(nnz)) ! not to exceed the grid
    Zlim= max(Zlim,ez(1)) ! not smaller than lower border of Z-grid
    rlimiter(ipol)= Rlim
    zlimiter(ipol)= Zlim
  enddo

  ! Supposed to be plasma current, but not really used, only for sign of current:
  toteqd=cursign

  ! Not used, but fill-in the lines in data file, to keep the structure:
  psimx1=0.d0
  psimx2=0.d0
  xax1=0.d0
  xax2=0.d0
  zax1=0.d0
  zax2=0.d0
  psisep=0.d0
  xsep=0.d0
  ysep=0.d0
  zsep=0.d0

  ntitle(1)='Miller  '
  ntitle(2)='Equilib '
  ntitle(3)='cursign,'
  ntitle(4)='nnr,nnz,'
  ntitle(5)='nnv '
  dat= '='
  ipestg= int(cursign) !?

  if (lroot) then
    open(unit=10,file=eq_miller_eqdskin, STATUS='unknown')

    write(10,110)(ntitle(i),i=1,5),dat,ipestg,nnr,nnz,nnv ! (6a8,4i4)
    write(10,120) rbox/100,zbox/100,radmaj/100,rboxdst/100, &
                    ymideqd/100   ! All converted to [m]
    write(10,120) rmag/100,zmag/100,psimag/1.e8,psilim/1.e8,btor/1.e4
    write(10,120) toteqd,psimx1,psimx2,xax1,xax2
    write(10,120) zax1,zax2,psisep,xsep,zsep
    ! psimx1,psixm2,xax1,xax2,zax1,zax2,psisep,xsep,ysep - OBSOLETE.
    write(10,120) (fpsiar(i)/1.e6,i=1,nnv) ! converted to mks
    write(10,120) (prar(i),i=1,nnv)
    write(10,120) (ffpar(i),i=1,nnv)
    write(10,120) (ppar(i),i=1,nnv)
    write(10,120) ((epsi(i,j)/1.e8,i=1,nnr),j=1,nnz)
    write(10,120) (qar(i),i=1,nnv)
    write(10,8210) ncontr, nlimiter
    write(10, 8200) &
         (rcontr(i)/100, zcontr(i)/100, i = 1,ncontr) ! [m]
    write(10, 8200) &
         (rlimiter(i)/100, zlimiter(i)/100, i = 1,nlimiter) ![m]
8210 format (2i5)
8200 format(5e16.9)
110 format(6a8,4i4)
120 format(5e16.9)
250 format( (5(e21.14)) )
251 format(5i5)

    close(unit=10) ! data is saved

    write(*,*)'eq_miller_set: Miller eqdskin is generated'
    write(*,*)'--------------------------'
    write(*,*)' '
  endif

  ! This part follows subr.equilib
  ! Set up spline array for the f =(R*BTOR) subroutine,etc.
  i1p(1)=4
  i1p(2)=4
  call coeff1(nnv,psiar,fpsiar,d2fpsiar,i1p,1,workk)
  call coeff1(nnv,psiar,ffpar,d2ffpar,i1p,1,workk)
  call coeff1(nnv,psiar,prar,d2prar,i1p,1,workk)
  call coeff1(nnv,psiar,ppar,d2ppar,i1p,1,workk)
  call coeff1(nnv,psiar,qar,d2qar,i1p,1,workk)
  nfp=nnv ! Save into the data modules, for usage in terp1()
  ibd(1)=4
  ibd(2)=4
  ibd(3)=4
  ibd(4)=4
  call coeff2(nnr,er,nnz,ez,epsi,epsirr,epsizz,epsirz,nnra,ibd, &
        wkepsi)

  return
end subroutine eq_miller_set

!======================================================================
!======================================================================
subroutine eq_miller_RZ_to_rpol(rmag,zmag, delta_e,akappa,drr0, &
                                R,Z, rminor,polang)
!NOT USED ANYMORE: Early version, only valid for ellipse (not D-shape)
! Convert (R,Z)->(r,polang)
!!! Only valid for delta_e=0 (triangularity=0),
! Instead, use subr. eq_miller_RZ_to_rpol_fnd()
  use mpi_m
  use param_m, only: dp
  real(dp) :: rmag, zmag, delta_e, akappa, drr0, r, z, rminor, polang
  real(dp) :: ddd, drr2, rmr, zmz

  ! Assumptions:
  ! Major radius [cm] along magnetic surface:
  ! Rs= rmag + drr0*r + r*cos(polang)  ! Assumes Shafr.shift ~ r
  ! Zs= zmag + akappa*r*sin(polang) ! Vertical coord [cm] along magnetic surface

  if(delta_e /= 0.d0) then
    call run_error('eq_miller_RZ_to_rpol','not ready for delta_e > 0')
  endif

  rmr= R-rmag
  zmz= (Z-zmag)/akappa
  drr2= drr0**2  ! Supposed to be <<1

  DDD= rmr**2*drr2 + (1.d0-drr2)*(rmr**2+zmz**2)
  ! If no Shafranov shift then drr0=0, then DDD=(rmr**2+zmz**2)
  if(DDD < 0.d0)then
    call run_error('eq_miller_RZ_to_rpol','no surface through R='//txt(R)//', Z='//txt(Z))
  endif

  rminor= ( -rmr*drr0 +sqrt(DDD) )/(1.d0-drr2) ! positive root

  if(rminor < 0.d0)then
    if (lroot) write(*,*)'eq_miller_RZ_to_rpol: rminor<0',rminor
    rminor=max(rminor,1.d-8)
  endif

  ! Find polang from tg(polang) = (Z-zmag)/kappa/(R-rmag-drr0*r)
  polang= atan2(zmz,rmr-drr0*rminor)  ! [-pi,pi]
  if (polang < 0.d0) polang=polang+6.28318530717959 ! [0,2pi)

  return
end subroutine eq_miller_rz_to_rpol

!======================================================================
!======================================================================
subroutine eq_miller_RZ_to_rpol_fnd(rmag,zmag, a, &
                               delta_e,akappa,drr0,R,Z, &
                               rminor,polang)
!YuP[2020-07-13] For each given (R,Z) point,
!find (rminor,polang) coordinate that can be used as input for
!subr.eq_miller(r, polang,...)
!This subroutine combines the definition for Rs(r,polang)
! and for Zs(r,polang) to eliminate r variable and to
! make a function [see function eq_miller_rr(pol)]
! of only polang variable. The root of eq_miller_rr(pol)=0
! for each given (R,Z) point is saved as pol_fnd
! (see below). The value of r_fnd is readily evaluated
! from Zs(r,pol_fnd)=Z  equation
![basically, r_fnd= (Z-zmag)/(kappa*sin(pol_fnd)) ]
  use mpi_m
  use param_m, only: dp
  use eq_miller_m

  ! INPUT:
  real(dp) :: rmag, zmag ! Major R of magn.axis, Vertical Z of magn.axis
  real(dp) :: a ! minor radius at LCFS (rminor=a)
  real(dp) :: delta_e ! Triangularity at plasma edge (r=a).
                 ! At r, we assume delta(r)= delta_e*(r/a)
  real(dp) :: akappa  ! Vertical elongation. Const. in COGENT? Then s_kappa==0
  real(dp) :: drr0    ! dR0/dr !we assume Shafr.shift=-drr0*r
  real(dp) :: R,Z  ! (R,Z) coordinates of a given point [cm]

  ! OUTPUT:
  real(dp) :: rminor,polang ! Minor radius [cm] and generalized pol.angle [rad]

!     local variables:
  real(dp) :: sint,cost, tpbs, ra
  real(dp) :: pol_fnd,r_fnd,sint_fnd,delta_fnd,beta_fnd, Rs_fnd,Zs_fnd
  real(dp) :: pi, costpbs, sintpbs, det,det1
  real(dp) :: rr_target,zz_target
  real(dp) :: pol_mn, pol_mx, pol_eps
  integer :: iter, itermx
  real(dp) :: err0, err
  integer :: ier, nsig

                 ! for subr.zbrent(F,err,nsig,pol_mn,pol_mx,itermx,ier)

  !To transfer some parameters
  !between subr.eq_miller_RZ_to_rpol_fnd() and func.eq_miller_rr()
  ! For transfer through common :
  a00=a
  delta00=delta_e
  drr00=drr0
  rmag00=rmag
  r00=R

  pi=3.141592653589793d0

  itermx= 100 ! Max number of allowed iterations in zbrent;
              ! Usually it takes 6-10 iterations.
  err=  1.d-9*a ! For zbrent(), conversion criteria (can set to 0.)
  nsig= 8  ! For zbrent(), conversion criteria
  ier=0 !in/out diagnostics

  rr_target= R-rmag
  zz_target= Z-zmag

  !-1-> Set min/max values (boundaries) for pol.angle range.
  !     The external function eq_miller_rr(pol.angle) should
  !     have opposite values at these boundaries
  pol_eps= 1.d-8 ![rad]

  if(Z-zmag > 1.d-8*a)then    ! Z>zmag
    if(R > rmag)then
      pol_mn=   -pol_eps
      pol_mx= pi-pol_eps
    else ! R<rmag
      pol_mn=    pol_eps
      pol_mx= pi+pol_eps
    endif
  elseif(Z-zmag < -1.d-8*a)then ! Z<zmag
    if(R > rmag)then
      pol_mn=   pi+pol_eps
      pol_mx= 2*pi+pol_eps
    else ! R<rmag
      pol_mn=   pi-pol_eps
      pol_mx= 2*pi-pol_eps
    endif
  else ! Z=zmag (with machine accuracy)
    if(R > rmag)then
      rminor= (R-rmag)/(drr0+1.d0)
      polang= 0.d0
      return  ! Done
    elseif(R < rmag)then
      rminor= (R-rmag)/(drr0-1.d0) !Note: typically drr0=-0.1...-0.3
      polang= pi
      return  ! Done
    else ! R=rmag (and also here Z=zmag)
      rminor=1.d-8 ! Should be 0., but let's stay away from 0
      polang= 0.d0 ! just any value.
      return  ! Done
    endif
  endif ! Z

  !-2-> Find zero of eq_miller_rr(pol.angle)
  iter=itermx
  rsin= (Z-zmag)/akappa  != r*sin(pol.angle) [r and pol.angle
  !are unknown here, but this combination is a known value]
  call zbrent(eq_miller_rr,err,nsig,pol_mn,pol_mx,iter,ier)
  !On output, the root is put into pol_mx,
  !Also, on output, iter contains the actual number of iterations
  pol_fnd= pol_mx
  sint_fnd= sin(pol_fnd)
  if(abs(sint_fnd) > 0.1*abs(rsin/a))then
    r_fnd= rsin/sint_fnd ! Can be r_fnd>>a, but it's ok.
  else ! sin(pol_fnd)~0
    r_fnd= 10.0*a
  endif
  rminor= r_fnd   !r is FOUND for given (R,Z) point
  polang= pol_fnd !polang FOUND

  !The rest is optional [could be commented]
  !-3-> Verify that (R_fnd,Z_fnd) is close to the target point (R,Z)
  delta_fnd= min(delta_e*(r_fnd/a),delta_e) !delta(r) Triangularity -
  ! limited by value at r=a (in case r gets larger than a)
  beta_fnd= asin(delta_fnd)   ! = 'x' in Miller paper
  Rs_fnd= rmag + drr0*r_fnd + r_fnd*cos(pol_fnd + beta_fnd*sint_fnd)
  Zs_fnd= zmag + akappa*r_fnd*sint_fnd
  err0= sqrt( (Rs_fnd-R)**2 + (Zs_fnd-Z)**2)/a
  !SF[2026-12-29] Was: pause
  if((ier /= 0).or.(iter > 10).or.(err0 > 1.d-6)) call run_error('eq_miller_RZ_to_rpol_fnd', &
    'no convergence for R='//txt(R)//', Z='//txt(Z)// ': '//txt(iter)//' iterations, ier='// &
    txt(ier)//', error='//txt(err0))

  return
end subroutine eq_miller_rz_to_rpol_fnd

!======================================================================
!======================================================================
real(dp) function eq_miller_rr(pol)
!YuP[2020-07-13] See comments in the beginning
!of subr.eq_miller_RZ_to_rpol_fnd
  use param_m, only: dp
  use eq_miller_m
  real(dp) :: pol ! INPUT (to be iterated by subr.zbrent)
  !
  real(dp) :: sint, r, delta, beta, costpbs, Rsint !local
  real(dp) :: a, delta_e, drr0, rmag, Rtarget

  !To transfer some parameters
  !between subr.eq_miller_RZ_to_rpol_fnd() and func.eq_miller_rr()

  a=a00
  delta_e=delta00
  drr0=drr00
  rmag=rmag00
  Rtarget=r00

  sint= sin(pol)
  if(abs(sint) > 0.1*abs(rsin/a))then
    r= rsin/sint ! Can be r_fnd>>a, but it's ok.
  else ! sin(pol_fnd)~0
    r= 10.0*a
  endif
  delta= min(delta_e*(r/a),delta_e) !delta(r) Triangularity -
  ! limited by value at r=a (in case r gets larger than a)
  beta= asin(delta)   ! = 'x' in Miller paper
  !Note: Rs= rmag + drr0*r + r*cos(pol + beta*sint)
  !Note: Zs= zmag + akappa*r*sint
  costpbs= cos(pol + beta*sint)
  ! Rn*sin(pol)==
  Rsint= rmag*sint +rsin*(drr0+costpbs) !we assume Shafr.shift=-drr0*r
  eq_miller_rr= Rsint - Rtarget*sint

  return
end function eq_miller_rr

!======================================================================
!======================================================================
subroutine eq_miller(r, polang, &
           rmag, zmag, cursign, bsign, a, psimag,psilim, &
           psi_n,psi_m, &
           delta_e, akappa, drr0, fpsieq, &
           dpsidr, Rs,Zs, PSI, BR, BPHI, BZ)
!     Returns: Magnetic field components
!     given by equations (36-37) of
!     R.L. Miller et al., "Noncircular, finite aspect ratio, local
!     equilibrium model", Phys. Plasmas, Vol. 5, No. 4, April 1998.
!  Almost exact copy of COGENT version: MillerBlockCoordSysF.ChF
!  The difference is in units: COGENT uses [Tesla, meters],
!  while CQL3D uses [Gauss, cm].
!  Also: Here, we are using factor cursign,
!  which is the direction of plasma current in CQL3D.
!  Direction of Bpol is defined as
!  Bpol= -cursign*|grad(psi)|/R
!  If plasma current is in positive-phi direction
!  (counter-clockwise if viewed from top at tokamak; cursign=+1.0)
!  then Bpol is directed down at the outermost point of flux surface
!  and upward at the innermost point.
!  Similarly, the sign of tor.field is defined by bsign.

  use param_m, only: dp

!     OUTPUT:
  real(dp) :: Rs,Zs   ! Coordinates along pol.flux surface
  real(dp) :: dpsidr  ! |d(psi)/dr| such that
                 !            Bpol*R= -cursign*|d(psi)/dr|*|grad(r)|
  real(dp) :: PSI ! poloidal flux [maxwell] (includes factor 2*pi)
  real(dp) :: BR, BZ, BPHI   ! Components of magnetic field  [Gauss]
         ! along major radius R, vertical coord. Z and tor.angle phi
!     INPUT:
  real(dp) :: r,polang  ! Minor radius [cm] and Poloidal angle [rad].
  real(dp) :: delta_e ! Triangularity at plasma edge (r=a).
                 ! At r, we assume delta(r)= delta_e*(r/a)
  real(dp) :: akappa  ! Vertical elongation. Const. in COGENT? Then s_kappa==0
  real(dp) :: drr0    ! dR0/dr !we assume Shafr.shift=-drr0*r
  real(dp) :: fpsieq  ! Btor*R [Gauss*cm]
  real(dp) :: rmag, zmag, cursign, bsign, a, psimag,psilim, psi_n, psi_m

!     Other INPUT:
!     rmag, zmag   (coords of magnetic axis [cm])
!     cursign  (= +1. or -1.) Sign of plasma current in phi-direction
!     bsign    (= +1. or -1.) Sign of tor.field (+1 for positive in phi-direction)
!     a = plasma minor radius (edge/LCFS)  [cm]
!     psimag = pol.flux at magnetic axis [cgs]
!     psilim = Pol.flux at LCFS [cgs]
!     psi_n,psi_m =   n and m powers for PSI(r) profile as in
!                   ! PSI(r)= psilim + (psimag-psilim)*(1-(r/a)^n)^m

!     Example of input data in COGENT for a circular equilibrium [SI units]:
!     gksystem.magnetic_geometry_mapping.miller.kappa   = 1.
!     gksystem.magnetic_geometry_mapping.miller.delta   = 0.
!     gksystem.magnetic_geometry_mapping.miller.dpsidr  = 1.71 (-> 1.71e6 cgs)
!     gksystem.magnetic_geometry_mapping.miller.drR0    = 0.
!     gksystem.magnetic_geometry_mapping.miller.s_kappa = 0.0
!     gksystem.magnetic_geometry_mapping.miller.s_delta = 0.0
!     # Coordinates (in units.length) of the magnetic axis (CQL3D: rmag,zmag):
!     gksystem.magnetic_geometry_mapping.miller.origin  = 1.7 0.
!     # "Btor_scale" sets B_tor (units.magnetic_field ) * R (units.length):
!     gksystem.magnetic_geometry_mapping.miller.Btor_scale= 25.65 (-> 25.65e6 cgs)

!     local variables:
  real(dp) :: sint, cost, tpbs, ra,denom,one_ran,delta,beta,dr_dr,dr_dz
  real(dp) :: psi_2

  real(dp) :: sk  ! = s_kappa= (r/kappa)*d(kappa)/dr
             !Here, it's set to 0, since kappa=const

  real(dp) :: sd  ! = s_delta= (r/sqrt(1-delta^2))*d(delta)/dr  !const in COGENT?
             !Here, it is set as delta/sqrt(1-delta^2)
             !to be consistent with delta = delta_e*(r/a)

  sint = dsin(polang)
  cost = dcos(polang)

  ra=r/a
  delta= delta_e*(ra)  ! delta(r)    Triangularity
                        ! Note: In COGENT, delta is constant
                        !(not consistent with def.of S_delta)
  beta= asin(delta)  ! = 'x' in Miller paper
  tpbs= polang + beta*sint

  sd= delta/sqrt(1.d0-delta**2)
  ! Follows from S_delta(r)= [d(delta)/dr]*r/sqrt(1-delta^2)
  ! and our definition of delta(r)= delta_e*(r/a) see above.

  sk=0.d0 ! S_kappa= (r/kappa)*d(kappa)/dr

  !Note: in the above line, using r/a**2 vs ra/a gives different accuracy.

  !Now generalized to PSI(r)= psilim +(psimag-psilim)*(1-(r/a)^n)^m
  one_ran= (1.d0-ra**psi_n) !== (1-(r/a)^n)
  dpsidr= -psi_n*psi_m*(psimag-psilim)*one_ran**(psi_m-1) &
                      *(ra**(psi_n-1))/a

  ! Major radius [cm] along magnetic surface:
  Rs= rmag + drr0*r + r*dcos(tpbs)  !we assume Shafr.shift=-drr0*r
  Zs= zmag + akappa*r*sint ! Vertical coord [cm] along magnetic surface

  ! Denominator in Eq.(37), Miller:
  denom=  dcos(beta*sint) + drr0*cost &
        + (sk - sd*cost + (1.d0 + sk)*beta*cost)*sint*dsin(tpbs)

  ! dr/dR
  ![checked this for general case dR0/dr#0, d(delta)/dr#0, d(kappa)/dr#0  --YuP]
  dr_dR= cost/denom   !-> cos(polang) for circular

  ! dr/dZ
  dr_dZ= dsin(tpbs)*(1.d0 + beta*cost)/(akappa*denom)
  !-> sin(polang) for circular

  ! Vector in tangential to m.surf. direction, along pos. pol.angle:
  ! (-dr/dZ, +dr/dR)  -> (-sin(polang), +cos(polang)) for circular m.surf.

  !This is basically Eq.(37), Miller :
  !Bp= (dpsidr/Rs)*dsqrt( dr_dZ**2 + dr_dR**2 )

  !PSI_2=  psimag -(psimag-psilim)*(r/a)**2 !ASSUMING parabola !!!
  !Now generalized to PSI(r)= psilim +(psimag-psilim)*(1-(r/a)^n)^m
  PSI=  psilim +(psimag-psilim)*one_ran**psi_m
  ! Note: one_ran= (1.d0-ra**psi_n)
  ! In the above, we forced psi(r) to have max at magn.axis;
  ! but the proper direction of Bpol field is determined by cursign:
  BR=   +cursign*abs(dpsidr/Rs)*dr_dZ
  BZ=   -cursign*abs(dpsidr/Rs)*dr_dR
  BPHI=  bsign*abs(fpsieq)/Rs

  return
end subroutine eq_miller

!======================================================================
!======================================================================

end module eqelpse_mod
