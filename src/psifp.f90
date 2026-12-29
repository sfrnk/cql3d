module psifp_mod
  use error_m, only: run_error, txt
  use psif_mod, only: psif
  implicit none
  private
  public :: psifp, psiinv

contains

real(dp) function psifp(xz)
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use param_m, only: dp
  real(dp) :: xz
  real(dp) :: gsexm, gsexp, gszxm, gszxp
  real(dp) :: tab(3)
  integer :: itab(3)
!-------------------------------------------------------------------

!mnt  function psifp(arclength)
!mnt  calculates the derivative of psi=B/B0 w.r.t. arclength, as a
!mnt  function of arclength: psifp(s)=dpsi/ds (s)
!mnt  model fields are as for psif.
!
!     OK with eqsym.eq."none".  xz is measured from es(1) and in
!       this case covers a whole poloidal turn.  The function
!       will be negative for xz>es_bmax(lr_).
!
!-------------------------------------------------------------------

  itab(1)=0
  itab(2)=1
  itab(3)=0
  if (machine == "toroidal") then
    if (psimodel == "axitorus") then
      psifp=psifpy(psif(xz))
    else if (psimodel == "spline") then
      call terp1(lorbit(lr_),es(1,lr_),bpsi(1,lr_),d2bpsi(1,lr_), &
        xz,1,tab,itab)
      psifp=tab(2)
      if (trapmod == "enabled") then
!     Reduce B/B_min by the amount trapredc*(B/B_min-1.)
!     This is for purposes of a heuristic check of trapping effects.
        psifp=psifp-trapredc*psifp
      endif
    endif
  else if (machine == "mirror") then
    if (psimodel == "axitorus") then
      psifp=psifpy(psif(xz))
    else if (psimodel == "smith") then
      gszxm=xz-gszb
      gszxp=xz+gszb
      gsexm=exp(-gszxm**2/gslb2)
      gsexp=exp(-gszxp**2/gslb2)
      psifp=2.*(xz/gsla2-gsb*(gszxm*gsexm+gszxp*gsexp)/gslb2)/gsnm
    else if (psimodel == "spline") then
      call terp1(lorbit(lr_),es(1,lr_),bpsi(1,lr_),d2bpsi(1,lr_), &
           xz,1,tab,itab)
      psifp=tab(2)
      if (trapmod == "enabled") then
!     Reduce B/B_min by the amount trapredc*(B/B_min-1.)
!     This is for purposes of a heuristic check of trapping effects.
        psifp=psifp-trapredc*psifp
      endif
    endif
  endif
  return
end function psifp

real(dp) function psifpy(yval)
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use param_m, only: dp
  real(dp) :: yval
  integer :: iupdown
  real(dp) :: xt, xz

!------------------------------------------------------------
!
!mnt  calculates the derivative of bbpsi with respect to arc
!mnt  length along a field line-as a function of bbpsi:
!mnt  psifpy(bbpsi)=dbbpsi/ds (bbpsi)
!
!BH091106:  Only called from psifp, and only for psimodel.eq."axitorus".
!
!------------------------------------------------------------

  iupdown=1

  if (machine == "toroidal") then
    if (psimodel == "axitorus") then
      psifpy=sqrt((yval-1.)*(1.-(yval/psimx(lr_))))*yval* &
        pibzmax(lr_)
    else if (psimodel == "spline") then !But only called with axitorus
      xt=psiinv(yval,iupdown)
      psifpy=psifp(xt)
    endif
  else if (machine == "mirror") then
    if (psimodel == "axitorus") then
      psifpy=sqrt((yval-1.)*(1.-(yval/psimx(lr_))))*yval* &
        pibzmax(lr_)
    else if (psimodel == "smith") then
      xz=psiinv(yval,iupdown)
      psifpy=psifp(xz)
    else if (psimodel == "spline") then !But only called with axitorus
      xt=psiinv(yval,iupdown) !BUG, missing iupdown. [2019-07-08]
      psifpy=psifp(xt)
    endif
  endif
  return
end function psifpy

real(dp) function psiinv(yval,iupdown)
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use mpi_m
  use param_m, only: dp
  integer :: iupdown
  real(dp) :: yval
  integer :: i, isign, nhalve, niter
  real(dp) :: relerr, sl, snew, sold, sr, toll, yo
!---------------------------------------------------------------------

!mnt  function psiinv(psi)
!mnt  calculates the arclength s associated with given value of
!mnt  yval=psi=B(s)/B0,  ie., performs the functional inversion of
!mnt  psi(s,lr_):   thus psi(psiinv(psi))=psi or psiinv(psi(s))=s.
!
!     yval is a psi(=B(s)/B0) value.
!     Note: Assuming u=u0 (energy conservation),
!           we have B(s)/B0= [sin(theta)/sin(theta0)]^2
!           For a trapped particle: B(s)/B0= [1/sin(theta0)]^2
!           at the bouncing point.
!
!     iupdown=1 (upper equilibrium) or -1 (lower), for eqsym="none".
!     Arclength is measured counter-clockwise from s=0 at the
!     minimum |B|-pt, in either case.
!
!---------------------------------------------------------------------

  toll=1.e-8
  nhalve=10
  niter=0

  isign=+1
  if (eqsym == "none" .and. iupdown == -1) isign=-1

  if (yval < 1. .or. yval > psimx(lr_)) then
    call run_error('psiinv','B/B0='//txt(yval)//' is not on surface '//txt(lr_)// &
      ', where the largest value is '//txt(psimx(lr_)))
  else if (yval == 1.) then
    psiinv=0.
    return
  else if (abs(psimx(lr_)-yval) < 1.e-13) then
    psiinv=z_bmax(lr_)
    return
  else
    if (isign == 1) then
      sold=((yval-1.)/(psimx(lr_)-1.))*z_bmax(lr_)
    else
      sold=((yval-1.)/(psimx(lr_)-1.))*(zmax(lr_)-z_bmax(lr_))
    endif
  endif

  if (isign == 1) then
    sl=0.
    sr=zmax(lr_)
  else
    sl=zmax(lr_)
    sr=z_bmax(lr_)
  endif
15 continue
  do i=1,nhalve
    yo=psif(sold)
    if (yo < yval) then
      sl=sold
    else
      sr=sold
    endif
    sold=(sr+sl)*0.5
  end do
  relerr=abs((sl-sr)/sr)
  if(relerr < toll) then
    psiinv=sold
    return
  endif
!     Newton-Raphson interation:
10 snew=sold-(psif(sold)-yval)/psifp(sold)  !psifp has sign=isign
  if (((snew > sr).or.(snew < sl)).and.isign == 1) then
    sold=(sl+sr)*0.5
    go to 15
  endif
  if (((snew > sl).or.(snew < sr)).and.isign == -1) then
    sold=(sl+sr)*0.5
    go to 15
  endif
  relerr=abs((snew-sold)/sold)
  if (relerr < toll) go to 30
  niter=niter+1
  if (niter > 100) call run_error('psiinv','no convergence for B/B0='//txt(yval)//' on surface '// &
    txt(lr_))
20 continue
  sold=snew
  go to 10
30 psiinv=snew
  return
end function psiinv

end module psifp_mod
