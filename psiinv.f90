
!
real(dp) function psiinv(yval,iupdown)
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use mpi_m
  use param_m, only: dp
  implicit none
  integer :: iupdown
  real(dp) :: yval
  integer :: i, isign, nhalve, niter
  real(dp) :: psif, psifp, relerr, sl, snew, sold, sr, toll, yo
  save
!---------------------------------------------------------------------
!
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

  data toll/1.e-8/,nhalve/10/
  niter=0

  isign=+1
  if (eqsym == "none" .and. iupdown == -1) isign=-1

  if (yval < 1. .or. yval > psimx(lr_)) then
    if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
      if (lserial) write(*,*)'psiinv: lr_, yval, psimx(lr_)=', lr_, yval,psimx(lr_)
    endif
    call diagwrng(7)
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
  if (niter > 100) call diagwrng(2)
20 continue
  sold=snew
  go to 10
30 psiinv=snew
  return
end
