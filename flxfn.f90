module flxfn_mod
  use error_m, only: run_error
  implicit none
  private
  public :: flxfn

contains

real(dp) function flxfn(ra)
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use param_m, only: dp
  real(dp) :: ra
  integer :: idata, last, next
  real(dp) :: atemp, btemp, currnorm, currwth, denn, expfact, prf, psi0, robtemp, &
    robtempn, sum, term, wth2, wth2n, xra, xrbtemp
  save

!mnt  This routine calculates the poloidal magnetic field and the
!mnt  flux function at (normalized) radius ra (r/radmin) based on a
!mnt  gaussian current profile of specified width.

  data idata/0/
!BH151202 Attempting to get code working with machine.eq.'mirror'
  if (machine /= "toroidal".and.machine /= "mirror") call run_error('flxfn','machine="'// &
    trim(machine)//'" should be "toroidal"')
  if (idata == 1) go to 10
  currwth=.5
  currnorm=1.-exp(-(1./currwth)**2)
  psi0=-radmin*radmaj*bth/currnorm*0.5
  wth2=1./currwth/currwth
  idata=1
10 continue
  xra=ra/currwth
  xrbtemp=xra*xra
  if (xrbtemp < 1.e-13) then
    prf=xrbtemp/currnorm
  else
    expfact=exp(-xrbtemp)
    prf=(1.-expfact)/currnorm
  endif
  bthr(lr_)=0.
  atemp=sqrt(radmaj**2-(ra*radmin)**2)
  btemp=atemp/(radmaj**2-radmin**2)**.5
  if (ra > 0.) bthr(lr_)=btemp*bth*prf/ra
  robtemp=ra*ra
  wth2n=1.
  robtempn=1.
  denn=1.
  next=1
  last=1
  sum=0.
20 continue
  wth2n=wth2n*wth2
  robtempn=robtempn*robtemp
  denn=-denn*next*next/last
  term=wth2n*(1.-robtempn)/denn
  sum=sum+term
  last=next
  next=next+1
  if (next < 100) go to 20
  flxfn=psi0*sum
  return
end function flxfn

end module flxfn_mod
