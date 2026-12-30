module urfelem_mod
!SF[2026-12-30] Data of the ray elements for urfkern. They are set when a ray first gets to
! an element: often most of the elements of a ray file are never reached.
  use error_m, only: run_error, txt
  use urfkern_mod, only: first_above
  implicit none
  private
  public :: elength, urfelem

contains

pure real(dp) function elength(is,ir,krf)
! Length of a ray element
  use param_m, only: dp
  use urf_m
  integer, intent(in) :: is, ir, krf
  if (is == 1) then
    elength=ws(1,ir,krf)
  elseif (is < nrayelt(ir,krf)) then
    elength=.5d0*(ws(is+1,ir,krf)-ws(is-1,ir,krf))
  else
    elength=.5d0*(ws(is,ir,krf)-ws(is-1,ir,krf))
  endif
end function elength

subroutine urfelem(ir,itype,nm,ns)
! Set the elements of ray ir of wave type itype, up to ns, for its nm modes.
  use urf_m
  use urfel_m
  integer, intent(in) :: ir, itype, nm, ns
  integer :: is, lr, ll, m, n1
  type(relem), allocatable :: e(:,:)
  if (rel(ir,itype)%n >= ns) return
  n1=rel(ir,itype)%n
  allocate(e(nm,ns))
  if (n1 > 0) e(:,1:n1)=rel(ir,itype)%e(:,1:n1)
  do is=n1+1,ns
    call urfplace(is,ir,irfn(itype),lr,ll)
    do m=1,nm
      call setelem(e(m,is),is,ir,irfn(itype)+m-1,lr,ll)
    enddo
  enddo
  call move_alloc(e,rel(ir,itype)%e)
  rel(ir,itype)%n=ns
end subroutine urfelem

subroutine urfplace(is,ir,krf,lr,ll)
! Flux surface lr (of lrzmax) and poloidal position ll of a ray element. The volume of
! surface lr goes up to psivalm(lr). Elements outside of the last one belong to it.
  use param_m, only: dp
  use const_m
  use input_m
  use mesh_m
  use equil_m
  use urf_m
  integer, intent(in) :: is, ir, krf
  integer, intent(out) :: lr, ll
  real(dp) :: psi, rr, zz, th
  real(dp), external :: terp2
  rr=min(max(wr(is,ir,krf),er(1)),er(nnr))
  zz=min(max(wz(is,ir,krf),ez(1)),ez(nnz))
  psi=terp2(rr,zz,nnr,er,nnz,ez,epsi,epsirr,epsizz,epsirz,nnra,0,0)
  lr=1
  do while (lr < lrzmax .and. psimag-psivalm(lr) <= psimag-psi)
    lr=lr+1
  enddo
  if (eqsym /= "none") then  ! up-down symmetric
    th=atan2(abs(zz-zmag),rr-rmag)
  else
    th=atan2(zz-zmag,rr-rmag)
    if (th < 0.d0) th=th+twopi
  endif
  ll=first_above(th,pol(1,lr),lz)
  if (ll > lz) then
    if (abs(th-pol(lz,lr)) >= em12*th) call run_error('urfelem', &
      'no poloidal angle found for ray '//txt(ir)//', element '//txt(is)//', wave '//txt(krf))
    ll=lz-1
    th=pol(lz,lr)
  endif
  if (ll > 1) then
    if (pol(ll,lr)-th > th-pol(ll-1,lr)) ll=ll-1
  endif
end subroutine urfplace

subroutine setelem(e,is,ir,krf,lr,ll)
! One element and mode. The resonance is
!   v_par=c*(1-wcn/gamma)/n_par,  wcn=n*(cyclotron frequency)/omega
! for n_par in the range wnpar-wdnpar/2 to wnpar+wdnpar/2. For ions gamma=1. There is no
! resonance if n_par changes sign in this range, or if v_par is outside of the mesh.
  use param_m, only: dp
  use const_m
  use input_m
  use mesh_m
  use species_m
  use equil_m
  use urf_m
  use urfel_m
  type(relem), intent(out) :: e
  integer, intent(in) :: is, ir, krf, lr, ll
  integer :: k
  logical :: lion, lmirr
  real(dp) :: al, an, dn, qmca, r, s, wc
  complex(dp) :: ep, em, ph
  e%lr=lr
  e%ll=ll
  e%l=indxlr(lr)
  e%pc=urfpwrc(is,ir,krf)
  e%pl=urfpwrl(is,ir,krf)
  s=elength(is,ir,krf)
  an=abs(wnpar(is,ir,krf))
  dn=wdnpar(is,ir,krf)
  k=nrfspecies(krfn(krf))
  lion=kiongg(k) == k
  qmca=abs(charge*bnumb(k)/(fmass(k)*clight))
  wc=qmca*sbtot(is,ir,krf)/omega(krf)
  e%wcn=nharm(krf)*wc
  e%tau=e%wcn/bbpsi(ll,lr)
  if (e%l == 0 .or. s <= 0.d0 .or. dn <= 0.d0 .or. an <= .5d0*dn) return
  if (abs(clight*(1.d0-e%wcn)) >= vnorm*an .or. fluxn(is,ir,krf) == 0.d0) return
  e%r1=clight/((an+.5d0*dn)*vnorm)
  e%r2=clight/((an-.5d0*dn)*vnorm)
  lmirr=wnpar(is,ir,krf) < 0.d0
  if (nharm(krf) == 0) then
    if (e%r1 >= sx(jx)) return
    e%kind=1
  elseif (lion) then
    r=1.d0-e%wcn
    if (r < 0.d0) lmirr=.not.lmirr
    e%r1=abs(r)*e%r1
    e%r2=abs(r)*e%r2
    if (r == 0.d0 .or. e%r1 >= sx(jx)) return
    e%kind=2
  else
    e%kind=3
  endif
  e%isg=1
  e%i0=0
  if (lmirr) then
    e%isg=-1
    e%i0=iy+1
  endif
  e%sk=abs(wnper(is,ir,krf))*vnorm/(wc*clight*bsslstp(krf))
  ! all factors of b except the power, truncd*x**3/gamma, and those of urfscale
  al=.5d0*pi*qmca**2/symm*urfmult*s*sbtot(is,ir,krf)*clight*wnpar(is,ir,krf)**2 &
    /(dn*abs(fluxn(is,ir,krf))*twopi*omega(krf))
  al=sqrt(al/65535.d0)
  r=abs(cwezde(is,ir,krf))
  ph=1.d0
  if (r > 0.d0) ph=conjg(cwezde(is,ir,krf))/r
  ep=.5d0*al*ph*(cwexde(is,ir,krf)+(0.d0,1.d0)*cweyde(is,ir,krf))
  em=.5d0*al*ph*(cwexde(is,ir,krf)-(0.d0,1.d0)*cweyde(is,ir,krf))
  if (e%kind == 1) then      ! J_(-1)=-J_1
    ep=ep-em
    if (lion) ep=-ep
    em=0.d0
  elseif (lion) then         ! ions turn in the other direction
    ph=ep
    ep=em
    em=ph
  endif
  e%a=al*r*e%isg
  e%br=real(ep,dp)
  e%bi=aimag(ep)
  e%cr=real(em,dp)
  e%ci=aimag(em)
end subroutine setelem

end module urfelem_mod
