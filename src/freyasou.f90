! Source of fast ions on the mesh of the Fokker-Planck equation, from the birth points of
! NFREYA.
module freyasou_mod
  use eqfpsi_mod, only: eqfpsi
  use error_m, only: run_error, txt, warn
  use frpart_mod, only: nbatch, part_collect, part_range, rnorm2, rstart, rstream
  use frsmooth_mod, only: frsmooth
  use lookup_mod, only: luf_bin
  use ownsurf_mod, only: own_diag
  use sourcpwr_mod, only: sourcpwr
  use tdnflxs_mod, only: tdnflxs
  use tdtoaray_mod, only: tdtoaray
  implicit none
  private
  public :: freyasou

contains

subroutine freyasou(qx,qy,qz,qr,vx,vy,vz,wt,iqts,curdep, &
  bmsprd,multiply,multiplyn,ranseed,ibstart)
! Bounce averaged source, from iqts birth points (qx,qy,qz), at the radius qr, with
! velocities (vx,vy,vz) in Cartesian coordinates and weights wt. The surface of a particle
! is that of its birth point, or with fr_gyro="enabled" of its gyro-center.
!     curdep   particles/s deposited in the plasma: the source is scaled to this
!     multiply, multiplyn, bmsprd: with multiply /= "disabled", each birth point becomes
!              multiplyn points, normally distributed around it with a standard deviation of
!              bmsprd*radmin
!     ibstart  a beam of the species
! With multiply="disabled", qx to qz and vx, vy are changed to those of the gyro-center and
! without the rotation of the plasma.
!
! !SF[2026-12-29] Each particle is placed on the mesh once, by the threads of all ranks, and
! then all are added up in their order. Before, all were looked at for each surface.
  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use equil_m
  use freya_m
  use mpi_m
  use source_m
  use threads_m
  use work_m
  integer, parameter :: nval = 10    ! numbers for each particle, see place
  integer, intent(in) :: iqts, multiplyn, ibstart
  character(8), intent(in) :: multiply
  real(dp), intent(in) :: curdep, bmsprd, ranseed, wt(*)
  real(dp), intent(inout) :: qx(*), qy(*), qz(*), qr(*), vx(*), vy(*), vz(*)
  integer :: i, iside, j, k, ll, m, m1, m2, ma, np
  real(dp) :: aa, curnorm, qmc, scal_s, scalfact, sprd, total(3)
  real(dp) :: psiedge(lrza), s(lrza), d2vphipl(lrza), workk(3*lrza+1)
  real(dp), allocatable :: a(:,:)
  logical :: lrot, lmult

  if (nso <= 0) call run_error('freyasou','a beam needs nso=1')
  k=kfrsou(ibstart)
  qmc=charge*bnumb(k)/(fmass(k)*clight)

! psivalm(l) is psi at the outer edge of the volume dvol(l)
  psiedge(1:lrz)=psimag-psivalm(1:lrz)
  psiedge(lrz)=psimag-psilim

! The rotation vphipl is taken off the velocity of the ions
  lrot=n+1 >= nonvphi .and. n+1 < noffvphi
  if (lrot) then
    lrot=any(vphipl(1:lrz) /= 0.) .and. rmag > 1.d-8
    if (lrot .and. multiply /= "disabled") call run_error('freyasou','rotation (nonvphi) '// &
      'needs multiply="disabled"')
    i1p(1)=4
    i1p(2)=4
    if (lrot) call coeff1(lrzmax,equilpsp(1),vphipl,d2vphipl,i1p,1,workk)
  endif

  lmult=multiply /= "disabled"
  ma=1
  if (lmult) ma=multiplyn
  sprd=bmsprd*radmin
  np=iqts*ma
  allocate(a(nval,np))
  a=0.
  call part_range(np,m1,m2)
  !$omp parallel num_threads(nthreads) private(m)
  !$omp do schedule(dynamic)
  do m=m1,m2,nbatch
    call place(m,min(m2,m+nbatch-1),a(:,m:min(m2,m+nbatch-1)))
  enddo
  !$omp end do nowait
  call threads_wait
  !$omp end parallel
  call part_collect('freyasou',nval,np,a)

! Add up. s: integral over velocity for each surface.
  do ll=l1own,min(l2own,lrz)
    source(:,:,k,ll)=0.
  enddo
  s=0.
  total=0.
  do m=1,np
    total(1)=total(1)+wt((m-1)/ma+1)
    ll=nint(a(2,m))
    if (ll == 0) cycle    ! outside of the plasma
    total(2)=total(2)+wt((m-1)/ma+1)
    if (a(5,m) < 0.) total(3)=total(3)+wt((m-1)/ma+1)
    i=nint(a(3,m))
    j=nint(a(4,m))
    aa=abs(a(5,m))
!   trapped ions are divided over both directions
    do iside=1,2
      if (i >= itl_(ll) .and. i <= itu_(ll)) then
        if (iside == 2) i=iy+1-i
        s(ll)=s(ll)+0.5*aa*cynt2(i,ll)*cint2(j)*vptb(i,lrindx(ll))
        if (ll >= l1own .and. ll <= l2own) source(i,j,k,ll)=source(i,j,k,ll)+0.5*aa
      elseif (iside == 1) then
        s(ll)=s(ll)+aa*cynt2(i,ll)*cint2(j)*vptb(i,lrindx(ll))
        if (ll >= l1own .and. ll <= l2own) source(i,j,k,ll)=source(i,j,k,ll)+aa
      endif
    enddo
  enddo

! Positions and velocities for the plots
  if (.not.lmult) then
    qx(1:np)=a(6,:)
    qy(1:np)=a(7,:)
    qz(1:np)=a(8,:)
    qr(1:np)=sqrt(a(6,:)**2+a(7,:)**2)
    vx(1:np)=a(9,:)
    vy(1:np)=a(10,:)
  endif
  deallocate(a)
  if (lroot) write(*,'(a,2f8.5)') ' freyasou: fraction of the ions in the plasma, of these '// &
    'above enorm:',total(2)/max(total(1),em300),total(3)/max(total(2),em300)
  if (total(3) > 0.) call warn('freyasou','beam ions are faster than the mesh allows, and put at '// &
    'its end: increase enorm','(fraction '//txt(total(3)/total(2))//')')

! asor will be the current (particles/s/cm**3) of each surface, and curnorm is the total
  curnorm=0.
  do ll=1,lrz
    call tdnflxs(ll)
    asor(k,1,lr_)=s(ll)/zmaxpsi(lr_)*one_
    asorz(k,1,lr_)=asor(k,1,lr_)
    curnorm=curnorm+dvol(lr_)*asor(k,1,lr_)
    call tdtoaray
  enddo
  tr3(1:lrz)=1.

! Smooth the profile, if smooth is .005 or more: this changes tr3 and curnorm
  call frsmooth(k,curnorm)
  if (.not.(curnorm > 0.)) call run_error('freyasou','no beam particles in the plasma: '// &
    'curnorm='//txt(curnorm)//'. Check the beam geometry, energy and density')
  scalfact=curdep/curnorm
  if (lroot) write(*,'(a,1p3e11.3)') ' freyasou: scalfact,curdep,curnorm=', &
    scalfact,curdep,curnorm

  do ll=1,lrz
    call tdnflxs(ll)
    scal_s=scalfact*tr3(ll)
    asor(k,1,lr_)=asorz(k,1,lr_)*scal_s
    xlncur(k,lr_)=asor(k,1,lr_)*zmaxpsi(lr_)
    xlncurt(lr_)=xlncur(k,lr_)
    if (lown_) then
      source(:,:,k,ll)=source(:,:,k,ll)*scal_s
      call sourcpwr(k)
    endif
    call tdtoaray
  enddo
  call own_diag(1,lrors)    ! sorpw_nbi to all ranks

contains

subroutine place(ma1,ma2,a)
! Particles ma1 to ma2. a(1,m)=m, a(2,m) the surface or 0, a(3,m), a(4,m) indices of pitch
! angle and speed, a(5,m) source there, negative if it is faster than the mesh allows,
! a(6:8,m) position, a(9:10,m) vx and vy.
  integer, intent(in) :: ma1, ma2
  real(dp), intent(out) :: a(nval,ma1:ma2)
  integer :: i, itb(3), j, jp, ll, lr, m
  real(dp) :: b(3), bmag, bzero, c, cosp, p(3), pol, psi, r, sinp, tb(3), theta, v(3), &
    vmag, vphi, vr, x, y
  type(rstream) :: st

  itb=[1,0,0]
  do m=ma1,ma2
    a(:,m)=0.
    a(1,m)=m
    jp=(m-1)/ma+1
    p=[qx(jp),qy(jp),qz(jp)]
    v=[vx(jp),vy(jp),vz(jp)]
    if (lmult) then
      call rstart(st,ranseed,2,m,ibstart,0)
      call rnorm2(st,x,y)
      p(1)=p(1)+sprd*x
      p(2)=p(2)+sprd*y
      call rnorm2(st,x,y)
      p(3)=p(3)+sprd*x
    endif

    call field(p,r,psi,b)
    if (fr_gyrop == "enabled" .and. r > 1.d-8) then
!     to the gyro-center: (v x B)/|B|/omega_c
      p=p+[v(2)*b(3)-v(3)*b(2),v(3)*b(1)-v(1)*b(3),v(1)*b(2)-v(2)*b(1)]/(qmc*sum(b**2))
      call field(p,r,psi,b)
    endif

    if (lrot .and. r > 1.d-8) then
      x=min(max(-psi,equilpsp(1)),-psilim)
      call terp1(lrzmax,equilpsp(1),vphipl,d2vphipl,x,1,tb,itb)
      cosp=p(1)/r
      sinp=p(2)/r
      vphi=-sinp*v(1)+cosp*v(2)-tb(1)*r/rmag
      vr=cosp*v(1)+sinp*v(2)
      v(1)=vr*cosp-vphi*sinp
      v(2)=vr*sinp+vphi*cosp
    endif
    a(6:8,m)=p
    a(9:10,m)=v(1:2)
    if (psi < psilim .or. r <= 1.d-8) cycle

!   Pitch angle, positive in the direction of positive toroidal velocity, and with the
!   magnetic moment from there to the midplane. B can be a little less than its minimum on
!   the surface, by errors of interpolation.
    ll=luf_bin(psimag-psi,psiedge,lrz)
    lr=lrindx(ll)
    vmag=sqrt(sum(v**2))
    bmag=sqrt(sum(b**2))
    c=bsign*dot_product(b,v)/(bmag*vmag)
    call terp1(lrzmax,equilpsp(1),bmdplne,d2bmdpl,-psi,1,tb,itb)
    bzero=tb(1)
    if (bmag < 0.99*bzero) call warn('freyasou','B at a birth point of a beam ion is below the '// &
      'minimum on the surface: reset')
    theta=asin(sqrt(max(0._dp,1.-c**2)*min(1._dp,bzero/bmag)))
    if (c < 0.) theta=pi-theta

    j=luf_bin(vmag/vnorm,xmidpt,jx)
    i=luf_bin(theta,ymid(1,ll),iy)
!   symm: vptb is for half of the orbit if the equilibrium is up-down symmetric
    a(2,m)=ll
    a(3,m)=i
    a(4,m)=j
    a(5,m)=wt(jp)*bmdplne(lr)/(cynt2(i,ll)*cint2(j)*dpsi(lr)*twopi*vptb(i,lr)*one_*symm)
    if (vmag/vnorm > xmidpt(jx)) a(5,m)=-a(5,m)
  enddo
end subroutine place

subroutine field(p,r,psi,b)
! Major radius, poloidal flux and magnetic field at the point p
  real(dp), intent(in) :: p(3)
  real(dp), intent(out) :: r, psi, b(3)
  real(dp) :: dpr, dpz, f, ffp, terp2
  external terp2
  r=sqrt(p(1)**2+p(2)**2)
  psi=terp2(r,p(3),nnr,er,nnz,ez,epsi,epsirr,epsizz,epsirz,nnra,0,0)
  b=0.
  if (r <= 1.d-8) return    ! in a mirror machine
  dpr=terp2(r,p(3),nnr,er,nnz,ez,epsi,epsirr,epsizz,epsirz,nnra,1,0)
  dpz=terp2(r,p(3),nnr,er,nnz,ez,epsi,epsirr,epsizz,epsirz,nnra,0,1)
  call eqfpsi(psi,f,ffp)
  b(1)=(-cursign*dpz*p(1)-bsign*f*p(2))/r**2
  b(2)=(-cursign*dpz*p(2)+bsign*f*p(1))/r**2
  b(3)=cursign*dpr/r
end subroutine field

end subroutine freyasou

end module freyasou_mod
