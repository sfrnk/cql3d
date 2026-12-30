module urfwgt_mod
!SF[2026-12-30] Weights for the damping of the rays.
!
! The damping of a ray element is a sum over the points of its resonance. It is linear in
! the diffusion coefficient b of the element, and c is b times a factor: with
!   c = b*(tau/gamma-sinn**2)/(x*coss*sinn),  tau=n*(cyclotron frequency)/(omega*bbpsi)
! the damping is sum(b0*(wgt1+tau*wgt2)), where b0 is b without the factors which are the
! same for all elements. So the derivatives of f, the averages to the half mesh and the
! condition at the trapped-passing boundary are needed only once for each surface.
  use tdnflxs_mod, only: tdnflxs
  use urfavg_mod, only: urfavg
  implicit none
  private
  public :: urfgeom, urfscale, urfwgt

contains

subroutine urfgeom
! Tables of the mesh for urfkern. Called once, after urfbes.
  use param_m
  use input_m
  use mesh_m
  use species_m
  use urf_m
  use urfel_m
  use urfkern_mod, only: first_above, nts
  integer :: i, j, krf, l, ll, lr, m
  real(dp) :: d
  logical :: lrel
  if (allocated(tbes)) deallocate(tbes)
  allocate(tbes(0:nbssltbl,3,mrfn))
  do krf=1,mrfn
    tbes(1:nbssltbl,1,krf)=jb0(:,krf)
    tbes(1:nbssltbl,2,krf)=jbp1(:,krf)
    tbes(1:nbssltbl,3,krf)=jbm1(:,krf)
    tbes(0,:,krf)=tbes(1,:,krf)
  enddo
  if (allocated(geou)) return

  jpu=((jx+7)/8)*8+8
  allocate(xu(jpu),rsxu(jpu),gamiu(jpu),jtsx(0:nts+1))
  xu=x(jx)
  xu(1:jx)=x(1:jx)
  gamiu=gammi(jx)
  gamiu(1:jx)=gammi(1:jx)
  rsxu=1.d0/sx(jx)
  rsxu(1)=1.d30
  rsxu(2:jx)=1.d0/sx(2:jx)
  htsx=nts/sx(jx)
  do m=0,nts
    jtsx(m)=first_above(m/htsx*(1.d0-1.d-14),sx,jx)
  enddo
  jtsx(nts:nts+1)=jx+1

  lrel=.false.
  do krf=1,mrfn
    if (nharm(krf) /= 0 .and. kiongg(nrfspecies(krfn(krf))) /= nrfspecies(krfn(krf))) lrel=.true.
  enddo
  ncol0=min(((maxval(iyh_(1:lrors))+1+7)/8)*8,iy)
  ngeo=ncol0
  if (lrel) ngeo=iy
  allocate(geou(0:ngeo,5,lz,lrz))
  !$omp parallel do private(l,lr,ll,i,d)
  do l=1,lrz
    lr=lrindx(l)
    do ll=1,lz
      geou(0,:,ll,l)=0.d0
      geou(0,igcm,ll,l)=-1.d0
      geou(1:ngeo,igcm,ll,l)=cosmz(1:ngeo,ll,lr)
      geou(1:ngeo,igsn,ll,l)=sinz(1:ngeo,ll,lr)
      geou(1:ngeo,igcz,ll,l)=cosz(1:ngeo,ll,lr)
      do i=0,ngeo
        geou(i,igrcm,ll,l)=1.d30
        if (geou(i,igcm,ll,l) < -1.d-30) geou(i,igrcm,ll,l)=-1.d0/geou(i,igcm,ll,l)
      enddo
      do i=1,ngeo
        d=geou(i,igcm,ll,l)-geou(i-1,igcm,ll,l)
        geou(i,igrdq,ll,l)=0.d0
        if (d > 1.d-30) geou(i,igrdq,ll,l)=65535.d0/d
      enddo
    enddo
  enddo
  !$omp end parallel do
  allocate(wgt1(jpu,iy,lrz,ngen),fluxb(0:jx,3,lrz,ngen))
  allocate(wgt2(jpu,iy,lrz,merge(ngen,0,any(nharm(1:mrfn) /= 0))))
end subroutine urfgeom

subroutine urfwgt(k,mlo,mhi,lsecond,ldamp)
! Weights of species k for the points in rows mlo(i,l) to mhi(i,l). lsecond: with the
! derivatives as in the FP equation (coef*), from g_, else simple ones, from f.
! ldamp=.false.: no damping, all weights are 0. Also averages f for urfdmp="secondd".
  use input_m
  use mesh_m
  use threads_m
  use timers_m
  use urfel_m, only: fluxb
  integer, intent(in) :: k, mlo(iy,lrz), mhi(iy,lrz)
  logical, intent(in) :: lsecond, ldamp
  integer :: l
  !$omp parallel private(l)
  call tmr_start(kt_urfwgt)
  !$omp do schedule(dynamic)
  do l=1,lrz
    if (urfdmp == "secondd") call urfavg(k,lmdpln(l))
    if (maxval(mhi(:,l)) == 0) cycle
    call tdnflxs(lmdpln(l))
    if (.not.ldamp) fluxb(:,:,l,k)=0.d0
    call wgtsurf(k,l,mlo(1,l),mhi(1,l),minval(mlo(:,l)),min(maxval(mhi(:,l)),jx),lsecond,ldamp)
  enddo
  !$omp end do nowait
  call threads_wait
  call tmr_stop(kt_urfwgt)
  !$omp end parallel
end subroutine urfwgt

subroutine wgtsurf(k,l,mlo,mhi,j1,j2,lsecond,ldamp)
! One surface: from the factors ub and uc of b and c to those of the kernel
  use param_m, only: dp
  use input_m
  use mesh_m
  use surf_m
  use urf_m
  use urfel_m
  integer, intent(in) :: k, l, mlo(iy), mhi(iy), j1, j2
  logical, intent(in) :: lsecond, ldamp
  integer :: i, j
  real(dp) :: e, s, ub(iy,0:jx), uc(iy,0:jx)
  if (.not.ldamp) then
    ub(:,j1:j2)=0.d0
    uc(:,j1:j2)=0.d0
  elseif (lsecond) then
    call wgtsecond(k,l,j1,j2,ub,uc)
  else
    call wgtfirst(k,j1,j2,ub,uc)
  endif
  do i=1,iy
    if (mhi(i) == 0) cycle
    call urfscale(i,s,e)
    do j=mlo(i),min(mhi(i),jx)
      wgt1(j,i,l,k)=truncd(j)*gammi(j)*xcu(j)*s*(ub(i,j)-sinn(i,l_)**2*e/x(j)*uc(i,j))
    enddo
    wgt1(jx+1:jpu,i,l,k)=0.d0
    if (size(wgt2,4) == 0) cycle
    do j=mlo(i),min(mhi(i),jx)
      wgt2(j,i,l,k)=truncd(j)*gammi(j)**2*xcu(j)*s*e/x(j)*uc(i,j)
    enddo
    wgt2(jx+1:jpu,i,l,k)=0.d0
  enddo
end subroutine wgtsurf

subroutine urfscale(i,s,e)
! Factors of b and c which depend only on the pitch angle: b=s*truncd*x**3/gamma*(kernel)
! and c=b*e*(tau/gamma-sinn**2)/x. In the trapped region s has 1/2, since b is added to the
! point on the other side of pi/2 at the end.
  use param_m, only: dp
  use equil_m
  use mesh_m
  use surf_m
  use urf_m
  integer, intent(in) :: i
  real(dp), intent(out) :: s, e
  s=vnorm3/dpsi(lr_)*abs(coss(i,l_))
  if (i >= itl .and. i <= itu) s=.5d0*s
  e=0.d0
  if (sinn(i,l_) /= 0.d0) e=1.d0/(coss(i,l_)*sinn(i,l_))
end subroutine urfscale

subroutine wgtfirst(k,j1,j2,ub,uc)
! urfdmp="firstd": simple differences of f. No points next to the loss cone.
  use param_m, only: dp
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use equil_m
  use dist_m
  use source_m
  use urf_m
  integer, intent(in) :: k, j1, j2
  real(dp), intent(inout) :: ub(iy,0:jx), uc(iy,0:jx)
  integer :: i, im1, ip1, j, jm1, jp1, lg
  real(dp) :: al, t
  lg=lgone(l_)
  do j=j1,j2
    ub(:,j)=0.d0
    uc(:,j)=0.d0
    if (j == jx) cycle
    jp1=j+1
    jm1=max(j-1,1)
    al=-x(j)*gammi(j)*dx(j)*zmaxpsii(lr_)*dvol(lr_)*fmass(k)/vnorm2
    do i=1,iy
      ip1=min(i+1,iy)
      im1=max(i-1,1)
      if (gone(i,jp1,k,lg)+gone(i,jm1,k,lg) < 0.d0) cycle
      if (gone(ip1,j,k,lg)+gone(im1,j,k,lg) < 0.d0) cycle
      t=al*cynt2(i,l_)
      if (i >= itl .and. i <= itu) t=2.d0*t
      ub(i,j)=t*.5d0*dxi(j)*(f(i,jp1,k,l_)-f(i,jm1,k,l_))
      uc(i,j)=t*.5d0*dyi(i,l_)*(f(ip1,j,k,l_)-f(im1,j,k,l_))
    enddo
  enddo
end subroutine wgtfirst

subroutine wgtsecond(k,l,j1,j2,ub,uc)
! urfdmp="secondd": the flux in momentum is taken between the rows, from averages of b and c
! of two rows, as in the FP equation (coefmidv, gfi). Row j has the terms of the fluxes at
! j+1/2 and j-1/2. At itl and itu, b and c are averages of the neighbours, and the flux is
! that of the condition at the trapped-passing boundary (gftp in advnce.h).
  use param_m, only: dp
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use equil_m
  use fpcoef_m
  use urf_m
  use urfel_m
  integer, intent(in) :: k, l, j1, j2
  real(dp), intent(inout) :: ub(iy,0:jx), uc(iy,0:jx)
  integer :: i, j
  real(dp) :: al, t, zf, th2(iy), fm(0:iy+1)
  th2(:)=cynt2(1:iy,l_)
  th2(itl:itu)=2.d0*th2(itl:itu)
  zf=.5d0*zmaxpsii(lr_)*dvol(lr_)*fmass(k)/vnorm2
  if (j1 == 1) then
    ub(:,0)=0.d0
    uc(:,0)=0.d0
  endif
  ! (row jx-1 is always there if jx is, for the end of this routine)
  do j=max(min(j1,jx-1)-1,1),j2
    if (j < jx) then
      al=zf*(tcsgm1(j)-tcsgm1(j+1))
      !$omp simd
      do i=0,iy+1
        fm(i)=g_(i,j+1,k,l_)+(g_(i,j,k,l_)-g_(i,j+1,k,l_))*dj(i,j,k,l_)
      enddo
      !$omp simd
      do i=1,iy
        ub(i,j)=th2(i)*al*exp5(j)*xcensq(j)*.5d0*(g_(i,j+1,k,l_)-g_(i,j,k,l_))
        uc(i,j)=th2(i)*al*.25d0*dyi(i,l_)*(fm(i+1)-fm(i-1))
      enddo
      t=ub(itu,j)*.5d0*vptb(itu,lr_)
      ub(itu,j)=0.d0
      ub(itu-1,j)=ub(itu-1,j)+t/vptb(itu-1,lr_)
      ub(itu+1,j)=ub(itu+1,j)+t/vptb(itu+1,lr_)
      t=ub(itl,j)*.5d0*vptb(itl,lr_)
      ub(itl,j)=0.d0
      ub(itl-1,j)=ub(itl-1,j)+t/vptb(itl-1,lr_)
      ub(itl+1,j)=ub(itl+1,j)+t/vptb(itl+1,lr_)
    else
      ! c of the last row itself: the older urfmidv did not average it, nor set it to 0
      al=2.d0*zf*tcsgm1(jx)
      fm(:)=g_(0:iy+1,jx,k,l_)
      ub(:,jx)=0.d0
      do i=1,iy
        uc(i,jx)=th2(i)*al*.25d0*dyi(i,l_)*(fm(i+1)-fm(i-1))
      enddo
    endif
    uc(1,j)=0.d0
    uc(iy,j)=0.d0
    uc(itl,j)=0.d0
    uc(itu,j)=0.d0
    fluxb(j,1,l,k)=.25d0*vptb(itl,lr_)/vptb(itl-1,lr_)*eyp5(itl-1,l_)*(fm(itl)-fm(itl-1))
    fluxb(j,2,l,k)=.5d0*vptb(itl,lr_)/vptb(itl+1,lr_)*eyp5(itl,l_)*(fm(itl+1)-fm(itl))
    fluxb(j,3,l,k)=.25d0*vptb(itl,lr_)/vptb(itu+1,lr_)*eyp5(itu,l_)*(fm(itu+1)-fm(itu))
    if (j < jx) then
      if (itl-1 == 1) fluxb(j,1,l,k)=0.d0
      if (itu+1 == iy) fluxb(j,3,l,k)=0.d0
    endif
    uc(itl-1,j)=uc(itl-1,j)+.5d0*th2(itl)*al*fluxb(j,1,l,k)
    uc(itl+1,j)=uc(itl+1,j)+.5d0*th2(itl)*al*fluxb(j,2,l,k)
    uc(itu+1,j)=uc(itu+1,j)+.5d0*th2(itu)*al*fluxb(j,3,l,k)
  enddo
  do j=j2,min(j1,jx-1),-1
    if (j == jx) then
      ub(:,j)=ub(:,j-1)/xsq(j)
      uc(:,j)=uc(:,j)+uc(:,j-1)
    elseif (j == 1) then
      ub(:,1)=0.d0
    else
      ub(:,j)=(ub(:,j)+ub(:,j-1))/xsq(j)
      if (j == 2) ub(:,2)=ub(:,2)+ub(:,1)/xsq(2)
      uc(:,j)=uc(:,j)+uc(:,j-1)
    endif
  enddo
  if (j2 == jx) then
    ! In the last row, the older urfdamp2 also counted the flux from itu+1 at itl
    t=th2(itl)*zf*tcsgm1(jx)
    uc(itu+1,jx)=uc(itu+1,jx)+t*(fluxb(jx,3,l,k)-.5d0*fluxb(jx-1,3,l,k))
    uc(itu+1,jx-1)=uc(itu+1,jx-1)-t*.5d0*fluxb(jx-1,3,l,k)
  endif
end subroutine wgtsecond

end module urfwgt_mod
