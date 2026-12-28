!     it3dcrs.f90: coarse correction for the iterative solver it3dlu.f90
!     with soln_method="it3drv". !SF[2026-12-28]
!
!     One iteration of it3dlu brings a change of f only to the next two
!     surfaces. So the parts of the error which are smooth in radius
!     need many iterations, if the radial diffusion in a time step
!     reaches over several surfaces. These parts are also smooth in speed and
!     pitch angle, apart from the shape of f. So here the equations are first
!     solved approximately, for a change of f which is
!        shp(i) * sum over n of c(n,l)*h(n,i)       at surface l.
!     shp is |f| of the last step after a step of radial transport only
!     (tdtrsweep), so that it is also right where transport fills a tail.
!     h are products of hat functions (linear between nodes) in the index of
!     speed, and in the index of pitch angle for co-passing, trapped and
!     counter-passing particles. At v=0 there is one function.
!     The equations for c are sums of those for f with the weights h and the
!     velocity-space volume: so they conserve particles, as those for f do.
!     They are block tridiagonal in l, with blocks of about 200x200.
!     All ranks solve them, by LU with pivoting inside of a block only: with
!     pivoting between surfaces, roundoff from one with large terms would be
!     too large for others.
!
module it3dcrs_mod
  use param_m, only: dp
  implicit none
  private
  public :: crsset, crssol

  integer, parameter :: nspd=16   !nodes in speed, at most
  integer, parameter :: npit=3    !intervals in each of the 3 parts of pitch angle
  integer, parameter :: mpit=3*(npit+1)
  integer, save :: nc             !functions for each surface: 1+njn*mpit, or less
!     Mesh point j is between the nodes jnod(j) and jnod(j)+1, and unknown ii
!     (indexsww in impavnc0) at surface l between inod(ii,l) and
!     inod(ii,l)+1, with weights wjnod, winod for the second one.
  integer, allocatable, save :: jnod(:), inod(:,:)
  real(dp), allocatable, save :: wjnod(:), winod(:,:)
  integer, allocatable, save :: ithe(:,:)  !pitch angle index of unknown ii
  integer, allocatable, save :: ntrp(:)    !unknowns for trapped particles
  integer, allocatable, save :: ncp(:)     !pitch functions
  real(dp), allocatable, save :: shp(:)    !shape, for the unknowns
!     Blocks for l-1, l, l+1; then factors
  real(dp), allocatable, save :: ec(:,:,:,:)
  integer, allocatable, save :: ipiv(:,:)
  real(dp), allocatable, save :: dcol(:,:), drow(:,:), rc(:,:)

contains

subroutine crsmesh
!     Nodes and weights, once
  use input_m
  use mesh_m
  use solver_m
  integer :: i, ib, ii, ip, j, l, m, nf, nip, njn
  integer :: jn(nspd), ihi(3), ilo(3)
  real(dp) :: c, t
!     Speed: the steps between nodes grow with speed
  c=0.1d0*jx
  njn=0
  do m=1,nspd
    t=(m-1)/dble(nspd-1)
    j=nint((1.d0+c)*((jx-1+c)/(1.d0+c))**t-c)
    if (njn > 0) then
      if (j <= jn(njn)) cycle
    endif
    njn=njn+1
    jn(njn)=j
  enddo
  allocate(jnod(jx),wjnod(jx),inod(iy,lrors),winod(iy,lrors), &
    ithe(iy,lrors),ntrp(lrors),ncp(lrors))
  jnod(1)=0
  wjnod(1)=0.d0
  m=1
  do j=2,jx
    if (j-1 > jn(m+1) .and. m+1 < njn) m=m+1
    jnod(j)=m
    wjnod(j)=(j-1-jn(m))/dble(jn(m+1)-jn(m))
  enddo
!     Pitch angle
  do l=1,lrors
    ntrp(l)=0
    nf=3
    ilo=(/1,itl_(l),itu_(l)+1/)
    ihi=(/itl_(l)-1,iyh_(l),iy_(l)/)
    if (itl_(l) == iyh_(l)) then  !no trapped particles
      nf=2
      ilo(2)=iyh_(l)+1
      ihi(1)=iyh_(l)
      ihi(2)=iy_(l)
    else
      ntrp(l)=iyh_(l)-itl_(l)+1
    endif
    ncp(l)=0
    do ip=1,nf
      if (ihi(ip) < ilo(ip)) cycle
      nip=min(npit,ihi(ip)-ilo(ip))
      do i=ilo(ip),ihi(ip)
        ii=ipofi(i,l)
        ithe(ii,l)=i
        inod(ii,l)=ncp(l)+1
        winod(ii,l)=0.d0
        do ib=1,nip
          j=nint(ilo(ip)+(ib-1)*(ihi(ip)-ilo(ip))/dble(nip))
          m=nint(ilo(ip)+ib*(ihi(ip)-ilo(ip))/dble(nip))
          if (i >= j .and. i <= m) then
            inod(ii,l)=ncp(l)+ib
            winod(ii,l)=(i-j)/dble(m-j)
          endif
        enddo
      enddo
      ncp(l)=ncp(l)+nip+1
    enddo
  enddo
  nc=1+njn*maxval(ncp)
  allocate(ec(nc,nc,-1:1,lrors),ipiv(nc,lrors),dcol(nc,lrors), &
    drow(nc,lrors),rc(nc,lrors))
end subroutine crsmesh

subroutine crsset(k,ksp,la,lb,lok)
!     Set up the coarse equations of species k (equations ksp of it3dlu), and
!     factor them. All ranks call it. frn has f after a step of radial
!     transport only. lok=.false.: do without the coarse equations.
  use input_m, only: jx
  use mesh_m
  use surf_m
  use mpi_m
  use dist_m
  use trans_m
  use timers_m
  use it3dlu_m
  integer, intent(in) :: k, ksp, la, lb
  logical, intent(out) :: lok
  integer :: i, ie0, ii, info, j, l, l1, l2, m, nf
  logical :: lbad
  real(dp) :: s
  if (.not.allocated(jnod)) call crsmesh
  call tmr_start(kt_gmcoar)
  l1=max(la-1,1)
  l2=min(lb+1,lrors)
  if (lb < la) l2=l1-1
  if (allocated(shp)) then
    if (lbound(shp,1) /= neh1 .or. ubound(shp,1) /= max(neh1,neh2)) deallocate(shp)
  endif
  if (.not.allocated(shp)) allocate(shp(neh1:max(neh1,neh2)))
  lbad=.false.
  !$omp parallel do private(l,ie0,i,ii,j) schedule(dynamic)
  do l=l1,l2
    do j=1,jx
      ie0=ieq_(l)-1+(j-1)*inew_(l)
      do ii=1,inew_(l)
        i=ithe(ii,l)
        shp(ie0+ii)=max(abs(frn(i,j,k,l)),1.d-280)
      enddo
    enddo
    call crsmax(l)
  enddo
  !$omp end parallel do
  !$omp parallel do private(l) schedule(dynamic) reduction(.or.:lbad)
  do l=la,lb
    call crsblk(l,k,ksp,lbad)
  enddo
  !$omp end parallel do
  call crsshare(ec,3*nc*nc)
!     Scale rows and columns by the diagonal
  do l=1,lrors
    do nf=1,nc
      s=abs(ec(nf,nf,0,l))
      if (.not.s > 0.d0) then !no such function at this surface
        ec(nf,nf,0,l)=1.d0
        s=1.d0
      endif
      drow(nf,l)=1.d0/sqrt(s)
    enddo
  enddo
  do l=1,lrors
    do m=max(-1,1-l),min(1,lrors-l)
      do nf=1,nc
        ec(:,nf,m,l)=ec(:,nf,m,l)*drow(:,l)*drow(nf,l+m)
      enddo
    enddo
  enddo
  do l=l1,l2
    dcol(:,l)=dcol(:,l)*drow(:,l)
  enddo
!     Block LU, from the first to the last surface
  s=0.d0
  if (lbad) s=1.d0
  do l=1,lrors
    if (l > 1) call dgemm('n','n',nc,nc,nc,-1.d0,ec(1,1,-1,l),nc, &
      ec(1,1,1,l-1),nc,1.d0,ec(1,1,0,l),nc)
    call dgetrf(nc,nc,ec(1,1,0,l),nc,ipiv(1,l),info)
    if (info /= 0) s=1.d0
    if (l < lrors) call dgetrs('n',nc,nc,ec(1,1,0,l),nc,ipiv(1,l), &
      ec(1,1,1,l),nc,info)
  enddo
  if (.not.sum(abs(ec(:,:,0,lrors))) < huge(s)) s=1.d0
  rc(1,1)=s
  call mpi_sum_r(rc,1)
  lok= rc(1,1) == 0.d0
  call tmr_stop(kt_gmcoar)
end subroutine crsset

subroutine crsmax(l)
!     dcol(n,l)= 1/(largest value of function n times shp)
  use input_m, only: jx
  use mesh_m
  use surf_m
  integer, intent(in) :: l
  integer :: i, ii, j, m, nf, np
  real(dp) :: h(mpit+1), w
  dcol(:,l)=0.d0
  np=ncp(l)
  i=ieq_(l)-1
  dcol(1,l)=maxval(shp(i+1:i+inew_(l)))
  do j=2,jx
    i=ieq_(l)-1+(j-1)*inew_(l)
    h=0.d0
    do ii=1,inew_(l)
      m=inod(ii,l)
      h(m)=max(h(m),(1.d0-winod(ii,l))*shp(i+ii))
      h(m+1)=max(h(m+1),winod(ii,l)*shp(i+ii))
    enddo
    do m=0,1
      w=abs(1-m-wjnod(j))
      nf=1+(jnod(j)+m-1)*np
      dcol(nf+1:nf+np,l)=max(dcol(nf+1:nf+np,l),w*h(1:np))
    enddo
  enddo
  do nf=1,nc
    if (dcol(nf,l) > 0.d0) dcol(nf,l)=1.d0/dcol(nf,l)
  enddo
end subroutine crsmax

real(dp) function crswgt(ii,j,i,k,l)
!     Weight of equation ii,j of surface l, its number i, in the sums
  use mesh_m
  use surf_m
  use fpcoef_m, only: scal
  integer, intent(in) :: ii, j, i, k, l
  if (j == 1) then
!       The last one is that for all particles at v=0, see impavnc0. The
!       others only say that f is the same.
    crswgt=0.d0
    if (ii == inew_(l)) crswgt=cint2(1)/scal(i+(k-1)*iyjx_(l),l)
  else
    crswgt=cynt2(ithe(ii,l),l)*cint2(j)/scal(i+(k-1)*iyjx_(l),l)
    if (ii <= ntrp(l)) crswgt=2.d0*crswgt
  endif
end function crswgt

subroutine crsblk(l,k,ksp,lbad)
!     Coarse equations of surface l
  use input_m, only: jx
  use mesh_m
  use surf_m
  use solver_m
  use it3dlu_m
  integer, intent(in) :: l, k, ksp
  logical, intent(inout) :: lbad
  integer :: i, ic, ie0, ii, iic, ip, iq, j, jc, kk, lc, m
  integer, parameter :: mj=2  !speed rows next to j in the equations, at most
  real(dp) :: a, u, v, w
  real(dp) :: p(mpit+1,mpit+1,-mj:mj), pr(mpit+1,mpit+1,-1:1)
  ie0=ieq_(l)-1
  ec(:,:,:,l)=0.d0
  do j=1,jx
    p=0.d0
    pr=0.d0
    do ii=1,inew_(l)
      i=(j-1)*inew_(l)+ii
      u=crswgt(ii,j,i,k,l)
      if (u == 0.d0) cycle
      ip=1
      w=0.d0
      if (j > 1) then
        ip=inod(ii,l)
        w=winod(ii,l)
      endif
      do kk=blk(l,ksp)%ia(i)+1,blk(l,ksp)%ia(i+1)
        ic=blk(l,ksp)%ja(kk)
        a=u*blk(l,ksp)%aa(kk)*shp(ie0+1+ic)
        jc=ic/inew_(l)+1
        iic=ic-(jc-1)*inew_(l)+1
        if (abs(jc-j) > mj) then
          if (a /= 0.d0) lbad=.true.
          cycle
        endif
        iq=1
        v=0.d0
        if (jc > 1) then
          iq=inod(iic,l)
          v=winod(iic,l)
        endif
        p(ip,iq,jc-j)=p(ip,iq,jc-j)+(1.d0-w)*(1.d0-v)*a
        p(ip+1,iq,jc-j)=p(ip+1,iq,jc-j)+w*(1.d0-v)*a
        p(ip,iq+1,jc-j)=p(ip,iq+1,jc-j)+(1.d0-w)*v*a
        p(ip+1,iq+1,jc-j)=p(ip+1,iq+1,jc-j)+w*v*a
      enddo
!         Radial terms: the same j at the two neighbor surfaces
      do kk=iar_csr(ie0+i),iar_csr(ie0+i+1)-1
        if (ar_csr(kk) == 0.d0) cycle
        lc=1
        if (jar_csr(kk) <= ie0) lc=-1
        a=u*ar_csr(kk)*shp(jar_csr(kk))
        iic=jar_csr(kk)-ieq_(l+lc)+1-(j-1)*inew_(l+lc)
        iq=1
        v=0.d0
        if (j > 1) then
          iq=inod(iic,l+lc)
          v=winod(iic,l+lc)
        endif
        pr(ip,iq,lc)=pr(ip,iq,lc)+(1.d0-w)*(1.d0-v)*a
        pr(ip+1,iq,lc)=pr(ip+1,iq,lc)+w*(1.d0-v)*a
        pr(ip,iq+1,lc)=pr(ip,iq+1,lc)+(1.d0-w)*v*a
        pr(ip+1,iq+1,lc)=pr(ip+1,iq+1,lc)+w*v*a
      enddo
    enddo
    do m=max(-mj,1-j),min(mj,jx-j)
      call crsadd(l,l,j,j+m,p(1,1,m),ec(1,1,0,l))
    enddo
    if (l > 1) call crsadd(l,l-1,j,j,pr(1,1,-1),ec(1,1,-1,l))
    if (l < lrors) call crsadd(l,l+1,j,j,pr(1,1,1),ec(1,1,1,l))
  enddo
end subroutine crsblk

subroutine crsadd(l,lc,j,jc,p,e)
!     Add p, for the pitch functions at speeds j (row) and jc (column) of
!     surfaces l and lc, to block e
  integer, intent(in) :: l, lc, j, jc
  real(dp), intent(in) :: p(mpit+1,mpit+1)
  real(dp), intent(inout) :: e(nc,nc)
  integer :: ip, iq, m, mc, nf, np, nq, nr
  real(dp) :: w, wc
  do mc=0,1
    wc=abs(1-mc-wjnod(jc))
    if (wc == 0.d0) cycle
    nf=crsfun(jc,mc,lc)
    nq=ncp(lc)
    if (jc == 1) nq=1
    do m=0,1
      w=abs(1-m-wjnod(j))*wc
      if (w == 0.d0) cycle
      nr=crsfun(j,m,l)
      np=ncp(l)
      if (j == 1) np=1
      do iq=1,nq
        do ip=1,np
          e(nr+ip,nf+iq)=e(nr+ip,nf+iq)+w*p(ip,iq)*dcol(nf+iq,lc)
        enddo
      enddo
    enddo
  enddo
end subroutine crsadd

integer function crsfun(j,m,l)
!     Functions before those of node jnod(j)+m at surface l
  integer, intent(in) :: j, m, l
  crsfun=0
  if (j > 1) crsfun=1+(jnod(j)+m-1)*ncp(l)
end function crsfun

subroutine crssol(r,q,k,la,lb)
!     q at the even surfaces = solution of the coarse equations with the
!     right-hand side r. For it3dpre, which then solves for the odd surfaces.
  use input_m, only: jx
  use mesh_m
  use surf_m
  use timers_m
  use it3dlu_m
  integer, intent(in) :: k, la, lb
  real(dp), intent(in) :: r(neh1:neh2)
  real(dp), intent(inout) :: q(neh1:neh2)
  integer :: i, ie0, ii, info, j, l, m, nf, np
  real(dp) :: a, h(mpit+1), w
  !$omp parallel do copyin(neh1,neh2) private(l,ie0,i,ii,j,m,nf,np,a,h,w) &
  !$omp&  schedule(dynamic)
  do l=la,lb
    call tmr_start(kt_gmcoar)
    ie0=ieq_(l)-1
    np=ncp(l)
    rc(:,l)=0.d0
    i=inew_(l)
    rc(1,l)=crswgt(i,1,i,k,l)*r(ie0+i)
    do j=2,jx
      h=0.d0
      do ii=1,inew_(l)
        i=(j-1)*inew_(l)+ii
        a=crswgt(ii,j,i,k,l)*r(ie0+i)
        m=inod(ii,l)
        h(m)=h(m)+(1.d0-winod(ii,l))*a
        h(m+1)=h(m+1)+winod(ii,l)*a
      enddo
      do m=0,1
        w=abs(1-m-wjnod(j))
        nf=crsfun(j,m,l)
        rc(nf+1:nf+np,l)=rc(nf+1:nf+np,l)+w*h(1:np)
      enddo
    enddo
    rc(:,l)=rc(:,l)*drow(:,l)
    call tmr_stop(kt_gmcoar)
  enddo
  !$omp end parallel do
  call crsshare(rc,nc)
  call tmr_start(kt_gmcoar)
  do l=1,lrors
    if (l > 1) call dgemv('n',nc,nc,-1.d0,ec(1,1,-1,l),nc,rc(1,l-1),1, &
      1.d0,rc(1,l),1)
    call dgetrs('n',nc,1,ec(1,1,0,l),nc,ipiv(1,l),rc(1,l),nc,info)
  enddo
  do l=lrors-1,1,-1
    call dgemv('n',nc,nc,-1.d0,ec(1,1,1,l),nc,rc(1,l+1),1, &
      1.d0,rc(1,l),1)
  enddo
  call tmr_stop(kt_gmcoar)
  if (lb < la) return
  !$omp parallel do copyin(neh1,neh2) private(l,ie0,ii,j,m,nf,np,h,w) &
  !$omp&  schedule(dynamic)
  do l=max(la-1,1),min(lb+1,lrors)
    if (mod(l,2) == 1) cycle
    call tmr_start(kt_gmcoar)
    np=ncp(l)
    rc(:,l)=rc(:,l)*dcol(:,l)
    ie0=ieq_(l)-1
    do ii=1,inew_(l)
      q(ie0+ii)=shp(ie0+ii)*rc(1,l)
    enddo
    h=0.d0
    do j=2,jx
      nf=crsfun(j,0,l)
      m=crsfun(j,1,l)
      w=wjnod(j)
      h(1:np)=(1.d0-w)*rc(nf+1:nf+np,l)+w*rc(m+1:m+np,l)
      ie0=ieq_(l)-1+(j-1)*inew_(l)
      do ii=1,inew_(l)
        m=inod(ii,l)
        q(ie0+ii)=shp(ie0+ii)*((1.d0-winod(ii,l))*h(m)+winod(ii,l)*h(m+1))
      enddo
    enddo
    call tmr_stop(kt_gmcoar)
  enddo
  !$omp end parallel do
end subroutine crssol

subroutine crsshare(a,m)
!     Each rank has m values a(:,l) for its surfaces l. All get all.
  use surf_m
  use mesh_m
  use mpi_m
  integer, intent(in) :: m
  real(dp), intent(inout) :: a(*)
  integer :: ir, nn(0:mpisize-1), n0(0:mpisize-1)
  if (mpisize == 1) return
  do ir=0,mpisize-1
    nn(ir)=m*count(iowner(1:lrors) == ir)
    n0(ir)=m*count(iowner(1:lrors) < ir)
  enddo
  call mpi_allgatherv_r(a,nn,n0)
end subroutine crsshare

end module it3dcrs_mod
