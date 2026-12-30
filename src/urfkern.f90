module urfkern_mod
!SF[2026-12-30] Inner loops of the RF damping and diffusion: the resonance of one ray
! element, for one mode (type relem in urfel_m).
!
! A column is one pitch angle, and its rows are the speeds. Column i goes from cm(i-1) to
! cm(i) in minus the cosine of the local pitch angle. In row j the resonance covers c2(j) to
! c1(j), so the part of the point (i,j) which it covers is an overlap of two intervals,
! rounded to 1/65535 as in the older urfpack. For n_par<0 the caller counts the columns
! from the other end.
!
! Each column does 4 rows at a time. Rows without overlap have the weight 0. The number
! magic turns a sum into the nearest integer, which gfortran can vectorize.
  use param_m, only: dp, i8
  implicit none
  private
  public :: first_above, kcols, krows, kern0, kernh, nts
  integer, parameter :: nts = 2048
  real(dp), parameter :: magic = 1.5d0*2.d0**52
  integer(i8), parameter :: mbits = transfer(magic,0_i8)

contains

pure integer function first_above(p,a,n)
! Index of the first element of a(n) above p, or n+1. a must increase.
  integer, intent(in) :: n
  real(dp), intent(in) :: p, a(n)
  integer :: lo, m
  lo=1
  first_above=n+1
  do while (lo < first_above)
    m=(lo+first_above)/2
    if (a(m) > p) then
      first_above=m
    else
      lo=m+1
    endif
  enddo
end function first_above

pure subroutine kcols(nc,jts,hts,r1,r2,rcm,ja,nv)
! Kinds 1 and 2: first row and number of groups of 4 rows of each column. Columns after the
! last one have ja above jx.
  integer, intent(in) :: nc, jts(0:nts+1)
  real(dp), intent(in), value :: hts, r1, r2
  real(dp), intent(in) :: rcm(0:nc)
  integer, intent(out) :: ja(nc), nv(nc)
  integer :: i
  real(dp) :: t1, t2
  t1=r1*hts
  t2=r2*hts
  !$omp simd
  do i=1,nc
    ja(i)=jts(int(min(t1*rcm(i-1),dble(nts))))
    nv(i)=ishft(jts(int(min(t2*rcm(i),dble(nts)))+1)-ja(i)+3,-2)
  enddo
end subroutine kcols

pure subroutine krows(kind,nc,jp,jx,wcn,r1,r2,rsx,gami,cm,c1,c2,ri,ja,nv,i1,i2)
! Kinds 2 and 3: limits c2, c1 in each row, and ri=1/(1-wcn/gamma)**2, smoothed over three
! rows. Kind 3 also the columns i1 to i2, with their rows (kind 2: input, from kcols).
  integer, intent(in) :: kind, nc, jp, jx
  real(dp), intent(in), value :: wcn, r1, r2
  real(dp), intent(in) :: rsx(jp), gami(jp), cm(0:nc)
  real(dp), intent(out) :: c1(jp), c2(jp), ri(jp)
  integer, intent(inout) :: ja(nc), nv(nc), i1, i2
  integer :: i, j, m1, m2
  real(dp) :: q
  if (kind == 2) then
    !$omp simd
    do j=1,jp
      c1(j)=-r1*rsx(j)
      c2(j)=-r2*rsx(j)
    enddo
  else
    !$omp simd private(q)
    do j=1,jp
      q=-(1.d0-wcn*gami(j))*rsx(j)
      c1(j)=max(q*r1,q*r2)
      c2(j)=min(q*r1,q*r2)
    enddo
    ja=jx+1
    nv=0
    i1=nc+1
    i2=0
    m1=1
    m2=1
    do j=2,jx
      if (c1(j) <= c2(j) .or. c2(j) >= 1.d0 .or. c1(j) <= -1.d0) cycle
      do while (m2 < nc .and. cm(m2) <= c2(j))
        m2=m2+1
      enddo
      do while (m2 > 1)
        if (cm(m2-1) <= c2(j)) exit
        m2=m2-1
      enddo
      do while (m1 < nc .and. cm(m1) <= c1(j))
        m1=m1+1
      enddo
      do while (m1 > 1)
        if (cm(m1-1) <= c1(j)) exit
        m1=m1-1
      enddo
      do i=m2,m1
        ja(i)=min(ja(i),j)
        nv(i)=j
      enddo
      i1=min(i1,m2)
      i2=max(i2,m1)
    enddo
    do i=i1,i2
      if (ja(i) <= jx) nv(i)=(nv(i)-ja(i)+4)/4
    enddo
  endif
  ri(1)=0.d0
  !$omp simd
  do j=2,jp-1
    ri(j)=3.d0/((1.d0-wcn*gami(j-1))**2+(1.d0-wcn*gami(j))**2+(1.d0-wcn*gami(j+1))**2)
  enddo
  ri(jp)=ri(jp-1)
  ri(jx)=2.d0/((1.d0-wcn*gami(jx-1))**2+(1.d0-wcn*gami(jx))**2)
end subroutine krows

subroutine kern0(nc,jp,jx,jts,hts,x,rsx,r1,r2,cm,rcm,rdq,sn,cz,sk,a,b,c,tb0,tb1, &
  i0,isg,w,cd,acc,ioff,p,nvec,imax,c1,c2,ks,ka,kb,kc,ja,nv)
! Harmonic 0: damping p of the element for power 1, and cd*(kernel) added to acc.
! c1 ... nv are work arrays.
  integer, intent(in) :: nc, jp, jx, jts(0:nts+1), i0, isg, ioff(*)
  real(dp), intent(in), value :: hts, r1, r2, sk, a, b, c, cd
  real(dp), intent(in) :: x(jp), rsx(jp), cm(0:nc), rcm(0:nc), rdq(0:nc), sn(0:nc), cz(0:nc), &
    tb0(0:*), tb1(0:*), w(jp,*)
  real(dp), intent(inout) :: acc(*)
  real(dp), intent(out) :: p
  integer(i8), intent(inout) :: nvec
  integer, intent(out) :: imax
  real(dp) :: c1(jp), c2(jp), ks(nc), ka(nc), kb(nc), kc(nc)
  integer :: ja(nc), nv(nc)
  integer :: i, ic, j, m, nq
  real(dp) :: pv(4)
  call kcols(nc,jts,hts,r1,r2,rcm,ja,nv)
  !$omp simd
  do i=1,nc
    ks(i)=sk*sn(i)
    ka(i)=a*cz(i)
    kb(i)=b*sn(i)
    kc(i)=c*sn(i)
  enddo
  !$omp simd
  do j=((ja(1)-1)/8)*8+1,((jx+7)/8)*8
    c1(j)=-r1*rsx(j)
    c2(j)=-r2*rsx(j)
  enddo
  pv=0.d0
  nq=0
  imax=0
  do i=1,nc
    j=ja(i)
    if (j > jx) exit
    ic=i0+isg*i
    m=ioff(ic)+j
    imax=i
    nq=nq+nv(i)
    if (i == 1) then
      call col0a(nv(1),x(j),c1(j),c2(j),cm(0),cm(1),rdq(1),ks(1),ka(1),kb(1),kc(1), &
        tb0,tb1,w(j,ic),cd,acc(m),pv)
    else
      call col0(nv(i),x(j),c1(j),c2(j),cm(i-1),cm(i),rdq(i),ks(i),ka(i),kb(i),kc(i), &
        tb0,tb1,w(j,ic),cd,acc(m),pv)
    endif
  enddo
  nvec=nvec+nq
  p=(pv(1)+pv(3))+(pv(2)+pv(4))
end subroutine kern0

pure subroutine col0(n,x,c1,c2,cml,cmu,rdq,ks,ka,kb,kc,tb0,tb1,w,cd,acc,pv)
! One column of kern0. The weight y comes first: gfortran then has the index ready for the
! two table lookups, which take most of the time.
  integer, intent(in), value :: n
  real(dp), intent(in), value :: cml, cmu, rdq, ks, ka, kb, kc, cd
  real(dp), intent(in) :: x(4,n), c1(4,n), c2(4,n), w(4,n), tb0(0:*), tb1(0:*)
  real(dp), intent(inout) :: acc(4,n), pv(4)
  real(dp) :: t0, t1, y, u
  integer(i8) :: ix
  integer :: q, v
  do q=1,n
    !$omp simd private(t0,t1,y,u,ix)
    do v=1,4
      y=(max(min(c1(v,q),cmu)-max(c2(v,q),cml),0.d0)*rdq+magic)-magic
      ix=transfer((ks*x(v,q)+0.5d0)+magic,0_i8)-mbits
      t1=tb1(ix)
      t0=tb0(ix)
      u=((ka*t0+kb*t1)**2+(kc*t1)**2)*y
      pv(v)=pv(v)+u*w(v,q)
      acc(v,q)=acc(v,q)+cd*u
    enddo
  enddo
end subroutine col0

pure subroutine col0a(n,x,c1,c2,cml,cmu,rdq,ks,ka,kb,kc,tb0,tb1,w,cd,acc,pv)
! The first column: the weight is 1 if the resonance goes beyond it and into the next one
  integer, intent(in), value :: n
  real(dp), intent(in), value :: cml, cmu, rdq, ks, ka, kb, kc, cd
  real(dp), intent(in) :: x(4,n), c1(4,n), c2(4,n), w(4,n), tb0(0:*), tb1(0:*)
  real(dp), intent(inout) :: acc(4,n), pv(4)
  real(dp) :: t0, t1, y, u
  integer(i8) :: ix
  integer :: q, v
  do q=1,n
    !$omp simd private(t0,t1,y,u,ix)
    do v=1,4
      y=(max(min(c1(v,q),cmu)-max(c2(v,q),cml),0.d0)*rdq+magic)-magic
      if (c1(v,q) > cmu .and. c2(v,q) < cmu) y=65535.d0
      ix=transfer((ks*x(v,q)+0.5d0)+magic,0_i8)-mbits
      t1=tb1(ix)
      t0=tb0(ix)
      u=((ka*t0+kb*t1)**2+(kc*t1)**2)*y
      pv(v)=pv(v)+u*w(v,q)
      acc(v,q)=acc(v,q)+cd*u
    enddo
  enddo
end subroutine col0a

subroutine kernh(nc,jp,jx,x,cm,rdq,sn,cz,sk,a,br,bi,cr,ci,tau,tb0,tb1,tb2,i0,isg,w1,w2,cd, &
  acc1,acc2,ioff,p,nvec,i1,i2,c1,c2,ri,ja,nv)
! Other harmonics: like kern0, with cd*tau*(kernel) added to acc2. The rows are from krows.
  integer, intent(in) :: nc, jp, jx, i0, isg, ioff(*), i1, i2, ja(nc), nv(nc)
  real(dp), intent(in), value :: sk, a, br, bi, cr, ci, tau, cd
  real(dp), intent(in) :: x(jp), cm(0:nc), rdq(0:nc), sn(0:nc), cz(0:nc), tb0(0:*), tb1(0:*), &
    tb2(0:*), w1(jp,*), w2(jp,*), c1(jp), c2(jp), ri(jp)
  real(dp), intent(inout) :: acc1(*), acc2(*)
  real(dp), intent(out) :: p
  integer(i8), intent(inout) :: nvec
  integer :: i, ic, j, m, nq
  real(dp) :: pv(4)
  pv=0.d0
  nq=0
  do i=i1,i2
    j=ja(i)
    if (j > jx) cycle
    ic=i0+isg*i
    m=ioff(ic)+j
    nq=nq+nv(i)
    call colh(nv(i),x(j),c1(j),c2(j),ri(j),cm(i-1),cm(i),rdq(i),merge(cm(1),-huge(1.d0),i == 1), &
      sk*sn(i),a*cz(i),br*sn(i),bi*sn(i),cr*sn(i),ci*sn(i),tau,tb0,tb1,tb2,w1(j,ic),w2(j,ic), &
      cd,cd*tau,acc1(m),acc2(m),pv)
  enddo
  nvec=nvec+nq
  p=(pv(1)+pv(3))+(pv(2)+pv(4))
end subroutine kernh

pure subroutine colh(n,x,c1,c2,ri,cml,cmu,rdq,cfull,ks,ka,kb,kc,kd,ke,tau,tb0,tb1,tb2,w1,w2, &
  cd,ce,acc1,acc2,pv)
! One column of kernh. cfull is cm(1) for the first column (see col0a), else -huge.
  integer, intent(in), value :: n
  real(dp), intent(in), value :: cml, cmu, rdq, cfull, ks, ka, kb, kc, kd, ke, tau, cd, ce
  real(dp), intent(in) :: x(4,n), c1(4,n), c2(4,n), ri(4,n), w1(4,n), w2(4,n), tb0(0:*), &
    tb1(0:*), tb2(0:*)
  real(dp), intent(inout) :: acc1(4,n), acc2(4,n), pv(4)
  real(dp) :: t0, t1, t2, y, u
  integer(i8) :: ix
  integer :: q, v
  do q=1,n
    !$omp simd private(t0,t1,t2,y,u,ix)
    do v=1,4
      y=(max(min(c1(v,q),cmu)-max(c2(v,q),cml),0.d0)*rdq+magic)-magic
      if (c1(v,q) > cfull .and. c2(v,q) < cfull) y=65535.d0
      ix=transfer((ks*x(v,q)+0.5d0)+magic,0_i8)-mbits
      t0=tb0(ix)
      t1=tb1(ix)
      t2=tb2(ix)
      u=((ka*t0+kb*t1+kd*t2)**2+(kc*t1+ke*t2)**2)*y*ri(v,q)
      pv(v)=pv(v)+u*(w1(v,q)+tau*w2(v,q))
      acc1(v,q)=acc1(v,q)+cd*u
      acc2(v,q)=acc2(v,q)+ce*u
    enddo
  enddo
end subroutine colh

end module urfkern_mod
