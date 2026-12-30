! Speed of the inner loop of the RF damping and diffusion (kern0 in urfkern.f90), with all
! data in the L1 cache, for the floor in docs/performance.md. After building the code:
!   F="-fdefault-real-8 -fdefault-double-8 -march=native -mtune=haswell -fopenmp -O3"
!   gfortran $F -Iobj/mpi -J/tmp -o urf_kernel python/dev/bench/urf_kernel.f90 obj/mpi/urfkern.o
!   ./urf_kernel [repeats]
! Each element is calculated 3 times to bring its data to the cache, then the repeats (30 if
! not given) are timed. With many of them the processor learns the lengths of the columns by
! heart; with 1 it has to guess them, as in the code.
! A vector is 4 rows of one column. The resonances are like those of LH waves, on a mesh of
! 250 x 400: 80 columns with 3 to 4 vectors each. Wide ones have much longer columns.
program urf_kernel
  use param_m, only: dp, i8
  use urfkern_mod
  use omp_lib
  implicit none
  integer, parameter :: iy=250, jx=400, jp=408, nc=136, nt=2000, nel=64
  real(dp), parameter :: pi=3.14159265358979d0, vc=0.97d0   ! vc: largest momentum/(m*c)
  integer :: i, j, jts(0:nts+1), k, m, n, nrep
  character(8) :: arg
  real(dp) :: cm(0:nc), rcm(0:nc), rdq(0:nc), sn(0:nc), cz(0:nc), x(jp), rsx(jp), sx(jx), hts, &
    tb(0:nt,2), r1(nel), r2(nel), d, an
  call get_command_argument(1,arg)
  nrep=30
  if (arg /= ' ') read(arg,*) nrep
  do i=0,nc
    cm(i)=-max(cos(pi*(i-.5d0)/(iy-1)),0.d0)
    if (i == 0) cm(i)=-1.d0
    if (i > iy/2) cm(i)=0.d0
    rcm(i)=1.d0/max(abs(cm(i)),1.d-30)
    rdq(i)=0.d0
    if (i > 0) d=cm(i)-cm(i-1)
    if (i > 0 .and. d > 1.d-30) rdq(i)=65535.d0/d
    sn(i)=sin(pi*max(i-1,0)/(iy-1))
    cz(i)=cos(pi*max(i-1,0)/(iy-1))
  enddo
  do j=1,jp
    x(j)=dble(min(j,jx)-1)/(jx-1)
    d=x(j)/sqrt(1.d0+(vc*x(j))**2)
    if (j <= jx) sx(j)=d
    rsx(j)=1.d0/max(d,1.d-30)
  enddo
  hts=nts/sx(jx)
  do m=0,nts
    jts(m)=first_above(m/hts*(1.d0-1.d-14),sx,jx)
  enddo
  jts(nts:nts+1)=jx+1
  do i=0,nt
    tb(i,1)=bessel_jn(0,i*.0185d0)
    tb(i,2)=bessel_jn(1,i*.0185d0)
  enddo
  print '(a)','                                       vectors   per     cycles  million  slowest'
  print '(a)',' resonance         threads  clock/GHz  per el.  column  per vec.  vec./s   thread'
  do k=1,2
    do i=1,nel
      an=1.5d0*3.d0**(dble(i-1)/(nel-1))
      d=merge(.035d0,.7d0,k == 1)*an
      r1(i)=1.d0/((an+.5d0*d)*vc)
      r2(i)=1.d0/((an-.5d0*d)*vc)
    enddo
    n=1
    do while (n <= omp_get_num_procs())
      call measure(merge('like LH waves   ','wide            ',k == 1),n)
      n=n+merge(4,merge(5,10,n < 10),n == 1)
      if (k == 2) exit
    enddo
  enddo
  call lookups

contains

subroutine measure(name,nth)
  character(*), intent(in) :: name
  integer, intent(in) :: nth
  real(dp) :: rate(nth), cyc(nth), ghz(nth), vel, vcol
  real(dp), allocatable :: w(:,:), acc(:,:), c1(:), c2(:), ks(:), ka(:), kb(:), kc(:)
  integer, allocatable :: ja(:), nv(:), ioff(:)
  integer(i8) :: nvec, nall
  integer :: i, imax, ith, k, ncol
  real(dp) :: p, t, t0, tk
  !$omp parallel num_threads(nth) private(w,acc,c1,c2,ks,ka,kb,kc,ja,nv,ioff,nvec,nall,i, &
  !$omp imax,ith,k,p,t,t0,tk,ncol)
  allocate(w(jp,iy),c1(jp),c2(jp),ks(nc),ka(nc),kb(nc),kc(nc),ja(nc),nv(nc),ioff(iy))
  allocate(acc(jp,iy),source=0.d0)
  w=1.d-3
  ioff=[(jp*(i-1),i=1,iy)]
  ith=omp_get_thread_num()+1
  nall=0
  tk=0.d0
  ncol=0
  !$omp barrier
  t0=omp_get_wtime()
  do while (omp_get_wtime()-t0 < .5d0)
    do i=1,nel
      do k=1,3+nrep
        if (k == 4) t=omp_get_wtime()
        nvec=0
        call kern0(nc,jp,jx,jts,hts,x,rsx,r1(i),r2(i),cm,rcm,rdq,sn,cz,400.d0,1.d-3,2.d-3, &
          1.5d-3,tb(0,1),tb(0,2),0,1,w,1.d-9,acc,ioff,p,nvec,imax,c1,c2,ks,ka,kb,kc,ja,nv)
      enddo
      tk=tk+omp_get_wtime()-t
      nall=nall+nrep*nvec
      ncol=ncol+nrep*imax
    enddo
  enddo
  rate(ith)=nall/tk*1.d-6
  ghz(ith)=clock()
  cyc(ith)=ghz(ith)*1.d3/rate(ith)
  if (ith == 1) then
    vcol=dble(nall)/ncol
    vel=nvecel()
  endif
  !$omp end parallel
  print '(1x,a,i7,f10.2,f11.1,f8.1,f9.1,f10.0,f9.0)',name,nth,sum(ghz)/nth,vel,vcol,sum(cyc)/nth, &
    sum(rate),minval(rate)
end subroutine measure

real(dp) function nvecel()
! Mean number of vectors of the elements
  integer :: i, ja(nc), nv(nc)
  nvecel=0.d0
  do i=1,nel
    call kcols(nc,jts,hts,r1(i),r2(i),rcm,ja,nv)
    nvecel=nvecel+dble(sum(nv,mask=ja <= jx))/nel
  enddo
end function nvecel

real(dp) function clock()
! Clock rate in GHz: a chain of multiplications (3 cycles) and xor (1)
  integer(i8) :: l
  integer :: i
  real(dp) :: t
  l=omp_get_thread_num()+3
  t=omp_get_wtime()
  do i=1,20000000
    l=ieor(l*l,int(i,i8))
  enddo
  clock=20000000*4/(omp_get_wtime()-t)*1.d-9
  if (l == 7) print *,l
end function clock

subroutine lookups
! The two table lookups alone, one thread
  integer(i8) :: ix(512)
  integer :: i, k
  real(dp) :: s(4), t
  ix=[(int(mod(i*3,500),i8),i=1,512)]
  s=0.d0
  t=omp_get_wtime()
  do k=1,1000000
    call two(ix,s)
  enddo
  t=omp_get_wtime()-t
  print '(a,f6.1)',' the two table lookups alone, cycles per vector:',t*clock()*1.d9/1.d6/128
  if (s(1) == 1.5d0) print *,s
end subroutine lookups

subroutine two(ix,s)
  integer(i8), intent(in) :: ix(4,128)
  real(dp), intent(inout) :: s(4)
  integer :: q, v
  do q=1,128
    !$omp simd
    do v=1,4
      s(v)=s(v)+(tb(ix(v,q),1)+tb(ix(v,q),2))
    enddo
  enddo
end subroutine two
end program urf_kernel
