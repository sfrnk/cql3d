!     Accuracy and speed of lu_grid.f90 (lu_method="grid") and PARDISO on
!     matrices written by a CQL3D run. f is compared point by point with a
!     reference: band LU, refined with residuals in quadruple precision.
!     The largest error over all points would hide a wrong tail of f.
!
!       F="-fdefault-real-8 -fdefault-double-8 -march=native -fopenmp -O3 -std=legacy"
!       M=/opt/intel/oneapi/mkl/latest/lib
!       gfortran $F lu_accuracy.f90 -o lu_accuracy -L$M -Wl,-rpath,$M \
!         -lmkl_gf_lp64 -lmkl_sequential -lmkl_core -lpthread -lm
!       OMP_STACKSIZE=64M ./lu_accuracy grid|pardiso NTHREADS SECONDS mat_l01_k1.bin ...
!     (in audit/bench). SECONDS=0: errors, for each matrix once. Otherwise each
!     thread solves its own matrices again and again for this time.
!
!     Files, access="stream", written in impavnc0 before the call of luspfac:
!       write(iu) inewjx,inew,jx,iyh,itl,itu,ialu(inewjx+1),0
!       write(iu) ialu(1:inewjx+1),jalu(1:nz),aalu(1:nz),rhs(1:inewjx)  ! nz=ialu(inewjx+1)
!     The reference is kept beside it, as ref_* instead of mat_*.
!
!     What lu_grid.f90 needs of CQL3D:
module param_m
  integer, parameter :: dp=kind(1.d0), i8=selected_int_kind(15)
end module param_m
module input_m
  integer :: jx
end module input_m
module mesh_m
  integer, allocatable :: itl_(:), iy_(:)
end module mesh_m
module timers_m
  integer, parameter :: kt_lusymb=1
contains
  subroutine tmr_start(k)
    integer :: k
  end subroutine tmr_start
  subroutine tmr_stop(k)
    integer :: k
  end subroutine tmr_stop
end module timers_m
include '../../lu_grid.f90'

program lu_accuracy
  use input_m, only: jx
  use lu_grid_mod
  use mesh_m
  use omp_lib
  use param_m, only: dp, i8
  implicit none
  type mat
    integer :: n, inew, jx, iyh, itl, itu, nz, nothing
    integer, allocatable :: ia(:), ja(:)
    real(dp), allocatable :: a(:), b(:), x(:)
    character(200) :: nm
  end type mat
  type(mat), allocatable, target :: mm(:)
  type(mat), pointer :: m
  character(200) :: arg, method
  integer :: i, info, ip(64), it, iu, me, nm, nsum, nt
  integer, allocatable :: iperm(:)
  integer(i8) :: pt(64)
  real(dp) :: flop, fsum, sec, t0, t1, tend, tsum
  real(dp), allocatable :: x(:)

  call get_command_argument(1,method)
  call get_command_argument(2,arg)
  read(arg,*) nt
  call get_command_argument(3,arg)
  read(arg,*) sec
  nm=command_argument_count()-3
  allocate(mm(nm),itl_(nm),iy_(nm))
  do i=1,nm
    m => mm(i)
    call get_command_argument(3+i,m%nm)
    open(newunit=iu,file=m%nm,access='stream',form='unformatted',status='old')
    read(iu) m%n,m%inew,m%jx,m%iyh,m%itl,m%itu,m%nz,m%nothing
    allocate(m%ia(m%n+1),m%ja(m%nz),m%a(m%nz),m%b(m%n),m%x(m%n))
    read(iu) m%ia,m%ja,m%a,m%b
    close(iu)
    itl_(i)=m%itl
    iy_(i)=2*m%iyh
  enddo
  jx=mm(1)%jx
  if (any(mm%jx /= jx)) stop 'matrices with different jx'
  !$omp parallel do num_threads(min(nt,8)) schedule(dynamic)
  do i=1,nm
    call reference(mm(i))
  enddo
  call lgrini(nt)

  tsum=0.d0
  fsum=0.d0
  nsum=0
  if (sec <= 0.d0) write(*,'(a)') 'Largest relative error of f, and number of '// &
    'points, for f/max above 1.e-10, 1.e-20, 1.e-40, below'
  tend=omp_get_wtime()+sec
  !$omp parallel num_threads(nt) private(i,flop,info,ip,iperm,it,m,me,pt,t0,t1,x) &
  !$omp&  reduction(+:tsum,fsum,nsum)
  me=omp_get_thread_num()
  it=0
  do
    i=mod(me*3+it,nm)+1
    if (sec <= 0.d0) i=it*nt+me+1
    if (i > nm) exit
    m => mm(i)
    if (allocated(x)) deallocate(x)
    allocate(x(m%n))
    t0=omp_get_wtime()
    if (method == 'grid') then
      call lgrfac(i,me+1,m%n,m%ia,m%ja,m%a,flop,info,m%b)
      if (info == 0) call lgrsol(me+1,m%n,x,t1,info)
    else                         ! as in lu_pardiso.f90, with the ordering
      if (allocated(iperm)) deallocate(iperm)
      allocate(iperm(m%n))
      pt=0
      ip=0
      ip(1)=1
      ip(5)=2
      ip(10)=13
      ip(19)=-1
      ip(35)=1
      call pardiso(pt,1,1,11,11,m%n,m%a,m%ia,m%ja,iperm,1,ip,0,x,x,info)
      call pardiso(pt,1,1,11,22,m%n,m%a,m%ia,m%ja,iperm,1,ip,0,x,x,info)
      flop=1.d6*ip(19)
      call pardiso(pt,1,1,11,33,m%n,m%a,m%ia,m%ja,iperm,1,ip,0,m%b,x,info)
    endif
    t1=omp_get_wtime()
    if (method /= 'grid') &
      call pardiso(pt,1,1,11,-1,m%n,m%a,m%ia,m%ja,iperm,1,ip,0,x,x,i)
    if (info /= 0) write(*,*) trim(m%nm),' failed, info=',info
    if (it > 0 .or. sec <= 0.d0) then       ! the first one allocates memory
      tsum=tsum+t1-t0
      fsum=fsum+flop
      nsum=nsum+1
    endif
    if (sec <= 0.d0) call errors(m,x)
    it=it+1
    if (sec > 0.d0 .and. t1 > tend .and. it > 1) exit
  enddo
  !$omp end parallel
  write(*,'(a,i4,a,f8.1,a,f7.3,a,f6.1,a)') trim(method),nt,' threads:',tsum/nsum*1.d3, &
    ' ms per matrix, ',fsum/nsum*1.d-9,' Gflop, ',fsum/tsum*1.d-9,' GF/s per thread'

contains

subroutine errors(m,x)
  type(mat) :: m
  real(dp) :: x(:)
  integer :: i, k, num(4)
  real(dp) :: big, err(4), w
  big=maxval(abs(m%x))
  err=0.d0
  num=0
  do i=1,m%n
    if (m%x(i) == 0.d0) cycle
    w=abs(m%x(i))/big
    k=1+count(w < (/1.d-10,1.d-20,1.d-40/))
    err(k)=max(err(k),abs(x(i)-m%x(i))/abs(m%x(i)))
    num(k)=num(k)+1
  enddo
  !$omp critical
  write(*,'(4(es9.1,i7),2x,a)') (err(k),num(k),k=1,4),trim(m%nm)
  !$omp end critical
end subroutine errors

subroutine reference(m)
  type(mat) :: m
  integer, parameter :: qp=selected_real_kind(30)
  integer :: i, info, it, iu, k, kl, ku, ld
  integer, allocatable :: ipv(:)
  real(dp), allocatable :: ab(:,:), r(:)
  real(qp) :: s
  real(qp), allocatable :: xq(:)
  character(200) :: nm
  k=index(m%nm,'mat_',back=.true.)
  nm=m%nm
  nm(k:k+2)='ref'
  open(newunit=iu,file=nm,access='stream',form='unformatted',status='old',iostat=info)
  if (info == 0) then
    read(iu) m%x
    close(iu)
    return
  endif
  kl=0
  ku=0
  do i=1,m%n
    do k=m%ia(i)+1,m%ia(i+1)
      kl=max(kl,i-m%ja(k)-1)
      ku=max(ku,m%ja(k)+1-i)
    enddo
  enddo
  ld=2*kl+ku+1
  allocate(ab(ld,m%n),r(m%n),xq(m%n),ipv(m%n))
  ab=0.d0
  do i=1,m%n
    do k=m%ia(i)+1,m%ia(i+1)
      ab(kl+ku+i-m%ja(k),m%ja(k)+1)=m%a(k)
    enddo
  enddo
  call dgbtrf(m%n,m%n,kl,ku,ab,ld,ipv,info)
  xq=0
  do it=1,6
    do i=1,m%n
      s=m%b(i)
      do k=m%ia(i)+1,m%ia(i+1)
        s=s-real(m%a(k),qp)*xq(m%ja(k)+1)
      enddo
      r(i)=s
    enddo
    call dgbtrs('n',m%n,kl,ku,1,ab,ld,ipv,r,m%n,info)
    xq=xq+r
  enddo
  m%x=xq
  open(newunit=iu,file=nm,access='stream',form='unformatted',status='new')
  write(iu) m%x
  close(iu)
end subroutine reference

end program lu_accuracy
