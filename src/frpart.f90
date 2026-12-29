! NBI particles: random numbers, and how the particles are divided over ranks and threads.
!
! Each particle has its own sequence of random numbers, which depends only on the seed and
! the number of the particle. And each has its own place in the arrays. So it does not
! matter which rank and thread follows it, and nothing has to be counted or packed
! before all results are together.
!
!   call part_range(np,m1,m2)          particles m1 to m2 are for this rank
!   do m=m1,m2                         (in batches of nbatch for each thread)
!     call rstart(s,seed,use,i1,i2,i3); u=runif(s)
!     a(1,m)=m; a(2:,m)=...            the first number is the mark of the particle
!   call part_collect('name',nv,np,a)  all ranks get all of a(nv,np)
!
! part_collect stops the run if a particle is missing or in a wrong place.
module frpart_mod
  use error_m, only: run_error, txt
  use mpi_m
  use param_m, only: dp
  use, intrinsic :: iso_fortran_env, only: int64
  implicit none
  private
  public :: part_range, part_collect, rstart, runif, rnorm2, threefry

  integer, parameter, public :: nbatch = 256

  type, public :: rstream
    private
    integer(int64) :: key(0:3), ctr(0:3), buf(0:3)
    integer :: left
  end type rstream

  integer(int64), parameter :: m32 = 4294967295_int64    ! 32 bits

contains

subroutine part_range(np,m1,m2)
! Whole batches in one block for each rank. m2 < m1 if there is nothing to do.
  integer, intent(in) :: np
  integer, intent(out) :: m1, m2
  call range_of(mpirank,np,m1,m2)
end subroutine part_range

pure subroutine range_of(irank,np,m1,m2)
  integer, intent(in) :: irank, np
  integer, intent(out) :: m1, m2
  integer(int64) :: nb
  nb=(np+nbatch-1)/nbatch
  m1=int(nb*irank/mpisize)*nbatch+1
  m2=min(np,int(nb*(irank+1)/mpisize)*nbatch)
end subroutine range_of

subroutine part_collect(what,nv,np,a)
! a(1,m) must be m, as set by the rank and thread which followed particle m.
  character(*), intent(in) :: what
  integer, intent(in) :: nv, np
  real(dp), intent(inout) :: a(nv,np)
  integer :: i, m, m1, m2, nr(0:mpisize-1), mr(0:mpisize-1)
  if (np == 0) return
  if (mpisize > 1) then
    if (int(nv,int64)*np > huge(1)) call run_error(what,'too many beam particles: '//txt(np))
    do i=0,mpisize-1
      call range_of(i,np,m1,m2)
      mr(i)=nv*(m1-1)
      nr(i)=nv*max(0,m2-m1+1)
    enddo
    call mpi_allgatherv_r(a,nr,mr)
  endif
  m2=0
  do m=1,np
    if (nint(a(1,m)) /= m) m2=m2+1
  enddo
  if (m2 > 0) call run_error(what,'error in the program: '//txt(m2)//' of '//txt(np)// &
    ' beam particles are missing or in a wrong place')
end subroutine part_collect

subroutine rstart(s,seed,iuse,i1,i2,i3)
! Start the sequence of particle (i1,i2,i3). iuse: another number for each use, so that
! the same particle gets other numbers there.
  type(rstream), intent(out) :: s
  real(dp), intent(in) :: seed
  integer, intent(in) :: iuse, i1, i2, i3
  integer(int64) :: k
  k=int(seed,int64)
  s%key=[iand(k,m32),iand(ishft(k,-32),m32),int(iuse,int64),0_int64]
  s%ctr=[0_int64,int(i1,int64),int(i2,int64),int(i3,int64)]
  s%left=0
end subroutine rstart

real(dp) function runif(s)
! Uniform, never 0 or 1
  type(rstream), intent(inout) :: s
  if (s%left == 0) then
    call threefry(s%ctr,s%key,s%buf)
    s%ctr(0)=s%ctr(0)+1
    s%left=4
  endif
  runif=(real(s%buf(4-s%left),dp)+0.5_dp)/4294967296._dp
  s%left=s%left-1
end function runif

subroutine rnorm2(s,a,b)
! Two numbers with normal distribution (Box and Muller)
  type(rstream), intent(inout) :: s
  real(dp), intent(out) :: a, b
  real(dp) :: r, t
  r=sqrt(-2.*log(runif(s)))
  t=6.28318530717958648_dp*runif(s)
  a=r*cos(t)
  b=r*sin(t)
end subroutine rnorm2

pure subroutine threefry(ctr,key,x)
! Threefry-4x32 with 20 rounds: J.K. Salmon et al., "Parallel random numbers: as easy as
! 1, 2, 3", SC11 (2011). Words of 32 bits in integers of 64, so that nothing overflows.
  integer(int64), intent(in) :: ctr(0:3), key(0:3)
  integer(int64), intent(out) :: x(0:3)
  integer, parameter :: rot(0:1,0:7) = reshape([10,26, 11,21, 13,27, 23,5, 6,20, 17,11, &
    25,10, 18,20],[2,8])
  integer(int64) :: ks(0:4)
  integer :: i, ir, is, j1, j3
  ks(0:3)=key
  ks(4)=ieor(ieor(ieor(ieor(466688986_int64,key(0)),key(1)),key(2)),key(3))
  x=iand(ctr+key,m32)
  do ir=0,19
    j1=merge(1,3,mod(ir,2) == 0)
    j3=4-j1
    x(0)=iand(x(0)+x(j1),m32)
    x(j1)=ieor(ishftc(x(j1),rot(0,mod(ir,8)),32),x(0))
    x(2)=iand(x(2)+x(j3),m32)
    x(j3)=ieor(ishftc(x(j3),rot(1,mod(ir,8)),32),x(2))
    if (mod(ir,4) == 3) then
      is=(ir+1)/4
      do i=0,3
        x(i)=iand(x(i)+ks(mod(is+i,5)),m32)
      enddo
      x(3)=iand(x(3)+is,m32)
    endif
  enddo
end subroutine threefry

end module frpart_mod
