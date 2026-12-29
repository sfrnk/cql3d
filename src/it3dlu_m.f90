! Equations, LU numbers and work space of the iterative solver it3dlu.f90.
module it3dlu_m
  use param_m, only: dp, ngena
  implicit none
  type lublk
    integer n
    integer, allocatable :: ia(:),ja(:)
    real*8, allocatable :: aa(:)
  end type
  type kryvec
    real*8, allocatable :: v(:)
  end type
  integer, parameter :: mkry=50    !vectors before a restart
  integer, parameter :: nblock=1024  !part of a vector for one thread
  type krywrk                      !work space, kept between steps
    real(dp), allocatable :: x(:),r(:),w(:)
    real(dp), allocatable :: vwgt(:)
    type(kryvec) :: vk(mkry+1)
  end type
  type(krywrk), allocatable, save, target :: kwrk(:)  !for each thread
!     Last index: general species, or 1 with "itsol"
  type(lublk), allocatable, save :: blk(:,:)
  real(dp), allocatable, save :: brhs(:,:)
  logical, allocatable, save :: lufresh(:,:)
!     For it3dv, it3drv, for each general species
  logical, save :: lunew(ngena)=.true.  !new LU in the next step
  integer, save :: niter1(ngena)=0      !iterations with a new LU
  integer, save :: nextra(ngena)=0      !more than these, all steps since then
  real(dp), save :: dtlu(ngena)=0.d0    !time step for which the LU was made
  integer, save :: nfail(ngena)=0       !old LU given up, times in sequence
  integer, save :: nwait(ngena)=0       !steps before the next try with an old LU
  integer, save :: neq1,neq2     !equations of this rank
  integer, save :: neh1,neh2     !same, with neighbor surfaces
  logical, save :: lradial       !with radial coupling
  logical, save :: lcomm         !sums over MPI ranks
  !     With "itsol", each thread solves for another surface
  !$omp threadprivate(neq1,neq2,neh1,neh2,lradial,lcomm)
end module it3dlu_m
