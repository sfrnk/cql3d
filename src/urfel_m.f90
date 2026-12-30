! Ray elements, weights and batches of rays for the damping and the RF coefficients (urfpass).
module urfel_m
  use param_m
  implicit none

  ! What the kernels (urfkern) need of a ray element, for one mode. Set once, by urfelem.
  type relem
    real(dp) :: r1, r2      ! v_par/vnorm of the resonance at the two ends of the n_par range;
                            ! kind 3: without the factor 1-wcn/gamma
    real(dp) :: sk          ! argument of the Bessel functions for x=sinz=1, in table steps
    real(dp) :: a           ! E_z, made real by the phase of the element
    real(dp) :: br, bi      ! factor of J_(n+1). These five have the square root of all factors
    real(dp) :: cr, ci      ! factor of J_(n-1).   of the element, except its power
    real(dp) :: wcn, tau    ! n*(cyclotron frequency)/omega, also divided by bbpsi
    real(dp) :: pc, pl      ! collisional and linear damping
    integer :: kind=0       ! 0 no resonance, 1 n=0, 2 ions with n/=0, 3 electrons with n/=0
    integer :: l, lr, ll    ! surface (of lrz, of lrzmax) and poloidal position
    integer :: isg, i0      ! column i of the kernel is pitch angle i0+isg*i
    integer :: iunused(2)
  end type relem
  type rayel
    integer :: n=0          ! elements that are set
    type(relem), allocatable :: e(:,:)   ! (mode, element)
  end type rayel

  ! Rays with their elements is1 to is2, divided into batches which do not depend on the
  ! number of threads. A batch adds its power to its own columns a1, a2: for each mode,
  ! surface and pitch angle only the rows which it reaches.
  type rowpool
    real(dp), allocatable :: a1(:), a2(:)
  end type rowpool
  type urfplan
    integer :: nset=0       ! 0 not set, 1 rays have become longer, 2 ready
    integer :: nq, nb       ! rays, batches
    integer :: nel          ! elements when the batches were chosen
    integer, allocatable :: iry(:), is1(:), is2(:), iq1(:)   ! rays; first of each batch
    integer, allocatable :: jlo(:,:,:,:), jhi(:,:,:,:), ioff(:,:,:,:)  ! (iy,lrz,mode,batch)
    integer, allocatable :: mlo(:,:,:), mhi(:,:,:)           ! rows of all batches together
    type(rowpool), allocatable :: pl(:)
  end type urfplan

  type(rayel), allocatable :: rel(:,:)       ! (ray, wave type)
  type(urfplan), allocatable, target :: plans(:)     ! (wave type)
  integer, allocatable :: nrayset(:,:)       ! elements before this may have delpwr > em100
  logical, allocatable :: lrayscal(:,:)      ! ray with urfpwrc, urfpwrl reduced by scaleurf

  ! Tables of the mesh, set once by urfgeom. jpu is the length of arrays with j first: at
  ! least 4 more than jx, since the kernels do 4 rows at a time.
  integer :: jpu, ngeo, ncol0                ! ncol0: columns for kinds 1 and 2
  integer, allocatable :: jtsx(:)            ! first row with a speed above m/htsx
  real(dp) :: htsx
  real(dp), allocatable :: xu(:), rsxu(:), gamiu(:), &  ! x, gamma/x, 1/gamma
    geou(:,:,:,:)                            ! (0:ngeo,5,lz,lrz): see igcm ... igcz
  integer, parameter :: igcm = 1, igrcm = 2, igrdq = 3, igsn = 4, igcz = 5
  real(dp), allocatable :: tbes(:,:,:)       ! (0:nbssltbl,3,mode): J_n, J_(n+1), J_(n-1)

  ! Weights: damping of an element = sum over its points of kernel*(wgt1+tau*wgt2)
  real(dp), allocatable :: wgt1(:,:,:,:), wgt2(:,:,:,:)  ! (jpu,iy,lrz,ngen)
  real(dp), allocatable :: fluxb(:,:,:,:)    ! (0:jx,3,lrz,ngen) at the trapped-passing boundary
end module urfel_m
