! Pitch angle, momentum and poloidal meshes, and their weights.
module mesh_m
  use param_m
  implicit none

  integer :: iyjxp1, iyp1jx, iyjx2, iyp1, jxp1, lrors, mxp1, mbet, mmx, mmxp1

  !**********************************************************************
  !     Variables in common block diskx have as their last dimension lrza.
  !     Thus they are dimensioned with respect to the radial coordinate.
  !     If lrza=1  ==> single flux surface CQL run.
  !     Note that input variable lrz can be less than lrza. For some of
  !     the larger arrays we allocate space using lrz rather than
  !     dimensioning with lrza to save some space.

  !     VECTORS

  !**********************************************************************

  !YuP[2021-03] Rearranged, to collect lrorsa arrays together
  !(those are used in both CQL3D and CQLP,
  !but with different meaning of l_ index)
  !For future CQL4D development: need to "split" l_ index into two.
  !Made some of them into pointers (over lrors)

  integer, allocatable :: itl_(:), itu_(:), iy_(:), iyh_(:), iyjx_(:), inew_(:), &
    inewjx_(:)
  integer, allocatable :: ieq_(:)  !!!(lrors+1),

  integer :: indxlr(0:lrorsa), indxls(0:lrorsa), lmdpln(0:lrorsa), istate, jxm1, jlwr, &
    jmdl, miyjx, niyjx
  real(dp) :: xlbnd(lrza), xmax

  !..................................................................
  !     Allocatable arrays allocated in subroutine ainalloc
  !..................................................................

  integer, allocatable :: ix1(:), ix2(:), ix3(:), ix4(:)  !!!(0:mx)
  integer, allocatable :: ix5(:), ix6(:), ix7(:), ix8(:)  !!!(0:mx)

  real(dp), allocatable :: tom1(:), tom2(:), tom3(:)  !!!(0:mxp1)

  !BH_YP090809  WAS: choose(0:mx+2,0:mx+2),fctrl(0:mx+2)
  !BH_YP090809  First dimension of choose should be larger of 2*mx,mx+2
  real(dp), allocatable :: fctrl(:)  !!!(0:2*mx+2)
  real(dp), allocatable :: choose(:,:)  !!!(0:2*mx+2,0:mx+2)
  real(dp), allocatable :: cog(:,:)  !!!(0:mx,15)
  real(dp), allocatable :: taulos(:,:), dym5(:,:), dyp5(:,:), eyp5(:,:), eym5(:,:), &
    y(:,:), dy(:,:), dyi(:,:), yptb(:,:), coss(:,:), cynt2(:,:), batot(:,:), &
    vpint(:,:), psiiv(:,:), psiba(:,:), psisq(:,:), psicu(:,:), psiqu(:,:), &
    bavpd(:,:), bavdn(:,:), psiir(:,:), vderb(:,:), sinn(:,:), tann(:,:), ymid(:,:), &
    tau(:,:), vptb(:,:), zboun(:,:), dz(:,:), pol(:,:), z(:,:), zmid(:,:), &
    cosz(:,:,:), dtau(:,:,:), sinz(:,:,:)
  integer, allocatable :: lmax(:,:), idx(:,:), imax(:,:)
  real(dp), allocatable :: tanz(:,:)  !(iy,lz)
  real(dp), allocatable :: sincosba(:,:,:), dcofleg(:,:,:,:)
  real(dp), allocatable :: dpcosz(:,:,:)  !(iy,lz,0:mmx)
  real(dp), allocatable :: cint2(:), dx(:), dxi(:), x(:), xmidpt(:), xi(:), xsq(:), &
    x3i(:), x2i(:), xcu(:), xcenter(:), xcensq(:), xcent3(:), uoc(:)
  integer, allocatable :: ifp(:)
  real(dp), allocatable :: enerkev(:,:)  !YuP[2018-01-08] added 2nd index (k)
  real(dp), allocatable :: gamma(:), gamsqr(:), gamcub(:), gammi(:), gamm2i(:), &
    gamm1(:), tcsgm1(:)
  real(dp), allocatable :: gamefac(:,:)  !YuP[2019-07-26] k index added, so now gamefac(jx,ntotal)
  integer, allocatable :: ident(:), l_lower(:), lpt(:)
  real(dp), allocatable :: mun(:)  !real*8
  real(dp), allocatable :: dxm5(:), exm5(:), dxp5(:), exp5(:)

  !     Arrays used for first order orbit width calculations:
  real(dp), allocatable :: deltarho(:,:,:), deltarhop(:,:,:), deltarz(:,:,:), &
    r_delta(:), z_delta(:), t_delta(:), delta_bdb0(:,:), cynt2_(:,:), vpint_(:,:), &
    vptb_(:,:), cosovb(:,:), bovcos(:,:)
  integer :: jxis

  ! For the present surface of each thread; allocated by workalloc
  !$omp threadprivate(gamefac, taulos)
end module mesh_m
