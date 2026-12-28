! RF: ray data and quasilinear coefficients (urf*, vlf*, vlh*, rdc_multi).
module urf_m
  use param_m
  implicit none

  real(dp), allocatable :: pwrrf(:,:,:), pwrrfs(:,:,:)

  !*****************************************************************
  !     BEGIN arrays for rf package..(rf...,vlh[B,...,vlf...) routines
  !*****************************************************************

  real(dp), allocatable :: cqlb(:,:,:,:), cqlc(:,:,:,:), cqle(:,:,:,:), cqlf(:,:,:,:)  ! (iy,jx,lrz,mrfn)

  real(dp), allocatable :: bqlm(:,:)  ! (iy,jx)

  !*********************************************************************
  !     BEGIN arrays for LOWER HYBRID FAST WAVE and ECH Module.
  !*********************************************************************

  integer :: jjx

  real(dp), allocatable :: jbm1(:,:), jb0(:,:), jbp1(:,:)

  character(8) :: irffile(nmodsa)

  real(dp) :: argmax
  integer :: nurf  !     1  lenj0,
  integer :: mrf, mrfn
  integer :: nrayn, nrayelts  !-YuP 101122: added
  integer :: irftype
  real(dp) :: powray, vnorm2, vnorm3, vnorm4
  real(dp) :: dveps  ! YuP[04-2016] for subr. urfb_add

  complex(dp), allocatable :: cosz1(:), sinz1(:), sinz2(:)
  real(dp) :: bsslstp(nmodsa), powrf(lrza,nmodsa), powrfc(lrza,nmodsa), &
    powrfl(lrza,nmodsa), powrft(lrza), powurf(0:nmodsa), powurfc(0:nmodsa), &
    powurfl(0:nmodsa), powurfi(0:lrza,0:nmodsa)
  integer :: ncontrib(lrza)

  real(dp) :: freqcy(nmodsa), omega(nmodsa), bsign1(nmodsa)
  integer :: nharm(nmodsa), nray(nmodsa), krfn(nmodsa), irfn(nmodsa), irfm(nmodsa)

  !..................................................................
  !     Allocatable arrays allocated in subroutine urfalloc
  !..................................................................

  complex(dp), allocatable :: cwexde(:,:,:), cweyde(:,:,:), cwezde(:,:,:)

  real(dp), allocatable :: urfb(:,:,:,:), urfc(:,:,:,:), cosmz(:,:,:), g_(:,:,:,:), &
    alfag(:), argmnt(:), sx(:), xmdx(:), thtf1(:), thtf2(:), alfi(:), alfa(:), &
    urftmp(:), urfpwr(:,:,:), urfpwrc(:,:,:), urfpwrl(:,:,:), psiloc(:,:,:), &
    scalurf(:,:,:), delpwr(:,:,:), fluxn(:,:,:), seikon(:,:,:), spsi(:,:,:), &
    sdpwr(:,:,:), sbtot(:,:,:), sene(:,:,:), salphac(:,:,:), salphal(:,:,:), &
    ws(:,:,:), wr(:,:,:), wz(:,:,:), wnpar(:,:,:), wdnpar(:,:,:), wnper(:,:,:), &
    wphi(:,:,:)
  integer, allocatable :: ilim1d(:), ilim2d(:), ilim1dd(:), ilim2dd(:), ilim1(:), &
    ilim2(:), ifct1(:), ifct2(:), jminray(:,:,:), jmaxray(:,:,:), lloc(:,:,:), &
    llray(:,:,:)


  !     Packed as 2-byte integers by pack16: jjx numbers for each ray element.
  integer(byte2), allocatable :: ilowp(:,:,:), iupp(:,:,:), ifct1_(:,:,:), ifct2_(:,:,:)

  integer, allocatable :: nrayelt(:,:), jslofas(:,:), nurefls(:,:), keiks(:,:), &
    jpes(:,:), jpis(:,:), istarts(:,:), iprmt5(:,:), jhlfs(:,:), lrayelt(:,:), &
    nrayelt0(:,:)
  real(dp), allocatable :: sxxrt(:,:), skpsi(:,:), skth(:,:), skphi(:,:), delpwr0(:,:)
  real(dp), allocatable :: truncd(:)  ! 1:jx

  !..................................................................
  !     Allocatable arrays allocated in subroutine rdc_multi,
  !     used after subroutine execution.
  !     Here, we introduce f90 pointers, as they are easier
  !     to allocate.

  real(dp), allocatable :: rdcb(:,:,:,:), rdcc(:,:,:,:), rdce(:,:,:,:), rdcf(:,:,:,:)

  ! For the present ray element: each thread has its own
  !$omp threadprivate(ilim1d, ilim2d, ilim1dd, ilim2dd, ilim1, ilim2, ifct1, ifct2)
end module urf_m
