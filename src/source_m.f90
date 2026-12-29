! Particle sources and losses.
module source_m
  use param_m
  implicit none

  real(dp), allocatable :: sgaint1(:), spasou(:,:,:,:), velsou(:,:,:,:), &
    source(:,:,:,:), gone(:,:,:,:), egylosa(:,:), soupp(:,:)
  real(dp) :: stopm, sgain(8,ngena,lrorsa)

  real(dp), allocatable :: sgaint(:,:,:)  !!!(8,ngen,lrors)
  real(dp), allocatable :: xlndnz(:,:)  !!!(ngen+1,negyrg)
  real(dp), allocatable :: sounor(:,:,:,:)  !!!(ngen,nso,lz,lrzmax)

  !*****************************************************************
  !     BEGIN arrays for analytic ion source (sou..) routines
  !*****************************************************************

  real(dp) :: bdre(lrza), bdrep(lrza), sorpwt(lrza), sorpwti(0:lrza), &
    sorpw_nbii(1:ngena,0:lrza), sorpw_rfi(1:ngena,0:lrza)
  real(dp) :: xlncurt(lrorsa)  !YuP[2022-02-11] now lrorsa (was lrza)

  real(dp) :: sorpw_rf(1:ngena,lrza), sorpw_nbi(1:ngena,lrza)

  real(dp) :: cosm1(ngena,nsoa,lrza), cosm2(ngena,nsoa,lrza), sxllm1(ngena,nsoa,lrza), &
    sxllm2(ngena,nsoa,lrza), sxppm1(ngena,nsoa,lrza), sxppm2(ngena,nsoa,lrza), &
    xem1(ngena,nsoa,lrza), xem2(ngena,nsoa,lrza), zm1(ngena,nsoa,lrza), &
    zm2(ngena,nsoa,lrza)

  ! Source variables of cqlinput (with z at the end) for the present surface, from tdstin
  real(dp) :: asor(ngena,nsoa,lrza)
  real(dp) :: sellm1(ngena,nsoa), sellm2(ngena,nsoa), seppm1(ngena,nsoa), &
    seppm2(ngena,nsoa), sem1(ngena,nsoa), sem2(ngena,nsoa), sthm1(ngena,nsoa), &
    scm2(ngena,nsoa), szm1(ngena,nsoa), szm2(ngena,nsoa)

  integer :: isounor

  ! For the present surface of each thread; allocated by workalloc
  !$omp threadprivate(egylosa)
end module source_m
