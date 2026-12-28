! Coefficients of the Fokker-Planck equation. Only allocated for surfaces l1own:l2own (ownalloc).
module fpcoef_m
  use param_m
  implicit none

  real(dp), allocatable :: pm(:,:)  !!!(0:mxp1,lrors)
  real(dp), allocatable :: cal(:,:,:,:), cbl(:,:,:,:), ccl(:,:,:,:), cdl(:,:,:,:), &
    cel(:,:,:,:), cfl(:,:,:,:), eal(:,:,:,:,:), ebl(:,:,:,:,:)

  !YuP[08-2017][2020-07-02] Added, for usage in tdchief, cfpcoefn
  !character*8 cfp_integrals ! "enabled" or "disabled"(by default)
  real(dp), allocatable :: temp_min(:), temp_max(:)  ! (nmaxw_sp)

  ! min/max of temp() for each Maxw.species,
  ! to set a uniform T-grid within [temp_min; temp_max] range;
  ! Different for each Maxwellian species!
  real(dp), allocatable :: cfpm(:,:,:,:)  !(3,nmaxw_sp,ntemp,jx)

  ! cfpm() == storage of three integrals,
  !           for each Maxw.species (1:nmaxw_sp),
  !           set as a table over 1:ntemp uniform T-grid,
  !           saved as a function of j index (func. of momentum).
  ! Set ntemp=100 ! 100 points is sufficient to represent
  ! all possible values of temp(kbm,lr) profile;
  ! so typically 3*6*100*200=360000 data points.
  integer :: nmaxw_sp, ntemp

  real(dp), allocatable :: scal(:,:), cet(:,:), cex(:,:), synca(:,:), syncd(:,:), &
    di(:,:,:,:), dj(:,:,:,:), tot(:,:,:), ss(:,:,:,:), ssy(:,:,:,:), ssyy(:,:,:,:)

  !.......................................................................
  !*****arrays related to relativ=fully option
  !.......................................................................
  real(dp), allocatable :: gamman(:,:), alphan(:,:)

  real(dp), allocatable :: asnha(:)

  ! For the present surface of each thread; allocated by workalloc
  !$omp threadprivate(cet, cex, synca, syncd)
end module fpcoef_m
