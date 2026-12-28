! Species: indices, masses, collision frequencies, thermal speeds.
module species_m
  use param_m
  implicit none

  integer :: nonch, niong, nionm, ntotal

  !YuP[2021-04-09] Now pointer

  real(dp) :: vthe(lrza), tauii(lrza), tau_neo(lrza), drr_gs(lrza), rhol(lrza), &
    rhol_pol(lrza), taubi(lrza), tau_neo_b(lrza), drr_gs_b(lrza), rhol_b(lrza), &
    rhol_pol_b(lrza)

  real(dp), allocatable :: tauee(:), taueeh(:), starnue(:), zeff(:), zeff4(:)  ! lsmax or lrzmax

  real(dp) :: energy(ntotala,lrza), vth(ntotala,lrza), reden_t0(ngena,lrza), &
    temp_t0(ngena,lrza), reden_wk(lrza), temp_wk(lrza), enn(lrza,npaproca)
  integer :: kgnande, kelecg, kelecm, kelec, kionn, kiong(ngena), kiongg(ngena), &
    kionm(nmaxa), ibeampon, ibeamponp

  !YuP[2022-05-31] Added, for handling species
  !km_same(kg)= Maxwellian species that is same as general species kg
  !kg_same(km)= general species that is same as Maxwellian species km
  !kg_copy(km)= like kg_same, but only if km also has the density
  !   of kg, i.e. both represent same particles.  All are 0 if none.
  !SF[2026-12-27] Now with dimension ntotala; ntotal can increase in
  !   ainsetva. Added kg_copy.
  integer :: km_same(ntotala), kg_same(ntotala), kg_copy(ntotala)

  real(dp) :: ekev(ngena), engain(ngena,lrorsa), tnorm(ngena), fions(ntotala), &
    gama0(ntotala)

  real(dp) :: wkbc(3*nbctimea)
  integer :: iopbc(2)

  !..................................................................
  !     TWO-DIMENSIONAL ARRAYS.....
  !..................................................................

  real(dp) :: gamt(ntotala,ntotala), gama(ntotala,ntotala), satioz2(ntotala,ntotala), &
    satiom(ntotala,ntotala)

  ! For the present surface of each thread, see cfpgamma
  !$omp threadprivate(gama)
end module species_m
