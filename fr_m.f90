! NBI routines (NFREYA): shared variables.
module fr_m
  use param_m
  implicit none

  !................................................................

  !     In each block the integers follow the real*8 variables, so that
  !     the real*8 variables are aligned.

  real(dp) :: zero, one, two, half, pi
  integer :: nion

  !................................................................

  real(dp) :: bion(ke,kb), bneut(ke,kb), ebeam(ke,kb), fap(ke,kb), fwall(ke,kb), &
    hibrz(kz,ke,kb), hicmz(kz,ke,kb,3), ftrapfi(kz,ke,kb), angmpz(kz,ke,kb), &
    pbeam(ke,kb), zzi(kz,kion), zne(kz), zni(kz,kion), zte(kz), psivol(kz), &
    zeffctv(kz)
  integer :: ibion(kb), mfm1

  !................................................................

  real(dp) :: forb(ke,kb), fb11(ke,kb), fb10(ke,kb), fb01(ke,kb), fb00(ke,kb), &
    fber(ke,kb), hdepz(kz,ke,kb), pinsid(kf), potsid(kf), rinsid(kf), rotsid(kf), &
    wb11(ke,kb), wb10(ke,kb), wb01(ke,kb), wb00(ke,kb), zetaz(kz,ke,kb)

  real(dp), allocatable :: xpts(:), ypts(:), zpts(:), rpts(:)  ! (1:npart)
  real(dp), allocatable :: vx(:), vy(:), vz(:)  ! (1:npart)

  !................................................................

  real(dp) :: znipm(kprim), atwpm(kprim), atwim(kimp), zniim(kimp), zti(kz)
  integer :: iz(kimp), ncont

  !     nub3 is used for variables related to the ADAS and Boley stopping
  !     cross sections. nouthx and ncorin are in blocks io_ and io.

  !................................................................

  integer :: nout, ncorin

  !................................................................

  character(8) :: namep(kprim), namei(kimp)

  real(dp) :: atw(kion), z(k_,kion)

  !................................................................
  !     ONETWO DIVERGENCE

  real(dp) :: p(ki,kj), xxx(ki), yyy(kj)
  integer :: kblspec(kb), nbeams1(kb)
end module fr_m
