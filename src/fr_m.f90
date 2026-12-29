! NBI routines (NFREYA): shared variables. What they are: see freya and frstup.
module fr_m
  use param_m
  implicit none

  ! Beams: energies ie, beam ib
  real(dp) :: bion(ke,kb), bneut(ke,kb), ebeam(ke,kb), fap(ke,kb), fwall(ke,kb), &
    pbeam(ke,kb), hibrz(kz,ke,kb)
  integer :: ibion(kb), nbeams1(kb)

  ! Birth points of the ions of one species, and particles/s for which each of them stands
  real(dp), allocatable :: xpts(:), ypts(:), zpts(:), rpts(:), wpts(:)  ! (1:npart)
  real(dp), allocatable :: vx(:), vy(:), vz(:)

  ! Ions of the plasma: the first nprim are the primary ones, then nimp impurities
  integer :: nion
  character(8) :: namep(kprim), namei(kimp)
  real(dp) :: atw(kion)

  ! Profiles in the mfm1 flux zones
  integer :: mfm1, mf    ! mf=mfm1+1
  real(dp) :: zzi(kz,kion), zne(kz), zni(kz,kion), zte(kz), zti(kz), psivol(kz), &
    zeffctv(kz), potsid(kf)

  ! Poloidal flux on the (R,Z) mesh
  real(dp) :: p(ki,kj), xxx(ki), yyy(kj)
end module fr_m
