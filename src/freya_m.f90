! NBI: variables for restart and for communication with the freya_* routines.
module freya_m
  use param_m
  implicit none

  ! (R,Z)-grid (cm);
  ! Setup by call equilib()

  !.......................................................................
  !     variables transferred from freya
  !.......................................................................
  character(8) :: frmodp, fr_gyrop, beamplsep, src_nbi_ep  !YuP[2022-06-30]

  integer :: mfm1p, nbeamsp
  real(dp) :: beamponp, beampoffp
  real(dp) :: hibrzp(kz,ke,kb)  !kz=nconteqa+2, from param_m.f90
end module freya_m
