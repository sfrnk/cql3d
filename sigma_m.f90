! Fusion reactions.
module sigma_m
  use param_m
  implicit none

  !YuP[2021-03] Rearranged, to collect lrorsa arrays together
  !(those are used in both CQL3D and CQLP,
  !but with different meaning of l_ index)
  !and converted to pointers.
  !For future CQL4D development: need to "split" l_ index into two.
  real(dp), allocatable :: sigm(:,:), sigf(:,:), fuspwrv(:,:), fuspwrm(:,:)  !(4,lrors)

  !YuP[2021-03-18] Need to check usage of these 4 arrays: change lr_ to l_ ?

  integer :: mtab, msig, imaxwln(2,4), igenrl(2,4)
  real(dp) :: elmin, delegy, sigmt(4), sigft(4), fuspwrvt(4), fuspwrmt(4)

  real(dp), allocatable :: tamm1(:)  !(0:mmsv)

  integer, allocatable :: iind(:)  !(1:jx)

  !..............................................................
  !     Set up pointers for sigma-v
  !..............................................................

  real(dp), allocatable :: csv(:,:,:), svtab(:)
end module sigma_m
