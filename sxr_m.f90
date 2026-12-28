! Soft X-ray diagnostic.
module sxr_m
  use param_m
  implicit none

  real(dp), allocatable :: sigsxr(:,:,:,:)

  real(dp) :: sxry(lrza,4), sang(lrza,4), spol(lrza,4), eflux(nena,nva), efluxt(nva), &
    alphad(3), xs_(3), enk(nena), en_(nena)
  integer :: ibin(lrza,4), jval_(nena), inegsxr(nva), lensxr(nva)
end module sxr_m
