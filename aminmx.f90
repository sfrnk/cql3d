subroutine aminmx(array,ifirst,ilast,istride,amin,amax, &
  indmin,indmax)
  use param_m, only: dp
  implicit none
  integer :: ifirst, ilast, istride, indmin, indmax
  real(dp) :: amin, amax
  integer :: i

!     compute max and min with indices

  real(dp) :: array(ilast)
!
  amin = array(ifirst)
  amax = array(ifirst)
  indmin = ifirst
  indmax = ifirst
  do i=ifirst+istride,ilast,istride
    if (array(i) < amin) then
      amin = array(i)
      indmin = i
    end if
    if (array(i) > amax) then
      amax = array(i)
      indmax = i
    end if
  end do
!
  return
end
