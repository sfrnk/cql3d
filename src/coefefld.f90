module coefefld_mod
  implicit none
  private
  public :: coefefld

contains

subroutine coefefld
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use cqlp_m
  use equil_m
  use fpcoef_m
  use param_m, only: dp
  integer :: i, iend, ii, j
  real(dp) :: coefld

!..................................................................
!     compute coefficients required to represent parallel
!     electric field (flux surface averaged) due to ohmic current.
!     cex and cet are for one surface, lcetx, and do not change during
!     the run: call this again only if lcetx.ne.l_.
!..................................................................

  lcetx=l_
  cex=zero
  cet=zero
!     Division by 300. below is conversion to cgs: 300 volts/statvolt.
  if (cqlpmod /= "enabled") then
    if (efflag == "toroidal") then
      coefld=-rmag*fpsi(lr_)*onovrp(2,lr_)*flxavgd(lr_) &
           *charge/300./vnorm
!BH000926 Adding option for specification electric field parallel to B.
    elseif (efflag == "parallel") then
      coefld=-r0drdz(lr_)*charge/300./vnorm
    endif
  endif
  if (cqlpmod == "enabled") then
    if (mod(nummods,10) <= 4 .or. transp /= "enabled" .or. &
      lmidvel == 0) then
      coefld=-rmag*fpsi(lr_)/solrs(l_)**2 &
        /psis(l_)/bmidplne(lr_)*charge/300./vnorm
    else
      coefld=-rmag*fpsi(lr_)/0.125/(solrs(l_)+solrs(l_+1))**2 &
        /(psis(l_)+psis(l_+1))/bmidplne(lr_)*charge/300./vnorm
    endif
  endif

  iend=itl-1
  if (cqlpmod == "enabled" .and. symtrap /= "enabled") iend=iyh

  do i=1,iend
    ii=iy_(l_)+1-i !YuP[2021-03-11] iy-->iy_(l_)
    do j=1,jx
      cex(i,j)=coefld*coss(i,l_)*xsq(j)
      cex(ii,j)=-cex(i,j)
      cet(i,j)=-coefld*sinn(i,l_)**2*x(j)
      cet(ii,j)=cet(i,j)
    end do
  end do
  return
end subroutine coefefld

end module coefefld_mod
