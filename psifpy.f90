!
real(dp) function psifpy(yval)
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use param_m, only: dp
  implicit none
  real(dp) :: yval
  integer :: iupdown
  real(dp) :: psifp, psiinv, xt, xz
  save

!------------------------------------------------------------
!
!mnt  calculates the derivative of bbpsi with respect to arc
!mnt  length along a field line-as a function of bbpsi:
!mnt  psifpy(bbpsi)=dbbpsi/ds (bbpsi)
!
!BH091106:  Only called from psifp, and only for psimodel.eq."axitorus".
!
!------------------------------------------------------------

  iupdown=1

  if (machine == "toroidal") then
    if (psimodel == "axitorus") then
      psifpy=sqrt((yval-1.)*(1.-(yval/psimx(lr_))))*yval* &
        pibzmax(lr_)
    else if (psimodel == "spline") then !But only called with axitorus
      xt=psiinv(yval,iupdown)
      psifpy=psifp(xt)
    endif
  else if (machine == "mirror") then
    if (psimodel == "axitorus") then
      psifpy=sqrt((yval-1.)*(1.-(yval/psimx(lr_))))*yval* &
        pibzmax(lr_)
    else if (psimodel == "smith") then
      xz=psiinv(yval,iupdown)
      psifpy=psifp(xz)
    else if (psimodel == "spline") then !But only called with axitorus
      xt=psiinv(yval,iupdown) !BUG, missing iupdown. [2019-07-08]
      psifpy=psifp(xt)
    endif
  endif
  return
end
