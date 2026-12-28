module psif_mod
  implicit none
  private
  public :: psif

contains

real(dp) function psif(xz)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use param_m, only: dp
  real(dp) :: xz
  real(dp) :: gsexm, gsexp
  save
!-------------------------------------------------------------------

!mnt  function psif(arclength)
!mnt  calculates the ratio of mod B at arclength from the midplane
!mnt  to mod B at the midplane; 1 < psi < psimx(lr_).
!mnt  the value of psimodel controls which model is expressed:
!mnt  options are:
!mnt  psimodel="axitorus", "smith", "spline"
!
!     OK with eqsym.eq."none".  xz is measured from es(1) and in
!       this case covers a whole poloidal turn.
!
!-------------------------------------------------------------------

  real(dp) :: tabl(3)
  integer :: itabl(3)
  data itabl(1) /1/, itabl(2) /0/, itabl(3) /0/
  if (machine == "toroidal") then
    if (psimodel == "axitorus") then
      psif=(1.+eps(lr_))/(1.+eps(lr_)*cos(pi*xz*zmaxi(lr_)))
    else if (psimodel == "spline") then
      call terp1(lorbit(lr_),es(1,lr_),bpsi(1,lr_),d2bpsi(1,lr_), &
        xz,1,tabl,itabl)
      psif=tabl(1)
    endif
  else if (machine == "mirror") then
    if (psimodel == "axitorus") then
      psif=(1.+eps(lr_))/(1.+eps(lr_)*cos(pi*xz*zmaxi(lr_)))
    else if (psimodel == "smith") then
      gsexm=exp(-((xz-gszb)/gslb)**2)
      gsexp=exp(-((xz+gszb)/gslb)**2)
      psif=(1.+(xz/gsla)**2+gsb*(gsexm+gsexp))/gsnm
    else if (psimodel == "spline") then
      call terp1(lorbit(lr_),es(1,lr_),bpsi(1,lr_),d2bpsi(1,lr_), &
        xz,1,tabl,itabl)
      psif=tabl(1)
    endif
  endif
  if (trapmod == "enabled") then
!        Reduce B/B_min by the amount trapredc*(B/B_min-1.)
!        This is for purposes of a heuristic check of trapping effects.
    psif=psif-trapredc*(psif-1.)
  endif
  return
end function psif

end module psif_mod
