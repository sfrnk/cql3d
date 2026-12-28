
real(dp) function psifp(xz)
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use work_m
  use param_m, only: dp
  implicit none
  real(dp) :: xz
  real(dp) :: gsexm, gsexp, gszxm, gszxp, psif, psifpy
  save
!-------------------------------------------------------------------
!
!mnt  function psifp(arclength)
!mnt  calculates the derivative of psi=B/B0 w.r.t. arclength, as a
!mnt  function of arclength: psifp(s)=dpsi/ds (s)
!mnt  model fields are as for psif.
!
!     OK with eqsym.eq."none".  xz is measured from es(1) and in
!       this case covers a whole poloidal turn.  The function
!       will be negative for xz>es_bmax(lr_).
!
!-------------------------------------------------------------------

  itab(1)=0
  itab(2)=1
  itab(3)=0
  if (machine == "toroidal") then
    if (psimodel == "axitorus") then
      psifp=psifpy(psif(xz))
    else if (psimodel == "spline") then
      call terp1(lorbit(lr_),es(1,lr_),bpsi(1,lr_),d2bpsi(1,lr_), &
        xz,1,tab,itab)
      psifp=tab(2)
      if (trapmod == "enabled") then
!     Reduce B/B_min by the amount trapredc*(B/B_min-1.)
!     This is for purposes of a heuristic check of trapping effects.
        psifp=psifp-trapredc*psifp
      endif
    endif
  else if (machine == "mirror") then
    if (psimodel == "axitorus") then
      psifp=psifpy(psif(xz))
    else if (psimodel == "smith") then
      gszxm=xz-gszb
      gszxp=xz+gszb
      gsexm=exp(-gszxm**2/gslb2)
      gsexp=exp(-gszxp**2/gslb2)
      psifp=2.*(xz/gsla2-gsb*(gszxm*gsexm+gszxp*gsexp)/gslb2)/gsnm
    else if (psimodel == "spline") then
      call terp1(lorbit(lr_),es(1,lr_),bpsi(1,lr_),d2bpsi(1,lr_), &
           xz,1,tab,itab)
      psifp=tab(2)
      if (trapmod == "enabled") then
!     Reduce B/B_min by the amount trapredc*(B/B_min-1.)
!     This is for purposes of a heuristic check of trapping effects.
        psifp=psifp-trapredc*psifp
      endif
    endif
  endif
  return
end
