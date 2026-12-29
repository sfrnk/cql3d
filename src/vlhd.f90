module vlhd_mod
  use error_m, only: run_error, warn
  implicit none
  private
  public :: vlhd

contains

real(dp) function vlhd(vll,vprp,thp,nmod)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use equil_m, only: rz
  use mpi_m
  use param_m, only: dp
  integer :: nmod
  real(dp) :: vll, vprp, thp
  real(dp) :: clight2, delv, dene, difus, factor, rovr0, taucoll, te, ti, uu, vmax, &
    vmin, vpmax, vpmin, vprmax, vprmin, xlog, xvpr

!     Determine the local phenomenological lower hybrid
!     diffusion coefficient as a function of local (in z)
!     v-parallel, v-perpendicular and poloidal angle.
!
!
!

  if (vprprop == "enabled") then
    xvpr=1.
  else
    xvpr=0.
  endif
  if (vdalp < 1.e-8) then
    call warn('vlhd','vdalp < 1.e-8 is reset to 0.03')
    vdalp=.03
  endif
!
!     determine the vparallel interval at R=R0
!
  vpmax=vparmax(nmod)*clight
  vpmin=vparmin(nmod)*clight
!
!
!     determine the vparallel range of nonzero D at this
!     orbit point.
!
  rovr0=(radmaj+xvpr*rz(lr_)*cos(thp))/radmaj
  vmin=vpmin*rovr0
  vmax=vpmax*rovr0
!
!     determine the vperp interval at R=R0
!
  vprmax=vprpmax(nmod)*clight
  vprmin=vprpmin(nmod)*clight
!
!
!     determine the vperp range of nonzero D at this
!     orbit point.
!
  vprmin=vprmin*rovr0
  vprmax=vprmax*rovr0

!     Determine the local diffusion coefficient.
!
  delv=(vmax-vmin)*vdalp

  if (vmin > vll .or. vmax < vll) then
    vlhd=0.

  elseif (vprmin > vprp .or. vprmax < vprp) then
    vlhd=0.

  elseif (vlhpolmn(nmod)/57.29577 > thp &
          .or. vlhpolmx(nmod)/57.29577 < thp) then
    vlhd=0.

  else
!       the nonzero diffusion coefficient..
!
    dene=reden(kelec,lr_)
    te=temp(kelec,lr_)*1.e3
    xlog=24.-log(sqrt(dene)/te)
    if (kelecg == 1) then
      taucoll=3.44074e5*te**1.5/(zeff(lr_)*dene*xlog)
    elseif (kiong(1) == 1) then
      ti=temp(kiong(1),lr_)*1.e3
      taucoll=2.08507e7*ti**1.5 &
          /(zeff(lr_)*dene*bnumb(kiong(1))**2*xlog)
    else
      call run_error('vlhd','no collision time: species 1 must be a general species')
    endif
    difus=dlndau(nmod)/taucoll*(vth(1,lr_)/vnorm)**2

!BH021118:  Karney uses following with vlh_karney=1.,
!           see, Karney and Fisch, Phys. Fl. 28, p. 116 (1985).
    if (vlh_karney /= 0.) then
      clight2=clight*clight
      uu=vll**2+vprp**2
      if (relativ == 'disabled') then
        uu=sqrt(uu)
      else
        uu=sqrt(uu/(1.-uu/clight2))
      endif
      factor=(1./(1.+uu/vth(1,lr_)))**vlh_karney
      difus=factor*difus
    endif

    if (vmin <= vll .and. vll <= vmin+delv) then
      vlhd=difus*(1.-cos((vll-vmin)/delv*pi))*.5
    elseif (vmax-delv <= vll .and. vll <= vmax) then
      vlhd=difus*(1.-cos((vmax-vll)/delv*pi))*.5
    else
      vlhd=difus
    endif
  endif

  return
end function vlhd

end module vlhd_mod
