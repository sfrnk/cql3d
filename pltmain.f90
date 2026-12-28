module pltmain_mod
  use ownsurf_mod, only: own_swap
  use pltdf_mod, only: pltdf
  use pltdnz_mod, only: pltdnz
  use pltendn_mod, only: pltendn
  use pltends_mod, only: pltends
  use pltfluxs_mod, only: pltfluxs
  use pltfvsv_mod, only: pltfvsv
  use pltlosc_mod, only: pltlosc
  use pltpower_mod, only: pltpower
  use pltprppr_mod, only: pltprppr
  use pltrstv_mod, only: pltrstv
  use pltstrml_mod, only: pltstrml
  use pltvec_mod, only: pltvec
  use pltvflux_mod, only: pltvflux
  use souplt_mod, only: souplt
  use tdtraloc_mod, only: drrplt
  implicit none
  private
  public :: pltmain

contains

subroutine pltmain
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use cqlp_m
  use diag_m
  use equil_m
  use mpi_m
  use plot_m
  use solver_m
  use work_m
  use param_m, only: dp, sp
  integer :: idrrplt, iget, isouplt, k
  real(dp) :: rr, vnormdc, vtdvnorm, vtedc, vth_l, zvtheon, zvthes
  save
!
!     This routine controls driver plots
!
!
!     Modified some Graflib to pgplot calls by Yuri Petrov, 090727,
!     using PGPLOT + GRAFLIBtoPGPLOT.f routines (put in pltmain.f90).
!

  real(sp) :: RILIN
  real(sp) :: R40=0.,R41=1.
  real(sp) :: R4P2=.2,R4P8=.8,R4P6=.6,R4P9=.9 !.2,.8,.6,.9

  data isouplt/0/, idrrplt/0/ !for logic control

  if (noplots == "enabled1") return
  if (n == 0 .and. lrzmax > 1) return
  if (mplot(l_) == "disabled") return

!     Rank 0 makes the plots. For fluxes and sources it needs the
!     coefficients from the rank which has this surface.
  iget=0
  if (pltflux == "enabled" .or. pltso /= "disabled" .or. &
    (n > 0 .and. &
    (pltvecal /= "disabled" .or. pltstrm /= "disabled"))) iget=1
  if (iget == 1) call own_swap(1)
  if (.not.lroot) return

  rr=rpcon(lr_) !rovera(lr_)*radmin  ! YuP[03-2016] changed to rpcon
  if (pltend == "notplts") goto 10
  if (pltend == "last" .and. n < nstop) goto 10

  CALL PGPAGE
  CALL PGSVP(R4P2,R4P8,R4P2,R4P8) !(XLEFT,XRIGHT,YBOT,YTOP)!YuP[2021-01-18]
  CALL PGSCH(R41) ! restore to default font size
  !(sometimes font is too big from previous plot)

  RILIN=0.
  if (cqlpmod /= "enabled") then
    CALL PGMTXT('T',-RILIN,R40,R40,"LOCAL RADIAL QUANTITIES")
  else ! (cqlpmod.eq."enabled")
    CALL PGMTXT('T',-RILIN,R40,R40,"LOCAL PARALLEL QUANTITIES")
  endif
  RILIN=RILIN+1.

  write(t_,150) n,timet
  RILIN=RILIN+1.
  CALL PGMTXT('T',-RILIN,R40,R40,t_)
  write(t_,1501) lr_,lrz
  RILIN=RILIN+1.
  CALL PGMTXT('T',-RILIN,R40,R40,t_)
  if(cqlpmod == "enabled") then !YuP[2021-03-02] Add line with l_ info
    write(t_,1502) l_,sz(l_)
    RILIN=RILIN+1.
    CALL PGMTXT('T',-RILIN,R40,R40,t_)
  endif
  write(t_,151) rovera(lr_),rr
  RILIN=RILIN+1.
  CALL PGMTXT('T',-RILIN,R40,R40,t_)
  write(t_,153) rya(lr_),rpcon(lr_)
  RILIN=RILIN+1.
  CALL PGMTXT('T',-RILIN,R40,R40,t_)
150 format("time step n=",i5,","5x,"time=",1pe12.4," secs")
1501 format("flux surf=",i3,5x,"total flux surfs=",i3)
1502 format("point on B, l=",i4,4x,"Parallel position s=",1pe14.6,"cm")
151 format("r/a=",1pe10.3,5x,"radial position (R)=",1pe12.4," cms")
153 format("rya=",1pe10.3,5x,"R=rpcon=",1pe10.3," cm")

  if (cqlpmod == "enabled") then
    write(t_,152) l_,sz(l_)
    RILIN=RILIN+1.
    CALL PGMTXT('T',-RILIN,R40,R40,t_)
152 format("orbit at s(",i5,") = ",1pe10.2,"cm")
  endif

  vnormdc=vnorm/clight
  if(cqlpmod /= "enabled")then
    vtedc=vthe(lr_)/clight
    vtdvnorm=vthe(lr_)/vnorm
  else !(cqlpmod.eq."enabled") ! YuP[2021-02-26]
    vtedc=   vthpar(kelec,ls_)/clight
    vtdvnorm=vthpar(kelec,ls_)/vnorm
  endif
  if (tandem == "enabled") then ! YuP[08-2017] added,
    ! for the case of ngen=2 tandem i+e runs:
    !In this case, enorm=enorme
    !and  xlwr=sqrt(enormi*fmass(kelecg)/(enorme*fmass(kionn)))
    write(t_,'(a,2f11.3)') ' enormi, enorme(=enorm) (kev) =', &
                             enormi, enorme
  else
    write(t_,'(a,f11.3)') ' enorm (kev) =' ,enorm
  endif
  RILIN=RILIN+1.
  CALL PGMTXT('T',-RILIN,R40,R40,t_)
  write(t_,161)  vnormdc
  RILIN=RILIN+1.
  CALL PGMTXT('T',-RILIN,R40,R40,t_)
  write(t_,162)  vtedc
  RILIN=RILIN+1.
  CALL PGMTXT('T',-RILIN,R40,R40,t_)
  write(t_,163)  vtdvnorm
  RILIN=RILIN+1.
  CALL PGMTXT('T',-RILIN,R40,R40,t_)
  do k=1,ntotal
    if(cqlpmod /= "enabled")then
      vth_l= vth(k,lr_)
    else !(cqlpmod.eq."enabled") ! YuP[2021-02-26]
      vth_l= vthpar(k,ls_)
    endif
    vtdvnorm= vth_l/vnorm
    !YuP/note: For time-dependent profiles,
    ! temp() can evolve in time, and so vth(k,*) can evolve, too.
    ! See profiles.f90.
    write(t_,'(a,i2,a,f15.7)') "k=",k, "  vth(k)/unorm =", vtdvnorm
    RILIN=RILIN+1.
    CALL PGMTXT('T',-RILIN,R40,R40,t_)
  enddo

160 format("enorm (kev) = ",f11.3)
161 format("unorm/c = ",f15.7)
162 format("vthe (sqrt(Te/me))/c = ",f15.7)
163 format("vthe/unorm = ",f15.7)

  if (cqlpmod == "enabled") then
    !YuP: Wrong? zvthes=vth(kelec,l_)/clight
    !YuP: Wrong? zvtheon=vth(kelec,l_)/vnorm
    !YuP: vth() is a func of lr_, not l_ !!!
    !YuP: We need to use vthpar !!!
    vth_l= vthpar(kelec,ls_) !YuP[2021-03]
    zvthes=  vth_l/clight    !YuP[2021-03]
    zvtheon= vth_l/vnorm     !YuP[2021-03]
    write(t_,164) zvthes
    write(t_,165) zvtheon
    RILIN=RILIN+1.
    CALL PGMTXT('T',-RILIN,R40,R40,t_)
164 format(";","vthe(s) (sqrt(Te/me))/c = ",f15.7)
165 format("vthe(s)/unorm = ",f15.7)
  endif

  ncplt=ncplt+1
10 continue

!     Plot energy, density, toroidal current, conservation diagnostic vs
!     time
!
  if (pltend /= "disabled" .and. nch(l_) >= 2) then
    if (cqlpmod /= "enabled") call pltendn
    if (cqlpmod == "enabled") call pltends
  endif
!
!     Plot ion source if marker is engaged.
!
  if (pltso == "enabled" .or. pltso == "color".and. &
           n >= nonso(1,1) .and. n <= noffso(1,1)) then
    call souplt !At time steps within [nonso;noffso]
                !selected by nplot=*** setting
  elseif ( (pltso == "first" .or. pltso == "first_cl") .and. &
           isouplt == 0 .and. &
           n >= nonso(1,1) .and. n <= noffso(1,1)) then
    call souplt !One time only
    isouplt=1
  endif

!     Plot Drr(i,j) (radial diff.coeff from d_rr array) !YuP[2021-08]
!
  if(cqlpmod /= "enabled")then !plot Drr - For CQL3D only
    if(transp == "enabled")then
      if (pltdrr == "enabled" .or. pltdrr == "color" .and. &
               n >= nontran .and. n <= nofftran) then
        call drrplt !at time steps within [nontran;nofftran]
                    !selected by nplot=*** setting
      elseif ( (pltdrr == "first" .or. pltdrr == "first_cl") .and. &
               idrrplt == 0 .and. &
               n >= nontran) then
        call drrplt !One time only
        idrrplt=1 !inhibits from further calls
      endif
    endif !transp
  endif

!
!     Plot electron resistivity and related quantities.
!
  if (abs(elecfld(lr_)) > 1.e-9 .and. n >= nonel) then
    if (pltrst == "enabled" .and. nch(l_) >= 2 .and. kelecg > 0) &
      then
      call pltrstv
    endif
  endif
!
!     Plot normalized v-flux..
!
  if (abs(elecfld(lr_)) > 1.e-9 .and. n >= nonel) then
!BH        if (pltvflu.eq."enabled" .and. n.gt.1 .and. kelecg.gt.0) then
    if (pltvflu == "enabled" .and. n >= 1 .and. kelecg > 0) then
      call pltvflux
    endif
  endif
!
!     Plot power deposited in plasma by various mechanisms vs.
!     time.
!
  if (pltpowe == "enabled" .and. nch(l_) >= 2) then
    call pltpower
  elseif (pltpowe == "last" .and. n == nstop) then
    call pltpower
  endif
!...
!mnt  Distribution f slices at constant pitch and/or pitch angle
!mnt    averaged f,  vs velocity or energy coordinate.
!...
  if (pltfvs == "enabled".or.pltfofv == "enabled") call pltfvsv
!...
!...
!mnt  Distribution fluxes vs velocity for some values of theta
!...
  if (pltflux == "enabled") call pltfluxs

!...
!mnt  Contour the loss region.
!...
  if (pltlos /= "disabled") call pltlosc
!...

!mnt  Plot the reduced parallel distribution (f integrated on vpp)
!...
  if (pltprpp == "enabled") call pltprppr

!     Plot the density as a function of poloidal angle for a
!     set of energy ranges..
!
  if (n /= 0 .and. pltdn /= "disabled" .and. cqlpmod /= "enabled") &
    call pltdnz
!
!     plot contours of df/dt next..
!
  if (pltd /= "disabled") call pltdf
!
!     vector flux plots follow..
!
  if (n == 0 .or. pltvecal == "disabled") goto 670
  call pltvec(4)
  if (pltvecrf /= "disabled") call pltvec(3)
  if (pltvece /= "disabled") call pltvec(2)
  if (pltvecc /= "disabled") call pltvec(1)
670 continue
!
!     Plot the stream lines of the steady state flux
!
  if (pltstrm /= "disabled" .and. n >= 1) call pltstrml
  if (iget == 1) call own_swap(2)

  CALL PGSCH(R41) ! restore to default font size
  return
end subroutine pltmain

!---------------------------------------------------------------------
!c Set the line style attribute for subsequent plotting. This
!c attribute affects line primitives only; it does not affect graph
!c markers, text, or area fill.
!c Five different line styles are available, with the following codes:
!c 1 (full line), 2 (dashed), 3 (dot-dash-dot-dash), 4 (dotted),
!c 5 (dash-dot-dot-dot). The default is 1 (normal full line).
!---------------------------------------------------------------------
!---------------------------------------------------------------------
!---------------------------------------------------------------------
!      ! set justification of string
!      character*(*) just1 !can be 'left', 'right', or 'center'
!      character*(*) just2 !can be 'top', 'bottom', or 'center'
!---------------------------------------------------------------------
!      REAL*4 :: R490=90.
!---------------------------------------------------------------------
!      ! Plot Text
!      character*(*) text
!c Primitive routine for drawing text. The text may be drawn at any
!c angle with the horizontal, and may be centered or left- or right-
!c justified at a specified position.  Routine PGTEXT provides a
!c simple interface to PGPTXT for horizontal strings. Text is drawn
!c using the current values of attributes color-index, line-width,
!c character-height, and character-font.  Text is NOT subject to
!c clipping at the edge of the window.
!c X      (input)  : world x-coordinate.
!c Y      (input)  : world y-coordinate. The string is drawn with the
!c                   baseline of all the characters passing through
!c                   point (X,Y); the positioning of the string along
!c                   this line is controlled by argument FJUST.
!c ANGLE  (input)  : angle, in degrees, that the baseline is to make
!c                   with the horizontal, increasing counter-clockwise
!c                   (0.0 is horizontal).
!c FJUST  (input)  : controls horizontal justification of the string.
!c                   If FJUST = 0.0, the string will be left-justified
!c                   at the point (X,Y); if FJUST = 0.5, it will be
!c                   centered, and if FJUST = 1.0, it will be right
!c                   justified. [Other values of FJUST give other
!c                   justifications.]
!c TEXT   (input)  : the character string to be plotted.
!---------------------------------------------------------------------

end module pltmain_mod
