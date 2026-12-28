!
!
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
  implicit none
  integer :: idrrplt, iget, isouplt, k
  real(dp) :: rr, vnormdc, vtdvnorm, vtedc, vth_l, zvtheon, zvthes
  save
!
!     This routine controls driver plots
!
!
!     Modified some Graflib to pgplot calls by Yuri Petrov, 090727,
!     using PGPLOT + GRAFLIBtoPGPLOT.f routines (put in pltmain.f).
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
!MPIINSERT_IF_RANK_NE_0_RETURN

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
    ! See profiles.f.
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
!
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





!==== CONVERT SOME GRAFLIB ROUTINES to PGPLOT ========================
!  Yuri Petrov, 090727
!---------------------------------------------------------------------
!---------------------------------------------------------------------
! PGSVP (XLEFT, XRIGHT, YBOT, YTOP)
! XLEFT  (input)  : x-coordinate of left hand edge of viewport, in NDC.
! XRIGHT (input)  : x-coordinate of right hand edge of viewport,in NDC.
! YBOT   (input)  : y-coordinate of bottom edge of viewport, in NDC.
! YTOP   (input)  : y-coordinate of top  edge of viewport, in NDC.
!---------------------------------------------------------------------
subroutine gswd2d(scales,xmin,xmax,ymin,ymax) !xmin,...,ymax are real*8
! xmin,... defines the user coordinate system.
  use plot_m
  use param_m, only: dp, sp
  implicit none
  real(dp) :: xmin,xmax,ymin,ymax
  real(sp) :: PGxmin,PGxmax,PGymin,PGymax, RPG1,RPG2 ! PGPLOT uses REAL*4
  real(sp) :: RBOUND ! external function
  real(sp) :: R40=0.,R41=1.
  character(7) :: scales ! = "linlin$" or "linlog$","loglin$","loglog$"
  pgscale  = scales ! To gpcv2d -> PGLINE
  PGxmin = RBOUND(xmin) ! to real*4
  PGxmax = RBOUND(xmax)
  PGymin = RBOUND(ymin)
  PGymax = RBOUND(ymax)
  IF ( PGymax-PGymin <= 1.e-16 ) THEN ! YuP [02-23-2016]
    PGymax= PGymin+1.e-16
  ENDIF
  CALL PGSCH(R41) ! set character size; default is 1.
  if(pgscale == "linlin$") then
    CALL PGSWIN(PGxmin,PGxmax,PGymin,PGymax)
    CALL PGBOX('BCNST',R40,0,'BCNST',R40,0)
  endif
  if(pgscale == "loglin$") then
    CALL PGSWIN(log10(PGxmin),log10(PGxmax),PGymin,PGymax)
    CALL PGBOX('BCNSTL',R40,0,'BCNST',R40,0)
  endif
  !----------------------------
  PGymin= max(PGymin,1.e-32) ! cannot be negative
  PGymax= max(PGymax,1.e-32) ! cannot be negative
  RPG1= log10(PGymin)
  !do not use alog10 - arg.type dep. on compiler options
  RPG2= log10(PGymax)
  IF ( RPG2-RPG1 <= 1.e-16 ) THEN ! YuP [02-23-2016]
    RPG2= RPG1+1.e-16
  ENDIF
  if(pgscale == "linlog$") then
    CALL PGSWIN(PGxmin,PGxmax,RPG1,RPG2)
    CALL PGBOX('BCNST',R40,0,'BCNSTL',R40,0)
  endif
  if(pgscale == "loglog$") then
    CALL PGSWIN(log10(PGxmin),log10(PGxmax),RPG1,RPG2)
    CALL PGBOX('BCNSTL',R40,0,'BCNSTL',R40,0)
  endif
  return
end subroutine gswd2d

!---------------------------------------------------------------------
subroutine gpcv2d(xarray,yarray,length)
! Plot a line (xarray,yarray) of length n.
  use plot_m
  use param_m, only: dp, sp
  implicit none
  integer :: n
  real(dp) :: small_p
  real(dp) :: xarray(length),yarray(length)
  integer :: length
  real(sp) :: PGxarray(length),PGyarray(length)
  small_p = EPSILON(1.0) !a positive number that is almost negligible
  if(pgscale == "linlin$") then
    do n=1,length
      PGxarray(n)= xarray(n) ! Convert to REAL*4 for PGPLOT
      PGyarray(n)= yarray(n) ! Convert to REAL*4 for PGPLOT
    enddo
  endif
  if(pgscale == "linlog$") then
    do n=1,length
      PGxarray(n)= xarray(n) ! Convert to REAL*4 for PGPLOT
      PGyarray(n)= log10( max(small_p,abs(yarray(n))) )
    enddo
  endif
  if(pgscale == "loglin$") then
    do n=1,length
      PGxarray(n)= log10( max(small_p,abs(xarray(n))) )
      PGyarray(n)= yarray(n) ! Convert to REAL*4 for PGPLOT
    enddo
  end if
  if(pgscale == "loglog$") then
    do n=1,length
      PGxarray(n)= log10( max(small_p,abs(xarray(n))) )
      PGyarray(n)= log10( max(small_p,abs(yarray(n))) )
    enddo
  endif
  CALL PGLINE(length,PGxarray,PGyarray)
! Primitive routine to draw a Polyline. A polyline is one or more
! connected straight-line segments.  The polyline is drawn using
! the current setting of attributes color-index, line-style, and
! line-width. The polyline is clipped at the edge of the window.
!  N=length (input): number of points defining the line; the line
!                    consists of (N-1) straight-line segments.
!                    N should be greater than 1 (if it is 1 or less,
!                    nothing will be drawn).
!  X=xarray (input): world x-coordinates of the points.
!  Y=yarray (input): world y-coordinates of the points.
! The dimension of arrays X and Y must be greater than or equal to N.
! The "pen position" is changed to (X(N),Y(N)) in world coordinates
! (if N > 1).
  return
end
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
