!     Simple line plots with PGPLOT: axes, and a curve.
module pltgpcv_mod
  implicit none
  private
  public :: gpcv2d, gswd2d

contains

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
end subroutine gpcv2d

end module pltgpcv_mod
