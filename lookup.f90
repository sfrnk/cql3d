module lookup_mod
  use urfb0_mod, only: luf_bin
  implicit none
  private
  public :: lookup, lookup_tdf

contains

subroutine lookup(x,xarray,length,weightu,weightl,lement)
  use param_m, only: dp
  integer :: length, lement
  real(dp) :: x, weightu, weightl
  real(dp) :: em12

!..................................................................
!     This routine uses luf_bin to do a table look up.
!     Then it interpolates to gain a bit of accuracy.
!     x is the argument; xarray is the monotonic array; length
!     is the length of the array. lement is the first index such
!     that xarray(lement).gt.x.
!     weightu/weightl are the upper/lower weights for xarray
!     in  x(lement:lement+1).
!     If x falls outside bounds of the array, weightl/weightu set
!     to give constant value at relevant bounds of the array.
!..................................................................

  save
  real(dp) :: xarray(*)

  if(x < xarray(1)) then
     ! YuP: this case happens quite often:
     ! orbit gets to R smaller than R of 1st flux surface.
     ! Suppressing print-out.
!           write if outside roundoff limits:
    lement=2
    weightl=1.d0
    weightu=0.d0
    goto 10
  endif

  if(x >= xarray(length)) then
     ! YuP: this case:
     ! orbit gets outside of equilpsi(lrz), the surface #lrz.
    if ((abs(xarray(length)-x)/ &
         max(abs(xarray(length)),abs(x))) > em12) then
!           write if outside roundoff limits:
       ! This may happen if an orbit is out of LCFS (or R-grid)
       ! Suppress printout.
    endif
    lement=length
    weightl=0.d0
    weightu=1.d0
    goto 10
  endif

  lement=luf_bin(x,xarray,length)
  if(lement <= 1) stop 'lookup: lement.le.1' ! should never happen
  weightl=(xarray(lement)-x)/(xarray(lement)-xarray(lement-1))
  weightu=1.-weightl

10 return
end subroutine lookup

subroutine lookup_tdf(x,xarray,length,weightu,weightl,lement)
  use param_m, only: dp

!        lookup_tdf is special version of subroutine lookup, with
!        printout of warning about exceeding table limits turned
!        off, avoiding excess printout under normal conditions
!        for tdfinterp.

!..................................................................
!     This routine uses luf_bin to do a table look up.
!     Then it interpolates to gain a bit of accuracy.
!     x is the argument; xarray is the monotonic array; length
!     is the length of the array. lement is the first index such
!     that xarray(lement).gt.x.
!     weightu/weightl are the upper/lower weights for xarray
!     in  x(lement:lement+1).
!     If x falls outside bounds of the array, weightl/weightu set
!     to give constant value at relevant bounds of the array.
!..................................................................

  integer :: length,lement
  real(dp) :: x,weightu,weightl
  real(dp) :: xarray(length)

  if(x < xarray(1)) then
     ! YuP: this case happens quite often:
     ! orbit gets to R smaller than R of 1st flux surface.
     ! Suppressing print-out.
!           write if outside roundoff limits:
    lement=2
    weightl=1.d0
    weightu=0.d0
    goto 10
  endif

  if(x >= xarray(length)) then
     ! YuP: this case:
     ! orbit gets outside of equilpsi(lrz), the surface #lrz.
!           write if outside roundoff limits:
    lement=length
    weightl=0.d0
    weightu=1.d0
    goto 10
  endif

  lement=luf_bin(x,xarray,length)
  if(lement <= 1)then !YuP[2018-06-29] modification for x<xarray(1) case
     !YuP/was:   stop 'lookup: lement.le.1'
     !YuP[2018-06-29] New version:
     !Note: luf_bin=1 happens only when px.lt.parray(1)  [see luf_bin]
     !Set lement to 2, and attribute all weight to lement-1 point
    lement=2
    weightl=1.d0 ! weight factor for (lement-1) point
    weightu=0.d0 ! weight factor for (lement) point
    return
  endif

  ! weight factor for (lement-1) point:
  weightl=(xarray(lement)-x)/(xarray(lement)-xarray(lement-1))
  ! weight factor for (lement) point:
  weightu=1.-weightl
  !Example: lement=2 means that x.ge.xarray(1)
  !   and x<xarray(2) (strictly less)

10 return
end subroutine lookup_tdf

end module lookup_mod
