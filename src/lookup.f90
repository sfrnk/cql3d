module lookup_mod
  use error_m, only: run_error, txt
  implicit none
  private
  public :: lookup, lookup_tdf, luf_bin

contains

subroutine lookup(x,xarray,length,weightu,weightl,lement)
  use param_m, only: dp
  integer :: length, lement
  real(dp) :: x, weightu, weightl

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
    lement=length
    weightl=0.d0
    weightu=1.d0
    goto 10
  endif

  lement=luf_bin(x,xarray,length)
  if(lement <= 1) call run_error('lookup','error in the program: '//txt(x)//' is below the table')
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

integer function luf_bin(px,parray,kn)
  use param_m, only: dp
  integer :: kn
  real(dp) :: px
  integer :: k1, k2, k3
! YuP-2011
!     LUF_BIN() is similar to LUF(), but with a BINARY SEARCH (faster).
!     luf_bin(px,table,kn)  is a function returning the index
!        of the first element in the parray that is greater than px.
!
!     Elements in parray must be strictly increasing !!!
!
  real(dp) :: parray(kn)
!
  if(px < parray(1)) then
    luf_bin=1
    return
  endif

  if(px >= parray(kn)) then
    luf_bin=kn   ! Or should we set to kn+1 ?
    return
  endif

!     find first index such that parray(luf_bin).gt.px

  k1=1
  k3=kn

5 continue
  k2= (k3-k1)/2 + k1   ! middle index between k1 and k3

  if (px >= parray(k1) .and. px < parray(k2)) then
     ! point px is within this interval;
    if (k2 == k1+1) then
        ! point px is between two adjacent indices
      luf_bin=k2
      goto 10 ! finish
    endif
    k3=k2 ! new k3  !  k1=k1 remains same
    goto 5 !-> divide this interval, and check again
  elseif(px >= parray(k2) .and. px < parray(k3)) then
     ! point px is within this interval;
    if (k3 == k2+1) then
        ! point px is between two adjacent indices
      luf_bin=k3
      goto 10 ! finish
    endif
    k1=k2 ! new k1  !  k3=k3 remains same
    goto 5 !-> divide this interval, and check again
  else  ! Neither of two intervals => no index found.
    luf_bin=kn  ! Or should we set to kn+1 ?
    goto 10 ! finish
  endif

10 continue
  return
end function luf_bin

end module lookup_mod
