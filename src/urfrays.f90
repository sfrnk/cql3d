module urfrays_mod
  implicit none
  private
  public :: urfrays

contains

subroutine urfrays(initrf,nrayptlh,nrayptec,nrayptfw)
  use input_m
  use mesh_m
  use surf_m
  use urf_m
  use mpi_m
  integer :: initrf, nrayptlh, nrayptec, nrayptfw
  integer :: nraypts

!.................................................................
!     This routine calls ray tracing code(s), if namelist
!     variables, call_lh, call_ech, or call_fw are "enabled".
!.................................................................

!..................................................................
!     Determine whether to call the ray tracing code or just to assume
!     that a disk file with r.t. output already exists
!     xbr holds the name of the r.t. controllee.
!..................................................................

  if (call_lh == "enabled".and.lh == "enabled") then

!..................................................................
!     Set up a disk file to control LH ray tracing code.
!     initrf=0 for first call..
!     nraypts is the maximum number of ray elements allowed per ray.
!..................................................................

    if (nrayptlh > nrayelts) nraypts=nrayelts
    open(unit=21,file='iraylh',status='new')
    write(21,102) initrf,nraypts,ieqbrurf
    close(unit=21)
    if (lserial) write (*,101) n,1
    if (lserial) write (*,100) n,1
  endif
  if (call_ech == "enabled".and.ech == "enabled") then

!..................................................................
!     Set up a disk file to control ECH ray tracing code.
!     initrf=0 for first call..
!     nraypts is the maximum number of ray elements allowed per ray.
!..................................................................

    if (nrayptec > nrayelts) nraypts=nrayelts
    open(unit=22,file='irayec',status='new')
    write(22,102) initrf,nraypts,ieqbrurf
    close(unit=22)
    if (lserial) write (*,101) n,2
    if (lserial) write (*,100) n,2
  endif
  if (call_fw == "enabled".and.fw == "enabled") then

!..................................................................
!     Set up a disk file to control FW ray tracing code.
!     initrf=0 for first call..
!     nraypts is the maximum number of ray elements allowed per ray.
!..................................................................

    if (nrayptfw > nrayelts) nraypts=nrayelts
    open(unit=25,file='irayec',status='new')
    write(25,102) initrf,nraypts,ieqbrurf
    close(unit=25)
    if (lserial) write (*,101) n,2
    if (lserial) write (*,100) n,2
  endif
100 format("Call for n=",i5, " mode=",i5,"complete for ray tracing")
101 format("Call for n=",i5," mode=",i5, "begins for ray tracing")
102 format(3i5)
  return
end subroutine urfrays

end module urfrays_mod
