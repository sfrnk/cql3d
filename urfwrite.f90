module urfwrite_mod
  use urfwrite__mod, only: urfwrite_
  implicit none
  private
  public :: urfwrite

contains

subroutine urfwrite
  use input_m
  use mesh_m
  use surf_m
  use mpi_m
  integer :: krf

!..................................................................
!     This routine performs the converse operation on urfread:
!     i.e., a disk file "rayop" in written or updated with ray tracing
!     data.
!..................................................................

  if (.not.lroot) return

  krf=0
  if (lh == "enabled") then
    krf=krf+1
    open(unit=20,file='raylh',status='old')
    call urfwrite_(krf,20)
  endif
  if (ech == "enabled") then
    krf=krf+1
    open(unit=23,file='rayech',status='old')
    call urfwrite_(krf,23)
  endif
  if (fw == "enabled") then
    krf=krf+1
    open(unit=24,file='rayfw',status='old')
    call urfwrite_(krf,24)
  endif
  return
end subroutine urfwrite

end module urfwrite_mod
