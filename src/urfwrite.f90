module urfwrite_mod
  use error_m, only: open_old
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
  use urf_m
  integer :: krf

!..................................................................
!     The converse of urfread: update the ray data in the files, if they
!     are text files (rfread="text").
!..................................................................

  if (.not.lroot .or. rfread /= "text") return

  do krf=1,mrf
    call open_old(23,trim(rffile(krf)),'urfwrite')
    call urfwrite_(krf,23)
    close(unit=23)
  enddo
  return
end subroutine urfwrite

end module urfwrite_mod
