module abchief_mod
  use tdchief_mod, only: tdchief
  implicit none
  private
  public :: abchief

contains

subroutine abchief
  use mesh_m
  use surf_m
  save

!
!.......................................................................
!     tdchief controls the whole run
!.......................................................................
  call tdchief
  return
end subroutine abchief

end module abchief_mod
