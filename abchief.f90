!
!
subroutine abchief
  use mesh_m
  use surf_m
  implicit none
  save

!
!.......................................................................
!     2d code controlled by achief1, called at beginning of tdchief
!.......................................................................
  call tdchief
  return
end
