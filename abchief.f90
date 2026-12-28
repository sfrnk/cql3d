!
!
subroutine abchief
  implicit integer (i-n), real*8 (a-h,o-z)
  save

  include 'param.h'
  include 'comm.h'
!
!.......................................................................
!     2d code controlled by achief1, called at beginning of tdchief
!.......................................................................
  call tdchief
  return
end
