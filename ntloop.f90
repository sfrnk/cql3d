!
!

!
subroutine ntloop
  implicit integer (i-n), real*8 (a-h,o-z)
  save

  include 'param.h'
  include 'comm.h'
  include 'name.h'

  zdttot=1.0
  if (adimeth == "enabled" .and. transp == "enabled" &
    .and. n >= nonadi) zdttot=2.0
  timet=timet+zdttot*dtreff
  time_(l_)=timet

  return
end
