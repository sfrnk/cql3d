!
!

!
subroutine ntloop
  use input_m
  use mesh_m
  use surf_m
  use trans_m
  use param_m, only: dp
  implicit none
  real(dp) :: zdttot
  save

  zdttot=1.0
  if (adimeth == "enabled" .and. transp == "enabled" &
    .and. n >= nonadi) zdttot=2.0
  timet=timet+zdttot*dtreff
  time_(l_)=timet

  return
end
