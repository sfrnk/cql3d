!
!
subroutine cfpcoefc
  implicit integer (i-n), real*8 (a-h,o-z)
  save
!..................................................................
!     Subroutine to handle coefc subroutines
!..................................................................
  include 'param.h'
  include 'comm.h'
!
!
  if(relativ == "fully") then
    call cfpcoefr
  else
    call cfpcoefn
  endif
!
  return
end
