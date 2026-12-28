!
!
subroutine coefsyad(k)
  implicit integer (i-n), real*8 (a-h,o-z)
  save

!..................................................................
!     Adds in contribution of synchrotron radiation to coefficients..
!..................................................................

  include 'param.h'
  include 'comm.h'

  if (k /= kelecg .or. syncrad == "disabled") return
!     synca and syncd are for one surface, lsync, and do not change
!     during the run.
  if (lsync /= l_) then
    call synchrad
    lsync=l_
  endif
  do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
    do j=1,jx
      da(i,j)=da(i,j)+synca(i,j)
      dd(i,j)=dd(i,j)+syncd(i,j)
    end do
  end do
  return
end
