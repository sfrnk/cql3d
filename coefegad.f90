

!
!
subroutine coefegad(k)
  implicit integer (i-n), real*8 (a-h,o-z)
  save

!..................................................................
!     Adds in coefficient of energy loss term to fp coefficients.
!..................................................................

  include 'param.h'
  include 'comm.h'

  if(k > ngen)  return
  if (tauegy(k,lr_) <= 0. .and. &
      .not.(k == kelecg .and. bremsrad == "enabled")) return
  call lossegy(k)
  do j=1,jx
    do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
      da(i,j)=da(i,j)+egylosa(i,j)
    end do
  end do
  return
end
