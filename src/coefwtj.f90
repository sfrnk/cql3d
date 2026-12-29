module coefwtj_mod
  use bcast_mod, only: bcast
  use bsl_mod, only: bsl
  use bsu_mod, only: bsu
  use coefmidv_mod, only: coefmidv
  implicit none
  private
  public :: coefwtj

contains

subroutine coefwtj(k)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use fpcoef_m
  use solver_m
  use trans_m
  use work_m
  use param_m, only: dp
  integer :: k
  integer :: i, j
  real(dp) :: db_dbb, op, wsub

!..................................................................
!     This routine computes w = dy(i,l_)*dd(i,j)/df(i,j) and then sets
!     g(w)=di(i,j,k,l_)=1./w - (1./(exp(w)-1.))
!     Note g(minus infinity)=1.; g(0)=.5; g(plus infinity)=0.
!     This is the Chang-Cooper algorithm (2-d form ala Karney)
!     This routine actually has modified the above by subtracting
!     off the RF contribution to the diffusion (see the coding).
!     This procedure, while not yet
!     justified theoretically, has kept the distribution from
!     going negative for strongly driven problems.
!..................................................................

  include 'advnce.h'

  call bcast(dj(0,0,k,ldj_),half,(iymax+2)*(jx+1))  !YuP[2021-03-11] iy-->iymax
  !Note:  dj(0:iymax+1,0:jx,1:ngen,lrors)

  if (chang /= "disabled") then
!..................................................................
!     RF diffusion alone is in dbb, total in db.
!..................................................................

    op=one+em12
    call coefmidv(dbb,2)

    do j=1,jx

      do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
        db_dbb= op*db(i,j)-dbb(i,j) !YuP[2019-07-09] added check of denom=0
        if(db_dbb /= zero)then
          temc1(i)=dx(j)*da(i,j)*op*db(i,j)/db_dbb**2
        else
          temc1(i)=zero
        endif
      end do

!.................................................................
!     Limit magnitudes so exp or 1/temc1 do not blow up
!.................................................................

      do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
        if(abs(temc1(i)) > em6) then
          temc3(i)=temc1(i)
        else
          temc3(i)=em6
        endif
      end do

      do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
        if(temc3(i) < sevenhun) then
          temc2(i)=temc3(i)
        else
          temc2(i)=sevenhun
        endif
      end do

      do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
        if(temc2(i) <= -sevenhun) then
          temc2(i)=-sevenhun
        endif
      end do

!.................................................................
!     Evaluate the Chang-Cooper weight
!.................................................................

      do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
        dj(i,j,k,ldj_)=1.d0/temc2(i)-(1.d0/(exp(temc2(i))-1.d0))
      end do

!...............................................................
!     Limit for small temc1 follows...
!...............................................................

      do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
        wsub=(3.d0+temc1(i))/(2.d0+temc1(i))/3.d0
        if(temc2(i) == em6) then
          dj(i,j,k,ldj_)=wsub
        endif
      end do

!..............................................................
!     Limit for large positive or negative temc1 follows
!..............................................................

      do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
        if (temc2(i) == sevenhun) then
          dj(i,j,k,ldj_)=1.d0/temc1(i)
        elseif (temc2(i) == -sevenhun) then
          dj(i,j,k,ldj_)=1.d0+1.d0/temc1(i)
        endif
      end do

    end do ! j=1,jx

  endif ! if (chang.ne."disabled")

!.......................................................................
!     Ensures correct differentiation at end of intervals
!.......................................................................

  do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
    dj(i,jx,k,ldj_)=1.d0
    dj(i,0,k,ldj_)=0.d0
  end do

  return
end subroutine coefwtj

end module coefwtj_mod
