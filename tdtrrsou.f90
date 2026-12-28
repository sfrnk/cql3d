!
!
subroutine tdtrrsou
  implicit integer (i-n), real*8 (a-h,o-z)

!.......................................................................
!     This routine computes the source term due to the radial transport
!     operator, R, applied on f_ (=f_n) needed with the ADI (Alternating
!     direction) method. R(f_) is calculated on the transport velocity
!     mesh and then is interpolated on the full velocity mesh, such
!     that int(R(f_)*d3u0) is constant.
!.......................................................................

  include 'param.h'
  include 'comm.h'
  character*8 nobind
  common/nob/ nobind
  include 'trans.h'

!.......................................................................
!     interpolate f_ on the transport velocity mesh, such that:
!     int(vptp*f_*d3u0) is constant
!.......................................................................

  call tdtrvtor2(f(0,0,1,1),frn(0,0,1,1),vpint,vpint_,1)

!.......................................................................
!     compute advective term
!.......................................................................

  call tdtravct(frn,kelecm,kelecg)  !No-op if pinch="disabled"

!.......................................................................
!     compute the source term
!.......................................................................

  do k=1,ngen
    do j=1,jx
      do i=1,iytr(lrors)
        do l=l_lower(i),lrors-1
          ilr=lrindx(l)
          ilrm1=lrindx(l-1)
          id=idx(i,l)
          ie=idx(i,l-1)
          if (l /= lpt(i).or. nobind == "enabled") then
            if (l /= 1) then
              spasou(id,j,k,l)=ztr(i,l)*zmaxpsi(ilr)* &
                (h_r(ilr)  *bovcos(id,l)  *sfu(i,j,k,l)- &
                h_r(ilrm1)*bovcos(ie,l-1)*sfu(i,j,k,l-1))
            else
              spasou(id,j,k,l)=ztr(i,l)*zmaxpsi(ilr)* &
                (h_r(ilr)  *bovcos(id,l)  *sfu(i,j,k,l))
            endif
          else if (lpt(i) /= lrors .and. l == lpt(i)) then
            id=idx(i,l)
            ie=idx(i,l-1)
            i_=iytr(lrors)+1-i
            i_d=idx(i_,l)
            i_e=idx(i_,l-1)
            spasou(id,j,k,l)=ztr(i,l)*zmaxpsi(ilr)* &
              (h_r(ilr)  *bovcos(id,l)  *sfu(i,j,k,l)- &
              h_r(ilrm1)*bovcos(ie,l-1)*sfu(i,j,k,l-1))
            spasou(id,j,k,l)=.5*spasou(id,j,k,l)+ &
              .5*ztr(i_,l)*zmaxpsi(ilr)*(h_r(ilr)*bovcos(i_d,l) &
              *sfu(i_,j,k,l)-h_r(ilrm1)*bovcos(i_e,l-1) &
              *sfu(i_,j,k,l-1))
          endif
        end do
      end do
    end do
  end do

!.......................................................................
!     interpolate source on itl-2,...,itl+2 points such that the integral
!     over velocity is conserved
!.......................................................................

  call tdtrrtov2(spasou,spasou,cynt2,cynt2_,3)

  return
end
