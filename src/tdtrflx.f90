module tdtrflx_mod
  use bcast_mod, only: bcast
  implicit none
  private
  public :: tdtrflx

contains

subroutine tdtrflx
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use dist_m
  use equil_m
  use source_m
  use trans_m
  integer :: i, i_, i_d, id, j, k, l

!..............................................................
!     This routine checks the accuracy of the radial time advancement
!     by integrating the flux at the outside. This should equal
!     the change in the number of particles in the plasma over
!     the last time step.
!..............................................................

  include 'trans.h'

  call bcast(fxsp,zero,iyjx2*ngen*lrors)  !BH080428, why?
  flxout=0.
!     For it3drv frn has f before the time step, but the flux is
!     implicit: it is given by the new f. !SF[2026-12-28]
  if (soln_method == 'it3drv') then
    do l=1,lrors
      frn(:,:,1:ngen,l)=f(:,:,1:ngen,l)
    enddo
  endif
  if (ltrend == lrors) then ! f_bc_out >= 0: outer face of the last surface

    do k=1,ngen
      do j=1,jx
        do i=1,iytr(lrors)
          id=idx(i,lrors)
          flxout=flxout-cosovb(id,lrors)*yout(i)*frn(id,j,k,lrors)* &
            vptb_(id,lrindx(lrors))*zmaxpsii(lrindx(lrors))* &
            cynt2_(id,lrors)*cint2(j)*4.*pi**2*radmaj
        end do
      end do
    end do

  else if (soln_method /= 'it3drv') then
    do k=1,ngen
      do j=1,jx
        do i=1,iytr(lrors)
          l=lrors-1
          id=idx(i,l)
          if (l /= lpt(i)) then
            flxout=cosovb(id,l)*(h_r(l)*bovcos(id,l) &
              *sfu(i,j,k,l))*cynt2_(id,l)*cint2(j)*4.*pi**2*radmaj &
              +flxout
          else if (l == lpt(i)) then
            id=idx(i,l)
            i_=iytr(lrors)+1-i
            i_d=idx(i_,l)
            flxout=flxout+(.5*cosovb(id,l)*h_r(l)*bovcos(id,l) &
              *sfu(i,j,k,l)+ &
              .5*cosovb(i_d,l)*h_r(l)*bovcos(i_d,l)*sfu(i_,j,k,l)) &
              *cynt2_(i_d,l)*cint2(j)*4.*pi**2 &
              *radmaj
          endif
        end do
      end do
    end do

  else   !Using sfup rather than sfu [BH:probably can make coding
         !more efficient].

    do k=1,ngen
      do j=1,jx
        do i=1,iytr(lrors)
          l=lrors-1
          id=idx(i,l)
          if (l /= lpt(i)) then
            flxout=cosovb(id,l)*(h_r(l)*bovcos(id,l) &
              *sfup(i,j,k,l))*cynt2_(id,l)*cint2(j)*4.*pi**2*radmaj &
              +flxout
          else if (l == lpt(i)) then
            id=idx(i,l)
            i_=iytr(lrors)+1-i
            i_d=idx(i_,l)
            flxout=flxout+(.5*cosovb(id,l)*h_r(l)*bovcos(id,l) &
              *sfup(i,j,k,l)+ &
              .5*cosovb(i_d,l)*h_r(l)*bovcos(i_d,l)*sfup(i_,j,k,l)) &
              *cynt2_(i_d,l)*cint2(j)*4.*pi**2 &
              *radmaj
          endif
        enddo
      enddo
    enddo
  endif

  flxout=flxout*dttr
  return
end subroutine tdtrflx

end module tdtrflx_mod
