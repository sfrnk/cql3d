module tdtrchk_mod
  use bcast_mod, only: bcast
  use error_m, only: run_error, txt
  implicit none
  private
  public :: tdtrchk

contains

subroutine tdtrchk
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use dist_m
  use equil_m
  use source_m
  use trans_m
  use param_m, only: dp
  integer :: i, i_, i_d, i_e, id, ie, ilr, ilrm1, j, k, l
  real(dp) :: error, sumleft, sumright

!..............................................................
!     This routine checks the accuracy of the radial time advancement
!     split by evaluating the rhs and the lhs of the difference
!     equation and then comparing. Aggregate sums (sumleft and
!     sumright) are also computed. Errors should be near round-off.
!..............................................................

  include 'trans.h'
  if (iactst == "disabled") return
  call bcast(fxsp,zero,iyjx2*ngen*lrors)
  call bcast(f,zero,iyjx2*ngen*lrors)
  sumleft=0.
  sumright=0.
  do k=1,ngen
    do j=1,jx
      do i=1,iytr(lrors)
        do l=l_lower(i),lrors-1
          ilr=lrindx(l)
          ilrm1=lrindx(l-1)

!..............................................................
!     rhs first
!     RECALL!!!!  We have forced cynt2_(id,l)*cosovb(id,l)=
!     cynt2_(ie,l-1)*cosovb(ie,l-1). This is crucial
!     for conservation and relates back to the
!     Jacobian relating e,mu space to v,theta space. If
!     the code is running in the mode meshy="fixed_mu"
!     then cynt2*cosovb stays constant for for fixed
!     i as we move in l just as de*dmu stays constant.
!..............................................................

          id=idx(i,l)
          ie=idx(i,l-1)
          f(id,j,k,l)=(frn(id,j,k,l)-frn_2(id,j,k,l))/dttr* &
            vpint_(id,ilr)*cint2(j)/zmaxpsi(ilr)*dvol(ilr)
          if (l /= lpt(i).or. nobind == "enabled") then
            if (l /= 1 .and. l /= lrors) then
              fxsp(id,j,k,l)=cosovb(id,l)*(h_r(ilr)*bovcos(id,l) &
                *sfu(i,j,k,l)-h_r(ilrm1)*bovcos(ie,l-1) &
                *sfu(i,j,k,l-1)) &
                *cynt2_(id,l)*cint2(j)*4.*pi**2*radmaj
            else
              fxsp(id,j,k,l)=cosovb(id,l)*(h_r(ilr)*bovcos(id,l) &
                *sfu(i,j,k,l))*cynt2_(id,l)*cint2(j)*4.*pi**2*radmaj
            endif
          else if (lpt(i) /= lrors .and. l == lpt(i)) then
            id=idx(i,l)
            ie=idx(i,l-1)
            i_=iytr(lrors)+1-i
            i_d=idx(i_,l)
            i_e=idx(i_,l-1)
            fxsp(id,j,k,l)=cosovb(id,l)*(h_r(l)*bovcos(id,l) &
              *sfu(i,j,k,l)-h_r(ilrm1)*bovcos(ie,l-1) &
              *sfu(i,j,k,l-1))*cynt2_(id,l)*cint2(j)
            fxsp(id,j,k,l)=(.5*fxsp(id,j,k,l)+ &
              .5*cosovb(i_d,l)*(h_r(ilr)*bovcos(i_d,l) &
              *sfu(i_,j,k,l)-h_r(ilrm1)*bovcos(i_e,l-1) &
              *sfu(i_,j,k,l-1))*cynt2_(i_d,l)*cint2(j))*4.*pi**2 &
              *radmaj
          endif
          sumleft=sumleft+f(id,j,k,l)
          sumright=sumright+fxsp(id,j,k,l) &
            + velsou(id,j,k,l)*cynt2_(id,l)*cint2(j)/zmaxpsi(ilr)
        end do
      end do
    end do
    error=2*abs(sumleft-sumright)/(sumleft+sumright)
    if (iactst == "abort") then
      if (error > 1.e-8) call run_error('tdtrchk','iactst="abort": the error of the solution '// &
        'is '// txt(error)//', above 1.e-8')
    endif
  end do
  return
end subroutine tdtrchk

end module tdtrchk_mod
