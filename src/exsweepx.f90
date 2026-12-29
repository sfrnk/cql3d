module exsweepx_mod
  use bsl_mod, only: bsl
  use bsu_mod, only: bsu
  use diagentr_mod, only: gfu
  use error_m, only: run_error, txt
  implicit none
  private
  public :: exsweepx

contains

subroutine exsweepx(k)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use dist_m
  use fpcoef_m
  use trans_m
  use work_m
  use param_m, only: dp
  integer :: k
  integer :: i, j
  real(dp) :: error, sumleft, sumright

!..................................................................
!     This routine checks the solution obtained after the theta split
!     by differentiation of the solution in time and comparison with
!     the right hand side. temp4(i,j) will contain the l.h.s. and will b
!     multiplied by cint2(j)*cynt2(i,l_) so that it will contain the
!     the change in the local particle number density. temp4(i,j) will
!     be the r.h.s.  and the two arrays should (ideally) be identical.
!     Each array is summed for purposes of comparison.
!..................................................................

  include 'advnce.h'
  sumleft=0.
  sumright=0.
  do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
    do j=1,jx

!..................................................................
!     Differentiate the flux gfu
!..................................................................

      temp5(i,j)=gfu(i,j,k)
      temp3(i,j)=(gfu(i,j,k)-gfu(i,j-1,k))*cynt2(i,l_) &

!..................................................................
!     Krook operator..
!..................................................................

        +cah(i,j)*temp2(i,j)*vptb(i,lr_)*cint2(j)*cynt2(i,l_) &

!..................................................................
!     Particle source...
!..................................................................

        +.5*so(i,j)*vptb(i,lr_)*cint2(j)*cynt2(i,l_)
      temp3(i,j)=temp3(i,j)*dtr*one_

!..................................................................
!     Left hand side..
!..................................................................

      temp4(i,j)=(temp2(i,j)-temp1(i,j)) &
        *vptb(i,lr_)*cint2(j)*cynt2(i,l_) &
        *one_
      sumleft=sumleft+temp4(i,j)
      sumright=sumright+temp3(i,j)
    end do
  end do
  error=(sumleft-sumright)/xlndn(k,lr_)
  if (iactst == "abort") then
    if (error > 1.e-8) call run_error('exsweepx','iactst="abort": the error of the solution is '// &
      txt(error)//', above 1.e-8')
  endif
  return
end subroutine exsweepx

end module exsweepx_mod
