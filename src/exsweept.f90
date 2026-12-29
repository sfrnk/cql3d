module exsweept_mod
  use bsl_mod, only: bsl
  use bsu_mod, only: bsu
  use error_m, only: run_error, txt
  implicit none
  private
  public :: exsweept

contains

subroutine exsweept(k)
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
!     This routine checks the solution obtained after the velocity split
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

!..................................................................
!     Pass/trapped boundary condition (itl and itu)
!..................................................................

    if (i == itl .or. i == itu) cycle
    do j=1,jx

!..................................................................
!     differentiate the flux hfu
!..................................................................

      temp6(i,j)=hfu(i,j)
      temp3(i,j)=(hfu(i,j)-hfu(i-1,j))*dx(j)*twopi &

!..................................................................
!     Particle source
!..................................................................

        +.5*so(i,j)*vptb(i,lr_)*cint2(j)*cynt2(i,l_)
      temp3(i,j)=temp3(i,j)*one_*dtr

!..................................................................
!     differentiate l.h.s.
!..................................................................

      temp4(i,j)=(temp2(i,j)-temp1(i,j)) &
        *vptb(i,lr_)*cint2(j)*cynt2(i,l_) &
        *one_
      sumleft=sumleft+temp4(i,j)
      sumright=sumright+temp3(i,j)
    end do
  end do

!..................................................................
!     Pass/trapped contribution...
!..................................................................

!dir$ ivdep
  do j=1,jx
    temp6(itl,j)=hfu(itl,j)
    temp6(itu,j)=hfu(itu,j)
    temp3(itl,j)=-(hfu(itl-1,j)-2.*hfu(itl,j)-hfu(itu,j))*pi*dx(j) &
      +.5*cah(itl,j)*temp2(itl,j)*vptb(itl,lr_) &
      *cynt2(itl,l_)*cint2(j) &
      +.5*so(itl,j)*vptb(itl,lr_)*cint2(j)*cynt2(itl,l_)
    temp3(itl,j)=temp3(itl,j)*one_*dtr
    temp3(itu,j)=temp3(itl,j)
    temp4(itl,j)=(temp2(itl,j)-temp1(itl,j))*vptb(itl,lr_)*cint2(j) &
      *cynt2(itl,l_)*one_
    temp4(itu,j)=temp4(itl,j)
    sumleft=sumleft+2.*temp4(itl,j)
    sumright=sumright+2.*temp3(itl,j)
  end do
  error=(sumleft-sumright)/xlndn(k,lr_)
  if (iactst == "abort") then
    if (error > 1.e-8) call run_error('exsweept','iactst="abort": the error of the solution is '// &
      txt(error)//', above 1.e-8')
  endif
  return
end subroutine exsweept

end module exsweept_mod
