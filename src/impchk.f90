module impchk_mod
  use bcast_mod, only: bcast
  use bsl_mod, only: bsl
  use bsu_mod, only: bsu
  use diagentr_mod, only: gfi
  use error_m, only: run_error, txt
  implicit none
  private
  public :: impchk

contains

subroutine impchk(k)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use dist_m
  use fpcoef_m
  use solver_m
  use source_m
  use trans_m
  use work_m
  use param_m, only: dp
  integer :: k
  integer :: i, idumy, ii, int, j
  real(dp) :: error, fpithta, sumleft, sumright, zerabs, zsumi3, zsumi4

!..................................................................
!     This routine computes the density gain (from dF/dt) and compares i
!     locally to the density gain from the r.h.s. of the F.P. equation.
!     sumleft and sumright are the integrated totals. error is the
!     normalized difference and should be as close to roundoff as
!     possible.
!..................................................................

  include 'advnce.h'
  real(dp) :: zermx(51), zsumj3(iymax), zsumj4(iymax)
  integer :: imx(51), jmx(51)
  !YuP[2021-03-11] Renamed iy-->iymax in declarations, just in case.
  real(dp) :: zdiffj(iymax),zdiffi(jx)
  real(dp) :: zdns(lrors)  !local (not really needed)
  fpithta(i,j)=f(i+1,j,k,l_)*(1.-dithta(i,j,l_)) + &
    f(i  ,j,k,l_)*dithta(i,j,l_)

!.......................................................................

  sumleft=0.
  sumright=0.
  call bcast(tam1,zero,jx)
  zdns(l_)=0.0

!..................................................................
!     temp3 contains the r.h.s. and temp4 the l.h.s.
!..................................................................

  do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
    if ((i == itl .or. i == itu) .and. cqlpmod /= "enabled")cycle
    do j=2,jx-1
      temp4(i,j)=(f(i,j,k,l_)-f_(i,j,k,l_)) &
        *vptb(i,lr_)*cynt2(i,l_)*cint2(j) &
        *one_
      temp3(i,j)=gfi(i,j,k)*qz(j)
      temp3(i,j)=temp3(i,j)-gfi(i,j-1,k)*qz(j)
      temp3(i,j)=temp3(i,j)+(hfi(i,j)-hfi(i-1,j))*ry(i,j)
      temp3(i,j)=(temp3(i,j)+vptb(i,lr_) &
        *(cah(i,j)*f(i,j,k,l_)+so(i,j))+spasou(i,j,k,lspas_)+ &
        cthta(i,j)*(fpithta(i,j)-fpithta(i-1,j)) ) &
        *cynt2(i,l_)*cint2(j)*one_
      temp3(i,j)=temp3(i,j)*dtreff
      sumleft=sumleft+temp4(i,j)
      sumright=sumright+temp3(i,j)
      temp5(i,j)=gfi(i,j,k)
      temp6(i,j)=hfi(i,j)
      temp1(i,j)=qz(j)*(gfi(i,j,k)-gfi(i,j-1,k))
      temp2(i,j)=ry(i,j)*(hfi(i,j)-hfi(i-1,j))
      zdns(l_)=zdns(l_)+temp3(i,j)/dtreff- &
        vptb(i,lr_)*spasou(i,j,k,lspas_)*cynt2(i,l_)*cint2(j)
    end do
  end do

!..................................................................
!     Pass/trapped boundary
!..................................................................

  if (cqlpmod == "enabled") go to 50

!%OS  should be j=1,jx? may depend on lbdry
  do j=2,jx-1
    temp4(itl,j)=(f(itl,j,k,l_)-f_(itl,j,k,l_)) &
      *vptb(itl,lr_)*cynt2(itl,l_) &
      *cint2(j)*one_
    temp4(itu,j)=temp4(itl,j)
    temp3(itl,j)=gfi(itl,j,k)*qz(j)
    temp3(itl,j)=temp3(itl,j)-gfi(itl,j-1,k)*qz(j)
    temp3(itl,j)= &
      temp3(itl,j)-r2y(j)*(hfi(itl-1,j)-2.*hfi(itl,j)-hfi(itu,j))
    temp3(itl,j)=temp3(itl,j)+(cah(itl,j)*f(itl,j,k,l_) &
      +so(itl,j))*vptb(itl,lr_) + spasou(itl,j,k,lspas_)
    temp3(itl,j)=temp3(itl,j)*dtreff*cint2(j)*cynt2(itl,l_) &
      *one_
    temp3(itu,j)=temp3(itl,j)
    sumleft=sumleft+2.*temp4(itl,j)
    sumright=sumright+temp3(itl,j)*2.
    temp5(itl,j)=gfi(itl,j,k)
    temp5(itu,j)=gfi(itu,j,k)
    temp6(itl,j)=hfi(itl,j)
    temp6(itu,j)=hfi(itu,j)
  end do

50 continue

!     compute highest errors
  do ii=1,10
    zermx(ii) = 0.0
  end do
!
  do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
    zsumj3(i) = 0.0
    zsumj4(i) = 0.0
    do j=1,jx
      zsumj3(i) = zsumj3(i) + temp3(i,j)
      zsumj4(i) = zsumj4(i) + temp4(i,j)
      zerabs = abs(temp3(i,j)-temp4(i,j))
      if (zerabs <= zermx(10)) cycle
      if (zerabs > zermx(1)) then
        do ii=9,1,-1
          zermx(ii+1) = zermx(ii)
          imx(ii+1) = imx(ii)
          jmx(ii+1) = jmx(ii)
        end do
        zermx(1) = zerabs
        imx(1) = i
        jmx(1) = j
        cycle
      endif
      do int=9,1,-1
        if (zerabs <= zermx(int) .and. zerabs > zermx(int+1)) &
          then
          do ii=9,int+1,-1
            zermx(ii+1) = zermx(ii)
            imx(ii+1) = imx(ii)
            jmx(ii+1) = jmx(ii)
          end do
          zermx(int+1) = zerabs
          imx(int+1) = i
          jmx(int+1) = j
          go to 110
        endif
      end do
110   continue
    end do
    zdiffj(i) = zsumj4(i)-zsumj3(i)
  end do
  do j=1,jx
    zsumi3 = 0.0
    zsumi4 = 0.0
    do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
      zsumi3 = zsumi3 + temp3(i,j)
      zsumi4 = zsumi4 + temp4(i,j)
    end do
    zdiffi(j) = zsumi4-zsumi3
  end do
!
!..................................................................
!     Symmetry about pi/2. in trapped region.
!..................................................................

  if (symtrap == "enabled") then
    do i=iyh+1,itu
      ii=iy_(l_)+1-i  !iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
      do j=1,jx
        temp3(i,j)=temp3(ii,j)
      end do
    end do
  endif

!..................................................................
!     Compute the normalized error.
!..................................................................

  error=(sumleft-sumright)/xlndn(k,lr_)
  if (iactst == "abort") then
    if (error > 1.e-8) call run_error('impchk','iactst="abort": the error of the solution is '// &
      txt(error)//', above 1.e-8')
  endif

  if (l_ == lrors) then
    idumy=0
999 continue
  endif
  return
end subroutine impchk

end module impchk_mod
