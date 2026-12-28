module soup0_mod
  implicit none
  private
  public :: soup0

contains

subroutine soup0(l)
  use input_m
  use mesh_m
  use surf_m
  use source_m
  use work_m
  use param_m, only: dp
  integer :: j, kk, m
  real(dp) :: st1_, st2_
  integer :: l !INPUT
     !soup0(l) defines sovt(j,kk,m,lr_) array,
     !based on xem1,2(*,lr) input for src localization in energy
     !Presently xem1, xem2 do not depend on l index along field line,
     !but maybe in future - they will, so added l index to soup0(l)
  save

!AYP201124 change the calculation of tam1 since xem1 and xem2 can be zero
! I am not sure what physics meaning is for tam1 and sovt
! However it should work for small xem2 and sovt->0
  if (soucoord == "cart") return
  do kk=1,ngen
    do m=1,nso
      do j=1,jx
!AYP201124 Replacing	    tam1(j)=-(x(j)-xem1(kk,m,lr_))**2/xem2(kk,m,lr_)
        st1_=x(j)-xem1(kk,m,lr_)
        st2_=-(st1_*st1_)
        st1_=xem2(kk,m,lr_)
        if(dabs(st1_) < 1.d-177) then
          tam1(j)=st2_/1.d-177
          sovt(j,kk,m,lr_)=dexp(tam1(j))
        else
          tam1(j)=st2_/st1_
          sovt(j,kk,m,lr_)=dexp(tam1(j))
        endif
      end do
    end do
  end do
  return
end subroutine soup0

end module soup0_mod
