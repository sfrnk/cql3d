module tdtrvsou_mod
  use bsl_mod, only: bsl
  use bsu_mod, only: bsu
  use diagentr_mod, only: gfi
  use tdtrvtor3_mod, only: tdtrvtor3
  implicit none
  private
  public :: tdtrvsou

contains

subroutine tdtrvsou(k)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use cqlp_m
  use dist_m
  use fpcoef_m
  use source_m
  use trans_m
  use work_m
  use param_m, only: dp
  integer :: k
  integer :: i, ii, j
  real(dp) :: fpithta

!..............................................................
!     compute source term, due to velocity operator evaluated on
!     f_n+1/2, needed for the transport equation solved with ADI.
!
!     For up/down symmetry cases, also compute the value of f
!     at l_=1 and ls (if sbdry.ne."periodic")
!..............................................................

  include 'advnce.h'
  fpithta(i,j)=f(i+1,j,k,l_)*(1.-dithta(i,j,l_)) + &
               f(i  ,j,k,l_)*dithta(i,j,l_)
!.......................................................................

!     include cthta in vsou at n=nontran-1/2

!.......................................................................
!l    1. Compute velsou for main mesh points
!.......................................................................

  do i=1,iy_(l_) !YuP[2021-03-08] was iy
    !Note that for meshy="fixed_mu" iy_(l_) can be less than iy
    !But don't use iy=iy_(l_) here! It will overwrite iy,
    !which is the namelist value, and iy is used to set dimensions
    !of many arrays.
    if ((i == itl.or.i == itu) .and. cqlpmod /= "enabled") cycle
!%OS  should be j=2,jx-1? may depend on lbdry
    do j=2,jx-1
      velsou(i,j,k,l_)=qz(j)*(gfi(i,j,k)-gfi(i,j-1,k))+ &
        ry(i,j)*(hfi(i,j)-hfi(i-1,j))+ &
        vptb(i,lr_)*(cah(i,j)*f(i,j,k,l_)+so(i,j))+ &
        cthta(i,j)*(fpithta(i,j)-fpithta(i-1,j))
    end do
    if (cqlpmod == "enabled" .and. updown == "symmetry" .and. &
      sbdry /= "periodic") then
      if (l_ <= 2) then
        do j=2,jx-1
          fedge(i,j,k,l_)=-dszp5(1)/vnorm/x(j)/coss(i,l_)* &
            cthta(i,j)*(fpithta(i,j)-fpithta(i-1,j))
        end do
      else if (l_ >= lrors-1) then
        do j=2,jx-1
          fedge(i,j,k,l_-lrors+4)=-dszm5(ls)/vnorm/x(j)/ &
            coss(i,l_)*cthta(i,j)*(fpithta(i,j)-fpithta(i-1,j))
        end do
      endif
    endif
  end do

!..................................................................
!l    2. Compute velsou at pass/trapped boundary
!..................................................................

  if (cqlpmod /= "enabled") then
    do j=1,jx
      velsou(itl,j,k,l_)=qz(j)*(gfi(itl,j,k)-gfi(itl,j-1,k))+ &
        r2y(j)*(-hfi(itl-1,j)+2.*hfi(itl,j)+hfi(itu,j))+ &
        vptb(itl,lr_)*(cah(itl,j)*f(itl,j,k,l_)+so(itl,j)) !CQL3D only
    end do
  endif

!..................................................................
!l    2.1 Symmetry about pi/2. in trapped region.
!..................................................................

  if (symtrap == "enabled") then
    do i= iyh_(l_)+1,itu
      ii= iy_(l_)+1-i !YuP[2021-03-08]  iy-->iy_(l_), iyh-->iyh_(l_)
      do j=1,jx
        velsou(i,j,k,l_)=velsou(ii,j,k,l_)
      end do
    end do
  endif

!.......................................................................
!l    3. Interpolate on radial velocity mesh, keeping integral of velsou
!l    over velocity conserved (for radial transport case)
!.......................................................................

  if (cqlpmod /= "enabled") &
    call tdtrvtor3(velsou(0,0,1,1),velsou(0,0,1,1),cynt2,cynt2_,2,k)

  return
end subroutine tdtrvsou

end module tdtrvsou_mod
