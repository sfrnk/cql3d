module coefegad_mod
  use lossegy_mod, only: lossegy
  implicit none
  private
  public :: coefegad

contains

subroutine coefegad(k)
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use source_m
  use work_m
  integer :: k
  integer :: i, j
  save

!..................................................................
!     Adds in coefficient of energy loss term to fp coefficients.
!..................................................................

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
end subroutine coefegad

end module coefegad_mod
