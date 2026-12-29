module coeffpad_mod
  implicit none
  private
  public :: coeffpad

contains

subroutine coeffpad(k)
  use input_m
  use mesh_m
  use surf_m
  use fpcoef_m
  use work_m
  use param_m, only: dp
  integer :: k
  integer :: i, j
  real(dp) :: scatfrac_j

!..................................................................
!     This routine adds in the collisional contribution to the
!     coefficients employed in time advancement..
!     scatfrac=0. disables pitch angle scattering (along with
!       mx=0, see cqlinput_help. scatfrac=1. by default).
!..................................................................

  do j=1,jx
    scatfrac_j=scatfrac ! Or uncomment these lines:
    do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
      da(i,j)=da(i,j)+cal(i,j,k,lcof_)
      db(i,j)=db(i,j)+cbl(i,j,k,lcof_)
      dc(i,j)=dc(i,j)+scatfrac_j*ccl(i,j,k,lcof_)
      dd(i,j)=dd(i,j)+scatfrac_j*cdl(i,j,k,lcof_) !YuP[2019-11-18] Added scatfrac
      de(i,j)=de(i,j)+scatfrac_j*cel(i,j,k,lcof_)
      df(i,j)=df(i,j)+scatfrac_j*cfl(i,j,k,lcof_)
    end do
  end do

  return
end subroutine coeffpad

end module coeffpad_mod
