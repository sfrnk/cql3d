module coefsyad_mod
  use synchrad_mod, only: synchrad
  implicit none
  private
  public :: coefsyad

contains

subroutine coefsyad(k)
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use fpcoef_m
  use work_m
  integer :: k
  integer :: i, j
  save

!..................................................................
!     Adds in contribution of synchrotron radiation to coefficients..
!..................................................................

  if (k /= kelecg .or. syncrad == "disabled") return
!     synca and syncd are for one surface, lsync, and do not change
!     during the run.
  if (lsync /= l_) then
    call synchrad
    lsync=l_
  endif
  do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
    do j=1,jx
      da(i,j)=da(i,j)+synca(i,j)
      dd(i,j)=dd(i,j)+syncd(i,j)
    end do
  end do
  return
end subroutine coefsyad

end module coefsyad_mod
