module sourc0_mod
  implicit none
  private
  public :: sourc0

contains

subroutine sourc0
  use input_m
  use mesh_m
  use surf_m
  use source_m
  use param_m, only: dp
  integer :: i, k
  real(dp) :: s, u
  save

!..................................................................
!     define source uniquely at v=0
!..................................................................

  do k=1,ngen
    s=0.
    u=0.
    do i=1,iy
      u=u+source(i,1,k,l_)*cynt2(i,l_)*vptb(i,lr_) !after[2022-02-11]
      s=s+cynt2(i,l_)*vptb(i,lr_)
    end do
    if(s > 0.d0)then !YuP[2020-10-19] added checking s>0
      do i=1,iy
        source(i,1,k,l_)=u/s !after[2022-02-11]
      enddo
    endif
  end do
  return
end subroutine sourc0

end module sourc0_mod
