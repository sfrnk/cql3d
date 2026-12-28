! Distribution functions f(i,j,k,l_): pitch angle, momentum, general species, surface.
module dist_m
  use param_m
  implicit none

  real(dp), allocatable :: f(:,:,:,:)  !f(0:iy+1,0:jx+1,ngen,lrors)
  real(dp), allocatable :: favg(:,:,:,:), fxsp(:,:,:,:), f_(:,:,:,:), f_aveth(:,:,:,:)
  real(dp), allocatable :: fh(:,:,:,:)  !(0:iy+1,0:jx+1,1,1:lrz)  ! used for ampfmod
  real(dp), allocatable :: fg(:,:,:,:)  !(0:iy+1,0:jx+1,1,1:lrz)  ! used for ampfmod
end module dist_m
