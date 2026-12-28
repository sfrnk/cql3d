! Radial transport.
module trans_m
  use param_m
  implicit none

  real(dp) :: dttr, dtreff, drrt(ngena), drt(ngena)
  integer :: n_d_rr

  !..............................................................
  !     Set up pointers to allocatable arrays for transport model.
  !     Space allocated in subroutine tdtraloc
  !..............................................................

  real(dp), allocatable :: frn_2(:,:,:,:), frn_1(:,:,:,:), frn(:,:,:,:), &
    fvn_1(:,:,:,:), fvn(:,:,:,:), dl(:,:,:,:), d_rr(:,:,:,:), d_r(:,:,:,:)

  real(dp), allocatable :: ryain_t(:,:)  !(njene,nbctime)
  real(dp), allocatable :: dbb2in_t(:,:)  !(njene,nbctime)  !(njene,nbctime)  !=(deltaB/B)^2 from data
  real(dp), allocatable :: dbb2(:)  !lrz  !(lrz) !=(deltaB/B)^2 at each time step

  ![2021-08] Added, For NIMROD coupling
  !(reading deltaB/B data and forming Drr(u,theta,r,t) coeff)
  !See subr. read_data_files()

  real(dp), allocatable :: f_lm(:,:,:), f_lp(:,:,:), f_up(:,:,:), f_vtor(:,:,:,:), &
    adv(:,:), dentarget(:), eg_(:,:,:), fg_(:,:,:)

  !     nobind="enabled": transport also at the trapped-passing boundary
  character(8) :: nobind

  !     Newton iteration for the pinch velocity in tdtravct
  real(dp) :: adv_norm(lrza), reden_norm(lrza)

  !     Newton iteration in tdtravct: values of the functions, and their number
  real(dp) :: newt_f(300)
  integer :: newt_n

  !     eg_, fg_: sweep over the radius in tdtrsweep
  !$omp threadprivate(eg_, fg_)
end module trans_m
