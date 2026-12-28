! Partially ionized impurities.
module impur_m
  use param_m
  implicit none

  !--------------------------------------------------------------------
  !YuP[2019-07-29] For gscreen(p) function (of normalized momentum p)
  !that describes the effect of partially screened ions
  !on enhanced scattering of electrons (fast electrons can "probe"
  !the inner structure of a partially ionized ion).
  !See Hesslow et al, JPP-2018,vol.84, Eq.(2.25).
  !Also, for hbethe(p) function that describes the slowing down
  !of free electron on bound electrons in partially ionized ion
  !or neutral atom.
  !The arrays are allocated and set in subr. set_gscreen_hesslow.
  ! They are only needed when gamafac.eq."hesslow" .and. kelecg.eq.1.
  ! At present, it is set for one ion type (imp_type),
  ! but it could be generalized in future.
  integer :: nstates  ! save into comm.h
  real(dp), allocatable :: a_imp(:)  ! (0:nstates)
  real(dp), allocatable :: bnumb_imp(:)  ! (0:nstates) !Could be set as integer?
  real(dp), allocatable :: excit_enrgy(:)  ! (0:nstates)
  real(dp), allocatable :: gscreen(:,:), hbethe(:,:)  ! (0:nstates,1:jx)
  real(dp), allocatable :: fz(:)  ! (0:nstates)
  real(dp), allocatable :: temp_imp(:,:)  ! (0:nstates,1:lrz)
  real(dp), allocatable :: dens_imp(:,:)  ! (0:nstates,1:lrz)  ! found by ADCDO or ADPAK
  real(dp) :: fmass_imp, dens_imp_allstates(lrza), dmpellet_dvol_sum(lrza)
end module impur_m
