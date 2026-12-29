module eqonovrp_mod
  use eqflxavg_mod, only: eqflxavg
  use eqorbit_mod, only: eqorbit
  implicit none
  private
  public :: eqonovrp

contains

subroutine eqonovrp(epsicon_,onovrp1,onovrp2)
  use mesh_m
  use surf_m
  use equil_m
  use param_m, only: dp
  real(dp) :: epsicon_, onovrp1, onovrp2
  integer :: ipower, l
  real(dp) :: flxavgd_, onovrs, rstart, zstart

!..................................................................
!     This routine computes <1./R**2>, <1./R> for flux surface psival
!..................................................................

  if (eqorb == "enabled") then
    rstart=0.d0 ! OUTPUT, when kopt=1
    zstart=zmag ! OUTPUT, when kopt=1
    call eqorbit(1,epsicon_,rstart,zstart) ! kopt=1
    !YuP[2020-06-30] Added kopt=2, which allows tracing surface
    ! directly from point (rstart,zstart) when it is given in INPUT
    ! (in this case value of epsicon_ is not needed).
    ! For the original design, use kopt=1,
    ! which means: find the starting point from knowledge of epsicon_
    ! and zmag coordinate (stored in the data modules).
  endif
  do ipower=1,2
    do l=1,lorbit_
      tlorb1(l)=1./(solr_(l)**ipower)
    end do
    call eqflxavg(epsicon_,tlorb1,onovrs,flxavgd_)
    if (ipower == 1) onovrp1=onovrs
    if (ipower == 2) onovrp2=onovrs
  end do
  return
end subroutine eqonovrp

end module eqonovrp_mod
