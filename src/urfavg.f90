module urfavg_mod
  implicit none
  private
  public :: urfavg

contains

subroutine urfavg(k,l)
!     g_: f averaged over the steps, for the damping with urfdmp="secondd". For species k
!     on surface l, once in each call of urfchief: urfwgt asks for it just before it needs
!     g_, which is then still in the cache.
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use urf_m
  use param_m, only: dp
  integer, intent(in) :: k, l
  integer :: i, j
  real(dp) :: alpha, alpha3

  if (nurfavg(l,k) == nurf) return
  nurfavg(l,k)=nurf

  alpha=1.
  if (n > 2) then
    alpha3=.35
    alpha=(1.-alpha3)/(nstop)*(n-3)+alpha3
    !YuP[2019-07-15] Bad idea - to make alpha dependent on nstop.
    !Then, in two test runs -
    ! one with nstop=10 and another with nstop=15 (example) -
    !the results will be different during first 10 steps already.
    ! This subr. is only needed for g_() below,
    ! which is only used for urfdmp='secondd'.
    ! Better not to use it, for now. So, better use urfdmp='firstd'
  endif

  !YuP[2019-07-15] In general, this subr.urfavg is not suitable
  ! for a restart run, because it requires averaging of f()
  ! over 3 time steps. So, if we want a restart run,
  ! we need to save data from those 3 time steps,
  ! or at least save the g_() function (set below) into *.nc file.
  ! So, in case of restart it is better to use urfdmp='firstd' ;
  ! then this subr. is not called.

  if (n == 3) g_(:,:,k,l)=f(:,:,k,l)
  do j=1,jx
    do i=1,iy
      g_(i,j,k,l)=alpha*f(i,j,k,l)+(1.-alpha)*g_(i,j,k,l)
    enddo
  enddo
end subroutine urfavg

end module urfavg_mod
