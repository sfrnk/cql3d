module tdtrcon_mod
  use tdtrflx_mod, only: tdtrflx
  implicit none
  private
  public :: tdtrcon

contains

subroutine tdtrcon
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use equil_m
  use param_m, only: dp
  integer :: ilr, k, l
  real(dp) :: sgainr, total_reden, total_xlnd
  save
!..............................................................
!     Compute conservation constant.
!..............................................................
  data sgainr /0.0/
! jakub urban 110708: commented out for g95 compiler
! the above blanket save statement should do the job

!..............................................................
!     Compute original number of particles in tokamak.
!..............................................................
  if (n == 1) then
    total0=0.
    do l=1,lrz
      ilr=lrindx(l)
      total0=xlndn0(ilr)/zmaxpsi(ilr)*dvol(ilr)+total0
    end do
  endif

!..............................................................
!     Compute total number of particles in device now.
!...............................................................

  total_xlnd=0.
  total_reden=0.d0
  do l=1,lrz
    ilr=lrindx(l)
    do k=1,ngen
      total_xlnd=  xlndn(k,ilr)/zmaxpsi(ilr)*dvol(ilr)+total_xlnd ! ZOW
      total_reden= reden(k,ilr)*dvol(ilr) +total_reden ! for test
    end do
  end do

!................................................................
!     Call routine to compute number of particles lost at limiter
!     this time step.
  if(transp == 'enabled') then
    call tdtrflx
    sgainr=sgainr+flxout
  endif
!................................................................
  ! Comparing to original Nptcls:
  conserv=(total_xlnd-total0-sgainr)/total0
  return
end subroutine tdtrcon

end module tdtrcon_mod
