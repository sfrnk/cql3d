module sigalloc_mod
  use bcast_mod, only: bcast, ibcast
  implicit none
  private
  public :: sigalloc

contains

subroutine sigalloc
  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use sigma_m
  use mpi_m
  integer :: i, istat, lndumsg, lnln, lntab
!dir$ nobounds

!..................................................................
!     A check on allocations is sucessful entering then exiting
!     the subroutine.
!..................................................................
  if (lserial) write(*,*)'sigalloc:  Entering sigalloc'

  msig=0
  do i=1,6
    msig=msig+isigmas(i)
  end do

  jxis=(jx*(jx+1))/2
  mtab=mtaba

!.......................................................................
!     Allocate allocatable arrays for sigma-v modules
!.......................................................................

  lnln=jxis*(mmsv+1)*msig
  lntab=mtab

  lndumsg=lnln+lntab

  allocate(csv(jxis,0:mmsv,msig),STAT=istat)
  allocate(svtab(mtab),STAT=istat)
  allocate(tamm1(0:mmsv),STAT=istat)
  allocate(iind(jx),STAT=istat)
  call bcast(csv,zero,SIZE(csv))
  call bcast(svtab,zero,SIZE(svtab))
  call bcast(tamm1,zero,SIZE(tamm1))
  call ibcast(iind,0,SIZE(iind))

  !YuP[2021-03-18] Added more pointers over lrors FPE grid.
  !(Previously, these were statically dimensioned in the data modules).
  allocate(sigm(4,lrors),STAT=istat)
  allocate(sigf(4,lrors),STAT=istat)
  allocate(fuspwrv(4,lrors),STAT=istat)
  allocate(fuspwrm(4,lrors),STAT=istat)
  !YuP[2021-03-18] Need to check usage of these 4 arrays: change lr_ to l_ ?

  if (lserial) write(*,*)'sigalloc:  Leaving sigalloc'

  return
end subroutine sigalloc

end module sigalloc_mod
