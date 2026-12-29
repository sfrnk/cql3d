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
  integer :: i, lndumsg, lnln, lntab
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

  allocate(csv(jxis,0:mmsv,msig))
  allocate(svtab(mtab))
  allocate(tamm1(0:mmsv))
  allocate(iind(jx))
  call bcast(csv,zero,SIZE(csv))
  call bcast(svtab,zero,SIZE(svtab))
  call bcast(tamm1,zero,SIZE(tamm1))
  call ibcast(iind,0,SIZE(iind))

  ! These have the index lr_
  allocate(sigm(4,max(lrors,lrzmax)))
  allocate(sigf(4,max(lrors,lrzmax)))
  allocate(fuspwrv(4,max(lrors,lrzmax)))
  allocate(fuspwrm(4,max(lrors,lrzmax)))

  if (lserial) write(*,*)'sigalloc:  Leaving sigalloc'

  return
end subroutine sigalloc

end module sigalloc_mod
