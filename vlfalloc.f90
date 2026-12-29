module vlfalloc_mod
  use bcast_mod, only: bcast, ccast, ibcast
  implicit none
  private
  public :: vlfalloc

contains

subroutine vlfalloc
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use urf_m
  use mpi_m
  use param_m, only: dp
  integer :: lni, lniylz, lnj, lnjj, lnurfdum
  complex(dp) :: czero
!dir$ nobounds

!..................................................................
!     A check on allocations is sucessful entering then exiting
!     the subroutine.
!..................................................................
  if (lserial) write(*,*)'vlfalloc:  Entering vlfalloc'

!.......................................................................
!     Called from subroutine vlfsetup
!     Allocate allocatable arrays for rf modules
!.......................................................................
  czero = (0.0,0.0)

  lniylz=iy*lz*lrzmax
  lnj=jx
  lni=iy
  lnjj=jjx

!...................................................................
!     Note three complex*16 arrays, cosz1, sinz1, sinz2 must be 2x longer
!     Same for cwexde,cweyde and cwezde.
!...................................................................

  lnurfdum=lniylz+8*lnj+(3*2+1)*lni+4*lnjj
  if (.not.allocated(cosmz)) allocate(cosmz(iy,lz,lrzmax))
  call bcast(cosmz,zero,SIZE(cosmz))
  if (.not.allocated(alfag)) allocate(alfag(jx))
  call bcast(alfag,zero,SIZE(alfag))
  if (.not.allocated(argmnt)) allocate(argmnt(jx))
  call bcast(argmnt,zero,SIZE(argmnt))
  if (.not.allocated(ilim1d)) allocate(ilim1d(jx))
  call ibcast(ilim1d,0,SIZE(ilim1d))
  if (.not.allocated(ilim2d)) allocate(ilim2d(jx))
  call ibcast(ilim2d,0,SIZE(ilim2d))
  if (.not.allocated(ilim1dd)) allocate(ilim1dd(jx))
  call ibcast(ilim1dd,0,SIZE(ilim1dd))
  if (.not.allocated(ilim2dd)) allocate(ilim2dd(jx))
  call ibcast(ilim2dd,0,SIZE(ilim2dd))
  if (.not.allocated(sx)) allocate(sx(jx))
  call bcast(sx,zero,SIZE(sx))
  if (.not.allocated(xmdx)) allocate(xmdx(jx))
  call bcast(xmdx,zero,SIZE(xmdx))
  if (.not.allocated(cosz1)) allocate(cosz1(iy))
  call ccast(cosz1,czero,SIZE(cosz1))
  if (.not.allocated(sinz1)) allocate(sinz1(iy))
  call ccast(sinz1,czero,SIZE(sinz1))
  if (.not.allocated(sinz2)) allocate(sinz2(iy))
  call ccast(sinz2,czero,SIZE(sinz2))
  if (.not.allocated(alfi)) allocate(alfi(iy))
  call bcast(alfi,zero,SIZE(alfi))
  if (.not.allocated(ilim1)) allocate(ilim1(jjx))
  call ibcast(ilim1,0,SIZE(ilim1))
  if (.not.allocated(ilim2)) allocate(ilim2(jjx))
  call ibcast(ilim2,0,SIZE(ilim2))
  if (.not.allocated(ifct1)) allocate(ifct1(jjx))
  call ibcast(ifct1,0,SIZE(ifct1))
  if (.not.allocated(ifct2)) allocate(ifct2(jjx))
  call ibcast(ifct2,0,SIZE(ifct2))

  if (lserial) write(*,*)'vlfalloc:  Leaving vlfalloc'

  return
end subroutine vlfalloc

end module vlfalloc_mod
