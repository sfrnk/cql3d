module rdc_bplt_mod
  use bcast_mod, only: bcast
  use ownsurf_mod, only: own_swap
  use pltcont_mod, only: pltcont
  implicit none
  private
  public :: rdc_bplt

contains

subroutine rdc_bplt(krf)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use mpi_m
  use urf_m
  use work_m
  use param_m, only: sp
  integer :: krf
  integer :: i, itype, j
  save

!..................................................................
!     plots rf rdcb coefficient as a contour plot on cql3d grid.
!..................................................................

  character(8) :: pltvlhb
  character(8) :: pltovlp

  real(sp) :: R410=10.,R40=0.

  data pltvlhb /'enabled'/
  data pltovlp /'enabled'/

  if (noplots == "enabled1") return
  if (pltvlhb /= "enabled") return
  call own_swap(3)
  if (.not.lroot) return
! make plots on mpirank.eq.0 only

  call bcast(temp1(0,0),zero,iyjx2)  !temp1(0:iyp1,0:jxp1)

  if (lserial) write(*,*)'rdc_bplt(krf): mrfn =',mrfn,' krf=',krf

! $$   do 560 k=1,mrfn
  do j=1,jx
    do i=1,iy
      temp1(i,j)=rdcb(i,j,krf,l_)
    end do
  end do
  CALL PGPAGE
  itype=7 ! means: plots are made for rdcb
  call pltcont(nrdcspecies(krf),1, &
       'Contours of RdcB vs. v_parallel,v_perp',7)
  write(t_,552) lr_
552 format(" Flux surface number",i3,";   all modes, krf=",i2)
  CALL PGMTXT('B',R410,R40,R40,t_)
  call own_swap(4)

  return
end subroutine rdc_bplt

end module rdc_bplt_mod
