module vlhbplt_mod
  use bcast_mod, only: bcast
  use pltcont_mod, only: pltcont
  implicit none
  private
  public :: vlhbplt

contains

subroutine vlhbplt
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use mpi_m
  use urf_m
  use work_m
  use param_m, only: dp, sp
  integer :: i, itype, j, k
  real(dp) :: rovr0, vmax, vmin, vpar11dv, vpar21dv, vpmax, vpmin, xvpr

!..................................................................
!     plots rf cqlb coefficient as a contour plot.
!..................................................................

  character(8) :: pltvlhb
  character(8) :: pltovlp
  real(sp) :: R47=7.,R48=8.,R49=9.,R40=0.,R410=10.,R411=11.

  save pltvlhb,pltovlp
  data pltvlhb /'enabled'/
  data pltovlp /'enabled'/

  if (.not.lroot) return
! make plots on mpirank.eq.0 only

  if (noplots == "enabled1") return
  if (pltvlhb /= "enabled") return
  if (pltovlp == "enabled".and. mrfn > 1) then
    call bcast(temp1(0,0),zero,iyjx2)  !temp1(0:iyp1,0:jxp1)

    do k=1,mrfn
      do j=1,jx
        do i=1,iy
          temp1(i,j)=cqlb(i,j,indxlr_,k)
        end do
      end do
      CALL PGPAGE
      itype=6 ! means: plots are made for vlhb
      call pltcont(1,1,'Contours of CqlB vs. v_parallel,v_perp', &
                   itype)
      write(t_,552) lr_
552   format(" Flux surface number",i3,";   all modes")
      CALL PGMTXT('B',R410,R40,R40,t_)

    end do

  endif

  do k=1,mrfn
!..................................................................
!     Compute vpar21/vte and vpar11/vte normalized velocities
!     Following vlh.f90
!..................................................................
    if (vprprop == "enabled") then
      xvpr=1.
    else
      xvpr=0.
    endif

!
!     determine the vparallel interval at R=R0
!
    vpmax=vparmax(k)*clight
    vpmin=vparmin(k)*clight
!
!     determine the vparallel range of nonzero D at outside
!     of flux surface.
!
    rovr0=(radmaj+xvpr*radmin*rovera(lr_))/radmaj
    vmin=vpmin*rovr0
    vmax=vpmax*rovr0

    vpar21dv=vmin/vth(1,lr_)
    vpar11dv=vmax/vth(1,lr_)

    do  j=1,jx
      do  i=1,iy
        temp1(i,j)=cqlb(i,j,indxlr_,k)
      enddo
    enddo

    CALL PGPAGE
    itype=6 ! means: plots are made for vlhb
    call pltcont(1,1,'Contours of CqlB vs. v_parallel,v_perp',itype)
    write(t_,660) lr_,k
    CALL PGMTXT('B',R410,R40,R40,t_)
    write(t_,661) vpar21dv,vpar11dv
    CALL PGMTXT('B',R411,R40,R40,t_)

  end do
660 format("Flux surface number",i3," mode=",i1)
661 format("vpar21/vth=",1pe15.7,"   vpar11/vth=",1pe15.7)

  return
end subroutine vlhbplt

end module vlhbplt_mod
