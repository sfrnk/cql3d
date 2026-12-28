module urfbplt_mod
  use bcast_mod, only: bcast
  use pltcont_mod, only: pltcont
  implicit none
  private
  public :: urfbplt

contains

subroutine urfbplt
  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use mpi_m
  use plot_m
  use urf_m
  use work_m
  integer :: i, iiplt3d, itype, j, k, krf
  save

!..................................................................
!     plots rf urfb coefficient as a contour plot.
!..................................................................

  character(8) :: pltovlp

  real(sp) :: R40=0.
  real(sp) :: R410=10.,R411=11.,R412=12.,R413=13.

  data pltovlp /'enabled'/

  if (.not.lroot) return
! make plots on mpirank.eq.0 only

  if (noplots == "enabled1") return
  iiplt3d=-1
  do i=1,nplota
    if (n+1 == nplt3d(i)) iiplt3d=n !YuP[2020-10-02] was (n.eq.nplt3d(i))
  enddo
  !YuP/note: When subr.ufrbplt is called,
  !the time step is not advanced yet,
  !so if nstop=2, then n in (n.eq.nplt3d(i)) can only get to 1.
  !It means that if nplt3d(i) is set to nstop,
  !the condition n.eq.nplt3d(i) is never satisfied.
  !Changed (n.eq.nplt3d(i)) to (n+1.eq.nplt3d(i)).
  !YuP[2020-10-02]

  if (iiplt3d == -1) return
  if (mplot(l_) == "disabled") return
  if (urfmod == "disabled") return
  if (plturfb == "disabled") return

  if (pltovlp == "enabled".and. mrfn > 1) then

!       This do 560 loop was overlapping the modes on one plot.
    !YuP[2016] instead of overlapping contour plots,
    !sum them and then plot contours for the total
    !UrfB(all modes) at a given surface (and for each k-species).
    do k=1,ngen ! YuP[10-2016] scan general species: can be more than one
       !initialize for each species: one plot for each k
      call bcast(temp1(0,0),zero,iyjx2)  !temp1(0:iyp1,0:jxp1)
      do krf=1,mrfn
        if (nrfspecies(krfn(krf)) == k) then
          !sum-up modes for a given species only
          do j=1,jx
            do i=1,iy
              temp1(i,j)= temp1(i,j)+urfb(i,j,indxlr_,krf) ! YuP: new version: sum-up
            enddo
          enddo
        endif
      end do ! krf mode (usually = harmonic number)
      if( MAXVAL(temp1)-MINVAL(temp1) > 0.d0 ) then
        CALL PGPAGE ! new page for each k
        itype=4 ! means: plots are made for urfb
        call pltcont(k,1,'Contours of UrfB vs. v_parallel,v_perp', &
          itype) !YuP:summed-up
        write(t_,552)
        CALL PGMTXT('B',R410,R40,R40,t_)
        write(t_,553) lr_
        CALL PGMTXT('B',R411,R40,R40,t_)
        write(t_,692) MAXVAL(temp1) !YuP[10-2016] max value for this krf
        CALL PGMTXT('B',R412,R40,R40,t_)
        write(t_,693) k
        CALL PGMTXT('B',R413,R40,R40,t_)
      endif
    enddo ! k species

  endif

!     This do 680 loop plots the individual mode contributions:
  do k=1,ngen ! YuP[10-2016] scan general species
    do krf=1,mrfn
      do j=1,jx
        do i=1,iy
          temp1(i,j)=urfb(i,j,indxlr_,krf)
        enddo
      enddo
      if (nrfspecies(krfn(krf)) == k) then
        if( MAXVAL(temp1)-MINVAL(temp1) > 0.d0 ) then
          CALL PGPAGE ! opens new page for each krf-mode
          itype=4 ! means: plots are made for urfb
          call pltcont(k,1,'Contours of UrfB vs. v_parallel,v_perp', &
            itype)
          write(t_,690)
          CALL PGMTXT('B',R410,R40,R40,t_)
          ! write flux surface number and mode number;
          ! also harmonic number and species number (added YuP[10-2016])
          write(t_,691) lr_ ,krf,nharm(krf),k
          CALL PGMTXT('B',R411,R40,R40,t_)
          write(t_,692) MAXVAL(temp1) !YuP[10-2016] max value for this krf
          CALL PGMTXT('B',R412,R40,R40,t_)
        endif
      endif
    end do ! krf
  enddo ! k species

552 format("Contours of the rf (v,v) diffusion coefficient, urfb")
553 format(" Flux surface number",1x,i3,"; all modes")
690 format("Contours of the rf (v,v) diffusion coefficient, urfb")
691 format("Flux surf.N",i3,";  mode,nharm=",2i5,";  Species k=",i1)
692 format("Max value for this surface/mode:",e13.3)
693 format("Species k=",i1)
  return
end subroutine urfbplt

end module urfbplt_mod
