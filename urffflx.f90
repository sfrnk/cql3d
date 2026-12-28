module urffflx_mod
  use bcast_mod, only: ibcast
  implicit none
  private
  public :: urffflx

contains

subroutine urffflx
  use param_m
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use urf_m
  use work_m
  use mpi_m
  integer :: i, icount_outside_er, icount_outside_ez, icount_outside_lim, iray, is, &
    krf, l, luf
  real(dp) :: apsi, rray, terp2, zray
  save
!
!..................................................................
!     Takes ray data from ray tracing codes and segregates
!     information by flux surface.
!     Three arrays are calculated:
!     -ncontrib(l) will hold the number of ray elements that contribute
!      to the diffusion coefficient for flux surface l, i.e., in vol(l).
!      lloc(is,iray,krf) is the index of the flux surface to which ray
!      element (is,iray,krf) contributes.  The counting is restricted
!      to wave types, and does not include harmonics.
!     -psiloc(,,) is the value of pol. flux psi associated with the
!      ray element;     krf is the index of the excitation mode.
!     -lloc(,,) is the radial mesh rho bin.
!     NOTE: psivalm(l) demarks the outer edge of the flux volume associated
!      with flux surface l (vol(l)).
!..................................................................

  do l=1,lrzmax
    tr2(l)=psimag-psivalm(l)
  end do

!..................................................................
!     According to the psi value determined for a particular ray element
!     assign it to a given flux surface.
!..................................................................

  call ibcast(ncontrib(1),0,lrzmax)
  icount_outside_lim=0 ! only for printout
  icount_outside_ez=0  ! only for printout
  icount_outside_er=0  ! only for printout
  do krf=1,mrf
    do iray=1,nray(irfn(krf))
      do is=lrayelt(iray,irfn(krf))+1,nrayelt(iray,irfn(krf))
        !-------------------------
        zray=wz(is,iray,irfn(krf))
        if(zray > ez(nnz))then
          !For a mirror machine: ray can get outside of zbox
          !which defines the border of ez() equilibrium grid
          ![so that zbox=ez(nnz)-ez(1)]
          if (icount_outside_ez == 0) then
            if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
              if (lserial) write(*,*)'urffflx: Ray elements outside of ez grid'
            endif
          endif
          icount_outside_ez=icount_outside_ez+1 !for a printout
          if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
            if (lserial) write(*,'(a,i4,2i7)') &
              'urffflx: zray>ez; iray,is,icount_outside_ez', &
                                 iray,is,icount_outside_ez
          endif
          ! Make an adjustment:
          zray=ez(nnz)
          !This correction is ok for a tokamak, too,
          !although not likely to happen.
        endif
        if(zray < ez(1))then
          if (icount_outside_ez == 0) then
            if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
              if (lserial) write(*,*)'urffflx: Ray elements outside of ez grid'
            endif
          endif
          icount_outside_ez=icount_outside_ez+1 !for a printout
          if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
            if (lserial) write(*,'(a,i4,2i7)') &
              'urffflx: zray<ez; iray,is,icount_outside_ez', &
                                 iray,is,icount_outside_ez
          endif
          ! Similarly, Make an adjustment:
          zray=ez(1)
        endif
        !-------------------------
        rray=wr(is,iray,irfn(krf))
        if(rray > er(nnr))then
          !For a mirror machine: ray can get outside of
          !er() equilibrium grid
          ![so that zbox=ez(nnz)-ez(1)]
          ! Make an adjustment:
          rray=er(nnr)
          !This correction is ok for a tokamak, too,
          !although not likely to happen.
        endif
        if(rray < er(1))then ! this cannot happen, but ok to add.
          ! Similarly, Make an adjustment:
          rray=er(1)
        endif
        !-------------------------
        psiloc(is,iray,irfn(krf))= terp2(rray,zray,nnr,er,nnz,ez, &
                                 epsi,epsirr,epsizz,epsirz,nnra,0,0)
        apsi=psimag-psiloc(is,iray,irfn(krf))
        l=luf(apsi,tr2(1),lrzmax)
!BH090602   Ray elements outside LCFS (rho=1 surface) will be attributed to lrzmax
        if (l > lrzmax) then
          if (icount_outside_lim == 0) then
            if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
              if (lserial) write(*,*)'urffflx: Ray elements outside of rho=1'
            endif
          endif
          icount_outside_lim=icount_outside_lim+1 !for a printout
          if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
            if (lserial) write(*,'(a,i4,2i7)') &
                'urffflx:l>lrzmax; iray,is,icount_outside_lim', &
                                   iray,is,icount_outside_lim
          endif
          l=lrzmax ! Adjusted
        endif
        lloc(is,iray,irfn(krf))=l
        ncontrib(l)=ncontrib(l)+1
      end do
    end do
  end do !  krf=1,mrf

!     Duplicate data for psiloc and lloc into multi-harmonic
!     related arrays.
  do krf=1,mrf
    if (nharms(krf) > 1) then
      do i=1,nharms(krf)-1
        do iray=1,nray(irfn(krf))
          do is=lrayelt(iray,irfn(krf))+1,nrayelt(iray,irfn(krf))
            psiloc(is,iray,irfn(krf)+i)=psiloc(is,iray,irfn(krf))
            lloc(is,iray,irfn(krf)+i)=lloc(is,iray,irfn(krf))
          end do
        end do
      end do
    endif
  end do !  krf=1,mrf

  return
end subroutine urffflx

end module urffflx_mod
