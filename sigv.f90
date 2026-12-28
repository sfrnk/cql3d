module sigv_mod
  use bcast_mod, only: bcast
  use sigalloc_mod, only: sigalloc
  use sigsetup_mod, only: sigsetup
  use sigv5d_mod, only: sigv5d
  use tdnflxs_mod, only: tdnflxs
  implicit none
  private
  public :: sigv

contains

subroutine sigv(icall)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use equil_m
  use mpi_m
  use threads_m
  use timers_m
  use sigma_m
  use param_m, only: dp
  integer :: i, knumb, ll

!..................................................................
!     sets up calls to sigma-v calculator
!..................................................................

  character(8) :: icall

  if (icall == "first") then
    call sigalloc
    call tmr_start(kt_sigsetup)
    call sigsetup
    call tmr_stop(kt_sigsetup)
!       return, if no nuclear fusion general species
    if (sigmamod == 'disabled') return
  endif

  call bcast(fuspwrvt,zero,4)
  call bcast(fuspwrmt,zero,4)
  call bcast(fuspwrv,zero,4*lrors)
  call bcast(fuspwrm,zero,4*lrors)
  call bcast(sigft,zero,4)
  call bcast(sigmt,zero,4)

  !$omp parallel private(i)
  call tmr_start(kt_fusion)
  !$omp do schedule(dynamic)
  do i=1,lrz
    if (mpi_worker(i) /= mpirank) cycle
    call tdnflxs(i)        !-> determine flux surface index lr_
!        Compute reaction rate of general species with self and others.
    call sigv5d
!        Compute reaction rates for "equivalent" maxwellians.
! YuP[06-2016] Why do we need to call this sub again?
! All cases of isigsgv1 are treated inside of sigv5d*.
! Commenting out:
  end do                  ! on i=1,lrz
  !$omp end do nowait
  call threads_wait
  call tmr_stop(kt_fusion)
  !$omp end parallel

!     Every rank gets the results of the others
  do i=1,lrz
    ll=lrindx(i)
    call mpi_share_r(fuspwrv(1,ll),4,mpi_worker(i))
    call mpi_share_r(fuspwrm(1,ll),4,mpi_worker(i))
    call mpi_share_r(sigf(1,ll),4,mpi_worker(i))
    call mpi_share_r(sigm(1,ll),4,mpi_worker(i))
  enddo

!
!         Four fusion reactions are treated (see cqlinput_help)
!         fuspwrv = fusion power density (from general species)
!         fuspwrm = fusion power density (Maxwellian with same density
!                                         energy as the gen. species)
  do ll=1,lrz
    call tdnflxs(ll)
    do knumb=1,4
      fuspwrvt(knumb)=fuspwrvt(knumb) &
        +fuspwrv(knumb,lr_)*dvol(lr_)
      fuspwrmt(knumb)=fuspwrmt(knumb) &
        +fuspwrm(knumb,lr_)*dvol(lr_)
      sigft(knumb)=sigft(knumb) &
        +sigf(knumb,lr_)*dvol(lr_)
      sigmt(knumb)=sigmt(knumb) &
        +sigm(knumb,lr_)*dvol(lr_)
    end do
  enddo ! ll

!     Store time dependent data. nch has been set by ntdstore.
  if (n == nchec*(n/nchec)) then
    do knumb=1,4
      sigftt(nch(1),knumb)=sigft(knumb)
      sigmtt(nch(1),knumb)=sigmt(knumb)
    end do
  endif

  return
end subroutine sigv

end module sigv_mod
