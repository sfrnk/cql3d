!
!
subroutine sigv(icall)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use equil_m
  use mpi_m
  use sigma_m
  use param_m, only: dp
  implicit none
  integer :: i, knumb, ll, mpil_, mpisz, mpitag

!..................................................................
!     sets up calls to sigma-v calculator
!..................................................................

  character(8) :: icall
  real(dp) :: buff(16) ! local buffer array for mpi

  if (icall == "first") then
    call sigalloc
    call sigsetup
!       return, if no nuclear fusion general species
    if (sigmamod == 'disabled') return
  endif

  call bcast(fuspwrvt,zero,4)
  call bcast(fuspwrmt,zero,4)
  call bcast(fuspwrv,zero,4*lrors)
  call bcast(fuspwrm,zero,4*lrors)
  call bcast(sigft,zero,4)
  call bcast(sigmt,zero,4)

  do i=1,lrz           ! keep index 'i' - used by mpiworker_i below
!MPIINSERT_MPIWORKER_I
!MPIINSERT_IF_RANK_EQ_MPIWORKER
    call tdnflxs(i)        !-> determine flux surface index lr_
!        Compute reaction rate of general species with self and others.
    call sigv5d
!        Compute reaction rates for "equivalent" maxwellians.
! YuP[06-2016] Why do we need to call this sub again?
! All cases of isigsgv1 are treated inside of sigv5d*.
! Commenting out:
!MPIINSERT_ENDIF_RANK
!MPIINSERT_RECV_FUS
!MPIINSERT_SEND_FUS
  end do                  ! on i=1,lrz

!MPIINSERT_BARRIER
!MPIINSERT_BCAST_FUS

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
end
