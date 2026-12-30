module urfdampa_mod
  use urfelem_mod, only: elength
  implicit none
  private
  public :: urfdampa

contains

subroutine urfdampa
!     Collisional damping (iurfcoll="enabled"), and the additional linear
!     damping from the ray file (iurfl /= "disabled"), as the fraction of the
!     power which each ray element takes: urfpwrc and urfpwrl, for the
!     first mode of each wave type. Called once after the rays are read.
  use input_m
  use threads_m
  use timers_m
  use urf_m
  integer :: iray, is, krf, ktype
  !$omp parallel private(iray,is,krf,ktype)
  call tmr_start(kt_urfread)
  do ktype=1,mrf
    krf=irfn(ktype)
    !$omp do schedule(dynamic,1)
    do iray=1,nray(krf)
      if (iurfcoll(ktype) == "enabled") then
        do is=1,nrayelt(iray,krf)
          urfpwrc(is,iray,krf)=1.d0-exp(-salphac(is,iray,krf)*elength(is,iray,krf))
        enddo
      endif
      if (iurfl(ktype) /= "disabled") then !"enabled" or "split"
        do is=1,nrayelt(iray,krf)
          urfpwrl(is,iray,krf)=1.d0-exp(-salphal(is,iray,krf)*elength(is,iray,krf))
        enddo
      endif
    enddo
    !$omp end do
  enddo
  call threads_wait
  call tmr_stop(kt_urfread)
  !$omp end parallel
end subroutine urfdampa

end module urfdampa_mod
