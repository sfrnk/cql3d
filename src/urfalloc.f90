module urfalloc_mod
  implicit none
  private
  public :: urfalloc

contains

subroutine urfalloc
!     Arrays for the RF modules. For ray elements: (nrayelts,nrayn,mrfn).
  use input_m
  use mesh_m
  use urf_m
  integer :: ir, krf
  allocate(urfb(iy,jx,lrz,mrfn),urfc(iy,jx,lrz,mrfn))
  call clear(urfb,size(urfb,kind=8))
  call clear(urfc,size(urfc,kind=8))
  allocate(cosmz(iy,lz,lrzmax),sx(jx),source=0.d0)
  if (urfdmp == "secondd") then
    allocate(g_(0:iyp1,0:jxp1,ngen,lrors),source=0.d0)
    allocate(nurfavg(lrors,ngen),source=-1)
  endif
  allocate(urftmp(2*nrayelts*nrayn),source=0.d0)
  call newray(urfpwrc)
  call newray(urfpwrl)
  call newray(delpwr)
  call newray(fluxn)
  call newray(seikon)
  call newray(spsi)
  call newray(sdpwr)
  call newray(sbtot)
  call newray(sene)
  call newray(salphac)
  call newray(salphal)
  call newray(ws)
  call newray(wr)
  call newray(wz)
  call newray(wnpar)
  call newray(wdnpar)
  call newray(wnper)
  call newray(wphi)
  allocate(cwexde(nrayelts,nrayn,mrfn),cweyde(nrayelts,nrayn,mrfn),cwezde(nrayelts,nrayn,mrfn))
  !$omp parallel do private(ir,krf) schedule(static) collapse(2)
  do krf=1,mrfn
    do ir=1,nrayn
      cwexde(:,ir,krf)=0.d0
      cweyde(:,ir,krf)=0.d0
      cwezde(:,ir,krf)=0.d0
    enddo
  enddo
  !$omp end parallel do
end subroutine urfalloc

subroutine newray(a)
  use param_m, only: dp
  use urf_m
  real(dp), allocatable, intent(out) :: a(:,:,:)
  allocate(a(nrayelts,nrayn,mrfn))
  call clear(a,size(a,kind=8))
end subroutine newray

subroutine clear(a,na)
!     Set a to 0, with all threads: these arrays can be very large
  use param_m, only: dp, i8
  integer(i8), intent(in) :: na
  real(dp), intent(out) :: a(na)
  integer(i8) :: i
  !$omp parallel do private(i) schedule(static)
  do i=1,na
    a(i)=0.d0
  enddo
  !$omp end parallel do
end subroutine clear

end module urfalloc_mod
