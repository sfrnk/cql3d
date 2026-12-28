module tdtransp_mod
  use tdtravct_mod, only: tdtravct
  use tdtrchk_mod, only: tdtrchk
  use tdtrsweep_mod, only: tdtrsweep
  use tdtrrtov2_mod, only: tdtrrtov2
  use tdtrrtov_mod, only: tdtrrtov
  use tdtrsym_mod, only: tdtrsym
  use tdtrvtor2_mod, only: tdtrvtor2
  use tdtrvtor_mod, only: tdtrvtor
  use tdtrwtl_mod, only: tdtrwtl
  implicit none
  private
  public :: tdtransp

contains

subroutine tdtransp
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use dist_m
  use equil_m
  use source_m
  use trans_m
  use work_m
  use param_m, only: dp
  integer :: i, k, kprofile, l
  real(dp) :: zs, zt
!..............................................................
!     Time advancement splitting step for radial transport.
!..............................................................
  nobind="disabled"
!.......................................................................
  call dcopy(iyjx2*ngen*lrors,f(0,0,1,1),1,fvn(0,0,1,1),1)
!..............................................................
!     The velocity split for this time step is done and we assume
!     that the results of this split resides in fvn(i,j,k,l) and
!     that this is defined on the velocity or complete mesh. Since
!     the tranport equation is not advanced in the vicinity of the
!     pass/trapped boundary we first interpolate onto a new mesh
!     that that does not include these mesh points, and this is
!     accomplished in a density conserving manner.
!..............................................................
  if (nonadi == 6) then
    call tdtrvtor2(fvn(0,0,1,1),frn(0,0,1,1),vpint,vpint_,1)
  else
    call tdtrvtor(fvn,frn)
  endif
!..............................................................
!     Generate advection coefficients - then determine the
!     Chang-Cooper weights (radial direction).
!     Presently only set up for 1 general species,
!       except for pinch.eq."disabled" (adv()=0.).
!..............................................................
  kprofile=kelecm
  if (niong /= 0) kprofile=kionm(1)
  if (colmodl == 0) kprofile=1
  call tdtravct(frn,kprofile,1)  !No-op if pinch="disabled"
  call tdtrwtl
!..............................................................
!     Keep a copy for accuracy check later...
!..............................................................
  call dcopy(iyjx2*ngen*(lrors+1),frn,1,frn_2,1)
!..............................................................
!     Solve for frn after the time step.
!..............................................................
  call tdtrsweep

  call tdtrchk

  if (nobind == "enabled") then
    call tdtrsym
  endif
!.................................................................
!     Redefine frn at v=0 so it is unique.
!.................................................................
  if (nonadi /= 3) then
    do k=1,ngen
      do l=1,lrors
        zs=0.
        zt=0.
        do i=1,iytr(l)
          zs=zs+vpint_(idx(i,l),lrindx(l))
          zt=zt+vpint_(idx(i,l),lrindx(l))*frn(idx(i,l),1,k,l)
        end do
        do i=1,iytr(l)
          frn(idx(i,l),1,k,l)=zt/zs
        end do
      end do
    end do
  endif
!......................................................................
!     The distribution frn is currently defined on the transport
!     mesh - interpolate onto the velocity mesh, returning it in frn.
!......................................................................
  if (nonadi == 6) then
    call tdtrrtov2(frn(0,0,1,1),frn(0,0,1,1),vpint,vpint_,1)
  else
    call tdtrrtov(frn)
  endif
  return
end subroutine tdtransp

end module tdtransp_mod
