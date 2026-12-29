module tdnflxs_mod
  use error_m, only: run_error, txt
  implicit none
  private
  public :: tdnflxs

contains

subroutine tdnflxs(ll)
  use input_m
  use mesh_m
  use surf_m
  use threads_m
  integer :: ll
  integer :: iyy
!.......................................................................
!     This routine is used when the code jumps from calculations on
!     one flux surface to another. It sets a few mesh and time variables
!.......................................................................
!

!..................................................................
!     l_  defines the current spatial variable mesh label
!     (radial or parallel).
!     lr_ defines the effective index of the current flux surface.
!     ls_ defines the effective index of the current orbit along B.
!     lmdpln_ defines the orbit index of midplane (l_=lmdpln_)
!     on current lr_.
!     In CQL3D case, lmdpln_=radial_index; in CQLP, lmdpln_=1 for any ll
!..................................................................

!
  l_=ll
  lr_=lrindx(l_)
  indxlr_=indxlr(lr_)
  lmdpln_=lmdpln(indxlr_)
  ls_=lsindx(l_)
  indxls_=indxls(ls_)
  lown_=l_ >= l1own .and. l_ <= l2own
  lspas_=min(l_,nspas)
  lcof_=l_
  ldj_=l_
  lfxsp_=l_
  if (.not.lkeepc) lcof_=ithread()
  if (.not.lkeepdj) ldj_=ithread()
  if (.not.lkeepfx) lfxsp_=ithread()

  itl=itl_(l_)
  itu=itu_(l_)
  n=n_(l_)
  iyy=iy_(l_) !-YuP-101215: Don't use iy=; it is shared (input_m)
              ! Don't let overwrite the cqlinput value!
  iyh=iyh_(l_)
  iyjx=iyjx_(l_)
  timet=time_(l_)

!.......................................................................
!     check iy mesh
!.......................................................................

  if (n > 0) then
    if (iyh /= iyy/2) call run_error('tdnflxs','error in the program: iyh='//txt(iyh)// &
      ' is not iy/2, iy='//txt(iyy))
    if (itu /= iyy-itl+1) call run_error('tdnflxs','error in the program: itu is not iy-itl+1: '// &
      txt([itu,iyy,itl]))
  endif

  return
end subroutine tdnflxs

end module tdnflxs_mod
