module tdtrmuy_mod
  use micgetr_mod, only: micgetr
  implicit none
  private
  public :: tdtrmuy

contains

subroutine tdtrmuy
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use plot_m
  use solver_m
  use param_m, only: dp
  integer :: i, iyhtr, iyhtrp, ksingul
  real(dp) :: hmu, hmufg, ram, top

!..............................................................
!     This routine sets up the template pitch angle mesh to be
!     emulated by the actual pitch angle meshes on all the
!     flux surfaces.
!..............................................................

  ipacktp=0   ! y() mesh pts around t-p bndry not removed and
              ! the v-space and transport y-meshes are the same.
              ! Other option is =3 giving number of points
              ! removed around each tp bndry.  This was the
              ! only option pre-070419.
  if (meshy == "free") return
  if (cqlpmod /= "enabled" .and. tfac >= 0.) then
    ipacktp=3
    iytr(lrors)=iy-2*ipacktp  !Setting up transport mesh with bins
                             !at and neighboring t-p bndry removed.
                             !Used in splitting algorithm for
                             !transp='enabled'.
  else  ! i.e., cqlpmod.eq."enabled" .and./.or. tfac.lt.0.
    ipacktp=0
    iytr(lrors)=iy
  endif

  iy_(lrors)=iy
  iymax=iy_(lrors)
  iyh_(lrors)=iy/2
  iyh=iyh_(lrors)
  yreset="disabled"

!..............................................................
!     Determine a normalized mu mesh if radial derivatives are to
!     be at constant perpendicular adiabatic invariant (mu).
!     Otherwise determine a theta mesh which will be the same
!     on all flux surfaces (except for the p/t region to be added in
!     subroutine tdtry).
!..............................................................

  top=pi*half
  iyhtr=iytr(lrors)/2
  iyhtrp=iyhtr+1

!     Note: mun might be redefined in subroutine wptrmuy

  mun(1)=0.
  hmu=top/iyhtr
  hmufg=abs(tfac)*hmu   ! ?? or abs(tfac) ??
  mun(2)=hmufg
  call micgetr(iyhtrp,top,hmufg,ram,ksingul)
  do i=3,iyhtr
    mun(i)=mun(i-1)+ram*(mun(i-1)-mun(i-2))
  end do

  if (meshy == "fixed_mu") then
    do i=2,iyhtr
      mun(i)=sin(mun(i))**2
    end do
  endif

  return
end subroutine tdtrmuy

end module tdtrmuy_mod
