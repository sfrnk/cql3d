module tdtry_mod
  use error_m, only: run_error, txt
  implicit none
  private
  public :: tdtry

contains

subroutine tdtry
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use cqlp_m
  use diag_m
  use equil_m
  use plot_m
  use solver_m
  use param_m, only: dp
  integer :: i, iadd, ii, ilzhfs, it, iu, ix, iyy, mark
  real(dp) :: deltay1, deltay2, diff1, diff2, sinsq, ytop, zsntrp2

!.......................................................................
!     Called by micxinit, which is called repeatedly from tdinit with
!     ll=lrors,1,-1;  tdnflxs(ll).
!
!     This routine computes the y (pitch angle) mesh
!     from the normalized mesh determined in tdtrmuy or wptrmuy.
!     In general the y mesh will vary from flux surface to flux surface.
!.......................................................................

  if (eqsym == "none") then  !Only if eqmod.eq."enabled",
    ilzhfs=lz_bmax(lr_)
  else
    ilzhfs=lz
  endif
  if (cqlpmod == "enabled" .and. numclas == 1) ilzhfs=lz/2+1
  !YuP[2025-12-12] added cqlpmod.eq."enabled" in the above line

  if (cqlpmod /= "enabled") then
    zsntrp2=1./bbpsi(ilzhfs,lr_)
!BH070419 NOTE:  ipacktp now set in tdtrmuy, to coordinate with iytr.
!BH070419        Now can be 0 or 3 here, depending on tfac sign.
  else ! (cqlpmod.eq."enabled")
    zsntrp2=psis(l_)/bbpsi(ilzhfs,lr_)
!BH070419 NOTE:  ipacktp now set in tdtrmuy, to coordinate with iytr.
  endif
  thb(l_)=asin(sqrt(zsntrp2))
  iadd=0
  iu=0
  mark=0

!..............................................................
!     constant mu mesh first.
!..............................................................

  if (meshy == "fixed_mu") then
    do i=1,iymax/2
      if (cqlpmod /= "enabled") then
        sinsq=mun(i)*bmidplne(lr_)/bmidplne(lrzmax)
      else ! (cqlpmod.eq."enabled")
        sinsq=mun(i)*psis(l_)
      endif
      if (sinsq >= 1.) then
        if(mark == 0 .and. cqlpmod /= "enabled") then
          call run_error('tdtry','meshy="fixed_mu": too few pitch angles in the trapped region '// &
            'of surface '//txt(lr_)//'. Use a larger tfac')
        else
          it=i-1
          iyh_(l_)=it+ipacktp
          iyh=it+ipacktp
          go to 11 !-> exit i loop
        endif
      elseif (sinsq >= zsntrp2 .and. mark == 0) then
        if (cqlpmod /= "enabled") then
          if (sinsq == zsntrp2) call run_error('tdtry','the transport mesh is exactly on the '// &
            'trapped-passing boundary of surface '//txt(lr_)//'. Change tfac a little')
          iu=i-1
        else ! (cqlpmod.eq."enabled")
          iu=i-1
        endif
        mark=1
        iadd=ipacktp
      endif
      ix=i+iadd
      idx(i,l_)=ix
      y(ix,l_)=asin(sqrt(sinsq))
    end do !  i=1,iymax/2
    if (mark == 0) call run_error('tdtry','meshy="fixed_mu": too few pitch angles in the '// &
      'trapped region of surface '//txt(lr_)//'. Use a larger tfac')
    it=iymax/2-ipacktp
    iyh_(l_)=iymax/2
    iyh=iyh_(l_)
11  continue
    iyy=2*iyh   !-YuP-101215: Don't use iy=; it is shared (input_m)
                ! Don't let overwrite the cqlinput value!
    iy_(l_)=iyy
    if (ipacktp == 3) then
      itl=iu+2
    elseif (ipacktp == 0) then
      if (iu == 0) iu=iyh
      itl=iu
    else
      call run_error('tdtry','error in the program: ipacktp='//txt(ipacktp)//' should be 0 or 3')
    endif
    itl_(l_)=itl
    itu=iyy+1-itl
    itu_(l_)=itu

!..............................................................
!     Now for the fixed theta mesh case.
!..............................................................

  elseif (meshy == "fixed_y") then
    iyh=iyh_(lrors)
    iyh_(l_)=iyh
    iyy=iymax  !-YuP-101215: Don't use iy=; it is shared (input_m)
                   ! Don't let overwrite the cqlinput value!
    iy_(l_)=iyy
    do i=1,iytr(lrors)/2
      if (mun(i) > thb(l_) .and. mark == 0) then
        if (cqlpmod /= "enabled") iu=i-1
        if (cqlpmod == "enabled") iu=i-1
        mark=1
        iadd=ipacktp
      endif
      ix=i+iadd
      y(ix,l_)=mun(i)
      idx(i,l_)=ix
    end do
    if (ipacktp == 3) then
      itl=iu+2
    elseif (ipacktp == 0) then
      if (iu == 0) iu=iyh
      itl=iu
    else
      call run_error('tdtry','error in the program: ipacktp='//txt(ipacktp)//' should be 0 or 3')
    endif

    itl_(l_)=itl
    itu=iyy+1-itl
    itu_(l_)=itu
    if (mark == 0) call run_error('tdtry','meshy="fixed_y": no pitch angle in the trapped '// &
      'region of surface '//txt(lr_))

  elseif(meshy == "free")then !Not called with this value; just exit
    return
  endif

  iytr(l_)=iyy-2*ipacktp
  iyjx=iyy*jx
  iyjx_(l_)=iyjx

!..............................................................
!     Make sure the passed/trapping interface is between two meshpoints.
!..............................................................

  if (ipacktp == 3) then
    diff1=thb(l_)-y(iu,l_)
    if (diff1 < tbnd(l_)) tbnd(l_)=diff1/3.
    ytop=y(iu+4,l_)
    if (iyh == itl+1) ytop=pi/2.
    diff2=ytop-thb(l_)
    if (diff2 < tbnd(l_)) tbnd(l_)=diff2/3.
    y(iu+1,l_)=thb(l_)-tbnd(l_)
    y(iu+2,l_)=thb(l_)
    y(iu+3,l_)=thb(l_)+tbnd(l_)
  endif

!BH070419 for tfac.lt.0., have set ipacktp=0, i.e., pack zero additional
!BH070419 y-mesh points around the t-p boundary.   Will simply adjust
!BH070419 a y-mesh point to be at t-p boundary (not sure this is
!BH070419 essential) and space surrounding mesh points equidistant
!BH070419 away.   This is to give same velocity and radial transport
!BH070419 related y-meshes.
!BH070419 The y-meshes will not be identical at t-p bndry, but
!BH070419 will ignore this for now [Probably have to have y(itl)
!BH070419 exactly at thb(l_), but not certain. Check this out later....]

  if (cqlpmod /= "enabled" .and. ipacktp == 0) then

    deltay1=abs(thb(l_)-y(iu,l_))
    deltay2=abs(y(iu+1,l_)-thb(l_))
    if (deltay1 <= deltay2) then
      y(itl,l_)=thb(l_)
      y(itl-1,l_)=y(itl,l_)-deltay2  ! i.e., y(itl+/-1) equidistant
    else
      y(itl+1,l_)=thb(l_)
      y(itl+2,l_)=y(itl+1,l_)+deltay1
      itl=itl+1                !reset itl,itu
      itl_(l_)=itl
      itu=iyy+1-itl
      itu_(l_)=itu
    endif
  endif

!..............................................................
!     Define the mesh on the other side of pi/2
!..............................................................

  do i=1,iyh
    ii=iyy+1-i
    y(ii,l_)=pi-y(i,l_)
  end do
  do i=1,iytr(l_)/2
    ii=iytr(lrors)+1-i
    idx(ii,l_)=iy_(l_)+1-idx(i,l_)
  end do
  if (l_ == 1) then
    do i=1,iymax
      idx(i,0)=1
    end do
  endif

  return
end subroutine tdtry

end module tdtry_mod
