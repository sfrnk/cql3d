module workalloc_mod
  implicit none
  private
  public :: workalloc

contains

subroutine workalloc
!     Work arrays, and data for the present flux surface, of which each
!     thread has its own copy. Called by all threads, from ainalloc.
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use fpcoef_m
  use source_m
  use threads_m
  use work_m
  use param_m, only: dp
  integer :: iyjx2l, lnrhs
  real(dp), parameter :: zero=0.d0

  iyjx2l=max(iy+2,lrz)*(jx+2)
  lnrhs=1
  if (implct == "enabled") lnrhs=iy*jx
!     All surfaces together: only on the master thread
  if (ithread() == 1 .and. (soln_method == 'it3dv' .or. &
    soln_method == 'it3drv')) lnrhs=iy*jx*lrz
  allocate(tam1(jx), tam2(jx), tam3(jx), tam4(jx), tam5(jx), tam6(jx), tam7(jx), &
    tam8(jx), tam9(jx), tam10(jx), tam11(jx), tam12(jx), tam13(jx), tam14(jx), &
    tam15(jx), tam16(jx), tam17(jx), tam18(jx), tam19(jx), tam20(jx), tam30(jx), &
    sg(jx), sgx(jx), sgxx(jx), sh(jx), shx(jx), shxx(jx), shxxx(jx), source=zero)
  allocate(temc1(iy), temc2(iy), temc3(iy), temc4(iy), source=zero)
  allocate(den_of_s(lz), den_of_s1(lz), source=zero)
  allocate(fl1(0:jfl), fl2(0:jfl), source=zero)
  allocate(cah(iy,jx), cthta(iy,jx), egg(iy,jx), fgg(iy,jx), source=zero)
  allocate(da(iy,0:jx), db(iy,0:jx), dc(iy,0:jx), dbb(iy,0:jx), source=zero)
  allocate(dd(0:iy,jx), de(0:iy,jx), df(0:iy,jx), dff(0:iy,jx), source=zero)
  allocate(gon(0:iy+1,0:jx+1), so(0:iy+1,0:jx+1), temp1(0:iy+1,0:jx+1), &
    temp2(0:iy+1,0:jx+1), temp3(0:iy+1,0:jx+1), temp4(0:iy+1,0:jx+1), &
    temp5(0:iy+1,0:jx+1), temp6(0:iy+1,0:jx+1), source=zero)
  allocate(tamt1(2,jx,-2:mx+2,-2:mx+2), tamt2(2,jx,-2:mx+2,-2:mx+2), source=zero)
  allocate(tem1(iyjx2l), tem2(iyjx2l), source=zero)
  allocate(cet(iy,jx), cex(iy,jx), synca(iy,jx), syncd(iy,jx), taulos(iy,jx), &
    source=zero)
  allocate(egylosa(0:iy+1,0:jx+1), source=zero)
  allocate(gamefac(jx,ntotal), source=zero)
  allocate(feta(jx,0:mmx), fetb(jx,0:mmx), source=zero)
  allocate(rhs(lnrhs), source=zero)
  lcetx=0
  lsync=0
end subroutine workalloc

end module workalloc_mod
