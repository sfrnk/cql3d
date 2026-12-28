module wpavg_mod
  implicit none
  private
  public :: wpavg

contains

subroutine wpavg
  use input_m
  use mesh_m
  use surf_m
  use cqlp_m
  use diag_m
  use equil_m
  use mpi_m
  use param_m, only: dp
  integer :: ilr, ksp, l
  real(dp) :: b_l, dens_flxavg, z1oravg, zcuravg, zcuravg2, zelcof, zelcof2, zeleavg, &
    zeleavg2, zflxavg, zflxavg2

!..............................................................
!     Compute flux surface average of various quantities for
!     CQLP case
!..............................................................

!.......................................................................
!l    1. Surface average of parallel current and parallel electric field
!     <j_par/R>, <E_par/R> with <a>=int(ds a/B) / int(ds/B)
!.......................................................................

  zcuravg=0.0
  zcuravg2=0.0
  zeleavg=0.0
  zeleavg2=0.0
  z1oravg=0.0
  zflxavg=0.0
  zflxavg2=0.0
  ilr=lrindx(1)
  zelcof=elecfld(ilr)/300.*rmag*fpsi(ilr)/bmidplne(ilr)**2/3.e+09
  zelcof2=elecfld(ilr)/300.*rmag*fpsi(ilr)/bmidplne(ilr)/3.e+09
  dens_flxavg=0.d0 !YuP[2022-02-08] added
  ksp=1 ! for 1st general species
  do l=1,ls
    b_l= psis(l)*bmidplne(ilr) ! B(s)
    zcuravg=zcuravg+dsz(l)*currmtpz(l)/b_l/solrs(l)
    zcuravg2=zcuravg2+dsz(l)*currmtpz(l)
    zeleavg=zeleavg+dsz(l)*zelcof/(solrs(l)*psis(l))**2/solrs(l)
    zeleavg2=zeleavg2+dsz(l)*zelcof2/solrs(l)**2/psis(l)
    z1oravg=z1oravg+dsz(l)/b_l/solrs(l)
    zflxavg=zflxavg+dsz(l)/b_l !Integral(ds/B)
    zflxavg2=zflxavg2+dsz(l)
    dens_flxavg=dens_flxavg+denpar(ksp,l)*dsz(l)/b_l ![2022-02-08]
  end do
  zcuravg=zcuravg/z1oravg
  zeleavg=zeleavg/z1oravg
  dens_flxavg= dens_flxavg/zflxavg != Integral(denpar*ds/B)/Integral(ds/B)

  if (lserial) write(6,'(/" surface averages:", /                                &
  &  " <denpar>=Integral(denpar*ds/B)/Integral(ds/B)= ",1pe17.8,/    &
  &  "                    <j_par/R>/<1/R>= ",1pe13.4,/               &
  &  "                    <E_par/R>/<1/R>= ",1pe13.4,/               &
  &  "                    <j_par*B>      = ",1pe13.4,/               &
  &  "                    <E_par/B>      = ",1pe13.4,/               &
  &  "        <E_par/R>/<j_par/R>/sptz(1)= ",1pe13.4,/               &
  &  "        <E_par*B>/<j_par*B>/sptz(1)= ",1pe13.4,/               &
  &  "  <1/R>= ",1pe13.4,"   flxavg= ",1pe13.4,                      &
  &  " flxavg2= ",1pe13.4,"  n=",i4)') &
    dens_flxavg, &
    zcuravg,zeleavg,zcuravg2,zeleavg2,zeleavg/zcuravg/sptzr(1), &
    zeleavg2/zcuravg2/sptzr(1),z1oravg,zflxavg,zflxavg2,n

  return
end subroutine wpavg

end module wpavg_mod
