module eqfpsi_mod
  implicit none
  private
  public :: eqfpsi, eqppsi

contains

subroutine eqfpsi(psval,fpsi__,fppsi__)
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use param_m, only: dp
  real(dp) :: psval, fpsi__, fppsi__
  integer :: itab(3)
  real(dp) :: tab(3)
!..................................................................
!     This routine provides f(psi) to model the toroidal
!     magnetic field. For cases that eqsource="ellipse"
!     or "miller" f is constant. In the case that eqsource="eqdsk", then a file
!     (eqdskin) exists on disk which provides f(psi) and the
!     equilibrium psi. As of 9/21/88 eqsource=eqdsk or topeol.
!     As if March/2016, eqsource has five possible values.
!     Also provided is the derivative df/dpsi, fppsi.
!..................................................................

  if (eqsource == "ellipse" .or. eqsource == "miller") then
    fpsi__=btor*radmaj
    fppsi__=0.
  else
    itab(1)=1
    itab(2)=1
    itab(3)=0
    call terp1(nfp,psiar,fpsiar,d2fpsiar,psval,1,tab,itab)
    fpsi__=tab(1)
    fppsi__=tab(2)
  endif
  return
end subroutine eqfpsi

subroutine eqppsi(psval,ppsi__,pppsi__)
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use param_m, only: dp
  real(dp) :: psval, ppsi__, pppsi__
  integer :: itab(3)
  real(dp) :: tab(3)
!..................................................................
!     This routine provides p(psi) to model the plasma
!     pressure. For cases that eqsource="ellipse"
!     the p i zero. In the case that eqsource="filename", then
!     a file exists on disk which provides f and the equilibrium
!     psi. As of 9/21/88 filename=eqdsk or topeol.
!     Also provided is the derivative dp/dpsi, pppsi.
!..................................................................

  if (eqsource == "ellipse" .or. eqsource == "miller") then
    ppsi__=0.
    pppsi__=0.
  else
    itab(1)=1
    itab(2)=1
    itab(3)=0
    call terp1(nfp,psiar,prar,d2prar,psval,1,tab,itab)
    ppsi__=tab(1)
    pppsi__=tab(2)
  endif
  return
end subroutine eqppsi

end module eqfpsi_mod
