module eqfpsi_mod
  use error_m, only: run_error
  implicit none
  private
  public :: eqfpsi, eqppsi

contains

subroutine eqfpsi(psval,fpsi__,fppsi__)
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use work_m
  use param_m, only: dp
  real(dp) :: psval, fpsi__, fppsi__
  character(8) :: eqmirror

!..................................................................
!     This routine provides f(psi) to model the toroidal
!     magnetic field. For cases that eqsource="ellipse"
!     the f is ad-hoc and is determined through the namelist
!     model, fpsimodel. In the case that eqsource="eqdsk", then a file
!     (eqdskin) exists on disk which provides f(psi) and the
!     equilibrium psi. As of 9/21/88 eqsource=eqdsk or topeol.
!     As if March/2016, eqsource has five possible values.
!     (eqsource.eq."mirror1" is not accessible in this CQL3D version)
!     Also provided is the derivative df/dpsi, fppsi.
!..................................................................

  eqmirror="disabled"
  if( eqsource == "eqdsk".and.machine == "mirror") then
    eqmirror="enabled"
  else
    eqmirror="disabled"
  endif
  if ( (eqsource == "ellipse")  .or. &
       (eqsource == "miller")   .or. &
       (eqsource == "mirror1" .or. eqmirror == "enabled") ) then
    if (fpsimodl == "constant") then
      fpsi__=btor*radmaj
      fppsi__=0.
    else
      call run_error('eqfpsi','fpsimodl="'//trim(fpsimodl)//'" should be "constant"')
    endif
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
  use work_m
  use param_m, only: dp
  real(dp) :: psval, ppsi__, pppsi__
  character(8) :: eqmirror

!..................................................................
!     This routine provides p(psi) to model the plasma
!     pressure. For cases that eqsource="ellipse"
!     the p i zero. In the case that eqsource="filename", then
!     a file exists on disk which provides f and the equilibrium
!     psi. As of 9/21/88 filename=eqdsk or topeol.
!     Also provided is the derivative dp/dpsi, pppsi.
!..................................................................

  eqmirror="disabled"
  if( eqsource == "eqdsk".and.machine == "mirror") then
    eqmirror="enabled"
  else
    eqmirror="disabled"
  endif
  if ( (eqsource == "ellipse")  .or. &
       (eqsource == "miller")   .or. &
       (eqsource == "mirror1" .or. eqmirror == "enabled") ) then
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
