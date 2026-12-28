module eqinitl_mod
  implicit none
  private
  public :: eqinitl

contains

subroutine eqinitl
  use param_m
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use mpi_m
  use work_m

  real(sp) :: RILIN
  real(sp) :: R40=0.,R41=1.,R4P1=0.1,R4P9=0.9

!..................................................................
!     This routine does some minor initialization for
!     the "eq" module. Called after the namelist read.
!..................................................................

  !Now all relevant arrays are pointers of size lfield
  nrc=(nnr-1)/2+1
  nzc=(nnz-1)/2+1
  zshift=0.0

  if (.not.lroot) return
! make plots on mpirank.eq.0 only

  if (noplots /= "enabled1") then
    CALL PGPAGE
    CALL PGSVP(R4P1,R4P9,R4P1,R4P9) !(XLEFT,XRIGHT,YBOT,YTOP)!YuP[2021-01-18]
    RILIN=0.
    CALL PGMTXT('T',-RILIN,R40,R40,"PARAMETER VALUES")

    write(t_,1000)
1000 format("EQUILIBRIUM model parameters:")
    RILIN=2.
    CALL PGMTXT('T',-RILIN,R40,R40,t_)

    write(t_,1001)
1001 format("nnra,nnza give the Maximum size the eqdsk")
    RILIN=3.
    CALL PGMTXT('T',-RILIN,R40,R40,t_)

    write(t_,1002) nnra,nnza
1002 format("====>NNRA = ",i5,"        ====>NNZA = ",i5)
    RILIN=4.
    CALL PGMTXT('T',-RILIN,R40,R40,t_)

    write(t_,1003) nconteqa
1003 format("====>NCONTEQA = ",i5)
    RILIN=5.
    CALL PGMTXT('T',-RILIN,R40,R40,t_)

  endif

  return
end subroutine eqinitl

end module eqinitl_mod
