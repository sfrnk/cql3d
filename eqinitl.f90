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

!..................................................................
!     This routine does some minor initialization for
!     the "eq" module. Called after the namelist read.
!..................................................................

  !Now all relevant arrays are pointers of size lfield
  nrc=(nnr-1)/2+1
  nzc=(nnz-1)/2+1
  zshift=0.0

  return
end subroutine eqinitl

end module eqinitl_mod
