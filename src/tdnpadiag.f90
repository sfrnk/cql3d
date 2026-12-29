module tdnpadiag_mod
  use tdnpa0_mod, only: tdnpa0
  implicit none
  private
  public :: tdnpadiag

contains

subroutine tdnpadiag(icall)
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use equil_m
  use work_m
  use mpi_m
  integer :: l
  character(8) :: icall

!..................................................................
!     sets up call to NPA diagnostic, Version 1.0
!..................................................................

  character(8) :: iplotnbi

  if (lserial) write(*,*)
  if (lserial) write(*,*)'tdnpadiag, time step ',n

!     Call npa routines to calc and plot output....

  if (noplots == "enabled1") then
    iplotnbi='no'
  else
    iplotnbi='yes'
  endif

  do l=1,lrzmax
    tr1(l)=reden(kelec,l)
  end do
  call tdnpa0(rrz(0:lrzmax),tr1(1),icall,iplotnbi) !YuP[2021-11-03] added (0:lrz)

  return
end subroutine tdnpadiag

end module tdnpadiag_mod
