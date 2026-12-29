module tdsxray_mod
  use error_m, only: warn
  use tdsxr0_mod, only: tdsxr0
  implicit none
  private
  public :: tdsxray

contains

subroutine tdsxray(icall,iplotsxr)
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use equil_m
  use work_m
  use mpi_m
  integer :: l

!..................................................................
!     sets up call to soft-x-ray analyzer
!..................................................................

  character(8) :: icall,iplotsxr

  do l=1,lrzmax
    tr1(l)=reden(kelec,l)
  end do
!BH081106:  In some radcoord cases, rrz contains normalized radial
!BH081106:  coord data, and is not suitable for eqmod.ne."enabled"
!BH081106:  circ plasma model, or the eqmod.eq."enabled" eqdsk
!BH081106:  equilibria.
  if (eqmod /= 'enabled') then
    if (radcoord /= 'sqtorflx') call warn('tdsxray','the X-ray diagnostic with '// &
      'eqmod="disabled" is only checked for radcoord="sqtorflx"')
    call tdsxr0(rrz(0:lrzmax),tr1(1:lrzmax),icall,iplotsxr)
    !YuP[2021-11-03] added (0:lrz)
  else
     !Typically lrza, lrzmax,lrz=  128, 20,20(whatever is set for lrz)
    call tdsxr0(rpmconz(0:lrzmax),tr1(1:lrzmax),icall,iplotsxr)
    !YuP[2021-11-03] added (0:lrzmax)
    !Note: rpmconz(0:lrza),tr1(0:lrza) in the data modules
  endif
  return
end subroutine tdsxray

end module tdsxray_mod
