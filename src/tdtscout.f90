module tdtscout_mod
  use tdinterp_mod, only: tdinterp
  implicit none
  private
  public :: tdtscout

contains

subroutine tdtscout
  use param_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use mpi_m
  use solver_m
  use source_m
  use work_m
  integer :: l

!..................................................................
!     This routine creates a file 'tscout'; data
!     is read in from the file created by the TSC code. The file
!     created here has the power and the current as a function of
!     rho_, the radial coordinate given by TSC.
!..................................................................

  real(dp) :: powtsc(nrada),currtsc(nrada)

  if (.not.lroot) return

  if (eqsource /= "tsc") return

!..................................................................
!     Create output file.
!..................................................................

  open(unit=12,file='tscout',delim='apostrophe',status='unknown')

!..................................................................
!     interpolate to TSC mesh
!..................................................................

  do l=1,lrzmax
    tr(l)=sorpw_rf(kelecg,l)
  end do
  call tdinterp("free","free",rya(1),tr(1),lrzmax,rho_,powtsc, &
    npsitm)
  call tdinterp("free","free",rya(1),currtpz(1),lrzmax,rho_,currtsc &
    ,npsitm)

!..................................................................
!     Now write to disk.
!     powtsc is the power in Watts/cc
!     currtsc is the current in Amps/cm**2
!..................................................................

  write(12,100) (powtsc(l),l=1,npsitm)
  write(12,100) (currtsc(l),l=1,npsitm)
100 format(5e16.6)
  close(unit=12)
  return
end subroutine tdtscout

end module tdtscout_mod
