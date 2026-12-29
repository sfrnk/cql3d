module tdnpalam_mod
  use tdnpabscs_mod, only: bscs
  implicit none
  private
  public :: lam

contains

subroutine lam(en_m,ene,stoplamda)
!.............................................
! This subroutine determines the neutral mean free path as a function of
! its energy.
! It uses beam-stopping cross sections from tdnpabscs.f90 and assumes that
! the energtic neutral has energy greater than Ti and Te.
! The results are stored in array stoplamda(1:lrzmax,1:n_en_length) in cm
! Inputs: en_ is an array of energetic neutral energies with length nen
! en_ is the left edge of energy bin....
! Version 1.0
! Outputs checked and looks reasonable.
!..............V.Tang 9-25-05...............................................
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use mpi_m
  use param_m, only: dp
  integer :: mm, nn
  real(dp),dimension(lrzmax,nen_npa) :: stoplamda
  real(dp),dimension(nen_npa) :: en_m
  real(dp) :: stopcs
  real(dp),dimension(lrzmax) :: ene

  if (lserial) print*,lrzmax, nen_npa
  do nn=1,lrzmax !flux surface
    do mm=1,nen_npa !energy
      stopcs=0.
      call bscs(en_m(mm)/bnumb(1),ene(nn), &
        temp(kelec,nn),zeff(nn),stopcs) ! calls bscs to get cross section
      stoplamda(nn,mm)=1/(ene(nn)*stopcs) ! mean-free path=1/(ne*sigma_stop) in cm
    end do
  end do
  return
end subroutine lam

end module tdnpalam_mod
