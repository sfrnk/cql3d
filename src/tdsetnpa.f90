module tdsetnpa_mod
  use bcast_mod, only: bcast
  implicit none
  private
  public :: tdsetnpa

contains

subroutine tdsetnpa(sigmanpa)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use sxr_m
  use work_m
  use mpi_m
  use param_m, only: dp
  integer :: ien, istride, kk, ncoefs
  real(dp) :: e

!.......................................................................
!     This routine returns the Charge Exchange cross-section (cm**2)
!     versus energy en_(1:nen).
!     Uses parameters and routine from IAEA ALLADIN data base:
!     http://www-amdis.iaea.org/.
!     It is much simpler than required for the SXR case, due to the
!     delta-functions in energy and scattering angle in the differential
!     cross-section, assuming zero-velocity background neutrals.
!.......................................................................

  real(dp),dimension(nen_npa,npaproc) :: sigmanpa
  real(dp),dimension(11) :: pcf
  real(dp),dimension(6) :: en_b,cx_b,w
  real(dp),dimension(19) :: wk  !Dimension 3*6+1
  integer :: iop(2)

  character(30) :: kermsg

!

  call bcast(sigmanpa,zero,nen_npa*npaproc)

!.......................................................................
!     Loop over velocity
!.......................................................................

!BH100719:  Replacing following cross-section with
!BH100719:  formula preferred by Aaron Bader, email to BH, 100719.

!     Deuterium charge exchange cross section from Aaron Bader, 100719.
  if (npa_process(1) == 'cxh') then
    pcf(1)=3.2345d0
    pcf(2)=235.88d0
    pcf(3)=0.038371d0
    pcf(4)=3.8068d-6
    pcf(5)=1.1832d-10
    pcf(6)=2.3713d0

    do ien=1,nen_npa
!        Adjusting energy from deuterium
!        (Agreement between Bader and IAEA Aladding p+H==>H+p is
!        much poorer if remove the factor (proton/fmass(1)) below.)
      e=en_(ien)*(proton/fmass(1))
!        Converting from m**2 to cm**2
      sigmanpa(ien,1)=1.d4*1.d-19*pcf(1)*(log(pcf(2)/e)+pcf(6))/ &
          (1.d0+pcf(3)*e+pcf(4)*e**3.5+pcf(5)*e**5.4)
    enddo
  endif  ! on npa_process(1).eq.'cxh'

  if (npaproc >= 2 .and. npa_process(2) == 'cxb4') then
!        From Aaron Bader memo, Bader_cql3d_cxcs_100719.pdf
    en_b(1)=75.d0
    cx_b(1)=8.8d-25
    en_b(2)=100.d0
    cx_b(2)=2.0d-24
    en_b(3)=200.d0
    cx_b(3)=5.5d-24
    en_b(4)=300.d0
    cx_b(4)=6.3e-24
    en_b(5)=400.d0
    cx_b(5)=5.9d-24
    en_b(6)=600.d0
    cx_b(6)=3.6d-24
    ncoefs=6
    iop(1)=4
    iop(2)=4
    istride=1
!        itab() and tab() are in the data modules
    itab(1)=1
    itab(2)=0
    itab(3)=0
!        Cubic spline
    call coeff1(ncoefs,en_b,cx_b,w,iop,istride,wk)
    do ien=1,nen_npa
      e=en_(ien)*(proton/fmass(1))
      if (e < en_b(1)) then
        if (lserial) write(*,*)
        if (lserial) write(*,*)'tdsetnpa:  energy less than Boron table'
        if (lserial) write(*,*)
      endif
      if (e < en_b(6)) then
        call terp1(ncoefs,en_b,cx_b,w,e,istride,tab,itab)
        sigmanpa(ien,2)=1.d4*tab(1)
      else
        sigmanpa(ien,2)=1.d4*3.05d-16*e**(-2.85405)
      endif
    enddo
  endif  ! on npa_process(2).eq.'cxb'

  if (npaproc >= 5 .and. npa_process(5) == 'radrecom') then
!        From Aaron Bader memo, Bader_cql3d_cxcs_100719.pdf
!        Adding Bader's n=1 and n=2 recombination CXs [BH, check]
!        Too large!
!        Using Bethe-Salpeter formula, See web, H. Poth and A. Wolf,
!        CERN-EP/82-189 (25 November 1982), 198301145.pdf, Eq. (1).
!        sigma_n=1.96*pi**2*alpha*lambda_e**2/(n*(1+n**2*Te/Ry)*Te/Ry)
!        See formula and NRL table for defn and values of constants.
!        Take Te=electron energy=Electron temperature T_elec.
!           (Perhaps (3/2)*T_elec would be better?)
!        Actually, move this calc to tdnpa, since don't have
!        the radial bin (for temperature) here.
  endif  ! on npa_process(5).eq.'radrecom'

!     Add more CX's here.

  do kk=1,npaproc
    if (npa_process(kk) /= 'notset'.and.kk /= 5) then
      if (lserial) print*,"npa_process,en_,sigmanpa=",npa_process(kk)
      if (lserial) print*,(en_(ien),sigmanpa(ien,kk),ien=1,nen_npa)
    else
      if (lserial) print*,"npa_process,en_,sigmanpa=set elsewhere", &
           npa_process(kk)
    endif
  enddo

  return
end subroutine tdsetnpa

end module tdsetnpa_mod
