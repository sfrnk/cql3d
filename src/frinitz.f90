module frinitz_mod
  use error_m, only: input_error, txt, warn
  implicit none
  private
  public :: frinitz

contains

subroutine frinitz( &
        nprim,nimp,nion,ibion,namep,namei,atw,fd,smth,nbeams)
  use param_m
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use mpi_m
  integer :: nprim, nimp, nion, nbeams
  real(dp) :: fd, smth
  integer :: i, ib, k, kk, ksave
!
  ! <<<<<==========

!     nprim,nimp,fd,smth,nbeams are in variables.
!     nion,ibion,namep,namei,atw are out variables.

!..................................................................
!     This routine is called by frinitl which includes frcomm,
!     after reading the frsetup namelist.
!     It communicates between the data modules of CQL3D and the
!     segregated CRAY32 (NFREYA ONETWO version) freya_m.f90 common blocks,
!     by passing values through the subroutine arguments.
!
!     smooth_ in the data modules is set from smooth in freya_m.f90, passed
!       through argument smth.
!     fd specified in frinitl passed here to give a beam dt mixture ratio.
!     nprim,nimp,nion,ibion,namep,namei,atw are in freya_m.f90, not the data modules.
!     These variables are determined from the data modules data, and passed to
!     freya_m.f90 through the arguments of frinitz.
!
!..................................................................

  character(8) :: namep(*), namei(*)
  real(dp) :: atw(*)
  integer :: ibion(*)

  smooth_=smth

!.....................................................................
!     Determine the index of the general species electrons, the
!     background Maxwellian species electrons, and the first ionic
!     species. There must be at least one electron species and at least
!     one ionic species because the code forces quasineutrality.
!
!     NOTE: Check for overlap with ainspec.f90  (BobH, 990704).
!.....................................................................

  kelecg=0
!DIR$ NEXTSCALAR
  do k=1,ngen
    if (fmass(k) < 1.e-27) then
      kelecg=k
      goto 1001
    endif
  end do
1001 continue
!DIR$ NEXTSCALAR
  do k=ngen+1,ntotal
    if (fmass(k) < 1.e-27) then
      kelecm=k
      goto 1003
    endif
  end do
1003 continue
  if (kelecg > 0) then
    kelec=kelecg
  else
    kelec=kelecm
  endif
  if (kelec == 0) then
    call warn('frinitz','unphysical plasma, no electrons. Not checked with neutral beams')
  endif

!DIR$ NEXTSCALAR
!     Find first ion species (general or maxwellian).
  do k=1,ntotal
    if (fmass(k) > 1.e-27) then
      kionn=k
      goto 1006
    endif
  end do
1006 continue

!..................................................................
!     Define nprim, nimp and nion as in ONETWO. This involves getting
!     rid of possible electron species which may reside in CQL3D
!     Recall nimp is the number of impurity species input in
!     namelist frstup. ntotal is the total number of species.
!     nprim is the number of primary species, and this number is
!     also input in frstup.
!..................................................................
  nion=nprim+nimp
!..................................................................
!     Now define the namep and namei array as used in ONETWO
!..................................................................

  if (lroot) write(*,*) 'frinitz: nprim,nimp = ',nprim,nimp

  do ib=1,nbeams  ![2025-12-16] fixing an issue related to kfrsou
    if( kfrsou(ib) == 0 )then
      !For each beam 'ib' there should be an associated species 'k'.
      !In old version of CQL3D the namelist variable kfrsou was a scalar,
      !and its value was applied for all beams.
      !Now kfrsou() is a vector,
      !and default values are set to kfrsou(:)=0.
      !Therefore, old cqlinput where several beams are used,
      !and kfrsou (as a scalar) is set to 2
      !(which means - 1st and 2nd beams are pointing to species k=2)
      !would fail now.
      !Check and adjust kfrsou(ib) for such cases.
      if(ib>1)then
        if(kfrsou(ib-1)>0)then
           !copy the species value from the previous beam "ib-1"
           !to the present:
          kfrsou(ib)=kfrsou(ib-1) ![2025-12-16]
          call warn('frinitz','kfrsou('//txt(ib)//') is not set: '//txt(kfrsou(ib))// &
            ' is taken, as for the beam before')
        endif
      endif
    endif !kfrsou(ib).eq.0
  enddo !ib ![2025-12-16]

  do ib=1,kb
    ibion(ib)=0 !initialize; find in the scan below
  enddo

  do ib=1,nbeams  !BH171014: Enabling beams with different species.
    kk=0
    do k=1,ntotal
      ! exclude e for the stopping cross-section:
      if (k == kelecg .or. k == kelecm) cycle
      kk=kk+1   !Counts non-electron, i.e.,ion species in cql3d list
      if (kk > nprim) cycle
      if (k == kfrsou(ib)) ibion(ib)=kk
      namep(kk)=kspeci(1,k)
      if (lroot) write(*,*)'frinitz: k,namep(primary_ion), ib,ibion(ib)=', &
        k,trim(namep(kk)), ib,ibion(ib)
    end do
    if(ibion(ib) <= 0)then
      call input_error('frinitz','kfrsou('//txt(ib)//') must be the number of a general ion '// &
        'species')
    endif
  enddo  !On ib

!BH081022:  Find impurity species name (not previously working)
!BH081022:  Presently set up for only one species. (Else, more coding).
!BH081022:  Take impurities to be distinct species with atw.gt.4.

  if (nimp > 1) then
    call input_error('frinitz','beams are only set up for nimp of 0 or 1')
  endif
  do kk=1,nimp
    do k=1,ntotal
      if (fmass(k)/proton > 4.1) then
! BH081022:  Add code here, if need nimp.gt.1.
        namei(kk)=kspeci(1,k)
        ksave=k  !for use below, for atw of impurity
      endif
    enddo
  enddo

!----------------------------------------------------------------
!     determine atomic weights of primary ions
!----------------------------------------------------------------
  do i=1,nprim
    atw(i) = 0.
    if(trim(namep(i)) == 'h'  .or. &
       trim(namep(i)) == 'H') atw(i)=1.

    if(trim(namep(i)) == 'd'  .or. &
       trim(namep(i)) == 'D') atw(i)=2.

    if(trim(namep(i)) == 't'  .or. &
       trim(namep(i)) == 'T') atw(i)=3.

    if(trim(namep(i)) == 'dt' .or. &
       trim(namep(i)) == 'DT' .or. &
       trim(namep(i)) == 'Dt' .or. &
       trim(namep(i)) == 'dT') atw(i) = fd*2. + (1.-fd)*3.

    if(trim(namep(i)) == 'he' .or. &
       trim(namep(i)) == 'HE' .or. &
       trim(namep(i)) == 'He') atw(i)=4.

    if (lroot) write(*,*)'frinitz/primary_ion list: i, trim(namep(i)), atw(i)', &
                         i, trim(namep(i)), atw(i)
    if(atw(i) == zero) call input_error('frinitz','namep: unknown ion "'//trim(namep(i))// &
      '" (from kspeci)')
  end do !i=1,nprim

!----------------------------------------------------------------
!     determine atomic weights of impurity ions
!----------------------------------------------------------------
  if(nimp == 0) go to 3430
  do i=1,nimp
    k = nprim + i
    atw(k) = 0.
    if(trim(namei(i)) == 'he' .or. &
       trim(namei(i)) == 'HE' .or. &
       trim(namei(i)) == 'He') atw(k)= 4.

    if(trim(namei(i)) == 'b' .or. &
       trim(namei(i)) == 'B' ) atw(k)= 11.  ! YuP added [2015]

    if(trim(namei(i)) == 'c' .or. &
       trim(namei(i)) == 'C' ) atw(k)= 12.

    if(trim(namei(i)) == 'o' .or. &
       trim(namei(i)) == 'O' ) atw(k)= 16.

    if(trim(namei(i)) == 'si' .or. &
       trim(namei(i)) == 'SI' .or. &
       trim(namei(i)) == 'Si') atw(k)= 28.

    if(trim(namei(i)) == 'ar' .or. &
       trim(namei(i)) == 'AR' .or. &
       trim(namei(i)) == 'Ar') atw(k)= 40.

    if(trim(namei(i)) == 'cr' .or. &
       trim(namei(i)) == 'CR' .or. &
       trim(namei(i)) == 'Cr') atw(k)= 52.

    if(trim(namei(i)) == 'fe' .or. &
       trim(namei(i)) == 'FE' .or. &
       trim(namei(i)) == 'Fe') atw(k)= 56.

    if(trim(namei(i)) == 'ni' .or. &
       trim(namei(i)) == 'NI' .or. &
       trim(namei(i)) == 'Ni') atw(k)= 59.

    if(trim(namei(i)) == 'kr' .or. &
       trim(namei(i)) == 'KR' .or. &
       trim(namei(i)) == 'Kr') atw(k)= 84.

    if(trim(namei(i)) == 'mo' .or. &
       trim(namei(i)) == 'MO' .or. &
       trim(namei(i)) == 'Mo') atw(k)= 96.

    if(trim(namei(i)) == 'w' .or. &
       trim(namei(i)) == 'W' ) atw(k)= 184.

    if(trim(namei(i)) == 'mixt') atw(k)= 20.

    if(trim(namei(i)) == 'a' .or. &
       trim(namei(i)) == 'A' ) atw(k)=int(fmass(ksave)/proton +0.1)
                                        !Compatible with cql3d added
                                        !impurity, for given zeff.
    if(atw(k) == zero) call input_error('frinitz','namei: unknown impurity "'//trim(namei(i))// &
      '" (from kspeci)')
  end do
3430 continue

  if(nimp > 0) then
    if (lroot) then
      do i=1,nimp
        write(*,*)'frinitz/impurity list: trim(namei(i)),atw(nprim+i)', &
                               trim(namei(i)),atw(nprim+i)
      enddo
    endif
  endif

  return
end subroutine frinitz

end module frinitz_mod
