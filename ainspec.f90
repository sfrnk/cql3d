module ainspec_mod
  implicit none
  private
  public :: ainspec, ainspec_copy, ainspec_same

contains

subroutine ainspec
  use param_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use mpi_m
  integer :: k, kg, km

!.......................................................................
!     Determine
!     kelecg = the index of the general species electrons (0,if none).
!     kelecm = the background Maxwellian species electrons (0,if none).
!     kionn =  1st ionic species (be it general or background species).
!     kelec = kelecg (if kelecg>0) or  kelec = kelecm (if kelecg=0)
!     niong = number of general species ions
!     kiong(1:niong) = index of general ion specie (otherwise 0 for 1:ngen)
!     kiongg(k=1:ngen) = k if an ions species, otherwise 0.
!     nionm = number of ion background Maxwellian species.
!     kionm(1:nionm) = Maxwellian ion specie indices (otherwise 0).
!
!     There must be at least one electron and
!     one ionic species present.
!
!    From cqlinput_help:
!    In the following, the index (k) refers to the species.
!    If 1 .le. k .le. ngen, then k is a general (time-advanced) species.
!    k.gt.ngen means species k is background Maxwellian.
!    In k order, the general (non-Maxwellian time advanced species)
!    come before the background species. Electrons and
!    ions can be mixed, and any species can be represented
!    simultaneously as a general and a background species.
!    If there is more than one general species ions, they must
!    not be separated in k by the electron species
!    (i.e., put general electrons at front or back of
!    the general ion species).
!    If there is more than one Maxwellian ion, then they must
!    not be separated in k by the electron species.   If more than
!    one of the ion species has the same charge number bnumb(), (e.g.,
!    H+, D+, and/or T+) then they should be placed successively at the
!    beginning of the Maxwellian ion species.

!.......................................................................

  ntotal=ngen+nmax

  if (colmodl == 3) call ainspec_addmaxw !May increase nmax,ntotal
                                         !SF[2026-12-27]

  kelecg=0
!DIR$ NEXTSCALAR
  do k=1,ngen
    if (fmass(k) < 1.d-27) then
      kelecg=k
      goto 1001
    endif
  end do
1001 continue
  kelecm=0
!DIR$ NEXTSCALAR
  do k=ngen+1,ntotal
    if (fmass(k) < 1.d-27) then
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
    if (lroot) then
      write(*,*)
      write(*,*) 'WARNING: Unphysical plasma, only one species.'
      write(*,*)
    endif
  endif

  kionn=0
!DIR$ NEXTSCALAR
  do k=1,ntotal
    if (fmass(k) > 1.d-27) then
      kionn=k
      goto 1006
    endif
  end do
1006 continue
  do k=1,ngen
    kspeci(2,k)="general"
  end do
  do k=ngen+1,ntotal
    kspeci(2,k)="maxwell"
  end do

  niong=0
  do k=1,ngena
    kiong(k)=0
    kiongg(k)=0
  end do
!     Electron mass is 9.1e-28 grams. Use this to distinguish ions.
  do k=1,ngen
    if (fmass(k) > 1.d-27 .and. kspeci(2,k) == "general") then
      niong=niong+1
      kiong(niong)=k
      kiongg(k)=k
    endif
  end do
  nionm=0
  do k=1,nmaxa
    kionm(k)=0
  end do
  do k=ngen+1,ntotal
    if (fmass(k) > 1.d-27 .and. kspeci(2,k) == "maxwell") then
      nionm=nionm+1
      kionm(nionm)=k
    endif
    if(fmass(k) == 1.e-29)then !YuP[2022-05-31] added warning
      !Note that fmass(k)=1.e-29 is set in aindflt
      !It is possible that user sets nmax=2 (and ngen=1, for example),
      !while the intention is to use only one Maxw.species,
      !and then the values are not set for fmass(k=3)
      if (lroot) then
        write(*,*)
        write(*,*)'WARNING: fmass/bnumb not set in cqlinput for k=',k
      endif
      !Maybe better stop the run?
      STOP 'fmass/bnumb not set in cqlinput for this k; check nmax'
    endif
  end do

!BHTemp      if (kionn.eq.0) call diagwrng(9)
  if (kionn == 0) then
    if (lroot) then
      write(*,*)
      write(*,*) 'WARNING: Unphysical plasma, only one species.'
      write(*,*)
    endif
  endif

  if (lroot) then
    write(*,*)
    write(*,*)'ainspec: ngen,nmax,ntotal', &
                        ngen,nmax,ntotal
    write(*,*)'ainspec: kelecg,kelecm,kelec', &
                        kelecg,kelecm,kelec
    write(*,*)'ainspec: niong,kiong(1:niong)',niong,kiong(1:niong)
    if(nionm > 0)then ![2022-05-26] added nionm condition
      write(*,*)'ainspec: nionm,kionm(1:nionm)',nionm,kionm(1:nionm)
    else
      write(*,*)'ainspec: nionm=',nionm !Can be no Maxw.ions (only general)
    endif
    write(*,*)'ainspec: nionm/kionm may be adjusted upwards when'
    write(*,*)'ainspec:   iprozeff.ne."disabled"; see cqlinput_help'
    write(*,*)
  endif

  !YuP[2022-05-31] Added more verification for species.
  !In the list of kg (general sp.) and list of km (Maxw.sp.)
  !identify same species (in km list, the species
  !can be repeated in case of colmodl=3 runs)
  call ainspec_same !-> km_same,kg_same

  if(colmodl == 0)then !Fully non-linear: there should be no duplicates
    ! of general species in km list (Maxwellian list).
    if( sum(km_same) /= 0 ) then ! or sum(kg_same).ne.0
      if (lroot) then
        write(*,*)'For colmodl=0, no duplicate species are allowed.'
        write(*,*)'Remove duplicate species from Maxwellian list,'
        write(*,*)' or set kfield(k) to "disabled" '
      endif
      do kg=1,ngen ! General species list
        km=km_same(kg) !Duplicate species in Maxwellian list
        if(km == 0) cycle !SF[2026-12-27] wrote to kfield(0)
        kfield(km)='disabled'
        if (lroot) write(*,*)'For km=',km,' resetting kfield(km) to disabled'
      enddo
    endif
  endif

  if(colmodl == 3)then !Using P0 from Maxwellian duplicate.
    !Must have EACH general species duplicated in Maxw.list
    ![presently, colmodl is NOT a func. of species number].
    do kg=1,ngen
      if (km_same(kg) == 0) then
        if (lroot) then
          write(*,*)'For colmodl=3 '
          write(*,*)'add Maxwellian duplicate for general species=',kg
        endif
        !SF[2026-12-27] Should not get here: see ainspec_addmaxw
        stop 'ainspec: Add duplicate species to Maxwellian list'
      endif
    enddo
  endif
  !YuP[2022-01-12] Done/Added more verification for species.

  return
end subroutine ainspec

!=======================================================================
!=======================================================================
subroutine ainspec_same
  use input_m
  use mesh_m
  use species_m
  use surf_m
  integer :: kg, km

!..................................................................
!     Identify same species in the general and the Maxwellian lists.
!     If none are found, km_same and kg_same are 0.
!     SF[2026-12-27] Separated from ainspec, to use it again after
!     species are added to the Maxwellian list.
!..................................................................

  km_same=0
  kg_same=0
  do kg=1,ngen ! General species list
    do km=ngen+1,ntotal ! Maxwellian list
      if(bnumb(kg) == bnumb(km))then
        if(abs(fmass(kg)-fmass(km)) < 1d-3*(fmass(kg)+fmass(km)))then
             ! 'kg' and 'km' are same species.
          km_same(kg)=km ! pointing from kg to km
          kg_same(km)=kg ! pointing from km to kg
        endif
      endif
    enddo
  enddo

  return
end subroutine ainspec_same

!=======================================================================
!=======================================================================
subroutine ainspec_addmaxw
  use param_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use mpi_m
  integer :: k, kg, km, knew, kpos

!..................................................................
!     SF[2026-12-27] For colmodl=3.
!     With colmodl=3, the P_0 part of the collisions of general species
!     with themselves (and with each other) comes from a Maxwellian
!     species of same kind, and is lost if there is none. Before, the
!     user had to add it to the namelist.  Now, if a general species has
!     no such Maxwellian species in the namelist, it is added here, with
!     all namelist data (density, temperature,..) of the general
!     species. This gives the same run as if it were in the namelist
!     [with kpress(k)="disabled", to count its pressure once].
!     If there is one in the namelist, it is used and nothing is added,
!     also when its density is different from the general species.
!
!     Place in the Maxwellian list: ions go before the other Maxwellian
!     species, in the order of general species [needed if
!     iprozeff.ne."disabled", see tdxinitl], electrons go at the end.
!     So, ions are not separated by electrons.
!
!     To omit self-collisions, use kfield(k)="disabled" for the general
!     species k: it is then also set for the added species.
!..................................................................

  integer :: kadd(ngena)

  call ainspec_same !-> km_same(1:ngen), for species in namelist

  do kg=1,ngen
    kadd(kg)=0
    if (km_same(kg) == 0) then
      kadd(kg)=1
!         A species of same charge and nearly same mass (within 5%) is
!         probably meant to be the same. Adding one more would count
!         self-collisions twice.
      do km=ngen+1,ntotal
        if (bnumb(kg) == bnumb(km) .and. &
          abs(fmass(kg)-fmass(km)) < 0.05*fmass(kg)) then
          if (lroot) then
            write(*,*)'ainspec: general species k=',kg, &
              ' and Maxwellian species k=',km
            write(*,*)' have same bnumb, but fmass=', &
              fmass(kg),fmass(km)
            write(*,*)' If it is the same species, set same fmass.'
          endif
          stop 'ainspec: colmodl=3, check fmass of same species'
        endif
      enddo
    endif
  enddo

  kpos=ngen !Position of Maxwellian for the previous general ion
  do kg=1,ngen
    if (kadd(kg) == 0) then
      if (fmass(kg) > 1.d-27) then
        call ainspec_same
        kpos=max(kpos,km_same(kg))
      endif
      goto 10
    endif
    if (nmax >= nmaxa) then
      if (lroot) then
        write(*,*)'ainspec: colmodl=3 needs a Maxwellian species'// &
          ' for general k=',kg
        write(*,*)' but nmax would exceed nmaxa=',nmaxa
      endif
      stop 'ainspec: colmodl=3, increase nmaxa in param_m.f90'
    endif
    if (fmass(kg) > 1.d-27) then
      knew=kpos+1    ! ion
      kpos=knew
    else
      knew=ntotal+1  ! electron
    endif
    do k=ntotal,knew,-1 !Move up other species, to make place
      call ainspec_cpnml(k,k+1)
    enddo
    do k=1,ntotala !Namelist data that are species indices
      if (nkconro(k) >= knew) nkconro(k)=nkconro(k)+1
    enddo
    nmax=nmax+1
    ntotal=ntotal+1
    call ainspec_cpnml(kg,knew)
    kspeci(2,knew)="maxwell"
    kpress(knew)="disabled" !Pressure is counted in general species
    if (lroot) then
      write(*,*)
      write(*,*)'ainspec: colmodl=3. Added Maxwellian species k=',knew
      write(*,*)' with data of general species k=',kg,'  ', &
        kspeci(1,kg)
      write(*,*)' Now, nmax=',nmax
    endif
10  continue
  enddo ! kg

  return
end subroutine ainspec_addmaxw

!=======================================================================
!=======================================================================
subroutine ainspec_cpnml(k1,k2)
  use input_m
  use mesh_m
  use surf_m
  integer :: k1, k2

!..................................................................
!     SF[2026-12-27] Copy namelist data of species k1 to species k2.
!     Has to include every namelist array with dimension ntotala
!     [see input_m.f90], except nkconro.
!..................................................................

  bnumb(k2)=bnumb(k1)
  fmass(k2)=fmass(k1)
  kspeci(1,k2)=kspeci(1,k1)
  kspeci(2,k2)=kspeci(2,k1)
  kpress(k2)=kpress(k1)
  kfield(k2)=kfield(k1)
  npwr(k2)=npwr(k1)
  mpwr(k2)=mpwr(k1)
  reden(k2,:)=reden(k1,:)
  temp(k2,:)=temp(k1,:)
  denpar(k2,:)=denpar(k1,:)
  temppar(k2,:)=temppar(k1,:)
  enein(:,k2)=enein(:,k1)
  enein_t(:,k2,:)=enein_t(:,k1,:)
  redenc(:,k2)=redenc(:,k1)
  redenb(:,k2)=redenb(:,k1)
  tempc(:,k2)=tempc(:,k1)
  tempb(:,k2)=tempb(:,k1)

  return
end subroutine ainspec_cpnml

!=======================================================================
!=======================================================================
subroutine ainspec_copy
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use param_m, only: dp
  integer :: kg, km, ll
  real(dp) :: sumd, sumn

!..................................................................
!     SF[2026-12-27] Determine which Maxwellian species are only a copy
!     of a general species (the usual setup for colmodl=1 or 3):
!     same charge and mass, and same input density profile, to 1%.
!     Such species must be counted once in sums over all ions, like
!     Zeff.  If the density is different, for example general D from
!     NBI together with a thermal D plasma, they are different
!     particles, and both are counted.
!     Determined once, at the first call, which has to be at n=0 when
!     reden() is set from input for all species, i.e. before
!     diaggnde changes reden() of the general species.
!..................................................................

  integer :: idone
  save idone
  data idone /0/

  if(idone == 1) return
  idone=1
  kg_copy=0
  do km=ngen+1,ntotal
    do kg=1,ngen
      if(bnumb(kg) == bnumb(km) .and. &
        abs(fmass(kg)-fmass(km)) < 1d-3*(fmass(kg)+fmass(km)))then
        sumd=zero
        sumn=zero
        do ll=1,lrzmax
          sumd=sumd+abs(reden(kg,ll)-reden(km,ll))
          sumn=sumn+abs(reden(km,ll))
        enddo
        if(kg_copy(km) == 0 .and. sumd <= 0.01*sumn .and. &
           .not.ANY(kg_copy(ngen+1:km) == kg)) kg_copy(km)=kg
      endif
    enddo
  enddo

  return
end subroutine ainspec_copy

end module ainspec_mod
