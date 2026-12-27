c
c
      subroutine ainspec
      implicit integer (i-n), real*8 (a-h,o-z)

c.......................................................................
c     Determine 
c     kelecg = the index of the general species electrons (0,if none). 
c     kelecm = the background Maxwellian species electrons (0,if none).
c     kionn =  1st ionic species (be it general or background species).
c     kelec = kelecg (if kelecg>0) or  kelec = kelecm (if kelecg=0)
c     niong = number of general species ions
c     kiong(1:niong) = index of general ion specie (otherwise 0 for 1:ngen)
c     kiongg(k=1:ngen) = k if an ions species, otherwise 0.
c     nionm = number of ion background Maxwellian species.
c     kionm(1:nionm) = Maxwellian ion specie indices (otherwise 0).
c
c     There must be at least one electron and  
c     one ionic species present.
c
c    From cqlinput_help:
c    In the following, the index (k) refers to the species.
c    If 1 .le. k .le. ngen, then k is a general (time-advanced) species.
c    k.gt.ngen means species k is background Maxwellian.
c    In k order, the general (non-Maxwellian time advanced species) 
c    come before the background species. Electrons and
c    ions can be mixed, and any species can be represented
c    simultaneously as a general and a background species.
c    If there is more than one general species ions, they must 
c    not be separated in k by the electron species 
c    (i.e., put general electrons at front or back of 
c    the general ion species).
c    If there is more than one Maxwellian ion, then they must
c    not be separated in k by the electron species.   If more than
c    one of the ion species has the same charge number bnumb(), (e.g.,
c    H+, D+, and/or T+) then they should be placed successively at the
c    beginning of the Maxwellian ion species.

c.......................................................................

      include 'param.h'
      include 'comm.h'
CMPIINSERT_INCLUDE

      ntotal=ngen+nmax

      if (colmodl.eq.3) call ainspec_addmaxw !May increase nmax,ntotal
                                             !SF[2026-12-27]

      kelecg=0
CDIR$ NEXTSCALAR
      do 1000 k=1,ngen
        if (fmass(k) .lt. 1.d-27) then
          kelecg=k
          goto 1001
        endif
 1000 continue
 1001 continue
      kelecm=0
CDIR$ NEXTSCALAR
      do 1002 k=ngen+1,ntotal
        if (fmass(k) .lt. 1.d-27) then
          kelecm=k
          goto 1003
        endif
 1002 continue
 1003 continue
      if (kelecg.gt.0) then
        kelec=kelecg
      else
        kelec=kelecm
      endif
cBH180908      if (kelec.eq.0) call diagwrng(9)
      if (kelec.eq.0) then
CMPIINSERT_IF_RANK_EQ_0
         WRITE(*,*)
         WRITE(*,*) 'WARNING: Unphysical plasma, only one species.'
         WRITE(*,*)
CMPIINSERT_ENDIF_RANK
      endif

         
      kionn=0
CDIR$ NEXTSCALAR
      do 1005 k=1,ntotal
        if (fmass(k).gt.1.d-27) then
          kionn=k
          goto 1006
        endif
 1005 continue
 1006 continue
      do 1007 k=1,ngen
        kspeci(2,k)="general"
 1007 continue
      do 1008 k=ngen+1,ntotal
        kspeci(2,k)="maxwell"
 1008 continue

      niong=0
      do 1009  k=1,ngena
        kiong(k)=0
        kiongg(k)=0
 1009 continue
c     Electron mass is 9.1e-28 grams. Use this to distinguish ions.
      do 1010  k=1,ngen
        if (fmass(k).gt.1.d-27 .and. kspeci(2,k).eq."general") then
          niong=niong+1
          kiong(niong)=k
          kiongg(k)=k
        endif
 1010 continue
      nionm=0
      do 1011 k=1,nmaxa
        kionm(k)=0
 1011 continue
      do 1012 k=ngen+1,ntotal
        if (fmass(k).gt.1.d-27 .and. kspeci(2,k).eq."maxwell") then
          nionm=nionm+1
          kionm(nionm)=k
        endif
        if(fmass(k).eq.1.e-29)then !YuP[2022-05-31] added warning
          !Note that fmass(k)=1.e-29 is set in aindflt
          !It is possible that user sets nmax=2 (and ngen=1, for example),
          !while the intention is to use only one Maxw.species,
          !and then the values are not set for fmass(k=3)
CMPIINSERT_IF_RANK_EQ_0
          WRITE(*,*)
          WRITE(*,*)'WARNING: fmass/bnumb not set in cqlinput for k=',k
CMPIINSERT_ENDIF_RANK
          !Maybe better stop the run? 
          STOP 'fmass/bnumb not set in cqlinput for this k; check nmax'
        endif
 1012 continue

cBHTemp      if (kionn.eq.0) call diagwrng(9)
      if (kionn.eq.0) then
CMPIINSERT_IF_RANK_EQ_0
         WRITE(*,*)
         WRITE(*,*) 'WARNING: Unphysical plasma, only one species.'
         WRITE(*,*)
CMPIINSERT_ENDIF_RANK
      endif

CMPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)
      WRITE(*,*)'ainspec: ngen,nmax,ntotal',
     +                    ngen,nmax,ntotal
      WRITE(*,*)'ainspec: kelecg,kelecm,kelec',
     +                    kelecg,kelecm,kelec
      WRITE(*,*)'ainspec: niong,kiong(1:niong)',niong,kiong(1:niong)
      if(nionm.gt.0)then ![2022-05-26] added nionm condition
        WRITE(*,*)'ainspec: nionm,kionm(1:nionm)',nionm,kionm(1:nionm)
      else
        WRITE(*,*)'ainspec: nionm=',nionm !Can be no Maxw.ions (only general)
      endif
      WRITE(*,*)'ainspec: nionm/kionm may be adjusted upwards when'
      WRITE(*,*)'ainspec:   iprozeff.ne."disabled"; see cqlinput_help'
      WRITE(*,*)
CMPIINSERT_ENDIF_RANK


      !YuP[2022-05-31] Added more verification for species.
      !In the list of kg (general sp.) and list of km (Maxw.sp.)
      !identify same species (in km list, the species 
      !can be repeated in case of colmodl=3 runs)
      call ainspec_same !-> km_same,kg_same
      
      if(colmodl.eq.0)then !Fully non-linear: there should be no duplicates
        ! of general species in km list (Maxwellian list).
        if( sum(km_same).ne.0 ) then ! or sum(kg_same).ne.0
CMPIINSERT_IF_RANK_EQ_0
          WRITE(*,*)'For colmodl=0, no duplicate species are allowed.'
          WRITE(*,*)'Remove duplicate species from Maxwellian list,'
          WRITE(*,*)' or set kfield(k) to "disabled" '
CMPIINSERT_ENDIF_RANK
          !stop 'ainspec: colmodl=0'
          do kg=1,ngen ! General species list
             km=km_same(kg) !Duplicate species in Maxwellian list
             if(km.eq.0) cycle !SF[2026-12-27] wrote to kfield(0)
             kfield(km)='disabled'
CMPIINSERT_IF_RANK_EQ_0
             WRITE(*,*)'For km=',km,' resetting kfield(km) to disabled'
CMPIINSERT_ENDIF_RANK
          enddo
        endif 
      endif

      if(colmodl.eq.3)then !Using P0 from Maxwellian duplicate.
        !Must have EACH general species duplicated in Maxw.list
        ![presently, colmodl is NOT a func. of species number].
        do kg=1,ngen
          if (km_same(kg).eq.0) then
CMPIINSERT_IF_RANK_EQ_0
            WRITE(*,*)'For colmodl=3 '
            WRITE(*,*)'add Maxwellian duplicate for general species=',kg
CMPIINSERT_ENDIF_RANK
            !SF[2026-12-27] Should not get here: see ainspec_addmaxw
            stop 'ainspec: Add duplicate species to Maxwellian list'
          endif
        enddo
      endif
      !YuP[2022-01-12] Done/Added more verification for species.

      return
      end


c=======================================================================
c=======================================================================
      subroutine ainspec_same
      implicit integer (i-n), real*8 (a-h,o-z)

c..................................................................
c     Identify same species in the general and the Maxwellian lists.
c     If none are found, km_same and kg_same are 0.
c     SF[2026-12-27] Separated from ainspec, to use it again after 
c     species are added to the Maxwellian list.
c..................................................................

      include 'param.h'
      include 'comm.h'

      km_same=0
      kg_same=0
      do kg=1,ngen ! General species list
      do km=ngen+1,ntotal ! Maxwellian list
         if(bnumb(kg).eq.bnumb(km))then
         if(abs(fmass(kg)-fmass(km)).lt.1d-3*(fmass(kg)+fmass(km)))then
              ! 'kg' and 'km' are same species.
              km_same(kg)=km ! pointing from kg to km
              kg_same(km)=kg ! pointing from km to kg
         endif
         endif
      enddo
      enddo

      return
      end


c=======================================================================
c=======================================================================
      subroutine ainspec_addmaxw
      implicit integer (i-n), real*8 (a-h,o-z)

c..................................................................
c     SF[2026-12-27] For colmodl=3.
c     With colmodl=3, the P_0 part of the collisions of general species 
c     with themselves (and with each other) comes from a Maxwellian
c     species of same kind, and is lost if there is none. Before, the
c     user had to add it to the namelist.  Now, if a general species has
c     no such Maxwellian species in the namelist, it is added here, with
c     all namelist data (density, temperature,..) of the general
c     species. This gives the same run as if it were in the namelist
c     [with kpress(k)="disabled", to count its pressure once].
c     If there is one in the namelist, it is used and nothing is added,
c     also when its density is different from the general species.
c
c     Place in the Maxwellian list: ions go before the other Maxwellian 
c     species, in the order of general species [needed if 
c     iprozeff.ne."disabled", see tdxinitl], electrons go at the end.
c     So, ions are not separated by electrons.
c
c     To omit self-collisions, use kfield(k)="disabled" for the general 
c     species k: it is then also set for the added species.
c..................................................................

      include 'param.h'
      include 'comm.h'
CMPIINSERT_INCLUDE
      integer kadd(ngena)

      call ainspec_same !-> km_same(1:ngen), for species in namelist

      do kg=1,ngen
        kadd(kg)=0
        if (km_same(kg).eq.0) then
          kadd(kg)=1
c         A species of same charge and nearly same mass (within 5%) is 
c         probably meant to be the same. Adding one more would count
c         self-collisions twice.
          do km=ngen+1,ntotal
            if (bnumb(kg).eq.bnumb(km) .and. 
     +        abs(fmass(kg)-fmass(km)).lt.0.05*fmass(kg)) then
CMPIINSERT_IF_RANK_EQ_0
              WRITE(*,*)'ainspec: general species k=',kg,
     +          ' and Maxwellian species k=',km
              WRITE(*,*)' have same bnumb, but fmass=',
     +          fmass(kg),fmass(km)
              WRITE(*,*)' If it is the same species, set same fmass.'
CMPIINSERT_ENDIF_RANK
              stop 'ainspec: colmodl=3, check fmass of same species'
            endif
          enddo
        endif
      enddo

      kpos=ngen !Position of Maxwellian for the previous general ion
      do kg=1,ngen
        if (kadd(kg).eq.0) then
          if (fmass(kg).gt.1.d-27) then
            call ainspec_same
            kpos=max(kpos,km_same(kg))
          endif
          goto 10
        endif
        if (nmax.ge.nmaxa) then
CMPIINSERT_IF_RANK_EQ_0
          WRITE(*,*)'ainspec: colmodl=3 needs a Maxwellian species'//
     +      ' for general k=',kg
          WRITE(*,*)' but nmax would exceed nmaxa=',nmaxa
CMPIINSERT_ENDIF_RANK
          stop 'ainspec: colmodl=3, increase nmaxa in param.h'
        endif
        if (fmass(kg).gt.1.d-27) then 
          knew=kpos+1    ! ion
          kpos=knew
        else
          knew=ntotal+1  ! electron
        endif
        do k=ntotal,knew,-1 !Move up other species, to make place
          call ainspec_cpnml(k,k+1)
        enddo
        do k=1,ntotala !Namelist data that are species indices
          if (nkconro(k).ge.knew) nkconro(k)=nkconro(k)+1
        enddo
        nmax=nmax+1
        ntotal=ntotal+1
        call ainspec_cpnml(kg,knew)
        kspeci(2,knew)="maxwell"
        kpress(knew)="disabled" !Pressure is counted in general species
CMPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)
        WRITE(*,*)'ainspec: colmodl=3. Added Maxwellian species k=',knew
        WRITE(*,*)' with data of general species k=',kg,'  ',
     +    kspeci(1,kg)
        WRITE(*,*)' Now, nmax=',nmax
CMPIINSERT_ENDIF_RANK
 10     continue
      enddo ! kg

      return
      end


c=======================================================================
c=======================================================================
      subroutine ainspec_cpnml(k1,k2)
      implicit integer (i-n), real*8 (a-h,o-z)

c..................................................................
c     SF[2026-12-27] Copy namelist data of species k1 to species k2.
c     Has to include every namelist array with dimension ntotala
c     [see name_decl.h], except nkconro.
c..................................................................

      include 'param.h'
      include 'comm.h'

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
      end


c=======================================================================
c=======================================================================
      subroutine ainspec_copy
      implicit integer (i-n), real*8 (a-h,o-z)

c..................................................................
c     SF[2026-12-27] Determine which Maxwellian species are only a copy
c     of a general species (the usual setup for colmodl=1 or 3): 
c     same charge and mass, and same input density profile, to 1%.
c     Such species must be counted once in sums over all ions, like
c     Zeff.  If the density is different, for example general D from
c     NBI together with a thermal D plasma, they are different 
c     particles, and both are counted.
c     Determined once, at the first call, which has to be at n=0 when 
c     reden() is set from input for all species, i.e. before 
c     diaggnde changes reden() of the general species.
c..................................................................

      include 'param.h'
      include 'comm.h'
      integer idone
      save idone
      data idone /0/

      if(idone.eq.1) return
      idone=1
      kg_copy=0
      do km=ngen+1,ntotal
      do kg=1,ngen
         if(bnumb(kg).eq.bnumb(km) .and.
     +     abs(fmass(kg)-fmass(km)).lt.1d-3*(fmass(kg)+fmass(km)))then
            sumd=zero
            sumn=zero
            do ll=1,lrzmax
               sumd=sumd+abs(reden(kg,ll)-reden(km,ll))
               sumn=sumn+abs(reden(km,ll))
            enddo
            if(kg_copy(km).eq.0 .and. sumd.le.0.01*sumn .and.
     +         .not.ANY(kg_copy(ngen+1:km).eq.kg)) kg_copy(km)=kg
         endif
      enddo
      enddo

      return
      end
