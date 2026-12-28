!
subroutine ainsetva(kopt)
  use param_m
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use freya_m
  use mpi_m
  use plot_m
  use solver_m
  use trans_m
  implicit none
  integer :: i, ib, ii, ikrf, ipresent, it, j, jtm, k, kbsp, kk, krf, ks, kss, l, ll, &
    lu, lusphave, n_files, ndif_bnumb, ny
  real(dp) :: t_data
  integer :: kopt !IN
  !YuP[2024-02-27] added kopt, so that ainsetva is called twice:
  !kopt=1 - verify all vars NOT related to FREYA,
  !kopt=2 - verify vars ONLY related to FREYA.
  !Reason: originally, ainsetva was called once,
  !BEFORE frset and frnfreya
  !where the values of frmodp, etc., are defined.
  !This could result in wrong outcome.
  !Now it is called again, after frnfreya, with kopt=2.
  character(8) :: eqmirror

  save

!.......................................................................
!     This routine sets auxiliary values which depend on
!     input variables.
!     Should be called after reading the namelist setup
!     (not after setup0).
!     Also, it checks some namelist variables for consistency,
!       and resets some if necessary.
!.......................................................................

!
  character(6) :: cdum !local
  real(dp) :: nbeams1p(kb),kblspecp(kb)

!.......................................................................
!     0. Check for consistency of some parameter settings
!        (in param.h).
!......................................................................
!MPIINSERT_IF_RANK_EQ_0
  WRITE(*,*)''
  WRITE(*,*)'In ainsetva.  kopt=',kopt
!MPIINSERT_ENDIF_RANK


  if(kopt == 2) goto 222 ![2024-02-27] added kopt=1/2 logic


  if (lrorsa /= max(lrza,lsa)) &
       stop 'check consistency of lrorsa in param.h'

!BH081106:Found following condition leads to overwrite.
!BH081106:For cqlpmod.ne.enabled, could check code to see how
!BH081106:essential the condition is.

  if (nefitera < 2) stop 'Coding assumes nefitera.ge.2'

!.......................................................................
!l    1. check and define some mesh values
!.......................................................................

!     cannot run CQL3D with lrzmax>lrz (only CQL or CQLP)
  if (lrzdiff == "enabled" .and. transp == "enabled" .and. &
    cqlpmod /= "enabled") call diagwrng(17)
  if (lsdiff == "enabled" .and.  transp == "enabled" .and. &
    cqlpmod == "enabled") call wpwrng(4)
  if (lrzdiff == "enabled" .and. partner == "selene") WRITE(*, &
    '("WARNING: partner=selene and lrzdiff=enabled not checked")')

  if (urfmod /= "disabled" .and. meshy == "fixed_mu") &
    call diagwrng(19)

    !The above limitation - is it because of call pack() limitation?
    !subr. pack() is not used anymore.
    !YuP[2024-04-24] Removing this limitation -
    !now CQL3D is using pack16() only,
    !which has a much higher limit (32768).


!     storage problem for calc of parallel distn function, if
!     lrz.gt.lz
  if ((pltprpp == "enabled" .or.  knockon /= "disabled") .and. &
       lrz > lz) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'ainsetva/pltprpp:  lrz=', lrz, ' lz=', lz
    WRITE(*,*)'Need lrz.le.lz for pltprpp or knockon enabled'
!MPIINSERT_ENDIF_RANK
    lz=lrz
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'WARNING: lz is reset to lrz=', lrz
!MPIINSERT_ENDIF_RANK
  endif


  if ((iy/2)*2 /= iy) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,220)
!MPIINSERT_ENDIF_RANK
220 format(//,'WARNING:  Making iy even, increasing by 1',//)
    iy=iy+1
  endif

  iyh=iy/2
  jxm1=jx-1
  jxp1=jx+1
  iyp1=iy+1
  iyjx=iy*jx
  iyjxp1=iy*(jx+1)
  iyp1jx=(iy+1)*jx
  iyjx2=(iy+2)*(jx+2)


  if (ndeltarho /= "disabled".and. (nt_delta/2)*2 /= nt_delta) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,223)
!MPIINSERT_ENDIF_RANK
223 format(//,'WARNING:  Making nt_delta even, increasing by 1',//)
    nt_delta=nt_delta+1
  endif


  if (ndeltarho /= "disabled") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,224)
!MPIINSERT_ENDIF_RANK
224 format(//,'WARNING: ndeltarho.ne."disabled"',/ &
              '         Remember that baviorbt (taunew=enabled)',/ &
              '         is setup with nii=1. Consider nii.gt.1',//)
  endif

  if (ndeltarho /= "disabled".and. taunew /= "enabled") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,225)
!MPIINSERT_ENDIF_RANK
225 format(//,'ERROR:  Presently ndeltarho calls are only setup',/ &
              '        for taunew=enabled',//)
    STOP
  endif

  if (ndeltarho /= "disabled".and. lrzdiff /= "disabled") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,226)
!MPIINSERT_ENDIF_RANK
226 format(//,'ERROR:  ndeltarho feature not setup for setup',/ &
              '        for lrzdiff.ne."disabled"',//)
    STOP
  endif

  if (ndeltarho /= "disabled".and. urfdmp == "secondd") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,227)
227 format(//,'ERROR:  Presently ndeltarho calls are only setup',/ &
              '        for urfdmp.ne.disabled',//)
    WRITE(*,228)
!MPIINSERT_ENDIF_RANK
228 format(//,'ERROR:  Resetting urfdmp="firstd"',/ &
              '         See cqlinput_help',//)
    urfdmp="firstd"
  endif



  if (ngen > ngena .or. nmax > nmaxa) call diagwrng(12)

!BH110330CMPIINSERT_IF_RANK_EQ_0
!BH110330CMPIINSERT_ENDIF_RANK
!BH110331CMPIINSERT_IF_RANK_EQ_0
!BH110331CMPIINSERT_ENDIF_RANK
  mxp1=mx+1
  if (njene > njenea) call diagwrng(16)

  do ll=1,lrors
    iy_(ll)=iy
    iyh_(ll)=iyh
    iyjx_(ll)=iyjx
  end do
  iymax=iy

  if (mod(jpxy,2) == 0) jpxy=jpxy-1

!.......................................................................
!     1.1 Check mx so no overwrite because of
!        tamt1ptr=temp1ptr, tamt2ptr=temp4ptr.
!        (Overwrite has already occured, but better to warn late
!        than not at all).
!        Similarly, will have overwrite if
!        jpxy*ipxy.gt.(iyp1+1)*(jxp1+1).
!.......................................................................

  if (jpxy*ipxy > iy*(jx+1)  .or. &
      jpxy*ipxy > (iy+1)*jx   ) then
    stop 'problem with jpxy*ipxy dimensioning'
  endif
!


!.......................................................................
!l    2. define effective time-step according to model
!.......................................................................

  do i=1,ndtr1a
    if (nondtr1(i) >= 0) then
      if (mod(nondtr1(i),nrstrt) /= 0) then
        nondtr1(i)=(mod(nondtr1(i),nrstrt)+1)*nrstrt
!MPIINSERT_IF_RANK_EQ_0
        WRITE(*,101) nondtr1(i),i
!MPIINSERT_ENDIF_RANK
101     format('WARNING: nondtr1(i) reset to ',i5,'  i=',i2)
      endif
    endif
    if (nondtr1(i) == n) dtr=dtr1(i)
  end do

  dtreff=dtr
  if (transp == "enabled") then
    dttr=dtr*nrstrt
    if (adimeth == "enabled") then
      dtreff=dtr
      nrstrt=1
      dttr=dtreff
    endif
    do k=1,ngen
      if (difus_type(k) == "neo_smpl" .and. k == kelecg) then
!MPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)"STOP: Not sensible to use ion neocl for e's"
!MPIINSERT_ENDIF_RANK
        STOP
      endif
    enddo
  endif

!     Time-dep radial transport multipliers
  do k=1,ngena
    drrt(k)=one
    drt(k)=one
  enddo

  if (transp /= "enabled") nontran=0
  if (transp == "enabled" .and. adimeth == "enabled") then
    if (nonadi < nontran) nonadi=nontran
  endif

  if (ndifus_io_t > nbctimea) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)"STOP: ndifus_io_t.gt.nbctimea"
!MPIINSERT_ENDIF_RANK
    STOP
  endif

  !--------------------------------------------------------------
  ! For Method of deposition of impurity:
  if(pellet == 'enabled')then !for backward compatibility
    imp_depos_method='pellet' !YuP[2019-12-05]
    tstart_imp= pellet_tstart
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)"WARNING: Instead of pellet='enabled'/'disabled' use"
    WRITE(*,*)" imp_depos_method='pellet'/'instant'/'disabled'. "
    WRITE(*,*)" Setting imp_depos_method=",imp_depos_method
    WRITE(*,*)"WARNING: Instead of setting pellet_tstart value, "
    WRITE(*,*)" set tstart_imp value (in cqlinput)."
    WRITE(*,*)" Setting tstart_imp to pellet_tstart=",tstart_imp
    WRITE(*,*)"WARNING: imp_ne_method is set to ",imp_ne_method
!MPIINSERT_ENDIF_RANK
  endif
  !--------------------------------------------------------------

!.......................................................................
!l    3. Check and adjust species if iprozeff.ne."disabled"
!.......................................................................

  if (iprozeff /= "disabled") then
    !  iprozeff =
    != "parabola","prbola-t", "spline"  or "spline-t", then this
    ! option gives ion densities so as to achieve a given zeff
    ! radial profile, consistent with charge neutrality and the
    ! given electron density profile.
    if((imp_depos_method /= 'disabled').and.(kelec /= 0))then
    !YuP[2020-06-24] Changed (gamafac.eq."hesslow") to (imp_depos_method.ne.'disabled')
    !   [a more general logic]
      iprozeff='disabled'
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'ainsetva: For (imp_depos_method.ne."disabled") '
      WRITE(*,*)'   and (kelec.ne.0), iprozeff is reset to',iprozeff
!MPIINSERT_ENDIF_RANK
        !YuP[2019-09-18] Density of electrons and Zeff
        ! will be calculated consistently:
        ! ne will be found from reden() of ions(kion) and from
        ! dens_imp(kstate,lr) of additional ions (from pellet, etc.)
    endif ! (imp_depos_method.ne.'disabled')
  endif

  if (iprozeff /= "disabled") then  !endif at line 285
    !  iprozeff =
    != "parabola","prbola-t", "spline"  or "spline-t", then this
    ! option gives ion densities so as to achieve a given zeff
    ! radial profile, consistent with charge neutrality and the
    ! given electron density profile.

!       Check for electrons
    if (kelec == 0) stop 'ainsetva: need electron species'
!       Check for at least one maxwellian ion.  For the
!       case of only general species ions, could adjust code slightly.
    if (nionm == 0) &
       stop 'ainsetva: need at least one maxwellian ion species'

!
!     Check number of ion Maxwl species with different bnumb.
    if (nionm < 1) stop 'ainsetva: ion species problem: nionm.lt.1'
    ndif_bnumb=1
    do k=2,nionm
      if (abs(bnumb(kionm(k))/bnumb(kionm(1))-1.) > 0.01) &
           ndif_bnumb=ndif_bnumb+1
    enddo



    if (ndif_bnumb == 1) then
!         add a species
      nionm=nionm+1
      if (nionm > nmaxa) stop 'ainsetva:  check nmaxa'
      kionm(nionm)=kionm(nionm-1)+1
      ntotal=ntotal+1
      nmax=nmax+1
      if (kelecm > kionm(1)) then   ! Move up electron data
        kelecm=kelecm+1
        fmass(kelecm)=fmass(kelecm-1)
        bnumb(kelecm)=bnumb(kelecm-1)
        kspeci(1,kelecm)=kspeci(1,kelecm-1)
        kspeci(2,kelecm)=kspeci(2,kelecm-1)
        reden(kelecm,0)=reden(kelecm-1,0)
        reden(kelecm,1)=reden(kelecm-1,1)
        do ll=1,njene
          enein(ll,kelecm)=enein(ll,kelecm-1)
        end do
        temp(kelecm,0)=temp(kelecm-1,0)
        temp(kelecm,1)=temp(kelecm-1,1)
        !YuP[2025-12-12] Also need to move up powers npwr and mpwr:
        mpwr(kelecm)=mpwr(kelecm-1) !For T_e_maxw
        npwr(kelecm)=npwr(kelecm-1) !For T_e_maxw
        if (nbctime /= 0) then
          do jtm=1,nbctime
            redenc(jtm,kelecm)=redenc(jtm,kelecm-1)
            redenb(jtm,kelecm)=redenb(jtm,kelecm-1)
            tempc(jtm,kelecm)=tempc(jtm,kelecm-1)
            tempb(jtm,kelecm)=tempb(jtm,kelecm-1)
          enddo
        endif
      endif
      if (kelec > kionm(1))  kelec=kelec+1
      fmass(kionm(nionm))=2.*100.*1.676e-24 !YuP:suggested to use "200*proton" here
      bnumb(kionm(nionm))=100.
      kspeci(1,kionm(nionm))="impurity"
      kspeci(2,kionm(nionm))="maxwell"
      if (nbctime /= 0) then
        do jtm=1,nbctime
          redenc(jtm,kionm(nionm))=1.    !Nominal value, to
          redenb(jtm,kionm(nionm))=1.    !be reset with zeff.
          tempc(jtm,kionm(nionm))=tempc(jtm,kionm(nionm)-1)
          tempb(jtm,kionm(nionm))=tempb(jtm,kionm(nionm)-1)
        enddo
      endif
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'ainsetva: Impurity species added, k=',k
      WRITE(*,*)'ainsetva: bnumb=',bnumb(kionm(nionm))
      WRITE(*,*)'ainsetva: fmass/proton_mass=', &
                           fmass(kionm(nionm))/proton
!MPIINSERT_ENDIF_RANK
      call ainspec_same !Reset km_same,kg_same !SF[2026-12-27]
    elseif (ndif_bnumb == 2) then
      continue
    else ! ndif_bnumb ne.1, ne.2
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'ainsetva: iprozeff=', iprozeff
      WRITE(*,*)'ainsetva: ndif_bnumb=',ndif_bnumb
!MPIINSERT_ENDIF_RANK
      stop 'ainsetva: ion species problem. ndif_bnumb'
    endif

  endif  !On iprozeff.ne."disabled"

!.......................................................................
!     Reset parabolic profile specifiers for initial profile calc
!     if time-dependent profiles specified
!     BH171124: Actually, should now be using iprone="prbola-t" in
!               nbctime.ne.0 cases where time dependent profiles are
!               desired.  Will ask that cqlinput be checked.
!.......................................................................
  if (nbctime /= 0) then

     !YuP[2019-09-18] Moved this check (of T<0) from profiles.f.
     !Need to check just once, before start of simulation
    if(iprote == 'prbola-t' .or. iprote == 'spline-t')then
      do it=1,nbctime
        if (tempc(it,kelec) <= zero .and. tein_t(1,it) <= zero) then
          WRITE(*,*) "Time-dependent Te profile input problem at it=",it
          STOP 'Te<0'
        endif
      enddo
    endif
    !Assume any time dep in tempc is in first ion species.
    if(iproti == 'prbola-t' .or. iproti == 'spline-t')then
      do it=1,nbctime
        if (tempc(it,kionn) <= zero .and. tiin_t(1,it) <= zero) then
          WRITE(*,*) "Time-dependent Ti profile input problem at it=",it
          STOP 'Ti<0'
        endif
      enddo ! [2019-09-18]
    endif

    if (iprone == "parabola" .or. iprote == "parabola" &
       .or.iproti == "parabola" .or. iprozeff == "parabola" &
       .or.iproelec == "parabola" .or. iprovphi == "parabola" &
       .or. iprocur == "parabola"   ) then
       !YuP[2018-01-02] Added iprocur in the above if()then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'------------------------------------------------'
      WRITE(*,*) 'ainsetva: nbctime=',nbctime
      WRITE(*,*) 'If nbctime.ne.0: CHECK ipro*** settings.'
      WRITE(*,*) 'Some of them (or all) are set to "parabola" .'
      WRITE(*,*) 'Resetting those to time-dependent "prbola-t" '
      WRITE(*,*)
!MPIINSERT_ENDIF_RANK
      ! BH,YuP[2018-01-02] Added resetting of ipro*** values
      ! to "prbola-t", in case when the run
      ! is done with nbctime>0 (time-dependent profiles),
      ! but ipro*** values are set to "parabola".
!MPIINSERT_IF_RANK_EQ_0
!MPIINSERT_ENDIF_RANK
      if(iprote == "parabola") then
        iprote="prbola-t"
!MPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)'iprote is reset to "prbola-t" '
!MPIINSERT_ENDIF_RANK
      endif
      if(iproti == "parabola") then
        iproti="prbola-t"
!MPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)'iproti is reset to "prbola-t" '
!MPIINSERT_ENDIF_RANK
      endif
      if(iprozeff == "parabola") then
        iprozeff="prbola-t"
!MPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)'iprozeff is reset to "prbola-t" '
!MPIINSERT_ENDIF_RANK
      endif
      if(iproelec == "parabola") then
         !YuP[2020-04-13] No need to reset:   iproelec="prbola-t"
!MPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)'WARNING: nbctime>0 but iproelec.eq."parabola"'
        !YuP[2020-04-13] No need to reset: WRITE(*,*)'iproelec is reset to "prbola-t" '
!MPIINSERT_ENDIF_RANK
      endif
      if(iprocur == "parabola") then
        iprocur="prbola-t"
!MPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)'iprocur is reset to "prbola-t" '
!MPIINSERT_ENDIF_RANK
      endif
      if(iprovphi == "parabola") then
        iprovphi="prbola-t"
!MPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)'iprovphi is reset to "prbola-t" '
!MPIINSERT_ENDIF_RANK
      endif
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'------------------------------------------------'
!MPIINSERT_ENDIF_RANK
    endif
    ! Note that if(iprote.eq.'prb-expt' or 'spl-expt'), the above logic
    ! will NOT reset iprote to "prbola-t", and so
    ! the code will go into subr. profiles()
    ! no matter what the value of nbstime (0 or not).
    ! This is what we want - this case is treated in subr.profiles.
  endif ! (nbctime.ne.0)

  if (nbctime /= 0) then ! YuP[2018-01-02] Since ipro** are reset
    ! to "prbola-t" (above), this part is not needed anymore:
    if (iprone == 'parabola') then
      do k=1,ntotal
        reden(k,0)=redenc(1,k)
        reden(k,1)=redenb(1,k)
!MPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)'ainsetva WARN: nbctime>0, but iprone=parabola.'
        WRITE(*,*)'Setting reden(k,0) profiles from redenc(1,k)'
        WRITE(*,*)'Setting reden(k,1) profiles from redenb(1,k)'
        WRITE(*,*)'ainsetva: k,reden(k,0:1)=', &
                             k,reden(k,0),reden(k,1)
!MPIINSERT_ENDIF_RANK
      enddo
    endif
    if (iprote == 'parabola') then
      do k=1,ntotal
        if (k == kelecg .or. k == kelecm) then
          temp(k,0)=tempc(1,k) ! Note: tempc(1:nbctime,k)
          temp(k,1)=tempb(1,k)
        endif
      enddo
    endif
    if (iproti == 'parabola') then
      do k=1,ntotal
        if (k /= kelecg .and. k /= kelecm) then
          temp(k,0)=tempc(1,k)
          temp(k,1)=tempb(1,k)
        endif
      enddo
    endif
    if (iprozeff == 'parabola') then
      zeffin(0)=zeffc(1)
      zeffin(1)=zeffb(1)
    endif
    if (iprovphi == 'parabola') then
      vphiplin(0)=vphic(1)
      vphiplin(1)=vphib(1)
    endif
    if (iproelec == 'parabola') then
       !YuP[2020-04-13] No need to reset: elecfld(0)=elecc(1)
       !YuP[2020-04-13] No need to reset: elecfld(1)=elecb(1)
    endif
  endif !  on nbctime.ne.0


  !-----------------------------------------------------------------
  !BH,YuP[2021-01-21] Option to read data files.
  !(Initial purpose - coupling with NIMROD.
  ! Can be extended to coupling with other codes.)
  if(read_data == 'disabled')then
    continue ! Nothing to check here.
  elseif(read_data == 'nimrod')then !check that files are present
    ! Note: data files are declared as
    !character*128, dimension(1000) :: read_data_filenames
    ! Max number of files is 1000, for now.
    ! For coupling with NIMROD, each file contains data at one time slice.
    ! Therefore, it is recommended to match the max number of files
    ! with value of nbctimea [set in param.h]
    kopt=0 !Below: Only check the presence of files
    !and read the size of radial grid [top line in data files];
    n_files=0 ! Counter of files that are found, see below.
    njene=0 ! To be changed if at least one data file is found.
    do i=1,size(read_data_filenames)
      !Form a template for file name. !YuP[2021-04-06]
      ! Example: 'rycq019800.dat', so it is made of prefix 'rycq0',
      ! followed by 3-digit number and suffix '00.dat'
      ! Example: Use these variables in namelist:
      ! read_data_filenames_prefix='rycq0'
      ! read_data_filenames_suffix='00.dat'
      ! Max number of files is set by this range: 000:999,
      ! i.e. max 1000 files
      write(cdum,'(i0.3)') i-1 !Write the sequential number into a string
      !Note that we start with i-1=0,
      !because normally there is a file like rycq000000.dat
      read_data_filenames(i)= &
        TRIM(read_data_filenames_prefix) //TRIM(cdum)// &
        TRIM(read_data_filenames_suffix)  ! Filename is formed
      !Now try to read it:
      if(read_data_filenames(i) /= "notset")then
        !Try to read this file:
        call read_data_files(read_data_filenames(i),i, &
                                ipresent,t_data,kopt)
        !Note that the numbers in sequence of data files
        !may have gaps, like
        !  rycq020000.dat, rycq020500.dat, rycq021500.dat, ...
        !so that not all rycq0***00.dat will be present.
        if(ipresent == 0)then !could not find the file
!CMPIINSERT_IF_RANK_EQ_0
!CMPIINSERT_ENDIF_RANK
          continue
        else ! ipresent=1, which means: file is found
          n_files= n_files+1 ! Counter of data files.
          !Re-numerate this file, to have the list of only those
          !files that are present on disk :
          read_data_filenames(n_files)=read_data_filenames(i)
        endif
      endif
    enddo ! i
    if(n_files == 0)then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'read_data=',read_data,'  N. of data files=0'
!MPIINSERT_ENDIF_RANK
      STOP 'Set read_data_filenames(i) in cqlinput'
    else ! at least one file is found; Print the list:
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)' --- For read_data= ', TRIM(read_data)
      do i=1,n_files
        WRITE(*,*) &
          'i, read_data_filenames(i)=',i,TRIM(read_data_filenames(i))
      enddo
!MPIINSERT_ENDIF_RANK
    endif
    if(n_files > nbctimea)then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'read_data=',read_data,'  N. of data files=',n_files
      WRITE(*,*)'STOP: n_files > nbctimea. '
!MPIINSERT_ENDIF_RANK
      STOP 'Increase nbctimea in param.h'
    endif
    if(njene <= 1)then ! either no data found, or found data
      !with only one radial point (should have at least two?)
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'read_data=',read_data, &
        ' Found size of radial grid from data: njene=',njene
      WRITE(*,*)'STOP: njene is too small'
!MPIINSERT_ENDIF_RANK
      STOP 'Check data in read_data_filenames(i)'
    endif
    if(njene > njenea)then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'read_data=',read_data, &
        ' Found size of radial grid from data: njene=',njene
      WRITE(*,*)'STOP: njene > njenea. '
!MPIINSERT_ENDIF_RANK
      STOP 'Increase njenea in param.h'
    endif
    !Check that electrons is the general species
    if (kelecg == 0) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'For read_data=',read_data, &
        ' need general species = electrons'
!MPIINSERT_ENDIF_RANK
      STOP 'Need electron general species'
    endif
    !Check that there is one maxwellian ion, and it is D+.
    !NIMROD data has only one "main" ion species, D+.
    if (nionm == 0 .or. nionm >= 2) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'For read_data=',read_data, &
        ' need one ionic Maxwellian species = D+'
!MPIINSERT_ENDIF_RANK
      STOP 'ainsetva: need one maxwellian ion species'
    endif
    if ((kspeci(1,kionm(1)) /= 'd').and. &
        (kspeci(1,kionm(1)) /= 'D')      ) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'For read_data=',read_data, &
        ' need one ionic Maxwellian species = D+'
!MPIINSERT_ENDIF_RANK
      STOP 'ainsetva: need D+ maxwellian species'
    endif
    !If basic tests are passed, reset some of variables:
    nbctime=n_files ! Reset nbctime to number of data files.
    !This is only applicable for read_data.eq.'nimrod' case!
    !The data will be placed into corresponding arrays over ryain grid.
    !Reset options for profiles:
    iprone=  "spline-t" !To use enein_t(njenea,ntotala,nbctimea) array
    iprote=  "spline-t" !To use tein_t(njenea,nbctimea)
    iproti=  "spline-t" !To use tiin_t(njenea,nbctimea)
    iproelec="spline-t" !To use elecin_t(njenea,nbctimea)
    !The arrays are filled-in in subr.tdinitl.
    !On E field: in NIMROD file, E_data is labeled as "E.B/B",
    !so it is Eparallel. Reset efflag="parallel" :
    efflag="parallel"
    ! zeffin_t() is Not provided by NIMROD, use iprozeff='disabled'.
    iprozeff='disabled'
    !iprocur="spline-t"  !xjin_t() is Not provided by NIMROD
    !iprovphi="spline-t" !vphiplin_t() is Not provided by NIMROD
    ! Also reset radcoord:
    !YuP[2024-07-25] Added radcoord="polflx"
    !and "sqpolflx" (through psi_data)
    if((radcoord == 'rminmax').or. &
       (radcoord == 'polflx').or. &
       (radcoord == 'sqpolflx')    )then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'For read_data: radcoord=',radcoord
!MPIINSERT_ENDIF_RANK
    else
      stop 'read_data: use radcoord=rminmax or polflx or sqpolflx'
      !Before [2024-07-25] The only option: radcoord='rminmax'
      !In NIMROD data files, the major R grid is given, see r_data
    endif !radcoord
    imp_depos_method='disabled' !Just in case. Should not be used.
    if(transp == 'enabled')then
      !The values of Drr==d_rr() are set in
      !subr.profiles, at every time step,
      !using time-dependent data on dB/B
      !from NIMROD (other codes for coupling could be added).
      !Settings for namelist variable difusr,difus_rshape,difus_vshape,
      !difus_type are not relevant (not used).
      !For setting of pinch, we should avoid "simple" and "case1","case1n"
      if(pinch == "simple" .or. pinch == "case1" &
                           .or. pinch == "case1n" )then
        WRITE(*,*)'WARNING: For read_data=',read_data
        WRITE(*,*) &
          '  pinch can only be disabled,case2,case2n,case3,case3n'
        !YuP[2021-08] Still needs testing
        STOP 'ainsetva/wrong pinch setting'
      endif
    endif !transp
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)' ----------------------------------------- '
    WRITE(*,*)'WARNING: For read_data=',read_data
    WRITE(*,*) &
      ' values of iprone,iprote,iproti,iproelec are reset to spline-t'
    WRITE(*,*)'  efflag is set to   ',efflag
    WRITE(*,*)'  iprozeff is set to ',iprozeff
    WRITE(*,*)'  radcoord is set to ',radcoord
    WRITE(*,*) &
      'WARNING: Be sure imp_type is set to match NIMROD data',imp_type
    WRITE(*,*) &
      'Based on the list of data files [read_data_filenames]:'
    WRITE(*,*)'     nbctime is set to ',nbctime
    WRITE(*,*)'     njene is set to   ',njene
    WRITE(*,*)' ----------------------------------------- '
    WRITE(*,*)' '
!MPIINSERT_ENDIF_RANK
    !Value of imp_type should match NIMROD data files. Select from:
    !imp_type: 1->He,2->Be,3->C,4->N,5->Ne,6->Ar,7->Xe,8->W,9->B
  else !No other options, for now, but can be added later.
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'WARNING:  read_data=',read_data
    WRITE(*,*)'STOP: read_data can only be "disabled" or "nimrod" '
!MPIINSERT_ENDIF_RANK
    STOP 'namelist var. read_data  has wrong value'
  endif  ! read_data.eq.***
  !-----------------------------------------------------------------



!     Check only tmdmeth='method1', in case of "spline-t" profiles
  if (nbctime > 0) then
    if (      iprone == "spline-t" &
       .or. iprote == "spline-t" &
       .or. iproti == "spline-t" &
       .or. iprozeff == "spline-t" &
       .or. iproelec == "spline-t" &
       .or. iprocur == "spline-t" &
       .or. iprovphi == "spline-t") then
      if (tmdmeth /= "method1") then
!MPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)'Warning:  Re-setting tmdmeth=method1'
!MPIINSERT_ENDIF_RANK
        tmdmeth="method1"
      endif
    endif
!     Shift bctime() by bctshift (useful for restart runs with time-dep
!     namelist input data. bctime() can be shifted to zero time for
!     the restart.
    if (bctshift /= 0.d0) then
      do i=1,nbctimea
        bctime(i)=bctime(i)-bctshift
      enddo
    endif
  endif

!     Rescale bctime, if bctimescal.ne. 1.
  if (bctimescal /= 1.d0) then
    do i=1,nbctimea
      bctime(i)=bctimescal*bctime(i)
    enddo
  endif





!.......................................................................
!l    4. Numerical parameters
!
!l    4.1 Set non-valid flags and parameters related to CQLP
!.......................................................................

  if (cqlpmod /= "enabled" .or. transp /= "enabled") then
    !YuP commented:  sbdry="disabled" !YuP[2021-03-03] Why reset?
    !It is getting reset for CQLP, when transp="disabled".
    !YuP: Because of this reset, the problems happen in
    !subroutine wptrmuy (which is called for meshy="fixed_mu").
    !Example: iy=80, ls=80, then in wptrmuy we get
    ! iyhtr=iymax/2 = 40,
    ! ilshalf=ls = 80,   and then (line 67)
    ! iypass=iyhtr-ilshalf+1 = 40-80+1 = -39 ,
    ! a negative index going into mun(i).
    ! For (sbdry.eq."periodic") we have
    ! ilshalf=ls/2+1 = 41, then iypass=0
    !Probably CQLP settings should be adjusted,
    !to have iy/2 > ls-1 ?  Not sure...
  endif

  numclas=0 !For CQL3D, just in case (numclas should not be used)
  if (cqlpmod == "enabled") then
    if (lsmax >= 5) lz=lsmax ! Here: CQLP
    numclas=nummods/10 ! Here: CQLP
    numindx=mod(mod(nummods,10),5)
    if (numclas == 1 .and. transp == "enabled") then ! Here: CQLP
      if (updown /= "symmetry") call wpwrng(7)
      if (sbdry /= "periodic") call wpwrng(8)
      !For numclas.eq.1  ==> Be sure that ls is even:
      if ((ls/2)*2 /= ls) call wpwrng(9) ! "ls odd with 9<nummods<20"
      if ((lz/2)*2 /= lz) call wpwrng(10)
      !YuP: it seems that when numclas.eq.0, we still need ls to be even;
      !     the code crashes otherwise.
      !YuP[2021-03-12] commented if (jx.lt.iy) stop 'check rhspar/bndmats storage in comm.h'
      ! See wpalloc:
      !rhspar(0:2*ls+nbanda+1,jx,2)
      !bndmats(jx,0:ls+1,nbanda,2)
      !YuP[2021-03-12] Changed jx--> max(jx,iymax)
    endif
!     So far assumes lmidpln=1, otherwise, z, sz,psi, bmidpln, etc
!     should be redefined
!
    if (lmidpln /= 1) call wpwrng(3)
    lmdpln(:)=lmidpln !Here: CQLP case,  lmidpln=1
!     parallel transport related flags
    if (transp == "enabled") then
      if (nonelpr < nontran) nonelpr=nontran
      if (noffelpr > nofftran) noffelpr=nofftran
      if (numindx == 2 .and. numixts /= -1 .and. numixts /= 1) &
        call wpwrng(16)
      if (numindx == 4 .and. lmidvel /= 0) call wpwrng(17)
      if (meshy == "fixed_mu" .and. tfac < 0.0) then
        !YuP added warning message.
        !Problem noticed in subr. wptrmuy
        !(which is called for meshy="fixed_mu").
        !Example: iy=80, ls=80, then in wptrmuy we get
        ! iyhtr=iymax/2 = 40,
        ! ilshalf=ls = 80,   and then (line 67)
        ! iypass=iyhtr-ilshalf+1 = 40-80+1 = -39 ,
        ! a negative index going into mun(i).
        ! For (sbdry.eq."periodic") we have
        ! ilshalf=ls/2+1 = 41, then iypass=0
        !Probably CQLP settings should be adjusted,
        !to have iy/2 > ls-1 ?
        !For now, just print a warning
!MPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)'WARNING: For CQLP, advised to have iy/2 > ls-1'
!MPIINSERT_ENDIF_RANK
      endif
    endif ! transp in CQLP

!     flags for options not yet valid with CQLP
    if (colmodl == 4) call wpwrng(1)
    if (eoved /= 0.0) then !(default is -0.01)
!MPIINSERT_IF_RANK_EQ_0
      PRINT *,'CQLP: eoved changed to 0.0 (disabled)'
!MPIINSERT_ENDIF_RANK
      eoved=0.d0 !CQLP case
    endif
    implct="enabled"
    machine="toroidal"
    npa_diag="disabled"
    softxry="disabled"
    symtrap="disabled" !Here: CQLP
    urfmod="disabled"
    vlhmod="disabled"
    lh="disabled"
    ech="disabled"
    fw="disabled"
    syncrad="disabled"
    bremsrad="disabled"
    qsineut="disabled"
    pltlos="disabled"
    do k=1,ngen
      lossmode(k)="disabled"
      torloss(k)="disabled"
      do l=0,lrz
        tauegy(k,l)=0.0
      end do
    end do

    if(taunew == 'enabled')then !YuP[2021-03-10] added
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'WARNING: For CQLP, only taunew="disabled" is ready'
!MPIINSERT_ENDIF_RANK
      STOP 'CQLP: Use taunew="disabled" '
      !It will use subr.baviorbto
      ![to compute tau(i,lr_) and dtau(i,l,lr_) ]
      !YuP: Not sure it is really needed for CQLP;
      !It is used for plots of parallel distr.func.
    endif

  endif ! cqlpmod (CQLP part)

!.......................................................................
!l    4.2 Miscellaneous, Checks for Consistency...
!.......................................................................

  if (nstop > 99999) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)
    WRITE(*,*) 'If nstop greater than i5 format, then can'
    WRITE(*,*) 'obtain incorrect results from the code.'
    WRITE(*,*) 'Recode output of time step n for greater values.'
    WRITE(*,*)
!MPIINSERT_ENDIF_RANK
    stop
  endif


!     This is a zero-orbit-width version of cql3d. Thus, no
!     finite-orbit-width FOW effects included.  We keep fow
!     related namelist names for backward compatibility.
  if (fow /= 'disabled') then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)
    WRITE(*,*) "This is a ZOW version of cql3d."
    WRITE(*,*) "fow reset to 'disabled'"
    WRITE(*,*)
!MPIINSERT_ENDIF_RANK
  endif
  fow='disabled' ! just in case, reset anyway


  do k=1,ngen
    if(lossmode(k) == 'simplban' .or. &
       lossmode(k) == 'simplbn1' .or. &
       lossmode(k) == 'simplbn2'     ) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'For lossmode(k) banana losses, with NB it is '// &
        'ADVISEABLE to consistently use ndeltarho = enabled or freya'
      WRITE(*,*)'Check cqlinput_help for updates on this'
!MPIINSERT_ENDIF_RANK
    endif
    !YuP[01-2017] Adjusted/disabled simplbn1 and simplbn2
    !These new options do not work properly yet.
    !One of problems: Failure in ngen=2 multiURF tests
    !because subr. deltar is setup/called for one general species only,
    !and so all deltar* arrays are saved for k=1 gen.species only.
    !As a temporary measure, reset to simplban:
    if(lossmode(k) == 'simplbn1' .or. &
       lossmode(k) == 'simplbn2' ) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'lossmode(k)=simplbn1 or simplbn2 are not ready'
      WRITE(*,*)'--------- Resetting to simplban --------------'
!MPIINSERT_ENDIF_RANK
      lossmode(k)='simplban'
    endif ! YuP
  enddo ! k

!     Need to set tavg if f4d_out="tavg"
  if (f4d_out == "tavg" .and. tavg == "disabled") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'f4d_out=tavg, but tavg=disabled'
!MPIINSERT_ENDIF_RANK
    stop 'Need to set tavg values'
  endif

!     Expand eegy, if lrzmax.gt.1, and values at lr_=2 are zero.
!     (This is for convenience of input).

  do ny=1,negyrg-1
    do ii=1,2
      do kk=1,ngen
        if (eegy(ny,ii,kk,2) == zero) then
          do l=2,lrzmax
            eegy(ny,ii,kk,l)=eegy(ny,ii,kk,1)
          enddo
        endif
      enddo
    enddo
  enddo


  ntotal=ngen+nmax
  if (eqmod /= "disabled") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,399)
!MPIINSERT_ENDIF_RANK
399 format(' WARNING: psimodel set =spline, for eqmod.ne.disabled')
    psimodel="spline"
  endif
  !YuP[2020-01-29] Added , for eqmod="disabled"
  if (eqmod == "disabled" .and. (psimodel /= "spline")) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'For eqmod=', eqmod
    WRITE(*,399)
!MPIINSERT_ENDIF_RANK
3999 format(' WARNING: Strongly recommended to use psimodel=spline')
    !For example, Some arrays that are used in ampfmod calculations
    !in case of eqmod="disabled" are only setup when psimodel="spline"
  endif !YuP[2020-01-29]


  if (yreset == "enabled") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,400)
!MPIINSERT_ENDIF_RANK
400 format(' WARNING: yreset set disabled, Needs recommissioning')
    yreset="disabled"
  endif
  if (transp == "enabled" .and. soln_method /= "direct" .and. &
      tfac >= 0.) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'WARNING:  Resetting tfac=-1. for transp=enabled/' &
              //'soln_method not =direct'
!MPIINSERT_ENDIF_RANK
    tfac=-1.
  endif
  if (qsineut == "enabled") locquas="disabled"
!BH100517:  Not needed.      if (lrzmax.eq.1) nrstrt=0

  !YuP[2021-02-26] was:  if (lrzmax.eq.1 .and. meshy.ne."free") then
  if (lrzmax == 1 .and. (meshy /= "free") &
       .and.(cqlpmod /= "enabled") ) then
     !YuP[2021-02-26] added (cqlpmod.ne."enabled"):
     ! We need meshy=fixed_mu in case of CQLP run,
     ! and during such run we have lrzmax=1
    meshy="free"
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,'(/"  WARNING: meshy has been changed to ""free"" ",    &
    &    "as lrzmax=1 (does not work otherwise)"/)')
!MPIINSERT_ENDIF_RANK
  endif

  if (soln_method == "it3drv".and. meshy /= "fixed_y") then
    meshy="fixed_y"
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,'(/"  WARNING: meshy has been changed to ""fixed_y"" ", &
    &    "as soln_method=it3drv (does not work otherwise)"/)')
!MPIINSERT_ENDIF_RANK
  endif
  if (zero < rovera(1) .and. rovera(1) < 1.e-8) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,398)
!MPIINSERT_ENDIF_RANK
398 format(' WARNING: Resetting rovera(1) to minumum 1.e-8')
    rovera(1)=1.e-8
  endif
  if (ngauss <= 0) then
    analegco="enabled"
  else
    analegco="disabled"
  endif

  if (eqmod == "enabled") then
!MPIINSERT_IF_RANK_EQ_0
    if (psimodel == "axitorus") WRITE(*,403)
!MPIINSERT_ENDIF_RANK
403 format('WARNING: psimodel.eq.""axitorus"", see cqlinput_help')
    if (psimodel /= "spline") then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,401)
!MPIINSERT_ENDIF_RANK
401   format(' WARNING: psimodel set =""spline"" '// &
                        ' for eqmod=""enabled"" ')
      psimodel="spline"
    endif
  endif

  if (niong == 0 .and. sigmamod == "enabled") &
          stop 'set sigmamod=disabled'

  if (sigmamod == "enabled" .and. tandem == "enabled") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,402)
!MPIINSERT_ENDIF_RANK
402 format('WARNING:sigmamod set disabled,Commission tandem case')
    sigmamod="disabled"
  endif

  if(efswtch == "method2" .or. efswtch == "method3" .or. &
     efswtch == "method4") then
    if(iprocur == "prbola-t")then !YuP[2019-10-29]added if(..."prbola-t")
      if (totcrt(1) /= zero .and. xjc(1) == zero) &
        stop 'iprocur.eq."prbola-t": inconsistent totcrt(1),xjc(1)'
    endif
    if(iprocur == "spline-t")then !YuP[2019-10-29]Similar for "spline-t"
      if (totcrt(1) /= zero .and. xjin_t(1,1) == zero) &
        stop 'iprocur.eq."spline-t": inconsistent totcrt(1),xjin_t(1,1)'
    endif
  endif ! efswtch.eq."method2","method3","method4"

  if(iprozeff == "curr_fit")then !YuP[2019-10-29]added check
    if(totcrt(1) == zero)then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'For iprozeff=curr_fit, should have totcrt(1).ne.0.'
!MPIINSERT_ENDIF_RANK
      stop 'iprozeff=curr_fit but totcrt(1).eq.zero'
    endif
  endif

!BH170630: Changing lbdry="scale" to "consscal", following problem with
!BH170630: recent "scale" modification giving non-SS results, as pointed
!BH170630: out by Syun'ichi Shiraiwa (2017-06-23).
!BH170630: "consscal" conserves density at the v=0 boundary, and then
!BH170630: linearly rescales the distribution to obtain specified density.
     ! Note: it is not always a good idea to rescale the distr.func.
     ! Example: When there is a large-power NBI source,
     ! comparing to the initial background
     ! set in cqlinput. The value of xlndn00
     ! (in ratio(k,lr_)=xlndn00(k,lr_)/runden,
     ! which is the rescaling factor) is based
     ! on the initial density, so it does not include particles from NBI.
     ! And the value of runden (or sden) does include all sources.
     ! In such a case, it is better to use lbdry(k)="conserv"
   ! (Then the density of species k will increase.)
  do k=1,ngen
    if (lbdry(k) == "scale")  then
      lbdry(k)="consscal"
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,404) !YuP[2020-12-22] print only when resetting
!MPIINSERT_ENDIF_RANK
    endif
  enddo
404 format('WARNING:reset (as of 170630) lbdry="scale" to "consscal"')
  if (kelecg /= 0) then
    if (redenc(1,kelecg) /= zero .and. &
      lbdry(kelecg) /= "scale") then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,203)
!MPIINSERT_ENDIF_RANK
    endif
203 format('WARNING:lbdry(kelecg).ne.scale,'// &
         ' redenc(1,kelecg).ne.0.?')
  endif

  if (zeffc(1) /= zero .and. &
     (iprozeff /= "parabola" .and. iprozeff /= "prbola-t" &
                             .and. iprozeff /= "curr_fit") ) &
           stop 'inconsistent zeffc(1) and iprozeff'
           !BH,YuP[2019-10-31],[2020-11-01] Added iprozeff.ne."curr_fit"

  if (gamaset == zero .and. (ngen > 1.or.kelecg /= 1)) &
           stop 'inconsistent gamaset'

  if (nso > nsoa) &
           stop 'Check nso and nsoa'

  if (efiter == "enabled" .and. efswtch == "method1") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,204)
!MPIINSERT_ENDIF_RANK
    efiter="disabled" !The only option for efswtch.eq."method1"
  endif
204 format('WARNING: reset efiter=disabled, consistent with efswtch')

  if (efiter == "enabled" .and. efswtch == "method4") then
     !YuP[2019-10-29] Added, for method4, setting efiter to disabled. ok???
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,204)
!MPIINSERT_ENDIF_RANK
    efiter="disabled" !The only option for efswtch.eq."method4"
  endif

  if (efswtch == "method6") then
    if (efiter == "enabled" ) then
      !YuP[2022-03-10] Added, for method6, no need in iterations
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,204)
!MPIINSERT_ENDIF_RANK
      efiter="disabled" !The only option for efswtch.eq."method6"
    endif
    if (iproelec == 'spline-t' .or. iproelec == 'prbola-t')then
    !YuP[2022-03-10] Don't use time-dependent profiles for method6
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'efswtch.eq."method6" use iproelec=parabola or spline'
!MPIINSERT_ENDIF_RANK
      STOP
    endif
  endif ! efswtch.eq."method6"

  if (noncntrl /= 0 .and. (efswtch /= "method2" .and. &
       efswtch /= "method3")) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,205)
!MPIINSERT_ENDIF_RANK
    noncntrl=0
  endif
205 format('WARNING: resetting noncntrl=0, for efswtch as specified')

  if (locquas == "enabled" .and. negyrg < 1) then
     !SF[2026-12-27] The local electron density used by locquas is
     !in densz(,,negyrg,), last energy bin, which is for all
     !energies. With negyrg=0 [default], it was not calculated.
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'WARNING: resetting negyrg=1, for locquas=enabled'
!MPIINSERT_ENDIF_RANK
    negyrg=1
  endif
  if (negyrg > negyrga) stop 'check negyrg'

  if (negyrga > jx) stop 'check negyrga.le.jx, to use tam1,tam2'

  if (scatmod == "disabled".and.scatfrac /= 1.) then
    scatfrac=1.
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,206)
!MPIINSERT_ENDIF_RANK
  endif
206 format('WARNING: scatfrac set =1., for scatmod.eq.disabled')

  if (jfl > jx) then
    jfl=jx ! if jfl>jx, reset
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,207)
!MPIINSERT_ENDIF_RANK
  endif
207 format('WARNING: check jfl too big. Had to reset to jx (or jx-1)')

!BH180717:  noticed possible problem in fle, for knockon.eq.enabled:
  if ((knockon /= "disabled").and.(nonko <= nstop)) then
     !YuP[2020-12-22] Changed knockon.eq."enabled" to knockon.ne."disabled"
     !YuP[2020-12-22] Added (nonko.le.nstop)
     !In cqlinput, knockon could be set to 'enabled' (or other),
     !but effectively it is disabled because of large
     !value of nonko=10000 (example).
    if (jfl /= jx) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,230)
230   format(//,'WARNING for knockon calc: Need jfl=jx in fle',//)
!MPIINSERT_ENDIF_RANK
      jfl=jx
    endif
  endif
  !YuP[2020-12-22] Moved adjustment of jfl to odd value here:
  if (mod(jfl,2) == 0) jfl=jfl-1
  ! jfl needed to be odd because of jpxyh=(jfl+1)/2 in pltprppr.f
!MPIINSERT_IF_RANK_EQ_0
  WRITE(*,*)'ainsetva: jfl=', jfl
!MPIINSERT_ENDIF_RANK



  if (pltra /= "disabled" .and. knockon /= "enabled") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,208)
!MPIINSERT_ENDIF_RANK
  endif
208 format('WARNING: Could have pltra problem, knockon.ne."enabled"')

  if (tandem == "enabled" .and. pltlim /= 'x') then
    pltlim='x'
    pltlimm=1.0
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,209)
!MPIINSERT_ENDIF_RANK
  endif
209 format('WARNING: Resetting pltlim=x, for tandem=enabled')

  if (trapmod == "enabled" .and. trapredc > 0.95) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,210)
!MPIINSERT_ENDIF_RANK
  endif
210 format('WARNING:  Have had problems for trapredc.lt.0.99')


!BH131104:  ADD BUNCH more qualifications to use of ampfmod,
!BH131104:  ensuring not using conflicting code capabilites,
!BH131104:  for example, using with iterative electric field control.
  if (ampfmod == "enabled") then

    if(ampfadd == "add_bscd" .or. ampfadd == "neo+bscd")then
     !YuP[2019-12-26] Added ampfadd: make sure other settings
     !are consistent with certain settings of ampfadd.
      if(bootst /= "enabled")then
        bootst="enabled"
!MPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)'WARNING: For ampfadd=',ampfadd
        WRITE(*,*)'  Need bootst="enabled" and jhirsh=99; Resetting'
        WRITE(*,*)'  bootst=',bootst
!MPIINSERT_ENDIF_RANK
      endif
      if(jhirsh == 0)then ! Maybe better check that jhirsh.ne.99 ?
        jhirsh=99 !Note: tdboothi works for jhirsh=99 or 88
!MPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)'WARNING: For ampfadd=',ampfadd
        WRITE(*,*)'  Need bootst="enabled" and jhirsh=99; Resetting'
        WRITE(*,*)'  jhirsh=',jhirsh
!MPIINSERT_ENDIF_RANK
      endif
    endif !YuP[2019-12-26] done checking ampfadd

    if(soln_method == 'it3drv' .or. &
       soln_method == 'it3dv'      ) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'Warning: Setting soln_method=direct: for ampfmod'
      WRITE(*,*)'      Code not presently set up for it3dv/it3drv'
!MPIINSERT_ENDIF_RANK
      soln_method='direct'
    endif
    if (lrz /= lrzmax) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)
      WRITE(*,*)'STOP/ampfmod: Not good to use lrz.ne.lrzmax'
      WRITE(*,*)
!MPIINSERT_ENDIF_RANK
      stop
    endif
!BH131104:  NEED to increase boundary options/include t-dep Vphib.
    if ((iproelec == 'parabola' .or. iproelec == 'prbola-t').or. &
         (iproelec == 'spline')) then
       !YuP[2019-10-31] iproelec.eq.'spline-t' is not setup for ampfmod
      if (efswtch == "method1".and.tmdmeth == "method1") then
        continue
      else
!MPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)'ampfmod case only setup for efswtch=method1'
        WRITE(*,*)'STOP1: Incorrectly specd boundary elec fld'
!MPIINSERT_ENDIF_RANK
        stop 'STOP1/ampfmod'
      endif
    else
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'ampfmod setup for iproelec=parabola,spline,prbola-t'
      WRITE(*,*)'STOP2: Incorrectly specd boundary elec fld'
!MPIINSERT_ENDIF_RANK
      stop 'STOP2/ampfmod'
    endif

    if (iproelec == 'spline' .or.iproelec == 'spline-t') then
      if (abs(ryain(1)) > em10.or. &
          abs(ryain(njene)-1.d0) > em10) then
!MPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)'STOP Incorrectly specd ryain for ampfar case'
!MPIINSERT_ENDIF_RANK
        stop
      endif
    endif

    if (efflag /= "toroidal") then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'STOP: AmpFar assumes toroidal elec fld calc'
!MPIINSERT_ENDIF_RANK
      stop
    endif

    if (nlrestrt == "ncdfdist" .and. elecscal /= one) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'STOP: AmpFar restart assumes elecscal=1.'
!MPIINSERT_ENDIF_RANK
      stop
    endif

    if (nlrestrt == "ncdfdist" .and. nonampf /= 0) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'WARNING: AmpFar restart assumes nonampf=0'
!MPIINSERT_ENDIF_RANK
      nonampf=0
    endif

  endif  !On ampfmod

  if (ampfmod == "enabled".and.cqlpmod == "enabled") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)
    WRITE(*,*)'STOP: ampfmod.ne.enabled with cqlpmod.eq.enabled'
    WRITE(*,*)
!MPIINSERT_ENDIF_RANK
    stop
  endif

  if (nlrestrt == "ncdfdist" .or. nlrestrt == "ncregrid") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)
    WRITE(*,*)'WARNING: Check that did not have netcdfshort='
    WRITE(*,*)'         longer_f or lngshrtf'
    WRITE(*,*)
!MPIINSERT_ENDIF_RANK
  endif

  if(nlrestrt /= "disabled")then
     !YuP[2019-07-15] Added check/reset of chang and urfdmp settings.
     !With present definition of jchang() in subr. coefwti,
     !in case of chang.eq."noneg", the values of jchang may not be always
     !updated for each distr.function at a given time step.
     !Instead, they can be taken from previous time steps.
     !So, for a restart run, these values of jchang should be saved
     !together with values of distr.function, for the subsequent restart.
     !This is not done presently.
     !Until the values of jchang are saved for a restart,
     !or until the subr.coefwti is changed (for example, by enforcing
     ! updating jchang values at every time step),
     !here we simply reset the chang option to "enabled".
     !For chang="enabled", the values of jchang are all =jx.
    if(chang == "noneg")then
      chang="enabled" ! Reset, for restart runs
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)
      WRITE(*,*)'chang=noneg is not compatible with restart option'
      WRITE(*,*)'Resetting to enabled'
      WRITE(*,*)'Make sure that all initial runs also had same chang'
      WRITE(*,*)
!MPIINSERT_ENDIF_RANK
    endif
    !----------
    !YuP[2019-07-15] Check/reset urfdmp suitable for a restart run.
    ! Subr.urfavg (called for urfdmp="secondd") is not suitable
    ! for a restart run, because it requires averaging of f()
    ! over 3 time steps. So, if we want a restart run,
    ! we need to save data from those 3 time steps,
    ! or at least save the g_() function (set in urfavg) into *.nc file.
    ! So, in case of restart it is better to use urfdmp='firstd' ;
    ! then this subr. is not called.
    if(urfdmp == "secondd")then
      urfdmp="firstd" ! Reset, for restart runs
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)
      WRITE(*,*)'urfdmp=secondd is incompatible with restart option'
      WRITE(*,*)'Resetting to firstd'
      WRITE(*,*)'Make sure all initial runs also had urfdmp=firstd '
      WRITE(*,*)
!MPIINSERT_ENDIF_RANK
    endif
  endif

  if (nlwritf /= "disabled") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)
    WRITE(*,*)'WARNING: If this run to be restarted, ensure that'
    WRITE(*,*)'         netcdfshort .ne. longer_f or lngshrtf.'
    WRITE(*,*)'         Only save f at last time step'
    WRITE(*,*)'WARNING: Also, chang=noneg is incompatible '
    WRITE(*,*)'         with restart option.  Use chang=enabled '
    WRITE(*,*)'WARNING: Also, urfdmp=secondd is incompatible '
    WRITE(*,*)'         with restart option.  Use urfdmp=firstd '
    WRITE(*,*)
!MPIINSERT_ENDIF_RANK
    if (netcdfshort == "longer_f") netcdfshort="disabled"
    if (netcdfshort == "lngshrtf") netcdfshort="disabled"
  endif

  if (eseswtch == "enabled") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'STOP: eseswtch="enabled" is no longer in cql3d.'
    WRITE(*,*)'      cql3d-m has this option.'
!MPIINSERT_ENDIF_RANK
    stop 'ainsetva: eseswtch="enabled" is not available'
  endif

  if (bootcalc /= "disabled".and.lrzdiff /= "disabled") then
    stop 'bootcalc.ne.disabled .and. lrzdiff.ne.disabled'
  endif

  if (efswtch == "method5") then
    if (eqmod /= "enabled") stop 'Efswtch=method5,eqmod.ne.enabled'
    if (eqsource /= "eqdsk") then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,216)
!MPIINSERT_ENDIF_RANK
216   format('WARNING: efswtch=method5 with eqsource.ne.eqdsk',/, &
           'Not checked out')
    endif
    if (efflag /= "parallel") then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,219)
!MPIINSERT_ENDIF_RANK
219   format('WARNING: efswtch=method5 with efflag.ne.parallel',/, &
           'Could cause problems with RFP.  See cqlinput_help.')
    endif
  endif

  if (.not.(eqmod == "enabled" .and. eqsource == "eqdsk"))  then
    if (eqsym == "none") then
!MPIINSERT_IF_RANK_EQ_0
    !YuP[2020] the above message is obsolete; Now can handle any eqsym
!MPIINSERT_ENDIF_RANK
    endif
  endif


  !----- For Miller Equilibrium:   ---------------------------------
!**   REF: R.L. Miller et al., "Noncircular, finite aspect ratio, local
!**   equilibrium model", Phys. Plasmas, Vol. 5, No. 4, April 1998.
!**   Setup is done similar to COGENT version (MillerBlockCoordSysF.ChF)
!**   The difference is in units: COGENT uses [Tesla, meters],
!**   while CQL3D uses [Gauss, cm].
  if (eqsource == "miller")  then

    if(eqmod /= "enabled")then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)
      WRITE(*,*)'For Miller equilibr.: Set eqmod="enabled" '
!MPIINSERT_ENDIF_RANK
      stop
    endif

    if(fpsimodl /= "constant") then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)
      WRITE(*,*)'For Miller equilibr.: Set fpsimodl="constant" '
!MPIINSERT_ENDIF_RANK
      stop
    endif

    if(eqsym /= "none") then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)
      WRITE(*,*)'For Miller equilibr.: Set eqsym="none" '
      ! YuP: Need to check, maybe eqsym='avg_zmag' is also ok?
!MPIINSERT_ENDIF_RANK
      stop
    endif

!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)
    WRITE(*,*)'eq_miller_rmag=',eq_miller_rmag ! Magnetic axis: major radius coord [cm]
    WRITE(*,*)'eq_miller_zmag=',eq_miller_zmag ! Magnetic axis: vertical coord [cm]
    WRITE(*,*)'eq_miller_btor=',eq_miller_btor ! Tor field at Geom. center of LCFS [Gauss]
    WRITE(*,*)'eq_miller_radmin=',eq_miller_radmin   ! Plasma minor radius [cm]
    WRITE(*,*)'eq_miller_cursign=',eq_miller_cursign  ! Sign of Plasma Current [+1. or -1.]
    WRITE(*,*)'eq_miller_psimag=',eq_miller_psimag ! Pol.flux at magn.axis [cgs] Set as positive
    WRITE(*,*)'eq_miller_psilim=',eq_miller_psilim ! Pol.flux at LCFS
    WRITE(*,*)'eq_miller_psi_n=',eq_miller_psi_n ! n and m powers for PSI(r) profile as in
    WRITE(*,*)'eq_miller_psi_m=',eq_miller_psi_m ! PSI(r)= psilim + (psimag-psilim)*(1-(r/a)^n)^m
    WRITE(*,*)'eq_miller_deltaedge=',eq_miller_deltaedge ! Triangularity of LCFS (at r=radmin)
    WRITE(*,*)'eq_miller_kappa=',eq_miller_kappa  ! Vertical elongation (const for all surfaces)
    WRITE(*,*)'eq_miller_drr0=',eq_miller_drr0  ! dR0/dr  we assume Shafr.shift=-drr0*r
    WRITE(*,*)
!MPIINSERT_ENDIF_RANK

    if(abs(eq_miller_rmag) >= 1.d99) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'Set eq_miller_rmag in cqlinput'
!MPIINSERT_ENDIF_RANK
      stop  ! stop at all cores
    endif

    if(eq_miller_psimag <= eq_miller_psilim)then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'Set eq_miller_psimag > eq_miller_psilim'
!MPIINSERT_ENDIF_RANK
      stop  ! stop at all cores
    endif

    if(abs(eq_miller_btor) >= 1.d99) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'Set eq_miller_btor in cqlinput'
!MPIINSERT_ENDIF_RANK
      stop  ! stop at all cores
    endif

    if(abs(eq_miller_radmin) >= 1.d99) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'Set eq_miller_radmin in cqlinput'
!MPIINSERT_ENDIF_RANK
      stop  ! stop at all cores
    endif

    if(abs(eq_miller_psimag) >= 1.d99) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'Set eq_miller_psimag in cqlinput'
!MPIINSERT_ENDIF_RANK
      stop  ! stop at all cores
    endif

    if(abs(eq_miller_psilim) >= 1.d99) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'Set eq_miller_psilim in cqlinput'
!MPIINSERT_ENDIF_RANK
      stop  ! stop at all cores
    endif

    if(eq_miller_drr0 > 0.d0) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'Set eq_miller_drr0 as a negative value'
!MPIINSERT_ENDIF_RANK
      stop  ! stop at all cores
    endif

  endif
  ! See subr. eq_miller() for definition of surfaces and fields.
  !------------------------------------------------------------------



  eqmirror="disabled"
  if( eqsource == "eqdsk".and.machine == "mirror") then
    eqmirror="enabled"
  else
    eqmirror="disabled"
  endif
  if (eqsource == "mirror1" .or. eqmirror == "enabled") then ! YuP[03-2016]
    STOP 'eqsource=mirror1 is not available in this CQL3D version'
  endif ! (eqsource.eq."mirror1" .or. eqmirror.eq."enabled")


  if (nv > nva) then
    stop 'SXR: nv .gt. nva.  Also check length of XR input arrays.'
  endif

  if (transp == "enabled" .and. relaxden /= 1.) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,217)
!MPIINSERT_ENDIF_RANK
217 format('WARNING: transp.eq.enabled .and. relaxden.ne.1.',/, &
       '     relaxden defn changed from divisor to multiplier,',/, &
       '     BH: April 23, 2001')
  endif

!     Checking rya input (rzset.ne."disabled"):
  if (rzset /= "disabled") then
    if (rya(0) /= zero) then
      stop 'rya(0).ne.0. ==>  error in namelist input: rya(1)=?'
    endif
    if (lrz > 1) then
      do ll=2,lrz
        if ( (rya(ll)-rya(ll-1)) <= 0. ) stop 'Check rya() input'
      enddo
    endif
  endif

!MPIINSERT_IF_RANK_EQ_0
  if (transp == "enabled" .and. &
     (pinch /= "simple"  .or. pinch /= "simplen" .or. &
     pinch /= "case1"  .or. pinch /= "case1n" .or. &
     pinch /= "case2"  .or. pinch /= "case2n" .or. &
     pinch /= "case3"  .or. pinch /= "case3n" )) WRITE(*,218)
!MPIINSERT_ENDIF_RANK
218 format('WARNING: transp=enabled, Check settings of pinch')

  if (transp == "enabled" .and. radcoord /= "sqtorflx") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'WARNING: transp=enabled not setup for '// &
                    'radcoord.ne.sqtorflx'
!MPIINSERT_ENDIF_RANK
  endif


  if (soln_method == 'itsol'.or. soln_method == 'itsol1' .or. &
      soln_method == 'it3dv'.or. soln_method == 'it3drv') then
    if (cqlpmod == 'enabled' .or. &
        symtrap /= 'enabled' ) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'ainsetva: Check/re-configure itsol storage'// &
                ' for cqlpmod/symtrap/nadjoint.ne.0 cases'
!MPIINSERT_ENDIF_RANK
      STOP
    endif
  endif

  !SF[2026-12-27] The matrix for all surfaces is for one species.
  if (ngen > 1 .and. (soln_method == 'it3dv' .or. &
      soln_method == 'it3drv')) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'ainsetva: soln_method=it3dv, it3drv need ngen=1.'
    WRITE(*,*)'ainsetva: Use direct or itsol.'
!MPIINSERT_ENDIF_RANK
    STOP 'ainsetva: soln_method it3dv or it3drv with ngen>1'
  endif

!     Preconditioner for the iterative solvers !SF[2026-12-27]
  if (precond /= "auto" .and. precond /= "ilut" .and. &
      precond /= "lu") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'ainsetva: precond should be auto, lu or ilut'
!MPIINSERT_ENDIF_RANK
    STOP 'ainsetva: wrong precond'
  endif
  if (precond == "lu" .and. soln_method /= "direct" .and. &
      lusphave() == 0) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'WARNING: compiled without UMFPACK. Resetting '// &
              'precond lu ==> ilut'
!MPIINSERT_ENDIF_RANK
    precond="ilut"
  endif
  if (precond == "auto") then
    precond="ilut"
    if (lusphave() == 1) precond="lu"
  endif
  if (precond == "ilut" .and. soln_method /= "direct" .and. &
      gmres_tol > 1.d-8) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'WARNING: with precond=ilut and gmres_tol above '// &
              '1.e-8, currents can be wrong by 50 percent.'
!MPIINSERT_ENDIF_RANK
  endif
  if (adimeth == "enabled" .and. transp == "enabled" .and. &
      (soln_method == 'it3dv' .or. soln_method == 'it3drv')) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'ainsetva: adimeth=enabled needs the new f of each'// &
              ' surface in turn: not with it3dv, it3drv.'
!MPIINSERT_ENDIF_RANK
    STOP 'ainsetva: adimeth with it3dv or it3drv'
  endif

!     LU solver for soln_method="direct" !SF[2026-12-27]
  if (lu_method /= "auto" .and. lu_method /= "umfpack" .and. &
      lu_method /= "lapack") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'ainsetva: lu_method should be auto, umfpack, lapack'
!MPIINSERT_ENDIF_RANK
    STOP 'ainsetva: wrong lu_method'
  endif
  if (lu_method == "umfpack" .and. lusphave() == 0) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'WARNING: compiled without UMFPACK. Resetting '// &
              'lu_method umfpack ==> lapack'
!MPIINSERT_ENDIF_RANK
    lu_method="lapack"
  endif
  if (lu_method == "auto") then
    lu_method="lapack"
    if (lusphave() == 1) lu_method="umfpack"
  endif

!     Necessary for some code logic:
  if (transp == "disabled" .and. soln_method == 'it3drv') then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'ainsetva: If transp.eq.disabled, then soln_method'
    WRITE(*,*)'ainsetva: should eq direct,itsol,itsol1, or it3dv'
    WRITE(*,*)'ainsetva: Resetting soln_method it3drv ==> it3dv'
!MPIINSERT_ENDIF_RANK
    soln_method='it3dv'
  endif

!     Check on consistency of urfmod
  ikrf=0
  if (urfmod /= "disabled" .and. lh == "disabled" .and. &
      ech == "disabled" .and. fw == "disabled") then
    ikrf=0
  else
    ikrf=1
  endif
  if (urfmod /= "disabled") then
    do krf=1,nmodsa
      if (rftype(krf) /= "notset") ikrf=ikrf+1
    enddo
  endif
  if (ikrf == 0) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)
    WRITE(*,*)'Warning: setting urfmod=disabled, since'
    WRITE(*,*)'         lh, ech, and fw, =disabled, '
    WRITE(*,*)' and all rftype(1:nmodsa)= notset'
    WRITE(*,*)
!MPIINSERT_ENDIF_RANK
    urfmod="disabled"
  endif
  do krf=1,nmodsa
    if (nrfspecies(krf) > ngen) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*) 'Check nrfspecies.lt.ngen'
!MPIINSERT_ENDIF_RANK
      stop
    endif
  enddo


!     Checking consistency of netcdfvecXX settings:
  if (netcdfvecc /= "disabled") then
    if (netcdfvece /= "disabled" .and. netcdfvece /= netcdfvecc) &
                      stop 'STOP:check netcdfvecXX for consistency'
    if (netcdfvecrf /= "disabled" .and. netcdfvecrf /= netcdfvecc) &
                      stop 'STOP:check netcdfvecXX for consistency'
    if (netcdfvecal /= "disabled" .and. netcdfvecal /= netcdfvecc) &
                      stop 'STOP:check netcdfvecXX for consistency'
  endif
  if (netcdfvece /= "disabled") then
    if (netcdfvecrf /= "disabled" .and. netcdfvecrf /= netcdfvece) &
                      stop 'STOP:check netcdfvecXX for consistency'
    if (netcdfvecal /= "disabled" .and. netcdfvecal /= netcdfvece) &
                      stop 'STOP:check netcdfvecXX for consistency'
  endif

  if (netcdfvecrf /= "disabled") then
    if (netcdfvecal /= "disabled" .and. netcdfvecal /= netcdfvecrf) &
                      stop 'STOP:check netcdfvecXX for consistency'
  endif

!     Checking consistency of rdcmod and lrzdiff
  if (rdcmod /= "disabled" .and. lrzdiff /= "disabled") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'ainsetva:  STOP, rdcmod requires lrzdiff=disabled'
!MPIINSERT_ENDIF_RANK
    stop
  endif

!     Make sure nrdc is not too large.
  if (nrdc > nrdca) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*) "STOP: Need to increase nrdca in param.h"
!MPIINSERT_ENDIF_RANK
    stop
  endif

!     Make sure nrdc=1, for rdcmod="format2"
  if (rdcmod == "format2" .and. nrdc /= 1) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*) "STOP: Need nrdc=1 for rdcmod=format2"
    WRITE(*,*) "      Else, need to recode"
!MPIINSERT_ENDIF_RANK
    stop
  endif

!     Adjusting rdcscale(1) for backwards compatibility
  if (rdcscale(1) == 1.d0) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)
    WRITE(*,*)'**** ainsetva: resetting rdcscale(1)=pwrscale(1) **'
    WRITE(*,*)
!MPIINSERT_ENDIF_RANK
    rdcscale(1)=pwrscale(1)
  endif

!     Soft X-ray
  if (softxry /= "disabled" .and. kelecg == 0) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)
    WRITE(*,*)'**** ainsetva: Inappropriate calc of SXR ******'
    WRITE(*,*)
!MPIINSERT_ENDIF_RANK
  endif

!     Check rd(),x_sxr(),z_sxr() for previous input method, in
!     which they were scalars, i.e., only one initial position was
!     specified.  Fill in 2:nv, if necessary.
  if (nv > 1) then

    if (x_sxr(1) == zero .and. z_sxr(1) == zero) then  !rd input
      if (rd(2) == zero) then
        do i=2,nv
          rd(i)=rd(1)
          thetd(i)=thetd(1)
        enddo
      endif
    else  !x_sxr,z_sxr input
      if (x_sxr(2) == zero .and. z_sxr(2) == zero) then
        do i=2,nv
          x_sxr(i)=x_sxr(1)
          z_sxr(i)=z_sxr(1)
        enddo
      endif
    endif

  endif  ! on nv



!     NPA
  if (npa_diag /= "disabled" .and. niong == 0) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)
    WRITE(*,*)'**** ainsetva: Inappropriate calc of NPA ******'
    WRITE(*,*)
!MPIINSERT_ENDIF_RANK
  endif
  if (npa_diag /= "disabled" .and. softxry /= "disabled") then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)
    WRITE(*,*)'ainsetva: STOP'
    WRITE(*,*)'ainsetva: Code not complete set up for simultaneous'
    WRITE(*,*)'ainsetva: calc of SXR and NPA.  Need separate'
    WRITE(*,*)'ainsetva: storage for mx related variables, unless'
    WRITE(*,*)'ainsetva: the related data is recalculated for each'
    WRITE(*,*)'ainsetva: use of the diagnostics.'
!MPIINSERT_ENDIF_RANK
    STOP
  endif

!     Check rd_npa(),x_npa(),z_npa() for previous input method, in
!     which they were scalars, i.e., only one initial position was
!     specified.  Fill in 2:nv_npa, if necessary.
  if (nv_npa > 1) then

    if (x_npa(1) == zero .and. z_npa(1) == zero) then  !rd input
      if (rd_npa(2) == zero) then
        do i=2,nv_npa
          rd_npa(i)=rd_npa(1)
          thetd_npa(i)=thetd_npa(1)
        enddo
      endif
    else  !x_npa,z_npa input
      if (x_npa(2) == zero .and. z_npa(2) == zero) then
        do i=2,nv
          x_npa(i)=x_npa(1)
          z_npa(i)=z_npa(1)
        enddo
      endif
    endif

  endif  ! on nv_npa



!.......................................................................
!     Check on structure of integer*1, if (urfmod.ne."disabled").
!     The following has been set up for the Absoft fortran
!     compiler.  Other compilers may be different.
!.......................................................................
! BH,YuP[2020-12-18] The above few lines are no longer needed:
! switched to pack16/unpack16, which uses unteger*2


!.......................................................................
!l    4.3 Warnings about Changed Use of Variables
!         (For example, previously used as numeric and character
!          input.
!.......................................................................

!MPIINSERT_IF_RANK_EQ_0
  do k=1,ngen
    if (fpld(1,k) /= zero) WRITE(*,212)
  enddo
212 format(//,'WARNING: Have changed namelist input options',/, &
             8x,    ' fpld_dsk ==> -1.0',/, &
             8x,    ' fpld_ds1 ==> -2.0',//)

  if (izeff /= "backgrnd") WRITE(*,213)
213 format(//,'WARNING:  Check use of izeff. See cqlinput_help',//)
!MPIINSERT_ENDIF_RANK

  if (nconteq /= "psigrid".and.nconteqn == 0) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,214)
!MPIINSERT_ENDIF_RANK
214 format(//,'Must set nconteqn, if nconteq.ne.psigrid',//)
    stop 'Must set nconteqn; See cqlinput_help'
  endif

  if (nconteq == "psigrid".and.nconteqn /= 0) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,215)
!MPIINSERT_ENDIF_RANK
215 format(//,'Must reset nconteq, if nconteqn.ne.0',//)
    stop 'Must reset nconteq: See cqlinput_help'
  endif

  if (nconteq == "psigrid".and.nconteqn /= 0) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,221)
!MPIINSERT_ENDIF_RANK
221 format(//,'NO LONGER RECOMMENDED: See cqlinput_help (BH171211)' &
         ,//)
  endif


!.......................................................................
!l    5. Plot flags
!.......................................................................

!     could be problems if nrskip.eq.0 and the irzplt() are not
!     all distinct (or zero), or are .gt. lrz.
  if (nrskip == 0) then
    do i=1,lrors
      if (irzplt(i) > lrors) then
!MPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)'WARNING: irzplt(i).gt.lrors are set =0, i=',i
!MPIINSERT_ENDIF_RANK
        irzplt(i)=0
      endif
    enddo
    do i=1,lrors-1
      do j=i+1,lrors
        if (irzplt(j) == irzplt(i) .and. &
            irzplt(j) /= 0 ) then
!MPIINSERT_IF_RANK_EQ_0
          WRITE(*,*) &
                 'WARNING: Non-distinct irzplt(j) set =0, j=',j
!MPIINSERT_ENDIF_RANK
          irzplt(j)=0
        endif
      enddo
    enddo
  endif

  if (eqmod /= "enabled") pltvs="rho"
  if (pltvs /= "rho".and. pltvs /= "psi") pltvs="rho"
  nirzplt=0  ! keeps count of number of radial plot positions

  do ll=1,lrors
    if (nrskip /= 0) then
      if ((ll-1) == (ll-1)/nrskip*nrskip) then
        mplot(ll)="enabled"
        nirzplt=nirzplt+1
      endif
    else
      do lu=1,lrors
        if (ll == irzplt(lu)) then
          mplot(ll)="enabled"
          nirzplt=nirzplt+1
        endif
      end do
    endif
  end do
  if (lrors == 1) then
    mplot(1)="enabled"
    nirzplt=1
  endif


  do k=1,ngen
    if (   lbdry(k) /= "conserv".and. lbdry(k) /= "consscal" &
      .and. lbdry(k) /= "fixed"  .and. lbdry(k) /= "scale" &
      .and. lbdry(k) /= "conscalm") then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)"lbdry(k)=",lbdry(k)
      WRITE(*,*)"lbdry(k) can only be 'conserv', 'consscal'," // &
        "'fixed', 'scale' or 'conscalm' "
!MPIINSERT_ENDIF_RANK
      STOP
    endif
  enddo
  if(kopt == 1) return  ! the rest is for kopt=2  ===================


222 continue !kopt=2 handle
!--------------------------------- kopt=2 ------------------------------

!     Normally should use fr_gyro='enabled' --
!     to find the guiding center position from a known birth point.
!     But, fr_gyro='disabled' is default, for backwards compatability.
  if (frmodp == 'enabled') then
     !NBI using FREYA
     !(or maybe a NUBEAM/FIDASIM list? - Check; Could be already shifted to g.c.)
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)
    WRITE(*,*)'WARNING: NBI using fr_gyro=',fr_gyrop
    WRITE(*,*)
!MPIINSERT_ENDIF_RANK
  endif

  if (frmodp /= "disabled") then
    if (nso /= 1) stop 'STOP: frmodp.ne.disabled, NEED nso=1'
    if(nsou < nstop)then !YuP[2023-02-16] added
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'WARNING: nsou<nstop, NBI will reset to 0 at n=nsou+1'
!MPIINSERT_ENDIF_RANK
    endif
    if (nbeamsp > kb) stop 'STOP:frmod case, NEED nbeamsp.le.kb'
    do ib=1,nbeamsp
      if (kfrsou(ib) == 0 .or. kfrsou(ib) > ngen) &
          stop 'STOP: frmod case, NEED to reset kfrsou(1:nbeamsp)'
    enddo
!        Check kfrsou() for the beam lines properly grouped
    kbsp=1   !Number of different beamline species
    nbeams1p(1)=1 !Number of beamlines for each species
    kblspecp(1)=kfrsou(1) !spec index for each nbeams1p beamline set
    do ib=2,nbeamsp
      if (kfrsou(ib) == kfrsou(ib-1)) then
        nbeams1p(kbsp)=nbeams1p(kbsp)+1
      elseif(kfrsou(ib) /= 0) then
        kbsp=kbsp+1      !increment number of beamline species
        kblspecp(kbsp)=kfrsou(ib)
        nbeams1p(kbsp)=nbeams1p(kbsp)+1
      else                !kfrsou(ib).eq.0
        go to 1
      endif
    enddo
1   continue

    if (kbsp > 1) then
      do ks=1,kbsp
        do kss=ks+1,kbsp
          if(kblspecp(kss) == kblspecp(ks)) then
            STOP 'kfrsou is improperly ordered'
          endif
        enddo
      enddo
    endif

  endif  !On frmodp

!     In view of checking settings in sub frset, this condition
!     should not (cannot) occur.
  if (beamplsep /= "disabled") then
    if (frmodp == "disabled") &
         stop 'STOP:frmod.eq.disabled but beamplse.ne.disabled'
  endif


! Part of printed output re viz problem

  return
end
