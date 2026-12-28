module tdchief_mod
  use achief1_mod, only: achief1
  use achiefn_mod, only: achief_diag, achief_power, achief_scale, achief_solve, &
    achief_time
  use aclear_mod, only: aclear
  use aindfpa_mod, only: aindfpa
  use ainpla_mod, only: impurity_update
  use ainplt_mod, only: ainplt
  use ainpltpa_mod, only: ainpltpa
  use ainsetpa_mod, only: ainsetpa
  use ampfar_mod, only: ampfdiff, ampfefldb, ampfinit, ampfsoln
  use cfpcoefn_mod, only: cfp_integrals_maxw
  use cfpgamma_mod, only: cfpgamma
  use diag_mod, only: diag
  use diagentr_mod, only: diagentr_vol
  use diaggnde_mod, only: diaggnde
  use dsk_gr_mod, only: dsk_gr
  use dskout_mod, only: dskout
  use eflditer_mod, only: eflditer
  use finit_mod, only: finit
  use frnfreya_mod, only: frnfreya
  use it3dlu_mod, only: it3dall
  use netcdfrf_mod, only: netcdfrf
  use netcdfrw2_mod, only: f3dwrite, f4dwrite, netcdfmain, netcdfrw2
  use ntdstore_mod, only: ntdstore
  use ownsurf_mod, only: own_diag, own_gthr
  use pltendn_mod, only: plt_fow_cons
  use pltinit_mod, only: pltinit
  use pltmain_mod, only: pltmain
  use pltrun_mod, only: pltrun
  use profiles_mod, only: profiles
  use restvty_mod, only: restvty
  use sigv_mod, only: sigv
  use tddiag_mod, only: tddiag
  use tdinitl_mod, only: tdinitl
  use tdnflxs_mod, only: tdnflxs
  use tdnpadiag_mod, only: tdnpadiag
  use tdoutput_mod, only: tdoutput
  use tdplteq_mod, only: tdplteq
  use tdpltmne_mod, only: tdpltmne
  use tdsxray_mod, only: tdsxray
  use tdtloop_mod, only: tdtloop
  use tdtoaray_mod, only: tdtoaray
  use tdtransp_mod, only: tdtransp
  use tdtravct_mod, only: tdtrtarg
  use tdtrcon_mod, only: tdtrcon
  use tdtrdfus_mod, only: diffus_io, difus_io_scale
  use tdtrfcop_mod, only: tdtrfcop
  use tdtrrsou_mod, only: tdtrrsou
  use tdtrsavf_mod, only: tdtrsavf
  use urfchief_mod, only: urfchief
  use urfwrite_mod, only: urfwrite
  use wparsou_mod, only: wparsou
  use wpavg_mod, only: wpavg
  use wpelecf_mod, only: wpelecf
  use wpsavf_mod, only: wpsavf
  use wptrafx_mod, only: wptrafx
  use wptramu_mod, only: wptramu
  implicit none
  private
  public :: tdchief

contains

subroutine tdchief
  use param_m
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use ampf_m
  use diag_m
  use dist_m
  use fpcoef_m
  use freya_m
  use mpi_m
  use plot_m
  use sigma_m
  use solver_m
  use source_m
  use threads_m
  use timers_m
  use trans_m
  use urf_m
  use work_m
  integer :: i, iflag, iflag1, ii, ilend, ilold, in, iperiod, is, it, j, k, kopt, krf, &
    ll, n_sub_wp, nefiter_all, nefiter_in, nefiter_out, niter, nn
  real(dp) :: s, sumdtr, t, t_after_diag1, t_after_diag2, t_after_soln, t_before_soln, &
    t_end, t_n_start, t_urf1, t_urf2, t_urf3, tavg12, time1, timedf, timeon, timespn, &
    timestrt
  save

!..................................................................
!     This routine directs the calculation of CQL3d; it controls
!     input, output, calls to CQL, calls to WD*, and holds the
!     main loops over radius of the toroidal device.
!..................................................................

  character(8) :: icall,iplotsxr
  integer :: nthr   ! threads for the velocity-space equations
  logical :: l3d    ! equations of all surfaces are solved together
  data iflag1/0/

!.......................................................................
!     Set default values for setup0 namelist
!.......................................................................
  call aindfpa

!..................................................................
!     Read in first namelist, setup0: determines type of run, etc.
!..................................................................
  open(unit=2,file='cqlinput',status='old')
  read(2,setup0,end=5)
  go to 6
5 continue
  if (lroot) then
    write(*,*)'STOP: cqlinput has no &setup0 namelist. If it is an'
    write(*,*)'      old file with two &setup namelists, or with'
    write(*,*)'      &fsetup, rename the first one to &setup0.'
  endif
  stop 'tdchief: no &setup0 namelist in cqlinput'
6 continue
  call mpi_sync

!..................................................................
!     Set some major input parameters according to
!     first namelist setup
!..................................................................
  call ainsetpa

!.......................................................................
!     Zero/set some arrays
!.......................................................................
  call aclear

  read(2,setup)  ! Gets pltinput variable, for ainplt routine.
  close(2)

  sumdtr=zero

!.................................................................
!     If noplots.ne."enabled1", initialize PGPLOT and plot
!     namelist input and parameters which are set in code before
!     compilation.
!.................................................................
  if (noplots /= "enabled1") then
    call tmr_start(kt_plots)
    call pltinit   ! Initiates PGPLOT
    call ainplt
    open(unit=2,file='cqlinput',status='old')
    read(2,setup0)         !  re-read 1st (i.e., setup0) namelist
    close(2)
    call ainsetpa          !  re-set according to setup0 nml
    call ainpltpa ! plots out the parameters
    call tmr_stop(kt_plots)
  endif

!..................................................................
!     If namelist variable lrzmax.eq.1, then run the 2D code and
!     dispense with the "td" module. (Runs thru achief1 and achiefn
!     to a normal exit in ntloop).
!..................................................................
!-YuP: Not used anymore. Use general call to achiefn below, in ll-loop
!-BH:  Except that some lrzmax=1 test cases are still used, and
!-BH:  errors can arise when only only one value of a mesh
!-BH:  is called  for.  For example, tdrmshst fails.
!-BH:  However, additional functionality, such as sigmamod plotting
!-BH:  depdends on lrzmax.ge.4 (BH120308: check this).

  if (lrzmax == 1 .and.(cqlpmod /= "enabled") ) then
     !YuP[2021-02-26] added (cqlpmod.ne."enabled")
    nefiter=1              ! counts iterations; elecfld iterations for
                           ! one flux surface are not functional;
                       ! set nefiter to 1 for logic control in impavnc0
    call tmr_start(kt_init)
    call achief1           ! YuP: only called during n=0; Why needed?
    call tmr_stop(kt_init)
                              ! BH:  In the past, at least, this call with
                              !      lrzmax=1, time-stepped the soln
                              !      to n=nstop in achiefn.
  endif

!..................................................................
!     call routine which controls array initialization
!     (and sets n=0, n_(1:lrors)=0 though call aindflt1).
!..................................................................

  call tmr_start(kt_init)
  call tdinitl !-> call ainitial !-> finit,losscone,sourcee,frnfreya,...
  call tmr_stop(kt_init)
     ! tdinitl-> eqcoord-> eqfndpsi-> eqorbit-> trace flux surf.
     ! solr(l,lr_), solz(l,lr_) are R,Z coords. of flux surface
  dtr0=dtr

!..................................................................
!     Initialize main netCDF write, if netcdfnm.ne."disabled".
!     If netcdfshort.eq.'lngshrtf' determine number of distn saves.
!..................................................................

  if (lroot) then
    nsavet=0 !YuP[2019-06-07] Should be defined in any case of netcdfshort
    isave=0  !YuP[2019-06-08] Initialize here: Index for nonzero values of increasing nsave(1:nsavea)
    ! And for 'lngshrtf', it is set below:
    if (netcdfshort == 'lngshrtf') then
      do i=1,nsavea
        if (nsave(i) >= 0 .and. nsave(i) <= nstop) then
          isave=i ! Indicator that there are time frames to be saved
          nsavet=nsavet+1
        endif
      enddo
    endif

    if (netcdfnm /= "disabled") then
      call tmr_start(kt_netcdf)
      call netcdfrw2(0)
      call tmr_stop(kt_netcdf)
    endif
  endif

!.......................................................................
!     LOOP OVER TIME-STEP n
!.......................................................................
!.......................................................................
!     Threads work on different flux surfaces. Not possible if a surface
!     needs the new f of the one before (CQLP, adimeth), or with "ilut",
!     which has work arrays for one surface or for all together.
!.......................................................................
  nthr=nthreads
  if (cqlpmod == "enabled" .or. adimeth == "enabled" .or. &
    (soln_method /= "direct" .and. precond == "ilut")) nthr=1
  if (nthr < nthreads .and. lroot) write(*,*) &
    'tdchief: the velocity-space equations are solved by one thread'

  if (n == 0) call tdtrtarg  !initial densities, for the radial pinch

10 continue  !Loop back point, from end of subroutine
  call tmr_start(kt_step)

  call mpi_sync
  call cpu_time(t_n_start) !-.-.-.-.-.-.-.-.-.-.-.-.-.

!.......................................................................
!     Reset dtr time step if (n+1).eq.nondtr1(i)
!     (achiefn, below, advances n to n+1 near its beginning).
!.......................................................................

  do i=1,ndtr1a
    if ((n+1) == nondtr1(i)) then
      dtr=dtr1(i)
      dtreff=dtr
      dttr=dtr*nrstrt
    endif
  end do

!.......................................................................
!     Recalculate neutral beam source, if (n+1).eq.nonvphi or noffvphi,
!     or,
!     if at beginning of a beam pulse, and have time-dep background.
!     Set ibeampon= beam pulse on-indicator (used in coefstup)
!         ibeamponp= indicates freya calc carried out for given pulse.
!.......................................................................
  if (frmodp == "enabled") then !YuP[2025-12-12] added if
    if ((n+1) >= nonvphi .and. (n+1) < noffvphi) then
      !Update NBI deposition (==> update ion source)
      if (lroot) write(*,*)'tdchief/nonvphi: call frnfreya, n=',n,'time=',timet
      call tmr_start(kt_frstup)
      call frnfreya(frmodp,fr_gyrop,beamplsep,beamponp,beampoffp, &
                    nbeamsp,hibrzp,mfm1p,noplots,kfrsou,src_nbi_ep)
      call tmr_stop(kt_frstup)
    endif
  endif !(frmodp.eq."enabled") !YuP[2025-12-12] added if

!BH171014: Could make this function of beam number.
  k=kfrsou(1)  !Only set up for one modulated beam species.
  if(k > 0)then
    do is=1,nso
      if ((n+1) >= nonso(k,is) .and. (n+1) < noffso(k,is)) then
!          Check and apply criteria for square wave pulsed beam:
        if (beamplsep /= 'disabled' .and. k == kfrsou(1)) then
!             Set flag and time indicating time beam first starts
          if (iflag1 == 0) then
            iflag1=1
            timestrt=timet+dtreff !Need to check at time of next
                                  !velocity step.
            timespn=beamponp+beampoffp
            timeon=beamponp
          endif
!           Determine if in an on-period of the beam pulse cycle
          iperiod=(timet+dtreff-timestrt)/timespn + em12 !allowing for
                                                !roundoff near zero.
          time1=iperiod*timespn !Time at beginning of a pulse
          timedf=timet+dtreff-time1
          if (timedf <= timeon) then
            ibeampon=1
            if (ibeamponp == 0.and.nbctime /= 0) then
              if (lserial) write(*,*)'tdchief/nbctime:frnfreya,n=',n,'time=',timet
              call tmr_start(kt_frstup)
              call frnfreya(frmodp,fr_gyrop,beamplsep,beamponp, &
                  beampoffp,nbeamsp,hibrzp,mfm1p,noplots,kfrsou(1) &
                  ,src_nbi_ep)
              call tmr_stop(kt_frstup)
              ibeamponp=1
            endif
          else
            ibeampon=0
            ibeamponp=0
          endif
        endif                !On beamplsep and kfrsou
      endif                   !On (n+1)
    enddo                     !On is
  endif ! k>0

!.......................................................................
!     Obtain transport time-dependent scale factor, for required cases
!.......................................................................
  if (difus_io(1) == "drrin") then
    if (n_d_rr /= 0) then
       !Getting time-dep scale factors
      do k=1,n_d_rr   !n_d_rr obtained in diffus_io
        drrt(k)=difus_io_scale(k,1)
      enddo
    endif
  elseif(difus_io(1) == "drrdrin") then
    if (n_d_rr /= 0) then
       !Getting time-dep scale factors
      do k=1,n_d_rr   !n_d_rr obtained in diffus_io
        drrt(k)=difus_io_scale(k,1)
        drt(k)=difus_io_scale(k,2)
      enddo
    endif
  endif

!.......................................................................
!     compute source term due to spatial transport operator (ADI method)
!.......................................................................

  if (transp == "enabled" .and. adimeth == "enabled" .and. &
    (n+1) >= nonadi) then
    dtreff=dtr / 2.0
    dttr=dtreff
!     radial transport
    call tmr_start(kt_tdtransp)
    if (cqlpmod /= "enabled") call tdtrrsou
    call tmr_stop(kt_tdtransp)
!     parallel transport
    call tmr_start(kt_wptrans)
    if (cqlpmod == "enabled" .and. n >= nontran) call wparsou
    call tmr_stop(kt_wptrans)
  endif

!..................................................................
!     Call urf module..
!..................................................................
  t_urf1=0.
  t_urf2=0.
  t_urf3=0.
  if (urfmod /= "disabled") then
    call cpu_time(t_urf1) !-.-.-.-.-.-.-.-.-.-.-.-.-.
    call tmr_start(kt_urfchief)
    call urfchief
    call tmr_stop(kt_urfchief)
    call cpu_time(t_urf2) !-.-.-.-.-.-.-.-.-.-.-.-.-.
    if (lroot) write(*,*) 'tdchief after urfchief'
!       Set up netcdf store of rf data.
    if (lroot) then
      if (netcdfnm /= "disabled" .and. n == 0) then
        do krf=1,mrf !YuP:04-2010: Separate data file for each wave type krf
          call tmr_start(kt_netcdf)
          call netcdfrf(0,krf) !kopt=0: initialize and write grids,...
          call tmr_stop(kt_netcdf)
          write(*,*) 'after netcdfrf(0,krf)  krf=', krf
        enddo
      endif
    endif
    call cpu_time(t_urf3) !-.-.-.-.-.-.-.-.-.-.-.-.-.
    !YuP[03-2016] Repeat plotting surfaces, but now - with rays
    if (noplots /= "enabled1" .and. eqmod == "enabled" &
        .and. n == 0) then
      if(mrf > 0)then ! just in case !YuP[2020-10-19] was mrfn
         !(mrf is supposed to be >0 when urfmod.ne."disabled")
        do krf=1,mrf !YuP[2020-10-19] was krf=1,mrfn
         ! We only need to plot for each wave type, not each wave mode
          call tmr_start(kt_plots)
          call tdplteq(krf) ! separate page with rays for each krf type
          call tmr_stop(kt_plots)
        enddo
      endif
    endif
  endif ! urfmod.ne."disabled"

!.......................................................................
!     cqlpmod.eq.enabled:
!     Compute parallel electric field from Poisson equation
!.......................................................................

  call tmr_start(kt_wptrans)
  if (transp == "enabled" .and. cqlpmod == "enabled") &
    call wpelecf(11)  ! eleven, not ll
  call tmr_stop(kt_wptrans)

  !.................................................................
  if(cfp_integrals == 'enabled')then
  !YuP[08-2017][2020-07-02] Added:
    call tmr_start(kt_cfpmaxw)
    if (ntotal > ngen) call cfp_integrals_maxw
    call tmr_stop(kt_cfpmaxw)
    !Calculate certain integrals
    ! needed for subr. cfpcoefn.
    ! These integrals describe a contribution to BA coll.coefs
    ! from local collisions of general species with the background
    ! Maxwellian species (search "kbm=ngen+1,ntotal").
    ! These integrals only depend on mass (fmass)
    ! and local temperature of these (Maxwellian) species.
    ! So, instead of calculating them over and over again
    ! at each point along particle orbit (of the general species),
    ! calculate them once as a table over temperature grid
    ! (search "T-grid"), and then reuse them by matching a local T
    ! along orbit with the nearest value in the T-grid.
    ! These integrals may need to be updated at each step if the temp() of
    ! the Maxwellian species is varied in time (as a prescribed form).
  endif ! (cfp_integrals.eq.'enabled')
  !.................................................................

!.......................................................................
!     MAIN VEL TIME STEP: loop over each radial position sequentially
!.......................................................................

  ilend=lrors

  if(cqlpmod == "enabled")then ! CQLP only
    if (transp == "enabled" .and. &
      mod(nummods,10) >= 5 .and. sbdry /= "periodic" &
      .and. lmidvel /= 0) then
      ilend=lrors-1
    endif
  endif

  if (nstop == 0) go to 2

!BH131230:  Why won't ampfmod work before MAIN VEL TIME STEP?? nstop=0 issue?
!.......................................................................
!     Compute the time-advanced toroidal electric field from Ampere-
!     Faraday equations using Kupfer h and g functions.
!
!     cqlpmod.ne.enabled has been checked.
!     Initialize electric fields at turnon of ampfmod.
!.......................................................................

  if (ampfmod == 'enabled' .and. n == 0) then
     !YuP[21-08-2017] added: no time adv. yet, no ampf iterations yet,
     !simply fill-in and save the values at n=0 for plotting.
     !!! Besides, if nonampf=1, we need the zero iteration,
     !!! which is taken from the previous time step,
     !!! and so we need values of elecfldn at n=0 in such case.
     !!! See a note just after call ampfefldb few lines below.
    do niter=0,nampfmax ! or up to nefitera
      do ll=1,lrz
        elecfldn(ll,n,niter)=elecfld(ll)/300.d0 !here: n=0
      enddo
      ! Also need the end (bndry) point: elecfldb not set for iproelec='prbola-t'
      elecfldn(lrz+1,n,niter)=elecfldb/300.d0 !here: n=0
      ! Also save ll=0 point (magn.axis point): Better to project to 0?
      elecfldn(0,n,niter)=elecfld(0)/300.d0   !here: n=0
    enddo
  endif

  if (ampfmod == "enabled" .and. n+1 >= nonampf) then
     ! n is not updated yet. Here n=0,1,2,...,nstop-1.
     ! For example, if nstop=5 and nonampf=5
     ! (meaning: apply ampf calc. at the last step),
     ! we need to start using this part when n+1=nstop=nonampf

    if (n+1 == nonampf) then
      call ampfinit ! n is not updated yet, Here n=0,1,...,nstop-1
    endif

    if (kelecg == 0) then
      if (lroot) then
        write(*,*)
        write(*,*)'Amp-Faraday eqns require electron gen species'
        write(*,*)
      endif
      stop 'Amp-Far: kelecg should not be 0'
    endif
!        Find dtr for this time-step
    do i=1,ndtr1a
      if ((n+1) == nondtr1(i)) then
        dtr=dtr1(i)
        dtreff=dtr
        dttr=dtr*nrstrt
      endif
    enddo
    !Copy current distribution f into f_ (later f is restored from f_)
    ! f_(0:iy+1,0:jx+1,kelec,:)=f(0:iy+1,0:jx+1,kelec,:) !amp-far
    call tmr_start(kt_copyf)
    call dcopy(iyjx2*lrors,f(0:iymax+1,0:jx+1,1:1,1:lrors),1, &
                          f_(0:iymax+1,0:jx+1,1:1,1:lrors),1) !ampfmod=enabled
    call tmr_stop(kt_copyf)
       ! For amp-far - one species (kelecg)
       ! f() will store fg,fh, then f() is restored from f_() [impavnc0,Line~2590]
!        Bring background profiles up to time step n
       ! No effect if bctime=0 (time-indep. profiles).
!BH191002 Added a call profiles immediately after calc of updated f, l 607.
!BH191002 Tried removing following line, along with adjustment of n in
!BH191002 profiles.f90, but the resulting test runs were too different.
!BH191002 This could be investigated, to clarify why.  Seems like a repeat
!BH191002 call to me.
    call tmr_start(kt_profil)
    call profiles ! if(ampfmod.eq.'enabled' .and. n+1.ge.nonampf)
    call tmr_stop(kt_profil)
                     ! skip elecfld background profiles
       !YuP[2019-12-18] Save reden(kelecg,ll) and energy(kelecg,ll)
       !They could be modified around call_tdboothi
       !during ampfsoln iterations.
       !These saved values will be restored after all iterations are done.
    reden_n(1:lrz)= reden(kelecg,1:lrz)  !YuP[2019-12-18] saved
    energy_n(1:lrz)=energy(kelecg,1:lrz) !YuP[2019-12-18] saved

!        Get given boundary condition (i.e., edge) elec field, at time
!        advanced position (i.e., elecfldn(ll,n+1,0) at ll=lrz+1 point).
!        If time-dependent (nbctime>0),
!        then it is given by time advanced elecb() or elecin_t(njene,).
    call ampfefldb(n+1,timet+dtr)
!        Besides, subr.ampfefldb Sets zero iteration of elecfldn
!        equal to previous time step radial profile, like this:
    ! elecfldn(ll,nn,0)=elecfldn(ll,nn-1,it_prev) ! where nn==n+1 (and ll=0:lrz)
    ! So, if nonampf=1, then we have here n=0, or nn=1,
    ! which means that we need the values of elecfldn at nn-1=0.

!        elecfld(1:lrz) has been set.  If n=1=nonampf, then is given;
!                       If n.ge.nonampf, then set near end of ampfsoln.

!        Determine the time-advanced tor e-field
    kopt=3  !Amp-Faraday option
    ilend=lrz

!        Initialize elecfldn(ll,n+1,it=0) for upcoming ampfsoln
    do ll=1,ilend
      elecfldn(ll,n+1,0)=elecfld(ll)/300.d0
    enddo

!        Obtain the h and g functions over all radii and iteratively
!        solve Ampere-Faraday eqns for the tor electric field.
    it_ampf=0
    do it=1,nampfmax
      it_ampf=it
      call mpi_sync

!BH131109: Maybe don't need from bndry to center for fh/fg?   do ll=ilend,1,-1
!BH131109: Backwards is giving bounds problem with abd in impavnc0.
!BH131109: Present system is determining all fh/fg first as function
!BH131109: of radius, then solve AF eqn.  Future solves may require
!BH131109: fix the counter resetting for ll=ilend,1,-1.

      if (it == 1 .and. n_(1)+1 == nfpld) then
        ! Apply additional preloading to f
        do ll=1,ilend
          call tdnflxs(ll)
          n=n+1
          call cfpgamma
          call finit
        enddo
      endif
      !$omp parallel num_threads(nthr) private(ll)
      !$omp do schedule(dynamic)
      do ll=l1own,min(l2own,ilend)
        call tdnflxs(ll)  !get l_,lr_,..
        call tmr_start(kt_achiefn)
        call achief_solve(kopt) !kopt=3 here !Gives fh,fg(,,1,ll) for each ll.
        call tmr_stop(kt_achiefn)
                 !YuP[2019-05-30] Note that fh() and fg() are allocated as
                 ! fh(0:iy+1,0:jx+1,1,1:lrz), i.e. k=1 index (for now).
                 ! If kelec>1, we can get a problem here.
      enddo ! ll
      !$omp end do nowait
      call threads_wait
      !$omp end parallel
      call tdnflxs(ilend)
      call mpi_sync
      !Restore distribution f from f_ (done on all cores):
      call tmr_start(kt_copyf)
      call dcopy(iyjx2*lrors,f_(0:iymax+1,0:jx+1,1:1,1:lrors),1, &
                              f(0:iymax+1,0:jx+1,1:1,1:lrors),1) !ampfmod=enabled
      call tmr_stop(kt_copyf)

      call own_gthr(fh(0,0,1,1),iyjx2)
      call own_gthr(fg(0,0,1,1),iyjx2)
      ! Solve for iteratively updated tor electric field
      ! n is time advanced value
      !YuP: just in case, for proper vaue of n:
      n=n_(1) ! not advanced yet.
      nn=n+1 ! advanced by +1, for saving solution [elecfldn(ll,nn,it)]
      call tmr_start(kt_ampfsoln)
      call ampfsoln(it,nn) !here nn=nonampf,...,nstop
      call tmr_stop(kt_ampfsoln)
            !ampfsoln uses fg,fh,f_() functions at ALL ll (radial indexes)
            ! Presently, ampfdiff does nothing, i.e. gives iflag=1
            ! In future, refine this, making it=it(1:lrz).
      call ampfdiff(iflag) !iflag=0, only if error criteria met.
                           !Presently a dummy call giving iflag=1
      if (iflag == 0) go to 16
    enddo !On it (Note: it is incremented by 1 at the exit of loop)
16  continue
    !YuP[2019-12-18] Restore reden(kelecg,ll) and energy(kelecg,ll)
    !They could be modified around call_tdboothi
    !during ampfsoln iterations.
    !These values were saved and now restored :
    reden(kelecg,1:lrz)=  reden_n(1:lrz) !YuP[2019-12-18] restored
    energy(kelecg,1:lrz)=energy_n(1:lrz) !YuP[2019-12-18] restored

!        Now, setup with time-advanced electric field in elecfld(),
!        then at end of ampfmod interations, call achief_solve(0) below.
    if (lroot) then
      write(*,'(a,i4,3e14.7)') &
        'tdchief/aft.ampfsoln: n,sum(elecfld),sum(f),sum(f_)', &
        n,sum(elecfld),sum(f(:,:,1,:)),sum(f_(:,:,1,:))
      ! The print above is always same in MPI runs, from run to run.
    endif

  endif  !On ampfmod

!...........................................................
!     Loop back point for electric field iteration
!       (if efiter.eq."enabled")
!...........................................................
  nefiter=1 ! counts iterations
  do ll=1,ilend
    call tdnflxs(ll) ! determine l_,lr_, etc.
    nefiter_(l_)=1 ! counts iterations for each flux surface
  enddo

20 continue  !Loop back point for electric field iteration

  call cpu_time(t_before_soln) !-.-.-.-.-.-.-.-.-.-.-.-.-.
  call mpi_sync

  ! Special test: Make a non-restarting "run3" (with nstop=15),
  ! but in the middle of the run read distrfunc.nc,
  ! which is a copy of mnemonic.nc
  ! produced during similar but shorter "run1" with nstop=13.
  ! So, in such a run3, the distr.func. is over-written
  ! at step n=13 (going into n=14) by a saved distr.func. from run1.
  ! Result in such run3 is exactly same as in a normal run3,
  ! when these 6 lines are commented (so f is NOT overwritten).
  ! It proves that the data is recordered and read correctly.
  !For run2(modified) - This placement is important, BEFORE f->f_ copying
  !Then run2 gives same as test 9--12 (same as usual finit->tdreadf)

!     Copy current distribution f(old,prev.step) into f_
  !YuP[2019-09] Strange. This method of copying gives overflow [on PC/intel]:
  ! f_(0:iy+1,0:jx+1,1:ngen,1:lrors)=f(0:iy+1,0:jx+1,1:ngen,1:lrors)
  !This also gives overflow: f_=f
  ! But using dcopy() is ok (with range specified, or not specified - same)
  call tmr_start(kt_copyf)
  call dcopy(iyjx2*ngen*lrors,f(0:iymax+1,0:jx+1,1:ngen,1:lrors),1, &
                             f_(0:iymax+1,0:jx+1,1:ngen,1:lrors),1)
  call tmr_stop(kt_copyf)

  if (transp == "enabled" .and. n /= 0 .and. adimeth /= "enabled" &
        .and. soln_method /= "it3drv" .and. nefiter == 1)  then
!.......................................................................
!     With adimeth, one assumes f (in tdtrrsou or wparsou)
!     as the starting point of the new iteration.
!     Thus should not need to redefine here.
!     CQLP case: f defined in wpsavf is assumed to be the good one.
!     soln_method=it3drv:  soln is in f(,,,) on last call on the set of
!     flux surfaces (soln at start of step is in f_(,,,)).
!.......................................................................
    if(cqlpmod /= "enabled" .and. n >= nontran .and. n < nofftran) &
        call dcopy(iyjx2*ngen*lrors,frn_2(0,0,1,1),1,f(0,0,1,1),1)
  endif

!..................................................
!     Bring background profiles up to time step n.
!     Exclude updating of electric field elecfld(1:lrz) for
!     ampfmod.eq.enabled .and. n.ge.nonampf.
!..................................................

  call tmr_start(kt_profil)
  if(nefiter == 1) then
    call profiles
    call tdtrtarg  !densities for the radial pinch
    if(cqlpmod /= "enabled")  call impurity_update
  endif ! (nefiter.eq.1)
  call tmr_stop(kt_profil)

!.......................................................................
!
!     Can reverse order of do 1 ll=1,ilend, if needed for purposes
!     of solving Ampere-Faraday eqns starting at given edge voltage.
!     Results are unchanged for simple efield case, BUT additional
!     debugging required for TCV ECCD/radial diffusion test case (CD
!     profiles are similar, but total driven current changes from
!     108 kA to 138 kA.)
!BH131107 Moved the ll=1,ilend reversal to above if(ampfmod.eq.enabled..
!.......................................................................
  if (lroot) then
    write(*,'(a,i4,3e14.7)') &
      'tdchief/bef.solve: n,sum(elecfld),sum(f),sum(f_)', &
      n,sum(elecfld),sum(f(:,:,1,:)),sum(f_(:,:,1,:))
    ! The print above is always same in MPI runs, from run to run.
  endif
!      Checked: sum(da),etc, are zeroes here.

!not really needed: call starnue_sptz !Get starnue(),tauee(),taueeh(),sptzr(); all lr

  do ll=1,ilend   !ilend=lrz for cqlpmod.ne.'enabled'
    !determine local variables depending on flux surface (l_,iy,..)
    call tdnflxs(ll) !-> get l_,lr_,...
    ! Reset time step if (n+1).eq.nondtr1(i). .AND. LRZMAX=1
    do i=1,ndtr1a
      if ((n+1) == nondtr1(i)) then
        dtr=dtr1(i)
        dtreff=dtr
        dttr=dtr*nrstrt
      endif
    enddo

!......................................................................
!     If ampfmod.eq.enabled, but n.lt.nonampf, then insert values of
!     elecfldn(1,,) from elecfld [for plotting with .nc].
!......................................................................

    if (ampfmod == 'enabled' .and. n+1 < nonampf) then
       ! Here, n is NOT advanced yet for the next step.
       ! Here n=0,1,2,...,nstop-1.
       !    n+1=1,2,3,...,nstop
       ! For example, if nstop=5 and nonampf=5
       ! (meaning: apply ampf calc. at the last step),
       ! we need to skip this part
       ! when n+1=nonampf,
       ! but use it when n+1<nonampf
       ! Save into the future-updated n+1= 1,2,3,nonampf-1
!BH170329
       !YuP[21-08-2017] Corrected, for the fields storage BEFORE the ampf is applied:
      do niter=0,nampfmax ! or up to nefitera
        elecfldn(ll,n+1,niter)=elecfld(ll)/300.d0
        ! here: ll=1:lrz. But we also need the end (bndry) point:
        elecfldn(lrz+1,n+1,niter)=elecfldb/300.d0 !here: n+1.lt.nonampf
        ! Can also save ll=0 point (magn.axis point):
        elecfldn(0,n+1,niter)=elecfld(0)/300.d0
      enddo
    endif

!......................................................................
!     TIME ADVANCE ON FLUX SURFACE rz(ll).
!     If cqlpmod.ne.'enabled', transp='enabled', soln_method='it3drv',
!       then following call only adds ll flux surface contributions to
!       the coefficient matrix, and then solves for time advanced distn
!       at last flux surface, ll=lrz.
!......................................................................

    call achief_time

  end do ! End loop over radius (or point along fld line, for CQLP):

!......................................................................
!     New f for the surfaces of this MPI rank, see achiefn.f90.
!     With it3dv and it3drv, achief_solve only sets up the equations, and
!     with efiter the electric field can change: then scaling and power
!     diagnostics are done later, in loops of their own.
!......................................................................
  l3d= soln_method == "it3dv" .or. soln_method == "it3drv"

  !$omp parallel num_threads(nthr) private(ll)
  !$omp do schedule(dynamic)
  do ll=l1own,min(l2own,ilend)
    call tdnflxs(ll)
    call tmr_start(kt_achiefn)
    call achief_solve(0)
    call tmr_stop(kt_achiefn)
    if (.not.l3d) call achief_scale
    if (.not.l3d .and. efiter /= "enabled") call achief_power
  enddo
  !$omp end do nowait
  call threads_wait
  !$omp end parallel

  if (l3d) then
    if (precond == "lu") call it3dall
    !$omp parallel do num_threads(nthr) private(ll) schedule(dynamic)
    do ll=l1own,min(l2own,ilend)
      call tdnflxs(ll)
      call achief_scale
      if (efiter /= "enabled") call achief_power
    enddo
    !$omp end parallel do
  endif
  call tdnflxs(ilend)

  if (lserial) write(*,*)'=====> tdchief[828] after FPE soln, aft.profiles. n=',n
  if (lserial) write(*,*)' '
  call cpu_time(t_after_soln) !-.-.-.-.-.-.-.-.-.-.-.-.-.
  call cpu_time(t_after_diag1) !-.-.-.-.-.-.-.-.-.-.-.-.-.

!..................................................................
!     Check/iterate on electric field to obtain a target current
!..................................................................
  if (efiter == "enabled") then
     ! Stop iterations, if beyond iteration limit:
    if (nefiter > nefitera) go to 21
    ! Stop iterations if n<(control turn on step):
    if (n <= noncntrl) go to 21
    if (lserial) write(*,*)'TDCHIEF/EFLDITER: Time step=',n, &
              '    Starting iteration #',nefiter
    call own_gthr(f(0,0,1,1),iyjx2*ngen)
    nefiter_all=0 ! Summ-up nefiter_out (output of eflditer)
    do ll=1,ilend ! Check current for each flux surface
       ! determine local variables depending on flux surface (l_, iy,..)
      call tdnflxs(ll)
      if(nefiter_(l_) >= 1) then
        nefiter_in=nefiter_(l_) ! remember the input value of nefiter.
        ! re-adjust elecfld(l_) if target current is not achieved:
        call tmr_start(kt_efiter)
        call eflditer ! nefiter_(l_) is both in and out; now in the data modules !
        call tmr_stop(kt_efiter)
                ! If target current is achieved, nefiter_(l_)->0 for this flux surface.
        nefiter_out=nefiter_(l_)
        nefiter_all=nefiter_all+nefiter_out
        ! nefiter_all will remain 0 if nefiter_out=0 for each flux surface.
        ! Comment the line above to skip iterations for surfaces for which
        ! target current is achieved (otherwise - check them during next iteration)
      endif
    enddo ! ll
    if (nefiter_all == 0) go to 21 ! Finished with iterations
    ! Otherwise: Restore distribution function back to value at beginning of
    ! of the time step  (saved near beginning of impanvc/impavnc0).
    do ll=1,ilend
       ! determine local variables depending on flux surface (l_, iy,..)
      call tdnflxs(ll)
      f(0:iymax+1,0:jx+1,kelec,l_)=f_(0:iymax+1,0:jx+1,kelec,l_)
      !YuP[2019-05-30] Corrected species index '1'-->'kelec'
    enddo ! ll
    nefiter=nefiter+1 ! counts iterations
    go to 20 ! Another iteration, using old f() but new elecfld()
  endif

21 continue

!     Accumulate favg time average, if tavg.ne."disabled"
  if (tavg /= "disabled") then
    do ii=1,ntavga
      tavg12=tavg2(ii)-tavg1(ii)
      if (tavg12 > 0.d0) then
        if (timet > tavg1(ii) .and. timet <= tavg2(ii)) then
          !Note: if at the end of run
          ! timet is still less than the very 1st time point
          ! for averaging t=tavg1(1)
          ! (may happen if nstop and/or dtr are too small)
          ! then the averaging process never happens,
          ! and so sumdtr remains zero.
          sumdtr=sumdtr+dtr   !Accumulate dtr, for denom in time-avg
          do ll=l1own,min(l2own,ilend)
            do k=1,ngen
              do i=0,iy_(ll) ! !YuP[2021-03-11] iy-->iy_(ll)
                do j=0,jx
                  favg(i,j,k,ll)=favg(i,j,k,ll)+dtr*f(i,j,k,ll)
                enddo
              enddo
            enddo  ! On k
          enddo  ! On ll
        endif  ! On timet
      endif  ! On tavg12>0
    enddo  ! On ii
    ! At the end of run form the distribution averaged over all
    ! "ii-blips" [tavg1(ii);tavg2(ii)]
    if (n == nstop) then
      if(sumdtr < em90)then
        ! YuP[03-01-2016] fix added for sumdtr=0 case
        if (lroot) then
          write(*,*)'tdchief WARNING: No time averaging of f was done'
          write(*,*)'tdchief WARNING: Probably t=nstop*dtr is less'
          write(*,*)'tdchief WARNING: than tavg1(1).'
          write(*,*)'tdchief WARNING: Instead of favg(), '
          write(*,*)'tdchief WARNING: the last available f() will be'
          write(*,*)'tdchief WARNING: saved into mnemonic.nc file. '
        endif
        do ll=l1own,min(l2own,ilend)
          do k=1,ngen
            do i=0,iy_(ll) ! !YuP[2021-03-11] iy-->iy_(ll)
              do j=0,jx
                favg(i,j,k,ll)=f(i,j,k,ll)
              enddo
            enddo
          enddo  ! On k
        enddo  ! On ll
      else  ! sumdtr>0
        do ll=l1own,min(l2own,ilend)
          do k=1,ngen
            do i=0,iy_(ll) ! !YuP[2021-03-11] iy-->iy_(ll)
              do j=0,jx
                favg(i,j,k,ll)=favg(i,j,k,ll)/sumdtr
              enddo
            enddo
          enddo  ! On k
        enddo  ! On ll
      endif ! sumdtr =0 or >0
      call own_gthr(favg(0,0,1,1),iyjx2*ngen)
    endif  ! On n.eq.nstop
  endif  ! On tavg

  if (efiter == "enabled") then
    !$omp parallel do num_threads(nthr) private(ll) schedule(dynamic)
    do ll=l1own,min(l2own,ilend)
      call tdnflxs(ll) ! determine l_,lr_, etc.
      call achief_power
    enddo
    !$omp end parallel do
    call tdnflxs(ilend)
  endif

!     Now f and the diagnostics go to all ranks
  call mpi_sync
  call own_gthr(f(0,0,1,1),iyjx2*ngen)
  call own_diag(1,lrors)
  if (urfmod /= "disabled" .and. urfdmp == "secondd") &
    call own_gthr(dj(0,0,1,1),(iyp1+1)*(jx+1)*ngen)
  if (transp == "enabled" .and. adimeth == "enabled") &
    call own_gthr(velsou(0,0,1,1),iyjx2*ngen)
  if (lroot) then
    if(sum(srckotot) > 0.d0)then !YuP[2020-10-20] print only if >0
      do ll=1,ilend
        write(*,'(a,2i4,1e14.7)')'sourceko: n,ll,srckotot', &
          n,ll,srckotot(ll)
      enddo
    endif
  endif

  do ll=1,ilend  ! density, energy, currents, plots
    call tdnflxs(ll) ! determine l_,lr_, etc.
    call cfpgamma ! Re-calc. Coul.Log for the new distr.func.
    call tmr_start(kt_diagnde)
    call achief_diag !-> call diaggnde: <energy>, density, energy transfer
    call tmr_stop(kt_diagnde)
      !  Write out distributions and meshes (controlled by namelist):
    call tmr_start(kt_output)
    if (n >= nstop) call dskout(ll)
    call tmr_stop(kt_output)
    call tmr_start(kt_output)
    if (n >= nstop) call dsk_gr
    call tmr_stop(kt_output)
  enddo ! ll
  !YuP[2020-02-11] Moved the updating of profiles here,
  ! after rescaling of f(), and after call_diaggnde :
  ! Need to know the values of currtp() [calc-ed in diaggnde]
  ! for some options in subr.profiles [curr_fit]
  !after "do 30" loop.
  !Reason: When transp='enabled', the call to diaggnde is done further,
  !around line 1045. The update of time-dependent profiles should be done
  !after diaggnde. Simple test: one run with transp=disabled,
  !another - with transp=enabled, but setting d_rr-->0.
  !The results should be same (at least to a good accuracy).

  call mpi_sync

!......................................................................
!     Integrate power densities over plasma volume
!......................................................................

  call diagentr_vol ! For CQL3D only (not for CQLP)

  call cpu_time(t_after_diag2) !-.-.-.-.-.-.-.-.-.-.-.-.-.

2 continue ! if nstop.eq.0, from l 328

  if (ilend == lrors-1) n_(lrors)=n_(lrors-1)

!YuP[2021-03-22] Not certain if the radial (or parallel) transport
!(about 50 lines below) should be here or few lines higher, i.e.
!in front of diagnostics part [in front of diagimpd->diagentr].
!Probably better here, otherwise f(l_) at given l_ is modified,
!and there is no corresponding power transfer diagnostics
!occuring from spatial transport.
!.......................................................................
!     Time advance spatial transport equation [except if transport
!     with soln_method=it3drv, not applicable since done in impavnc0].
!.......................................................................
  if (soln_method /= 'it3drv') then
    if(transp == "enabled" .and. n >= nontran .and. n <= nofftran)then
      if (cqlpmod /= "enabled") then ! CQL3D:
        ! The radial transport (tdtr...) routines follow. Store the results
        ! of the velocity space split in fvn. Then call the transport
        ! subroutine, tdtransp.
        call tmr_start(kt_tdtransp)
        call tdtransp
        call tdtrsavf
        call tmr_stop(kt_tdtransp)
      else  ! (cqlpmod.eq."enabled")  CQLP:
        ! Parallel transport.
        !First compute E_n+1/2 from Poisson and modify velsou accordingly
        call tmr_start(kt_wptrans)
        call wpelecf(2)
        !BH,YuP[2021-03-08] Presumably the usage of noffso(1,1) here
        ! is accidental.  Renaming it into n_sub_wp,
        ! meaning: number of smaller sub-steps withing dtreff,
        ! for shortening of parallel-transport time step:
        n_sub_wp=1 !Can make it into namelist if needed.
        dtreff=dtreff/n_sub_wp !YuP/was: dtreff/noffso(1,1)
        do in=1,n_sub_wp !YuP/was: 1,noffso(1,1)
          if (meshy == "fixed_mu") call wptramu
          if (meshy /= "fixed_mu") call wptrafx
          call wpsavf
        enddo
        !Restore the time step:
        dtreff=dtreff*n_sub_wp !YuP/was: noffso(1,1)*dtreff
        call tmr_stop(kt_wptrans)
      endif ! on cqlpmod
    endif  ! on transp, etc.
  endif  ! on soln_method.ne.it3drv

!.......................................................................
!     Plot flag and plot time set:
!.......................................................................

  iplt3d=0
  if (noplots /= "enabled1") then
    do i=1,nplota
      if(n == nplt3d(i)) then
        iplt3d=i
        tplt3d(i)=timet
      endif
    enddo
  endif

!.......................................................................
!     Diagnostics (if transp=enabled)
!.......................................................................
  call tmr_start(kt_diagtr)
  do ll=1,lrors
!......................................................................
!     determine local variables depending on flux surface (l_, iy,..)
!......................................................................
    call tdnflxs(ll)

    if (transp == "enabled") then
      call diaggnde
!..................................................
!     Compute plasma resistivity for electron runs.
!..................................................
      call restvty
!..................................................
!     Compute various diagnostics...
!..................................................
      call diag
!..................................................
!     Obtain data for time dependent plots
!..................................................
      call ntdstore
!..................................................
!     plotting logic for 3-D code...
!       (iplot set in subroutine achiefn)
!..................................................
      if ((n >= nstop .or. iplot /= 0 .or. iplt3d /= 0).and. &
          n >= nontran .and. n <= nofftran) then

        if(soln_method /= 'it3drv') then !YuP[2024-07-25] added if()
          call tdtrfcop(1) !copy frn-->f, and call diaggnde
          call diaggnde
          !If soln_method='it3drv', frn (and fvn) is not used,
          !and then gn becomes 0.0 in diaggnde.
          !Once gn=0.0, the "stop" is triggered at this mpi core
          if (l_ == lmdpln_) then
            do k=1,ngen
              xlndnr(k,lr_)=xlndn(k,lr_)
              energyr(k,lr_)=energy(k,lr_)
              currr(k,lr_)=curr(k,lr_)/3.e9
            end do
          endif
          if ((adimeth == "enabled" .or. cqlpmod /= "enabled") .and. &
            n >= nontran .and. n <= nofftran) then
            call tdtrfcop(2) !copy fvn-->f, and call diaggnde
            call diaggnde
            if (l_ == lmdpln_) then
              do k=1,ngen
                xlndnv(k,lr_)=xlndn(k,lr_)
                energyv(k,lr_)=energy(k,lr_)
                currv_(k,lr_)=curr(k,lr_)/3.e9
              end do
            endif
          endif
          call tdtrfcop(3)  !Restore f() [Copies all ngen species]
          call diaggnde     !Loops over all species
        endif !(soln_method.ne.'it3drv') !YuP[2024-07-25] added if()
        if (noplots /= "enabled1" .and. &
            (iplot /= 0 .or. n >= nstop) ) then
            !YuP[2017-11-27] Added n.ge.nstop, similar to achiefn
          call tmr_start(kt_plots)
          call pltmain ! and only when transp.eq."enabled" here
          call tmr_stop(kt_plots)
        endif
      endif ! n.ge.nstop ...
!.......................................................................
!     write some radially dependent netcdf output, similar to pltmain.
!.......................................................................
      call tmr_start(kt_netcdf)
      call netcdfmain
      call tmr_stop(kt_netcdf)
    endif !End of transp="enabled" if-block
!......................................................................
!     Store updated information.
!......................................................................
    call tdtoaray
  end do !  ll=1,lrors
  call tmr_stop(kt_diagtr)
  call mpi_sync

!YuP[2023-05-17]commented  call profiles  !YuP[2021-08-04] Moved here from line 954.
                 !Brings namelist specified profiles up to time n
!YuP[2023-05-17] why commented:
! This call redefines reden() for k=kelecg and kelecm
! [in case of imp_ne_method.eq.'ni_list']  as
!   reden= dens_ion_main*Zmain + SUM(dens_imp(kstate)*Zimp(kstate))
! So, this reden now has no relationship
! to the distribution function f().
! By design, it could be used further for rescaling f()
! but only if lbdry()= scale, consscal or conscalm
! (through calling subr.diagscal).
! In case of lbdry=conserv, the distribution is NOT rescaled,
! and plots show the redefined reden() which is not based on f().

!.......................................................................
!l    Compute flux surface average current and resistivity for CQLP case
!.......................................................................
  if (transp == "enabled" .and. cqlpmod == "enabled") call wpavg

!......................................................................
!     Compute conservation constant for transp="enabled"
!......................................................................

  if (transp == "enabled" .and. cqlpmod /= "enabled") then
    call tdtrcon
  endif

!.......................................................................
!     compute some radial diagnostics.
!.......................................................................

!%OS  still to verify and change if cqlpmod=enabled
  call tmr_start(kt_diagtr)
  call tddiag
  call tmr_stop(kt_diagtr)

!.......................................................................
!     Calc fusion rates, if sigmamod=enabled
!.......................................................................

  if (sigmamod == "enabled" .and. msig > 0) then
    icall="notfrst"
    call tmr_start(kt_fusion)
    call sigv(icall)
    call tmr_stop(kt_fusion)
  endif ! sigmamod

!.......................................................................
!     Calc xray spectra, if softxry.ne."disabled".and.kelecg.gt.0
!     Spectra is stored in the netCDF output file at each time step.
!     Also, set plot flag  [iplt3d is set above, if plotting this step].
!.......................................................................

  if (lrzmax < 3 .and. softxry /= "disabled") then
    if (lroot) then
      write(*,*)'*******************************************'
      write(*,*)'WARNING/tdchief:  SXR not computed for lrzmax.lt.3'
      write(*,*)'*******************************************'
    endif
  else
    if (softxry /= "disabled".and.kelecg > 0) then
      icall="notfrst"
      ilold=l_
      iplotsxr='no'
      if (iplt3d /= 0 .or. n == nstop .and. noplots /= 'enabled1') &
           iplotsxr='yes'
      call tmr_start(kt_sxr)
      call tdsxray(icall,iplotsxr) !Soft Xray diagnostic
      call tmr_stop(kt_sxr)
      call tdnflxs(ilold)
    endif
  endif

!.......................................................................
!     NPA synthetic diagnostic
!.......................................................................

  if (npa_diag /= "disabled".and.niong /= 0) then
    if (n == nstop .or. npa_diag == 'ncdf_all') then
      call tmr_start(kt_npa)
      call tdnpadiag(icall)
      call tmr_stop(kt_npa)
    endif
  endif

!BH090513:  BOB, check why no call tdnflxs after tdnpadiag??

!.......................................................................
!     plot radial information
!.......................................................................

  if ((iplt3d /= 0 .or. n == nstop).and.lrzmax >= 3) then
    icall="notfrst"
    if (noplots /= "enabled1") then
      call tmr_start(kt_plots)
      call tdpltmne
!         if equilibrium changed during run:
        ! Plot the change in Total N of ptcles as a func of rho, for different time.
      call plt_fow_cons ! Can be used for ZOW
      call tmr_stop(kt_plots)
    endif
  endif

  if (n == nstop.and.pltra == "enabled") then
    call tmr_start(kt_plots)
    call pltrun
    call tmr_stop(kt_plots)
  endif

!.......................................................................
!     write radial information
!.......................................................................
  if (lserial) write(*,*)'tdchief/before tdoutput: iplt3d,n=',iplt3d,n
  if (iplt3d /= 0 .or. n == nstop) then
    call tmr_start(kt_output)
    call tdoutput(2)
    call tmr_stop(kt_output)
  endif

  ! f(R,Z,u,theta):  ![2023-09-26] Copied from CQL3D-FOW version
  call tmr_start(kt_output)
  if (f4d_out /= "disabled" .and. n == nstop) call f4dwrite ![2023-09-26]
  call tmr_stop(kt_output)

  ! f(pol.angle, vpar, mu) at fixed rho==f3d_rho :
  call tmr_start(kt_output)
  if (f3d_out /= "disabled" .and. n == nstop) call f3dwrite ![2023-09-26]
  call tmr_stop(kt_output)

!.......................................................................
!     write netCDF output file, if netcdfnm.ne."disabled"
!.......................................................................
  if (lroot) then
    if (netcdfnm /= "disabled" .and. nstop /= 0) then
      if (netcdfshort == 'lngshrtf') then
        isave=0
        do i=1,nsavet
          if(n == nsave(i)) then
            isave=i
            tsave(i)=timet
          endif
        enddo
      endif
      call tmr_start(kt_netcdf)
      call netcdfrw2(1)
      call tmr_stop(kt_netcdf)
      if (urfmod == "enabled") then
        do krf=1,mrf !YuP:04-2010: Separate data file for each wave type krf
          call tmr_start(kt_netcdf)
          call netcdfrf(1,krf)
          call tmr_stop(kt_netcdf)
        enddo
      endif
    endif
  endif
!.......................................................................
!     re-write ray data at last step in text file,
!     if urfmod & urfwrray="enabled"
!.......................................................................

  if (urfmod /= "disabled" .and. urfwrray == "enabled" &
    .and. n == nstop .and. nstop /= 0) call urfwrite

!.......................................................................
!     Write tavg12, sumdtr, for tavg case
!.......................................................................

  if (tavg /= "disabled") then
    tavg12=0.d0
    do ii=1,ntavga
      tavg12=tavg12+(tavg2(ii)-tavg1(ii))
    enddo
    if (lroot) then
      if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
        write(*,*)
        write(*,*)'tavg.ne.disabled: tavg12 and sumdtr should be close'
        write(*,*)'at end of run: tavg12,sumdtr = ',tavg12,sumdtr
      endif
    endif
  endif

!.......................................................................
!     check for call exit
!.......................................................................
  call cpu_time(t_end) !-.-.-.-.-.-.-.-.-.-.-.-.-.
  call mpi_sync
  if (lroot) then
    write(*,'(a,f10.3,a,f10.3,a,f10.3)') &
                 'TDCHIEF: tcpu_urfchief=',t_urf2-t_urf1, &
                 '    tcpu_netcdf=',   t_urf3-t_urf2, &
                 '    tcpu_impavnc=', t_after_soln-t_before_soln

    write(*,'(a,2f10.3)') ' tcpu_diagnostics 1 and 2:', &
                           t_after_diag1-t_after_soln, &
                           t_after_diag2-t_after_diag1

    write(*,'(a,i5,a,f10.3)') ' Finished Time Step ======>',  n, &
                           '     tcpu(sec.)==',  t_end-t_n_start
    write(*,'(/)')
  endif

  call mpi_sync
  call tdtloop
  call tmr_stop(kt_step)

  if (n < nstop) go to 10 !-> next time step

!.......................................................................
!     write out radial diffusion coeffs at end of program, if enabled.
!.......................................................................
  if (difus_io(1) == "drrout") then
    call diffus_io(0)
    call diffus_io(1)
  elseif (difus_io(1) == "drrdrout") then
    call diffus_io(0)
    call diffus_io(2)
  endif

  return
end subroutine tdchief

end module tdchief_mod
