module tdinitl_mod
  use ainalloc_mod, only: ainalloc
  use aindflt1_mod, only: aindflt1
  use aindflt_mod, only: aindflt
  use aindfpa_mod, only: ain_transcribe
  use aingeom_mod, only: aingeom
  use ainitial_mod, only: ainitial
  use ainpla_mod, only: ainpla, set_get_adpak, set_get_pellet, set_gscreen_hesslow, &
    set_impurity_data
  use ainsetva_mod, only: ainsetva
  use ainspec_mod, only: ainspec
  use ainvnorm_mod, only: ainvnorm
  use ampfar_mod, only: ampfalloc
  use baviorbt_mod, only: baviorbt, baviorbto, deltar
  use dskout_mod, only: read_data_files
  use eqindflt_mod, only: eqindflt
  use eqinitl_mod, only: eqinitl
  use frinitl_mod, only: frinitl
  use frnfreya_mod, only: frnfreya
  use frset_mod, only: frset
  use micxinil_mod, only: micxinil, micxtab
  use micxinit_mod, only: micxinit
  use micxiniz_mod, only: micxiniz
  use ownsurf_mod, only: ownalloc
  use profiles_mod, only: profiles
  use rdc_multi_mod, only: rdc_multi
  use sigv_mod, only: sigv
  use tddiag_mod, only: tddiag
  use tdeqdsk_mod, only: tdeqdsk
  use tdnflxs_mod, only: tdnflxs
  use tdnpadiag_mod, only: tdnpadiag
  use tdoutput_mod, only: tdoutput
  use tdplteq_mod, only: tdplteq
  use tdpltmne_mod, only: tdpltmne
  use tdreadf_mod, only: tdreadf
  use tdrmshst_mod, only: tdrmshst
  use tdstin_mod, only: tdstin
  use tdsxray_mod, only: tdsxray
  use tdtoarad_mod, only: tdtoarad
  use tdtoaray_mod, only: tdtoaray
  use tdtraloc_mod, only: tdtraloc
  use tdtrdfus_mod, only: diffus_io, difus_io_scale, tdtrdfus
  use tdtrflg_mod, only: tdtrflg
  use tdtrmuy_mod, only: tdtrmuy
  use tdtrvint_mod, only: tdtrvint
  use tdtrwtl_mod, only: tdtrwtl
  use tdwrng_mod, only: tdwrng
  use tdxinitl_mod, only: tdxinitl
  use urfindfl_mod, only: urfindfl
  use urfinitl_mod, only: urfinitl
  use urfsetup_mod, only: urfsetup
  use wpalloc_mod, only: wpalloc
  use wpchgdy_mod, only: wpchgdy
  use wpinitl_mod, only: wpinitl
  use wploweq_mod, only: wploweq
  use wpmshchk_mod, only: wpmshchk
  use wptrmuy_mod, only: wptrmuy
  implicit none
  private
  public :: tdinitl

contains

subroutine tdinitl ! called only at n=0
  use param_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use threads_m
  use equil_m
  use freya_m
  use impur_m
  use mpi_m
  use plot_m
  use solver_m
  use timers_m
  use trans_m
  integer :: ieq_tot, ipresent, ir, jtm, jtmm, k, kopt, ll, nthr
  real(dp) :: dens_nd0, dens_ne, dmpellet_sum, dtdelay, raxis, t_data, tau_r, temp_te, &
    z1av, z2av
  save

!..................................................................
!     This routine initializes the arrays required by CQL3D.
!     It also controls the initialization of distribution
!     functions and quasilinear coefficients.
!..................................................................

  character(8) :: icall,iplotsxr
  character(128) :: filenm ! template for file name with data
  real(dp) :: ZDISTR(100) ! local, for subr. ADCDO()

  if (n > 0) return

!..................................................................
!     set defaults for namelisted quantities and other variables
!..................................................................

  call aindflt
  call eqindflt
  call urfindfl
  call aindflt1

!..................................................................
!     read in namelist input for CQL3D
!..................................................................
  open(unit=2,file='cqlinput',status='old')
  read(2,setup)
  read(2,trsetup)
  read(2,sousetup)
  read(2,eqsetup)
  read(2,rfsetup)
  close(2)

  if (partner == "selene") then
    open(unit=18,file='kcqlsel',status='old')
    read(18,2) ncount,noplots
    eqdskalt="enabled"
    close(unit=18)
  endif
2 format(i5,a8)

!..................................................................
!     Call routine which finds electron and ion species indices.
!..................................................................

  call ainspec

!.......................................................................
!     set variables dependent on input variables
!     (May add an impurity ion, increasing species indices, if
!      iprozeff.ne.'disabled').
!.......................................................................

  call ainsetva(1) ![2024]check everything except those related to FREYA

  !------- General data on impurity ions; All ionization states ----
  !YuP[2020-07-02] Earlier, this subr. was part of set_gscreen_hesslow.
  ! Now separated, for better logic flow.
  nstates=0 !Initialize; To be found in subr.set_impurity_data below.
  ! If no suitable impurity is present
  ! (example: imp_type is set to 0 in cqlinput),
  ! then nstates remains 0 ==> Effectively, no impurities.
  if( (imp_depos_method /= 'disabled').or. &
      (read_data == 'nimrod')              )then
      !BH,YuP[2021-01-21] added option when data is obtained from files.
      !Value of imp_type should match NIMROD data files. Select from:
      !imp_type: 1->He,2->Be,3->C,4->N,5->Ne,6->Ar,7->Xe,8->W,9->B
    call set_impurity_data !-> bnumb_imp(0:nstates),excit_enrgy(0:nstates),etc
    !Some arrays that depend on nstates
    ! are allocated in subr.set_impurity_data.
    !Other could be allocated in ainalloc, e.g. those that depend on
    ! combination of nmax+nstates.
  endif

!.......................................................................
!     Allocate arrays and radial transport arrays, if required
!.......................................................................

  call tmr_start(kt_alloc)
  call ainalloc
  call tmr_stop(kt_alloc)
  if (ampfmod == "enabled" .and.cqlpmod /= "enabled") call ampfalloc

  if (transp == "enabled" .and. cqlpmod /= "enabled") call tdtraloc
  if (transp == "enabled" .and. cqlpmod == "enabled") call wpalloc

!.......................................................................
!     print namelists
!.......................................................................

  if (nmlstout == "enabled") then
    open(unit=2,file='cqlinput',delim='apostrophe',status='old')
    if (lserial) write(6,*)'  In tdinitl: '
    if (lserial) write(6,setup0)
    if (lserial) write(6,setup)
    if (lserial) write(6,trsetup)
    if (lserial) write(6,sousetup)
    if (lserial) write(6,eqsetup)
    if (lserial) write(6,rfsetup)
    close(2)
  elseif (nmlstout == "trnscrib") then
    if (lserial) write(6,*)'  In tdinitl: '
    call ain_transcribe("cqlinput")
  else
    if (lserial) write(6,*)
    if (lserial) write(6,*) 'mnemonic = ',mnemonic
    if (lserial) write(6,*)
  endif
  call mpi_sync

!..................................................................
!     Call the initialization routines for the appended modules..
!..................................................................
  call eqinitl
  call urfinitl ! mrfn= is set here also
  call frinitl
  open(unit=2,file='cqlinput',delim='apostrophe',status='old')
  call frset(lrz,noplots,nmlstout,ngen,kfrsou(1:kb))   ! Uses unit 2
  !It reads &frsetup, saves frmod,etc., into fr_input_m.f90
  close(2)
  call mpi_sync

  if (machine /= "toroidal") call tdwrng(1)
  !YuP[2024-02-27] Here, frmodp is not set yet,

!.....................................................................
!     This routine initializes the normalized theta mesh that is used
!     if the meshes on the various flux surfaces are linked.
!.....................................................................

  call tdtrmuy
  if (lserial) write(*,*)'aft. tdtrmuy: iymax=',iymax

!.....................................................................
!     Call routine which initializes certain arrays using input
!     data. Also initialize the radial (rz) mesh and some plasma
!     parameters arrays.
!.....................................................................

  if(lrzmax > 1) call tdxinitl
  call mpi_sync

!.....................................................................
!     Call routines to initialize any time-dependent (parabolic,...)
!     profiles, and to set them up in place of profiles
!     otherwise set up in tdxinitl.
!.....................................................................

  if(nbctime > 0 .and. iprozeff == "curr_fit")then
       !If nbctime.gt.0, and this is a restart case, then for
       !iprozeff.eq."curr_fit, need to restore the zeff(ll)
       !from end of the previous run (from distrfunc.nc).
    if(nlrestrt == "ncdfdist")then
      call tdreadf(3)  !kopt=3 restores zeff profile
    endif  !On nlrestrt.eq."ncdfdist"
    !YuP[2020-02-11] Moved this part from profiles to tdinitl
  endif
  call mpi_sync

!.....................................................................
!     Determine mesh normalization constant vnorm.
!.....................................................................

  call ainvnorm
  call mpi_sync

!.......................................................................
!l    1.1 Loop over all radial mesh points lr=1,..,lrzmax to determine
!     the plasma and equilibrium parameters on the full radial mesh
!     Also determine the mesh parallel to the magnetic field line
!.......................................................................

  if (cqlpmod == "enabled" .and. numclas == 1 .and. ls == lsmax)then
    lz=lz/2+1 !CQLP
    lsmax=lsmax/2+1
    ls=ls/2+1
  endif

  call tmr_start(kt_iniequil)
  do ll=lrzmax,1,-1

!.......................................................................
!     Sets up the parameters on each lrzmax flux surface. Thus does not
!     define lr_=lrindx(l_), but lr_=l_, l_=1,lrzmax
!     (Not like in tdnflxs)
!......................................................................

    l_=ll
    lr_=ll
!     these two indices should not be used in loop 110 => set to -1, to detect
!     out of bound errors
    lmdpln_=-1
    indxlr_=-1

!..................................................................
!     Call an initialization routine which determines flux surface
!     geometry and magnetic field structure.
!..................................................................

    call aingeom !-> eqcoord-> eqfndpsi-> eqorbit-> trace flux surf.
         ! solr(l,lr_), solz(l,lr_) are R,Z coords. of flux surface
!.......................................................................
!     Initialize mesh along the magnetic field line, as well as
!     density and temperature profiles if cqlpmod=enabled
!.......................................................................

    call micxiniz

!..................................................................
!     Copy some radial and non-time dependent diagnostic quantities
!..................................................................

    call tdtoarad

  end do ! ll=lrzmax,1,-1
  call tmr_stop(kt_iniequil)

  if (lroot) then
    do ir=1,lrz
      write(*,'(a,i3,4e13.5)')'ir,rya,rpcon,rmcon,equilpsi=', &
                   ir,rya(ir),rpcon(ir),rmcon(ir),equilpsi(ir)
    enddo
  endif

  !-----------------------------------------------------------------
  !BH,YuP[2021-01-21] Option to read data files.
  !(Initial purpose - coupling with NIMROD.
  ! Can be extended to coupling with other codes.)
  if(read_data == 'nimrod')then
    kopt=1 ! Setup radial grid ryain() based on R-grid in data files,
    !also fill-up spline-t arrays like enein_t(), tein_t(), etc.
    !This part should be called AFTER set_impurity_data, because
    !we need to know the number nstates for a given impurity type.
    jtmm=0 ! to be incremented
    do jtm=1,nbctime !nbctime was set to number of data files in ainsetva,
      !which is the number of time slices in case of read_data='nimrod'
      call read_data_files(read_data_filenames(jtm),jtm, &
                              ipresent,t_data,kopt)
      if(ipresent == 1)then ! File is found
        jtmm=jtmm+1
        bctime(jtmm)=t_data ![sec], from reading 1st line in data file
        if (lroot) then
          write(*,*)'Done jtm,jtmm,read_data_filenames=', &
            jtm,jtmm, &
            TRIM(read_data_filenames(jtmm)), &
            '  bctime[s]=',bctime(jtmm), '  E(r=0)=',elecin_t(1,jtm)
          write(*,*)'  '
        endif
      endif
    enddo ! jtm
  endif ! read_data
  !-----------------------------------------------------------------

  !YuP[2021-02-08] Moved calls to read_data_files and to profiles
  !here, after call to aingeom->eqcoord related subroutines.
  !For subr.read_data_files, need to have arrays related to geometry
  !of flux surfaces, because it evaluates resistivities.
  !And subr.profiles should be called after read_data_files.
  call profiles

!.......................................................................
!     Determine equilibrium parameters at lower half of cross-section
!     on lrindx(1) flux surface
!.......................................................................

  if (cqlpmod == "enabled" .and. numclas == 1 .and. ls == lsmax)then
    lz=2*(lz-1)
    lsmax=2*(lsmax-1)
    ls=2*(ls-1)
    if (lserial) write(*,*)'tdinitl before wploweq: lz,ls,lsmax=', lz,ls,lsmax
    call wploweq
  endif

!.....................................................................
!     Redefines mu-mesh at midplane if needed
!.....................................................................

  if (cqlpmod == "enabled" .and. meshy == "fixed_mu" .and. &
    tfac < 0.0) call wptrmuy

!.......................................................................
!l    1.1.2 Initialize some plasma parameters on entire lrzmax mesh
!.......................................................................

  call ainpla

!.....................................................................
!l    1.1.3 First Loop over spatial variable index for which the equations
!     will be solved to compute y-mesh on all l_ indices
!     (this takes micxinit out of ainitial subroutine)
!.....................................................................
  call tmr_start(kt_inimesh)
  do ll=lrors,1,-1

!......................................................................
!     determine local variables depending on variable index l_
!......................................................................

    call tdnflxs(ll)

!.......................................................................
!     call a routine to determine meshes y, x and related quantities
!.......................................................................

    call micxinit

  end do

  ieq_tot=0
  do ll=1,lrors
    call tdnflxs(ll) !YuP[2021-03-04] Added (just in case)
    ieq_tot=ieq_tot+inewjx_(ll) ! inewjx_() is defined in micxinit
    if (ll == 1) then
      ieq_(ll)=1
    else  ! Eqn no. at beginning of each flux surface:
      ieq_(ll)=ieq_(ll-1)+inewjx_(ll-1)
    endif
  enddo
  ieq_(lrors+1)=ieq_tot

!     Which MPI rank does which surfaces, and the arrays for them
  call tmr_start(kt_alloc)
  call ownalloc
  call tmr_stop(kt_alloc)

!.......................................................................
!     adapt dyp5(iyh) and dy(iyh) such that sum(cynt2) over i is constant
!     on all l_ surfaces
!.......................................................................

  if (nchgdy == 1) then
    do ll=1,lrors
      call tdnflxs(ll)
      call wpchgdy ! called for each l_
    end do
  endif
  if (lserial) write(*,*)'iymax=',iymax
  ! YuP[Sept-2014] moved this part outside of ainitial:
  ! needed for proper work of FOW-logic.
  !SF[2026-12-28] Tables that do not depend on the surface, once; then the
  !surfaces are divided over the threads (CQLP: one call depends on the other)
  call micxtab
  nthr=nthreads
  if (cqlpmod == "enabled") nthr=1
  !$omp parallel do num_threads(nthr) private(ll) schedule(dynamic)
  do ll=lrors,1,-1
    call tdnflxs(ll)
    call micxinil ! integration coefficients, mostly for cfpcoefn:
    ! gamma,alphan,cog,cosz,zmaxpsi (uses bbpsi,solrz from micxiniz)
      !set tau-->1.0 and dtau-->1.0 (instead of getting them from baviorbto)
      !For CQLP, tau and dtau should not be needed.
      !From tests, resetting them to 1.0 does not affect the solution,
      !but it does change some diagnostics:
      !- parallel distribution (see subr. fle_pol),
      !- printout "Connor", "One2/spt(Z)", etc, probably through <1/R>
      !  and similar BA values from subr.bavgmax.
      !  (Not "Hinton" resistivity)
    if (l_ == lmdpln_) then
       ! calculate tau()==v*tauB_ZOW [also dtau(), vptb()]
       !In CQLP, baviorbto is called with l_=1 only
      if(taunew == "enabled") then
        call baviorbt ! must be called after micxiniz
      else
        call baviorbto
      endif
    endif
  enddo
  !$omp end parallel do
  call tdnflxs(1)

!....................................................................
!     Set some more radial mesh quantities.
  call tmr_stop(kt_inimesh)
  call tdrmshst !must be called AFTER: aingeom,tdtoarad,micxinit,micxinil
  if (lserial) write(*,*)'aft tdrmshst 1'
!....................................................................

!BH160530
!     Must be called after micxiniz and baviorbt/baviorbto:
!YuP[07-2017] exclude simplban  - deltar is not needed.
  if(ndeltarho /= "disabled")then
     !YuP[2020-10-20] Removed lossmode from if() below.
     !deltarho-related arrays are not used in sub.losscone, for now.
    call deltar
  endif

  !------------------------- contribution from partially ionized ions -----
  !YuP[2019-07-29] Set gscreen(p) function (of normalized momentum p)
  !that describes the effect of partially screened ions
  !on enhanced scattering of electrons (fast electrons can "probe"
  !the inner structure of a partially ionized ion).
  !Also, set hbethe(p) function that describes the slowing down
  !of free electron on bound electrons in partially ionized ion
  !or neutral atom.
  !See Hesslow et al, JPP-2018,vol.84, Eq.(2.25) and (2.31).
  if(gamafac == "hesslow" .and. kelecg == 1)then
    call set_gscreen_hesslow !(imp_type is in namelist)
    !This subroutine requires x(j) mesh, gamma(j) values,
    !so it should be called AFTER micxinil.
    !It uses data for different chemical elements,
    !with different ionization states.
  endif !(gamafac.eq."hesslow" .and. kelecg.eq.1)

!.....................................................................
!l    1.2 Loop over spatial variable index for which the equations will be
!     solved. Compute initial distributions and sources etc.
!.....................................................................

  call tmr_start(kt_inisurf)
  do ll=lrors,1,-1

!......................................................................
!     determine local variables depending on variable index l_
!......................................................................

    call tdnflxs(ll)

!.....................................................................
!     transfer input data from CQL3d to CQL
!.....................................................................

    call tdstin

!.....................................................................
!     Call spatial variable "surface" initialization routine
!..................................................................

    call ainitial ! mrfn= is set here also (in vlf or vlh)

!..................................................................
!     Call a routine to initialize some urf module routines.
!..................................................................

!     Tried following, but gives problem of code stopping?? [BH041111].
!        if (cqlpmod.ne."enabled".and.urfmod.ne."disabled") call urfsetup
    if (cqlpmod /= "enabled") call urfsetup ! mrfn= is set here also

!..................................................................
!     Copy some diagnostic quantities
!..................................................................

    call tdtoaray

  end do !ll
  call tmr_stop(kt_inisurf)
  call mpi_sync

!----------------------------------------------------------------------

!..................................................................
!     If running with the Brambilla code, create and dump and eqdsk
!     file for Brambilla ray tracing code to read in.
!..................................................................

  if (partner == "bramb") then
    call tdeqdsk
  endif

!....................................................................
!     Set some more radial mesh quantities.
!....................................................................

  call tdrmshst

!..................................................................
!     Call first-order radial orbit-shift module
!..................................................................

!....................................................................
!     Call routines to set up radial integration coefficients, radial
!     diffusion and advection coefficients, certain flags and the radial
!     Chang-Cooper weights.
!....................................................................

  if (transp == "enabled") then
    if (cqlpmod /= "enabled") then
!     warning: these routines use lrors, not lrzmax
      call tdtrvint ! CQL3D only (not CQLP)

!         Obtain radial diffusion d_rr, and optionally
!         pinch velocity d_r, from file.  In this case, the
!         d_rr and d_r can be multiplied by a time-dependent
!         scale factor at point of use, in trans.h and tdtravct.
!         The read in d_rr/d_r won't be changed.
      if (difus_io(1) == "drrin") then
        call diffus_io(3) !Reads d_rr
        if (n_d_rr /= 0) then
           !Getting time-dep scale factor at t=0
          do k=1,n_d_rr   !n_d_rr obtained in diffus_io
            drrt(k)=difus_io_scale(k,1)
          enddo
        endif
      elseif(difus_io(1) == "drrdrin") then
        pinch="disabled"   !Since getting d_r from file
        call diffus_io(4) !Reads d_rr and d_r
        if (n_d_rr /= 0) then
           !Getting time-dep scale factor at t=0
          do k=1,n_d_rr   !n_d_rr obtained in diffus_io
            drrt(k)=difus_io_scale(k,1)
            drt(k)=difus_io_scale(k,2)
          enddo
        endif
      else
        call tdtrdfus ! CQL3D only (not CQLP)
      endif

      call tdtrflg ! CQL3D only (not CQLP)
      call tdtrwtl ! Both CQL3D and CQLP (Sets all dl(,,,)=0.5)
    else ! (cqlpmod.eq."enabled")
      call wpinitl
    endif
  endif
  call tddiag

!     check some mesh values
  call wpmshchk  !disabled by somebody

!.....................................................................
!     Set up sigma-v calculation
!.....................................................................

  if (sigmamod == "enabled")  then
    icall="first"
    call sigv(icall)
  endif

!.....................................................................
!     Set up soft X-ray and NPA diagnostic.
!.....................................................................

  if (lrzmax >= 3) then
!**bh if (softxry.eq."enabled".and.kelecg.gt.0.and.eqmod.ne."enabled")
    if (softxry /= "disabled".and.kelecg > 0) &
      then
      icall="first"
      if (noplots /= "enabled1") then
        iplotsxr='yes'
      else
        iplotsxr='no'
      endif
      call tdsxray(icall,iplotsxr)
    endif
    if (npa_diag /= "disabled".and.niong /= 0) then
      icall="first"
!BH_to skip first call, per Vincent Tang:     call tdnpadiag(icall)
!BH100816:  No.      Also, actually for npa, icall has no effect,
!BH100816:  as calculation as setup repeated each call to tdnpadiag.
      call tdnpadiag(icall)
    endif
  endif

!..................................................................
!     Call the neutral beam source module
!..................................................................

!BH171014:  Enable calls for multiple beam species.
  ! nbeams,nbeamsp= 0,0   here
  call frnfreya(frmodp,fr_gyrop,beamplsep,beamponp,beampoffp, &
                nbeamsp,hibrzp,mfm1p,noplots,kfrsou,src_nbi_ep)
  !YuP[2024-02-27] Now frmodp is set,
  !(passed from freya_m.f90 to the data modules, as frmodp=frmod, etc).
  !nbeamsp is one of outputs: got value from nbeams (cqlinput variable)
  !Now nbeamsp is saved into the data modules

  call ainsetva(2) ![2024-02-27] To verify FREYA-related vars.
  if (frmodp == "enabled") then !YuP[2025-12-12] added if
  !Note: frmodp is set in frnfreya(frmodp,....)
    if (lroot) then
      write(*,*)'tdinitl/aft.frnfreya: mfm1, nbeamsp,src_nbi_ep=', &
        mfm1p,nbeamsp,src_nbi_ep
      write(*,*)'tdinitl/aft.frnfreya: kfrsou(1:nbeamsp)=', &
        kfrsou(1:nbeamsp)
    endif
  endif !(frmodp.eq."enabled") !YuP[2025-12-12] added if
!
!     Initialize ibeampon/ibeamponp (present and previous time step)
  if (frmodp == "enabled") then
    ibeampon=0   !Reset in tdchief, for pulse beam
    ibeamponp=1  !Indicates beam source calculated
  else
    ibeampon=0
    ibeamponp=0
  endif

!..................................................................
!     Plot out initial radial profiles
!..................................................................
  if (noplots /= "enabled1") call tdpltmne

!..................................................................
!     Read RF diffusion coefficient data for multiple flux
!     surfaces if rdcmod="format1" or "aorsa" or "format2"
!..................................................................

  if (rdcmod == "format1" .or. rdcmod == "aorsa" &
                          .or. rdcmod == "format2") then
    !YuP[2025-05-12] Only for 1st general species. NEEDS fixing
    call tmr_start(kt_rdcmulti)
    call rdc_multi
    call tmr_stop(kt_rdcmulti)
  endif

!..................................................................
!     print initial output and plot equilibrium surfaces
!..................................................................
  call tmr_start(kt_output)
  call tdoutput(1)
  call tmr_stop(kt_output)
  if (noplots /= "enabled1") then
    if((eqmod == "enabled") .or. &
       (eqmod == "disabled" .and. psimodel == "spline") )then
    !In case of eqmod='disabled', solr() and solz() can be empty,
    ! so tdplteq would fail.
    !Actually, with psimodel='spline', they are set now !YuP[2020-01-29]
      call tdplteq(0) !'0' means no rays (Here, no data on rays yet)
    endif
  endif

!------------------------- contribution from partially ionized ions -----
  if((imp_depos_method /= 'disabled').and.(kelecg == 1))then
     !YuP[2020-06-24] Changed (gamafac.eq."hesslow") to (imp_depos_method.ne.'disabled')
     !   [a more general logic]
     !YuP[2020-06-22] Moved this call to set_gscreen_hesslow,
     !about 300 lines up, BEFORE call ainitial(which calls diaggnde),
     !because diaggnde calculates zeff()
     !and zeff4() (at each n, including n=0).
     !-------------------------------------------------------
     !--- Setup arrays/table for calculation of <Z> and <Z^2>
     !    for a given impurity (imp_type)
    kopt=0 !Read data file, find value of nstates, setup arrays/table
    ! Note: INPUT argument imp_type is obtained from namelist.
    temp_Te=0.d0 ! Not needed during setup
    dens_nD0=0.d0 ! Not needed during setup
    dens_ne=0.d0 ! Not needed during setup
    tau_r=0.d0 ! Not needed during setup
    if(adpak == 'enabled')then
      call set_get_ADPAK(kopt,imp_type, &
                         temp_Te,dens_nD0,dens_ne,tau_r, &
                         z1av,z2av)
     !(INPUT: kopt,imp_type,temp_Te,dens_nD0,dens_ne,tau_r)
    endif ! if adpak.ne.enabled, subr.ADCDO will be used.

    !---> For pellet propagation/ablation model:
    if(imp_depos_method == 'pellet') then
      if (lserial) write(*,*)'--- CALLING set_get_pellet(kopt=0...) ---'
      kopt=0 ! to setup some arrays and calc. pellet_Cablation
      pellet_rho=2.0 !For plots, will be found at t>pellet_tstart.
      pellet_Mrem=pellet_M0 !For plots, remaining mass; here: t=0
      temp_t0(kelecg,1:lrz)=temp(kelecg,1:lrz) ! before pellet starts
      reden_t0(kelecg,1:lrz)=reden(kelecg,1:lrz) ! before pellet starts
      temp_wk(1:lrz)=temp(kelecg,1:lrz)
      reden_wk(1:lrz)=reden(kelecg,1:lrz)
      call set_get_pellet(kopt, timet, lrz, rmag, &
            rpcon(1:lrz), rmcon(1:lrz), dvol(1:lrz), &
            temp_wk(1:lrz), reden_wk(1:lrz), &
            pellet_V, pellet_M0, pellet_Rstart, pellet_tstart, &
            pellet_rcloud1, pellet_rcloud2, pellet_rp0, &
            pellet_pn, pellet_pt, pellet_pm, &
            ipellet_method, pellet_fract_rem, &
            ipellet_iter_max, pellet_iter_accur, pellet_Cablation, &
               Gablation,dMpellet_sum, dMpellet_dvol_sum(1:lrz) )
      ! To calculate particle density, use  convert= Avogadro/atw
      ! where atw is the atomic weight (40 g/mol for Argon), or simply
      ! (Avogadro*proton)/(atw*proton) = 1.0/fmass_imp
      ! where fmass_imp=atw*proton (in the data modules)
      if (lroot) then
        write(*,*)'--- just after set_get_pellet(kopt=0...) ---'
        write(*,*)'timet=',timet, ' Raxis,rmag=',Raxis,rmag
        write(*,*)'pellet_Cablation=',pellet_Cablation
      endif
      ! Note: At given instant t=timet, pellet is at
      ! Rpellet(t)= pellet_Rstart -pellet_V*(timet-pellet_tstart)
      ! It means that a given flux surface at R=rpcon(lr)
      ! is reached by pellet at instant
      ! t= pellet_tstart +(pellet_Rstart-rpcon(lr))/pellet_V
      ! We use this t as the onset time for the
      ! exp(-(t-tstart)/tau) temperature drop,
      ! i.e. as the value for
      ! temp_expt_tstart(lr) in case of iprote='prb-expt' option.
      dtdelay= 0.d0 !1.0*((rpcon(lrz)-rmag)/lrz)/pellet_V
      do ll=1,lrz
        if(temp_expt_tstart(ll) == 0.d0)then
          temp_expt_tstart(ll)= pellet_tstart +dtdelay+ &
                     (pellet_Rstart-rpcon(ll))/pellet_V
          temp_expt_T1(:,ll)=temp(:,ll) ! save the initial T
          !for the start of fast drop. It will be reset in profiles.f90
          if (lroot) write(*,*)'ll,temp_expt_tstart(ll)', &
            ll,temp_expt_tstart(ll)
        endif
      enddo
      ! Note that we DO NOT consider the region of R
      ! inboard of magnetic axis (rmcon(lr) values).
      ! We assume that as soon as the pellet reaches
      ! R=rpcon(lr) radius, the temperature decay happens
      ! at entire surface at once, i.e. at rpcon(lr)
      ! and rmcon(lr) points the values of temp_expt_tstart(lr)
      ! are same (same flux surface).
    endif ! imp_depos_method.eq.'pellet'

   !--- FOR TEST ONLY ------------------------
   ! Checked: With a very small time step
   !(230 time steps for pellet to cross full R range),
   ! and with a very large time step (one step to cross plasma)
   ! the results are same - dMpellet_dvol_sum() as a func. of rho
   ! is same.
   !----END OF TEST --------------------------
  endif ! (imp_depos_method.ne.'disabled') .and. kelecg.eq.1

!------------------------- contribution from partially ionized ions -----

  return
end subroutine tdinitl

end module tdinitl_mod
