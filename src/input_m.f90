! Input variables and namelists. cqlinput_help describes them, aindflt, eqindflt and urfindfl set the defaults.
module input_m
  use param_m
  implicit none

  !.......................................................................
  !     nml variables that take on the values assigned to parameters.
  !.......................................................................
  integer :: iy, jx, lfield, lz, lrz, lrzmax, ls, lsmax, mx, nbctime, negyrg, ngen, &
    nmax

  !.......................................................................
  !     SCALAR INPUT FOR NAMELIST SETUP...
  !.......................................................................

  character(8) :: chang, eqmod, eleccomp, f4d_out, f3d_out, tavg, iactst, &
    ineg, idrop, idskf, idskrf, implct, lbdry0, locquas, &
    taunew, meshy, netcdfvecal, netcdfvecc, netcdfvece, netcdfvecrf, &
    netcdfvecs, noplots, psimodel, pltinput, pltlim, &
    plturfb, pltra, pltfvs, pltd, pltprpp, pltfofv, pltlos, pltdn, pltvecal, &
    pltvecc, pltvecrf, pltvece, pltstrm, pltflux, profpsi, qsineut, trapmod, &
    relativ, sigmamod, soln_method, lu_method, symtrap, syncrad, &
    bremsrad, tandem, gamafac, nmlstout

  character(256) :: netcdfnm, mnemonic
  character(8) :: izeff, netcdfshort

  integer :: colmodl

  real(dp) :: btor, bth, deltabdb, dtr, dtr0, xsink, esink, &
    ephicc, eoved, enorm, enorme, enormi, gamaset
  integer :: isigtst, isigsgv1, isigsgv2, kenorm, nnspec

  complex(dp) :: vlfemin(nmodsa), vlfeplus(nmodsa)

  integer :: nstop, ncoef, nchec, nrstrt, nstps, nfpld, noncntrl, nonel, &
    noffel, nonvphi, noffvphi, nonloss, noffloss
  real(dp) :: pltlimm, trapredc, scatfrac, radmaj, radmin, &
    sigvi, sigvcx, gmres_tol, brfac, brfac1, brfacgm3, tfac, tfacz, temp_den, &
    vnorm

  real(dp) :: mpwr(0:ntotala), npwr(0:ntotala), megy(ngena), negy(ngena), &
    mtorloss(ngena), ntorloss(ngena), mpwrzeff, npwrzeff, mpwrvphi, npwrvphi, &
    mpwrelec, npwrelec, mpwrxj, npwrxj

  real(dp) :: zrelax, zrelax_exp

  real(dp) :: xfac, xpctlwr, xpctmdl, xlwr, xmdl, xsinkm, elecscal, &
    enescal, zeffscal, vphiscal, tescal, tiscal, bctimescal, bctshift

  !..................................................................
  !     VECTOR DIMENSIONED NAMELIST SETUP.....
  !..................................................................

  character(8) :: kpress(ntotala), kfield(ntotala), lbdry(ngena), &
    lossmode(ngena), regy(ngena), torloss(ngena), difus_type(ngena), difus_io(ngena)

  character(256) :: lossfile(ngena)

  real(dp) :: bnumb(ntotala), fmass(ntotala), pltflux1(7), enloss(ngena), &
    gamegy(ngena), paregy(ngena), peregy(ngena), pegy(ngena), zeffin(0:njenea), &
    vphiplin(0:njenea), ennl(npaproca), ennb(npaproca), ennscal(npaproca), &
    bctime(nbctimea), dtr1(ndtr1a), zeffc(nbctimea), zeffb(nbctimea), elecc(nbctimea), &
    elecb(nbctimea), vphic(nbctimea), vphib(nbctimea), xjc(nbctimea), xjb(nbctimea), &
    totcrt(nbctimea), tavg1(ntavga), tavg2(ntavga)
  integer :: ioutput(2), isigmas(6), nondtr1(ndtr1a), nplot(nplota), nsave(nsavea), &
    kfrsou(kb)

  !..................................................................
  !     TWO DIMENSIONAL NAMELIST SETUP.....
  !..................................................................

  character(8) :: kspeci(2,ntotala)

  real(dp) :: tauloss(3,ngena), fpld(10,ngena), redenc(nbctimea,ntotala), &
    redenb(nbctimea,ntotala), tempc(nbctimea,ntotala), tempb(nbctimea,ntotala)

  !**********************************************************************
  !     The following variables have as their last dimension lrza.
  !     Thus they are dimensioned with respect to the radial coordinate.
  !     If lrza=1  ==> single flux surface CQL run.
  !     Note that input variable lrz can be less than lrza. For some of
  !     the larger arrays we allocate space using lrz rather than
  !     dimensioning with lrza to save some space.

  !     VECTORS

  !**********************************************************************

  real(dp) :: elecfld(0:lrza), tbnd(lrorsa), rovera(lrza)
  integer :: lrindx(0:lrorsa), lsindx(0:lrorsa)

  !..................................................................
  !     2-D ARRAYS
  !..................................................................

  real(dp) :: reden(ntotala,0:lrza), temp(ntotala,0:lrza)

  real(dp) :: tauegy(ngena,0:lrza), eparc(ngena,0:lrza), eperc(ngena,0:lrza), &
    simpbfac, faccof
  integer :: isoucof

  !..................................................................
  !     3-D ARRAYS
  !..................................................................

  !..................................................................
  !     4-D ARRAYS
  !..................................................................

  real(dp) :: eegy(negyrga,2,ngena,lrza)
  integer :: jegy(negyrga,2,ngena,lrza)

  !*****************************************************************
  !     BEGIN arrays for analytic ion source (sou..) routines
  !*****************************************************************

  real(dp) :: mpwrsou(0:ngena), npwrsou(0:ngena)

  integer :: nso

  character(8) :: pltso, soucoord, knockon, flemodel

  integer :: nsou, nonko, noffko, jfl
  real(dp) :: soffvte, soffpr, xlfac, xlpctlwr, xlpctmdl, xllwr, xlmdl

  integer :: nonso(ngena,nsoa), noffso(ngena,nsoa)

  !*****************************************************************
  !     BEGIN arrays for rf package..(rf...,vlh[B,...,vlf...) routines
  !*****************************************************************
  character(8) :: urfmod, vlfmod, vlfnpvar, vlhmod, vprprop, vlhplse, &
    vlhprprp(nmodsa), rfread, rdcmod, rdc_clipping, rdc_netcdf
  character(256) :: rffile(nmodsa), rdcfile(nrdca)

  integer :: nrf
  real(dp) :: vlhmodes, vdalp, vlh_karney, vlhpon, vlhpoff, vlfmodes, rdc_upar_sign

  integer :: nonrf(ngena), noffrf(ngena)
  real(dp) :: dlndau(nmodsa), vparmin(nmodsa), vparmax(nmodsa), vprpmin(nmodsa), &
    vprpmax(nmodsa), vlhpolmn(nmodsa), vlhpolmx(nmodsa), vlffreq(nmodsa), &
    vlfharms(nmodsa), vlfharm1(nmodsa), vlfnp(nmodsa), vlfdnp(nmodsa), &
    vlfddnp(nmodsa), vlfpol(nmodsa), vlfdpol(nmodsa), vlfddpol(nmodsa), &
    vlfnperp(nmodsa), vlfdnorm(nmodsa), vlfparmn(nmodsa), vlfparmx(nmodsa), &
    vlfprpmn(nmodsa), vlfprpmx(nmodsa)

  !..................................................................
  !     arrays in input
  !..................................................................

  real(dp) :: acoefne(4), acoefte(4), ryain(njenea), elecin(njenea), &
    enein(njenea,ntotala), tein(njenea), tiin(njenea), ennin(njenea,npaproca), &
    rya(0:lrza+1), thet1(nva), thet2(nva), thet1_npa(nva), thet2_npa(nva)
  integer :: irzplt(lrorsa), nplt3d(nplota)

  real(dp) :: enein_t(njenea,ntotala,nbctimea), tein_t(njenea,nbctimea), &
    tiin_t(njenea,nbctimea), zeffin_t(njenea,nbctimea), elecin_t(njenea,nbctimea), &
    xjin_t(njenea,nbctimea), vphiplin_t(njenea,nbctimea)
  real(dp) :: ennin_t(njenea,nbctimea,npaproca)  !neutrals,impurities,etc.

  real(dp) :: sellm1z(ngena,nsoa,0:lrza), sellm2z(ngena,nsoa,0:lrza), &
    seppm1z(ngena,nsoa,0:lrza), sem1z(ngena,nsoa,0:lrza), sem2z(ngena,nsoa,0:lrza), &
    sthm1z(ngena,nsoa,0:lrza), scm2z(ngena,nsoa,0:lrza), szm1z(ngena,nsoa,0:lrza), &
    seppm2z(ngena,nsoa,0:lrza), szm2z(ngena,nsoa,0:lrza), asorz(ngena,nsoa,0:lrza)

  !****************************************************************
  !     BEGIN arrays for 3-d (td..) driver.
  !****************************************************************

  integer :: ndifus_io_t  !Max to be nbctimea

  !..................................................................
  !     scalars in input
  !..................................................................

  character(8) :: bootst, bootcalc, bootupdt, iprone, iprote, iproti, iprozeff, &
    iprovphi, iproelec, ipronn, iprocur, tmdmeth, partner, pinch, pltvs, &
    radcoord, relaxtsp, ndeltarho, softxry, npa_diag, atten_npa, transp, &
    pltdrr, adimeth, efswtch, efswtchn, efiter, efflag, npa_process(npaproca)

  character(256) :: difus_io_file

  real(dp) :: difusr, f_bc_out, advectr, enmin, enmax, bootsign, fds, f3d_rho, rfacz, roveram, &
    relaxden, enmin_npa, enmax_npa, fds_npa, curr_edge, efrelax, efrelax1, &
    efrelax_exp, currerr
  integer :: mmsv, msxr, njene, nonboot, jhirsh, nrskip, nen, nv, nen_npa, &
    nv_npa, npaproc, nr_delta, nz_delta, nt_delta, nr_f4d, nz_f4d, nv_f4d, nt_f4d, &
    npol_f3d, nvpar_f3d, nmu_f3d, nonadi

  real(dp) :: difus_rshape(8), difus_vshape(4), difin(njenea), rd(nva), thetd(nva), &
    x_sxr(nva), z_sxr(nva), rd_npa(nva), thetd_npa(nva), x_npa(nva), z_npa(nva), &
    difus_io_drrscale(nbctimea,ngena), difus_io_drscale(nbctimea,ngena), &
    difus_io_t(nbctimea)
  real(dp) :: drr_scale  !YuP[2021-08] added

  !******************************************************************
  !     BEGIN arrays for EQUILIBRIUM MODEL (eq..) (NON-CIRCULAR CROSS
  !     SECTIONS).
  !******************************************************************

  character(8) :: nconteq

  integer :: nconteqn

  character(8) :: eqsym, eqdskalt, eqsource

  !     ONETWO uses character*60 for eqdskin.
  character(256) :: eqdskin

  real(dp) :: atol, ellptcty, eqpower, bsign, povdelp, rtol, rmag, rbox, rboxdst, &
    zbox, eq_miller_rmag, eq_miller_zmag, eq_miller_btor, eq_miller_radmin, &
    eq_miller_cursign, eq_miller_psimag, eq_miller_psilim, eq_miller_psi_n, &
    eq_miller_psi_m, eq_miller_deltaedge, eq_miller_kappa, eq_miller_drr0
  integer :: methflag

  !*********************************************************************
  !     BEGIN arrays for LOWER HYBRID FAST WAVE and ECH Module.
  !*********************************************************************

  integer :: nurftime

  character(8) :: urfdmp, iurfcoll(nmodsa), iurfl(nmodsa), &
    scaleurf, urfrstrt, urfwrray, rftype(nmodsa)

  integer :: nmods, nbssltbl, nondamp, nrfpwr, nrfitr1, nrfitr2, &
    nrfitr3, nrdc
  real(dp) :: urfncoef, urfmult

  real(dp) :: pwrscale(nmodsa), wdscale(nmodsa)
  integer :: nharms(nmodsa), nharm1(nmodsa), nrfspecies(nmodsa)

  real(dp) :: pwrscale1(nbctimea), urftime(nbctimea)

  real(dp) :: rdcscale(nrdca)
  integer :: nrdcspecies(nrdca)

  !-----------------------------------------------------------------------
  !     BEGIN variables for WP... modules for CQLP case
  !-----------------------------------------------------------------------

  character(8) :: cqlpmod, oldiag, sbdry, scheck, ampfmod, ampfadd, &
    updown

  !YuP[2019-12-26] Added ampfadd

  !      logical
  character(8) :: nlrestrt

  logical :: nlotp1(noutpta)

  real(dp) :: epsthet, elpar0
  integer :: lmidvel, laddbnd, nchgdy, ngauss, nlagran, nonavgf, nofavgf, &
    nontran, nofftran, nonelpr, noffelpr, nummods, numixts, nampfmax, nonampf

  !YuP[2019-12-26] Added ampfadd

  real(dp) :: denpar(ntotala,0:lsa+1), temppar(ntotala,0:lsa+1)
  integer :: nkconro(ntotala)

  !YuP[2021-02] Changed lza-->lsa for temppar and denpar
  !it is better for proper understanding/meaning
  !as grid size related to CQLP.
  ! (Compare to the arrays in cqlp_m)

  !---> For ADPAK data on impurity ionization states: YuP[2019-07-31]--[2019-09]
  integer :: imp_bounde_collscat, imp_bounde_collslow, imp_type
  character(8) :: adpak
  character(8) :: imp_depos_method, imp_ne_method  !YuP[2019-12-05]
  real(dp) :: tstart_imp  !YuP[2019-12-05]
  real(dp) :: dens_nd0_b, dens_nd0_l
  real(dp) :: adpak_tau_r  ! for gamafac.eq."hesslow"

  !---> For pellet propagation/ablation model: [2019-09]
  integer :: ipellet_method, ipellet_iter_max
  real(dp) :: pellet_rstart, pellet_v, pellet_m0, pellet_rp0, &
    pellet_rcloud1, pellet_rcloud2, pellet_pn, pellet_pt, pellet_pm, pellet_fract_rem, &
    pellet_iter_accur, pellet_cablation, gablation, pellet_rho, pellet_mrem

  !---> For new option iprote='prb-expt' :
  real(dp) :: temp_expt_tend, temp_expt_tau0, temp_expt_tau1, &
    temp_expt_tstart(1:lrza), temp_expt_t0(ntotala,1:lrza), &
    temp_expt_t1(ntotala,1:lrza)

  !---> For new option iprone='prb-expt' :  !YuP[2020-03-18] Not ready

  real(dp) :: dens0_imp(0:lrza)  !YuP[2019-12-05], for imp_depos_method="instant"

  ! Density of deposited impurity (before ionization).

  !YuP[2020-07-02] Added, for usage in ainalloc,tdchief,cfpcoefn
  character(8) :: cfp_integrals  ! "enabled" or "disabled"(by default)

  !-----------------------------------------------------------------------
  !     BH,YuP[2021-01-21] namelist variables to read data files.
  !     (Initial purpose - coupling with NIMROD.
  !      Can be extended to coupling with other codes.)
  character(8) :: read_data  ! 'disabled' or 'nimrod', for now.
  character(128) :: read_data_filenames(1000)  !list of files
  character(8) :: read_data_filenames_prefix, read_data_filenames_suffix  !YuP[2021-04-06]

  ! Max number of files is 1000, for now.
  ! For coupling with NIMROD, each file contains data at one time slice.
  ! Therefore, it is recommended to match the max number of files
  ! with value of nbctimea [set in param_m.f90]
  real(dp) :: temp_min_data  ![keV] Lower limit, to adjust Te and Ti data

  ! In NIMROD data, Te and Ti may go down to ~0.3eV; not physical.
  character(8) :: elecfld_data  ![2022-07] 'jspitzer' or 'readdata'  !YuP[2021-04-06]

  !-----------------------------------------------------------------------

  !.......................................................................
  !     Setup block for finite orbit width (FOW) calculations
  !.......................................................................
  integer :: ipxy, jpxy

  !..................................................................
  !     NAMELIST (SETUP0) DECLARATION FOR INPUT
  !..................................................................
  namelist/setup0/mnemonic,ioutput,noplots, &
    nmlstout,cqlpmod,lrz,lrzmax,lrindx, &
    ls,lsmax,lsindx,nlrestrt

  !..................................................................
  !     NAMELIST (SETUP) DECLARATION FOR INPUT
  !..................................................................
  namelist/setup/ &
    acoefne,acoefte, &
    ampfmod,ampfadd,nampfmax,nonampf,bctimescal,bctshift, &
    bnumb,btor,bth,bootst,bootcalc,bootupdt,bootsign,nonboot,jhirsh, &
    chang,colmodl, &
    deltabdb,denpar,dtr,dtr1, &
    eegy,eparc,eperc,simpbfac, &
    elecfld,elpar0,enorm,enorme,enormi,eleccomp, &
    elecin,elecin_t,elecscal,enein,enein_t,ennin_t, &
    enescal,enloss,epsthet, &
    enmin,enmax,ennb,ennin,ennl,ennscal,enmin_npa,enmax_npa, &
    xsink,esink,ephicc,eoved, &
    fds,fds_npa,fmass,f4d_out,f3d_out, &
    tavg,tavg1,tavg2, &
    gamaset,gamafac,gamegy, &
    iactst,ineg,idskf,idskrf,implct, &
    iprone,iprote,iproti,iprozeff,iprovphi,iproelec,ipronn,iprocur, &
    tmdmeth,isigmas,isigtst,isigsgv1,isigsgv2, &
    pltflux1, &
    irzplt,izeff, &
    iy, &
    jx, &
    kenorm,kfrsou,kpress,kfield,kspeci,fpld, &
    locquas,lbdry,lbdry0,lossfile,lossmode,lmidvel,laddbnd, &
    lz, &
    meshy,netcdfnm,netcdfshort, &
    netcdfvecal,netcdfvecc,netcdfvece,netcdfvecrf,netcdfvecs, &
    nnspec,mpwr,megy,mtorloss,mmsv,msxr,mx, &
    nchgdy,ngauss,nlagran, &
    nlotp1, &
    nmax,ngen,nkconro,nplt3d,nrskip,nen,nv,nen_npa,nv_npa, &
    npaproc,npa_process, &
    nr_delta,nz_delta,nt_delta, &
    nr_f4d,nz_f4d,nv_f4d,nt_f4d, &
    npol_f3d, nvpar_f3d, nmu_f3d, f3d_rho, &
    npwr,negy,ntorloss,njene, &
    nstop,nondtr1,nplot,nsave,ncoef,nchec,nrstrt,nstps,nfpld, &
    noncntrl,nonel,noffel,nonvphi,noffvphi,nonavgf,nofavgf, &
    nonloss,noffloss,nummods,numixts, &
    negyrg, &
    oldiag, &
    pltvs,partner,paregy,peregy,pegy, &
    zeffin,zeffin_t,zeffscal,zrelax,zrelax_exp, &
    vphiplin,vphiplin_t,vphiscal, &
    pltdn,pltvecal,pltvecc,pltvecrf,pltvece, &
    pltstrm,pltflux,pltlim,pltlimm, &
    plturfb,pltra,pltfvs,pltd,pltprpp,pltfofv,pltlos, &
    profpsi, &
    psimodel,pltinput, &
    qsineut,trapmod,trapredc,scatfrac, &
    ryain,radmaj,radmin,relativ, &
    reden,regy,rfacz,rd,roveram, &
    rovera,rya,radcoord, &
    sbdry,scheck,ndeltarho,softxry,npa_diag,symtrap,syncrad, &
    bremsrad,brfac,brfac1,brfacgm3,sigmamod,sigvcx,sigvi, &
    lu_method,gmres_tol, &
    soln_method,tauegy,taunew,tein,tein_t,tescal,tiin,tiin_t,tiscal, &
    tauloss,temp,temppar, &
    tfac,tfacz,tbnd,tandem, &
    thetd,torloss,thet1,thet2,x_sxr,z_sxr, &
    rd_npa,thetd_npa,x_npa,z_npa,thet1_npa,thet2_npa,atten_npa, &
    updown, &
    vnorm, &
    xfac,xpctlwr,xpctmdl,xlwr,xmdl,xsinkm, &
    ipxy,jpxy, &
    mpwrzeff,npwrzeff,mpwrvphi,npwrvphi,mpwrxj,npwrxj, &
    mpwrelec,npwrelec, &
    redenc,redenb,temp_den,tempc,tempb,zeffc,zeffb,elecc,elecb, &
    vphic,vphib,xjc,xjb,xjin_t,totcrt,efswtch,efswtchn, &
    efiter,efflag,curr_edge,efrelax,efrelax1,efrelax_exp,currerr, &
    bctime,nbctime, &
    read_data, read_data_filenames, & !BH,YuP[2021-01-21] namelist variables to read data files
    read_data_filenames_prefix, read_data_filenames_suffix, & !YuP[2021-04-06]
    temp_min_data, & ![keV] Lower limit, to adjust Te and Ti data
    elecfld_data, & ![2022-07] 'jspitzer' or 'readdata'
    adpak, &
    imp_type, & ! for gamafac.eq."hesslow" !YuP[2019-07-31]--[2019-09]
    imp_depos_method, imp_ne_method, tstart_imp, dens0_imp, & !YuP[2019-12-05]
    imp_bounde_collscat, imp_bounde_collslow, &
    dens_nD0_b, dens_nD0_l, adpak_tau_r, &
    pellet_Rstart, pellet_V, pellet_M0, &
    pellet_rp0, pellet_rcloud1, pellet_rcloud2, &
    pellet_pn, pellet_pt, pellet_pm, &
    ipellet_method, pellet_fract_rem, &
    ipellet_iter_max, pellet_iter_accur, pellet_Cablation, &
    temp_expt_Tend, temp_expt_tau0, temp_expt_tau1, &
    temp_expt_tstart, &

    cfp_integrals

  ! Not ready yet:
  !     & ,dens_expt_Tend, dens_expt_tau0, dens_expt_tau1,
  !     & dens_expt_tstart
  !..................................................................
  !     Namelist (trsetup) for "tr" transport routines
  !..................................................................
  namelist/trsetup/ &
    advectr, &
    difus_type,difusr,difus_rshape,difus_vshape,difin, &
    difus_io,difus_io_file, &
    difus_io_drrscale,difus_io_drscale,difus_io_t, &
    drr_scale, & !YuP[2021-08]
    f_bc_out, & !SF[2026-12-28]
    pinch, &
    relaxden,relaxtsp, &
    transp,pltdrr,adimeth,nonadi, &
    nontran,nofftran,nonelpr,noffelpr,ndifus_io_t

  !..................................................................
  !     Namelist (sousetup) for "sou" simple source routines.
  !..................................................................
  namelist/sousetup/ &
    asorz,flemodel, &
    nonso,noffso,nso,nsou, &
    pltso,mpwrsou,npwrsou, &
    scm2z,szm1z,sellm1z,sellm2z,seppm1z,sem1z,sem2z,sthm1z, &
    seppm2z,soucoord,knockon,nonko,noffko,soffvte, &
    soffpr,isoucof,faccof,jfl,xlfac,xlpctlwr,xlpctmdl,xllwr,xlmdl, &
    szm2z

  !..................................................................
  !     Namelist (eqsetup) for "eq"(equilibrium geometry) routines.
  !..................................................................
  namelist/eqsetup/ &
    atol, &
    ellptcty,eqpower,eqsource,eqdskin,bsign,eqmod, &
    eqsym,eqdskalt, &
    lfield, &
    methflag, &
    nconteq,nconteqn, &
    povdelp, &
    rtol,rmag,rbox,rboxdst, &
    zbox, &
    eq_miller_rmag, &
    eq_miller_zmag, &
    eq_miller_btor, &
    eq_miller_radmin, &
    eq_miller_cursign, &
    eq_miller_psimag,eq_miller_psilim, &
    eq_miller_psi_n,eq_miller_psi_m, &
    eq_miller_deltaedge, &
    eq_miller_kappa, &
    eq_miller_drr0

  !..................................................................
  !      Namelist (rfsetup) for "urf", "vlh", "vlf", rdcmod  modules.
  !..................................................................
  namelist/rfsetup/ &
    urfncoef, &
    dlndau, &
    rftype, &
    rffile,rdcfile,rfread, &
    nharms,nharm1,nrfspecies,iurfcoll,iurfl, &
    nbssltbl,nondamp, &
    nrfpwr,nrfitr1,nrfitr2,nrfitr3, &
    nonrf,noffrf,nrf, &
    scaleurf,pwrscale,wdscale,urfrstrt,urfwrray, &
    nurftime,urftime,pwrscale1, &
    urfdmp,urfmult,urfmod, &
    vlhmod,vlhmodes,vparmin,vparmax,vprprop,vdalp,vlh_karney, &
    vlhprprp,vlhplse,vlhpon,vlhpoff,vprpmin,vprpmax,vlhpolmn, &
    vlhpolmx,vlfmod,vlfmodes,vlffreq,vlfnp,vlfdnp,vlfddnp, &
    vlfeplus,vlfemin,vlfpol,vlfdpol,vlfddpol,vlfnpvar, &
    vlfharms,vlfharm1,vlfnperp,vlfdnorm, &
    vlfparmn,vlfparmx,vlfprpmn,vlfprpmx,rdc_upar_sign,nrdc, &
    rdcmod,rdc_clipping,nrdcspecies,rdcscale,rdc_netcdf
end module input_m
