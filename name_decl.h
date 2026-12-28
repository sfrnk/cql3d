!     name_decl.h
!
!.......................................................................
!     This file will hold all declarations of the namelist variables
!     (given in name.h), type and dimensions.
!.......................................................................



!.......................................................................
!     nml variables that take on the values assigned to parameters.
!.......................................................................
common /params/ &
  iy,jx, &
  lfield,lz,lrz, &
  lrzmax,ls,lsmax, &
  mx, &
  nbctime,negyrg,ngen,nmax

!.......................................................................
!     SCALAR INPUT FOR NAMELIST SETUP...
!.......................................................................

character*8 &
  chang, &
  eqmod,eleccomp,f4d_out,f3d_out,f3d_format,tavg, &
  iactst,ineg,idrop,idskf,idskrf,ichkpnt,implct, &
  lbdry0,locquas,lrzdiff,lsdiff,taunew, &
  machine,meshy,manymat, &
  netcdfvecal,netcdfvecc,netcdfvece,netcdfvecrf,netcdfvecs, &
  noplots, &
  psimodel,pltpowe,pltend,pltinput,pltlim,pltrdc, &
  pltrst,plturfb,pltvflu,pltra,pltfvs,pltd,pltprpp,pltfofv,pltlos, &
  pltdn,pltvecal,pltvecc,pltvecrf,pltvece,pltstrm,pltflux, &
  pltsig, &
  profpsi, &
  qsineut,trapmod,scatmod, &
  relativ,sigmamod,soln_method,lu_method,precond, &
  symtrap,syncrad,bremsrad, &
  tandem,gamafac, &
  yreset, &
  nmlstout

character*256 netcdfnm
character*256 mnemonic
character*8 iuser,izeff,netcdfshort

integer colmodl


common /readscal/ &
  btor,bth, &
  contrmin,constr,chang,colmodl, &
  deltabdb,droptol,dtr,dtr0,xsink, &
  esink,ephicc,esfac,eoved,enorm,enorme,enormi,eleccomp, &
  eqmod, f4d_out,f3d_out,f3d_format,tavg, &
  gsla,gslb,gamaset,gamafac, &
  iactst,ineg,idrop,idskf,idskrf,ichkpnt,implct, &
  isigtst,isigsgv1,isigsgv2, &
  iuser,izeff, &
  kenorm,lfil, &
  lbdry0,locquas,lrzdiff,lsdiff,taunew, &
  nnspec

complex*16 vlfemin,vlfeplus

common /readscal/ &
  machine,mnemonic,meshy,manymat,netcdfnm,netcdfshort, &
  netcdfvecal,netcdfvecc,netcdfvece,netcdfvecrf,netcdfvecs, &
  nstop,ncoef,nchec,ncont,nrstrt,nstps,nfpld, &
  noncntrl,nonel,noffel,nonvphi,noffvphi,nonloss,noffloss, &
  numby,lnwidth,noplots,nmlstout, &
  psimodel,pltpowe,pltend,pltinput,pltlim,pltlimm,pltrdc, &
  pltrst,plturfb,pltvflu,pltra,pltfvs,pltd,pltprpp,pltfofv,pltlos, &
  pltdn,pltvecal,pltvecc,pltvecrf,pltvece, &
  pltstrm,pltflux,pltmag,pltsig,profpsi, &
  xprpmax, &
  qsineut,trapmod,trapredc,scatmod,scatfrac, &
  radmaj,radmin,rmirror,relativ, &
  sigvi,sigmamod,sigvcx,soln_method,lu_method,precond,gmres_tol, &
  symtrap,syncrad,bremsrad,brfac,brfac1,brfacgm3, &
  tfac,tfacz,tandem,temp_den, &
  veclnth, &
  vnorm

real*8 mpwr,npwr,megy,negy,mtorloss,ntorloss, &
  mpwrzeff,npwrzeff,mpwrvphi,npwrvphi, &
  mpwrelec,npwrelec,mpwrxj,npwrxj

real*8 zrelax,zrelax_exp

common /readscal/ &
  xfac,xpctlwr,xpctmdl,xlwr,xmdl,xsinkm, &
  yreset,ylower,yupper, &
  mpwrzeff,npwrzeff,mpwrvphi,npwrvphi,mpwrxj,npwrxj, &
  mpwrelec,npwrelec, &
  elecscal,enescal,zeffscal,zrelax,zrelax_exp, &
  vphiscal,tescal,tiscal, &
  bctimescal,bctshift
!..................................................................
!     VECTOR DIMENSIONED NAMELIST SETUP COMMON BLOCK.....
!..................................................................

character*8 &
  ibox, &
  kpress,kfield, &
  lbdry,lossmode, &
  regy, &
  torloss, &
  difus_type,difus_io

character*256  lossfile

common /readvec/ &
  bnumb(ntotala), &
  fmass(ntotala), &
  ibox(3),ioutput(2),isigmas(6),pltflux1(7), &
  kpress(ntotala),kfield(ntotala), &
  mpwr(0:ntotala),megy(ngena),mtorloss(ngena), &
  npwr(0:ntotala),negy(ngena),ntorloss(ngena), &
  lbdry(ngena), &
  enloss(ngena),lossfile(ngena), &
  lossmode(ngena),regy(ngena),gamegy(ngena), &
  torloss(ngena),paregy(ngena),peregy(ngena),pegy(ngena), &
  zeffin(0:njenea),vphiplin(0:njenea), &
  ennl(npaproca),ennb(npaproca),ennscal(npaproca), &
  bctime(nbctimea),dtr1(ndtr1a),nondtr1(ndtr1a), &
  zeffc(nbctimea),zeffb(nbctimea), &
  elecc(nbctimea),elecb(nbctimea), &
  vphic(nbctimea),vphib(nbctimea), &
  xjc(nbctimea),xjb(nbctimea), &
  totcrt(nbctimea), &
  nplot(nplota),nsave(nsavea), &
  difus_type(ngena),difus_io(ngena), &
  tavg1(ntavga),tavg2(ntavga),kfrsou(kb)

!..................................................................
!     TWO DIMENSIONAL NAMELIST SETUP COMMON BLOCK.....
!..................................................................

character*8 &
  kspeci

common /readarr/ &
  tauloss(3,ngena), &
  kspeci(2,ntotala), &
  fpld(10,ngena), &
  redenc(nbctimea,ntotala),redenb(nbctimea,ntotala), &
  tempc(nbctimea,ntotala),tempb(nbctimea,ntotala)



!**********************************************************************
!     Variables in common block diskx have as their last dimension lrza.
!     Thus they are dimensioned with respect to the radial coordinate.
!     If lrza=1  ==> single flux surface CQL run.
!     Note that input variable lrz can be less than lrza. For some of
!     the larger arrays we allocate space using lrz rather than
!     dimensioning with lrza to save some space.
!
!     VECTORS
!
!**********************************************************************
!
common /diskx/ &
  elecfld(0:lrza), &
  tbnd(lrorsa), &
  rovera(lrza), &
  zmax(0:lrza), &
  lrindx(0:lrorsa),lsindx(0:lrorsa)

!..................................................................
!     2-D ARRAYS
!..................................................................

common /diskx/ &
  reden(ntotala,0:lrza), &
  temp(ntotala,0:lrza)

common /diskx/ &
  tauegy(ngena,0:lrza),eparc(ngena,0:lrza), &
  eperc(ngena,0:lrza),simpbfac, &
  isoucof,faccof

!..................................................................
!     3-D ARRAYS
!..................................................................

!..................................................................
!     4-D ARRAYS
!..................................................................

common /diskx/ &
  eegy(negyrga,2,ngena,lrza), &
  jegy(negyrga,2,ngena,lrza)

!*****************************************************************
!     BEGIN arrays for analytic ion source (sou..) routines
!*****************************************************************

real*8 mpwrsou,npwrsou

common /diskx/ &
  mpwrsou(0:ngena),npwrsou(0:ngena)

common /diskx/ &
  asor(ngena,nsoa,lrza)

common /params/ &
  nso

character*8 &
  pltso, &
  soucoord, &
  knockon,komodel, &
  flemodel

common /readscal/ &
  nsou, &
  pltso, &
  soucoord, &
  knockon,komodel,nkorfn,nonko,noffko,soffvte,soffpr, &
  flemodel,jfl,xlfac,xlpctlwr,xlpctmdl,xllwr,xlmdl

common /readarr/ &
  nonso(ngena,nsoa),noffso(ngena,nsoa), &
  sellm1(ngena,nsoa),sellm2(ngena,nsoa),seppm1(ngena,nsoa), &
  seppm2(ngena,nsoa),sem1(ngena,nsoa),sem2(ngena,nsoa), &
  sthm1(ngena,nsoa),scm2(ngena,nsoa),szm1(ngena,nsoa), &
  szm2(ngena,nsoa)


!*****************************************************************
!     BEGIN arrays for rf package..(rf...,vlh[B,...,vlf...) routines
!*****************************************************************
character*8 &
  urfmod, &
  vlfmod,vlfbes,vlfnpvar,vlhmod,vprprop,vlhplse,vlhprprp, &
  rfread,rdcmod,rdc_clipping,rdc_netcdf
character*256 rffile
character*256 rdcfile

common /params/ &
  nrf
common/readscal/ urfmod, &
  vlhmod,vlhmodes,vprprop,vdalp,vlh_karney, &
  vlhplse,vlhpon,vlhpoff, &
  vlfmod,vlfmodes, &
  vlfbes,vlfnpvar,rdc_upar_sign, &
  rfread,rdcmod,rdc_clipping,rdc_netcdf

common /readvec/ &
  nonrf(ngena),noffrf(ngena), &
  dlndau(nmodsa),vparmin(nmodsa),vparmax(nmodsa), &
  vlhprprp(nmodsa),vprpmin(nmodsa),vprpmax(nmodsa), &
  vlhpolmn(nmodsa),vlhpolmx(nmodsa), &
  vlffreq(nmodsa),vlfharms(nmodsa),vlfharm1(nmodsa), &
  vlfnp(nmodsa),vlfdnp(nmodsa),vlfddnp(nmodsa), &
  vlfeplus(nmodsa),vlfemin(nmodsa), &
  vlfpol(nmodsa),vlfdpol(nmodsa),vlfddpol(nmodsa), &
  vlfnperp(nmodsa),vlfdnorm(nmodsa), &
  vlfparmn(nmodsa),vlfparmx(nmodsa), &
  vlfprpmn(nmodsa),vlfprpmx(nmodsa), &
  rffile(nmodsa), &
  rdcfile(nrdca)



!..................................................................
!     arrays in input
!..................................................................

common/arr3d/ &
  acoefne(4),acoefte(4),ryain(njenea),elecin(njenea), &
  enein(njenea,ntotala),tein(njenea),tiin(njenea), &
  ennin(njenea,npaproca),irzplt(lrorsa), &
  rya(0:lrza+1), &
  thet1(nva),thet2(nva),thet1_npa(nva),thet2_npa(nva), &
  nplt3d(nplota)

common/arr3d/ &
  enein_t(njenea,ntotala,nbctimea),tein_t(njenea,nbctimea), &
  tiin_t(njenea,nbctimea),zeffin_t(njenea,nbctimea), &
  elecin_t(njenea,nbctimea),xjin_t(njenea,nbctimea), &
  vphiplin_t(njenea,nbctimea), &
  ennin_t(njenea,nbctimea,npaproca) !neutrals,impurities,etc.

common/arr3d/ &
  sellm1z(ngena,nsoa,0:lrza),sellm2z(ngena,nsoa,0:lrza), &
  seppm1z(ngena,nsoa,0:lrza),sem1z(ngena,nsoa,0:lrza), &
  sem2z(ngena,nsoa,0:lrza),sthm1z(ngena,nsoa,0:lrza), &
  scm2z(ngena,nsoa,0:lrza),szm1z(ngena,nsoa,0:lrza), &
  seppm2z(ngena,nsoa,0:lrza), &
  szm2z(ngena,nsoa,0:lrza),asorz(ngena,nsoa,0:lrza)


!****************************************************************
!     BEGIN arrays for 3-d (td..) driver.
!****************************************************************

common/params/ ndifus_io_t  !Max to be nbctimea

!..................................................................
!     scalars in input
!..................................................................

character*8 &
  bootst,bootcalc,bootupdt, &
  iprone,iprote,iproti,iprozeff,iprovphi,iproelec,ipronn,iprocur, &
  tmdmeth,partner,pinch,plt3d,pltvs,radcoord, &
  relaxtsp,rzset, &
  ndeltarho,softxry,npa_diag,atten_npa, &
  transp,pltdrr,adimeth, &
  efswtch,efswtchn,efiter,efflag,npa_process

character*256 difus_io_file

common /s3d/ &
  difusr,advectr,difus_io_file, &
  enmin,enmax,bootst,bootcalc,bootupdt,bootsign,pinch, &
  fds, &
  iprone,iprote,iproti,iprozeff,iprovphi,iproelec,ipronn,iprocur, &
  tmdmeth, &
  mmsv,msxr,njene,njte,njti,nonboot,jhirsh, &
  nrskip,nen,nv,nen_npa,nv_npa,npaproc, &
  nr_delta,nz_delta,nt_delta, &
  nr_f4d,nz_f4d,nv_f4d,nt_f4d, &
  npol_f3d, nvpar_f3d, nmu_f3d, f3d_rho, &
  plt3d,pltvs,partner,radcoord, &
  rfacz,rzset,roveram,relaxden,relaxtsp, &
  ndeltarho,softxry,npa_diag, &
  transp,pltdrr, &
  enmin_npa,enmax_npa,fds_npa, &
  atten_npa,adimeth,nonadi, &
  efswtch,efswtchn,efiter,efflag, &
  curr_edge,efrelax,efrelax1,efrelax_exp,currerr

common/ar3d/ &
  difus_rshape(8),difus_vshape(4),difin(njenea), &
  rd(nva),thetd(nva),x_sxr(nva),z_sxr(nva), &
  rd_npa(nva),thetd_npa(nva),x_npa(nva),z_npa(nva), &
  npa_process(npaproca), &
  difus_io_drrscale(nbctimea,ngena), &
  difus_io_drscale(nbctimea,ngena), &
  difus_io_t(nbctimea), &
  drr_scale !YuP[2021-08] added

!******************************************************************
!     BEGIN arrays for EQUILIBRIUM MODEL (eq..) (NON-CIRCULAR CROSS
!     SECTIONS).
!******************************************************************

character*8 nconteq

common/params/ nconteq,nconteqn

character*8 &
  eqsym,eqdskalt,eqsource,eqmodel, &
  fpsimodl

!     ONETWO uses character*60 for eqdskin.
character*256 eqdskin

common/readscal/ &
  atol, &
  ellptcty,eqmodel,eqpower,eqsource,eqdskin,bsign, &
  eqsym,eqdskalt, &
  fpsimodl, &
  methflag, &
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


!*********************************************************************
!     BEGIN arrays for LOWER HYBRID FAST WAVE and ECH Module.
!*********************************************************************


common/params/ &
  nurftime

character*8 &
  urfdmp,iurfcoll,iurfl, &
  call_lh, &
  call_ech, &
  call_fw, &
  ech,fw,lh, &
  scaleurf,urfrstrt,urfwrray, &
  rftype

common/readscal/ &
  call_lh,call_ech,call_fw,ieqbrurf,urfncoef, &
  ech, &
  fw, &
  lh, &
  nmods, &
  nbssltbl,nondamp,nrfstep2, &
  nrfpwr,nrfitr1,nrfitr2,nrfitr3, &
  scaleurf,urfrstrt,urfwrray, &
  urfdmp,urfmult, &
  nrdc

common/readvec/ &
  pwrscale(nmodsa),wdscale(nmodsa),nrfstep1(nmodsa), &
  nharms(nmodsa),nharm1(nmodsa),nrfspecies(nmodsa), &
  iurfcoll(nmodsa),iurfl(nmodsa),rftype(nmodsa)

common/readvec/ &
  pwrscale1(nbctimea),urftime(nbctimea)

common/readvec/ &
  rdcscale(nrdca),nrdcspecies(nrdca)


!-----------------------------------------------------------------------
!     BEGIN variables for WP... modules for CQLP case
!-----------------------------------------------------------------------

character*8 &
  special_calls,cqlpmod, &
  oldiag, &
  sbdry,scheck,ampfmod,ampfadd,eseswtch, &
  updown
!YuP[2019-12-26] Added ampfadd

!      logical
character*8 &
  nlrestrt,nlwritf

logical &
  nlotp1,nlotp2,nlotp3,nlotp4

common /readscal/ &
  special_calls,cqlpmod, &
  epsthet, &
  elpar0, &
  lmidpln,lmidvel,laddbnd, &
  nchgdy,ngauss,nlagran, &
  nonavgf,nofavgf, &
  nontran, nofftran, nonelpr, noffelpr, &
  nlrestrt,nlwritf,nummods,numixts, &
  oldiag, &
  sbdry,scheck,ampfmod,ampfadd,eseswtch, &
  updown,ampferr,nampfmax,nonampf
!YuP[2019-12-26] Added ampfadd

common /readvec/ &
  denpar(ntotala,0:lsa+1), &
  temppar(ntotala,0:lsa+1), &
  nkconro(ntotala),nlotp1(noutpta),nlotp2(noutpta), &
  nlotp3(noutpta),nlotp4(noutpta)
 !YuP[2021-02] Changed lza-->lsa for temppar and denpar
 !it is better for proper understanding/meaning
 !as grid size related to CQLP.
 ! (Compare to arrays in common /wpvec/ )

!---> For ADPAK data on impurity ionization states: YuP[2019-07-31]--[2019-09]
integer imp_bounde_collscat, imp_bounde_collslow
common /readscal/ imp_bounde_collscat, imp_bounde_collslow
character*8 adpak
integer imp_type, model_dens_nD0
character*8 imp_depos_method, imp_ne_method  !YuP[2019-12-05]
real*8 tstart_imp   !YuP[2019-12-05]
real*8 dens_nD0_b, dens_nD0_l
real*8 adpak_tau_r
common /readscal/ &
  adpak, imp_depos_method, imp_ne_method, imp_type, & ! for gamafac.eq."hesslow"
  model_dens_nD0, dens_nD0_b, dens_nD0_l, adpak_tau_r

!---> For pellet propagation/ablation model: [2019-09]
character*8 pellet
integer ipellet_method, ipellet_iter_max
real*8 &
  pellet_Rstart, pellet_tstart, pellet_V, pellet_M0, &
  pellet_rp0, pellet_rcloud1, pellet_rcloud2, &
  pellet_pn, pellet_pt, pellet_pm, &
  pellet_fract_rem, &
  pellet_iter_accur, pellet_Cablation,Gablation, &
  pellet_rho, pellet_Mrem
common /readscal/ &
  pellet, pellet_Rstart, pellet_tstart, pellet_V, pellet_M0, &
  pellet_rp0, pellet_rcloud1, pellet_rcloud2, &
  pellet_pn, pellet_pt, pellet_pm, &
  ipellet_method, pellet_fract_rem, &
  ipellet_iter_max, pellet_iter_accur, pellet_Cablation,Gablation, &
  pellet_rho, pellet_Mrem

!---> For new option iprote='prb-expt' :
real*8 &
  temp_expt_Tend, temp_expt_tau0, temp_expt_tau1, &
  temp_expt_tstart(1:lrza), &
  temp_expt_T0(ntotala,1:lrza),temp_expt_T1(ntotala,1:lrza)
common /readscal/ &
  temp_expt_Tend, temp_expt_tau0, temp_expt_tau1, &
  temp_expt_tstart, &
  temp_expt_T0,temp_expt_T1

!---> For new option iprone='prb-expt' :  !YuP[2020-03-18] Not ready

real*8 dens0_imp(0:lrza)  !YuP[2019-12-05], for imp_depos_method="instant"
! Density of deposited impurity (before ionization).
common /readscal/ tstart_imp, dens0_imp

!YuP[2020-07-02] Added, for usage in ainalloc,tdchief,cfpcoefn
character*8 cfp_integrals ! "enabled" or "disabled"(by default)
common /cfp_/ cfp_integrals

!-----------------------------------------------------------------------
!     BH,YuP[2021-01-21] namelist variables to read data files.
!     (Initial purpose - coupling with NIMROD.
!      Can be extended to coupling with other codes.)
character*8 read_data ! 'disabled' or 'nimrod', for now.
character*128, dimension(1000) :: read_data_filenames !list of files
character*8 read_data_filenames_prefix,read_data_filenames_suffix !YuP[2021-04-06]
! Max number of files is 1000, for now.
! For coupling with NIMROD, each file contains data at one time slice.
! Therefore, it is recommended to match the max number of files
! with value of nbctimea [set in param.h]
real*8 temp_min_data ![keV] Lower limit, to adjust Te and Ti data
! In NIMROD data, Te and Ti may go down to ~0.3eV; not physical.
character*8 elecfld_data ![2022-07] 'jspitzer' or 'readdata'
common /read_data_comm/ read_data, read_data_filenames, &
  read_data_filenames_prefix, read_data_filenames_suffix, & !YuP[2021-04-06]
  elecfld_data, &
  temp_min_data
!-----------------------------------------------------------------------


!.......................................................................
!     Setup block for finite orbit width (FOW) calculations
!.......................................................................
character*8  fow
character*16 outorb
common/fow_control/fow,outorb,nmu,npfi, &
                  nsteps_orb,nptsorb,i_orb_width
! fow= 'enabled' or 'disabled'
! outorb  ! 'detailed' or 'Not-detailed'
          ! (saving/not-saving data to a file for plotting)
! nmu     ! grid sizes for ad.ivariant mu
! npfi    ! and canonical momentum Pfi;
          ! to setup COM->R lookup table.
! nsteps_orb ! Max.number of time steps for orbit integration.
          ! Also used to trace Pfi=const levels for COM->R table
          ! in order to find intersections with mu=const levels.
! nptsorb ! Number of points on a complete orbit
          ! (ityp=0 "main" orbit)
          ! from which ityp=1 "secondary" orbits are launched.
          ! ityp=1 orbit is stopped when it reaches the midplane.
          ! (Note: secondary orbits are not traced usually,
          ! see below, iorb2=0)
! i_orb_width ! 1 -> Normal finite-orbit-width calculations.
              ! 0 -> V_drift_perp is set to 0 (ZOW approximation)
