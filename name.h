!     name.h

!..................................................................
!     NAMELIST (SETUP0) DECLARATION FOR INPUT
!..................................................................

namelist/setup0/mnemonic,ioutput,iuser,ibox,noplots,lnwidth, &
  nmlstout,special_calls,cqlpmod,lrz,lrzdiff,lrzmax,lrindx, &
  ls,lsmax,lsdiff,lsindx,nlrestrt,nlwritf

!..................................................................
!     NAMELIST (SETUP) DECLARATION FOR INPUT
!..................................................................

namelist/setup/ &
  acoefne,acoefte, &
  ampfmod,ampfadd,nampfmax,nonampf,ampferr,bctimescal,bctshift, &
  bnumb,btor,bth,bootst,bootcalc,bootupdt,bootsign,nonboot,jhirsh, &
  contrmin,constr,chang,colmodl, &
  deltabdb,denpar,droptol,dtr,dtr1, &
  eegy,eparc,eperc,simpbfac,epar,eper, &
  elecfld,elpar0,enorm,enorme,enormi,eleccomp, &
  elecin,elecin_t,elecscal,enein,enein_t,ennin_t, &
  enescal,enloss,epsthet, &
  enmin,enmax,ennb,ennin,ennl,ennscal,enmin_npa,enmax_npa, &
  eseswtch,xsink,esink,ephicc,esfac,eoved, &
  fds,fds_npa,fmass,f4d_out,f3d_out,f3d_format, &
  tavg,tavg1,tavg2, &
  gsla,gslb,gamaset,gamafac,gamegy, &
  iactst,ineg,idskf,idskrf,ichkpnt,implct, &
  iprone,iprote,iproti,iprozeff,iprovphi,iproelec,ipronn,iprocur, &
  tmdmeth,isigmas,isigtst,isigsgv1,isigsgv2, &
  pltflux1, &
  irzplt,izeff,ioutime, &
  iy, &
  jx, &
  kenorm,lfil,kfrsou,kpress,kfield,kspeci,fpld, &
  lmidpln,locquas,lbdry,lbdry0,lossfile,lossmode,lmidvel,laddbnd, &
  lz, &
  machine,meshy,manymat,netcdfnm,netcdfshort, &
  netcdfvecal,netcdfvecc,netcdfvece,netcdfvecrf,netcdfvecs, &
  nnspec,mpwr,megy,mtorloss,mmsv,msxr,mx, &
  nchgdy,ngauss,nlagran, &
  nlotp1,nlotp2,nlotp3,nlotp4, &
  nmax,ngen,nkconro,nplt3d,nrskip,nen,nv,nen_npa,nv_npa, &
  npaproc,npa_process, &
  nr_delta,nz_delta,nt_delta, &
  nr_f4d,nz_f4d,nv_f4d,nt_f4d, &
  npol_f3d, nvpar_f3d, nmu_f3d, f3d_rho, &
  npwr,negy,ntorloss,njene,njte,njti, &
  nstop,nondtr1,nplot,nsave,ncoef,nchec,ncont,nrstrt,nstps,nfpld, &
  noncntrl,nonel,noffel,nonvphi,noffvphi,nonavgf,nofavgf, &
  nonloss,noffloss,nummods,numixts, &
  numby,negyrg, &
  oldiag, &
  plt3d,pltvs,partner,paregy,peregy,pegy, &
  zeffin,zeffin_t,zeffscal,zrelax,zrelax_exp, &
  vphiplin,vphiplin_t,vphiscal, &
  pltdn,pltvecal,pltvecc,pltvecrf,pltvece, &
  pltstrm,pltflux,pltmag,pltsig,pltlim,pltlimm, &
  pltrst,plturfb,pltvflu,pltra,pltfvs,pltd,pltprpp,pltfofv,pltlos, &
  pltrdc,profpsi, &
  psimodel,pltpowe,pltend,pltinput,pltview, &
  qsineut,trapmod,trapredc,scatmod,scatfrac, &
  ryain,radmaj,radmin,rmirror,relativ, &
  reden,regy,rfacz,rzset,rd,roveram, &
  rovera,rya,radcoord, &
  sbdry,scheck,ndeltarho,softxry,npa_diag,symtrap,syncrad, &
  bremsrad,brfac,brfac1,brfacgm3,sigmamod,sigvcx,sigvi, &
  lu_method,precond,gmres_tol, &
  soln_method,tauegy,taunew,tein,tein_t,tescal,tiin,tiin_t,tiscal, &
  tauloss,temp,temppar, &
  tfac,tfacz,tbnd,tandem, &
  thetd,torloss,thet1,thet2,x_sxr,z_sxr, &
  rd_npa,thetd_npa,x_npa,z_npa,thet1_npa,thet2_npa,atten_npa, &
  updown, &
  veclnth,vnorm, &
  xfac,xpctlwr,xpctmdl,xlwr,xmdl,xsinkm, &
  xprpmax,ipxy,jpxy, &
  yreset,ylower,yupper, &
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
  zmax, &
  fow,outorb,nmu,npfi,nsteps_orb,nptsorb,i_orb_width, &

  adpak, &
  imp_type, & ! for gamafac.eq."hesslow" !YuP[2019-07-31]--[2019-09]
  imp_depos_method, imp_ne_method, tstart_imp, dens0_imp, &  !YuP[2019-12-05]
  imp_bounde_collscat, imp_bounde_collslow, &
  model_dens_nD0, dens_nD0_b, dens_nD0_l, adpak_tau_r, &
  pellet, pellet_Rstart, pellet_tstart, pellet_V, pellet_M0, &
  pellet_rp0, pellet_rcloud1, pellet_rcloud2, &
  pellet_pn, pellet_pt, pellet_pm, &
  ipellet_method, pellet_fract_rem, &
  ipellet_iter_max, pellet_iter_accur, pellet_Cablation, &
  temp_expt_Tend, temp_expt_tau0, temp_expt_tau1, &
  temp_expt_tstart, &

  cfp_integrals
 !YuP[2020-07-02] Added, for usage in ainalloc,tdchief,cfpcoefn
 !character*8 cfp_integrals ! "enabled" or "disabled"(by default)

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
  pinch, &
  relaxden,relaxtsp, &
  transp,pltdrr,adimeth,nonadi, &
!!!already in /setup/     1  nonavgf,nofavgf, !YuP[2021-03] added this to /trsetup/
  nontran,nofftran,nonelpr,noffelpr,ndifus_io_t


!..................................................................
!     Namelist (sousetup) for "sou" simple source routines.
!..................................................................

namelist/sousetup/ &
  asorz,asor,flemodel, &
  nonso,noffso,nso,nsou, &
  pltso,mpwrsou,npwrsou, &
  scm2z,szm1z,scm2,sellm1,sellm2,seppm1, &
  sellm1z,sellm2z,seppm2,sem1,sem2, &
  seppm1z,sem1z,sem2z,sthm1z, &
  seppm2z,soucoord,knockon,komodel,nkorfn,nonko,noffko,soffvte, &
  soffpr,isoucof,faccof,jfl,xlfac,xlpctlwr,xlpctmdl,xllwr,xlmdl, &
  szm2z,sthm1,szm1,szm2

!..................................................................
!     Namelist (eqsetup) for "eq"(equilibrium geometry) routines.
!..................................................................

namelist/eqsetup/ &
  atol, &
  ellptcty,eqmodel,eqpower,eqsource,eqdskin,bsign,eqmod, &
  eqsym,eqdskalt, &
  fpsimodl, &
  lfield, &
  methflag, &
  nconteq,nconteqn, &
  povdelp, &
  rtol,rmag,rbox,rboxdst, &
  zbox,  b00_mirror, &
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
  call_lh,call_ech,call_fw,ieqbrurf,urfncoef, &
  dlndau, &
  lh, &
  ech, &
  fw, &
  rftype, &
  rffile,rdcfile,rfread, &
  nharms,nharm1,nrfspecies,iurfcoll,iurfl, &
  nbssltbl,nondamp,nrfstep1,nrfstep2, &
  nrfpwr,nrfitr1,nrfitr2,nrfitr3, &
  nonrf,noffrf,nrf, &
  scaleurf,pwrscale,wdscale,urfrstrt,urfwrray, &
  nurftime,urftime,pwrscale1, &
  urfdmp,urfmult,urfmod, &
  vlhmod,vlhmodes,vparmin,vparmax,vprprop,vdalp,vlh_karney, &
  vlhprprp,vlhplse,vlhpon,vlhpoff,vprpmin,vprpmax,vlhpolmn, &
  vlhpolmx,vlfmod,vlfmodes,vlffreq,vlfnp,vlfdnp,vlfddnp, &
  vlfeplus,vlfemin,vlfpol,vlfdpol,vlfddpol,vlfbes,vlfnpvar, &
  vlfharms,vlfharm1,vlfnperp,vlfdnorm, &
  vlfparmn,vlfparmx,vlfprpmn,vlfprpmx,rdc_upar_sign,nrdc, &
  rdcmod,rdc_clipping,nrdcspecies,rdcscale,rdc_netcdf
