module ainalloc_mod
  use bcast_mod, only: bcast, ibcast
  use bsl_mod, only: bsl_alloc
  use bsu_mod, only: bsu_alloc
  use lusp_mod, only: luspini
  use workalloc_mod, only: workalloc
  implicit none
  private
  public :: ainalloc

contains

subroutine ainalloc
  use param_m
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use ampf_m
  use diag_m
  use dist_m
  use equil_m
  use fpcoef_m
  use impur_m
  use mpi_m
  use plot_m
  use source_m
  use sxr_m
  use threads_m
  use urf_m
  use work_m
  integer :: iyjx2l, jfljx, l, ll, lndum, lnefnorz, lni, lni0lzlr, lnij, lnijp, lnincz, &
      lninczp, lnip, lnipj, lnipjp, lnipjpxy, lniy, lniyjxlz, lniylzlr, lniylzlra, lniyp, &
      lniyrmx, lniyrsp, lnj, lnj1, lnjf, lnjfp, lnjmpn, lnjmxp, lnjnsl, lnjp, lnjx, lnjxjf, &
      lnjxmx5, lnjxng, lnjxngi, lnjxnglr, lnjxpng, lnlfield, lnlzgne, lnlzmx, lnlzmxp, &
      lnmxpi, lnnonng, lnnonz, lnoncmx, lnoncrs, lnoncsx, lnrhs, lnrzt, lnxm, lnxngrs, &
      lnxngrs5, lny2xp, lnylzm, lnylzm1, lnylzm2, lnyngmx, lnypx2, lnyxgrs, lnyxgrz, &
      lnyxnrs, lnyxnrs2, lnyxrs, lnyxrz, lyxgsp2, ngone

!dir$ nobounds

!..................................................................
!     One measure of whether the following allocations are
!     successful is whether code is entered, then exited without
!     a code stopping fault (e.g. Segmentation fault). See istat_tot
!     comments below.
!..................................................................
  if (lserial) write(*,*)'ainalloc: Entering ainalloc.'
  if (lserial) write(*,*)'  lz,lrz,lrors,lrzmax,lsmax=' &
     ,lz,lrz,lrors,lrzmax,lsmax
  if (lserial) write(*,*)'ainalloc:  lfield=',lfield

  ! YuP-101220: Moved allocation of cqlb()-cqlf() to vlh and vlf

!..................................................................
!     Allocate storage of main arrays:
!     The following counters of storage are vestigial, to previously
!     used cray pointer system, and linking pointers to one large
!     array, dum(1:lndum).   Maintain it here, just to keep track
!     of amount of storage used here, and for possible cross-checking.
!..................................................................

  lnyxgrs=(iyp1+1)*(jxp1+1)*ngen*lrors
  lyxgsp2=(iyp1+1)*(jxp1+1)*ngen*(lrors+2)
  lnyxgrz=(iyp1+1)*(jxp1+1)*ngen*lrz
  lnyxnrs=iy*jx*ngen*lrors
  lnyxnrs2=iy*jx*ngen*lrors*2
  lnyxrs=iy*jx*lrors
  lnyxrz=iy*jx*lrz
  lnefnorz=nefitera*nonch*lrz
  lnypx2=(iy+1)*(jxp1+1)*lrors
  lny2xp=(iyp1+1)*(jx+1)*lrors
  lniyp=(iy+1)*lrors
  lniy=iy*lrors
  lniyrmx=iy*lrzmax
  lniyrsp=iy*(lrors+1)
  lnlzmx=lz*lrzmax
  lnoncrs=nonch*lrors
  lnoncsx=nonch*lrors
  lnoncmx=nonch*lrzmax
  lnlfield=lfield*lrzmax
  lnincz=0 !incza*lrzmax
  lninczp=0 !inczpa*lrzmax
  lnjx=jx*lrzmax
  lnlzmxp=lz*(mx+1)*lrzmax
  lniylzlra=iy*lz*lrzmax
  lniylzlr=iy*lz*lrz
  lnxngrs=jx*ngen*lrors
  lnxngrs5=jx*ngen*lrors*5
  lnyngmx=iy*ngen*lrzmax
  lnlzgne=lz*(ngen+1)*negyrg*lrzmax
  lnylzm2=iy*lz*(mx+1+1)*lrzmax
  lnylzm=iy*lz*(mx+1)*lrz
  lnylzm1=iy*lz*(mx+1)*lrzmax
  lnnonng=nonch*ngen*lrors
  lnnonz=nonch*lrz
  lnj=jx
  lnj1=jxp1
  lni=iy
  lnjp=jpxy
  lnip=ipxy
  lnxm=jx*(10+2*mx)
  lnijp=iy*(jx+1)
  lnipj=(iy+1)*jx
  lnij=iy*jx
  lnipjp=(iyp1+1)*(jxp1+1)
  lnjf=jfl
  lnjfp=jfl+1
  lnjxjf=jx*jfl
  lniyjxlz=iy*jx*lz
  lni0lzlr=(i0param+1)*lz*lrz

!     Temporary add (bobh 960724)
  lnipjpxy=ipxy*jpxy

  lnjxng=jx*ngen
  lnjxpng=(jx+1)*ngen
  lnmxpi=(mx+1)*iy
  lnjmxp=jx*(mx+1)
  lnjxngi=jx*ngen*12
  lnrhs=iyjx
  lnjnsl=jx*ngen*nso*lrzmax
  lnjmpn=jx*(msxr+1)*nen*2

!     New pointer use in this code: fully pointered variables, currv_*,
!       pwrrf,pwrrfs
  lnjxnglr=jx*ngen*lrors

  lndum= 2*lyxgsp2+4*lnyxgrs+3*lnyxgrz+ &
    7*lnyxnrs+2*lnyxnrs2+2*lnyxrs+3*lnyxrz+lnefnorz+lnypx2+lny2xp+ &
    4*lniyp+5*lniy+12*lniyrmx+3*lniy+3*lniyrmx+lniyrsp+8*lnlzmx+ &
    4*lnoncrs+lnoncsx+3*lnoncmx+8*lnlfield+2*lnincz+2*lninczp+1*lnjx &
    +2*lnlzmxp+6*lniylzlra+lnxngrs+lnxngrs5+lnyngmx+lnlzgne+lnylzm2+ &
    lnylzm+5*lnylzm1+3*lnnonng+8*lnnonz+59*lnj+4*lnj1+10*lni+ &
    5*lnjp+lnip+lnxm+4*lnijp+4*lnipj+2*lnij+8*lnipjp+ &
    4*lnjxng+lnjxpng+lnmxpi+2*lnjmxp+lnjxngi+lnrhs+lnjnsl+lnjmpn+ &
    2*lnjf+5*lnjfp+4*lnjxjf+3*lniyjxlz+lni0lzlr+2*lnjxnglr

!****************SCChiu   2/8/95
!    1  3*lnoncrs+lnoncsx+2*lnoncmx+8*lnlfield+2*lnincz+2*lninczp+2*lnjx
!..................................................................
!     Just for record keeping (vestigial to cray pointer system)
  if(relativ == "fully") then
    lnjxmx5=jx*(mx+5)
    lndum=lndum+2*lnjxmx5+lnj
  endif
!..................................................................
!..................................................................
!     Just for record keeping (vestigial to cray pointer system)
  if(ndeltarho /= "disabled" .or. lossmode(1) == 'simplban' &
     .or. lossmode(1) == 'simplbn1' &
     .or. lossmode(1) == 'simplbn2') then
    lnrzt=nr_delta*nz_delta*nt_delta
    lndum=lndum+lniylzlr+2*lnrzt+nr_delta+nz_delta+nt_delta &
          +nr_delta*nz_delta
  endif
!..................................................................
!..................................................................
!     Just for record keeping (vestigial to cray pointer system)
  if(tavg /= "disabled") then
    lndum=lndum+lnyxgrs
  endif
!..................................................................

!_pc     Using malloc for unix library libU77.a;  Allocates bytes.

!..................................................................
!..................................................................
  allocate(f(0:iy+1,0:jx+1,ngen,lrors))
  call bcast(f(0,0,1,1),zero,SIZE(f))
  allocate(f_(0:iy+1,0:jx+1,ngen,lrors))
  call bcast(f_(0,0,1,1),zero,SIZE(f_))

!     Sources of the splitting between velocity and space
  if (transp == "enabled") then
    nspas=lrors
    allocate(velsou(0:iy+1,0:jx+1,ngen,0:lrors+1))
  else
    nspas=1
    allocate(velsou(1,1,1,1))
  endif
  call bcast(velsou,zero,size(velsou))
  allocate(spasou(0:iy+1,0:jx+1,ngen,nspas))
  call bcast(spasou,zero,size(spasou))

!     Loss regions, with lossmode
  ngone=1
  if (any(lossmode(1:ngen) /= "disabled")) ngone=lrz
  do ll=1,lrorsa
    lgone(ll)=min(ll,ngone)
  enddo
  allocate(gone(0:iy+1,0:jx+1,ngen,ngone))
  call bcast(gone(0,0,1,1),zero,SIZE(gone))

!YuP[2021-04] moved to subr.sourceko [used locally only]

  if(cfp_integrals == 'enabled')then
  !YuP[08-2017][2020-07-02] Added, for usage in tdchief, cfpcoefn,
  ! temp_min(:), temp_max(:) ! (nmaxw_sp)
  ! min/max of temp() for each Maxw.species,
  ! to set a uniform T-grid within [temp_min; temp_max] range;
  ! Different for each Maxwellian species!
  ! cfpm(:,:,:,:) !(3,nmaxw_sp,ntemp,jx)
  ! cfpm() == storage of three integrals,
  !           for each Maxw.species (1:nmaxw_sp),
  !           set as a table over 1:ntemp uniform T-grid,
  !           saved as a function of j index (func. of momentum).
    ntemp=MAX(200,lrz) !MAX(100,lrz) !100 points is sufficient to represent
    ! all possible values of temp(kbm,lr) profile;
    ! so typically 3*6(nmaxw_sp)*100*200(jx)=360000 data points.
    ! But ntemp=200 gives a better accuracy
    !(comparing to original method, cfp_integrals='disabled')
    if(nstates > 0)then ! impurity ions are present
      nmaxw_sp= nmax+nstates+2
    else ! nstates=0
      nmaxw_sp= nmax
    endif
    !In (nmax+nstates+2), the contribution is from:
    ! nmax= Regular Maxw. species (fully-ionized ions or/and electrons).
    ! nstates+1= Partially-ionized impurity ions
    !   (kstate=1:nstates for ionized states, and kstate=0 for neutral state)
    !    For now, it is assumed that all ionization states have
    !    same temperature, equal to T for main ions,
    !    temp(kion1,lr), where kion1=kionm(1).
    ! Additionally, +1 for bound electrons in impurity ions;
    !    It is assumed that all bound electrons have temp_e_bound=10eV.
    !Note: if no impurity ions are present, nstates is 0.
    allocate(temp_min(nmaxw_sp))
    allocate(temp_max(nmaxw_sp))
    allocate(cfpm(3,nmaxw_sp,ntemp,jx))

    temp_min=zero
    temp_max=zero
    cfpm=zero ! initialize
  endif ! cfp_integrals.eq.'enabled'

  allocate(psi0bar(lrz,0:nstop))
  call bcast(psi0bar,one,SIZE(psi0bar))
  allocate(delecfld0(1:lrz,1:nstop))
  call bcast(delecfld0,zero,SIZE(delecfld0))
  allocate(elecfldn(0:lrz+1,0:nstop,0:nampfmax))
  call bcast(elecfldn,zero,SIZE(elecfldn))
  allocate(delecfld0n(1:lrz,1:nstop,1:nampfmax))
  call bcast(delecfld0n,zero,SIZE(delecfld0n))
!     nefitera=10, presently.
!BH171231      Fixing write of elecn in tdoutput elecn(,nch(1),)
  allocate(elecn(1:lrz,0:nstop+1,nefitera))
  call bcast(elecn,zero,SIZE(elecn))

!BH090810:  Think dyp5,dym5,eyp5, and eym5 are over-dimensioned
!BH090810:  from i=0, when only need i=1.
!HB090826:  NO, at least for dyp5, through hfi(i-1,j) in impchk, i=1.
!HB090826:    Although multiplied by df(i,j) which is 0. for i=0,
!BH090826:    still the dyp5(0,j) needs to exist.
  allocate(dym5(1:iy,lrors))
  call bcast(dym5,zero,SIZE(dym5))
  allocate(dyp5(0:iy,lrors))
  call bcast(dyp5,zero,SIZE(dyp5))
  allocate(eym5(1:iy,lrors))
  call bcast(eym5,zero,SIZE(eym5))
  allocate(eyp5(0:iy,lrors))
  call bcast(eyp5,zero,SIZE(eyp5))
  allocate(y(iy,lrors))
  call bcast(y,zero,SIZE(y))
  allocate(dy(iy,lrors),dyi(iy,lrors))
  call bcast(dy,zero,SIZE(dy))
  call bcast(dyi,zero,SIZE(dyi))
  allocate(yptb(iy,lrors))
  call bcast(yptb,zero,SIZE(yptb))
  allocate(coss(iy,lrors))
  call bcast(coss,zero,SIZE(coss))
  allocate(cynt2(iy,lrors))
  call bcast(cynt2,zero,SIZE(cynt2))
  allocate(batot(iy,lrzmax))
  call bcast(batot,zero,SIZE(batot))
  allocate(lmax(iy,lrzmax))
  call ibcast(lmax,0,SIZE(lmax))
  allocate(vpint(iy,lrzmax))
  call bcast(vpint,zero,SIZE(vpint))
  allocate(psiiv(iy,lrzmax))
  call bcast(psiiv,zero,SIZE(psiiv))
  allocate(psiba(iy,lrzmax))
  call bcast(psiba,zero,SIZE(psiba))
  allocate(psisq(iy,lrzmax))
  call bcast(psisq,zero,SIZE(psisq))
  allocate(psicu(iy,lrzmax))
  call bcast(psicu,zero,SIZE(psicu))
  allocate(psiqu(iy,lrzmax))
  call bcast(psiqu,zero,SIZE(psiqu))
  allocate(bavpd(iy,lrzmax))
  call bcast(bavpd,zero,SIZE(bavpd))
  allocate(bavdn(iy,lrzmax))
  call bcast(bavdn,zero,SIZE(bavdn))
  allocate(psiir(iy,lrzmax))
  call bcast(psiir,zero,SIZE(psiir))
  allocate(vderb(iy,lrzmax))
  call bcast(vderb,zero,SIZE(vderb))
  allocate(sinn(iy,lrors))
  call bcast(sinn,zero,SIZE(sinn))
  allocate(tann(iy,lrors))
  call bcast(tann,zero,SIZE(tann))
  allocate(ymid(iy,lrors))
  call bcast(ymid,zero,SIZE(ymid))
  allocate(tau(iy,lrzmax))
  call bcast(tau,zero,SIZE(tau))
  allocate(vptb(iy,lrzmax))
  call bcast(vptb,zero,SIZE(vptb))
  allocate(zboun(iy,lrzmax))
  call bcast(zboun,zero,SIZE(zboun))
  allocate(idx(iy,0:lrors))
  call ibcast(idx,0,SIZE(idx))

  !YuP[2021-03-18] Added more pointers over lrors FPE grid.
  !These were statically dimensioned in the data modules
  allocate(inew_(lrors))
  allocate(inewjx_(lrors))
  allocate(ieq_(lrors+1))   !!!(lrors+1)
  allocate(iytr(lrors))

  allocate(consn(lrors))
  allocate(consn0(lrors))
  allocate(currmtp(lrors))
  allocate(currmt(lrors))
  allocate(sgaint1(lrors))
  allocate(thb(lrors))
  allocate(rovsloc(lrors))
  allocate(sptzr(lrors))
  allocate(twoint(lrors))
  allocate(currmtz(lrors))
  allocate(currmtpz(lrors))
  allocate(vfluxz(lrors))

  allocate(nefiter_(lrors)) ! counts iterations of el.field for each flux surface
  !YuP[2021-04-09] Now pointer
  nefiter_(:)=0
  if (lserial) write(*,*)' shape(nefiter_)=', shape(nefiter_)

  allocate(jchang(ngen,lrors))
  allocate(currm(ngen,lrors))
  allocate(energym(ngen,lrors))

  !YuP[2021-04-09] collected RE-related arrays, made them into pointers
  allocate(jxcrit(ngen,lrors))
  allocate(ucrit(ngen,lrors))
  allocate(denra(ngen,lrors))
  allocate(curra(ngen,lrors))
  allocate(fdenra(ngen,lrors))
  allocate(fcurra(ngen,lrors))
  jxcrit=0
  ucrit=0.d0
  denra=0.d0
  curra=0.d0
  fdenra=0.d0
  fcurra=0.d0
  if (lserial) write(*,*)' shape(jxcrit)=', shape(jxcrit)

  !YuP[2021-03-30] made tauee,taueeh,starnue as pointers.
  !It seems the only reason why we need them
  !over full grid (lrzmax or lsmax) is because of printout in tdoutput.
  !Anyway, they are set over full grid in the CQL3D or CQLP,
  !see, e.g. starnue(lr_) or starnue(ls_)
  if(cqlpmod /= "enabled")then
    allocate(tauee(lrzmax))
    allocate(taueeh(lrzmax))
    allocate(starnue(lrzmax))
    allocate(zeff(lrzmax))
    allocate(zeff4(lrzmax))
  else !cqlpmod.eq."enabled"
    allocate(tauee(lsmax))
    allocate(taueeh(lsmax))
    allocate(starnue(lsmax))
    allocate(zeff(lsmax))
    allocate(zeff4(lsmax))
  endif
  tauee(:)=0.0
  taueeh(:)=0.0
  starnue(:)=0.0
  zeff(:)=0.d0
  zeff4(:)=0.d0
  if (lserial) write(*,*)' shape(zeff)=', shape(zeff)

  do l=1,lrors ! FPE grid (can be smaller than full grid)
    consn(l)=0.0
    consn0(l)=0.0
    currmtp(l)=0.0
    currmt(l)=0.0
    sgaint1(l)=0.0
    thb(l)=0.0
    rovsloc(l)=0.0
    sptzr(l)=0.0
    twoint(l)=0.0
    currmtz(l)=0.0
    currmtpz(l)=0.0
    vfluxz(l)=0.d0
    iytr(l)=0
  enddo
  jchang(:,:)=0
  currm(:,:)=0.0
  energym(:,:)=0.0
  !YuP[2021-03-18] done
  if (lserial) write(*,*)' shape(jchang)=', shape(jchang)

  !---- (lz,lrzmax) arrays (at pol. angle grid) ---!
  allocate(imax(lz,lrzmax))
  call ibcast(imax,0,SIZE(imax))
  allocate(dz(lz,lrzmax))
  call bcast(dz,zero,SIZE(dz))
  allocate(pol(lz+1,lrzmax)) !YuP[2021-04-09] lz-->lz+1
  if (lserial) write(*,*)' shape(pol)=', shape(pol)
  call bcast(pol,zero,SIZE(pol))
  allocate(solrz(lz,lrzmax))
  if (lserial) write(*,*)' shape(solrz)=', shape(solrz)
  call bcast(solrz,zero,SIZE(solrz))
  allocate(solzz(lz,lrzmax))
  if (lserial) write(*,*)' shape(solzz)=', shape(solzz)
  call bcast(solzz,zero,SIZE(solzz))
  allocate(thtab(lz,lrzmax))
  if (lserial) write(*,*)' shape(thtab)=', shape(thtab)
  call bcast(thtab,zero,SIZE(thtab))
  allocate(z(lz+1,lrzmax)) !YuP[2021-04-09] lz-->lz+1
  if (lserial) write(*,*)' shape(z)=', shape(z)
  !YuP[2021-04-09] See wploweq: lz+1 can get to lz+1
  call bcast(z,zero,SIZE(z))
  allocate(zmid(lz,lrzmax))
  call bcast(zmid,zero,SIZE(zmid))
  allocate(bbpsi(lz+1,lrzmax)) !YuP[2021-04-09] lz-->lz+1
  if (lserial) write(*,*)' shape(bbpsi)=', shape(bbpsi)
  call bcast(bbpsi,zero,SIZE(bbpsi))
  allocate(bpolz(lz,lrzmax))
  call bcast(bpolz,zero,SIZE(bpolz))
  allocate(btorz(lz,lrzmax))
  call bcast(btorz,zero,SIZE(btorz))

  allocate(consnp(nonch,lrors))
  call bcast(consnp,zero,SIZE(consnp))
  allocate(ptime(nonch,lrors))
  call bcast(ptime,zero,SIZE(ptime))

!BH120315: Prevent out of bounds reference:
  allocate(sptzrp(nonch,max(lrors,lrzmax)))
  if (lserial) write(*,*)' shape(sptzrp)=', shape(sptzrp)
  call bcast(sptzrp,zero,SIZE(sptzrp))

  allocate(pefld(nonch,lrors))
  call bcast(pefld,zero,SIZE(pefld))
  allocate(rovsp(nonch,max(lrors,lrzmax)))
  call bcast(rovsp,zero,SIZE(rovsp))
  allocate(restp(nonch,lrzmax))
  call bcast(restp,zero,SIZE(restp))
  allocate(restnp(nonch,lrzmax))
  call bcast(restnp,zero,SIZE(restnp))
  allocate(vpov(nonch,lrors)) ! Not used
  call bcast(vpov,zero,SIZE(vpov))
  allocate(es(lfield,lrzmax)) !YuP[2021-04] lfielda-->lfield
  call bcast(es,zero,SIZE(es))
  allocate(bpsi(lfield,lrzmax)) !YuP[2021-04] lfielda-->lfield
  call bcast(bpsi,zero,SIZE(bpsi))
  allocate(d2bpsi(lfield,lrzmax)) !YuP[2021-04] lfielda-->lfield
  call bcast(d2bpsi,zero,SIZE(d2bpsi))
  allocate(d2solrz(lfield,lrzmax)) !YuP[2021-04] lfielda-->lfield
  call bcast(d2solrz,zero,SIZE(d2solrz))
  allocate(d2solzz(lfield,lrzmax)) !YuP[2021-04] lfielda-->lfield
  call bcast(d2solzz,zero,SIZE(d2solzz))
  allocate(d2bpolz(lfield,lrzmax)) !YuP[2021-04] lfielda-->lfield
  call bcast(d2bpolz,zero,SIZE(d2bpolz))
  allocate(d2btorz(lfield,lrzmax)) !YuP[2021-04] lfielda-->lfield
  call bcast(d2btorz,zero,SIZE(d2btorz))
  allocate(d2thtpol(lfield,lrzmax)) !YuP[2021-04] lfielda-->lfield
  call bcast(d2thtpol,zero,SIZE(d2thtpol))
  allocate(d2es(lfield,lrzmax))   !YuP[2021-04] lfielda-->lfield
  call bcast(d2es,zero,SIZE(d2es))
  allocate(thtpol(lfield,lrzmax)) !YuP[2021-04] lfielda-->lfield
  call bcast(thtpol,zero,SIZE(thtpol))
!YuP[2021-04] Not used:      allocate(esfi(incza,lrzmax))
!YuP[2021-04] Not used:      call bcast(esfi,zero,SIZE(esfi))
!YuP[2021-04] Not used:      allocate(psiesfi(incza,lrzmax))
!YuP[2021-04] Not used:      call bcast(psiesfi,zero,SIZE(psiesfi))
!YuP[2021-04] Not used:      allocate(psifi(inczpa,lrzmax))
!YuP[2021-04] Not used:      call bcast(psifi,zero,SIZE(psifi))
!YuP[2021-04] Not used:      allocate(espsifi(inczpa,lrzmax))
!YuP[2021-04] Not used:      call bcast(espsifi,zero,SIZE(espsifi))
  allocate(soupp(jx,lrzmax))
  call bcast(soupp,zero,SIZE(soupp))
  allocate(waa(lz,0:mx,lrzmax))
  call bcast(waa,zero,SIZE(waa))
  allocate(wbb(lz,0:mx,lrzmax))
  call bcast(wbb,zero,SIZE(wbb))
  allocate(cosz(iy,lz,lrzmax))
  call bcast(cosz,zero,SIZE(cosz))
  allocate(dtau(iy,lz,lrzmax))
  call bcast(dtau,zero,SIZE(dtau))
  allocate(sinz(iy,lz,lrzmax))
  call bcast(sinz,zero,SIZE(sinz))
  allocate(vflux(jx,ngen,lrors))
  call bcast(vflux,zero,SIZE(vflux))
  allocate(f_aveth(jx,ngen,lrors,5))
  call bcast(f_aveth,zero,SIZE(f_aveth))
  allocate(sincosba(iy,ngen,lrzmax))
  call bcast(sincosba,zero,SIZE(sincosba))
  allocate(densz(lz,ngen+1,max(negyrg,1),lrzmax))
  !YuP[2021-04-12] changed negyrga-->max(negyrg,1) [default of negyrg is 0]
  call bcast(densz,zero,SIZE(densz))

  !YuP[2021-04-14] Remaining arrays related to lz are pointers now:
  allocate(den_of_s2(lz))
  allocate(tz1(lz))
  allocate(tz2(lz))
  tz1(:)=0.d0
  tz2(:)=0.d0

  mmx=mx
  if (softxry /= 'disabled') mmx= max(msxr, mmx)
  if (sigmamod /= 'disabled') mmx= max(mmsv, mmx)
!     !SF[2026-12-27] mmx is in a module, for ownalloc, micxinil and
!     tdinlegw. They had other rules, so that orders above mx could be
!     missing in the fusion rates.
  mmxp1=mmx+1

  allocate(dcofleg(iy,lz,0:mmx,lrz))
  call bcast(dcofleg,zero,SIZE(dcofleg))

  allocate(pcurr(nonch,ngen,lrors))
  call bcast(pcurr,zero,SIZE(pcurr))
  allocate(pcurrm(nonch,ngen,lrors))
  call bcast(pcurrm,zero,SIZE(pcurrm))

  allocate(pdens(nonch,ngen,lrors))
  call bcast(pdens,zero,SIZE(pdens))
  allocate(pdenm(nonch,ngen,lrors))
  call bcast(pdenm,zero,SIZE(pdenm))

  allocate(pengy(nonch,ngen,lrors))
  call bcast(pengy,zero,SIZE(pengy))
  allocate(pengym(nonch,ngen,lrors))
  call bcast(pengym,zero,SIZE(pengym))

  allocate(pdenra(nonch,lrz))
  call bcast(pdenra,zero,SIZE(pdenra))
  allocate(pcurra(nonch,lrz))
  call bcast(pcurra,zero,SIZE(pcurra))
  allocate(pfdenra(nonch,lrz))
  call bcast(pfdenra,zero,SIZE(pfdenra))
  allocate(pfcurra(nonch,lrz))
  call bcast(pfcurra,zero,SIZE(pfcurra))
  allocate(pucrit(nonch,lrz))
  call bcast(pucrit,zero,SIZE(pucrit))
  allocate(peoe0(nonch,lrz))
  call bcast(peoe0,zero,SIZE(peoe0))
  allocate(psrc(nonch,lrz))
  call bcast(psrc,zero,SIZE(psrc))
  allocate(peoed(nonch,lrz))
  call bcast(peoed,zero,SIZE(peoed))

  jfljx=max(jfl,jx) !
  allocate(cint2(jfljx))
  call bcast(cint2,zero,SIZE(cint2))
  allocate(dx(jfljx),dxi(jfljx))
  call bcast(dx,zero,SIZE(dx))
  call bcast(dxi,zero,SIZE(dxi))

  allocate(ifp(jx))
  call ibcast(ifp,0,SIZE(ifp))
  allocate(tam21(jx))
  call bcast(tam21,zero,SIZE(tam21))
  allocate(tam22(jx))
  call bcast(tam22,zero,SIZE(tam22))
  allocate(tam23(jx))
  call bcast(tam23,zero,SIZE(tam23))
  allocate(tam24(jx))
  call bcast(tam24,zero,SIZE(tam24))
  allocate(tam25(jx))
  call bcast(tam25,zero,SIZE(tam25))
  allocate(tam26(jx))
  call bcast(tam26,zero,SIZE(tam26))
  allocate(tam27(jx))
  call bcast(tam27,zero,SIZE(tam27))
  allocate(tam28(jx))
  call bcast(tam28,zero,SIZE(tam28))
  allocate(tam29(jx))
  call bcast(tam29,zero,SIZE(tam29))
  allocate(x(jx))
  call bcast(x,zero,SIZE(x))
  allocate(xmidpt(jx))
  call bcast(xmidpt,zero,SIZE(xmidpt))
  allocate(xi(jx))
  call bcast(xi,zero,SIZE(xi))
  allocate(xsq(jx))
  call bcast(xsq,zero,SIZE(xsq))
  allocate(x3i(jx))
  call bcast(x3i,zero,SIZE(x3i))
  allocate(x2i(jx))
  call bcast(x2i,zero,SIZE(x2i))
  allocate(xcu(jx))
  call bcast(xcu,zero,SIZE(xcu))
  allocate(xcenter(jx))
  call bcast(xcenter,zero,SIZE(xcenter))
  allocate(xcensq(jx))
  call bcast(xcensq,zero,SIZE(xcensq))
  allocate(xcent3(jx))
  call bcast(xcent3,zero,jx)

  allocate(uoc(jx))
  call bcast(uoc,zero,SIZE(uoc))
  allocate(enerkev(jx,ngen)) !YuP[2018-01-08] added 2nd index (k)
  !YuP[2021-04-12] ngena-->ngen
  call bcast(enerkev,zero,SIZE(enerkev))
  allocate(gamma(jx))
  call bcast(gamma,zero,SIZE(gamma))
  allocate(gamsqr(jx))
  call bcast(gamsqr,zero,SIZE(gamsqr))
  allocate(gamcub(jx))
  call bcast(gamcub,zero,SIZE(gamcub))
  allocate(gammi(jx))
  call bcast(gammi,zero,SIZE(gammi))
  allocate(gamm2i(jx))
  call bcast(gamm2i,zero,SIZE(gamm2i))
  allocate(gamm1(jx))
  call bcast(gamm1,zero,SIZE(gamm1))
  allocate(tcsgm1(jx))
  call bcast(tcsgm1,zero,SIZE(tcsgm1))
  allocate(ident(iy))
  call ibcast(ident,0,SIZE(ident))
  allocate(itemc1(iy))
  call ibcast(itemc1,0,SIZE(itemc1))
  allocate(itemc2(iy))
  call ibcast(itemc2,0,SIZE(itemc2))
  allocate(l_lower(iy))
  call ibcast(l_lower,0,SIZE(l_lower))
  allocate(lpt(iy))
  call ibcast(lpt,0,SIZE(lpt))
  allocate(mun(iy))
  call bcast(mun,zero,SIZE(mun)) !real*8
  allocate(xpar(jpxy))
  call bcast(xpar,zero,SIZE(xpar))
  allocate(dfvlle(jpxy))
  call bcast(dfvlle,zero,SIZE(dfvlle))
  allocate(dfvlli(jpxy))
  call bcast(dfvlli,zero,SIZE(dfvlli))
  allocate(xperp(ipxy))
  call bcast(xperp,zero,SIZE(xperp))
  allocate(xl(1:jfl))
  call bcast(xl,zero,SIZE(xl))
  allocate(jmaxxl(1:jfl))
  call ibcast(jmaxxl,0,SIZE(jmaxxl))
  allocate(xlm(0:jfl))
  call bcast(xlm,zero,SIZE(xlm))
  allocate(dxl(0:jfl))
  call bcast(dxl,zero,SIZE(dxl))
  allocate(fl(0:jfl,1:lrors)) ![2022-03-19] Added 2nd dim lrors
  call bcast(fl,zero,SIZE(fl))
  allocate(ppars(jx,jfl))
  call bcast(ppars,zero,SIZE(ppars))
  allocate(pprps(jx,jfl))
  call bcast(pprps,zero,SIZE(pprps))
  allocate(faci(jx,jfl))
  call bcast(faci,zero,SIZE(faci))
  allocate(pparea(jx,jfl))
  call bcast(pparea,zero,SIZE(pparea))
  allocate(xm(jx,-5-mx:4+mx))
  call bcast(xm,zero,SIZE(xm))



  allocate(currv(jx,ngen,lrors))
  call bcast(currv,zero,SIZE(currv))
  allocate(currvs(jx,ngen))
  call bcast(currvs,zero,SIZE(currvs))
  allocate(pwrrf(jx,ngen,lrors))
  call bcast(pwrrf,zero,SIZE(pwrrf))
  allocate(tal(jx,ngen))
  call bcast(tal,zero,SIZE(tal))
  allocate(tbl(jx,ngen))
  call bcast(tbl,zero,SIZE(tbl))
  allocate(tfl(jx,ngen))
  call bcast(tfl,zero,SIZE(tfl))
  allocate(pwrrfs(jx,ngen,lrors))
  call bcast(pwrrfs,zero,SIZE(pwrrfs))
  allocate(pleg(0:mmx,iy))
  call bcast(pleg,zero,SIZE(pleg))

  allocate(wflux(jx,ngen,0:11))
  call bcast(wflux,zero,SIZE(wflux))
  allocate(sovt(jx,ngen,nso,lrzmax)) !YuP[2021-04] nsoa-->nso
  call bcast(sovt,zero,SIZE(sovt))
  allocate(sigsxr(jx,0:msxr,nen,2)) !YuP[2021-04] nena-->nen
  call bcast(sigsxr,zero,SIZE(sigsxr))
  allocate(item1(iyjx2))
  call ibcast(item1,0,SIZE(item1))
  allocate(item2(iyjx2))
  call ibcast(item2,0,SIZE(item2))
  allocate(item3(iyjx2))
  call ibcast(item3,0,SIZE(item3))
  allocate(item4(iyjx2))
  call ibcast(item4,0,SIZE(item4))
  allocate(item5(iyjx2))
  call ibcast(item5,0,SIZE(item5))
  allocate(item6(iyjx2))
  call ibcast(item6,0,SIZE(item6))
  allocate(dxm5(jxp1))
  call bcast(dxm5,zero,SIZE(dxm5))
  allocate(exm5(jxp1))
  call bcast(exm5,zero,SIZE(exm5))
  allocate(dxp5(0:jx))
  call bcast(dxp5,zero,SIZE(dxp5))
  allocate(exp5(0:jx))
  call bcast(exp5,zero,SIZE(exp5))

  allocate(ix1(0:mx),ix2(0:mx),ix3(0:mx),ix4(0:mx))
  allocate(ix5(0:mx),ix6(0:mx),ix7(0:mx),ix8(0:mx))
  allocate(fctrl(0:2*mx+2))
  allocate(choose(0:2*mx+2,0:mx+2))
  allocate(cog(0:mx,15))
  allocate(pm(0:mmxp1,lrors))

  call ibcast(ix1,0,SIZE(ix1))
  call ibcast(ix2,0,SIZE(ix2))
  call ibcast(ix3,0,SIZE(ix3))
  call ibcast(ix4,0,SIZE(ix4))
  call ibcast(ix5,0,SIZE(ix5))
  call ibcast(ix6,0,SIZE(ix6))
  call ibcast(ix7,0,SIZE(ix7))
  call ibcast(ix8,0,SIZE(ix8))
  call bcast(fctrl,zero,SIZE(fctrl))
  call bcast(choose,zero,SIZE(choose))
  call bcast(cog,zero,SIZE(cog))
  call bcast(pm,zero,SIZE(pm))


  allocate(ca(iy,jx)) !-YuP: changed from ca=>da
  call bcast(ca,zero,iyjx)
  allocate(cb(iy,jx)) !-YuP: changed from cb=>db
  call bcast(cb,zero,iyjx)
  allocate(cc(iy,jx)) !-YuP: changed from cc=>dc
  call bcast(cc,zero,iyjx)
  allocate(cd(iy,jx)) !-YuP: changed from cd=>dd
  call bcast(cd,zero,iyjx)
  allocate(ce(iy,jx)) !-YuP: changed from ce=>de
  call bcast(ce,zero,iyjx)
  allocate(cf(iy,jx)) !-YuP: changed from cf=>df
  call bcast(cf,zero,iyjx)

  allocate(bqlm(iy,jx))
  call bcast(bqlm,zero,iyjx)

  iyjx2l=max(iy+2,lrz)*(jx+2)
  allocate(tem3(iyjx2l))
  call bcast(tem3,zero,SIZE(tem3))
  allocate(tem4(iyjx2l))
  call bcast(tem4,zero,SIZE(tem4))
  allocate(tem5(iyjx2l))
  call bcast(tem5,zero,SIZE(tem5))
  allocate(tem6(iyjx2l))
  call bcast(tem6,zero,SIZE(tem6))


  allocate(xhead(jpxy,ipxy))
  call bcast(xhead,zero,SIZE(xhead))
  allocate(yhead(jpxy,ipxy))
  call bcast(yhead,zero,SIZE(yhead))
  allocate(fpn(jpxy,ipxy))
  call bcast(fpn,zero,SIZE(fpn))


  allocate(xllji(jpxy,ipxy))
  call bcast(xllji,zero,SIZE(xllji))
  allocate(xppji(jpxy,ipxy))
  call bcast(xppji,zero,SIZE(xppji))

  if (relativ == "fully") then
    allocate(gamman(jx,-2:mx+2))
    call bcast(gamman,zero,SIZE(gamman))
    allocate(alphan(jx,-2:mx+2))
    call bcast(alphan,zero,SIZE(alphan))
    allocate(asnha(jx))
    call bcast(asnha,zero,SIZE(asnha))
  endif

  if(ndeltarho /= "disabled")then !YuP[2020-10-20] Removed lossmode
     ! from if() below. deltarho-related arrays are not used in sub.losscone.
     !YuP[2017-11-21] Need lossmode(k), checking all k?
    allocate(deltarho(iy,lz,lrzmax))
    call bcast(deltarho,zero,SIZE(deltarho))
    allocate(deltarhop(nt_delta,lz,lrzmax))
    call bcast(deltarhop,zero,SIZE(deltarhop))
    allocate(deltarz(nr_delta,nz_delta,nt_delta))
    call bcast(deltarz,zero,SIZE(deltarz))
    allocate(r_delta(nr_delta))
    call bcast(r_delta,zero,SIZE(r_delta))
    allocate(z_delta(nz_delta))
    call bcast(z_delta,zero,SIZE(z_delta))
    allocate(t_delta(nt_delta))
    call bcast(t_delta,zero,SIZE(t_delta))
    allocate(delta_bdb0(nr_delta,nz_delta))
    call bcast(delta_bdb0,zero,SIZE(delta_bdb0))
  endif

  if (tavg /= "disabled") then
    allocate(favg(0:iy+1,0:jx+1,ngen,lrors))
    call bcast(favg(0,0,1,1),zero,SIZE(favg))
  endif

  allocate(pentr(nonch,ngen,-1:15,lrors))
  call bcast(pentr(1,1,-1,1),zero,SIZE(pentr))

  allocate(constp(nonch,lrors))
  call bcast(constp,zero,SIZE(constp))

  allocate(sigmtt(nonch,4),sigftt(nonch,4))
  call bcast(sigmtt,zero,SIZE(sigmtt))
  call bcast(sigftt,zero,SIZE(sigftt))

  allocate(sgaint(8,ngen,lrors))
  call bcast(sgaint,zero,8*ngen*lrors)
  allocate(entr(ngen,-1:15,lrors))
  call bcast(entr(1,-1,1),zero,ngen*17*lrors)

  allocate(entrintr(ngen,-1:15)) !YuP[2023-01]set as pointer
  call bcast(entrintr(1,-1),zero,ngen*17)
  allocate(xlndnz(ngen+1,max(negyrg,1)))
  !YuP[2021-04-12] changed negyrga-->max(negyrg,1) [default of negyrg is 0]
  call bcast(xlndnz,zero,size(xlndnz))
  allocate(sounor(ngen,nso,lz,lrzmax)) !YuP[2021-04] nsoa-->nso
  call bcast(sounor,zero,SIZE(sounor))

  sgain=zero
  engain=zero

  allocate(truncd(jx))
  call bcast(truncd,one,jx)

  !YuP[07-2016] added: for neutron flux diagnostics (along view lines)

  !YuP[2019-09-18] For imp_depos_method="pellet":
  dMpellet_dvol_sum=0.d0 ! initialize ! Mass density from pellet

!     What each thread has for itself
  !$omp parallel
  call workalloc
  !$omp end parallel
  call bsl_alloc
  call bsu_alloc
  if (soln_method == "it3dv" .or. soln_method == "it3drv") then
    call luspini(max(lrors*ngen,nthreads))
  else
    call luspini(max(lrors,nthreads))
  endif

!dir$ bounds

!..................................................................
!     Sucessful ainalloc
!..................................................................
  if (lserial) write(*,*)'ainalloc:  Leaving ainalloc'

  return
end subroutine ainalloc

end module ainalloc_mod
