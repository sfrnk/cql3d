module tdrmshst_mod
  use eqorbit_mod, only: eqorbit
  use eqvolpsi_mod, only: eqvolpsi
  use error_m, only: run_error, txt
  implicit none
  private
  public :: tdrmshst

contains

subroutine tdrmshst
  use param_m
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use equil_m
  use mpi_m
  use work_m
  integer :: ilr, l, ll, lm
  real(dp) :: beamengy, btor_l, btor_lm, btor_r, curr_edge_roa, currxjtot, drfac_l, &
    drfac_lm, epsicon_, fmu, gamaset1, rbpol0, rmn, rrr, rstart, terp2, tpisr0, vx, &
    zstart
!..................................................................
!     This routine initializes the radial meshes and integration
!     coefficients, based on rya() values.
!     For eqmod="enabled":
!       Bin boundaries are DEFINED by the average outer equatorial
!       plane major radius between those of neighboring Fokker-Planck
!       points.
!     Also, gives  currxj for efswtch="method5" .
!     Sets some radial quantities related to neoclassical transp.
!
!..................................................................
  save
  integer, parameter :: itlrza = 3*lrza+1

  real(dp) :: d2equ(lrza),d2areamd(lrza),d2volmid(lrza),worka(lrza)
  real(dp) :: d2volcon(lrza)
  real(dp) :: workk(itlrza), wk(lrzmax)

  character(8) :: ifirst
  data ifirst /"first"/

  if(eqmod == "enabled") then
    rmn=rhomax
  else
    rmn=radmin
  endif

  if (ifirst == "first") then
  !!YuP[07-2017] added: do this only at 1st call
    do ll=1,lrzmax
      rz(ll)=rya(ll)*rmn
      rrz(ll)=rrz(ll)*rmn !YuP[07-2017]: recursive: make sure it is done once!
      ! if this subroutine is called more than once, the above line
      ! is only performed once.
    end do
    rrz(lrzmax)=rmn
    ifirst="notfirst"
  endif !YuP[07-2017] added: do this only at 1st call

  if (eqmod == "disabled") then
    tpisr0=2.*pi**2*radmaj
    dvol(1)=tpisr0*rrz(1)**2
    darea(1)=dvol(1)/(2.*pi*radmaj)
    do ll=1,lrzmax
      tr(ll)=tpisr0*rrz(ll)**2
    end do
    do ll=2,lrzmax
      dvol(ll)=tr(ll)-tr(ll-1)
      darea(ll)=dvol(ll)/(2.*radmaj*pi) !here: for eqmod.eq."disabled"
    end do
    !YuP[2020-01-29] Added rpmconz, for eqmod='disabled' :
    rpmconz(0)=rmag
    !Bin boundaries are DEFINED by the average outer equatorial
    !plane major radius between those of neighboring Fokker-Planck
    !points.
    do l=1,lrzmax
      if (l < lrzmax) then
        rpmconz(l)=(rpconz(l)+rpconz(l+1))*.5
      else
        rpmconz(lrzmax)=rmaxcon
      endif
    enddo

  elseif (eqmod == "enabled") then

    do l=1,lrzmax
      equilpsp(l)=-equilpsi(l)
    end do
    equilpsp(0)=-psimag
    areamid(0)=0.
    volmid(0)=0.
    rpmconz(0)=rmag
!       Bin boundaries are DEFINED by the average outer equatorial
!       plane major radius between those of neighboring Fokker-Planck
!       points.
    do l=1,lrzmax
      if (l < lrzmax) then
        rpmconz(l)=(rpconz(l)+rpconz(l+1))*.5
      else
        rpmconz(lrzmax)=rmaxcon
      endif
!     rmincon and rmaxcon are the inner and outer major radii of the
!     LCFS at ez=0.
      !YuP[03-2016] in the next line, it was terp2(rpmconz(l),zero,...)
      !why zero? changed to zmag
      psivalm(l)=terp2(rpmconz(l),zmag,nnr,er,nnz,ez,epsi,epsirr, &
        epsizz,epsirz,nnra,0,0)
      epsicon_=psivalm(l)
      rstart=0.d0 ! OUTPUT, when kopt=1
      zstart=zmag ! OUTPUT, when kopt=1
      call eqorbit(1,epsicon_,rstart,zstart) ! kopt=1
    !YuP[2020-06-30] Added kopt=2, which allows tracing surface
    ! directly from point (rstart,zstart) when it is given in INPUT
    ! (in this case value of epsicon_ is not needed).
    ! For the original design, use kopt=1,
    ! which means: find the starting point from knowledge of epsicon_
    ! and zmag coordinate (stored in the data modules).
      call eqvolpsi(epsicon_,volmid(l),areamid(l))
      ! YuP [Apr/2014]: jump in areamid(l) at last l=lrzmax,
      ! because of jump in rpmconz(l).
      ! Not really a bug; it depends how you define
      ! the bin around last FP'ed surface.
    end do ! l=1,lrzmax
    equilpsi(0)=psimag
    do l=1,lrzmax
      worka(l)=-psivalm(l)
    end do
    i1p(1)=4
    i1p(2)=4 !=4 means cubic spline; needs at least 4 points
    itab(1)=1
    itab(2)=0
    itab(3)=0
!     cannot use 4-point interpolation if lrzmax=3
!     (should not run with lrzmax=2, as cubic spline not defined)
    if (lrzmax == 3) then
      i1p(1)=2
      i1p(2)=2
      d2volmid(1)=0.0
      d2volmid(lrzmax)=(volmid(lrzmax) - volmid(lrzmax-1)) / &
        (worka(lrzmax)   - worka(lrzmax-1))
      d2areamd(1)=0.0
      d2areamd(lrzmax)=(areamid(lrzmax) - areamid(lrzmax-1)) / &
        (worka(lrzmax)   - worka(lrzmax-1))
    endif
    !SF[2026-12-27] The upper boundary of the last bin is the LCFS,
    !for any lrzmax. In [2021-02-26] this section was moved inside
    !of the lrzmax=3 condition above, to skip it for lrzmax=1.
    !That left volmid,areamid(lrzmax) at the surface traced from
    !rpmconz(lrzmax), and the volume of last bin was 4-10% too small.
    if (lrzmax >= 3) then
      call coeff1(lrzmax,worka(1),volmid(1),d2volmid,i1p,1,workk)
      call terp1(lrzmax,worka(1),volmid(1),d2volmid,-psilim,1,tab, &
        itab)
      volmid(lrzmax)=tab(1)
      call coeff1(lrzmax,worka(1),areamid(1),d2areamd,i1p,1,workk)
      call terp1(lrzmax,worka(1),areamid(1),d2areamd,-psilim,1,tab, &
        itab)
      areamid(lrzmax)=tab(1)
      psivalm(lrzmax)=psilim
    endif ! lrzmax.ge.3

    if(cqlpmod /= "enabled")then
      if(lrzmax > 1 .and. lrz < 3)then !YuP[2021-11-17] added check/stop for coeff1
        call run_error('tdrmshst','lrz must be 3 or more, not '//txt(lrz))
      endif
    endif
    do ll=1,lrzmax
      ! Valid even for lrzmax=1. Note that areamid(0)=0., volmid(0)=0.
      darea(ll)=(areamid(ll)-areamid(ll-1)) !here: for eqmod.eq."enabled"
      dvol(ll)=(volmid(ll)-volmid(ll-1))
    enddo
    if (lserial) write(*,*)'tdrmshst: sum(darea)=',sum(darea)
    if (lserial) write(*,*)'tdrmshst: sum(dvol)= ',sum(dvol)

!..................................................................
!     Set up spline arrays for R(ll) and dpsidr(ll) (both at mag axis)
!..................................................................

!     d2bmdpl is set for use with freya.  The values of bmdplne
!     (from the center of the l-th volume)
!     are here attributed to values of psi at the outside of the
!     l-th volume.  (not sure about accuracy here. BobH, 950221).
    !YuP[2021-02] coeff1() below does not work for lrzmax=1 .
    !Maybe simply set dpsidrho(l)= (equilpsi(1)-psimag)/rya(1) ?
    if(lrzmax == 1)then ! !YuP[2021-02-26] added lrzmax=1 case
      dpsidrho(1)= (equilpsi(1)-psimag)/rya(1)
      if (lserial) write(*,*)'tdrmshst: rya(1),dpsidrho(1)=',rya(1),dpsidrho(1)
    else ! lrzmax>1
      call coeff1(lrzmax,worka(1),bmdplne,d2bmdpl,i1p,1,workk)
      tr(0:lrzmax)= psimag-equilpsi(0:lrzmax)
      !pol.flux, in ascending order needed for coeff1
      call coeff1(lrzmax,rya(1),tr(1),d2equ,i1p,1,workk)
      itab(1)=0
      itab(2)=1
      itab(3)=0
      do l=1,lrzmax
        call terp1(lrzmax,rya(1),tr(1),d2equ,rya(l),1,tab,itab)
        dpsidrho(l)=-tab(2) ! '-' because we used ascending psi function
      enddo
    endif ! lrzmax

!.......................................................................
!     Determine the del(psi) array
!     dpsi(l) must equal psivalm(l)-psivalm(l-1) or something is wrong.
!.......................................................................

    do l=1,lrzmax ! YuP[01-2017] was 1,lrz
      ilr=lrindx(l)
      dpsi(ilr)=dvol(ilr)*bmdplne(ilr)/(twopi*zmaxpsi(ilr))
      if (eqsym /= "none") dpsi(ilr)=dpsi(ilr)*0.5
    end do

  endif  ! On eqmod

  if (lroot) then
    write(*,*)'tdrmshst: lr, dvol(lr), darea(lr) based on eqvolpsi'
    do ll=1,lrzmax ! YuP[01-2017] was 1,lrz
      write(*,'(i6,2e12.4)') ll,  dvol(ll),  darea(ll)
    enddo
    write(*,'(a,2e12.4)') &
      'tdrmshst: sum(dvol),sum(darea) based on eqvolpsi', &
                sum(dvol),sum(darea)
    write(*,*)'----------------------------------------------------'
  endif

  !YuP[2021-02-26] The following part for h_r() does not work
  !in case of lrzmax=1.  Skip it in such a case.
  if(lrzmax > 1)then !YuP[2021-02-26] added condition
!.......................................................................
!     Compute H*rho=dV/drho/(4*pi**2*R_0) (used for transport)
!.......................................................................
    i1p(1)=4 !=4 means cubic spline; needs at least 4 points
    i1p(2)=4
    itab(1)=0
    itab(2)=1
    itab(3)=0
    if(lrz < 4)then !YuP[2021-11-17] added check/stop for coeff1
      call run_error('tdrmshst','lrz must be 4 or more, not '//txt(lrz))
      !Actually, it could work for lrz=3;
      !Use i1p()=2 (first derivative is given),
      !Need values of 1st derivatives at rho=0 and rho=1.
    endif
    call coeff1(lrzmax,rz(1),volcon(1),d2volcon,i1p,1,workk)
    do l=0,lrzmax-1
      drp5(l)=rz(l+1)-rz(l)
      vx=(rz(l)+rz(l+1))*.5
      call terp1(lrzmax,rz(1),volcon(1),d2volcon(1),vx,1,tab,itab)
      h_r(l)=tab(2)/(4.*pi**2*radmaj)
    end do
    call terp1(lrzmax,rz(1),volcon(1),d2volcon(1),radmin,1,tab,itab)
    h_r(lrzmax)=tab(2)/(4.*pi**2*radmaj)
    drp5(lrzmax)=drp5(lrzmax-1) !SF[2026-12-28] for f_bc_out >= 0
  endif ! (lrzmax.gt.1)

!.......................................................................
!     If efswtch="method5",
!     determine target parallel current (A/cm**2) from eqdsk,
!     MKS formula is: j_parallel=R*(B_phi/|B|)dp/dpsi+
!                                (|B|/mu_0)*dF/dpsi
!     Also, add wedge of edge current outside r/a=0.8.
!.......................................................................

  do l=1,lrzmax
    curreq(l)=10.*rpcon(l)*(btor0(l)/bmidplne(l))*pppsi(l) &
              +bmidplne(l)/(4.*pi*1.e-1)*fppsi(l)
  enddo

  if (efswtch == "method5") then
    curr_edge_roa=0.8
    do l=1,lrzmax
      currxj(l)=curreq(l) ! for efswtch.eq."method5" only
      if (rovera(l) > 0.8) then
        currxj(l)=currxj(l)+ &
             (rovera(l)-curr_edge_roa)/(1.-curr_edge_roa)*curr_edge
      endif
      currxj0(l)=curreq(l) !-YuP: added
      ! the target parallel current (moved here from efield.f90)
    end do
  endif ! efswtch.eq."method5"

  !YuP[2019-10-29] Added Renormalize currxj(ll) at n=0.
  if(efswtch == "method2" .or. efswtch == "method4")then
    if(n == 0 .and. totcrt(1) /= zero)then
      currxjtot=0.d0
      do ll=1,lrzmax
        currxjtot=currxjtot+darea(ll)*currxj(ll)
        !YuP[2019-10-29] Why cannot do it in sub.profiles:
        !At n=0 sub.profiles is called from sub.tdinitl
        !before tdrmshst, and then currxjtot remains 0.0,
        !and currxj becomes INF
      enddo
      do ll=1,lrzmax
        currxj(ll)=totcurtt/currxjtot*currxj(ll)
        !Note: totcurtt is set in sub.profiles (at n=0 or n>0)
        if (lserial) write(*,'(a,i4,3e12.3)') &
            'tdrmshst [n=0]: lr,elecfld,totcurtt,currxj', &
             ll,elecfld(ll),totcurtt,currxj(ll)
      enddo
      !Also note: tdrmshst is called twice from tdinitl,
      !so this renormalization will be done twice.
      !But at second call we will have currxjtot=totcurtt,
      !so no harm in that.
    endif ! n=0 !YuP[2019-10-29] done Renormalize currxj at n=0
  endif ! efswtch.eq."method2" .or. efswtch.eq."method4"

!.......................................................................

!     Set some quantities related to neoclassical radial transport
!     of first ion species:
!     tauii is inverse of nu_perp in NRL tables, evaluated at
!           thermal energy, E=1.5 Ti.
!     drr_gs is thermal Galeev and Sagdeev radial diffusion coeff,
!           per Miyamoto, Plasma Physics for Nuclear Fusion, Eq 8.24.
!     tau_neo=(r-radmin)**2/drr_gs, ~time to diffuse to edge
!              at local rate.
!     rhol and rhol_pol are the ion Larmor radius and pol Larmor radius.
!     The analogous  quantities are calculated for the maximum neutral
!         beam energy, taubi,drr_gs_b, tau_neo_b, rhol_b, rhol_pol_b,
!         assuming mass of first ions species, 80 keV NB energy.
!
!.......................................................................

  if (gamaset > zero) then !YuP[2019-07] changed .ne.zero to .gt.zero
    gamaset1=gamaset
  elseif(gamaset == zero)then !YuP[2019-07] changed to .eq.zero
    gamaset1=17. !But Coulomb logs in this case are computed internally
                 !based on Killen book, Eq.2.1.5
    !The problem here is that tdrmshst is called before cfpgamma,
    !where gama(kk,k) is set.
  else ! (gamaset.lt.zero)
     !suggested to use NRL definitions here !YuP[2019-07]
    gamaset1=17. !for now
  endif

  do l=1,lrzmax

    fmu=fmass(kionn)/proton
    beamengy=80.   !Assumed beam energy (keV)

    tauii(l)=1./(1.4e-7*bnumb(kionn)**2*reden(kelec,l)*zeff(l)* &
         gamaset1/(fmu**0.5*dsqrt(temp(kionn,l)*1.d3)* &
         1.5*temp(kionn,l)*1.d3))
    rhol(l)= vth(kionn,l)/ &
         (bnumb(kionn)*charge*bmod0(l)/(fmass(kionn)*clight))
    rhol_pol(l)=eps(l)**0.5*vth(kionn,l)/ &
         (bnumb(kionn)*charge*bthr0(l)/(fmass(kionn)*clight))
    drr_gs(l)=eps(l)**0.5*rhol_pol(l)**2/(tauii(l)*eps(l))
    tau_neo(l)=(rz(l)-rmn)**2/drr_gs(l)

!BH120519:  Small effect correction, checking with NRL Plasma Formulary
!         taubi(l)=1./(1.4e-7*bnumb(kionn)**2*reden(kelec,l)*zeff(l)*
!         taubi is perp collision time of fast ions on ions
    taubi(l)=1./(1.8e-7*bnumb(kionn)**2*reden(kelec,l)*zeff(l)* &
         gamaset1/(fmu**0.5*dsqrt(beamengy*1.d3)* &
         beamengy*1.d3))
    rhol_b(l)= dsqrt(2.*beamengy*ergtkev/fmass(kionn))/ &
         (bnumb(kionn)*charge*bmod0(l)/(fmass(kionn)*clight))
    rhol_pol_b(l)=eps(l)**0.5* &
         sqrt(2.*beamengy*ergtkev/fmass(kionn))/ &
         (bnumb(kionn)*charge*bthr0(l)/(fmass(kionn)*clight))
    drr_gs_b(l)=eps(l)**0.5*rhol_pol_b(l)**2/(taubi(l)*eps(l))
    tau_neo_b(l)=(rz(l)-rmn)**2/drr_gs_b(l)

  enddo

!
!.......................................................................
!     For use in iterative soln of Ampere-Faraday eqns.
!     compute drpmconz (distance between bin boundaries), and
!             dlpgpsii (integrated pol dist * (grad psi(l)/grad psi(1)))
!             dlpsii (poloidal distance integrated psi=B/B0)
!.......................................................................

  do ll=1,lrzmax

     ! Define the bin width around bin center #ll
     ![which is at R=rpconz(ll), having upper boundary at R=rpmconz(ll)]
    drpmconz(ll)=rpmconz(ll)-rpmconz(ll-1)
    !Note: rpmconz(0)=rmag, and  rpmconz(lrzmax)=rmaxcon
    !so that   drpmconz(1)= rpmconz(1)-Rmag
    ! and      drpmconz(lrzmax)= rmaxcon-rpmconz(lrzmax-1)

    dlpgpsii(ll)=zero
    do l=2,lorbit(ll)
      dlpgpsii(ll)=dlpgpsii(ll)+eqdell(l,ll)* &
           0.5*(eqbpol(l-1,ll)+eqbpol(l,ll))
    enddo
!AYP201124 eqbpol and eqdell and dlpgpsii can be zeroes, added logic to avoid
    if(dabs(eqbpol(1,ll)) < 1.d-177) then
      dlpgpsii(ll)=dlpgpsii(ll)/1.d-177
    else
      dlpgpsii(ll)=dlpgpsii(ll)/eqbpol(1,ll)
    endif

    dlpsii(ll)=zero
    ! This is the integral over dl_pol*Btor(pol.dist)/B0
    ! Constant at each ll surface:
    btor_r = dabs(fpsi(ll)) !This is Btor*R  ! YuP: abs() is ok?
    !SF[2026-12-27] dlpsii*drpmconz is used in ampfsoln as the
    !poloidal area between flux surfaces.  Distance between
    !surfaces is drpmconz only at the outboard midplane.  At other
    !points it is drpmconz*(R0*Bpol0)/(R*Bpol), from |grad(psi)|=
    !R*Bpol.  Factor (R0*Bpol0)/(R*Bpol) is now included; without
    !it the area was ~30% too small in elongated plasmas.
    rbpol0= solr(1,ll)*eqbpol(1,ll)
    do l=2,lorbit(ll)
      lm=l-1
      !YuP: setup the tor field:
!AYP201124 solr can be zero, added logic to avoid
      if(dabs(solr(l,ll)) < 1.d-177) then
        btor_l= btor_r/1.d-177
      else
        btor_l=  btor_r/solr(l,ll)  !== fpsiar/R at l
      endif
      if(dabs(solr(lm,ll)) < 1.d-177) then
        btor_lm= btor_r/1.d-177
      else
        btor_lm= btor_r/solr(lm,ll) !== fpsiar/R at l-1
      endif
      drfac_l= one
      drfac_lm=one
      if(rbpol0 > zero)then
        if(solr(l,ll)*eqbpol(l,ll) > zero) &
           drfac_l= rbpol0/(solr(l,ll)*eqbpol(l,ll))
        if(solr(lm,ll)*eqbpol(lm,ll) > zero) &
           drfac_lm=rbpol0/(solr(lm,ll)*eqbpol(lm,ll))
      endif
      dlpsii(ll)= dlpsii(ll) +eqdell(l,ll)*0.5* &
                  (btor_lm*drfac_lm + btor_l*drfac_l)
      !it uses dl_pol == eqdell(l,ll)
    enddo
!AYP201124 bmidplne can be zero, added logic to avoid
    if(dabs(bmidplne(ll)) < 1.d-177) then
      dlpsii(ll)= dlpsii(ll)/1.d-177
    else
      dlpsii(ll)=dlpsii(ll)/bmidplne(ll) ! Divided by B0 (equatorial)
    endif

  enddo ! ll

  ! YuP[2018-01-12] Added adjustment of dlpsii(1) and dlpgpsii(1)
  ! which are used in subr.ampfsoln().
  !
  ! Note that drpmconz(ll) is the bin width around surface#ll
  ! at the outboard midplane,
  ! drpmconz(ll)=rpmconz(ll)-rpmconz(ll-1)
  ! Or we can write: drpmconz(ll)= (Rp(ll+1)-Rp(ll-1))/2
  ! for ll= 2 : lrz-1
  ! where Rp(ll) is the R coord at radial bin center #ll.
  ! For ll=1, it is different:
  ! drpmconz(1)= rpmconz(1)-rpmconz(0) = 0.5(Rp(1)+Rp(2)) - Rmag
  ! i.e., it is the distance between magn.axis
  ! and the midpoint between 1st and 2nd surfaces.
  ! It may happen that the position of the 1st bin center,
  ! Rp(1)==rpconz(1),
  ! is NOT in the CENTER of the 1st bin.
  ! For the proper evaluation of the integral f(1)*dr(1)
  ! where dr(1) is the bin width, dr(1)==0.5(Rp(1)+Rp(2)) - Rmag,
  ! we need to evaluate function f(1) at the CENTER of the 1st bin.
  ! This is not important when f(r) is flat near r~0
  ! (r is minor radius)
  ! but it is important when f(r) is proportional to r, for example
  ! (such as the dlpsii(r) function).
  !
  ! Adjust dlpsii(1) to the CENTER of the first radial bin.
  ! The 1st bin has the left boundary at R=Rmag  (or r=0),
  ! and the right boundary at R= Rmag + drpmconz(1) = 0.5(Rp(1)+Rp(2))
  dlpsii(1)= ( (dlpsii(1)+dlpsii(2))*0.5 +0.d0 )*0.5
  ! At small flux surface (~circle), dlpsii is approximately 2pi*r,
  ! where r is the minor radius.
  ! In the above, it is assumed that this function is exacly 0
  ! at the magnetic axis, and it goes linearly at small r.

  ! Another adjustment is for dlpgpsii(1) -
  ! Interpolate values of dlpgpsii to the OUTER (upper) border
  ! of radial bin; For a bin#ll with center at rpconz(ll),
  ! the upper border is at  rpmconz(ll) .
  ! Reason: the cumulative integrals over dlpsii(r),
  ! effectively the integrals over r*dr,
  ! are done numerically as SUM(r(ll)*dr(ll)), ll=1:lll
  ! This method gives a larger value than exact value
  ! because of the last point -- r(lll)*dr(lll).
  ! It contains an extra 0.5*r(lll)*dr(lll) value,
  ! So the values of such integrals correspond to r(lll)+0.5*dr(lll)
  ! rather to r(lll).
  ! Further in calculations,
  ! the values of SUM(r(ll)*dr(ll)) are divided by
  ! dlpgpsii(l), effectively we have terms from
  ! SUM(r(ll)*dr(ll))/r, which should scale as (r^2/2)/r = r/2.
  ! But because the values of SUM(r(ll)*dr(ll)) correspond to
  ! r(lll)+0.5*dr(lll), we should also adjust the denominator
  ! to the same point (r --> r+0.5*dr), which is the upper boundary
  ! of the radial bin lll.
  do ll=1,lrzmax-1
    rrr= (rpmconz(ll)-rpconz(ll))/(rpconz(ll+1)-rpconz(ll))
    wk(ll)= dlpgpsii(ll) +(dlpgpsii(ll+1)-dlpgpsii(ll))*rrr
  enddo
  do ll=1,lrzmax-1
    dlpgpsii(ll)=wk(ll)
  enddo
  ! Note that the last point (ll=lrzmax) is omitted.
  ! Instead, we adjust the width of the last bin:
  ! Original: drpmconz(lrzmax)= rmaxcon-rpmconz(lrzmax-1)
  ! which sets it to half-width of the interior-cell width.
  ! (This adjustment is not very useful: gives a small bend in E(r)
  ! at the edge of r-grid).
  !
  ! The adjustments above give a small improvement in behavior
  ! of E near R=Rmag  (r~0).

  return
end subroutine tdrmshst

end module tdrmshst_mod
