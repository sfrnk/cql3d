module diaggnde_mod
  use bcast_mod, only: bcast
  use diagcfac_mod, only: diagcfac
  use diagdenz_mod, only: diagdenz
  use diaggnde2_mod, only: diaggnde2
  use error_m, only: run_error, txt
  use soucrit_mod, only: soucrit
  implicit none
  private
  public :: diaggnde

contains

subroutine diaggnde
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use dist_m
  use equil_m
  use impur_m
  use mpi_m
  use solver_m
  use source_m
  use work_m
  use param_m, only: dp
  integer :: i, j, k, kk, kstate
  real(dp) :: areaovol, cn, dens_kstate, en, faccur, factor, fgni, gn, gni, hn, hni, &
    psifct, s, sn, wpar_, wperp_, xq, zeff1, zfact
  save

!..................................................................
!     Main diagnostic routine; computes densities, currents,
!     energies, z=effective, J/P. Also redefies electron density
!     to maintain quasineutrality if necessary.
!..................................................................

!.......................................................................

  if (oldiag /= "enabled") then
!     use Legendre decomposition for computing the integrals
    call diaggnde2
    return
  endif

!..................................................................
!     Compute integrals for various moments
!     tam1 will contain midplane density moment
!     tam2 will contain field line (flux surface averaged) density
!     tam3 will contain parallel current density - at midplane.
!     tam4 related to parallel energy calc
!     tam5 reltaed to perpendicular energy calc
!..................................................................

  currmt(l_)=0.d0
  currmtp(l_)=0.d0

!     For cqlpmod.ne."enabled", default lmdpln_ will take on values
!       lrz:1 and successive calls (for given time step).  l_ also
!       takes on these values, so following if statement is satisfied
!       at each call diaggnde.
!     For cqlpmod.eq."enabled", lmpdpln_ will equal 1 at each call,
!       whereas l_ varies lrors:1, representing distance along B-field.
!       Only a single flux surface is examined, lrz=1, and lr_ is a
!       chosen integer.
  if (l_ == lmdpln_) then
    currt(lr_)=0.d0
    currtp(lr_)=0.d0
    curtor(lr_)=0.d0
    curpol(lr_)=0.d0
  endif
  do k=1,ngen
    call bcast(tam1,zero,jx)
    call bcast(tam2,zero,jx)
    call bcast(tam3,zero,jx)
    call bcast(tam4,zero,jx)
    call bcast(tam5,zero,jx)
    do j=1,jx
      do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
         !Note that for meshy="fixed_mu" iy_(l_) can be less than iy
             ! Only count particles that are NOT in the loss cone
             ! (gone array is set to -1 in the loss cone).
             ! Another option would be simply to remove particles
             ! in the loss cone, but tests show that the solution
             ! can become unstable in such case.
             ! So, keep f() non-zero in the loss cone,
             ! but do not add such f() to the integrals/sums over d3v.
        tam1(j)=tam1(j)+f(i,j,k,l_)*cynt2(i,l_)
        tam3(j)=tam3(j)+f(i,j,k,l_)*cynt2(i,l_)*coss(i,l_)
!     include vptb=|cos(th0)| * tau
        tam2(j)=tam2(j)+f(i,j,k,l_)*cynt2(i,l_)* &
          abs(coss(i,lmdpln_))*tau(i,lr_)
        tam4(j)=tam4(j)+f(i,j,k,l_)*cynt2(i,l_)* &
          abs(coss(i,lmdpln_))*tau(i,lr_)*(1.-sinn(i,l_)**2* &
          psiba(i,lr_))
!BH080502  Error:  only need one vptb= abs(coss)*tau factor
        tam5(j)=tam5(j)+f(i,j,k,l_)*cynt2(i,l_)* &
          abs(coss(i,lmdpln_))*tau(i,lr_)*(sinn(i,l_)**2* &
          psiba(i,lr_))
      end do ! i
    end do ! j

    denra(k,l_)=0.d0
    curra(k,l_)=0.d0
!-----------------------------
!   denra is the flux surface average runaway density.
!   curra is the flux surface area average parallel runaway current
!   density.
!   fdenra is fraction of density that is runaway.
!   fcurra is fraction of current due to runaway.
!-----------------------------
!
    gn=0.d0
    en=0.d0
    hn=0.d0
    sn=0.d0
    cn=0.d0
    wpar_=0.d0
    wperp_=0.d0

    do j=1,jx

!..................................................................
!     gn= midplane density
!..................................................................

      gn=gn+tam1(j)*cint2(j) !== n0 midplane density
      !except, may not be properly scaled yet, at t=0, because
      !distr.func. which is set in finit (for ZOW or HYBRID_FOW)
      !is not yet properly scaled. This is done further in this
      !subroutine.

!..................................................................
!     midplane current density
!     currv is integrand in velocity integral for parallel current,
!       at the midplane.
!     currvs contains partial sums of the currv, up to velocity x.
!     cn is the full integral.
!..................................................................

      currv(j,k,l_)=tam3(j)*x(j)*gammi(j)*cint2(j)*dxi(j)
      if (j == 1) then
        currvs(j,k)=dx(1)*currv(j,k,l_)
      else
        currvs(j,k)=currvs(j-1,k)+currv(j,k,l_)*dx(j)
      endif
      cn=cn+currv(j,k,l_)*dx(j)

!..................................................................
!     field line density (particles/cm**2)
!     Re eqsym: tam2 has tau factor, to be divided below by zmaxpsi.
!     tau is v*tau_B, and it's over 1/2 orbit if eqsym.ne.none
!..................................................................

     !Field-line density:
      hn=hn+tam2(j)*cint2(j) !actually 1/2 line-density if eqsym.ne.none

!..................................................................
!     Flux surface averaged energy (per particle)
!..................................................................

      sn=sn+tam2(j)*cint2(j)*tcsgm1(j)

!..................................................................
!     Midplane average energy per particle
!..................................................................

      en=en+tam1(j)*cint2(j)*tcsgm1(j)

!..................................................................
!     flux surface averaged parallel and perpendicular energy density
!     Re eqsym:  wpar_/wperp_ has psiba=int_over_l{dtau/bbpsi} factor
!......................................................................

      wpar_=wpar_+tam4(j)*cint2(j)*tcsgm1(j)
      wperp_=wperp_+tam5(j)*cint2(j)*tcsgm1(j)

    end do ! j
!-------------------

!     call routine to determine jxcrit (presently determined as
!       index for amin1(3.*clight,ucrit).
    call soucrit

    if (jxcrit(k,l_) >= jx) go to 50
    do j=jxcrit(k,l_),jx  !YuP[2021-04] (k,lr_) --> (k,l_)
      denra(k,l_)=denra(k,l_)+tam2(j)*cint2(j)
      curra(k,l_)=curra(k,l_)+currv(j,k,l_)*dx(j)
    enddo
50  continue

!..................................................................
!     Stop if the density is negative or NaN
!     Energies are in Kev or Kev/cm**3 (after multiplication by
!     fions)
!..................................................................
    !SF[2026-12-29] Written like this, NaN is also an error
    if (.not.(gn > 0.d0) .or. hn == 0.d0) call run_error('diaggnde','the density of species '// &
      txt(k)//' is not positive: '//txt(gn)//', line density '//txt(hn)// '. A shorter time '// &
      'step (dtr) or a finer mesh may help')
    fdenra(k,l_)=denra(k,l_)/hn
    if(cn /= 0.d0) fcurra(k,l_)=curra(k,l_)/cn
    energym(k,l_)=en/gn*fions(k)  ! at midplane
    enrgypa(k,ls_)=en/gn*fions(k) ! at midplane
    if (l_ == lmdpln_) then
      energy(k,lr_)=sn/hn*fions(k) ! FSA for ZOW only
      ! at n>0, this definition will be over-written by FOW/ZOW
      ! universal procedure: through reconstruction of local f(R,Z).
!BH180531:  Following wpar/wperp (diaggnde2 also) needs clarification..
      wpar(k,lr_)=wpar_*fions(k)/hn
      wperp(k,lr_)=wperp_*fions(k)/hn
    endif

!..................................................................
!     At timet=0. scale the
!     distribution function to desired initial density.
!     NOTE: The momentum mesh, x, extends from 0. to 1.  The maximum
!     actual value of momentum/rest mass  or speed is vnorm.
!     A non-normalized mesh would extend from 0. to vnorm.
!     The distribution function in the code, f, will thus differ
!     from the cgs f (f_cgs) by the following f/vnorm**3=f_cgs
!     In what follows we scale f so that its initial MIDPLANE
!     density is reden.
!     Thus if f is integrated out using the code normalized velocity
!     mesh the integral will be density reden at timet 0.
!..................................................................

    if (n == 0) then
      gni=1.d0/gn
      hni=0.d0
      if (l_ == lmdpln_) hni=1.d0/hn
      if (l_ == lmdpln_) hnis(k,lr_)=hni

!..................................................................
!     This assures the midplane density of reden for f
!..................................................................

      zfact=hni*zmaxpsi(lr_)*reden(k,lr_)
      if (cqlpmod == "enabled") zfact=gni*denpar(k,ls_)

      if (lroot) then
        if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
          if (cqlpmod == "enabled") then
            write(*,'(a,i4,3e12.4)') &
              'diaggnde_n=0 ls_, denpar, gn, sum_ij(gone)', &
                         ls_,denpar(k,ls_),gn, &
                         sum(gone(:,1:jx,k,lgone(lr_)))
             !Is gone() array used in CQLP? It is allocated for lrz=1
             !in case of CQLP
          else
            write(*,'(a,2i4,3e12.4)') &
              'diaggnde_n=0 k,lr_, reden, gn, sum_ij(gone)', &
                          k,lr_,reden(k,lr_),gn, &
                         sum(gone(:,1:jx,k,lgone(lr_)))
          endif
        endif
      endif

      if ( (nlrestrt /= "disabled") &
           .or. (fpld(1,1) == -1.0)) then
        continue
      else
        call dscal(iyjx2,zfact,f(0,0,k,l_),1)
        !where zfact=hni*zmaxpsi(lr_)*reden(k,lr_)
      endif

!..................................................................
!     xlndn is the field line density (particles/cm**2)
!     xlndn/zmaxpsi(lr_) will equal the flux surface averaged (volume
!     averaged) density.
!..................................................................

      if (l_ == lmdpln_) then
        xlndn(k,lr_)=reden(k,lr_)*zmaxpsi(lr_) !n=0: an approximation
        wpar(k,lr_)=wpar_*fions(k)/hn
        wperp(k,lr_)=wperp_*fions(k)/hn
      endif

!..................................................................
!     currm(k,l_) in CQLP, it is the non-explicitly s-dependent parallel current
!       density, for each general species k.
!     In CQL3D, this is equal to the current density at the outer
!        midplane due to each general species k.
!     note:
!     current(z)=currm(k,l_)*bbpsi(z,lr_)
!     currm(k,lmdpln_)=parallel current at outer midplane
!
!     curr is the flux surface toroidal-area-averaged current density.
!     To wit: curr*dA=the total number of particles/sec passing through
!     an area element associated with the cross sectional area of the
!     flux surface in question. Once again curr and currm are
!     PARALLEL current.  (In non-tokamak situations, it will make
!     more sense to consider Toroidal current times toroidal area.)
!..................................................................

      faccur=reden(k,lr_)*hni*zmaxpsi(lr_)*vnorm*bnumb(k)*charge
      if (cqlpmod == "enabled") faccur=denpar(k,ls_)*vnorm* &
        bnumb(k)*charge*gni
      currm(k,l_)=faccur*cn
      curra(k,l_)=faccur*curra(k,l_)

!..................................................................
!     psifct will contain the factor needed to modify midplane current
!     to flux surface (toroidal-area-)averaged current.
!     Thus,
!       Avg curr = int{d(tor area) * parallel_curr density}/
!                  int{d(tor area)}
!       parallel_curr=parallel_cur_at_min_B_pt * (B/min_B)
!       gives
!      Avg curr = <B/(min_B * R)>/<1/R>, where < >= FSAvg.
!
!..................................................................

!..................................................................
!     old bug next
!     psifct=radmaj/(radmaj**2-rovera(lr_)**2*radmin**2)**.5
!     for eqmod=disabled: psifct=sqrt((1+eps)/(1-eps))
!..................................................................

      psifct=psiovr(lr_)/onovrp(1,lr_)
      if (l_ == lmdpln_) then
        curr(k,lr_)=currm(k,l_)*psifct
        curra(k,l_)=curra(k,l_)*psifct
        denra(k,l_)=one_*denra(k,l_)/zmaxpsi(lr_)
      endif

      fgni=faccur*psifct  !/3.e+9 YuP[2021-03-23] removed 1/3.e9
      !Why is currv converted to A/cm2 here, at n=0, but not at n>0?
      !Leaving this conversion to pltendn and pltends,
      !where currv is plotted
      if (cqlpmod == "enabled") fgni=faccur !/3.e+9 YuP[2021-03-23]
      call dscal(jx,fgni,currv(1,k,l_),1) !Here: at n=0
      call dscal(jx,fgni,currvs(1,k),1)   !Here: at n=0
      !YuP[2021-03-23] :
      !Note that currvs() does not have l_ index,
      !so it should be recomputed for each given l_, from currv(),
      !in pltendn and pltends (the only two places where it is used)

!..................................................................
!     Standard, non-initialization time step (n.ne.0) logic follows..
!..................................................................

    else                                  ! n.ne.0
      faccur=one_*vnorm*bnumb(k)*charge
      psifct=psiovr(lr_)/onovrp(1,lr_)

!..................................................................
!     xlndn(k,lr_) is the field line density
!     reden(k,lr_) is the flux averaged density
!     denpar(k,ls_) is the local in s density
!
!     currm(k,l_) is the local in s current (s:along the magnetic field)
!       (For CQL3D, l_=lmdpln_, this is current density at midplane.
!        For CQLP, l_=lmdpln_=1, is current density at the midplane.)
!     currmtp(l_) sums currm(k,l_) over general species k, including
!                the general local s=0 electron contribution.
!     currmt(l_) is the local s=0 sum of parallel curr. den.
!                over the ionic gen. species,
!                i.e., currmtp(l_) minus any electron general species.
!                contribution .
!     curr(k,lr_) is flux surface (area-)average current
!                density at l_=lmdpln_.
!     currtp(lr_) is sum over general species k of curr(k,lr_)
!     currt(lr_) is sum or flux surface (toroidal-area-)average
!                parallel curr. den. over the ionic gen. species,
!                i.e., currmtp(l_) minus any electron general species.
!                contribution.
!..................................................................

      fgni=faccur*psifct  !Here: n>0
      if (cqlpmod == "enabled") fgni=faccur  !Here: n>0
      !YuP[2021-03-23] Corrected fgni factor for CQLP [i.e., no psifct]
      !Now currm(k,l_) and currvs(jx,k) are same.
!         Scaling units of currv to be statamps/cm**2*vnorm,
!                          currvs to be statamps/cm**2
      !Leaving conversion to A/cm^2 to pltendn and pltends,
      !where currv is plotted
      call dscal(jx,fgni,currv(1,k,l_),1)  !Here: n>0
      call dscal(jx,fgni,currvs(1,k),1)    !Here: n>0
      currm(k,l_)=faccur*cn                !Here: n>0
      curra(k,l_)=faccur*curra(k,l_)
      currmtp(l_)=currmtp(l_)+currm(k,l_)
      if(cqlpmod == "enabled")then !YuP[2021-03-03] Added if()
      !YuP: denpar and enrgypa are only applicable for CQLP
        denpar(k,ls_)=one_*gn
        if (sbdry == "periodic")then !YuP/was .and. transp.eq."enabled") then
          !YuP: For sbdry="periodic", we could always set this
          !(i.e., transp or no transp, should not matter):
          if (ls_ == 1) then
            denpar(k,lsmax+1)=denpar(k,1)
            enrgypa(k,lsmax+1)=enrgypa(k,1)
          else if (ls_ == lsmax) then
            denpar(k,0)=denpar(k,lsmax)
            enrgypa(k,0)=enrgypa(k,lsmax)
          endif
        endif
      endif !cqlpmod.eq."enabled"
      if (l_ == lmdpln_) then
        curr(k,lr_)=currm(k,l_)*psifct
        curra(k,l_)=curra(k,l_)*psifct
        currtp(lr_)=currtp(lr_)+curr(k,lr_)
        xlndn(k,lr_)=one_*hn
        reden(k,lr_)=one_*hn/zmaxpsi(lr_)
        denra(k,l_)=one_*denra(k,l_)/zmaxpsi(lr_)
      endif

    endif  ! n.eq.0/else

!..................................................................
!     Breaking parallel current densities down into toroidal
!     and poloidal contributions (Amps/cm**2):
!     curtor(lr_) is parallel current density vector dotted into
!                  toroidal direction, evaluated at outer eq. plane.
!     curpol(lr_) is parallel current density vector dotted into
!                  poloidal direction, evaluated at outer eq. plane.
!..................................................................

    curtor(lr_)=curtor(lr_)+(fpsi(lr_)/rpcon(lr_))/ &
         bmidplne(lr_)*currm(k,l_)/3.e9
    curpol(lr_)=curpol(lr_)+bthr0(lr_)/ &
         bmidplne(lr_)*currm(k,l_)/3.e9

  end do

!..................................................................
!     Above end of do loop over general (time advanced) species
!     Below subtract electron general species electron current
!     contribution to currt(lr_), currmt(l_).
!..................................................................

  if (kelecg > 0) then
    if (l_ == lmdpln_) currt(lr_)=currtp(lr_)-curr(kelecg,lr_)
    currmt(l_)=currmtp(l_)-currm(kelecg,l_)
  else
    if (l_ == lmdpln_) currt(lr_)=currtp(lr_)
    currmt(l_)=currmtp(l_)
  endif

!.......................................................................
!     following variables depend only on midplane values,
!     i.e. are strictly radial quantities
!.......................................................................

  if (l_ == lmdpln_) then

!..................................................................
!     Compute current drive efficiency; Amps/watt
!     bdre(lr_) - ions only;   bdrep(lr_) - ions and electrons (kelecg.ne.
!     sorpwt(lr_) is the total source power (RF+NBI for urf and fr module
!..................................................................

    sorpwt(lr_)=0.d0
    do kk=1,ngen
      sorpwt(lr_)=sorpwt(lr_)+sorpw_rf(kk,lr_)+sorpw_nbi(kk,lr_) !-YuP
    end do

!..................................................................
!     lrzmax.gt.0 flags a multi-flux surface (CQL3D) run.
!     Define dA/DV
!..................................................................

    if (lrzmax > 1.and.n > 0) then
      areaovol=darea(lr_)/dvol(lr_)
    else
      if (eqmod == "enabled") then
        areaovol=1.d0/twopi*onovrp(1,lr_)
      else
        areaovol=1.d0/twopi/radmaj
      endif
    endif

!..................................................................
!     sorpwt(lr_) is the combined nbi and rf power (from urf module)
!..................................................................

    if (n > 0) then
      if (sorpwt(lr_) >= 1.e-25) then
        bdre(lr_)=areaovol*currt(lr_)/(sorpwt(lr_)*3.e9)
        bdrep(lr_)=areaovol*currtp(lr_)/(sorpwt(lr_)*3.e9)
      else
        bdre(lr_)=0.d0
        bdrep(lr_)=0.d0
      endif
    endif

!.......................................................................
!     Compute Z-effective
!.......................................................................
    if(cqlpmod /= "enabled")then !YuP[2021-02]
      zeff(lr_)=0.d0 !Notice: full grid here, same as for reden()
      zeff4(lr_)=0.d0 !Yup[2014-05-27] Initialize to 0.
    else ! (cqlpmod.eq."enabled")
      zeff(ls_)=0.d0 !Notice: full grid here, same as for denpar()
      zeff4(ls_)=0.d0
    endif
    zeff1=0.d0
    xq=0.d0
    if (izeff == "backgrnd") then ! based on all ions (gen+maxw)
      do k=1,ntotal
        if (k == kelecg .or. k == kelecm) cycle
        !SF[2026-12-27] Skip Maxwellian copy of a general species;
        !it was counted twice.
        if (kg_copy(k) /= 0) cycle
        xq=xq+1
        if(cqlpmod /= "enabled")then !YuP[2021-02]
          zeff(lr_)=zeff(lr_)+bnumb(k)**2*reden(k,lr_)
          zeff4(lr_)=bnumb(k)**4*reden(k,lr_)+zeff4(lr_)
          zeff1=zeff1+bnumb(k)*reden(k,lr_)
        else ! (cqlpmod.eq."enabled")
          zeff(ls_)=zeff(ls_)+bnumb(k)**2*denpar(k,ls_)
          zeff4(ls_)=bnumb(k)**4*denpar(k,ls_)+zeff4(ls_)
          zeff1=zeff1+bnumb(k)*denpar(k,ls_)
        endif
      end do
      if(nstates > 0)then !YuP[2020-06-22] Changed the above logic to this.
        ! If no suitable impurity is present
        ! (example: imp_type is set to 0 in cqlinput),
        ! then nstates remains 0 ==> Effectively, no impurities.
        ! This logic is more general.
        ! Add ions from impurities, all charge states
        do kstate=1,nstates ! Now additional ions from impur.source.
          dens_kstate=dens_imp(kstate,lr_)
          xq=xq+1
          zeff(lr_)= zeff(lr_) +dens_kstate*bnumb_imp(kstate)**2
          zeff4(lr_)=zeff4(lr_)+dens_kstate*bnumb_imp(kstate)**4
          zeff1=     zeff1     +dens_kstate*bnumb_imp(kstate)
        enddo ! kstate
      endif ! nstates.gt.0

    elseif (izeff == "ion") then ! based on maxw. ions only
      do kk=1,nionm ![2025-10] If no Maxw.ions then zeff-->0
        k=kionm(kk)
        xq=xq+1
        if(cqlpmod /= "enabled")then !YuP[2021-02]
          zeff(lr_)=zeff(lr_)+bnumb(k)**2*reden(k,lr_)
          zeff4(lr_)=bnumb(k)**4*reden(k,lr_)+zeff4(lr_)
          zeff1=zeff1+bnumb(k)*reden(k,lr_)
        else ! (cqlpmod.eq."enabled")
          zeff(ls_)=zeff(ls_)+bnumb(k)**2*denpar(k,ls_)
          zeff4(ls_)=bnumb(k)**4*denpar(k,ls_)+zeff4(ls_)
          zeff1=zeff1+bnumb(k)*denpar(k,ls_)
        endif
      enddo
      if(zeff1 == 0.d0)then ![2025-10] If no Maxw.ions then zeff=0
        call run_error('diaggnde','no ions for zeff with izeff="'//trim(izeff)// &
          '". Without Maxwellian ions use another izeff')
      endif

    else
      call run_error('diaggnde','izeff="'//trim(izeff)//'" is not an option')
    endif

    if(cqlpmod /= "enabled")then !YuP[2021-02]
      zeff4(lr_)=zeff4(lr_)/xq
      zeff(lr_)=zeff(lr_)/zeff1
    else ! (cqlpmod.eq."enabled")
      zeff4(ls_)=zeff4(ls_)/xq
      zeff(ls_)=zeff(ls_)/zeff1
    endif

    if (lroot) write(*,'(a,2i4,1pe12.4)') &
         'diaggnde: n,lr,zeff(lr)=', n, l_, zeff(lr_)

!.......................................................................
!     end of strictly radial dependent variables
!.......................................................................

  endif  !l_.eq.lmdpln_

!.......................................................................
!     Compute the analytic (Cordey-Start) electron current degradation
!     factor for NBI type calculations. This assumes that electrons
!     are not a general species. If they are, the electron contribution
!     was computed above.
!.......................................................................

  if (kelecg == 0.and. eleccomp == "enabled") then
    if(cqlpmod /= "enabled")then !YuP[2021-02]
      factor=diagcfac(eps(lr_),zeff(lr_))
    else ! (cqlpmod.eq."enabled")
      factor=diagcfac(eps(lr_),zeff(ls_))
    endif
    if (l_ == lmdpln_) currtp(lr_)=currt(lr_)*factor
    currmtp(l_)=currmt(l_)*factor
  endif

  if (l_ /= lmdpln_) go to 99

!..................................................................
!     Compute J/P which includes ion and electron currents
!..................................................................

  if (sorpwt(lr_) >= 1.e-25) then
    bdrep(lr_)=areaovol*currtp(lr_)/(sorpwt(lr_)*3.e9)
  else
    bdrep(lr_)=0.d0
  endif

!..................................................................
!     Redefine electron density to maintain quasineutrality.
!..................................................................

  s=0.d0
  if (kelecm == 0 .or. kelecg /= 0) goto 72 ! skip "redefine"
     !No Maxwellian electrons -> skip,
     !electrons are general species -> skip
     ![YuP: however, what if we have D_general+e_general,
     ! and colmodl=3, which means e_maxwell is present ?]
  if (qsineut /= "disabled") then
    if (qsineut == "maxwel") goto 71 !Use Maxw.ions only.
    !For  qsineut.eq."enabled"  use ALL ions, including general ions
    do k=1,ngen
      s=s+xlndn(k,lr_)*zmaxpsii(lr_)*bnumb(k)
    end do
71  do k=ngen+1,ntotal !Maxw.ions only
      if (k == kelecm) cycle !Skip e_maxw
      s=s+reden(k,lr_)*bnumb(k)
    end do
    reden(kelecm,lr_)=s
    locquas="disabled" ! To avoid certain steps in subr.diagdenz
  endif ! qsineut.ne."disabled"
72 continue

!..................................................................
!     determine density as a function of poloidal angle.
!..................................................................
  call diagdenz

99 continue ! if (l_ .ne. lmdpln_)  handle
!
!     Save copy of pitch angle integrated f in tem5
!
  call bcast(tem5,zero,jx)
  if(cqlpmod /= "enabled")then !YuP[2021-02] added option for CQLP
    do j=1,jx
      do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
         !Note that for meshy="fixed_mu" iy_(l_) can be less than iy
        tem5(j)=tem5(j)+f(i,j,1,l_)*cynt2(i,l_)*cint2(j)* &
             vptb(i,lr_)/zmaxpsi(lr_)
      enddo
    enddo
  else ! (cqlpmod.eq."enabled") !YuP[2021-02] added option for CQLP
    do j=1,jx
      do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
         !Note that for meshy="fixed_mu" iy_(l_) can be less than iy
        tem5(j)=tem5(j)+f(i,j,1,l_)*cynt2(i,l_)*cint2(j)
      enddo
    enddo
  endif

  return
end subroutine diaggnde

end module diaggnde_mod
