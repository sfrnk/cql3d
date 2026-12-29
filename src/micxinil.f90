module micxinil_mod
  use bcast_mod, only: bcast
  use error_m, only: run_error, txt, warn
  use psifp_mod, only: psiinv
  use tdinlegw_mod, only: tdinlegw

  implicit none
  private
  public :: micxinil, micxtab

contains

subroutine micxtab
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use equil_m
  use fpcoef_m
  use solver_m
  use work_m
  use mpi_m
  use param_m, only: dp
  integer :: i, iq, j, k, l, m
  real(dp) :: fac, one6
!..................................................................
!     This routine computes various constants and constant arrays.
!     These include arrays employed for integration in velocity
!     space both at the midplane and at various points along particle
!     orbits. Many are used in the routines used to compute the
!     collisional coefficients, cfp*****
!..................................................................

!..................................................................
!     Define the relativistic correction gamma and related functions
!..................................................................
  do j=1,jx
    gamma(j)=sqrt(1.+xsq(j)*cnorm2i)
    gamsqr(j)=gamma(j)**2
    gamcub(j)=gamma(j)**3
    gammi(j)=1./gamma(j)
    gamm2i(j)=gammi(j)**2
    if(xsq(j)*cnorm2i < 1.e-8 .or. relativ == "disabled") then
      gamm1(j)=.5*xsq(j)/cnorm2
    else
      gamm1(j)=gamma(j)-1.
    endif
    tcsgm1(j)=2.*cnorm2*gamm1(j)
    uoc(j)=x(j)/cnorm
    ! For plots only:
    !YuP[2018-01-08] added 2nd index (k).
    !Can be several general ion species.
    do k=1,ngen
      enerkev(j,k)=gamm1(j)*fmass(k)*clite2/ergtkev
    enddo
  end do
!
  if(relativ == "fully") then
    if (lserial) write(*,*)'cnorm=',cnorm
    one6 = 1.d0/6.d0
    do j=1,jx
      alphan(j,-1)=x(j)/cnorm
      gamman(j,1)=gamma(j)
      gamman(j,-1)=gammi(j) !-YuP-> added: needed at line 374 cfpcoefr
      if(xsq(j)*cnorm2i < 1.e-8) then
        asnha(j)= alphan(j,-1)*(1.d0 - one6*alphan(j,-1)**2) !-YuP-> higher accuracy
      else
        asnha(j)=log(alphan(j,-1)+sqrt(alphan(j,-1)**2+1.))
      endif
    end do
    do i=-2,mx+2
      do j=2,jx
        gamman(j,i)=gamman(j,1)**i
        alphan(j,i)=alphan(j,-1)**(-i)  !BH080327, Needs checking?
      end do
      if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
        if (lserial) write(*,*)'i,alphan(1:4,i)',i,(alphan(j,i),j=1,4)
      endif
    end do
  endif

!..................................................................
!     compute various coefficients used in subroutine cfpcoefc
!..................................................................
  do m=0,mx
    fac=(4.*pi)/(2*m+1)
    cog(m,1)=fac/(2*m+3)
    cog(m,2)=fac/(2*m-1)
    cog(m,3)=(m+2)*cog(m,1)
    cog(m,4)=(m+1)*cog(m,1)
    cog(m,5)=m*cog(m,2)
    cog(m,6)=(m-1)*cog(m,2)
    cog(m,7)=(m+1)*cog(m,3)
    cog(m,8)=(m-1)*cog(m,5)
    cog(m,9)=m*cog(m,7)
    cog(m,10)=(m+3)*cog(m,7)
    cog(m,11)=(m-2)*cog(m,8)
    cog(m,12)=(m+1)*cog(m,8)
    cog(m,13)=fac*m
    cog(m,14)=fac*(m+1)
    cog(m,15)=fac
  end do
  do m=0,mx
    ix1(m)=1-m
    ix2(m)=2+m
    ix3(m)=3-m
    ix4(m)=4+m
    ix5(m)=2+m
    ix6(m)=1-m
    ix7(m)=m
    ix8(m)=-1-m
  end do
  do iq=-5-mx,4+mx
    do j=2,jx
      xm(j,iq)=(x(j)*gammi(j))**iq
    end do
  end do
!..................................................................
!     compute various coefficients used in subroutine cfpcoefc
!..................................................................
  fctrl(0)=1.
!BH_YP090809   do 131 l=1,mx+2
  do l=1,2*mx+2
    fctrl(l)=fctrl(l-1)*dfloat(l)
  end do
!BH_YP090809      do 132 l=0,mx+2
!BH_YP090809        do 133 m=0,l
!BH_YP090809          choose(l,m)=fctrl(l)/(fctrl(m)*fctrl(l-m))
!BH_YP090809 133    continue
!BH_YP090809 132  continue
  do l=0,2*mx+2
    do m=0,mx+2
      choose(l,m)=zero
    enddo
  enddo
  do l=0,2*mx+2
    do m=0,l
      if (m <= mx+2) choose(l,m)=fctrl(l)/(fctrl(m)*fctrl(l-m))
    end do
  end do

  do k=1,ntotal
    do i=1,ntotal
      satioz2(i,k)=(bnumb(i)/bnumb(k))**2
      satiom(i,k)=fmass(i)/fmass(k)
    end do
  end do
  do j=1,jx-1
    ifp(j)=j+1
  end do
  ifp(jx)=jx
  do i=1,iymax
    iota(i)=i
    ident(i)=1 ! integer
  end do

!......................................................................
!     Number of points for the bounce times: tem1,tem2 have iy*jx
!......................................................................
  l=iy*jx
  if (taunew == "enabled") l=(l-1)/min(25,iy)
  if (nstps > l) then
    nstps=l
    call warn('micxtab','nstps is larger than the arrays: reduced to '//txt(nstps))
  endif
end subroutine micxtab

subroutine micxinil
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use equil_m
  use fpcoef_m
  use solver_m
  use work_m
  use mpi_m
  use param_m, only: dp
  use threads_m
  integer :: i, ii, iif, iii, iitl, iitu, iiy, iiyh, ilcqlp, ill, ilundsc, ilzhfs, &
    iupdown, l, lll, lss, m
  real(dp) :: su, zt
  real(dp) :: tom1(0:mmxp1), tom2(0:mmxp1), tom3(0:mmxp1)
  real(dp), allocatable :: tanz(:,:), dpcosz(:,:,:)
!..................................................................
!     Arrays for the integration in velocity space at the midplane and
!     at points along the particle orbits, for surface l_. Tables which
!     do not depend on the surface are in micxtab. Several threads can
!     call this for different surfaces.
!..................................................................

!......................................................................
!     compute cosines and related quantities off the midplane
!     recall iyh index of the theta mesh point closest to pi/2 and
!     less than pi/2. There is no mesh point at pi/2.
!
!     CQL3D:
!     cosz(i,l,lr_) is the cosine of the pitch angle that a particle
!     will have at orbit point z(l,lr_) if its midplane pitch angle is
!     y(i,l_)
!     CQLP: (define orbit dependent arrays, only once l_=1)
!     cosz(i,l,lr_) is the cosine at orbit point z(l,lr_)
!
!     z(l,lr) covers half-pol turn, eqsym.ne."none"; else, full-turn.
!......................................................................

!     (assumes lrz=1 when cqlpmod=enabled)
  if (cqlpmod == "enabled" .and. l_ /= lrors) go to 999

!     ss, ssy, ssyy, tot are kept for the surfaces of this MPI rank. For
!     the others lss is scratch space of this thread.
  lss=lbound(ss,4)+ithread()-1
  if (lown_) lss=lr_
  allocate(tanz(iy,lz),dpcosz(iy,lz,0:mmx))
  tanz=zero
  dpcosz=zero

!.......................................................................
!     loop over lz
!.......................................................................

  do l=1,lz
!     test if l in lsindx(i) => ilcqlp=1
    ilcqlp=0
    if (cqlpmod == "enabled" .and. ls == lz) ilcqlp=1
    if (cqlpmod == "enabled" .and. ls < lz) then
      do ill=1,ls
        if (lsindx(ill) == l) then
          ilcqlp=1
          go to 212
        endif
      end do
212   continue
      if (ilcqlp == 1 .and. ill /= indxls(l)) call run_error('micxinil','lsindx and indxls '// &
        '(CQLP) do not agree at l='//txt(l))
    endif

    iiy=iy
    iiyh=iyh
    iitl=itl
    iitu=itu
    if (cqlpmod == "enabled") then
      if (ilcqlp == 1) then
        iiyh=iyh_(indxls(l))
        iiy=iy_(indxls(l))
        iitl=itl_(indxls(l))
        iitu=itu_(indxls(l))
      else
        iiyh=iyh_(1)
        iiy=iy_(1)
        iitl=itl_(1)
        iitu=itu_(1)
      endif
    endif

!       Following, down to imax, also OK for eqsym.eq."none"
    if (ilcqlp == 0) then
      do i=1,iiyh
        cosz(i,l,lr_)= 1. - bbpsi(l,lr_)*(sinn(i,lmdpln_)**2)
        if(cosz(i,l,lr_) <= 1.e-11)  cosz(i,l,lr_)=em90
        cosz(i,l,lr_)=sqrt(cosz(i,l,lr_))
      end do
    else  ! On ilcqlp
      do i=1,iiyh
        cosz(i,l,lr_)=coss(i,indxls(l))
      end do
    endif
    do i=1,iiyh
      iii=iiy+1-i
      cosz(iii,l,lr_)=-cosz(i,l,lr_)
    end do
!......................................................................
!     imax(l,lr_) is the highest i such that a particle with a midplane
!     pitch angle y(i,lmdpln_) attains and passes z(l,lr_) before turning.
!     Exception: imax(lz,lr_)=itl, i.e., particle only attains z(lz,lr_).
!                Reset below, after end of l-loop.
!......................................................................

    imax(l,lr_)=1
    if (ilcqlp == 0) then
      do i=2,iyh_(lmdpln_)
        if (cosz(i,l,lr_) <= 1.e-10) go to 170
      end do
      imax(l,lr_)=iyh_(lmdpln_)
      go to 180
170   imax(l,lr_)=i-1
180   continue
    else
      imax(l,lr_)=iiyh
    endif

!..................................................................
!     sinz and tanz are defined analogously to cosz (above)
!..................................................................
    if (ilcqlp == 0) then
      do i=1,iiy
        if(i <= imax(l,lr_)) then
          sinz(i,l,lr_)=sqrt(1.-cosz(i,l,lr_)**2)
        else
          sinz(i,l,lr_)=one
        endif
        tanz(i,l)=sinz(i,l,lr_)/cosz(i,l,lr_)
      end do
    else
      do i=1,iiy
        sinz(i,l,lr_)=sinn(i,indxls(l))
        tanz(i,l)=sinz(i,l,lr_)/cosz(i,l,lr_)
      end do
    endif
!..................................................................
!     tot is a tangent ratio (related to batot(i,lr_) computed
!     in subroutine bavgmax)
!..................................................................
    su=1./sqrt(bbpsi(l,lr_))
    do i=1,iiy
      iif=0
      if (eqsym == "none") then
        if ((l == 1).or.(l == lz).or.(i == 1).or.(i == iiy)) iif=1
      else
        if ((l == 1).or.(i == 1).or.(i == iiy)) iif=1
      endif
      if (iif == 1) then
        tot(i,l,lss)=su
      else
        tot(i,l,lss)=tann(i,lmdpln_)/tanz(i,l)
      endif
    end do
    sinz(1,l,lr_)=0.
    tanz(1,l)=0.
    do i=1,iiyh
      iii=iiy+1-i
      sinz(iii,l,lr_)=sinz(i,l,lr_)
      tanz(iii,l)=-tanz(i,l)
      tot(iii,l,lss)=tot(i,l,lss)
    end do

    lll=l  !break point for gdb

!     end of loop over lz
  end do

  if (cqlpmod /= "enabled") imax(lz_bmax(lr_),lr_)=iitl

!..................................................................
!     compute legendre polynomials and their derivatives along
!     orbits which pierce the midplane at y(i,lmdpln_).
!..................................................................

!     Need ss and pm for dpcosz, which is needed by dcofleg for
!     soft xray and fusion rate modules, up to order mmx (ainalloc).
  call bcast(ss(1,1,0,lss),zero,iymax*lz*(mmxp1+1))
  call bcast(ssy(1,1,0,lss),zero,iymax*lz*mxp1)
  call bcast(ssyy(1,1,0,lss),zero,iymax*lz*mxp1)
  !YuP[2021-03-11] iy->iymax in the above few lines

  do l=1,lz
!     test if l in lsindx(i) => ilcqlp=1
    ilcqlp=0
    if (cqlpmod == "enabled" .and. ls == lz) ilcqlp=1
    if (cqlpmod == "enabled" .and. ls < lz) then
      do ill=1,ls
        if (lsindx(ill) == l) then
          ilcqlp=1
          go to 272
        endif
      end do
272   continue
    endif

    iiy=iy
    iiyh=iyh
    iitl=itl
    iitu=itu
    if (cqlpmod == "enabled") then
      if (ilcqlp == 1) then
        iiyh=iyh_(indxls(l))
        iiy=iy_(indxls(l)) !CQLP: iiy can be different at different l
        iitl=itl_(indxls(l))
        iitu=itu_(indxls(l))
      else
        iiyh=iyh_(1)
        iiy=iy_(1)
        iitl=itl_(1)
        iitu=itu_(1)
      endif
    endif
    do ii=0,1
      do iii=1,imax(l,lr_)
        i=ii*iii-(iiy+1-iii)*(ii-1) ! i=iiy+1-iii or i=iii
        tom1(0)=1.
        tom2(0)=0.
        tom3(0)=0.
        pm(0,l_)=1.
        tom1(1)=cosz(i,l,lr_)  !Evidently P_1(cos_theta)
        tom2(1)=1.
        tom3(1)=0.
        pm(1,l_)=0.
        if (mmx == 0) go to 230
        do m=2,mmxp1
          tom1(m)=((2*m-1)*cosz(i,l,lr_)*tom1(m-1)-(m-1)*tom1(m-2)) &
            /m  ! P_m(cos_theta), using recursion formula
          tom2(m)=(2*m-1)*tom1(m-1)+tom2(m-2)
          tom3(m)=(2*m-1)*tom2(m-1)+tom3(m-2)
          pm(m,l_)=-(m-1)*pm(m-2,l_)/m
        end do
230     continue
!..................................................................
!     ss(i,l,m) is the m'th order Legendre Polynomial evaluated
!     at z(l,lr_) for a particle with pitch angle y(i,l_) at the midplane.
!     ssy, etc are derivatives of the above.
!..................................................................
        do m=0,mmxp1
          ss(i,l,m,lss)=tom1(m)
        end do
        do m=0,mx
          ssy(i,l,m,lss)=-tom2(m)*sinz(i,l,lr_)
          ssyy(i,l,m,lss)=-tom2(m)*cosz(i,l,lr_)+sinz(i,l,lr_)**2 &
            *tom3(m)
        end do
      end do
    end do
  end do

!.......................................................................
!     Compute weights used in cfpleg to compute the Legendre coefficients
!.......................................................................

  do l=1,lz
!     test if l in lsindx(i) => ilcqlp=1
    ilcqlp=0
    if (cqlpmod == "enabled" .and. ls == lz) ilcqlp=1
    if (cqlpmod == "enabled" .and. ls < lz) then
      do ill=1,ls
        if (lsindx(ill) == l) then
          ilcqlp=1
          go to 3602
        endif
      end do
3602  continue
      if (ilcqlp == 1 .and. ill /= indxls(l)) call run_error('micxinil','lsindx and indxls '// &
        '(CQLP) do not agree at l='//txt(l))
    endif

    iiy=iy
    iiyh=iyh
    iitl=itl
    iitu=itu
    if (cqlpmod == "enabled") then
      if (ilcqlp == 1) then
        iiyh=iyh_(indxls(l))
        iiy=iy_(indxls(l))
        iitl=itl_(indxls(l))
        iitu=itu_(indxls(l))
      else
        iiyh=iyh_(1)
        iiy=iy_(1)
        iitl=itl_(1)
        iitu=itu_(1)
      endif
    endif

!..................................................................
!     dpcosz(i,l,m) is a theta integration coefficient for summing
!     Legendre integrals at z(l,lr_). It contains the contribution
!     between i and i+1. For i=imax, it integrates between imax and
!     the turning-point (at theta_pol=pi/2).
!     Note that dcofleg will then defines the weights between i-1/2
!     and i+1/2. Thus dcofleg(imax) includes [imax-1/2,turning-point]
!..................................................................
!
    do i=1,imax(l,lr_)
      dpcosz(i,l,0)=cosz(i+1,l,lr_)-cosz(i,l,lr_)
      if (mmx == 0) cycle
      do m=1,mmx
        dpcosz(i,l,m)=ss(i+1,l,m+1,lss)-ss(i,l,m+1,lss) &
          +ss(i,l,m-1,lss)-ss(i+1,l,m-1,lss)
        dpcosz(i,l,m)=dpcosz(i,l,m)/(2.*m+1)
      end do
    end do

!     imax:
    dpcosz(imax(l,lr_),l,0)=-cosz(imax(l,lr_),l,lr_)
    if (mmx == 0) go to 291
    do m=1,mmx
      dpcosz(imax(l,lr_),l,m)= &
        ( pm(m+1,l_)-ss(imax(l,lr_),l,m+1,lss)+ &
        ss(imax(l,lr_),l,m-1,lss)-pm(m-1,l_) ) / (2.*m+1)
    end do
291 continue

    do m=0,mmx
      zt=-1.
      if (m/2*2 == m) zt=1.
      do i=1,imax(l,lr_)
!     !!! changed to ii=iiy-i+1 instead to iiy-i, thus dpcosz(ii), ii>iyh
!     has the contribution between ii-1 and ii. In this way, dpcosz(iyh+1)
!     is also correctly defined.
        ii=iiy-i+1
        dpcosz(ii,l,m)=zt*dpcosz(i,l,m)
      end do
    end do

!.......................................................................
!     Constructs weights needed for a Gauss-Lagrangian type integration
!     for computing the Legendre coefficients
!.......................................................................

    if (ilcqlp == 1) then
      ilundsc=indxls(l)
      call tdinlegw(l,lrindx(ilundsc),indxlr(lrindx(ilundsc)), &
        ilundsc,dpcosz)
    else if (cqlpmod /= "enabled") then
      call tdinlegw(l,lr_,indxlr_,l_,dpcosz)
    else
      ilundsc=indxls(l)
      call tdinlegw(l,lrindx(ilundsc),indxlr(lrindx(ilundsc)),1,dpcosz)
    endif

  end do

!BH110330:  Doesn't look like waa and wbb are used for anything?
  call dscal(lz*mxp1,-one,waa(1,0,lr_),1)
  call dscal(lz*mxp1,-one,wbb(1,0,lr_),1)

!......................................................................
!     lmax(i,l_) is the highest l such a particle with midplane
!     pitch angle y(i,l_) attains and passes z(l,l_).
!     Exception: lmax(itl,l_)=lz_bmax(lr_), although particle attains
!                but does not pass z(lz,l_).
!                taunew.ne."enabled", lmax(itl,l_) reset in
!                micgnbnd, called from baviorbto: elsewise,
!                lmax(itl,l_) is set here to lz_bmax(lr_).
!     NOTE for eqsym.eq."none": Don't symmetrize lmax about pi/2,
!                               instead use lmax(i>iyh) for lower
!                               half of flux surface.
!......................................................................

  if (eqsym /= "none") then
    ilzhfs=lz
  else  !  i.e., non-up-down symmetric case
    ilzhfs=lz_bmax(lr_)
  endif

  do i=1,iyh_(lmdpln_)
    if (cqlpmod /= "enabled") then

      do l=1,ilzhfs
        if (abs(cosz(i,l,lr_)) <= 1.e-10) go to 380
      end do
      lmax(i,lr_)=ilzhfs
      go to 390
!         trapped particle at z < z(l):
380   lmax(i,lr_)=l-1
390   continue
      if (eqsym == "none") then  ! Non-symm: Do lower half
        do l=lz,ilzhfs+1,-1
          if (abs(cosz(i,l,lr_)) <= 1.e-10) go to 381
        enddo
        go to 391
381     lmax(iy+1-i,lr_)=l+1    ! Note: l+1 at lower bpsi
391     continue
      else
        lmax(iy+1-i,lr_)=lmax(i,lr_)
      endif

    else ! (cqlpmod.eq."enabled")
      do l=2,lz
        if (i > imax(l,lr_)) go to 393
      end do
393   lmax(i,lr_)=l-1
      lmax(iy_(lmdpln_)+1-i,lr_)=lmax(i,lr_)
    endif
  end do

  if (taunew == "enabled") then
    lmax(itl,lr_)=lz_bmax(lr_)
    lmax(itu,lr_)=lz_bmax(lr_)
  endif

!.......................................................................
!     zboun(i,lr_) is the pt along an orbit at which a trapped particle
!     bounces. Passing particles are assigned z_bmax(lr_)+1.e-10
!     (z_bmax(lr_)-1.e-10 if eqsym.eq."none" and i.gt.iyh).
!
!     taunew.eq."disabled:
!     Particles at the pass-trap boundary are temporarily
!     assigned zstar. See subroutine baviorbt.  zstar presently
!     only used in baviorbto, and micgmbnd which is called
!     from baviorbto.  zboun(itl,lr_) is only used in
!     baviorbto, then reset to zmax(lr_)+1.e-10.
!
!     For eqsym.eq."none": Don't symmetrize zboun about pi/2, rather,
!                          use zboun(i>iyh) for lower FS region.
!                          The bounce pt is in terms of the z-mesh, and
!                          has value > z_bmax(lr_) in the lower region.
!.......................................................................

  do i=1,iyh_(lmdpln_)

!       default: transiting  and tp=bndry particles
    zboun(i,lr_)=z_bmax(lr_)+1.e-10
    if (eqsym /= "none") then
      zboun(iy_(lmdpln_)+1-i,lr_)=zboun(i,lr_)
    else
      zboun(iy_(lmdpln_)+1-i,lr_)=z_bmax(lr_)-1.e-10
    endif

    if (i <= itl_(lmdpln_)) cycle
    iupdown=+1  ! Indicates upper half-FS
    zboun(i,lr_)=psiinv(1./sinn(i,lmdpln_)**2,iupdown)
    if (eqsym /= "none") then
      zboun(iy_(lmdpln_)+1-i,lr_)=zboun(i,lr_)
    else
      iupdown=-1
      zboun(iy_(lmdpln_)+1-i,lr_)= &
                            psiinv(1./sinn(i,lmdpln_)**2,iupdown)
    endif
  end do

  if (taunew /= "enabled") then
    zstar=zboun(itl_(lmdpln_)+2,lr_)+.7*(zboun(itl_(lmdpln_)+1,lr_) &
         -zboun(itl_(lmdpln_)+2,lr_))
    zboun(itl_(lmdpln_),lr_)=zstar
    zboun(itu_(lmdpln_),lr_)=zstar
    do l=1,lz
      if (zboun(itl_(lmdpln_),lr_) <= z(l,lr_)) go to 697
    end do
697 continue
    lmax(itl_(lmdpln_),lr_)=l-1
    lmax(itu_(lmdpln_),lr_)=l-1
  endif

!......................................................................
!     thtab(l,lr_) is the pitch angle at the midplane that a particle
!     must have to bounce at z(l,lr_).
!     Allow for a "little" waver of bbpsi to values less than 1.
!......................................................................
  do l=1,lz
    if (bbpsi(l,lr_) < 1.) then
      thtab(l,lr_)=pi/2.
    else
      thtab(l,lr_)=acos(sqrt(1.-1./bbpsi(l,lr_)))
    endif
  end do
!......................................................................
!     zmaxpsi(lr_) is a normalization coefficient used to determine
!     the average density/cc from the orbit integrated density (/cm**2).
!     psidz(lr_) is another orbit integral required to determine some
!     types of averages.
!     r0drdz(lr_) is used with elecflag='parallel'.
!     Note: zmaxpsi, psidz, r0drdz  only computed on lrindx() mesh pnts.
!
!     Note: These quantities will be ~2x as big, for eqsym.eq."none".
!......................................................................
  zmaxpsi(lr_)=0.
  psidz(lr_)=0.
  r0drdz(lr_)=0.
  do l=1,lz
    zmaxpsi(lr_)=zmaxpsi(lr_)+dz(l,lr_)/bbpsi(l,lr_)
    psidz(lr_)=psidz(lr_)+dz(l,lr_)*bbpsi(l,lr_)
    r0drdz(lr_)=r0drdz(lr_)+dz(l,lr_)*rmag/solrz(l,lr_)
  end do
  zmaxpsii(lr_)=1.0/zmaxpsi(lr_)
999 continue

  return
end subroutine micxinil

end module micxinil_mod
