module freyasou_mod
  use bcast_mod, only: bcast, ibcast
  use eqfpsi_mod, only: eqfpsi
  use error_m, only: run_error, txt, warn
  use frsmooth_mod, only: frsmooth
  use ownsurf_mod, only: own_diag
  use sourcpwr_mod, only: sourcpwr
  use tdnflxs_mod, only: tdnflxs
  use tdtoaray_mod, only: tdtoaray
  use urfb0_mod, only: luf_bin
  use zfreya_mod, only: random_my
  implicit none
  private
  public :: freyasou

contains

subroutine freyasou(qx,qy,qz,qr,vx,vy,vz,iqts,curdep, &
  bmsprd,multiply,multiplyn,ibstart)
  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use equil_m
  use freya_m
  use mpi_m
  use source_m
  use work_m
  integer :: iqts, multiplyn, ibstart
  real(dp) :: curdep, bmsprd
  integer :: i, ii, iless, imore, ipar, ipts, iter, j, jj, jpar, k, l, ll, ma, mpar, mran, &
      mrans
  real(dp) :: a, aa, apsi, bmag, bmag2, bmra, bpol_factor, bratio, bxcomp, bycomp, &
    bzcomp, bzero, cosp, cospitch, curnorm, dotprd, dpsidr, dpsidz, epsitst, err, &
    one_wcb, psb, psibrth, qmc, qmca, rbrth, rbrth2, rcon, rhox_gyro, rhoy_gyro, &
    rhoz_gyro, s, scal_s, scalfact, sinp, sum_s, sum_vphipl, terp2, tmdplne, twopi2, &
    vmag, vphi, vphip, vphiplas, vrp

  character(8) :: multiply,method

  real(dp) :: qx(*),qy(*),qz(*),qr(*),vx(*),vy(*),vz(*)
  integer :: llbrth(0:lrza)
  real(dp) :: curbrth(lrza)
  real(dp) :: d2vphipl(lrza),workk(3*lrza+1)

  real(dp), pointer :: ranvc(:)
  real(dp), pointer :: px(:)
  real(dp), pointer :: py(:)
  real(dp), pointer :: pz(:)
  integer, pointer :: lbrth(:)
  real(dp), pointer :: psipt(:)
  real(dp), pointer :: pr(:)
  real(dp), allocatable :: srck(:,:) ! source on one surface

!
!..................................................................
!
!     This routine computes the bounce averaged source suitable for
!     time advancement from the ion birth points as determined by the
!     NFREYA code as it exists in the transport code ONETWO. For the
!     moment the value of psi at which the particles are born is
!     assumed to be the same as the bounce average of psi. qx qy and
!     qz are the locations of birth in a cartesian system, and vx,vy and
!     and vz are the velocity coordinates.
!     kfrsou(ibstart+1) is the species index.
!
!..................................................................
!     psivalm(l) is the value of psi that delimits the EXACT OUTER EDGE
!     of flux volume l. The volume, area and incremental volume and
!     area arrays, vol, area, dvol and darea (functions of l) are
!     computed with this boundary in mind. Thus there is a PRECISE
!     correspondence between the volume between psival(l-1) and
!     psival(l) and dvol(l).
!..................................................................

  itab(1)=1
  itab(2)=0
  itab(3)=0
  method="meth1"

  twopi2=twopi*twopi

  k=kfrsou(ibstart)

  ! q/mc for source particles:
  qmc= charge*bnumb(k)/(fmass(k)*clight)
  qmca=abs(qmc)
  do l=1,lrz
    tr(l)=psimag-psivalm(l)
  end do
  tr(lrz)=psimag-psilim

!..................................................................
!     If variable multiply.ne."disabled" and multiplyn.ge.1,
!     we assume that each particle birth
!     point represents the mean value of a normally distributed
!     beamlet with standard deviation equal to beamsprd. If multiply
!     is "disabled" then the code goes with the actual NFREYA deposition
!     with no alterations.
!     In the case that multiply is activated, multiply particles are
!     born distributed as described above. Generate space for these new
!     particles and for the random number vector.
!..................................................................

  ma=multiplyn
  if (multiply == "disabled") ma=1
  ipts=iqts*ma
  mrans=ipts*3

  if (lserial) write(*,*)'freyasou: allocating ipts 6 times, ipts=',ipts
  allocate(px(ipts))
  call bcast(px,zero,SIZE(px))
  allocate(py(ipts))
  call bcast(py,zero,SIZE(py))
  allocate(pz(ipts))
  call bcast(pz,zero,SIZE(pz))
  allocate(lbrth(ipts))
  call ibcast(lbrth,0,SIZE(lbrth)) !-YuP: was 'zero', which is 0.d0
  allocate(psipt(ipts))
  call bcast(psipt,zero,SIZE(psipt))
  allocate(pr(ipts))
  call bcast(pr,zero,SIZE(pr))
  if (multiply /= "disabled") then
    allocate(ranvc(mrans))
    call bcast(ranvc,zero,SIZE(ranvc))

!..................................................................
!     Call random number generator - scale to obtain desired
!     standard deviation
!..................................................................

    call frnnoa(mrans,ranvc) !here: for multiply.ne."disabled"
    bmra=bmsprd*radmin
    call dscal(mrans,bmra,ranvc,1)

!..................................................................
!     Determine the birth points....
!..................................................................

    mpar=0
    mran=0
    do ipar=1,ipts
      jpar=(ipar-1)/multiplyn+1
      px(ipar)=qx(jpar)+ranvc((ipar-1)*3+1)
      py(ipar)=qy(jpar)+ranvc((ipar-1)*3+2)
      pz(ipar)=qz(jpar)+ranvc((ipar-1)*3+3)
    end do
  else
    do ipar=1,ipts
      px(ipar)=qx(ipar)
      py(ipar)=qy(ipar)
      pz(ipar)=qz(ipar)
    end do
  endif  !on multiply
  if (nso <= 0) call run_error('freyasou','a beam needs nso=1')
  allocate(srck(0:iy+1,0:jx+1))
  if (lserial) write(*,*)'freyasou: After allocate'

!..................................................................
!     Mark birth particles according to their birth flux surface bin.
!     lbrth(ipar) is the label of the relevant flux surface.
!..................................................................

  do ipar=1,ipts

    rbrth2= px(ipar)**2 +py(ipar)**2
    rbrth=sqrt(rbrth2)
    pr(ipar)=rbrth
    psibrth=terp2(rbrth,pz(ipar),nnr,er,nnz,ez,epsi,epsirr,epsizz, &
      epsirz,nnra,0,0)
    psipt(ipar)=psibrth
    apsi=psimag-psibrth
    if (psibrth < psilim) then  !i.e., outside LCFS
      lbrth(ipar)=0
    else
      lbrth(ipar)=luf_bin(apsi,tr(1),lrz)
    endif

    if(fr_gyrop == 'enabled')then ! YuP[03/13/2015]
       ! Note: fr_gyrop=fr_gyro through frnfreya call.
       ! Adjust coordinate from local position to g.c. position
       ! First, Determine components of B:
      dpsidr=terp2(rbrth,pz(ipar),nnr,er,nnz,ez,epsi,epsirr,epsizz, &
        epsirz,nnra,1,0)
      dpsidz=terp2(rbrth,pz(ipar),nnr,er,nnz,ez,epsi,epsirr,epsizz, &
        epsirz,nnra,0,1)
      call eqfpsi(psibrth,fpsi_,fppsi_)
      Bpol_factor=1.d0

      if(rbrth > 1.d-8)then !YuP[2018-01-24] Added,similar to do_100 below
        bxcomp=(-cursign*Bpol_factor*dpsidz*px(ipar)-bsign*fpsi_* &
           py(ipar))/rbrth2
        bycomp=(-cursign*Bpol_factor*dpsidz*py(ipar)+bsign*fpsi_* &
           px(ipar))/rbrth2
        bzcomp=+cursign*Bpol_factor*dpsidr/rbrth
      else ! in a mirror machine, can get to R=0
        cycle ! skip, for now
      endif

      if (multiply == "disabled") then
        jpar=ipar
      else
        jpar=(ipar-1)/multiplyn+1
      endif
      bmag2= bxcomp**2+bycomp**2+bzcomp**2 ! B^2
      !===> This part is to add gyro-correction
      !    (to find g.c. position from a local position of an ion)
      one_wcb= 1.d0/(qmc*bmag2) ! = 1/(omega_c*B)
      ! Components of rho_gyro are found
      ! from  rho_gyro= (1/omega_c)[v x B]/|B|
      rhox_gyro= one_wcb*(vy(jpar)*bzcomp - vz(jpar)*bycomp)
      rhoy_gyro= one_wcb*(vz(jpar)*bxcomp - vx(jpar)*bzcomp)
      rhoz_gyro= one_wcb*(vx(jpar)*bycomp - vy(jpar)*bxcomp)
      ! The vector rho_gyro is directed from ion position
      ! towards the gyro-center (for a positive charge q)
      !-> Gyro-radius correction:
      px(ipar)= px(ipar) +rhox_gyro ! Now px is at g.c.
      py(ipar)= py(ipar) +rhoy_gyro ! Now py is at g.c.
      pz(ipar)= pz(ipar) +rhoz_gyro ! Now pz is at g.c.
      ! Update other values. Now - at g.c. position:
      rbrth2= px(ipar)**2 +py(ipar)**2
      rbrth=sqrt(rbrth2)
      pr(ipar)=rbrth
      psibrth= terp2(rbrth,pz(ipar),nnr,er,nnz,ez,epsi, &
                     epsirr,epsizz,epsirz,nnra,0,0)
      psipt(ipar)=psibrth ! at g.c. now
      apsi=psimag-psibrth
      if (psibrth < psilim) then  !i.e., g.c. outside LCFS
         !Or maybe still use the actual particle position for lbrth?
        lbrth(ipar)=0
      else
        lbrth(ipar)=luf_bin(apsi,tr(1),lrz)
      endif
      ! Also, update gx,qy,qz - it will update xpts,ypts,zpts
      qx(ipar)=px(ipar)
      qy(ipar)=py(ipar)
      qz(ipar)=pz(ipar)  ! Need to check multiply.eq."enabled" case
    endif ! fr_gyro

  end do !ipar=1,ipts

!..................................................................
!     Subtract rotation velocity vphipl from the toroidal
!     velocity of the particles, if n.ge.nonvphi .and. n.lt.noffvphi.
!..................................................................

  if ((n+1) >= nonvphi .and. (n+1) < noffvphi) then
    if (multiply /= "disabled") call run_error('freyasou','rotation (nonvphi) needs '// &
      'multiply="disabled"')
    sum_vphipl= sum(abs(vphipl(1:lrz))) !YuP[2022-11-17] To verify
    if(sum_vphipl > 0.d0) then
      !YuP[2022-11-17] Added verification of vphipl - skip if no rotation
      i1p(1)=4
      i1p(2)=4
      itab(1)=1
      itab(2)=0
      itab(3)=0
      call  coeff1(lrzmax,equilpsp(1),vphipl,d2vphipl,i1p,1,workk)
      do ipar=1,ipts
        psibrth=psipt(ipar)
        !prevent possibility of unhealthy extrapolation
        if (psibrth < psilim) psibrth=psilim
        if(psibrth > (-equilpsp(1))) psibrth=-equilpsp(1)
        psibrth=-psibrth
        call terp1(lrzmax,equilpsp(1),vphipl,d2vphipl,psibrth, &
          1,tab,itab)
        if(rmag > 1.d-8)then
          vphiplas=tab(1)*(pr(ipar)/rmag) ! rmag=0 in mirror machine
          cosp=px(ipar)/pr(ipar)
          sinp=py(ipar)/pr(ipar)
          vphi=-sinp*vx(ipar)+cosp*vy(ipar)
          vphip=vphi-vphiplas
          vrp=cosp*vx(ipar)+sinp*vy(ipar)
          vx(ipar)=vrp*cosp-vphip*sinp
          vy(ipar)=vrp*sinp+vphip*cosp
        else
          cycle ! skip, for now
        endif
      end do ! ipar=1,ipts
    endif !(sum_vphipl.gt.0.d0) YuP[2022-11-17]skip if no rotation
  endif ! ((n+1).ge.nonvphi .and. (n+1).lt.noffvphi)

!.......................................................................
!BH110614:  Loop structure is changed.  Main loop is now over
!BH110614:  particles, and data is accumulated for each flux
!BH110614:  surface as advance through the particle (ipar) loop.
!
!xx     Begin loop over the flux surfaces: Recall that information
!xx     pertaining to individual flux surfaces (including S) is
!xx     stored on disk. This introduces some awkwardness in this
!xx     routine (such as the existence of do loop 60).
!.......................................................................

!.......................................................................
!     curnorm will be the integral over the source over velocity and
!     configuration space volume. To get the actual current, the
!     source arrays which are being computed below will have to
!     be divided by curnorm (giving total current=1.) and then
!     multiplied by curdep, curdep being the total number of
!     particles deposited per second in the plasma.
!     asor will (after rescaling at the end of the routine) have in it
!     the local current (part/sec) for the flux surface in question.
!.......................................................................

  curnorm=0.
  do ll=1,lrz
    call tdnflxs(ll) !-> get l_,lr_, etc.
    llbrth(ll)=0
    srck=zero

!..................................................................
!     Begin loop over the birth particles.
!     Determine the value of psi and R at birth
!..................................................................

    k=kfrsou(ibstart) ! already done at very beginning
    do ipar=1,ipts

      if (lbrth(ipar) /= ll) cycle
      llbrth(ll)=llbrth(ll)+1
      rbrth=pr(ipar)
      rbrth2= rbrth*rbrth
      psibrth=psipt(ipar)

!..................................................................
!     Determine the pitch angle (cos(theta)) at birth. Compute
!     B dot v / mag B/ mag v
!..................................................................

      dpsidr=terp2(rbrth,pz(ipar),nnr,er,nnz,ez,epsi,epsirr,epsizz, &
        epsirz,nnra,1,0)
      dpsidz=terp2(rbrth,pz(ipar),nnr,er,nnz,ez,epsi,epsirr,epsizz, &
        epsirz,nnra,0,1)

!..................................................................
!     Determine f(psi)
!..................................................................

      call eqfpsi(psibrth,fpsi_,fppsi_)

!..................................................................
!     Determine components of B.
!..................................................................
      if(rbrth > 1.d-8)then
!BHandYuP110715: Account for bsign/cursign

        bxcomp=(-cursign*dpsidz*px(ipar)-bsign*fpsi_*py(ipar))/rbrth2
        bycomp=(-cursign*dpsidz*py(ipar)+bsign*fpsi_*px(ipar))/rbrth2
        bzcomp=+cursign*dpsidr/rbrth
      else ! in a mirror machine, can get to R=0
        cycle ! skip, for now
      endif

!.......................................................................
!     Compute the dot product and the cosine
!     BH110614:  But, pitch angle is measure from B-field,
!     BH110614:  however, it is pos. in pos. tor. dirn, by convention.
!     BH110614:  In present NSTX study, bsign=-1., but get pos cospitch
!     BH110614:  for part with pos vphi.  Maybe ok, by logic needs
!     BH110614:  verifying.  Also, effect of cursign?
!.......................................................................

      if (multiply == "disabled") then
        jpar=ipar
      else
        jpar=(ipar-1)/multiplyn+1
      endif
      dotprd=bxcomp*vx(jpar)+bycomp*vy(jpar)+bzcomp*vz(jpar)
      vmag=sqrt(vx(jpar)**2+vy(jpar)**2+vz(jpar)**2)
      bmag2= bxcomp**2+bycomp**2+bzcomp**2 ! B^2
      bmag=sqrt(bmag2)
!BHandYuP110715: cospitch measured with vpar pos in pos vphi
!BHandYuP110715: (CCW dirn viewed from top).
      cospitch=bsign*dotprd/bmag/vmag ! local cos(pitch)

!..................................................................
!     Translate to midplane coordinates. This requires knowledge
!     of B-ratio = B(at birth)/B(at midplane). We require rcon,
!     the value of R at which the flux surface of birth pierces
!     the midplane.
!     Determine the first mesh point iless such the epsi(iless,nzc)
!     is less than psibrth (the epsi associated with the contour of
!     interest).
!     Two methods can be used; default 1-d splines (meth1)
!     Other method is probably much slower (meth2).
!..................................................................

      if (method == "meth2") then   !NOT TRUE, method hardwired.
        do i=imag+1,nnr
          if (epsi(i,nzc) < psibrth) then
            iless=i
            go to 111
          elseif (i == nnr) then
            call run_error('freyasou','the surface of a birth point is not on the mesh')
          endif
        end do
111     continue

!..................................................................
!     Do a Newton's iteration to find the R=rcon where the contour
!     intersects the Z=0. axis.
!..................................................................

        iter=0
        imore=iless-1
        rcon=er(iless)
        epsitst=epsi(iless,nzc)
115     continue
        dpsidr=terp2(rcon,zero,nnr,er,nnz,ez,epsi,epsirr,epsizz, &
          epsirz,nnra,1,0)
        a=(psibrth-epsitst)/dpsidr

!..................................................................
!     New value for rcon..
!..................................................................

        rcon=rcon+a
        epsitst=terp2(rcon,zero,nnr,er,nnz,ez,epsi,epsirr,epsizz, &
          epsirz,nnra,0,0)
        err=abs((psibrth-epsitst)/(epsi(imore,nzc)+epsi(iless,nzc)))
        if (err < 1.e-3) go to 120
        iter=iter+1
        if (iter > 5 .and. err > .01) call run_error('freyasou','no convergence for the '// &
          'surface of a birth point')
        if (iter > 5) go to 120
        go to 115
120     continue

!..................................................................
!     Determine B0, i.e., B at midplane
!..................................................................

        dpsidr=terp2(rcon,zero,nnr,er,nnz,ez,epsi,epsirr,epsizz, &
          epsirz,nnra,1,0)
        bzero=sqrt(fpsi_**2+dpsidr**2)/rcon

      elseif (method == "meth1") then   !TRUE

        psb=-psibrth
        call terp1(lrzmax,equilpsp(1),bmdplne,d2bmdpl,psb, &
          1,tab,itab)
        bzero=tab(1)

      endif

      bratio=bmag/bzero
!         bratio, physically, is .ge.1.  Due to inaccuracies, it can
!         numerically get .lt.1.
!         Allowing for some tolerance, these cases are adjusted.
      if (bratio < 1.) then
        if (bratio < 0.99) call warn('freyasou','B at a birth point of a beam ion is below the '// &
          'minimum on the surface: reset')
        bratio=1.0
      endif
      tmdplne=asin(sqrt((1.-cospitch**2)/bratio))
      if (cospitch < 0.) then
        tmdplne=pi-tmdplne
      endif

!..................................................................
!     Determine the indices of the midplane meshes to which the
!     velocity coordinates at the birth point transform.
!     i for theta, j for velocity.
!     Locate the flux surface to which this particle will be
!     assigned.
!..................................................................

      j=luf_bin(vmag/vnorm,xmidpt,jx)
      if (j > jx) cycle
      i=luf_bin(tmdplne,ymid(1,l_),iy)
      if (i > iy) then
        call run_error('freyasou','particle '//txt(ipar)//' is beyond the pitch angle mesh of '// &
          'surface '//txt(ll)//': '//txt(tmdplne)//' rad')
      endif

!..................................................................
!     Increment the source by the birth particle weight.
!     2. in denominator added because zmaxpsi(lr_), vptb are half orbit
!     quantities in CQL
!..................................................................

!VickieLynch060824 found this should be before do 100:          k=kfrsou
      aa=bmdplne(lr_)/(cynt2(i,l_)*cint2(j) &
        *dpsi(lr_)*twopi*vptb(i,lr_)*one_*symm)
      !YuP[03/27/2015] Changed 2.0->symm,
      !which is symm=2 in case of up-dn symmetrical equilibrium.
      !In this case,
      !for passing particles vptb*symm corresponds to the whole orbit;
      !for trapped: vptb*symm corresponds to half orbit (from tip to tip)

!..................................................................
!     Symmetrize in trapped region...
!..................................................................

      if (i >= itl_(l_) .and. i <= itu_(l_)) then   !trapped
        srck(i,j)=srck(i,j)+aa/2. ! ZOW
        ! Factor 1/2 because vptb for trapped - over 1/4 physical orbit
        !(in case of up-dn symmetrical equil)
        srck(iy+1-i,j)=srck(i,j)  ! ZOW
      else
        srck(i,j)=srck(i,j)+aa    ! ZOW
      endif
    end do ! ipar=1,ipts
!=========================================== Done LOOP IN PARTICLES

    s=0.
    do j=1,jx
      do i=1,iy
        s=s+srck(i,j)*cynt2(i,l_)*cint2(j)*vptb(i,lr_)
      end do
    end do

!..................................................................
!     asor(k,1,lr_) will temporarily hold the non-normalized current
!..................................................................

    asor(k,1,lr_)=s/zmaxpsi(lr_)*one_
    asorz(k,1,lr_)=asor(k,1,lr_)
    curnorm=curnorm+dvol(lr_)*asor(k,1,lr_)
    if (lown_) source(:,:,k,ll)=srck
    call tdtoaray
  end do !ll=1,lrz

!_pc      Using unix library libU77.a.
  deallocate(px)
  deallocate(py)
  deallocate(pz)
  deallocate(pr)
  deallocate(lbrth)
  deallocate(psipt)
  if (multiply /= "disabled") then
    deallocate(ranvc)
  endif
  call bcast(tr3(1),one,lrz)

!..................................................................
!     Smooth the source if input variable smooth .ge. .001
!..................................................................

  call frsmooth(k,curnorm)
  !SF[2026-12-29] Was a warning, and then a division by zero
  if(.not.(curnorm > 0.d0)) call run_error('freyasou','no beam particles in the plasma: '// &
    'curnorm='//txt(curnorm)//'. Check the beam geometry, energy and density')

!..................................................................
!     Compute the factor necessary to scale asor so that the source
!     current is equal to curdep (a quantity determined by NFREYA).
!     If frsmooth has been utilized, tr3 has been altered as has
!     curnorm.
!..................................................................

  scalfact=curdep/curnorm
  if (lroot) write(*,'(a,1p3e11.3)')' freyasou(580) scalfact,curdep,curnorm=', &
    scalfact,curdep,curnorm

!..................................................................
!     Scale all the sources (at each flux surface) by scalfact*tr3.
!     This forces the source current equal to curdep.
!..................................................................

  do ll=1,lrz
    call tdnflxs(ll)
    curbrth(ll)=dfloat(llbrth(ll))/dvol(lr_)*scalfact
    scal_s=scalfact*tr3(ll)
    if (lown_) source(:,:,k,ll)=source(:,:,k,ll)*scal_s
    asor(k,1,lr_)=asorz(k,1,lr_)*scalfact*tr3(ll)
    xlncur(k,lr_)=asor(k,1,lr_)*zmaxpsi(lr_)
    xlncurt(lr_)=xlncur(k,lr_)
    !YuP: note that asorz is NOT rescaled;
    ! but - it seems it is not used further?
    if (lown_) then ! this MPI rank has the source of surface ll
      call sourcpwr(k) !YuP[2020] Maybe no need to call here.
                       !It is also called later from achiefn-->sourcee
      sum_s=0.d0
      do jj=0,jx+1
        do ii=0,iy+1
          sum_s=sum_s+source(ii,jj,k,ll)
        enddo
      enddo
      write(*,'(a,i3,1pe12.4)') &
        'freyasou_end. lr,sum_ij(source)=',ll,sum_s
    endif ! lown_
    call tdtoaray
  end do !ll
  call own_diag(1,lrors) ! sorpw_nbi to all MPI ranks
  deallocate(srck)

  return
end subroutine freyasou
!======================================================================
!======================================================================

subroutine frnnoa(mrans,ranvc)
  use param_m, only: dp
  integer :: mrans
  integer :: i, j, k
  real(dp) :: a, rtkd12, seed
!     Generate a vector of mrans normal (0,1) pseudo-random numbers
!     using a method based on the central limit theorem
!     and power residue method.  Output becomes truly normal
!     as k (below) goes to infinity.
!     General formula for the deviate is
!     y=((sum of x(i),i=1,k)-k/2.)/sqrt(k/12.),
!     where x(i) are uniformally distributed on 0,1.
!     Method is borrowed through ibm.  They use k=12.
!
  real(dp) :: ranvc(mrans)

  seed=0.d0  ! I.E., continue RN sequence in RANDOM_my

!     drand() is a unix library function (see Absoft f77 manual).
!     drand(0) returns next real*8 random number of the
!     sequence.  The input parameter must be integer.
!     Presumably each realization of the
!     sequence is the same.  Rand(iflag.ne.0) could be
!     used to start a different sequence.

!BH060821:
!     random_number(harvest) is [0.,1.] r.n., an f90 intrinsic sub

!BH060821:  BUT, instead of random_number will use RANDOM_my,
!           which is from the GA portlib.f (see function in zfreya.f90)
  k=12
  rtkd12=1.0
  do i=1,mrans
    a=0.0
    do j=1,12

      a=a+RANDOM_my(seed)  !input should be real*8
    end do
    ranvc(i)=(a-0.5*k)/rtkd12
  end do
  return
end subroutine frnnoa

end module freyasou_mod
