!
!

!
!..................................................................
!     ONETWO DIVERGENCE
!     THE CALLING SEQUENCE TO FREYA IS ALTERED. CIVIC WILL ONLY ALLOW
!     61 ELEMENTS IN CALLING SEQUENCE. THEREFORE THE COMMUNICATION WILL
!     BE THROUGH FRCOMM
!..................................................................

subroutine freya(ipts,mi,mj,codeid,rin,rmax,zax,zmin,zmax, &
                 kbsp,ibstart)
  use param_m
  use fr_input_m
  use fr_m
  use mpi_m
  implicit none
  integer :: mi, mj, kbsp, ibstart
  integer :: i, iaxis, ib, ibion_ib, ic, ie, ier, ii, ipar, ipass, iskip, isourc, &
    izone, izp, j, kk, kmax, kmin, l, maxp, mb, mim1, mjm1, mlost, ncalls, newpar, &
    norb, npar, nparx, nrpat, nshine_nub, nzpat
  real(dp) :: angmtm, beff, bntot, bptorx, csgn, deps, dnemax, dnemin, dr, dri, drin, &
    drini, drot, droti, drpat, drutp, drutpi, dtemax, dtemin, dummy, dz, dzemax, &
    dzemin, dzi, dzpat, ebev, ebx, elong, pabs_nub, pinj_nub, pio180, pzone, &
    random_my, rpos, rzone, smax, volume, vplane, vrad, vtroid, vx0, vy0, vz0, wid, &
    x0, xloss1, xloss2, xnorm, xpos, y0, ypos, z0, zetai, zpos
  save
  integer, intent(out) :: ipts
!---------------------------------------------------------------------
!
!     this subroutine calculates the particle and energy sources
!     due to neutral beam injection.
!
!  *** TEST DATA NEEDED !SF[2026-12-27] The example cqlinput_nstx_freya
!     needs the equilibrium file g128742.00335, which is not available.
!     It was only run with the equilibrium of another NSTX shot, so its
!     results have not been compared with anything.
!     To do: ask B.Harvey and Yu.Petrov for this file, and for results
!     of that run.  Regression test 5 does use FREYA.
!
!---------------------------------------------------------------------
!     BH130329:  Adding capability to read a set of birth point files
!                from NUBEAM, to compare with results from freya
!                calculation.
!                New input variables in frsetup namelist are:
!                read_birth_pts="enabled", for use of this capability
!                birth_pts_files=input nbirth_pts_files filenames into
!                               the namelist, in the order which they
!                               will be used in cql3d. character*256.
!                               Max list length=24.  default='notset'
!                nbirth_pts_files=number of birth point files.
!                nbirth_pts= should be same as in all the NUBEAM files
!
!                A single beam is assumed, with up to three beam energy
!                components.
!
!                The shine through, and total power is read from the
!                files. nbirth_points is checked.  Power and shine
!                through numbers may vary from file to file.
!
!
!---------------------------------------------------------------------
!     the input quantities to freya are:
!
!     mb              Number of neutral beam injectors (.le.kb)
!     anglev(ib)      Vertical angle (degrees) between optical axis
!       and horizontal plane; a positive value indicates
!       particles move upward
!     angleh(ib)      Horizontal angle (degrees) between optical axis and
!       vertical plane passing through pivot point and
!       toroidal axis; a zero value denotes perpendicular
!       injection, while a positive value indicates par-
!       ticles move in the co-current direction
!     nsourc          Number of sources per beamline.
!       If 1, source is centered on beamline axis.
!       If nsourc=2, distinguish between the beamline
!       axis and the source centerline (optical axis).
!       The two sources are assumed to be mirror images
!       through the beamline axis.
!       In either case, the exit grid plane is perpendicula
!       to the beamline axis, and contains the source
!       exit grid center(s).
!       If nsourc=2, the alignment of the sources w.r.t.
!       the beamline axis is specified through bhofset,
!       bvofset, and bleni (described further below).
!     bvofset(ib)     Vertical offset from beamline axis to center
!       of each source (cm; used only for nsourc=2)
!     bhofset(ib)     Horizontal offset from beamline axis to center
!       of each source (cm; used only for nsourc=2)
!     bleni(ib)       Length along source centerline (source optical axis)
!       source to intersection point with the beamline axis
!     sfrac1(ib)      Fraction of source current per beamline coming
!       from upper source (used only for nsourc=2)
!     bcur(ib)        Total current (a) in ion beam (used only if bptor
!       is zero)
!     bptor(ib)       Total power (w) through aperture into torus; when
!       nonzero, bptor takes precedence over bcur
!     bshape(ib)      Beam shape
!     'circ' : circular
!     'rect' : rectangular
!     bheigh(ib)      Height of source (cm)
!     bwidth(ib)      Width of source (cm); diameter for
!       circular source.
!     bhfoc(ib)       Horizontal focal length of source (cm)
!     bvfoc(ib)       Vertical focal length of source (cm)
!     bhdiv(ib)       Horizontal divergence of source (degrees)
!     bvdiv(ib)       Vertical divergence of source (degrees)
!     ebkev(ib)       Maximum particle energy in source (keV)
!     fbcur(ie,ib)    Fraction of current at energy ebkeV/ie
!     iborb           Flag for modeling orbit effects on beam-
!       generated fast ions
!       1, model orbit effects
!       0, do not model orbit effects
!       [BH170808: More choices in onetwo, now]
!     npart           Number of particles followed into plasma
!       (suggest 10000)
!     npskip          Ratio of number of particles followed into plasma
!       to number of source particles (suggest 1)
!     naptr           Total number of aperatures encountered by a particle
!       as is moves from the source into the plasma chamber
!       Maximum is specified by parameter nap (=10).
!       First set of aperatures encountered by the particle
!       are assumed centered on the source axis, and subseq
!       aperatures are centered on the beamline axis; the
!       distinction is made through ashape.
!     ashape(iap,ib)  Aperture shape.
!       Prefix 's-' indicates source axis centered.
!       Prefix 'b-' indicates beamline axis centered.
!       's-circ'          'b-circ'
!       's-rect'          'b-rect'
!       's-vert'          'b-vert'
!       's-horiz'         'b-horiz'
!       'b-d3d'
!       (circ=circular aperature, rect=rectagular,
!     vert=limits vertical height of source particles,
!     horiz=limits horizontal height of source particles,
!     d3d= special DIII-D polygonal aperature)
!     'circ' : circular
!     'rect' : rectangular
!     aheigh(iap,ib)  Height of aperture (cm)
!     awidth(iap,ib)  Width of aperture (cm); diameter for circular
!       aperture
!     alen(iap,ib)    Length from source to aperature for 's-type' aperatur
!       and from exit grid plane along beamline axis for
!       'b-type' aperatures.
!     blenp(ib)       Distance along beamline axis from source exit
!       plane to the fiducial "pivot" point.
!     rpivot(ib)      Radial position of pivot (cm)
!     zpivot(ib)      Axial position of pivot (cm)
!     atw(k)          atomic mass of ion species k=1:nion=nprim+nimp
!     codeid          flux surface geometry
!       "onedee"      : elliptical
!       anything else : nonelliptical
!     elong           elongation (height/width) of elliptical
!       cross-section plasma
!     ibion           ion index of beam species
!     mf              number of flux zones
!     mi              number of radial mesh points for nonelliptical
!       plasma
!     mj              number of axial mesh points for nonelliptical
!       plasma
!     nion            number of ion species = nprim+nimp
!     norb            flag controlling output of orbit information
!       >0, write out extensive orbit information
!       to unit norb
!       0, omit output of orbit information
!       <0, write out abbreviated orbit information
!       to unit iabs(norb)
!     pinsid(i)       poloidal magnetic flux (G-cm2) along horizontal
!       chord inside and through the magnetic axis vs.
!       a uniform mesh in major radius; pinsid is needed
!       only if iborb=1
!     potsid(i)       poloidal magnetic flux (G-cm2) along horizontal
!       chord outside and through the magnetic axis vs.
!     a uniform mesh in major radius; potsid(1) and
!       potsid(mf) are needed if codeid.ne.'onedee';
!       the entire potsid array is needed if iborb=1
!     psi(i,j)        poloidal magnetic flux (G-cm2) at mesh point i,j
!       (needed only if codid.ne.'onedee')
!     psivol(i)       volume (cm3) of flux zone i; depending upon
!       whether codeid.eq.'onedee' or not, psivol is
!       chosen such that either r or sqrt(psi-psiax)
!       varies a constant amount from one flux surface
!       to the next
!     rinsid(i)       major radius (cm) along horizontal chord inside
!       and through the magnetic axis vs. a uniform mesh
!       in sqrt(psi-psiax); rinsid is needed only if
!     rotsid(i)       major radius (cm) along horizontal chord outside
!       and through the magnetic axis vs. a uniform mesh
!     in sqrt(psi-psiax); rotsid(1) and rotsid(mf) are
!       needed if codeid.eq.'onedee'; the entire rotsid
!       array is needed if iborb=1
!     r(i)            maj radius mesh point i for nonelliptical plasma (cm)
!     rin             major radius of inside of vacuum vessel (cm)
!     rmax            maximum radial position of plasma (cm)
!     rpivot(ib)      radial position of pivot point (cm)
!     sfrac1(ib)      fraction of source current per beamline coming
!       from upper source (used only for nsourc=2)
!     sofset(ib)      vertical offset from optical axis to center
!       of each source (cm; used only for nsourc=2)
!     ONETWO DIVERGENCE: use w instead of z
!     w(j)            axial mesh point j for nonelliptical plasma (cm)
!     zax             axial position of magnetic axis (cm) for
!       elliptical plasma
!     zmin            minimum axial position of plasma (cm)
!     zmax            maximum axial position of plasma (cm)
!     zpivot(ib)      axial position of pivot point (cm)
!     zne(i)          electron density in zone i (cm-3)
!     zni(i,k)        density of ion species k in zone i (cm-3)
!     zte(i)          electron temperature in zone i (kev)
!     zzi(i,k)        charge number of ion species k in zone i
!YuP: in zfreya.f:
!          zni(mfm1,nion) - local density of nion-th ion species
!                           (cm**-3)
!          zzi(mfm1,nion) - local average charge state of nion-th ion
!                           species
!          Z_eff(i=1,...mfm1) array is stored in zzi(i,nion+1)
!     ONETWO DIVERGENCE
!     zeffctv(i)      z-effective (used with iexcit=-1)
!     iexcit       switch that controls the following
!     ONETWO DIVERGENCE
!     iexcit=-1 uses Stearn's average cross sections:otw. like =0
!     iexcit = 0   (default mode) normal freya run
!     iexcit = 1   use hexnb instead of crsecs to get cross sections
!       but neglect presence of excited sates in beam
!     iexcit = 2   use hexnb with excited beam states allowed.
!     inubpat     switch controlling 2-d beam deposition calculation
!       0, (default) bypass 2-d deposition
!       1, determine beam deposition on standard (r,w) grid
!       and output deposition of 3rd excited state
!       components to file 'beamdep'
!       2, same as inubpat=1, except bin deposition on
!       modified (r,w) grid whose dimensions are given by
!       'npat' (see below).
!       note:  if inubpat.gt.0, iexcit must be set equal to 2.
!       this will automatically be checked, iexcit rese
!       (if needed), and a message output to the crt.
!     npat        modified (r,w) dimension array for optional use if
!       inubpat.gt.0, containing:
!       npat(1)=number of new 'r' elements
!       npat(2)=number of new 'w' elements
!       default:  npat(1)=mi, npat(2)=mj
!
!     the output quantities are:
!
!     bion(ie,ib)     intensity of ion beam (particles/s)
!                     [BH: evidently out of the ion source, before
!                      neutralization]
!     bneut(ie,ib)    intensity of neutral beam (particles/s)
!                     [BH: Coming out of the neutralizer,
!                      a fraction of bion]
!     bpow(ie,ib)     beam power to aperture (w)
!     ebeam(ie,ib)    particle energy (kev)
!     fap(ie,ib)      fraction of beam stopped by aperture
!     fwall(ie,ib)    fraction of beam incident on wall (shinethrough)
!     forb(ie,ib)     fraction of beam lost on orbits
!     ftrapfi(i,ie,ib)fraction of trapped fast ions in each zone
!     fb11(ie,ib)     fraction of ions passing and axis-encircling
!     fb10(ie,ib)     fraction of ions passing and not encircling
!     fb01(ie,ib)     fraction of ions trapped and axis-encircling
!     fb00(ie,ib)     fraction of ions trapped and not encircling
!     fber(ie,ib)     fraction of ions trapped for which error was detec
!     hibrz(i,ie,ib)  normalized hot ion birth rate
!     hdepz(i,ie,ib)  normalized hot ion deposition rate
!     ipts            number of birth points to be plotted
        !YuP[2022] Actually, not only for plotting; ipts is used in
!     xpts(ii)          x coordinate of birth point
!     ypts(ii)          y coordinate of birth point
!     zpts(ii)          w coordinate of birth point
!     vx(ii)          x component of birth velocity
!     vy(ii)          y component of birth velocity
!     vz(ii)          w component of birth velocity
!     wb11(ie,ib)     orbit width of fb11 ions (cm)
!     wb10(ie,ib)     orbit width of fb10 ions (cm)
!     wb01(ie,ib)     orbit width of fb01 ions (cm)
!     wb00(ie,ib)     orbit width of fb00 ions (cm)
!     zetaz(i,ie,ib)  average pitch angle cosine of deposited hot ions
!     angmpz(i,ie,ib) toroidal angular momentum density deposition rate.
!       (i.e. ang. momtm. deposited in shell per second /volume of she
!       angmpz contains only the toroidal component of ang momentum.
!---------------------------------------------------------------------
!     ONETWO DIVERGENCE

!     Automatic arrays for local dynamic mem, for case where NUBEAM
!     particle birth point list is used. nbirth_pts from frcomm.h
  real(dp), allocatable :: x_nub(:),y_nub(:),z_nub(:)
  real(dp), allocatable :: vx_nub(:),vy_nub(:),vz_nub(:)
  real(dp), allocatable :: v_nub(:),en_nub(:)
  integer, allocatable :: ie_nub(:)  !energy cmpt,=1, 2, or 3
  character(128) :: filenm
  real(dp), dimension(3) :: en_avg_cmpts_nub,pabs_cmpts_nub
  integer, dimension(3) :: nbirth_cmpts_nub
  real(dp), dimension(3) :: birth_rate_cmpts_nub

  character(8) :: codeid
  real(dp) :: cangv(kb), cangh(kb), sangv(kb), sangh(kb), thetp(kb), thetpp(kb), &
    costp(kb), sintp(kb), costpp(kb), sintpp(kb), vbeam(ke,kb)
  integer :: iatype(nap,kb)
  real(dp) :: sgvxne(kz),sgxn(kcmp1,kz,kbe,ksge), &
         sgxnmi(ke,kb),hxfrac(ke,kb)
  real(dp) :: wt(kz), zeta_(kz), angmtp(kz)
  integer :: nmbrz(kz)
  real(dp) :: rzpat(kix2,kjx2,ke,kb)
  data pio180 /0.017453293d0/
  data ncalls /0/
!
!.. new (JK)
!   kimp-> 2 for namei
!
  real(dp) :: de_tk
  real(dp) :: sgxnloc(4) !YuP[2022-12-15] Was (kbe)
  real(dp) :: zangrot(kz), znis(kz,kion), zzis(kz,kion)

  real(dp) :: texit,tenter !to be found in subr.timtor
  real(dp) :: atwb,zax,zmin,zmax,elongi,rmajor,rin,rmax !IN for inject1
!
  if (read_birth_pts == "enabled") then
    if (.NOT. ALLOCATED(x_nub)) then
      allocate(x_nub(nbirth_pts),y_nub(nbirth_pts),z_nub(nbirth_pts))
      allocate(vx_nub(nbirth_pts),vy_nub(nbirth_pts),vz_nub(nbirth_pts))
      allocate(v_nub(nbirth_pts),en_nub(nbirth_pts))
      allocate(ie_nub(nbirth_pts))
    endif
  endif

!----------------------------------------------------------------------
!     general freya initialization
  call bcast(rzpat,zero,kix2*kjx2*ke*kb)   !rzpat not used w cql3d
  mb=(ibstart-1)+nbeams1(kbsp)    !Maximum is parameter kb
  elong=0.d0
  norb=0
  nout=6
!
  if (ibstart == 1) then
    do ib=1,kb
      do i=1,ke
        bneut(i,ib)=0.d0
        vbeam(i,ib)=0.d0
        sgxnmi(i,ib)=0.d0
        hxfrac(i,ib)=0.d0
      enddo
    enddo
    do l=1,kz
      do i=1,ke
        do ib=1,kb
          hibrz(l,i,ib)=0.d0
          hdepz(l,i,ib)=0.d0
          ftrapfi(l,i,ib)=0.d0
        enddo
      enddo
    enddo
!               sgxn(4,l,i,ib)=0.d0 !YuP[2022-12-15]: BUG?
!               !See above declaration: real*8 sgxn(kcmp1,kz,kbe,ksge)
    sgxn=0.d0 !YuP[2022-12-15] replaced the above.
  endif  !On ibstart.eq.1
  pzone=0.D0
  rzone=0.D0
!
!----------------------------------------------------------------------
!     set up some data for optional (r,w) deposition calculation
  inubpat=0  !Then, frnbdep2 is Not used with cql3d
  if(inubpat > 0) then
    call setrz(npat,xxx(1),xxx(mi),yyy(1),yyy(mj),drpat,dzpat,nrpat,nzpat)
    iexcit=2
  endif

!----------------------------------------------------------------------
!     if nubeam list case, make sure only 1 beam
  if (read_birth_pts == "enabled") then
    nbeams=1
    mb=1
    if (codeid == 'onedee') then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'Freya: nubeam list not setup for this codeid'
      WRITE(*,*)'STOP'
!MPIINSERT_ENDIF_RANK
      STOP
    endif
  endif

!
!     turn off orbit calculation in case of counter-injection; present
!     orbit model applies only for co-injection
  do ib=ibstart,mb
    if(angleh(ib) < 5.) iborb = 0
  end do
!
!     initialize flux surface quantities
!     BH130327:
!          rotsid, rinsid equal 0, potsid(mf),potsid(1)set but other 0.
  mfm1 = mf-1
  rmajor = rotsid(1)
  drot   = (rotsid(mf)-rotsid(1))/mfm1
  drin   = (rinsid(1)-rinsid(mf))/mfm1
  drutp  = sqrt(potsid(mf)-potsid(1))/mfm1
  deps=1.d-6
  drot   = max(drot,deps)
  drin   = max(drin,deps)
  drutp  = max(drutp,deps)
  elong  = max(elong,deps)   !elong not properly set.
  droti  = one/drot
  drini  = one/drin
  drutpi = one/drutp
  elongi = one/elong
  if(codeid /= 'onedee') then
    mim1  = mi-1
    mjm1  = mj-1
    dr    = (xxx(mi)-xxx(1))/mim1
    dz    = (yyy(mj)-yyy(1))/mjm1
    dri   = one/dr
    dzi   = one/dz
  endif
!
!     calculate sines and cosines of various angles
  do ib=ibstart,mb
    cangv(ib)=cos(anglev(ib)*pio180)
    cangh(ib)=cos(angleh(ib)*pio180)
    sangv(ib)=sin(anglev(ib)*pio180)
    sangh(ib)=sin(angleh(ib)*pio180)
  end do
!
!     calculate beam power; account for neutralizer efficiency
!


  bntot = zero
  do ib=ibstart,mb
    atwb = atw(ibion(ib))
    do ie=1,3
      ebeam(ie,ib) = ebkev(ib)/ie
      ebx = ebeam(ie,ib)/atwb
!     ONETWO DIVERGENCE   - delete reference to ionization efficiency
!     routines.
      beff=1.d0 ! output of subr.logint; set to any value here.
      call logint(ebx,beff)  ! JK
      ebev = 1.e3*ebx
      vbeam(ie,ib) = 1.384e6*sqrt(ebev)  !adjstd for mass, cm/sec
      bion(ie,ib)  = 0.625e19*fbcur(ie,ib)*bcur(ib) ! molecular src
                                   !rate (as I understand, BH)
                                   !bcur need not be set
                                   !in nml, if bptor(ib).ne.0.
                                   !In this case, bneut, bpow are
                                   !set for default bcur()=110.,
                                   !and renormalize for bptor below.
      bneut(ie,ib) = ie*beff*bion(ie,ib)  !ion rates at energy/ie.
      pbeam(ie,ib)  = ebeam(ie,ib)*bneut(ie,ib)/0.625e16
      bntot = bntot + bneut(ie,ib)
    end do !ie
  end do !ib
!
!.......................................................................
!BH130329:  If read_birth_pts="enabled", then read in beam birth points
!           from a NUBEAM generated file, as described above.
!           There may be some unnecessary freya related calculation
!           since the NUBEAM data-read is shoe-horned in on top of freya
!
!           Else:  freya calculation.
!.......................................................................

  if (read_birth_pts == "enabled") then
    ib=1                 !Nubeam list only set up for 1 beam
    atwb= atw(ibion(ib)) !YuP[2018-01-25] Added: atwb is the input below
!        read_nubeam_data reads data file and returns it
!        through the argument list.
!        NOTE:  The NUBEAM birth points are actually shifted from
!        the ion birth point, accounting for the distance to the
!        GC starting position of the particle.  That is, these
!        are birth points for particle guiding centers.
    ncalls=ncalls+1
    if (ncalls > nbirth_pts_files) then
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'FREYA WARNING: Insufficient birth_pts_files'
      WRITE(*,*)'FREYA WARNING: Stepping back to last file'
!MPIINSERT_ENDIF_RANK
      ncalls=ncalls-1
    else
!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'Freya: read_birth_pts case, ncalls=',ncalls
!MPIINSERT_ENDIF_RANK
    endif
    filenm=trim(birth_pts_files(ncalls))
    call read_nubeam_data(filenm,nbirth_pts,atwb, &
                    nbirth_cmpts_nub,nshine_nub, &
                    pinj_nub,pabs_nub,x_nub,y_nub,z_nub, &
                    vx_nub,vy_nub,vz_nub,v_nub,en_nub,ie_nub, &
                    birth_rate_cmpts_nub,en_avg_cmpts_nub, &
                    pabs_cmpts_nub)

!        pinj_nub=Injected power (Watts) = freya bptor
    bptor(1)=pinj_nub !here: read_nubeam_data case
!        Set bcur,bion,bneut,bpow from Nubeam list
!        This is setup according to freya bptor, as above.
!        Here, bcur, here, refers to absorbed power, since
!        present Nubeam list doesn't contain a breakdown of the shine
!        through components.  [Fix later].
    bntot=0d0
    ib=1                   !Nubeam list only set up for 1 beam
    do ie=1,3
      bcur(ib)= bcur(ib)+birth_rate_cmpts_nub(ie)*1.6022e-19 !Nubeam case
      bneut(ie,ib)=birth_rate_cmpts_nub(ie)
      bion(ie,ib)=bneut(ie,ib)/ie
      pbeam(ie,ib)=pabs_cmpts_nub(ie)
      bntot=bntot+pbeam(ie,ib)  !Prob here, compared to freya
                               !calc, since for freya should be
                               !same units as bneut[see below use]
    enddo

  endif    ! On read_birth_pts.eq."enabled"

  if (read_birth_pts /= "enabled") then  !That is, birth pts calc'd

!     ONETWO DIVERGENCE
!..................................................................
!     Determine peak electron density, temp and zeff(lr_) for use with
!     iexcit=-1 (Stearn's formula)
!..................................................................

    call aminmx(zne,1,mfm1,1,dnemin,dnemax,kmin,kmax)
    call aminmx(zte,1,mfm1,1,dtemin,dtemax,kmin,kmax)
    call aminmx(zeffctv,1,mfm1,1,dzemin,dzemax,kmin,kmax)
    dtemax=dtemax/10.
!
!...calculate macroscopic cross sections
!     iexcit .le. 0 : Freeman and Jones
!                 5 : ADAS
!                 6 : Boley parameterization
!
!... new coding (JK)
!
    csgn=1.d0
    do i=1,kz
      zangrot(i)=0.d0
    enddo

! Populate profiles for primary and impurity ions (ki= 1 : nprim+nimp)
! Save the value of Zeff into zzis(nion+1) == zzis(nprim+nimp+1)

!OLD      if(nprim.eq.1 .and. nimp.eq.1) then

!NEW:
    !This is how it is treated in sub.nbsgxn:

     !YuP[2021-01-11] Now generalized to
    do j=1,mfm1 !kz (radial grid)
      do kk=1,nion ! Note: nion=nprim+nimp
        !---> see frstup on nprim <---
        znis(j,kk)=zni(j,kk) !Density for all ions, kk=1:nprim+nimp
        zzis(j,kk)=zzi(j,kk)
      enddo
      zzis(j,nion+1)=zzi(j,nion+1) !save Zeff
    enddo

!
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*) 'iexcit = ',iexcit
    WRITE(*,*) 'zti(flux zone=1):'
    WRITE(*,'(5(2x,1pe14.5))') (zti(j),j=1,1) !j is radial zone here
    WRITE(*,*) 'zne:'
    WRITE(*,'(5(2x,1pe14.5))') (zne(j),j=1,1) !zne(mfm1) (cm**-3)
    WRITE(*,*) 'zni(j,1):'
    WRITE(*,'(5(2x,1pe14.5))') (znis(j,1),j=1,1)
    WRITE(*,*) 'zni(j,2):'
    WRITE(*,'(5(2x,1pe14.5))') (znis(j,2),j=1,1)
    WRITE(*,*) 'zni(j,3):'
    WRITE(*,'(5(2x,1pe14.5))') (znis(j,3),j=1,1)
!MPIINSERT_ENDIF_RANK
!
!     calculate macroscopic cross sections
!
    do ib=ibstart,mb !YuP[2018-01-25] Corrected/added loop in beams
      ibion_ib=ibion(ib) ! Input (corrected below: ibion->ibion_ib)
      ! Input ibion_ib is a scalar !
      atwb= atw(ibion_ib) ! atwb==atw_beam is the input
      write(*,*) 'calling nbsgxn ... with ibion_ib=',ibion_ib, &
                  '  atw(ibion_ib)=',atw(ibion_ib),'  ne_tk=',ne_tk
      call nbsgxn(iexcit,namep(1:kprim),namei(1:kimp), &
           mb,mfm1,ne_tk,nprim, &
           nimp,nion,atwb,atw(1:kion),ebkev(1:kb),fe_tk,ibion_ib, &
           vbeam(1:ke,1:kb), &
           zne(1:kz),znis(1:kz,1:kion),zte(1:kz),zti(1:kz), &
           zzis(1:kz,1:kion),de_tk,dtemax,dnemax,dzemax, &
           hxfrac(1:ke,1:kb),sgxn(1:4,1:kz,1:kbe,1:ksge), &
           sgxnmi(1:ke,1:kb),ibstart)
    enddo ! ib

!     ONETWO DIVERGENCE
!     ONETWO DIVERGENCE
!... end old coding
!
  endif  !on read_birth_pts.ne."enabled"
!
!     calculate total plasma volume
  volume = 0.
  do i=1,mfm1
!MPIINSERT_IF_RANK_EQ_0
!MPIINSERT_ENDIF_RANK
    volume = volume + psivol(i)
  enddo
!MPIINSERT_IF_RANK_EQ_0
  WRITE(*,*)'freya: volume(sum of psivol)=',volume
!MPIINSERT_ENDIF_RANK
  !Note: psivol is based on eqvol() which is calc-ed by subr.eqvolpsi.
  !Can be a little different from alternative definition
  ! of flux surface volume as setup in subr.tdrmshst.
!----------------------------------------------------------------------
!     begin loop over beams, ib
!----------------------------------------------------------------------

  maxp=1500000 !Formerly parameter giving max # of ions launched,
              !according to code comment
  iskip =       1 + (npart-1)/maxp
  ic    = 0
  ipts  = 0 !To be accumulated over all {ib,ie}
        !YuP/note: ipts is used in

  x0=0.d0  !YuP[2022-11-28] added
  y0=0.d0  !YuP[2022-11-28] added
  z0=0.d0  !YuP[2022-11-28] added
  vx0=0.d0 !YuP[2022-11-28] added
  vy0=0.d0 !YuP[2022-11-28] added
  vz0=0.d0 !YuP[2022-11-28] added
  isourc=0 !YuP[2022-11-28] Reset at each new call of frnfreya/freya
  dummy=RANDOM_my(ranseed) !YuP[2022-11-28] Reset at each new call
  !YuP: The above resetting is needed in case of updating
  !of NBI deposition, when plasma parameters change.
  !A simple test for update of NBI deposition:
  !If plasma ne, Te, Ze are NOT changed,
  !then NBI deposition should remain exactly same at each new update.

  do ib=ibstart,mb   !to line 996

    if (read_birth_pts /= "enabled") then  !Skip, if nubeam case
!
!     Determine aperature designators.
!     If nsourc=1, treat source axis centered aperatures equivalent
!     to beam axis centered.
!BH130915: Not sure of effect of this change. Reverting:do 40  i=1,naptr
      do i=1,nap
        if (nsourc == 1) then
          if(ashape(i,ib) == 's-circ')  iatype(i,ib)=5
          if(ashape(i,ib) == 's-rect')  iatype(i,ib)=6
          if(ashape(i,ib) == 's-vert')  iatype(i,ib)=7
          if(ashape(i,ib) == 's-horiz') iatype(i,ib)=8
        elseif (nsourc > 1) then
          if(ashape(i,ib) == 's-circ')  iatype(i,ib)=1
          if(ashape(i,ib) == 's-rect')  iatype(i,ib)=2
          if(ashape(i,ib) == 's-vert')  iatype(i,ib)=3
          if(ashape(i,ib) == 's-horiz') iatype(i,ib)=4
        endif
        if(ashape(i,ib) == 'b-circ')  iatype(i,ib)=5
        if(ashape(i,ib) == 'b-rect')  iatype(i,ib)=6
        if(ashape(i,ib) == 'b-vert')  iatype(i,ib)=7
        if(ashape(i,ib) == 'b-horiz') iatype(i,ib)=8
        if(ashape(i,ib) == 'b-d3d')   iatype(i,ib)=9
!MPIINSERT_IF_RANK_EQ_0
!MPIINSERT_ENDIF_RANK
      end do
!
!     Some angles for subroutine rotate
      thetp(ib)=atan2(bvofset(ib),sqrt(bleni(ib)**2-bvofset(ib)**2))
      costp(ib)=cos(thetp(ib))
      sintp(ib)=sin(thetp(ib))
      thetpp(ib)=atan2(bhofset(ib),sqrt(bleni(ib)**2-bvofset(ib)**2))
      costpp(ib)=cos(thetpp(ib))
      sintpp(ib)=sin(thetpp(ib))
!
    endif  !on read_birth_pts.ne."enabled"
!
!----------------------------------------------------------------------
!     begin loop over beam energy components, ie
!----------------------------------------------------------------------
    do ie=1,3  !340 lines down
!         beam fractions
      fap(ie,ib)   = 0.d0 !YuP[2022-12-13] Added d0
      fwall(ie,ib) = 0.d0
      forb(ie,ib)  = 0.d0
      fb11(ie,ib)  = 0.d0
      fb10(ie,ib)  = 0.d0
      fb01(ie,ib)  = 0.d0
      fb00(ie,ib)  = 0.d0
      fber(ie,ib)  = 0.d0
      do i=1,mfm1
        ftrapfi(i,ie,ib)=0.d0
        hibrz(i,ie,ib) = 0.d0
        hdepz(i,ie,ib) = 0.d0
        angmpz(i,ie,ib) = 0.d0
        hicmz(i,ie,ib,1) = 0.d0
        hicmz(i,ie,ib,2) = 0.d0
        hicmz(i,ie,ib,3) = 0.d0
        zetaz(i,ie,ib) = 0.d0
      end do
      do i=1,mfm1
        nmbrz(i)=0
      end do
!     --- nmbrz(i) counts ions born in zone i
!----------------------------------------------------------------------
!     begin loop over particles, for each beam(ib),energy(ie)
!----------------------------------------------------------------------
!
      if (read_birth_pts /= "enabled") then
        npar = (bneut(ie,ib)/bntot)*npart   !Not nubeam list
      else
        npar=nbirth_cmpts_nub(ie)           !nubeam list
        ii=0
      endif
!
      if(npar == 0) cycle
      nparx = 0
      newpar = 0  ! JK
!
!.......................................................................
!     Loop over the particles, for each ie,ib
!.......................................................................
      do ipar=1,npar  ! down 218 lines, to line 919
        if(mod(ipar-1,npskip) == 0) newpar=1
! YuP[171103] Moved this line inside if()            if(newpar.eq.0) go to 120
!
        if (read_birth_pts /= "enabled") then  !Skip if nubeam list
           ! FREYA normal calculations
          mlost=0 !YuP[2021-01-11] Added. Normally, it is found
                  !by sub.rotate below. Need to initialize it here,
                  !in case of "goto 120" jump, at next line.
          if(newpar == 0) go to 120 ! YuP[171103] moved from above
!
!... generate neutral particle at beam source
!
          call sorspt1(bshape,bheigh,bwidth,bhfoc,bvfoc,bhdiv, &
               bvdiv,ib,ie,isourc,nsourc,sfrac1,vbeam(1:ke,1:kb), &
               x0,y0,z0,vx0,vy0,vz0)
!
!... transform coordinates and advance particle to pivot point
!
          call rotate(naptr,iatype,aheigh,awidth,alen,bhofset, &
            bvofset,cangv,cangh,ib,isourc,costp,sintp,costpp, &
            sintpp,blenp,nsourc,sangv,sangh,rpivot,zpivot,mlost, &
            x0,y0,z0,vx0,vy0,vz0)
!
!     skip injection if particle is lost at aperture
120       continue
          if (mlost /= 0)  go to 160
!
!... inject particle into plasma, i.e., follow particle from pivot
!     point into, through, or around plasma. Use old subroutine
!     inject for crsecs.
!
          if (iexcit <= 0) then
            call inject_old(atw,codeid,drutpi,droti,dri,dzi, &
                  elongi,ib,ie,mfm1,mim1,mjm1,newpar,potsid(1), &
                  p,xxx,rmajor,rin,rmax, &
                  sgxn(1:4,1:kz,1:kbe,1:ksge),sgxnmi(1:ke,1:kb), &
                  x0,y0,z0,vx0,vy0,vz0, &
                  vbeam(1:ke,1:kb),yyy,zax,zmin,zmax,izone, &
                  pzone,rzone,rpos,xpos,ypos,zpos)
          else
            atwb=atw(ibion(ib)) !YuP[2018-01-25] Added: atwb is the input
            call inject1(atwb,codeid,de_tk,drutpi,droti,dri,ds_tk,dzi, &
                  elongi,ib,ie,kb,kbe,ksge,ke,kz,ki,mfm1,mim1, &
                  mjm1,ne_tk,newpar,nout,potsid(1), &
                  p(1:ki,1:kj),xxx(1:ki),rmajor,rin,rmax, &
                  sgxn(1:4,1:kz,1:kbe,1:ksge), &
                  sgxnloc(1:4),sgxnmi(1:ke,1:kb), &
                  x0,y0,z0,vx0,vy0,vz0, &
                  vbeam(1:ke,1:kb),yyy(1:kj),zangrot(1:kz), &
                  zax,zmin,zmax,izone, &
                  pzone,rzone,rpos,xpos,ypos,zpos,tenter, &
                  smax,texit)
          endif

!           Shift from particle birth point to guiding center point


        else    !On read_birth_pts.ne."enabled"  ! NUBEAM list

!           Nubeam list case.
!           Remember, for given ie (energy cmpt),
!           need to skip to next particle for the given ie.
          do
            ii=ii+1
            if (ie_nub(ii) == ie) exit
            if (ii > npart) then
!MPIINSERT_IF_RANK_EQ_0
              WRITE(*,*)'Freya: Nubeam list inconsistency'
!MPIINSERT_ENDIF_RANK
              STOP
            endif
          enddo
!
          xpos=x_nub(ii)
          ypos=y_nub(ii)
          zpos=z_nub(ii)
          vx0=vx_nub(ii)
          vy0=vy_nub(ii)
          vz0=vz_nub(ii)
          rpos=sqrt(xpos**2+zpos**2)
!           get pzone (i.e., psi-value) and radial izone
          call zone(drutpi,ki,mfm1, mim1, mjm1,dri,dzi,potsid(1),p, &
               xxx,yyy,xpos,ypos,zpos,pzone,izone)
!
          vbeam(ie,ib)=v_nub(ii)
!
        endif                  !On read_birth_pts.ne."enabled"
!
!... skip birth data if:  particle missed plasma
!
        if(izone >= mf) go to 170

!     For removing NBI source at all psi outside of psicutoff:
        if(psicutoff /= 0.d0  .and. (-pzone) < psicutoff) go to 170
        ! pzone is increasing from center to edge.
        ! equilpsi is decreasing, and psicutoff is based on equilpsi
!
!... accumulate hot ion birth rate
!
        hibrz(izone,ie,ib) = hibrz(izone,ie,ib) + one
        hicmz(izone,ie,ib,1) = hicmz(izone,ie,ib,1) + sgxnloc(1)
        hicmz(izone,ie,ib,2) = hicmz(izone,ie,ib,2) + sgxnloc(2)
        hicmz(izone,ie,ib,3) = hicmz(izone,ie,ib,3) + sgxnloc(3)
!
!... Calculate pitch angle cosine at birth point; accumulate average
!    pitch angle cosine. Calculate toroidal angular momentum deposited
!    in shell by each monte carlo ion.
        zetai = (-ypos*vx0+xpos*vy0)/(rpos*vbeam(ie,ib))    ! Original
        vplane = SQRT (vx0**2+vy0**2)                       ! Onetwo
        zetai = min(zetai,one)
        zetai = max(zetai,-one)
        vtroid=zetai*vbeam(ie,ib)                           ! Original
        vrad   = -SQRT (1.0 - zetai**2) * vplane            ! Onetwo
        angmtm=rpos*vtroid*atwb*1.673e-24
        angmpz(izone,ie,ib) = angmpz(izone,ie,ib) + angmtm  ! Onetwo
        if(iborb /= 1) then
          zetaz(izone,ie,ib) = zetaz(izone,ie,ib) + zetai
        endif
!
!... save occasional birth point for subsequent plotting
        !YuP[2022] Actually, not only for plotting; ipts is used in
        ic = ic + 1
        if(mod(ic-1,iskip) == 0) then
          ipts = ipts+1
          xpts(ipts) = xpos
          ypts(ipts) = ypos
          zpts(ipts) = zpos
          rpts(ipts)=sqrt(xpos**2+ypos**2)
          vx(ipts) = vx0
          vy(ipts) = vy0
          vz(ipts) = vz0
        endif
!
!... calculate (r,w) grid location
!
        if(inubpat > 0)then !See above: inubpat=0 ==> Not used with cql3d
          i=(rpos-xxx(1))/drpat + one
          j=(zpos-yyy(1))/dzpat + one
          rzpat(i,j,ie,ib) = rzpat(i,j,ie,ib) + one
        endif
!
! ----------------------------------------------------------------------
!... calculate orbit widths and orbit loss
!    [BH140501:  Might be good to replace this with the G.C. orbit-based
!                calcs.
!
        if(iborb /= 0)then
          nparx  = nparx + 1
          call freyorb(atwb,codeid,drutpi,drini,droti,ic,iskip, &
            izone,mfm1, &
            norb,pinsid,potsid,pzone,rinsid,rotsid,rzone,rpos, &
            zetai,vbeam(ie,ib),zpos,ipass,iaxis,ier,izp,wid,wt, &
            zeta_,angmtp)
!
          if(ier /= 0) then
            fber(ie,ib) = fber(ie,ib) + one
          elseif(izp > mfm1) then
            go to 175
          else
            nmbrz(izp)=nmbrz(izp)+1
            if(ipass == 1 .and. iaxis == 1) then
              fb11(ie,ib) = fb11(ie,ib) + one
              wb11(ie,ib) = wb11(ie,ib) + wid
            elseif(ipass == 1 .and. iaxis == 0) then
              fb10(ie,ib) = fb10(ie,ib) + one
              wb10(ie,ib) = wb10(ie,ib) + wid
            elseif(ipass == 0 .and. iaxis == 1) then
              fb01(ie,ib) = fb01(ie,ib) + one
              wb01(ie,ib) = wb01(ie,ib) + wid
              ftrapfi(izp,ie,ib)=ftrapfi(izp,ie,ib) + one
            elseif(ipass == 0 .and. iaxis == 0) then
              fb00(ie,ib) = fb00(ie,ib) + 1.
              wb00(ie,ib) = wb00(ie,ib) + wid
              ftrapfi(izp,ie,ib)=ftrapfi(izp,ie,ib)+1.
            endif
          endif
!
!... accumulate hot ion deposition rate and average pitch angle cosine
!
          do i=1,mfm1
            hdepz(i,ie,ib) = hdepz(i,ie,ib) + wt(i)
            angmpz(i,ie,ib)=angmpz(i,ie,ib) + wt(i)*angmtp(i)
            zetaz(i,ie,ib) = zetaz(i,ie,ib) + wt(i)*zeta_(i)
          end do
!
        endif    ! iborb=1
! ----------------------------------------------------------------------
!
        cycle
!
!... accumulate particles that are not deposited in plasma
!
160     fap(ie,ib) = fap(ie,ib) + one
        cycle
170     fwall(ie,ib) = fwall(ie,ib) + one
        cycle
175     forb(ie,ib) = forb(ie,ib) + one
!----------------------------------------------------------------------
!     end loop over particles
!----------------------------------------------------------------------
!
        newpar = 0
      end do !ipar=1,npar

!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*) '  freya: ie,ib,npar = ',ie,ib,npar
      !npar is different for each {ie,ib}: npar=(bneut(ie,ib)/bntot)*npart
      WRITE(*,*) '  freya: ipts,iskip=',ipts,iskip
      ! ipts is accumulated over all ie=1:3 and all ib
!MPIINSERT_ENDIF_RANK

!
!... normalize average pitch angle cosine. normalize momentum and birth
!    mode in each shell to a single particle.
!
      do i=1,mfm1
        xnorm = hibrz(i,ie,ib)
        if (xnorm /= 0) then
          angmpz(i,ie,ib)  = angmpz(i,ie,ib)/xnorm   ! Onetwo
          hicmz(i,ie,ib,1) = hicmz(i,ie,ib,1)/xnorm  ! Onetwo
          hicmz(i,ie,ib,2) = hicmz(i,ie,ib,2)/xnorm  ! Onetwo
          hicmz(i,ie,ib,3) = hicmz(i,ie,ib,3)/xnorm  ! Onetwo
        endif
        if(iborb /= 0) xnorm = hdepz(i,ie,ib)
        if(xnorm /= zero) xnorm = 1./xnorm
        zetaz(i,ie,ib) = xnorm*zetaz(i,ie,ib)
      end do
!
!... get the fraction of trapped ions in each zone. if orbit effects are
!    not turned on or itrapfi=0 then this effect is not included.
!
      do i=1,mfm1
        nmbrz(i) = MAX0(nmbrz(i),1)
        ftrapfi(i,ie,ib) = ftrapfi(i,ie,ib)/nmbrz(i)
      end do
!
!... get true toroidal ang. mtm. density deposition rate by
!    multiplying by weight of each m.c. particle
!
      do i=1,mfm1
        angmpz(i,ie,ib)=angmpz(i,ie,ib)*bneut(ie,ib)/ &
          (psivol(i)*npart)
      end do
!
!... normalize loss fractions and hot ion birth rate
!
      fap(ie,ib)   = fap(ie,ib) / npar
      fwall(ie,ib) = fwall(ie,ib) / npar
      forb(ie,ib)  = forb(ie,ib) / npar
      xloss1 = fap(ie,ib) + fwall(ie,ib)
      xloss2 = fap(ie,ib) + fwall(ie,ib) + forb(ie,ib)
      if(xloss1 >= 1.) cycle
!
      do i=1,mfm1
        hibrz(i,ie,ib) = hibrz(i,ie,ib)*volume &
          /((one-xloss1)*npar*psivol(i))
        if(iborb == 0) then
          hdepz(i,ie,ib) = hibrz(i,ie,ib)
        elseif(xloss2 < 1.) then
          hdepz(i,ie,ib) = hdepz(i,ie,ib)*volume &
            /((one-xloss2)*npar*psivol(i))
        endif
      end do
!
!... normalize orbit widths and fractions
!
      if(iborb == 0) cycle
      if(fb11(ie,ib) /= zero) wb11(ie,ib) = wb11(ie,ib)/fb11(ie,ib)
      if(fb10(ie,ib) /= zero) wb10(ie,ib) = wb10(ie,ib)/fb10(ie,ib)
      if(fb01(ie,ib) /= zero) wb01(ie,ib) = wb01(ie,ib)/fb01(ie,ib)
      if(fb00(ie,ib) /= zero) wb00(ie,ib) = wb00(ie,ib)/fb00(ie,ib)
      fb11(ie,ib) = fb11(ie,ib)/nparx
      fb10(ie,ib) = fb10(ie,ib)/nparx
      fb01(ie,ib) = fb01(ie,ib)/nparx
      fb00(ie,ib) = fb00(ie,ib)/nparx
      fber(ie,ib) = fber(ie,ib)/nparx
!
    end do  ! end loop over energy components (ie)
  end do  ! end loop over beams (ib index)
!
!----------------------------------------------------------------------
!
!     end loop over beams and components
!
!----------------------------------------------------------------------
!
  if (read_birth_pts /= "enabled") then
!
!MPIINSERT_IF_RANK_EQ_0
!MPIINSERT_ENDIF_RANK
!
!... renormalize currents and powers to bptor
!
    do ib=ibstart,mb
      if(bptor(ib) > 0.) then
        bptorx = 0.
        do ie=1,3
          bptorx = bptorx + (1.-fap(ie,ib))*pbeam(ie,ib)
        end do
        if(bptorx > 0.) then
          xnorm = bptor(ib)/bptorx
          !YuP/commented bcur(ib)=xnorm*bcur(ib) !case bptor>0. YuP[2022-11]Redefined-BAD?
          !YuP[2022-11-23] BAD? This line above redefines bcur() from
          !namelist. Then, if frnfreya is called again (e.g., to update
          !NBI deposition if plasma n&T is changed) the value of bcur is
          !different.
          do ie=1,3
            bion(ie,ib) = xnorm*bion(ie,ib)
            bneut(ie,ib) = xnorm*bneut(ie,ib)
            pbeam(ie,ib) = xnorm*pbeam(ie,ib)
          end do
          do ie=1,3
            do i=1,mfm1
              angmpz(i,ie,ib)=angmpz(i,ie,ib)*xnorm
            end do
          end do
        endif
      endif
    end do
!
  else
!
!     Set bcur,bion,bneut,bpow from Nubeam list [above]
!
  endif  !On read_birth_pts.ne."enabled"
!
!     write hot ion birth rate, and lost franction:
!     BH130407:  hibrz is not used in cql3d, except for
!       following printout.  For that purpose, it will be useful
!       (in the future) to adjust the calculation of izone, perhaps
!       to base it on the rho coordinate and rotsid,  and to
!       fill in the rotsid() array.
!MPIINSERT_IF_RANK_EQ_0
  WRITE(*,*) 'fap(ie=1:3)',(fap(i,1),i=1,3)
  WRITE(*,*) 'fwall(ie=1:3)',(fwall(i,1),i=1,3)
  WRITE(*,*) 'forb(ie=1:3)',(forb(i,1),i=1,3)
!MPIINSERT_ENDIF_RANK
!
!     calculate neutral beam deposition density on (r,w) grid
  if (inubpat == 1 .and. codeid /= 'onedee') then !Normally inubpat=0
    !See above: inubpat=0  !Then, frnbdep2 is Not used with cql3d
    stop 'freya-->frnbdep2 should not be used'
    !If want to use, need to correct sgxn shape
  endif
!
  return
end subroutine freya
!=======================================================================
!=======================================================================

subroutine read_nubeam_data(filenm,nbirth_pts,atwb, &
                   nbirth_cmpts_nub,nshine_nub, &
                   pinj_nub,pabs_nub,x_nub,y_nub,z_nub, &
                   vx_nub,vy_nub,vz_nub,v_nub,en_nub,ie_nub, &
                   birth_rate_cmpts_nub,en_avg_cmpts_nub, &
                   pabs_cmpts_nub)
!
!     Read NUBEAM data file
!
  use param_m, only: dp
  implicit none
  integer :: nbirth_pts, nshine_nub
  real(dp) :: pinj_nub, pabs_nub
  integer :: i, iunit, kode, nbirth_pts_nub
  real(dp) :: bcnst, en_avg, end2, enmax, enmin, ergtkev, p_avg_tot_nub, &
    total_source_rate

!
!     input: filenm, nbirth_pts, atwb
!     output: nbirth_cmpts_nub,nshine_nub,pinj_nub,pabs_nub,
!             x_nub,y_nub,z_nub,vx_nub,vy_nub,vz_nub,
!             en_nub,ie_nub,birth_rate_cmpts_nub,en_avg_cmpts_nub,
!             pabs_cmpts_nub
!
!     Of the nbirth_pts (frset namelist, checked against nubeam list
!     value): nbirth_cmpts_nub(1:3) is breakdown versus energy cmpt
!     In addition, nshine_nub particles shine through (from nubeam list).
!     [Breakdown into energy components, presumably most full energy,
!      is not provided.]
!     pinj_nub is injected power into the torus(Watts)
!     pabs_nub is absorbed (Watts)
!     en_nub/ie_nub(1:nbirth_pts) is energy/energy-component for each
!        particle in the list
!     birth_rate_cmpts_nub,en_avg_cmpts_nub,pabs_cmpts_nub(1:3) are the
!        neutral particle birth rates, average energy (keV) and power
!        absorbed for each of the three energy components.
!

  character(128) :: filenm
  real(dp) :: atwb
  real(dp), dimension(nbirth_pts) :: x_nub,y_nub,z_nub
  real(dp), dimension(nbirth_pts) :: vx_nub,vy_nub,vz_nub,v_nub,en_nub
  integer, dimension(nbirth_pts) :: ie_nub
  real(dp), dimension(3) :: en_avg_cmpts_nub,pabs_cmpts_nub
  integer, dimension(3) :: nbirth_cmpts_nub
  real(dp), dimension(3) :: birth_rate_cmpts_nub,birth_rate_cmpts_nub1

  iunit=14
  open(unit=iunit,file=filenm,status='old',iostat=kode)
  if (kode /= 0) then
    WRITE(*,*) &
         'NUBEAM file', filenm,' cannot be opened'
    STOP
  endif

  read(iunit,100) pinj_nub
  read(iunit,101) pabs_nub
  read(iunit,102) nbirth_pts_nub,total_source_rate
  read(iunit,103) nshine_nub
  read(iunit,104)

100 format(///////,37x,e13.6)   !Skip 7 lines plus 37 columns.
101 format(37x,e13.6)
102 format(/////////,3x,i8,15x,e13.6)
103 format(19x,i8)
104 format(///)
105 format(6e14.7)

!     Check n_birth_pts_nub against namelist value
  if (nbirth_pts_nub /= nbirth_pts) then
    WRITE(*,*)'STOP: inconsistency with NUBEAM file n_birth_pts'
    WRITE(*,*)'Namelist n_birth_pts =',nbirth_pts
    WRITE(*,*)'NUBEAM   n_birth_pts =',nbirth_pts_nub
    STOP
  endif

!     Read the NUBEAM birth points
  ergtkev=1.6022d-09
  do i=1,nbirth_pts
    read(iunit,105)x_nub(i),y_nub(i),z_nub(i), &
                   vx_nub(i),vy_nub(i),vz_nub(i)
!        Calc beam velocity and energy
    v_nub(i)=vx_nub(i)**2+vy_nub(i)**2+vz_nub(i)**2
    en_nub(i)=0.5*atwb*1.6726e-24*v_nub(i)/ergtkev
    v_nub(i)=sqrt(v_nub(i))
  enddo

!     Close the file.
  close(iunit)

!     Find maximum and minimum particle energies, and use them to
!     calculate if full,half, or 1/3 energy cmpt (ie_nub=1,2,3, resp.)
!     Relative beam deposition rate at each component propto total
!     birth points at each energy.
!     [It is assumed that the list contains only particles born
!      within the plasma.  Add coding to check this.]
  enmin=minval(en_nub,nbirth_pts)
  enmax=maxval(en_nub,nbirth_pts)
  end2=0.5*enmax
  nbirth_cmpts_nub=0d0
  en_avg_cmpts_nub=0d0

  do i=1,nbirth_pts
    if (en_nub(i) > 1.5*end2) then
      ie_nub(i)=1
      nbirth_cmpts_nub(1)=nbirth_cmpts_nub(1)+1
      en_avg_cmpts_nub(1)=en_avg_cmpts_nub(1)+en_nub(i)
    elseif (en_nub(i) < 0.833*end2) then
      ie_nub(i)=3
      nbirth_cmpts_nub(3)=nbirth_cmpts_nub(3)+1
      en_avg_cmpts_nub(3)=en_avg_cmpts_nub(3)+en_nub(i)
    else
      ie_nub(i)=2
      nbirth_cmpts_nub(2)=nbirth_cmpts_nub(2)+1
      en_avg_cmpts_nub(2)=en_avg_cmpts_nub(2)+en_nub(i)
    endif
  enddo

!     Avg energy of each of deposited beam components.
  do i=1,3
    en_avg=en_avg_cmpts_nub(i)
    en_avg_cmpts_nub(i)=en_avg/nbirth_cmpts_nub(i)
  enddo

!     To obtain the normalization for birth_rate_cmpts_nub(), invert
!     pabs(Watt)=sum(i=1,3)[birth_rate_cmpts_nub(i)*en_avg_cmpts_nub(i)]
!                *bcnst
!     to obtain bcnst. Adjust keV energy to joules:*ergtkev*1.e-7(J/erg)
  p_avg_tot_nub=0d0
  do i=1,3
    p_avg_tot_nub=p_avg_tot_nub + nbirth_cmpts_nub(i)* &
                  en_avg_cmpts_nub(i)*ergtkev*1.d-7  !Watts
  enddo
  bcnst=pabs_nub/p_avg_tot_nub

!     Normalize for deposited power and deposition rate at each energy
  do i=1,3
    birth_rate_cmpts_nub(i)=bcnst*nbirth_cmpts_nub(i)
    pabs_cmpts_nub(i)=birth_rate_cmpts_nub(i)*en_avg_cmpts_nub(i)* &
                      ergtkev*1.e-7   !Watts
  enddo

!     Alternative calc of birth_rate_cmpts_nub(i)
  do i=1,3
    birth_rate_cmpts_nub1(i)=(total_source_rate/nbirth_pts_nub)* &
                             nbirth_cmpts_nub(i)
  enddo

!     printout birth_rates, as check for consistency
  write(*,*)
  write(*,*)'birth rate(particles/sec) for each cmpt based on'
  write(*,*)' cmpt   total power    total birth rate'
  do i=1,3
    write(*,106) i,birth_rate_cmpts_nub(i),birth_rate_cmpts_nub1(i)
  enddo
106 format(i3,5x,e13.6,5x,e13.6)

  return
end subroutine read_nubeam_data


subroutine zone(drutpi,ki,mfm1, mim1, mjm1,dri,dzi,psiax,psi,r,z, &
     xpos,ypos,zpos,pzone,izone)
! Only used when read_birth_pts="enabled"
  use param_m, only: dp
  implicit none
  integer :: ki, mfm1, mim1, mjm1, izone
  real(dp) :: drutpi, dri, dzi, psiax, xpos, ypos, zpos, pzone
  integer :: i, izone_psi, j
  real(dp) :: area1, area2, area3, area4, dum, psix, ptest, rpos
  save

  real(dp) :: psi(ki,*),r(*),z(*)
  real(dp) :: wk_r(4),wk_z(4), wk_p(4,4)

  rpos=sqrt(xpos**2+ypos**2)
120 i=(rpos-r(1))*dri+1.
  j=(zpos-z(1))*dzi+1.
  if(i > mim1) i=mim1
  if(j > mjm1) j=mjm1

  psix  = min(psi(i,j), psi(i+1,j), psi(i,j+1), psi(i+1,j+1))
  ptest = (psix-psiax)*(drutpi/mfm1)**2
  if(ptest < 0.02) go to 124
  area1=(rpos-r(i))*(zpos-z(j))
  area2=(r(i+1)-rpos)*(zpos-z(j))
  area3=(r(i+1)-rpos)*(z(j+1)-zpos)
  area4=(rpos-r(i))*(z(j+1)-zpos)
  pzone=(area3*psi(i,j)+area4*psi(i+1,j)+area1*psi(i+1,j+1) &
    +area2*psi(i,j+1))*dri*dzi
  go to 126
124 continue
  !YuP[2018-01-24] Small mod. of input for pfit:
  ! Note: subroutine pfit(p,x,y, xv, yv, nx, f, dfdx,dfdy)
  ! It uses: p(4,4),x(4),y(4)
  dum=0.d0   ! will be output (not used here)
  pzone=0.d0 ! will be output
  wk_r(1:4)=r(i-1:i+2)
  wk_z(1:4)=z(j-1:j+2)
  wk_p(1:4,1:4)=psi(i-1:i+2,j-1:j+2)
  call pfit(wk_p, wk_r, wk_z, rpos, zpos, ki, pzone, dum, dum)
126 pzone= max(pzone,psiax)
  izone= izone_psi(pzone,psiax,drutpi,mfm1) !SF[2026-12-27]

  return
end subroutine zone


integer function izone_psi(pzone_,psiax_,drutpi_,mfm1_)
  use input_m
  use mesh_m
  use surf_m
  use param_m, only: dp
  implicit none
  integer :: mfm1_
  real(dp) :: pzone_, psiax_, drutpi_
!..................................................................
!     SF[2026-12-27] Index of FREYA zone at pol.flux pzone.
!     The profiles and cross sections used by FREYA are set in frstup at
!     eqpsi(1:mfm1), so the zones must be those of the eqpsi grid
!     (see eqrhopsi.f):
!     nconteq.ne."psigrid": uniform in pol.flux. This was always looked
!        up as uniform in sqrt(pol.flux), i.e. in a wrong zone.
!     nconteq.eq."psigrid": flux at the R-grid points, which is
!        closer to uniform in sqrt(pol.flux).
!     Here, drutpi= mfm1/sqrt(psilim-psiax), see freya.
!     Same as the fix in cql3d-m by B.Biswas [2026-11-24].
!..................................................................
  ! for nconteq

  if (nconteq /= "psigrid") then
    izone_psi= INT((pzone_-psiax_)*drutpi_**2/mfm1_ + 1.d0)
  else
    izone_psi= INT(sqrt(pzone_-psiax_)*drutpi_ + 1.d0)
  endif

  return
end function izone_psi
