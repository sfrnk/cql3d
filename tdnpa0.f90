module tdnpa0_mod
  use bcast_mod, only: bcast
  use eqfpsi_mod, only: eqfpsi
  use pltfile_mod, only: pltf_view
  use tdnpa_mod, only: tdnpa
  use tdnpalam_mod, only: lam
  use tdsetnpa_mod, only: tdsetnpa
  use tdsxrplt_mod, only: tdsxrplt, tdsxrvw
  use tdnflxs_mod, only: tdnflxs
  implicit none
  private
  public :: tdnpa0

contains

subroutine tdnpa0(rb,ene,icall,iplotnbi)
  use param_m
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use equil_m
  use mpi_m
  use threads_m
  use timers_m
  use plot_m
  use sxr_m
  use work_m
  integer :: i, ibin1, ibin2, ichangebin13, ichangebin24, iclass12, iclass23, ien, &
    iistep, iongrid, istart, istat1, istat4, istat5, istat6, istep, itempp, j, kk, l, lsav, &
    nenaa, nn
  real(dp) :: angle, apsi, arg1, arg2, bbmag, cospitch, den, dotprd, dpsidr, dpsidz, &
    ds, phis, polang, ppsi, rr, rs, rs1, rs2, s, sinpitch, t, terp2, xcomp, xx, ycomp, &
    yy, zcomp, zz
  save
!VT....V.Tang, NPA diagnostic 9-25-05.............................
!VT    Currently, I have only made changes to the non-circular section
!VT    Checks out 5/12/06, Version 1.0, NPA Mod
!VT...............................................................
!BH100425: Modified and simplified treatment:  see BH100423 below.
!BH100425: Results changed substantially.  CX cross-section updated
!BH100425: from IAEA ALLADIN data base, nominally good from 0.12 eV
!BH100425: to 630 keV.
!.......................................................................
!     [Earlier SXR routines modified for NPA. Comments from tdsxr0, etc.]
!     This subroutine calculates and plots a SXR///NPA energy spectrum.
!
!     Toroidal geometry with circular or non-circular flux surfaces
!     is assumed (depending on eqmod namelist variable).
!     The detector is assumed to lie in the x-z plane at y=0.

!     The radial flux surface bins are traversed by the viewing cord up
!     to four times as in the case where the viewing cord is incident
!     from the outer equatorial plane, grazes the inside wall of the
!     tokamak, and continues on to the outside equatorial plane.
!
!     For efficiency, contributions to the SXR spectrum are computed
!     only once for each radial bin (defined by input rb) crossed
!     by the viewing cord.
!     The first task in the computation is obtaining the lengths of
!     the viewing chord in each radial bin, the weighted direction
!     of the viewing cord w.r.t. the B-field, and the weighted poloidal
!     angle on the flux surface.
!     These quantities are indexed by (bin-index,crossing-index 1:4)
!     [ibin1,ibin2 as below], and are then used to obtain the
!     contributions to the SXR flux.
!
!     [BH100423:  The CX cross-section is simple, compared to that
!                 for XRays:  forward scattering only, with no energy
!                 change, i.e., scattering cross-section per energy
!                 and solid angle has delta-functions in energy and
!                 solid angle.
!                 Hence, NPA is a relatively short calculation compared
!                 to SXR, so  the calculation can be performed
!                 as a simple integration at each step along the
!                 viewing cord.]
!
!     rb=array of minor radius bin boundaries from 0. to radmin, in cms.
!     Dimension is 0:lrzmax.
!     zeff=array of effective charge, dimension lrzmax.
!     rd_npa= minor radius of detector (cms.),  .ge.radmin.
!     thetd_npa= poloidal location of detector (radians).
!     nv_npa= number of viewing chords.
!     thet1_npa(1:nv_npa)=angle in the poloidal plane including the
!          antenna, measured from the z-axis (degs).
!     thet2_npa(1:nv_npa)=toroidal angle of the viewing coord, measured
!           from the x-z plane (y=0.) in right-hand-sense with
!           respect to the z-axis direction (degs).
!     We have detector direction vector x,y,z-components:
!           detec_x=sin(thet1_npa)*cos(thet2_npa)
!           detec_y=sin(thet1_npa)*sin(thet2_npa)
!           detec_z=cos(thet1_npa)
!     enmin_npa,enmax_npa= are minimum and maximum detector energies (keV).
!       (same for all chords).
!     fds_npa= specifies the step size along the viewing cord, as a fraction
!     of the average radial width of each radial bin (0.2 is a
!     reasonable value).
!
!     icall=  "first" means set up the time-independent and viewing
!     chord-independent piece of the sxr diagnostic, otherwise skip it.
!     icall will be reset to "notfrst", upon exit from this subroutine.
!     NPA:  only presently called with icall="notfrst" [BH100425].
!     NPA:  References to icall can be removed. [BH100425].
!
!     Ionic charge in included in the cross-section calculation using
!     the input variable zeff(lr_).
!.......................................................................

  character(8) :: icall,icalls,iplotnbi

  real(dp),dimension(lrzmax) :: ene
  real(dp),dimension(0:lrzmax) :: rb
  real(dp),dimension(lrzmax,4,nen_npa) :: atten
  real(dp),dimension(lrzmax,nen_npa) :: stoplamda
  real(dp),dimension(nen_npa) :: vel
  real(dp),dimension(nen_npa,npaproc) :: sigmanpa,emitnpa
  real(dp),dimension(nen_npa,nv_npa) :: eflux_npa
  real(dp) :: efluxwk(nen_npa,lrzmax)  ! local working array

  integer :: jj
  real(dp), allocatable, dimension(:) :: tempp4,tempp5,tempp6

  if (lserial) print*, 'tdnpa0::Doing NPA diagnostic, CQL at step', n
  eflux_npa(:,:)=0.

  if(nv_npa > nva) stop 'nv_npa.gt.nva in tdnpa0'

  if(nen_npa > nena) then
    if (lroot) write(*,1000) nen_npa, nena
1000 format("nen_npa = ",i3, "is too large. Reset to ",i5)
    nen_npa=nena
  endif

!.......................................................................
!     Allocate temporary storage, to be deallocated at end of subroutine
!.......................................................................
  itempp=int(100*lrzmax*nv_npa/fds)
  allocate(tempp4(itempp),STAT=istat4)
  allocate(tempp5(itempp),STAT=istat5)
  allocate(tempp6(itempp),STAT=istat6)
  if (istat4 /= 0 .or. istat5 /= 0 .or. istat6 /= 0) then
    STOP 'tdnpa0: tempp4-tempp6 allocation problem'
  endif
!.......................................................................

  den=(enmax_npa-enmin_npa)/(nen_npa-1.) !energy bin width(keV)

!BH   Take en_() to be the center of each energy bin
  do ien=1,nen_npa
    en_(ien)=enmin_npa+(ien-1)*den  ! (keV)
  end do

  do ien=1,nen_npa
    vel(ien)=(2.*en_(ien)*ergtkev/fmass(1))**0.5  ! For ion#1 !!!
  end do

!.......................................................................
!     Obtain CX cross-section(s) versus energy
!.......................................................................

  call tdsetnpa(sigmanpa)

!VT..............................................
!VT....call lam subroutine to get the needed attenuation cross
!VT    sections for NPA diagnostic
!VT.................................................................

  call lam(en_,ene,stoplamda)

  icalls=icall
  iistep=0

!.......................................................................
!*********main loop over viewing angles      ***************************
!.......................................................................

  do nn=1,nv_npa

!.......................................................................
!     Start source at detector position and calculate viewing cosines
!.......................................................................

!     if x_npa(1) and z_npa(1) are both zero, then rd_npa,thetd_npa
!     are used instead.
    xs_(2)=0.0d0
    if (x_npa(1) == zero .and. z_npa(1) == zero) then
      xs_(1)= rmag + rd_npa(nn)*cos(thetd_npa(nn)*pio180)
      xs_(3)= zmag + rd_npa(nn)*sin(thetd_npa(nn)*pio180)
      ! YuP June 2013: In above, changed radmaj -> rmag, added zmag
    else
      xs_(1)=x_npa(nn)
      xs_(3)=z_npa(nn)
    endif
    if (lserial) print*,'tdnpa0: starting x,y,z',xs_(1),xs_(2),xs_(3)

!.......................................................................
!     Calculate viewing cosines.
!.......................................................................

    alphad(1)=sin(thet1_npa(nn)*pio180)*cos(thet2_npa(nn)*pio180)
    alphad(2)=sin(thet1_npa(nn)*pio180)*sin(thet2_npa(nn)*pio180)
    alphad(3)=cos(thet1_npa(nn)*pio180)

!.......................................................................
!     Stepping along the sightline obtaining distance in each radial
!     bin, the weighted angle with respect to the b-field, and the
!     average polidal position in the radial bin....
!.......................................................................

    if(fds_npa >= 1.)  stop 'tdfds_npa step size in npa too large'
    ibin1=lrzmax
    ibin2=1

!.......................................................................
!     ibin1= the radial bin of the source point along the viewing cord,
!     numbered from 1 for the bin with inner edge at the magnetic
!     axis, to lrzmax for the bin with outer limit equal to radmin/
!     (rhomax for eqmod.eq.'enabled').
!     (Bin ibin occupies the region from .ge.rb(ibin-1) to
!     .lt.rb(ibin)).
!     Emission will only be calculated for each crossing of a radial
!     bin.  Need to keep track of several possible crossings per bin.
!     ibin2= refers to successive classes of radial motion along the
!     viewing cord.
!     = 1, then this is first pass from larger to smaller minor radius.
!     2, minor radius is increasing as the viewing cord is transitted
!     3, viewing cord has not passed out of the plasma, and the
!     minor radius is decreasing.
!     4, minor radius increasing again.
!.......................................................................

    s=0.0
    istart=1
    istep=0

!VT indicators for when we switch ibin2 and ibin1 so we can properly
!VT account for attenuation;
    iclass12=0
    iclass23=0
    ichangebin13=0
    ichangebin24=0
!VT...............................................

    do j=1,4
      do i=1,lrzmax  ! Initialize:
        ibin(i,j)=0
        sxry(i,j)=0.0
        sang(i,j)=0.0
        spol(i,j)=0.0
!VT attenuation factor
        do kk=1,nen_npa
          atten(i,j,kk)=0.0
        end do
!VT................................
      end do
    end do

!.......................................................................
!     main loop for determination of view chord increments
!.......................................................................

100 continue

    ds=fds_npa*min(rb(ibin1)-rb(ibin1-1),radmin/lrzmax)
    s=s+ds
    istep=istep+1  ! counts for each view chord
    do j=1,3
      xs_(j)=xs_(j)+alphad(j)*ds
    end do

!.......................................................................
!     Save view cords for plotting at end of subroutine
!.......................................................................

    iistep=iistep+1  ! counts up over all view chords
    if (iistep <= itempp) then
      lensxr(nn)=istep
      tempp4(iistep)=xs_(1)
      tempp5(iistep)=xs_(2)
      tempp6(iistep)=xs_(3)
    else
      stop 'tdnpa0: TOO MANY STEPS to save in NPA cords'
    endif

!.......................................................................
!     Toroidal angle of source point
!.......................................................................

    phis=atan2(xs_(2),xs_(1))

!.......................................................................
!     Beginning of if-statement for circular/noncircular
!.......................................................................

    if (eqmod /= "enabled")  then

      if (lroot) then
        write(*,*)
        write(*,*)'tdnpa0:CAUTION: Circular SXR NOT ADJUSTED FOR NPA'
        write(*,*)
      endif

!.......................................................................
!     Minor radius of source point
!.......................................................................

      rs=sqrt((xs_(1)-radmaj*cos(phis))**2 &
        +(xs_(2)-radmaj*sin(phis))**2 +xs_(3)**2)

!.......................................................................
!     Continue stepping inwards until the plasma is entered,
!     or more than 1000/fds_npa steps are taken.
!.......................................................................

      if(istep > (1000/fds_npa).and.istart == 1)  then
        if (lroot) write(*,*) 'Warning: NPA sightline',nn, &
                   " missed or didn't reach plasma"
        cycle
      endif
      if(rs >= radmin.and.istart == 1)  go to 100
      istart=0

!.......................................................................
!     Exit from this loop if the source point leaves the plasma.
!.......................................................................

      if(rs >= radmin)  go to 200

!.......................................................................
!     Decide which radial bin the source point
!     is in:
!.......................................................................

      if(ibin2 == 2.or.ibin2 == 4)  go to 130

!.......................................................................
!     ibin2 is equal to 1 or 3. Thus at previous step the bin disignator
!     was in a decreasing mode.
!     Check if in the same bin as previous step.
!.......................................................................

      rs1=rs-rb(ibin1)
      rs2=rs-rb(ibin1-1)
      if(rs1*rs2 <= 0..and.rs1 /= zero)  go to 150

!.......................................................................
!     Have changed bins.
!.......................................................................

      if(rs1 >= 0.)  go to 115
!.......................................................................
!     Continuing in decreasing mode.
!.......................................................................
      ibin1=ibin1-1
      if(ibin1 < 1)  stop 'stop 1 in tdnpa0'
      go to 150
!..................................................................
!     Have changed directions in minor radius
!..................................................................

115   ibin2=ibin2+1
      ibin1=ibin1+1
      go to 150

!..................................................................
!     ibin2 is equal to 2 or 4.  At previous step bin designator was in
!     increasing mode.
!     Check if source is in same bin as previous step.
!..................................................................

130   rs1=rs-rb(ibin1-1)
      rs2=rs-rb(ibin1)
      if(rs1*rs2 <= 0..and.rs2 /= zero)  go to 150

!.......................................................................
!     Have changed bins
!.......................................................................

      if(rs1 < 0.0)  go to 135

!.......................................................................
!     Continuing on is same direction
!.......................................................................

      ibin1=ibin1+1
      if(ibin1 > lrzmax)  stop 'stop 2 in tdnpa0'
      go to 150

!.......................................................................
!     Have changed directions
!.......................................................................

135   ibin2=ibin2+1
      ibin1=ibin1-1

!.......................................................................
!     Add in ds, and increment weighted angles.
!.......................................................................
150   if(ibin2 > 4)  stop 'stop 3 in tdnpa0'
      sxry(ibin1,ibin2)=sxry(ibin1,ibin2)+ds
!.......................................................................
!     Angle between viewing dirn. and toroidal (approx. b-field) direction
!     (Detector views sxr's emitted towards it).
!.......................................................................

      angle=acos(-sin(phis)*alphad(1)+cos(phis)*alphad(2))
      sang(ibin1,ibin2)=sang(ibin1,ibin2)+ds*angle

!.......................................................................
!     Poloidal angle
!.......................................................................

      arg1=xs_(3)
      arg2=sqrt(xs_(1)**2+xs_(2)**2)-radmaj
      if(arg1 == zero .and. arg2 == zero)  then
        polang=0.
      else
        polang=atan2(arg1,arg2)
      endif

!.......................................................................
!     assume up-down symmetry
!.......................................................................

      polang=abs(polang)
      if(polang > pi)  polang=pi
      spol(ibin1,ibin2)=spol(ibin1,ibin2)+ds*polang

!.......................................................................

!.......................................................................
!     If non-circular:   (Only checked out implementation for NPA.)
!.......................................................................

    else  ! eqmod.ne.disabled

      if ((psimag-psilim) <= zero) stop 'psimag.lt.psilim in tdnpa0'
      tr(0)=zero
      do l=1,lrzmax
        tr(l)=psimag-psivalm(l)  !Increases from 0. to psimag-psilim at edge.
      end do
      xx=xs_(1)
      yy=xs_(2)
      rr=sqrt(xx**2+yy**2)
      zz=xs_(3)
!.......................................................................
!     Check if on eqdsk grid
!.......................................................................

      iongrid=0
      if ((rr < er(nnr).and. rr > er(1)) .and. &
           (zz < ez(nnz).and.zz > ez(1))) iongrid=1
      if (iongrid == 0) go to 165
!.......................................................................
!     Minor radius of source point
!.......................................................................

      ppsi=terp2(rr,zz,nnr,er,nnz,ez,epsi,epsirr,epsizz, &
        epsirz,nnra,0,0)
      apsi=psimag-ppsi     !Increases from 0. to psimag-psilim at edge.
      apsi=max(apsi,zero)  !Sometimes there might be a small
                           !error in psimag causing a problem
                           !near the magnetic axis [BH, 121115].

!.......................................................................
!     Continue stepping inwards until the plasma is entered,
!     or more than 1000/fds_npa steps are taken.
!.......................................................................

165   if(istep > (1000/fds_npa).and.istart == 1)  then
        if (lroot) write(*,*) 'Warning: npa sightline',nn, &
                   " missed or didn't reach plasma"
        cycle
      endif
      if(((iongrid == 0).or.(ppsi <= psilim)).and. &
                                          istart == 1)  go to 100
      !Correction, similar to YuP[2021-11-05] in tdsxr0:
      !YuP[2023-08-10] Flaw in logic: assumes that the sightline
      !enters plasma at psi=psilim surface,
      !which is outside of rya(lrzmax).
      !The procedure below is checking
      !where the point is relative to bracket [tr(lrz-1); tr(lrz)]
      !while it is not there yet. As a result,
      !the value of ibin1+1 will exceed lrzmax.
      !Temporary fixed it by adding a limit
      !ibin1=min(ibin1,lrzmax)  [see below, after label 170]

      istart=0  ! in the plasma, i.e., no longer starting.

!.......................................................................
!     Exit from this loop if the source point leaves the plasma.
!.......................................................................

      if(ppsi <= psilim)  go to 200

!.......................................................................
!     Decide which radial bin the source point
!     is in:
!.......................................................................

      if(ibin2 == 2.or.ibin2 == 4)  go to 180

!.......................................................................
!     ibin2 is equal to 1 or 3. Thus at previous step the bin designator
!     was in a decreasing mode.
!     Check if in the same bin as previous step.
!.......................................................................

      rs1=apsi-tr(ibin1)     !  ibin1 is initialized = lrzmax
      rs2=apsi-tr(ibin1-1)
      if(rs1*rs2 <= 0..and.rs1 /= zero)  go to 190

!.......................................................................
!     Have changed bins.
!.......................................................................

      if(rs1 >= zero)  go to 170  ! Changed to increasing mode
!.......................................................................
!     Continuing in decreasing mode.
!.......................................................................
      ichangebin13=1 !cVT
      ibin1=ibin1-1
      if(ibin1 < 1)  stop 'stop 4 in tdnpa0'
      go to 190
!.......................................................................
!     Have changed directions in minor radius
!.......................................................................

170   ibin2=ibin2+1
      ibin1=ibin1+1
      iclass12=1 !cVT
      !Correction, similar to YuP[2021-11-05] in tdsxr0:
      ibin1=min(ibin1,lrzmax) !YuP[2023-08-10] added
      if(ibin1 > lrzmax)then
        if (lserial) write(*,*)' tdnpa0/170: rs1,rs2=',rs1,rs2, ibin1,ibin2
        stop 'stop 170/ibin1>lrz in tdnpa0'
      endif

      go to 190

!.......................................................................
!     ibin2 is equal to 2 or 4.  At previous step bin designator was in
!     increasing mode.
!     Check if source is in same bin as previous step.
!.......................................................................

180   rs1=apsi-tr(ibin1-1)
      rs2=apsi-tr(ibin1)
      if(rs1*rs2 <= zero.and.rs2 /= zero)  go to 190

!.......................................................................
!     Have changed bins
!.......................................................................

      if(rs1 < zero)  go to 185

!.......................................................................
!     Continuing on in same direction
!.......................................................................
      ichangebin24=1 !cVT
      ibin1=ibin1+1
      !Correction, similar to YuP[2021-11-05] in tdsxr0:
      ibin1=min(ibin1,lrzmax) !YuP[2023-08-10] added
      if(ibin1 > lrzmax)  stop 'stop 5 in tdnpa0'
      go to 190

!.......................................................................
!     Have changed directions
!.......................................................................

185   ibin2=ibin2+1
      ibin1=ibin1-1
      iclass23=1 !cVT

!.......................................................................
!     Add in ds, and increment weighted angles.
!.......................................................................

190   if(ibin2 > 4)  stop 'stop 6 in tdnpa0'
      sxry(ibin1,ibin2)=sxry(ibin1,ibin2)+ds ! cumulative length (cms)
                                             ! in each radial bin.
      do ien=1,nen_npa

!VT check bin changes and increment attenuation factor depending on case
!VT stoplamda stands for lamda and it's the mean-free path for a
!VT flux surface as a function of neutral energy (n_en)
        if (iclass12 == 1) then !changed ibin2, class from 1 to 2  or 3 to 4
          atten(ibin1,ibin2,ien)=ds/stoplamda(ibin1,ien) &
            +atten(ibin1-1,ibin2-1,ien)  !going from into plasma to out...
!VT                                     ibin1 flux sufrace now going up
!     1     energy bin:',en_m(ien),atten(ibin1-1,ibin2-1,ien)
        elseif (iclass23 == 1) then !changed ibin2, class from 2 to 3
          atten(ibin1,ibin2,ien)=ds/stoplamda(ibin1,ien) &
            +atten(ibin1+1,ibin2-1,ien) !going from out of plasma to in
!VT                         again...inbin flux sufraces now going down

!     1     bin:',en_m(ien),atten(ibin+1,ibin2-1,ien)

        elseif (ichangebin13 == 1) then !decreasing ibin1, in class 1 or 3
          atten(ibin1,ibin2,ien)=ds/stoplamda(ibin1,ien) &
             +atten(ibin1+1,ibin2,ien) !get result from last flux surface

        elseif (ichangebin24 == 1) then !increasing ibin1, in class 2 or 4
          atten(ibin1,ibin2,ien)=ds/stoplamda(ibin1,ien) &
            +atten(ibin1-1,ibin2,ien) !get result from last flux sufrace

        else !no change in bins or direction
          atten(ibin1,ibin2,ien)=ds/stoplamda(ibin1,ien) &
            +atten(ibin1,ibin2,ien)
        endif

      end do

      iclass12=0
      iclass23=0
      ichangebin13=0
      ichangebin24=0

!VT........................................................................

!.......................................................................
!     Angle between (negative) viewing dirn, and b-field direction,
!     (considering b-field oriented with positive toroidal component).
!     (Detector views sxr's emitted towards it).
!.......................................................................

!.......................................................................
!     Determine the pitch angle (cos(theta)) at birth. Compute
!     B dot v / mag B/ mag v
!.......................................................................

      dpsidr=terp2(rr,zz,nnr,er,nnz,ez,epsi,epsirr,epsizz, &
        epsirz,nnra,1,0)
      dpsidz=terp2(rr,zz,nnr,er,nnz,ez,epsi,epsirr,epsizz, &
        epsirz,nnra,0,1)

!.......................................................................
!     Determine f(psi)
!.......................................................................

      call eqfpsi(ppsi,fpsi_,fppsi_)
      fpsi_=abs(fpsi_)

!.......................................................................
!     Determine components of B.
!.......................................................................
!BHandYuP110715: Account for bsign/cursign
      xcomp=(-cursign*dpsidz*xx-bsign*fpsi_*yy)/rr**2
      ycomp=(-cursign*dpsidz*yy+bsign*fpsi_*xx)/rr**2
      zcomp=+cursign*dpsidr/rr

!.......................................................................
!     Compute the dot product and the cosine
!.......................................................................

      dotprd=-(xcomp*alphad(1)+ycomp*alphad(2)+zcomp*alphad(3))
      bbmag=sqrt(xcomp**2+ycomp**2+zcomp**2)
!BHandYuP110715: cospitch measured with vpar pos in pos vphi dirn
!BHandYuP110715: (CCW dirn viewed from top).
      cospitch=bsign*dotprd/bbmag
      cospitch=max(cospitch,-1.d0) ! to be sure cos>=-1
      cospitch=min(cospitch,+1.d0) ! to be sure cos<=+1
      sinpitch=sqrt(1.d0-cospitch**2)
      angle=acos(cospitch)
      sang(ibin1,ibin2)=sang(ibin1,ibin2)+ds*angle

!.......................................................................
!     Poloidal angle   (rmag is major radius of magnetic axis).
!.......................................................................

      arg1=zz-zmag
      arg2=rr-rmag
      if(arg1 == zero .and. arg2 == zero)  then
        polang=0.
      else
        polang=atan2(arg1,arg2)
      endif

!.......................................................................
!     assume up-down symmetry
!.......................................................................

      polang=abs(polang)
      if(polang > pi)  polang=pi
      spol(ibin1,ibin2)=spol(ibin1,ibin2)+ds*polang

!.......................................................................
!     end of circular/non-circular if-statement
!.......................................................................

    endif

!.......................................................................
!     Radial bin.
!.......................................................................

    ibin(ibin1,ibin2)=ibin1
    go to 100

!.......................................................................
!     *******Have finished sightline and attenuation determination******
!.......................................................................

200 continue

!.......................................................................
!     Obtain weighted angle between viewing and toroidal directions,
!     and poloidal angle, in each of the lrzmax radial bins.
!.......................................................................

    do j=1,ibin2  ! Radial bin class, ibin2.le.4
      do i=1,lrzmax
        if(sxry(i,j) == zero)  cycle
        sang(i,j)=sang(i,j)/sxry(i,j)
        spol(i,j)=spol(i,j)/sxry(i,j)
        if (spol(i,j) > pi) spol(i,j)=pi
      end do
    end do

!.......................................................................
!     Obtain energy flux for each energy and sightline
!.......................................................................

    call bcast(emitnpa,zero,nen_npa*npaproc)
    call bcast(efluxwk(1,1),zero,nen_npa*lrzmax)

!       set atten bins that will be double counted to some
!       very high attenuation

    atten(1,2,:)=100
    atten(lrzmax,3,:)=100
    atten(1,4,:)=100

    lsav=l_
    !$omp parallel private(i,j,kk,ien,emitnpa)
    call tmr_start(kt_npa)
    !$omp do schedule(dynamic)
    do i=1,lrzmax   !lrzmax
      if (mpi_worker(i) /= mpirank) cycle
      do j=1,ibin2  ! Radial bin class, ibin2.le.4
        if(sxry(i,j) == zero)  go to 311
!     Obtain neutral emittance emitnpa (#/sec*cm**3*ster*eV),
!     for each npa_process().
!     enn density pertains to each npa_process(), generally
!     a namelist input neutral density.  For npa_process(5)=
!     'radrecom', enn(1:lrzmax,5) is set to the electron density.
        call tdnpa(vel,sang(i,j),ibin(i,j),spol(i,j), &
             sigmanpa,emitnpa)
        do kk=1,npaproc
          do ien=1,nen_npa
!     VT specifically prohibit double counting of l=1 surface
!     VT.......... have to interpolate values for emitnpa since the grid
!     VT           for emitnpa is velocity and we want energy....

            if (npa_process(kk) /= 'notset') then
              if (atten_npa == "enabled") then
                efluxwk(ien,i)= efluxwk(ien,i)+ &
                    enn(ibin(i,j),kk) &
                    *sxry(i,j)*emitnpa(ien,kk)*exp(-atten(i,j,ien))
              else
                efluxwk(ien,i)= efluxwk(ien,i)+ &
                    enn(ibin(i,j),kk) &
                    *sxry(i,j)*emitnpa(ien,kk)
              endif
            endif  ! On npa_process(kk)
!     VT................................................................

          end do !ien=1,nen_npa
        enddo  ! kk=1,npaproc

311     continue
      enddo ! j=1,ibin2
    enddo ! i=1,lrzmax
    !$omp end do nowait
    call threads_wait
    call tmr_stop(kt_npa)
    !$omp end parallel
    call tdnflxs(lsav)

    do i=1,lrzmax ! every rank gets the results of the others
      call mpi_share_r(efluxwk(1,i),nen_npa,mpi_worker(i))
    enddo

    call bcast(eflux_npa(1,nn),zero,nen_npa)

    do ien=1,nen_npa  ! for each energy bin
      do i=1,lrzmax ! sum-up contributions from all flux surfaces
        eflux_npa(ien,nn)=eflux_npa(ien,nn)+ efluxwk(ien,i)
      enddo ! i=1,lrzmax
    enddo ! ien=1,nen

!.......................................................................
!     Integrate energy flux spectra from enmin_npa to enmax_npa.
!     Assume the flux varies as exp(-e/t) between flux values,
!     to improve accuracy.
!.......................................................................

    inegsxr(nn)=nen_npa
    efluxt(nn)=0.0
    do i=1,nen_npa
      if (eflux_npa(i,nn) <= zero) then
        inegsxr(nn)=i-1
        go to 402
      endif
!BH100811  Added following line.
      if (i == nen_npa) go to 402
!BH100419:  Wonder why I have this (also in tdsxr0.f90)??
!BH100811:  An answer:  get out-of-bounds for i=nen_npa.

!         Avoid some overflows:
      if(eflux_npa(i+1,nn) < zero) go to 402
      if (eflux_npa(i,nn) < em100*em100) cycle
!BH160507 Allowing for possible increase in eflux_npa with en.
!BH160507 Could modify to fork with eflux_npa(i:i+1) are too close
      if(eflux_npa(i,nn) <= eflux_npa(i+1,nn))  go to 401
      if(eflux_npa(i+1,nn) == zero)  go to 401

      t=(en_(i+1)-en_(i))/log(eflux_npa(i,nn)/eflux_npa(i+1,nn))
      efluxt(nn)=efluxt(nn)+t*(eflux_npa(i,nn)-eflux_npa(i+1,nn)) &
        *1.e3
      cycle
401   efluxt(nn)=efluxt(nn)+eflux_npa(i,nn)*(en_(i+1)-en_(i))*1.e3
    end do
402 continue

    icall="notfirst"

!.......................................................................
!*********END loop over viewing angles      **************************
!.......................................................................

  end do

!.......................................................................
!     Plot eflux_npa........
!.......................................................................

  nenaa=nen_npa
!BH100418:  copied following call here.  Probably should restore
!BH100418:  icall logic for npa....

!BH100418: Follwing call to tdsxrplt was commented out by VT

!BH100418: Normalize nps flux

!     iplt3d set in tdchief
!YuP[2022-03-20] Removing iplotsxr.eq.'yes'
!YuP Looks like it got here by mistake. No handle to iplotsxr
  if (iplt3d /= 0 .or. n == 0 .or. n == nstop &
       .and. (iplotnbi == 'yes')  ) then
    call tdsxrplt(en_,eflux_npa,nen_npa,nenaa, &
         efluxt,nv_npa,inegsxr,softxry,npa_diag,lnwidth)

!.......................................................................
!     Plot NPA view cords in poloidal cross-section, if eqmod="enabled"
!.......................................................................

    if (eqmod == "enabled") then
      nv=nv_npa
      call tdsxrvw(tempp4,tempp5,tempp6)
      call pltf_view(2,tempp4,tempp5,tempp6,lensxr,nv_npa)
    endif
  endif ! On iplt3d, etc.

  deallocate(tempp4,tempp5,tempp6,STAT=istat1)

!.......................................................................
!     Put eflux_npa into eflux in order to pass the data to netcdfrw2.
!     (It would be cleaner to put eflux_npa in common, as done for
!     eflux.  BH100816)
!.......................................................................

  do nn=1,nv_npa
    do ien=1,nen_npa
      eflux(ien,nn)=eflux_npa(ien,nn)
    enddo
  enddo

  return
end subroutine tdnpa0

end module tdnpa0_mod
