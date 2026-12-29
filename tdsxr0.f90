module tdsxr0_mod
  use bcast_mod, only: bcast
  use eqfpsi_mod, only: eqfpsi
  use tdsetsxr_mod, only: tdsetsxr
  use pltfile_mod, only: pltf_view
  use tdsxr_mod, only: tdsxr
  use tdsxrplt_mod, only: tdsxrplt, tdsxrvw
  use tdnflxs_mod, only: tdnflxs
  implicit none
  private
  public :: tdsxr0

contains

subroutine tdsxr0(rb,ene,icall,iplotsxr)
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
  use sxr_m
  use work_m
  integer :: i, ibin1, ibin2, ien, iistep, iongrid, istart, istat1, istat4, istat5, &
    istat6, istep, itempp, j, l, lsav, nenaa, nn
  real(dp) :: angle, apsi, arg1, arg2, bbmag, cospitch, dedotee, dedotei, den, dotprd, &
    dpsidr, dpsidz, ds, phis, polang, ppsi, rr, rs, rs1, rs2, s, sinpitch, t, terp2, &
    xcomp, xx, ycomp, yy, zcomp, zz

!.......................................................................
!     This subroutine calculates and plots a SXR energy spectrum.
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
!
!
!     rb=array of minor radius bin boundaries from 0. to radmin, in cms.
!        It is only used in the circular plasma case, and/or for
!        determination of the step size along the sight line for
!        both circ and eqdsk equilibria.
!     Dimension is 0:lrzmax.
!     zeff=array of effective charge, dimension lrzmax.
!     nv = number of viewing chords.
!     x_sxr(1:nv) = x-coordinate of detector
!     z_sxr(1:nv) = z-coordinate of detector
!
!     if x_sxr(1) and z_sxr(1) are both zero, then rd,thetd are used instead
!
!     rd(1:nv) = minor radius of detector (cms.),  .ge.radmin.
!     thetd(1:nv) = poloidal location of detector (radians).
!     thet1(1:nv) =angle in the poloidal plane including the
!          antenna, measured from the z-axis (degs).
!     thet2(1:nv) = toroidal angle of the viewing coord, measured
!           from the x-z plane (y=0.) in right-hand-sense with
!           respect to the z-axis direction (degs).
!     We have detector direction vector x,y,z-components:
!           detec_x=sin(thet1)*cos(thet2)
!           detec_y=sin(thet1)*sin(thet2)
!           detec_z=cos(thet2)
!     enmin,enmax= are minimum and maximum detector energies (keV).
!       (same for all chords).
!     fds= specifies the step size along the viewing cord, as a fraction
!     of the average radial width of each radial bin (0.2 is a
!     reasonable value).
!
!     icall=  "first" means set up the time-independent and viewing
!     chord-independent piece of the sxr diagnostic, otherwise skip it.
!     icall will be reset to "notfrst", upon exit from this subroutine.
!
!     Ionic charge in included in the cross-section calculation using
!     the input variable zeff(lr_).
!.......................................................................

  character(8) :: icall,iplotsxr,icalls
  real(dp) :: rb(0:lrzmax),ene(lrzmax)
  real(dp) :: efluxwk(nen,lrzmax)  ! local working array
  real(dp), allocatable, dimension(:) :: tempp4,tempp5,tempp6

  if(nv > nva) stop 'nv.gt.nva in tdsxr0'

!.......................................................................
!     Allocate temporary storage, to be deallocated at end of subroutine
!.......................................................................
  itempp=int(100*lrzmax*nv/fds)
  allocate(tempp4(itempp),STAT=istat4)
  allocate(tempp5(itempp),STAT=istat5)
  allocate(tempp6(itempp),STAT=istat6)
  if (istat4 /= 0 .or. istat5 /= 0 .or. istat6 /= 0) then
    STOP 'tdsxr0: tempp4-tempp6 allocation problem'
  endif
!.......................................................................

  icalls=icall
  iistep=0

!.......................................................................
!*********loop over viewing angles      **************************
!.......................................................................
  do nn=1,nv

!.......................................................................
!     Start source at detector position and calculate viewing cosines
!.......................................................................

    xs_(2)=0.0
    if (x_sxr(1) == zero .and. z_sxr(1) == zero) then
      xs_(1)=radmaj+rd(nn)*cos(thetd(nn)*pio180)
      xs_(3)=rd(nn)*sin(thetd(nn)*pio180)
    else
      xs_(1)=x_sxr(nn)
      xs_(3)=z_sxr(nn)
    endif
!.......................................................................
!     Calculate viewing cosines.
!.......................................................................

    alphad(1)=sin(thet1(nn)*pio180)*cos(thet2(nn)*pio180)
    alphad(2)=sin(thet1(nn)*pio180)*sin(thet2(nn)*pio180)
    alphad(3)=cos(thet1(nn)*pio180)

!.......................................................................
!     Stepping along the sightline obtaining distance in each radial
!     bin, the weighted angle with respect to the b-field, and the
!     average polidal position in the radial bin....
!.......................................................................

    if(fds >= 1.)  stop 'fds step size in sxr too large'
    ibin1=lrzmax
    ibin2=1

!.......................................................................
!     ibin1= the radial bin of the source point along the viewing cord,
!     numbered from 1 for the bin with inner edge at the magnetic
!     axis, to lrzmax for the bin with outer limit equal to radmin.
!     (Bin ibin occupies the region from .ge.rb(ibin-1) to
!     .lt.rb(ibin)).
!     Emission will only be calculated for each crossing of a radial
!     bin.  Need to keep track of several possible crossings per bin.
!     ibin2= refers to successive classes of radial motion along the
!     viewing cord.
!     = 1, then this is first pass from larger to smaller minor radius.
!       2, minor radius is increasing as the viewing cord is transitted
!       3, viewing cord has not passed out of the plasma, and the
!          minor radius is decreasing.
!       4, minor radius increasing again.
!.......................................................................

    s=0.0
    istart=1
    istep=0
    do j=1,4
      do i=1,lrzmax
        ibin(i,j)=0
        sxry(i,j)=0.0
        sang(i,j)=0.0
        spol(i,j)=0.0
      end do
    end do

!.......................................................................
!     main loop for determination of view chord increments
!.......................................................................

100 continue

    ds=fds*min(rb(ibin1)-rb(ibin1-1),(rb(ibin1)-rb(0))/lrzmax)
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
      stop 'tdsxr0: TOO MANY STEPS to save in SXR cords'
    endif

!.......................................................................
!     Toroidal angle of source point
!.......................................................................

    phis=atan2(xs_(2),xs_(1))

!.......................................................................
!     Beginning of if-statement for circular/noncircular
!     Non-circular (eqmod.eq."enabled") case starts at line 349.
!.......................................................................

    if (eqmod /= "enabled")  then

!.......................................................................
!     Minor radius of source point
!.......................................................................

      rs=sqrt((xs_(1)-radmaj*cos(phis))**2 &
        +(xs_(2)-radmaj*sin(phis))**2 +xs_(3)**2)

!.......................................................................
!     Continue stepping inwards until the plasma is entered,
!     or more than 1000/fds steps are taken.
!.......................................................................

!BH180207: Needed a few more steps for a difficult case.
      if(istep > (2000/fds).and.istart == 1)  then
        if (lroot) write(*,*) 'Warning: SXR sightline',nn, &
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
      if(ibin1 < 1)  stop 'stop 1 in tdsxr0'
      go to 150
!..................................................................
!     Have changed directions in minor radius
!..................................................................

115   ibin2=ibin2+1
      ibin1=ibin1+1
      if(ibin1 > lrzmax)  stop 'stop 115/ibin1>lrz in tdsxr0'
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
      if(ibin1 > lrzmax)  stop 'stop 2 in tdsxr0'
      go to 150

!.......................................................................
!     Have changed directions
!.......................................................................

135   ibin2=ibin2+1
      ibin1=ibin1-1

!.......................................................................
!     Add in ds, and increment weighted angles.
!.......................................................................
150   if(ibin2 > 4)  stop 'stop 3 in tdsxr0'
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
!     If non-circular:
!.......................................................................

    else

      if ((psimag-psilim) <= 0.0) stop 'psimag.lt.psilim in tdsxr0'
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
!     or more than 1000/fds steps are taken.
!.......................................................................

!BH180207: Needed a few more steps for a difficult case.
165   if(istep > (2000/fds).and.istart == 1)  then
        if (lroot) write(*,*) 'Warning: SXR sightline',nn, &
                   " missed or didn't reach plasma"
        cycle
      endif

      if(((iongrid == 0).or.(ppsi <= psilim)).and. &
                                          istart == 1)  go to 100
      !YuP[2021-11-05] Flaw in logic: assumes that the sightline
      !enters plasma at psi=psilim surface,
      !which is outside of rya(lrzmax).
      !The procedure below is checking
      !where the point is relative to bracket [tr(lrz-1); tr(lrz)]
      !while it is not there yet. As a result,
      !the value of ibin1+1 will exceed lrzmax.
      !Temporary fixed it by adding a limit
      !ibin1=min(ibin1,lrzmax)  [see below, after label 170]

      istart=0  ! in the plasma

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
      if(rs1*rs2 <= zero.and.rs1 /= zero) go to 190 !in [ibin1,ibin1+1)

!.......................................................................
!     Have changed bins.
!.......................................................................

      if(rs1 >= zero)  go to 170  ! Changed to increasing mode
!.......................................................................
!     Continuing in decreasing mode.
!.......................................................................
      ibin1=ibin1-1
      if(ibin1 < 1) then
        stop 'stop 4 in tdsxr0'
      endif
      go to 190

!.......................................................................
!     Have changed directions in minor radius
!.......................................................................
170   ibin2=ibin2+1
      ibin1=ibin1+1
      ibin1=min(ibin1,lrzmax) !YuP[2021-11-05] added
      if(ibin1 > lrzmax)then
        if (lserial) write(*,*)' tdsxr0/170: rs1,rs2=',rs1,rs2, ibin1,ibin2
        stop 'stop 170/ibin1>lrz in tdsxr0'
      endif
      go to 190

!.......................................................................
!     ibin2 is equal to 2 or 4.  At previous step bin designator was in
!     increasing mode.
!     Check if source is in same bin as previous step.
!.......................................................................

180   rs1=apsi-tr(ibin1-1)
      rs2=apsi-tr(ibin1)
      if(rs1*rs2 <= zero .and. rs2 /= zero)  go to 190

!.......................................................................
!     Have changed bins
!.......................................................................

      if(rs1 < zero)  go to 185

!.......................................................................
!     Continuing on in same direction
!.......................................................................

      ibin1=ibin1+1
      ibin1=min(ibin1,lrzmax) !YuP[2021-11-05] added
      if(ibin1 > lrzmax)  stop 'stop 5 in tdsxr0'
      go to 190

!.......................................................................
!     Have changed directions
!.......................................................................

185   ibin2=ibin2+1
      ibin1=ibin1-1

!.......................................................................
!     Add in ds, and increment weighted angles.
!.......................................................................
190   if(ibin2 > 4)  stop 'stop 6 in tdsxr0'
      sxry(ibin1,ibin2)=sxry(ibin1,ibin2)+ds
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

      xcomp=(-cursign*dpsidz*xx-bsign*fpsi_*yy)/rr**2
      ycomp=(-cursign*dpsidz*yy+bsign*fpsi_*xx)/rr**2
      zcomp=+cursign*dpsidr/rr

!.......................................................................
!     Compute the dot product and the cosine
!.......................................................................

      dotprd=-(xcomp*alphad(1)+ycomp*alphad(2)+zcomp*alphad(3))
      bbmag=sqrt(xcomp**2+ycomp**2+zcomp**2)
!BHandYuP110715: cospitch measured with vpar pos in pos vphi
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
!     *******     Have finished sightline determination   ******
!.......................................................................

200 continue

!.......................................................................
!     Obtain weighted angle between viewing and toroidal directions,
!     and poloidal angle, in each or the lrzmax radial bins.
!.......................................................................

    do j=1,ibin2
      do i=1,lrzmax
        if(sxry(i,j) == zero)  cycle
        sang(i,j)=sang(i,j)/sxry(i,j)
        spol(i,j)=spol(i,j)/sxry(i,j)
        if (spol(i,j) > pi) spol(i,j)=pi
      end do
    end do

!.......................................................................
!     Integrations over velocity space for several detector energies.
!     Set up energies linearly from enmin to enmax.
!     (Check nen.le.nena)
!.......................................................................

    if(nen <= nena)  go to 299
    if (lroot) write(*,1000) nen, nena
1000 format("nen = ",i3, "is too large. Reset automatically to ",i5)
    nen=nena
299 den=(enmax-enmin)/(nen-1.)

    do ien=1,nen
      en_(ien)=enmin+(ien-1)*den

!.......................................................................
!     kev
!     Units of m0*c**2
!.......................................................................

      enk(ien)=en_(ien)/restmkev  !YuP[01-2011] was 512.

!.......................................................................
!     Legendre decomposition of XR cross sections due to ei  and ee
!     collisions.  Done only once for each energy.
!     Results stored in sigsxr(1:jx,1:msxr,1:nen,2) by sub tdsetsxr.
!.......................................................................

      if (icall == "first") call tdsetsxr(ien)
    end do ! ien=1,nen

!.......................................................................
!     Obtain energy flux for each energy and sightline
!.......................................................................

    call bcast(efluxwk(1,1),zero,nen*lrzmax)

    lsav=l_
    !$omp parallel private(i,j,ien,dedotei,dedotee)
    call tmr_start(kt_sxr)
    !$omp do schedule(dynamic)
    do i=1,lrzmax
      if (mpi_worker(i) /= mpirank) cycle
      do j=1,ibin2
        if(sxry(i,j) /= zero)  then
          do ien=1,nen !should be the innermost: setting plegg at ien=1
            call tdsxr(ien,sang(i,j),spol(i,j),ibin(i,j), &
                       dedotei,dedotee) !-> out
            efluxwk(ien,i)= efluxwk(ien,i)+ &
              1.6e-12*enk(ien)*sxry(i,j)*ene(ibin(i,j))* &
              (zeff(ibin(i,j))*dedotei +dedotee)
            ! efluxwk(ien,i): summation over j=1,ibin2 only
          enddo ! ien=1,nen
        endif
      enddo ! j=1,ibin2
    enddo ! i=1,lrzmax
    !$omp end do nowait
    call threads_wait
    call tmr_stop(kt_sxr)
    !$omp end parallel
    call tdnflxs(lsav)

    do i=1,lrzmax ! every rank gets the results of the others
      call mpi_share_r(efluxwk(1,i),nen,mpi_worker(i))
    enddo

    call bcast(eflux(1,nn),zero,nen)

    do ien=1,nen  ! for each energy bin
      do i=1,lrzmax ! sum-up contributions from all flux surfaces
        eflux(ien,nn)= eflux(ien,nn) + efluxwk(ien,i)
      enddo ! i=1,lrzmax
    enddo ! ien=1,nen

!.......................................................................
!     Integrate energy flux spectra from enmin to enmax.
!     Assume the flux varies as exp(-e/t) between flux values,
!     to improve accuracy.
!.......................................................................

    inegsxr(nn)=nen
    efluxt(nn)=0.0

    do ien=1,nen
      if (eflux(ien,nn) <= 0.) then
        inegsxr(nn)=ien-1
        go to 402
      endif
      if (ien == nen) go to 402

!         Avoid some overflows:
      if (eflux(ien+1,nn) < 0.) go to 402
      if (eflux(ien,nn) < em100*em100) cycle
!BH160507 Allowing for possible increase in eflux_npa with en.
!BH160507 Could modify to fork with eflux_npa(i:i+1) are too close
      if(eflux(ien,nn) <= eflux(ien+1,nn))  go to 401
      if(eflux(ien+1,nn) == zero)  go to 401

      t=(en_(ien+1)-en_(ien))/log(eflux(ien,nn)/eflux(ien+1,nn))
      efluxt(nn)=efluxt(nn)+t*(eflux(ien,nn)-eflux(ien+1,nn))*1.e3
      cycle
401   efluxt(nn)=efluxt(nn)+eflux(ien,nn)*(en_(ien+1)-en_(ien))*1.e3
    end do !   ien=1,nen
402 continue
!
    icall="notfirst"

!.......................................................................
!*********END loop over viewing angles      **************************
!.......................................................................

  end do ! nn=1,nv

!.......................................................................
!     Plot eflux........
!.......................................................................

  nenaa=nena
  if (iplotsxr == 'yes') &
      call tdsxrplt(en_,eflux,nen,nenaa, &
              efluxt,nv,inegsxr,softxry,npa_diag,lnwidth)

!.......................................................................
!     Plot SXR view cords in poloidal cross-section, if eqmod="enabled"
!.......................................................................

  if (eqmod == "enabled" .and. icalls == "first" .and. &
       iplotsxr == 'yes') then
    call tdsxrvw(tempp4,tempp5,tempp6)
    call pltf_view(1,tempp4,tempp5,tempp6,lensxr,nv)
  endif

  deallocate(tempp4,tempp5,tempp6,STAT=istat1)

  return
end subroutine tdsxr0

end module tdsxr0_mod
