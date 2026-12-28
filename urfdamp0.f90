module urfdamp0_mod
  use bcast_mod, only: bcast
  use urfdamp1_mod, only: urfdamp1
  use urfdamp2_mod, only: urfdamp2
  use urfdampa_mod, only: urfdampa
  implicit none
  private
  public :: urfdamp0

contains

subroutine urfdamp0(irfpwr,kopt)
  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use mpi_m
  use timers_m
  use urf_m
  integer :: iown, nel
  integer :: irfpwr, kopt
  integer :: iray, is, ism, itme, itme1, jtm, kk, kkk, krf, krfmode, ktype, l, lk, &
    lrl, maxmodes
  real(dp) :: pwrfrac, pwrscalet, urfpwrt

!..................................................................
!     This routine calculates the power flowing along each ray
!     accounting for the damping, starting from an edge value
!     equal to (1/2)**irfpwr*(initialized input value).
!
!     kopt  .ne. 2: Modify local power according to power already
!     damped along the ray
!     =   2: Keep delpwr as initially given. Used for diagnostic rerun
!
!     Reminder:
!        mrf= number of rf "types"
!        mrfn= number of rf "modes" (sum over mrf of the nharms())
!        irfn(1:mrf)=  rf mode index (in 1:mrfn) of the lowest
!                      harmonic for each wave type
!        irfm(1:mrf)=  number of modes for each distinct wave
!                      type (where there may be more than one
!                      identical wave file applied to multiple
!                      species.
!        irffile(1:mrf)= "separate", "combine1", or "combine2",
!                      indicating separate, first of series of
!                      identical files applied to different
!                      species, continuation of the identical files
!                      applied to different species.
!..................................................................

  call bcast(powrft(1),zero,lrzmax)
  call bcast(powurf(0),zero,nmodsa+1)
  call bcast(powurfc(0),zero,nmodsa+1)
  call bcast(powurfl(0),zero,nmodsa+1)
  call bcast(powrf(1,1),zero,lrza*nmodsa)
  call bcast(powrfc(1,1),zero,lrza*nmodsa)
  call bcast(powrfl(1,1),zero,lrza*nmodsa)
  call bcast(powurfi(0,0),zero,(lrza+1)*(nmodsa+1))

  call bcast(urfpwr(1,1,1),zero,nrayelts*nrayn*mrfn)
  call bcast(urfpwrc(1,1,1),zero,nrayelts*nrayn*mrfn)
  call bcast(urfpwrl(1,1,1),zero,nrayelts*nrayn*mrfn)
  call bcast(scalurf,one, nrayelts*nrayn*mrfn)

  do krfmode=1,mrfn ! loop over wave modes.
!..................................................................
!     Apply collisional or added linear damping to first harmonic
!     of separate wave types.
!     Indicate whether this wave mode, krfmode, corresponds to the
!     lowest harmonic for a ray type (lk=1, if yes).
!..................................................................
    lk=0
    do ktype=1,mrf ! loop over wave types.
      if (krfmode == irfn(ktype)) lk=1
    enddo
!..................................................................
!     Get damping coefficients for all the ray elements
!..................................................................
    if (lk == 1) call urfdampa(krfmode) !collisional or added linear
         ! damping: urfpwrc(is,iray,krfmode) urfpwrl(is,iray,krfmode)
  enddo

  if (n >= nondamp) then
    do krfmode=1,mrfn ! loop over wave modes.
      if (n > 0 .and. urfdmp == "secondd") then
        call tmr_start(kt_urfdamp2)
        call urfdamp2(krfmode)
        call tmr_stop(kt_urfdamp2)
      else
        call tmr_start(kt_urfdamp1)
        call urfdamp1(krfmode)
        call tmr_stop(kt_urfdamp1)
      endif
    end do ! krfmode=1,mrfn ! loop over wave modes.
  endif

!     Each ray was done by one rank (urfdamp1, urfdamp2). Every rank gets
!     the results of the others.
  if (n >= nondamp .and. mpisize > 1) then
    do krf=1,mrfn
      do iray=1,nray(krf)
        iown=mpi_worker(iray+nrayn*(krf-1))
        nel=nrayelt(iray,krf)
        call mpi_share_r(urfpwr(1,iray,krf),nel,iown)
        call mpi_share_r(urfpwrc(1,iray,krf),nel,iown)
        call mpi_share_r(urfpwrl(1,iray,krf),nel,iown)
        call mpi_share_r(scalurf(1,iray,krf),nel,iown)
        call mpi_share_r(salphac(1,iray,krf),nel,iown)
      enddo
    enddo
  endif

!..................................................................
!
!     If nharms(1:mrf).gt.0, then power flow along delpwr for
!     the given wave type is calculated only for the lowest harmonic.
!     The resulting delpwr is copied to the harmonics
!     at end of subroutine.
!
!     Explanation of some of following variables:
!
!     delpwr(is=1:nrayelt(iray,krf),iray=1:nray(krf),krf=1:mrfn), where
!     mrfn=sum_over_wave_types(nharms), is the power flowing
!     along each ray (ergs/sec), for each mode krf.
!
!     urfpwr(is,iray,krf) is the fractional power absorbed by each
!     ray element, i.e., fraction of power flowing into the ray
!     element which is absorbed in the ray element.
!     In nharms=0,1 case, this is for each mode krf.
!     In nharms.gt.1 case, this is for each harmonic, krf=1:nharms.
!
!     urfpwrc(is,iray,krf) fractional collisional power absorption,
!     passed from ray tracing code.
!
!     urfpwrl(is,iray,krf) additional linear power absorption passed
!     from ray tracing code.
!
!     powrf(lr,krf) is the sum of urf power deposited from each mode
!     (or harmonic for nharms.gt.1) in each radial bin, divided
!     by bin volume. (watts/cm**3).
!
!     powrfc(lr,krf) collisional power/volume (watts/cm**3).
!
!     powrfl(lr,krf) additional linear power/volume (watts/cm**3).
!
!     powrft(lr) power per volume (watts/cm**3) summed over modes
!     or harmonics, dur to urf, collisional and add. linear abs.
!
!     powurf(0) total rf power summed over modes and radius
!     powurf(1:mrfn) total power summed over radius, for each
!     mode or harmonic.  (watts)
!
!     powurfi(0:lr,0:mrfn) partial powers integrated up to rho(lr).
!     powurf(krf)=powurfi(lrzmax,krf).    (watts)
!
!     powurfc(0) total coll. urf power summed over modes and radius
!     powurfc(1:mrfn) total coll. urf power summed over radius, for
!     each mode or harmonic. (watts)
!
!     powurfl(0:mrfn) ditto for urf linear power.
!..................................................................

!..................................................................
!     Calculate time-dependent pwrscalet, based on
!     nurftime,urftime(),pwrscale1()
!..................................................................

  if (nurftime <= 0) then
    pwrscalet=one
  else
    itme=1
    do jtm=1,nurftime
      if (timet >= urftime(jtm)) itme=jtm
    enddo
    itme1=itme+1
    if (itme < nurftime) then
      pwrscalet=pwrscale1(itme) &
           +(pwrscale1(itme1)-pwrscale1(itme)) &
           /(urftime(itme1)-urftime(itme)) &
           *(timet-urftime(itme))
    else
      pwrscalet=pwrscale1(nurftime)
    endif
  endif

  do ktype=1,mrf ! loop over wave types.
    krf=irfn(ktype) !index of lowest harmonic in 1:mrfn (all modes)
                    !for each ktype
!.......................................................................
!     Update power flowing along the rays using run indicator irffile,
!     set in urfread.
!
!     If irffile()="separate" and nharms(krf).gt.0,
!     then sum power absorption over harmonics
!     for the given wave type.
!
!     If irffile()="combine1"
!     then sum power absorption over all modes,
!     and set pwr absorption data for irffile()="combine2" files
!     equal to the "combined1" data.
!.......................................................................

    if (irffile(ktype) == "separate") then
      maxmodes=nharms(ktype)
    elseif (irffile(ktype) == "combine1") then
      maxmodes=irfm(ktype)
    elseif (irffile(ktype) == "combine2") then
      cycle  !i.e., finished with this distinct wave type
    endif

    if(kopt /= 2)then ! modify local power, and determine nrayelt0
      pwrfrac=0.5**irfpwr*pwrscale(ktype)*pwrscalet
      powray=0.d0
      do iray=1,nray(krf)
        nrayelt0(iray,krf)=nrayelt(iray,krf)
        delpwr(1,iray,krf)=pwrfrac*delpwr0(iray,krf) ! is=1
        powray=powray+delpwr(1,iray,krf) ! Not used???
        if(nrayelt(iray,krf) >= 2)  then ! A normal long ray
          do is=2,nrayelt(iray,krf)
            ism=is-1
            urfpwrt=0.d0
            do kk=1,MAX(1,maxmodes) ! if maxmodes<1, then kk=1
              kkk=krf+kk-1 !mode index
              urfpwrt= urfpwrt + urfpwr(ism,iray,kkk) &
                      +urfpwrc(ism,iray,kkk)+urfpwrl(ism,iray,kkk)
            enddo ! kk=1,MAX(1,maxmodes)
            ! Redefine delpwr in this element through the previous:
            delpwr(is,iray,krf)=delpwr(ism,iray,krf)*(1.d0-urfpwrt)
            !!!!!!! here some of delpwr may become <0, because urfpwr>1.
            !(but normally, urfpwr<<1.)
            if(delpwr(is,iray,krf) <= 1.d-6*delpwr(1,iray,krf))then
              ! The left-over power in the ray element is negligible
              delpwr(is:nrayelt(iray,krf),iray,krf)=em100
              nrayelt0(iray,krf)=ism ! The last element where power is still not small
              if(istarts(iray,krf) == 1)  istarts(iray,krf)=-1
              ! Finished with this ray, go to next ray:
              go to 22  !!!!!!! this jump also happens when delpwr<0
            endif
          enddo ! is
22        continue   ! for skipping all the rest ray-elements
        else ! A short(one point) ray :
          delpwr(1,iray,krf)=em100
        endif
      enddo ! iray
    endif ! kopt=1

    if(kopt == 2)then !do NOT modify delpwr, only determine nrayelt0
      do iray=1,nray(krf)
        nrayelt0(iray,krf)=nrayelt(iray,krf)
        if(nrayelt(iray,krf) >= 2)  then ! A normal long ray
          do is=2,nrayelt(iray,krf)
            ism=is-1
            if(delpwr(is,iray,krf) <= 1.d-6*delpwr(1,iray,krf))then
              ! The left-over power in the ray element is negligible
              nrayelt0(iray,krf)=ism ! The last element where power is still not small
              if(istarts(iray,krf) == 1)  istarts(iray,krf)=-1
              go to 23  ! Finished with this ray, go to next ray:
            endif
          enddo ! is
23        continue   ! for skipping all the rest ray-elements
        endif ! if nrayelt(iray,krf)=1, do nothing
      enddo ! iray
    endif ! kopt=2

    ! Now sum-up deposited RF powers, sum over rays and ray-elements
    do iray=1,nray(krf)
      do is=1,nrayelt0(iray,krf) ! up to the element where delpwr is still not too small
        lrl=lloc(is,iray,krf) ! Only for ZOW:
        !ZOW: one ray-element contributes to only one radial bin.
        do kk=1,MAX(1,maxmodes) ! if maxmodes<1, then kk=1
          kkk=krf+kk-1
          powrf(lrl,kkk)=powrf(lrl,kkk) &
            +delpwr(is,iray,krf)*urfpwr(is,iray,kkk)*1.d-7
          !YuP[02/08/2015] Correction for powrfc and powrfl: is->is-1
          !Should there be a factor of scalurf present?
          powrfc(lrl,kkk)=powrfc(lrl,kkk) &
            +delpwr(is,iray,krf)*urfpwrc(is,iray,kkk)*1.d-7
          powrfl(lrl,kkk)=powrfl(lrl,kkk) &
            +delpwr(is,iray,krf)*urfpwrl(is,iray,kkk)*1.d-7
        end do
      end do ! is=1,nrayelt0(iray,krf)
    end do ! do iray=1,nray(krf)

    ! Total powers (sum over radial index)
    do l=1,lrzmax
      do kk=1,MAX(1,maxmodes) ! if maxmodes<1, then kk=1
        kkk=krf+kk-1
        powurfi(l,kkk)=powurfi(l-1,kkk)+powrf(l,kkk)
        powurfi(l,0)=powurfi(l,0)+powurfi(l,kkk)
        powrf(l,kkk)=powrf(l,kkk)/dvol(l)  !Converted to pwr dens
        powrft(l)=powrft(l)+powrf(l,kkk) !Pwr dens summed on modes
        !-> Coll.damping, if any:
        ! Total coll.power (integral over rho and sum over modes):
        powurfc(0)=powurfc(0)+powrfc(l,kkk)
        ! Integral over rho, for each mode (Watts):
        powurfc(kkk)=powurfc(kkk)+powrfc(l,kkk)
        powrfc(l,kkk)=powrfc(l,kkk)/dvol(l) ! watt/cm^3
        !-> Linear damping, if any:
        powurfl(0)=powurfl(0)+powrfl(l,kkk)
        powurfl(kkk)=powurfl(kkk)+powrfl(l,kkk)
        powrfl(l,kkk)=powrfl(l,kkk)/dvol(l)
      end do ! kk=1,maxmodes
    end do ! l=1,lrzmax
    do kk=1,MAX(1,maxmodes) ! if maxmodes<1, then kk=1
      kkk=krf+kk-1
      powurf(kkk)=powurfi(lrzmax,kkk)
    end do ! kk=1,maxmodes
    powurf(0)=powurfi(lrzmax,0)

    if (maxmodes > 1) then
      do kk=2,maxmodes
        kkk=krf+kk-1
        call dcopy(nrayn*nrayelts,delpwr(1,1,krf),1,delpwr(1,1,kkk),1)
        do iray=1,nrayn
          nrayelt0(iray,kkk)=nrayelt0(iray,krf)
        enddo
      end do ! kk=1,maxmodes
    endif

  end do ! do ktype=1,mrf

501 continue ! After end of do 500 ! (Not used)

!...................................................................

  return
end subroutine urfdamp0

end module urfdamp0_mod
