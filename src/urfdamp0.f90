module urfdamp0_mod
  use bcast_mod, only: bcast
  use urfpass_mod, only: urfpass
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
  use urf_m
  integer :: irfpwr, kopt
  integer :: itme, itme1, jtm, kk, kkk, krf, ktype, l, maxmodes
  real(dp) :: pwrscalet, sumb
  real(dp), allocatable :: pray(:,:,:)

!..................................................................
!     This routine calculates the power flowing along each ray
!     accounting for the damping, starting from an edge value
!     equal to (1/2)**irfpwr*(initialized input value), and the
!     diffusion coefficients urfb and urfc. Both are done by urfpass,
!     for each wave type.
!
!     kopt  .ne. 2: Modify local power according to power already
!     damped along the ray
!     =   2: Keep delpwr as initially given. Used for diagnostic rerun
!
!     If nharms(1:mrf).gt.0, then power flow along delpwr for
!     the given wave type is calculated only for the lowest harmonic.
!     The resulting delpwr is copied to the harmonics.
!
!     Explanation of some of following variables:
!
!     delpwr(is=1:nrayelt(iray,krf),iray=1:nray(krf),krf=1:mrfn), where
!     mrfn=sum_over_wave_types(nharms), is the power flowing
!     along each ray (ergs/sec), for each mode krf.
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


  call bcast(powrft(1),zero,lrzmax)
  call bcast(powurf(0),zero,nmodsa+1)
  call bcast(powurfc(0),zero,nmodsa+1)
  call bcast(powurfl(0),zero,nmodsa+1)
  call bcast(powrf(1,1),zero,lrza*nmodsa)
  call bcast(powrfc(1,1),zero,lrza*nmodsa)
  call bcast(powrfl(1,1),zero,lrza*nmodsa)
  call bcast(powurfi(0,0),zero,(lrza+1)*(nmodsa+1))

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

  sumb=0.d0
  do ktype=1,mrf ! loop over wave types.
    krf=irfn(ktype) !index of lowest harmonic in 1:mrfn (all modes)
                    !for each ktype
!.......................................................................
!     irffile (urfread) tells which modes take power from the same rays:
!     "separate": all harmonics of the wave type
!     "combine1": also those of the next wave types, which have the same
!                 ray file for another species
!     "combine2": done together with the "combine1" type
!.......................................................................

    if (irffile(ktype) == "combine2") cycle
    maxmodes=nharms(ktype)
    if (irffile(ktype) == "combine1") maxmodes=irfm(ktype)
    maxmodes=max(1,maxmodes)

    allocate(pray(lrzmax,3,maxmodes))
    call urfpass(ktype,maxmodes,kopt,0.5d0**irfpwr*pwrscale(ktype)*pwrscalet,pray,sumb)

    ! Total powers (sum over radial index)
    do l=1,lrzmax
      do kk=1,maxmodes
        kkk=krf+kk-1
        powrf(l,kkk)=pray(l,1,kk)*1.d-7
        powrfc(l,kkk)=pray(l,2,kk)*1.d-7
        powrfl(l,kkk)=pray(l,3,kk)*1.d-7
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
      end do
    end do
    do kk=1,maxmodes
      powurf(krf+kk-1)=powurfi(lrzmax,krf+kk-1)
    end do
    powurf(0)=powurfi(lrzmax,0)
    deallocate(pray)
  end do ! do ktype=1,mrf

  if (lroot) write(*,*) 'urfdamp0: n, sum(urfb)=', n, sumb
end subroutine urfdamp0

end module urfdamp0_mod
