module frnfreya_mod
  use bcast_mod, only: bcast
  use freya_mod, only: freya
  use freyasou_mod, only: freyasou
  use frplteq_mod, only: frplteq
  use pltfile_mod, only: pltf_beam
  use frstup_mod, only: frstup
  implicit none
  private
  public :: frnfreya

contains

subroutine frnfreya(frmod_,fr_gyro_,beamplse_,beampon_,beampoff_, &
     nbeams_,hibrz_,mfm1_,noplots,kfrsou,src_nbi_e_)
  use param_m
  use fr_input_m
  use fr_m
  use mpi_m
  use timers_m
  real(dp) :: beampon_, beampoff_
  integer :: i, ib, ibstart, ie, ipts, k, kbs, kbsp, kk, mi, mj
  real(dp) :: curdep, elong, rin, rmax, zax, zmax, zmin, zshift

!BH171014: kfrsou added.  In the data modules it is an array indicating the
!BH171014: species for each beamline.

!.................................................................

!     ONETWO DIVERGENCE: SEE COMMENTS AT BEGINNING OF FREYA
  character(8) :: frmod_,fr_gyro_,beamplse_,noplots,codeid,src_nbi_e_
  real(dp), intent(out) :: hibrz_(kz,ke,kb)
  integer, intent(out) :: mfm1_,nbeams_
  integer, intent(in) :: kfrsou(*)

  character(8) :: ifirst
  save ifirst
  data ifirst/"first"/

!     To pass these freya namelist in freya_m.f90 to the data modules
  frmod_=frmod
  fr_gyro_=fr_gyro
  beamplse_=beamplse
  beampon_=beampon
  beampoff_=beampoff
  nbeams_=nbeams
  src_nbi_e_=src_nbi_e !->src_nbi_ep  [2022-06-30] Added variable [not ready]

!..................................................................
!     This routine controls all of the NFREYA routines.
!     Called from subroutine tdinitl and tdchief
!..................................................................

!..................................................................
!     Return if input variable frmod is "disabled"
!..................................................................

  if (frmod /= "enabled") return
  elong=0

  !YuP[2022-11-28]Added resetting (similar to frset):
  call bcast(rpts,zero,npart)
  call bcast(xpts,zero,npart)
  call bcast(ypts,zero,npart)
  call bcast(zpts,zero,npart)
  call bcast(vx,zero,npart)
  call bcast(vy,zero,npart)
  call bcast(vz,zero,npart)

!..................................................................
!     First initialize some (iteration or time dependent) data.
!     [Possible dependence is on equilibrium, average temp,
!      density, etc.   Check in frstup.]
!     Independent of beam number of beam species (kfrsou()).
!..................................................................

  call frstup(mf,mfm1,mi,mj,nion,potsid,codeid,rin,rmax, &
    zax,zmin,zmax,zni,zne,zte,zti,zzi,p,psivol,xxx,yyy, &
    nprim,nimp,zeffctv,zshift)

!.......................................................................
!     zshift if frstup above is passed back from the data modules data to
!     adjust beam pivot height according to any shift in the equilibrim.
!.......................................................................

  if (ifirst == "first") then
    do ib=1,nbeams
      zpivot(ib)=zpivot(ib)-zshift
    enddo
    ifirst="notfirst"
  endif

!.......................................................................
!     Up until now (171014), the neutral beam module has allowed for
!     been restricted multiple neutral beams, but all beam lines must
!     be of the same plasma species.  Thus, for ngen.ge.2 cases, e.g.,
!     D and T general species, only one species can be injected.
!     This restriction is removed, with the introduction of dimensioned
!     kfrsou(ib=1:nbeams).  nbeams remains equal to the total number of
!     beamlines, but each kfrsou(ib) can point to a different general
!     species.   For convenience, beamlines involving the same species
!     are assumed grouped together in kfrsou().
!     Determine nbeams1(ibs=1:number_of_separate_species). Subroutine
!     freya will be called for each separate species, with
!     nbeams1(ibs) beam lines.
!.......................................................................

  do kk=1,kb
    nbeams1(kk)=0
  enddo
  kbs=1   !Number of different beamline species
  nbeams1(1)=1 !Number of beamlines for each species
  kblspec(1)=kfrsou(1) !spec index for each nbeams1 beamline set

  do ib=2,kb
    if (kfrsou(ib) == kfrsou(ib-1)) then
      nbeams1(kbs)=nbeams1(kbs)+1
    elseif(kfrsou(ib) /= 0) then
      kbs=kbs+1           !increment number of beamline species
      kblspec(kbs)=kfrsou(ib)
      nbeams1(kbs)=nbeams1(kbs)+1
    else                   !kfrsou(ib).eq.0
      go to 1
    endif
  enddo  !On ib
1 continue

  if (lroot) write(*,*)'frnfreya: kbs=',kbs

!..................................................................
!     BH171014:
!     Putting loop around NFREYA call, to apply it to possibly more
!     than one beam line set, i.e., ngen.ge.2 plasma general species.
!..................................................................

  ibstart=1  !Starting beamline for each species

  do kbsp=1,kbs   !Down to line 184

    if (kbsp >= 2) ibstart=ibstart+nbeams1(kbsp-1)

    k=kfrsou(ibstart) !YuP[2018-01-24] added species identification,
                     ! for plots
!..................................................................
!..................................................................

    if (lroot) then
      write(*,*)'frnfreya:mi,mj,codeid', mi,mj,codeid
      write(*,*)'frnfreya:rin,rmax', rin,rmax
      write(*,*)'frnfreya:zax,zmin,zmax',zax,zmin,zmax
      write(*,*)'frnfreya/bef.freya: kbsp,ibstart=',kbsp,ibstart
    endif

    call tmr_start(kt_freya)
    call freya(ipts,mi,mj,codeid,rin,rmax,zax,zmin,zmax,kbsp,ibstart)
    call tmr_stop(kt_freya)

    if (lroot) then
      write(*,*) 'frnfreya: ------> Done calling freya. k=',k
      if (ipts == 0) &
             write(*,*)'frnfreya: WARNING, ipts=0, NB missed plasma?'
    endif

!..................................................................
!     Compute the total number of particles/sec actually deposited in
!     the plasma. This requires subtracting off from the neutral current
!     the fraction that are lost at the aperture and the fraction
!     lost at the walls. ORBIT EFFECTS ARE NOT CURRENTLY CONSIDERED.
!     [2014-5: cql3d-fow now accounts for gc orbits and gyro-radius
!      offsets.]
!     Note that in the event that Freya input variable bptor is
!     used, we are specifying the total power injected into the tokamak
!     disregarding any losses at the apertures. The expression for
!     the deposited current below takes this into account. While fap may
!     not be zero, in routine FREYA the total number of neutralized
!     particles has been normalized up to account for losses at
!     the apertures. In the event that bptor is not used, bneut is
!     not renormalized, and the expression below makes sense as it
!     stands.
!..................................................................

    curdep=0.d0 !YuP[2022-12]added d0
    do ib=ibstart,(ibstart-1)+nbeams1(kbsp)
      do ie=1,3
        curdep=curdep+bneut(ie,ib)*(one-fap(ie,ib))*(one-fwall(ie,ib))
      end do
    end do

!..................................................................
!     Now determine the source arrays used in CQL3D
!..................................................................

    call tmr_start(kt_freyasou)
    call freyasou(xpts,ypts,zpts,rpts,vx,vy,vz,ipts,curdep, &
      bmsprd,multiply,multiplyn,ibstart)
    call tmr_stop(kt_freyasou)
    if (lroot) write(*,*) 'frnfreya: Done freyasou. k=',k

!..................................................................
!     Pass additional data to cql3d through subroutine arguments
!..................................................................
    mfm1_=mfm1
    do ib=1,kb
      do ie=1,ke
        do i=1,kz !YuP: first dimension - inner-most loop
          hibrz_(i,ie,ib)=hibrz(i,ie,ib)
        enddo
      enddo
    enddo

!..................................................................
!     Plot the FREYA birth points.
!..................................................................
    call tmr_start(kt_plots)
    call pltf_beam(xpts,ypts,zpts,rpts,vx,vy,vz,ipts,frplt,k)
    call frplteq(xpts,ypts,zpts,rpts,vx,vy,vz,ipts,curdep, &
      nfrplt,frplt,k)
    call tmr_stop(kt_plots)
      !YuP[2018-01-24] added species identification k

  enddo  !On kbsp

  return
end subroutine frnfreya

end module frnfreya_mod
