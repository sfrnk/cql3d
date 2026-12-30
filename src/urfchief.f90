module urfchief_mod
  use urfbes_mod, only: urfbes
  use urfdamp0_mod, only: urfdamp0
  use urfdampa_mod, only: urfdampa
  use urfread_mod, only: urfread
  use urfwgt_mod, only: urfgeom
  use urfwrite_mod, only: urfwrite
  implicit none
  private
  public :: urfchief

contains

subroutine urfchief
  use input_m
  use mesh_m
  use surf_m
  use mpi_m
  use timers_m
  use urf_m
  integer :: iopt, iray, irfitr1, irfitr2, irfitr3, irfpwr, iurfncf, kk, krf
  save

!..................................................................
!     This routine controls the urf module
!     The following control variables are used in determining the
!     action of this subroutine:
!     nrfpwr, nrfitr1, nrfitr2, nrfitr3, urfncoef
!
!     nurf=a counter for the number of calls to urfchief which have
!     resulted in calculation or recalculation of the diffusion
!     coefficients. (Initialized to 0).
!     The nurf variable is incremented (at end of urfchief) each time
!     n/integer(urfncoef*ncoef)*integer(urfncoef*ncoef).eq.n.

!     The sequence of actions (as a function of
!     increasing nurf.ge.0 at each call) is given by the following steps
!     (after each diffusion coeff calc, control returns to the calling
!     subroutine):
!     1. For nurf=0, read ray data.
!     2. Calc. damping of ray data, and then resulting quasilinear
!     diffusion coeffs, using a fraction of the input power
!     = (1/2)**nrfpwr.
!     return.
!     3. Repeat step 2 for next nrfpwr calls, but with fractional input
!     power (1/2)**(nrfpwr-1), (1/2)**(nrfpwr-2),.... (1/2)**0.
!     (This step is a no-op if nrfpwr=0).
!     4. Iterate step 2 with full input power for next nrfitr1 calls.
!     (This step is a no-op if nrfitr1=0).
!     5. Read the ray data again (text files are updated before).
!     6. Re-calc damping from ray data and then quasilinear diffusion
!     coeffs.  Iterate this step nrfitr2 additional calls.
!     7. Steps 5 and 6 are carried out nrfitr3 times.
!
!     Thus choose
!     nstop=
!     (nrfpwr+1+nrfitr1+nrfitr3*(nrfitr2+1))*integer[urfncoef*ncoef]
!     if the above sequence is to be completed.
!
!     This urf module treats multiple wave types, multiple cyclotron
!     harmonics for each wave type, and there may be multiple
!     rf diffused general (FP'd) species.   We refer to the sum
!     of the wave harmonics over the wave types, as the wave modes,
!     that is, one wave mode for each harmonic of each wave type.
!     The following variables are used in the urf*.f routines to
!     direct the logic:
!        mrf= number of rf "types"
!        mrfn= number of rf "modes" (sum over mrf of the nharms())
!        irfn(1:mrf)=  rf mode index (in 1:mrfn) of the lowest
!                      harmonic for each wave type
!        krfn(1:mrfn)=  wave type index (in 1:mrf) for each rf mode
!        nharm1(1:mrf)= lowest cyclotron harmonic, for each rf type
!        nharms(1:mrf)= number of cyclotron harmonics, for each rf type
!        nharm(1:mrfn)= harmonic number for each "mode".
!        nrfspecies(1:mrf) = general species index which each rf
!                            type is applied to (a nml variable)
!
!..................................................................

!...................................................................
!     Control logic
!...................................................................

  iurfncf=urfncoef*ncoef
  if(n/iurfncf*iurfncf /= n)  return

!.......................................................................
!     urfrstrt.eq."enabled"  => "do not update delpwr" option
!     For convergence studies with previously calculated ray data files...
!.......................................................................

  iopt=1
  if (urfrstrt == "enabled") iopt=2

  if(nurf == 0)  then

!...................................................................
!     Initialize counters for control logic
!...................................................................

    irfpwr=nrfpwr
    irfitr1=nrfitr1
    irfitr2=0
    irfitr3=nrfitr3

!...................................................................
!     Read in ray data
!...................................................................
    if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
      if (lserial) write(*,*)'call urfread: n, nurf=',n,nurf
    endif
    call tmr_start(kt_urfread)
    call urfread
    call tmr_stop(kt_urfread)

!...................................................................
!     Save initial power in the rays
!...................................................................

    do krf=1,mrf
      kk=irfn(krf)       !irfn setup in urfread
      do iray=1,nray(kk)
        delpwr0(iray,kk)=delpwr(1,iray,kk)
      end do
    end do

!...................................................................
!     Tables of Bessel functions and collisional damping, then damping
!...................................................................

    call urfnew

    call tmr_start(kt_urfdamp0)
    call urfdamp0(irfpwr,iopt)
    call tmr_stop(kt_urfdamp0)

  elseif (iopt == 2) then

!.......................................................................
!     compute damping and power but do not update delpwr according
!     to what has been absorbed before => compatible with lrz<lrzmax
!.......................................................................

    call tmr_start(kt_urfdamp0)
    call urfdamp0(irfpwr,iopt)
    call tmr_stop(kt_urfdamp0)

  elseif (irfpwr > 0)  then
    irfpwr=irfpwr-1

!...................................................................
!     do damping
!...................................................................

    call tmr_start(kt_urfdamp0)
    call urfdamp0(irfpwr,iopt)
    call tmr_stop(kt_urfdamp0)

  elseif (irfitr1 > 0)  then
    irfitr1=irfitr1-1

!...................................................................
!     do damping
!...................................................................

    call tmr_start(kt_urfdamp0)
    call urfdamp0(0,iopt)
    call tmr_stop(kt_urfdamp0)

  elseif (irfitr3 > 0 .and. irfitr2 == 0)  then
    irfitr3=irfitr3-1
    irfitr2=nrfitr2

!...................................................................
!     Update text ray files, and read the ray data again
!...................................................................

    call tmr_start(kt_output)
    call urfwrite
    call tmr_stop(kt_output)
    if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
      if (lserial) write(*,*)'call urfread: n, nurf,irfitr2,irfitr3=' &
          ,n,nurf,irfitr2,irfitr3
    endif
    call tmr_start(kt_urfread)
    call urfread
    call tmr_stop(kt_urfread)

!...................................................................
!     Prepare the new rays and do damping
!...................................................................

    call urfnew
    call tmr_start(kt_urfdamp0)
    call urfdamp0(0,iopt)
    call tmr_stop(kt_urfdamp0)

  elseif(irfitr3 >= 0 .and. nrfitr3 > 0 .and. irfitr2 > 0)  then
    irfitr2=irfitr2-1

!...................................................................
!     do damping
!...................................................................

    call tmr_start(kt_urfdamp0)
    call urfdamp0(0,iopt)
    call tmr_stop(kt_urfdamp0)
  endif

  nurf=nurf+1

  return
end subroutine urfchief

subroutine urfnew
!     After the rays were read: tables, collisional damping, and nothing yet
!     known of the ray elements (urfpass sets them when it needs them).
  use input_m
  use timers_m
  use urf_m
  use urfel_m
  integer :: krf, ktype
  call tmr_start(kt_urfread)
  call urfbes
  call urfgeom
  call urfdampa
  if (.not.allocated(plans)) then
    allocate(rel(nrayn,mrf),plans(mrf))
    allocate(nrayset(nrayn,mrf),lrayscal(nrayn,mrf))
  endif
  plans%nset=0
  rel%n=0
  lrayscal=.false.
  nrayset=0
  do ktype=1,mrf
    krf=irfn(ktype)
    nrayset(1:nray(krf),ktype)=nrayelt(1:nray(krf),krf)
  enddo
  call tmr_stop(kt_urfread)
end subroutine urfnew

end module urfchief_mod
