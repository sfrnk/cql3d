module urfinitl_mod
  use netcdfrw2_mod, only: length_char
  implicit none
  private
  public :: urfinitl

contains

subroutine urfinitl
  use param_m
  use input_m
  use mesh_m
  use surf_m
  use mpi_m
  use urf_m
  use work_m
  integer :: i, k, krf

  real(sp) :: R47=7.,R48=8.,R49=9.,R40=0.

!..................................................................
!     This routine does some post-namelist-read initialization
!     and checking of input.
!..................................................................

  if (lroot) then
    ! make plots on mpirank.eq.0 only
    if (noplots /= "enabled1") then
      write(t_,1000)
1000 format("Urf (lower hybrid, fast wave, ech, ebw...) parameters:")
      CALL PGMTXT('T',-R47,R40,R40,t_)

1001 format("====>NRAYn =",i5,"     ====>NRAYELTs = ",i5)

      write(t_,1002) nmodsa
1002 format("====>NMODSA = ", i3)
      CALL PGMTXT('T',-R49,R40,R40,t_)
    endif
  endif

!..................................................................
!     Return if urfmod.eq."disabled"
!..................................................................

  if(urfmod == "disabled") return

!..................................................................
!     If eqsource="tsc", then ensure that xbr [Prior to genray]
!     reads extended eqdsk:
!..................................................................

  if(eqsource == "tsc")  ieqbrurf=4

!..................................................................
!     Counter for calculation of urf-diffusion coefficients:
!..................................................................
  nurf=0

!.......................................................................
!     Re-run a few flux surfaces => "do not update delpwr" option
!.......................................................................
  if (urfrstrt == "enabled") then
    nrfpwr=0
    nrfitr1=0
    nrfitr2=0
    nrfitr3=0
  endif

!.......................................................................
!     Check some input values
!.......................................................................

  if (nurftime > nbctimea) stop "nurftime.gt.nbctimea"

!.......................................................................
!     Check that rftype() or lh/fw/ech wave-type designators are used,
!     but not both.
!     irftype=0, older method, lh/fw/ech wage-type designation
!             1, new method, via rftype(1:nmodsa).ne.'notset'
!.......................................................................

  irftype=0
  do i=1,nmodsa
    if (rftype(i) /= "notset" .and. irftype == 0) irftype=1
  enddo
  if ( (lh == "enabled" .or. fw == "enabled" .or. &
       ech == "enabled") .and. irftype == 1) then
    write(*,*)"STOP: Can't set both lh/fw/ech and rftype()"
    STOP
  endif

!.......................................................................
!     If irftype=1, rfread="netcdf" is only choice
!     (If irftype=0, rfread can be either "text" or "netcdf".)
!.......................................................................

  if (irftype == 1 .and. rfread /= "netcdf") then
    write(*,*)"urfinitl STOP: Incompatible rftype and rfread"
    STOP
  endif

!.......................................................................
!     Count the number of rf types, mrf
!.......................................................................

  mrf=0
  if ( irftype == 0 ) then
    if (lh == "enabled") then
      mrf=mrf+1
      rftype(mrf)="lh"
    endif
    if (ech == "enabled") then
      mrf=mrf+1
      rftype(mrf)="ec" !YuP[2020-12-22] Was "ech". See cqlinput_help
    endif
    if (fw == "enabled") then
      mrf=mrf+1
      rftype(mrf)="fw"
    endif
  endif

  if ( irftype == 1 ) then
    do k=1,nmodsa
      if (rftype(k) /= "notset") mrf=mrf+1
      if (rftype(k) == "notset") go to 5
    enddo
5   continue
  endif

!     Make sure not attempting to damp/ql diffuse species which
!     is not present.
  do krf=1,mrf
    if (nrfspecies(krf) > ngen) STOP 'nrfspecies().gt.ngen'
  enddo

!...................................................................
!     For each wave type:
!     nharms() is the number of cyclotron harmonics calculated,
!     starting at nharm1().
!     (nharms.gt.1 .and. mrf.gt.1) is now permitted by the
!     storage scheme [BH060314].

!     mrfn is the number of wave "modes", that is, the sum over
!     wave types of the number of harmonics for each wave type,
!     i.e., each harmonic for each wave type is counted as a
!     separate "mode" or interation with the plasma distribution(s).
!
!     NOTE: It is possible that mrfn may be reset to a different
!           value in urfread, based on reading old rf input files
!           which had nharms set = 0. This perhaps justifies some
!           repeat coding in urfsetup [BH080919, but I think this
!           is completely obsolete.]
!...................................................................

  mrfn=0
  do k=1,mrf
    if (nharms(k) == 0) then
      mrfn=mrfn+1   !  I.E., each rf type implies
                    !  at least 1 harmonic.
    else
      mrfn=mrfn+nharms(k)
    endif
  enddo

  if (mrfn > nmodsa) then
    write(*,*)'urfinitl: mrfn>nmodsa.  mrfn,nmodsa=',mrfn,nmodsa
    STOP 'Increase nmodsa.'
  endif

!.......................................................................
!     Set up URF module file names, for rfread="netcdf".
!     rffile(1:nmodsa) are set by default to "notset",
!     and may be set in the namelist input.

!     If rffile(1)="mnemonic", rffile(1:3) is based
!     on the namelist input character variable mnemonic.
!.......................................................................

  if (rfread == "netcdf") then

!     irftype=0 case:
    krf=0
    if (ech == "enabled") then
      krf=krf+1
      if (rffile(krf) == "notset") rffile(krf)="rayech.nc"
    endif
    if (fw == "enabled") then
      krf=krf+1
      if (rffile(krf) == "notset") rffile(krf)="rayfw.nc"
    endif
    if (lh == "enabled") then
      krf=krf+1
      if (rffile(krf) == "notset") rffile(krf)="raylh.nc"
    endif

    if (rffile(1) == "mnemonic") then
      write(t_,110) mnemonic(1:length_char(mnemonic))
110   format(a,"_rf.nc")
      rffile(1)=t_

!     Here we use achar(48+1)="1", etc., to name input files
      do i=1,mrf-1
        if (mrf > 10) then
          write(*,*)'urfinitl:  Expand calc of file name'
          STOP
        endif
        write(t_,111) mnemonic(1:length_char(mnemonic)),i
111     format(a,"_rf.",i1,".nc")
        rffile(i)=t_

        if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
          if (lserial) write(*,*)'urfinitl: i,rffile(i) =',i,rffile(i)
        endif
      enddo
    endif
  endif  !On rfread

  return
end subroutine urfinitl

end module urfinitl_mod
