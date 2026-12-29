module urfinitl_mod
  use error_m, only: input_error, input_stop, txt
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
  integer :: k, krf

!..................................................................
!     This routine does some post-namelist-read initialization
!     and checking of input.
!..................................................................

!..................................................................
!     Return if urfmod.eq."disabled"
!..................................................................

  if(urfmod == "disabled") return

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

  if (nurftime > nbctimea) call input_error('urfinitl','nurftime='//txt(nurftime)// &
    ' is larger than nbctimea='//txt(nbctimea)//' in param_m.f90')

!.......................................................................
!     The wave types: rftype(1:mrf)
!.......................................................................

  if (rfread /= "netcdf" .and. rfread /= "text") call input_error('urfinitl','rfread="'// &
    trim(rfread)//'" should be "netcdf" or "text"')
  mrf=0
  do k=1,nmodsa
    if (rftype(k) == "notset") exit
    if (all(rftype(k) /= ["ec","fw","lh"])) call input_error('urfinitl','rftype('//txt(k)// &
      ')="'//trim(rftype(k))//'" should be "ec", "fw" or "lh"')
    mrf=mrf+1
  enddo

!     Make sure not attempting to damp/ql diffuse species which
!     is not present.
  do krf=1,mrf
    if (nrfspecies(krf) > ngen) call input_error('urfinitl','nrfspecies('//txt(krf)//')='// &
      txt(nrfspecies(krf))//' is larger than ngen='//txt(ngen))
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
    call input_stop('urfinitl','too many RF modes and harmonics: '//txt(mrfn)// ', nmodsa='// &
      txt(nmodsa)//' in param_m.f90')
  endif

!.......................................................................
!     Names of the ray files. The defaults are rayech.nc, rayfw.nc and raylh.nc,
!     or the same without .nc for rfread="text".
!     If rffile(1)="mnemonic", they are based on the input variable mnemonic.
!.......................................................................

  if (rfread == "netcdf" .and. rffile(1) == "mnemonic") then
    if (mrf > 10) call input_stop('urfinitl','the names of the ray files are set for up to '// &
      '10 wave types, not '//txt(mrf)//': set rffile')
    rffile(1)=mnemonic(1:length_char(mnemonic))//"_rf.nc"
    do k=2,mrf
      rffile(k)=mnemonic(1:length_char(mnemonic))//"_rf."//txt(k-1)//".nc"
    enddo
  endif
  do k=1,mrf
    if (rffile(k) /= "notset") cycle
    rffile(k)="ray"//trim(rftype(k))
    if (rftype(k) == "ec") rffile(k)="rayech"
    if (rfread == "netcdf") rffile(k)=trim(rffile(k))//".nc"
    if (any(rffile(1:k-1) == rffile(k))) call input_error('urfinitl','two wave types with '// &
      'rftype="'//trim(rftype(k))//'": set rffile('//txt(k)//')')
  enddo

  return
end subroutine urfinitl

end module urfinitl_mod
