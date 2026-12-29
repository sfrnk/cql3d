module aindfpa_mod
  use error_m, only: run_error
  implicit none
  private
  public :: ain_transcribe, aindfpa

contains

subroutine aindfpa
  use param_m
  use input_m
  integer :: ll

!..................................................................
!     Set defaults for input of variables in first namelist, setup0.
!     Warning: In this subroutine, should set only variables read
!     in setup0. This also shows which variables belong to setup0.
!..................................................................

!.......................................................................

  ibox(1)="unset"
  ibox(2)="unset"
  ibox(3)="unset"
  iuser="unset"
  ioutput(1)=0 !YuP[2020-10-21] was 6, but was not used anywhere
  ! After 2020, the usage of ioutput(1):
  ! ioutput(1)=0  means the printout to screen is reduced to a minimum,
  !               leaving namelist printout, warning messages,
  !               and physics-related values used or computed by code.
  !               (default value ioutput(1)=0)
  ! ioutput(1)=1  The above, and more printout -
  !               values of arrays for diagnostic purpose.
  ! ioutput(1)=2  The above, and even more diagnostic printout.
  ioutput(2)=0 ! No usage at present [2020]

  mnemonic="mnemonic"

!     Avoid some special calls, if special_calls=disabled in
!     &setup0 namelist.
!     [System calls not supported on some machines.]
!     [Could use this for other system dependent branching, in future....]

  special_calls="enabled"

!     main parameters (used to allocate memory and determine model)
  lrz=0
  lrzmax=0
  lrzdiff="disabled"
  cqlpmod="disabled"
  ls=0
  lsmax=0
  lsdiff="disabled"
  do ll=0,lrorsa
    lrindx(ll)=ll
    lsindx(ll)=ll
  end do

  noplots="disabled"
  nmlstout="trnscrib"
  lnwidth=3  ! Plot line width in units of 0.005 inches

  nlwritf="disabled"
  nlrestrt="disabled"

  return
end subroutine aindfpa

subroutine ain_transcribe(filename)
  use mpi_m
  character(*), intent(in) :: filename
  integer :: i, inumber, kiostat, len_line1, m, max_length, nsize
  logical :: logic1
  character(:), allocatable :: text

!..................................................................
!     Transcribe filename contents to the standard output unit.
!     !SF[2026-12-28] The file is read in one piece. (Was: by lines,
!     each into a string of 1.e6 characters, 0.1 s)
!..................................................................

  if (.not.lroot) return

  write(*,*)
  write(*,*)  'ain_transcribe write of nl to stdout:'
  write(*,*)  '[set nmlstout="disabled" to turn it off]'
  write(*,*)

  max_length=0
  write(*,*)'ain_transcribe: filename =',filename
  inquire(file=filename,iostat=kiostat,opened=logic1,number=inumber,size=nsize)
  write(*,*)'ain_transcribe: inquire on ',filename, &
     ' opened=',logic1,'iostat=',kiostat,'unit=',inumber
  open(unit=20,file=filename,access='stream',form='unformatted',status='old', &
       iostat=kiostat)
  if (kiostat /= 0) call run_error('ain_transcribe','cannot open the file "'//trim(filename)//'"')
  allocate(character(nsize) :: text)
  read(20,iostat=kiostat) text
  if (kiostat /= 0) call run_error('ain_transcribe','cannot read the file "'//trim(filename)//'"')
  close(20)

  i=1     ! first character of a line, m: number of characters in it
  do while (i <= nsize)
    m=index(text(i:nsize),new_line('a'))-1
    if (m < 0) m=nsize-i+1
    len_line1=m
    if (m > 0) then
      if (text(i+m-1:i+m-1) == achar(13)) len_line1=m-1
    endif
    len_line1=len_trim(text(i:i+len_line1-1))
    if (len_line1 > max_length) max_length=len_line1
    write(*,*) text(i:i+len_line1-1)
    i=i+m+1
  enddo
  write(*,*)'ain_transcribe:  max line length =',max_length
  write(*,*)

  return
end subroutine ain_transcribe

end module aindfpa_mod
