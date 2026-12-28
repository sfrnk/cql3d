!
!
subroutine aindfpa
  implicit integer (i-n), real*8 (a-h,o-z)

!..................................................................
!     Set defaults for input of variables in first namelist, setup0.
!     Warning: In this subroutine, should set only variables read
!     in setup0. This also shows which variables belong to setup0.
!..................................................................

  include 'param.h'
  include 'name_decl.h'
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
end
!
!
subroutine ain_transcribe(filename)
  implicit integer (i-n), real*8 (a-h,o-z)
!MPIINSERT_INCLUDE

!..................................................................
!     Transcibe filename contents to the standard output unit.
!..................................................................

  character(len=*), intent(in) :: filename
  parameter(long_enough=1000000)
  character(len=long_enough) :: line1          !Automatic array
  logical logic1

!MPIINSERT_IF_RANK_NE_0_RETURN

  WRITE(*,*)
  WRITE(*,*)  'ain_transcribe write of nl to stdout:'
  WRITE(*,*)  '[set nmlstout="disabled" to turn it off]'
  WRITE(*,*)

  max_length=0
  WRITE(*,*)'ain_transcribe: filename =',filename
  inquire(file=filename,iostat=kiostat,opened=logic1,number=inumber)
  WRITE(*,*)'ain_transcribe: inquire on ',filename, &
     ' opened=',logic1,'iostat=',kiostat,'unit=',inumber
  open(unit=20,file=filename,delim='apostrophe',status="old", &
       iostat=kiostat)
  if (kiostat /= 0) WRITE(*,*)'ain_transcribe: kiostat=',kiostat
  if (kiostat /= 0) STOP 'ain_transcribe: prblm with filename'
3 read(unit=20,fmt='(a)',end=4) line1
  len_line1=len_trim(line1)
  if (len_line1 > max_length) max_length=len_line1
  WRITE(*,*) trim(line1)
  if (len_line1 >= (long_enough-1)) then
    WRITE(*,*)'ain_transcribe,long_enough',len_line1,long_enough
    STOP 'Adjust long_enough'
  endif
  go to 3
4 continue
  WRITE(*,*)'ain_transcribe:  max line length =',max_length
  close(20)
  WRITE(*,*)

  return
end
