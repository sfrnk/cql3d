c
c
      subroutine aindfpa
      implicit integer (i-n), real*8 (a-h,o-z)

c..................................................................
c     Set defaults for input of variables in first namelist, setup0.
c     Warning: In this subroutine, should set only variables read 
c     in setup0. This also shows which variables belong to setup0.
c..................................................................

      include 'param.h'
      include 'name_decl.h'
c.......................................................................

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

c     Avoid some special calls, if special_calls=disabled in 
c     &setup0 namelist.
c     [System calls not supported on some machines.]
c     [Could use this for other system dependent branching, in future....]

      special_calls="enabled"

c     main parameters (used to allocate memory and determine model)
      lrz=0
      lrzmax=0
      lrzdiff="disabled"
      cqlpmod="disabled"
      ls=0
      lsmax=0
      lsdiff="disabled"
      do 100 ll=0,lrorsa
        lrindx(ll)=ll
        lsindx(ll)=ll
 100  continue

      noplots="disabled"
      nmlstout="trnscrib"
      lnwidth=3  ! Plot line width in units of 0.005 inches 

      nlwritf="disabled"
      nlrestrt="disabled"

      return
      end
c
c
      subroutine ain_transcribe(filename)
      implicit integer (i-n), real*8 (a-h,o-z)
CMPIINSERT_INCLUDE

c..................................................................
c     Transcibe filename contents to the standard output unit.
c..................................................................

      character(len=*), intent(in) :: filename
      parameter(long_enough=1000000)
      character(len=long_enough) :: line1          !Automatic array
      logical logic1

CMPIINSERT_IF_RANK_NE_0_RETURN

      WRITE(*,*)
      WRITE(*,*)  'ain_transcribe write of nl to stdout:'
      WRITE(*,*)  '[set nmlstout="disabled" to turn it off]'
      WRITE(*,*)

      max_length=0
      WRITE(*,*)'ain_transcribe: filename =',filename
      inquire(file=filename,iostat=kiostat,opened=logic1,number=inumber)
      WRITE(*,*)'ain_transcribe: inquire on ',filename,
     1   ' opened=',logic1,'iostat=',kiostat,'unit=',inumber
      open(unit=20,file=filename,delim='apostrophe',status="old",
     +     iostat=kiostat)
      if (kiostat.ne.0) WRITE(*,*)'ain_transcribe: kiostat=',kiostat
      if (kiostat.ne.0) STOP 'ain_transcribe: prblm with filename'
 3    read(unit=20,fmt='(a)',end=4) line1
      len_line1=len_trim(line1)
      if (len_line1.gt.max_length) max_length=len_line1
      WRITE(*,*) trim(line1)
      if (len_line1.ge.(long_enough-1)) then
         WRITE(*,*)'ain_transcribe,long_enough',len_line1,long_enough
         STOP 'Adjust long_enough'
      endif
      go to 3
 4    continue
      WRITE(*,*)'ain_transcribe:  max line length =',max_length
      close(20)
      WRITE(*,*)
 
      return
      end
