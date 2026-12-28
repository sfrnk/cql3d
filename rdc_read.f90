module rdc_read_mod
  implicit none
  private
  public :: rdc_read

contains

subroutine rdc_read(fname,ipos,a,n,ierr)
!
!     Reads a(1:n) from the text file fname, starting at character ipos,
!     as with
!       read(iunit,'(1p6e18.10)',iostat=ierr) a
!     but about 10 times faster. For the diffusion coefficients read in
!     rdc_multi: files are 1-2 GB, and reading them took longer than
!     several time steps. ipos is then the start of the next record.
!     Values are the same, to the last digit. Several threads can read
!     different parts of a file at the same time.
!     !SF[2026-12-27]
!
  use param_m, only: dp, i8
  character(*), intent(in) :: fname
  integer(i8), intent(inout) :: ipos
  integer(i8), intent(in) :: n
  integer :: ierr
  real(dp) :: a(n)

  integer, parameter :: nw=18, nc=6
  integer :: lbuf
  character(:), allocatable :: buf
  integer :: iu2,lb,ip,k,ie,id,mread
  integer(i8) :: ifile,i,mant
  real(dp) :: p10(0:22)
  real(16) :: q10(0:48),q
  real(dp) :: s10(4,23:48),t1,t2,t3,t4,sm,er,am
  integer :: m
  logical :: fast

  p10(0)=1.d0
  do k=1,22
    p10(k)=10.d0*p10(k-1)  !exact
  enddo
  q10(0)=1
  do k=1,48
    q10(k)=10*q10(k-1)     !exact
  enddo
!     10**k split in 4 parts with 15 bits each, so that the products
!     with mant (.lt.2**37) are exact.
  do k=23,48
    q=q10(k)
    do m=1,4
      t1=2.d0**(exponent(real(q,8))-15)
      s10(m,k)=t1*aint(real(q/t1,8))
      q=q-s10(m,k)
    enddo
  enddo

  open(newunit=iu2,file=trim(fname),access='stream', &
    form='unformatted',status='old',action='read',iostat=ierr)
  if (ierr /= 0) return
  inquire(unit=iu2,size=ifile)
  lbuf=min(8388608_i8,(n/nc+2)*(nc*nw+2)+400)
  allocate(character(lbuf) :: buf)

  lb=0       !characters in buf
  ip=0       !characters used
  i=0
  do while (i < n)
    !Keep at least one record (and its end of line) in buffer
    if (lb-ip < nc*nw+2 .and. ipos <= ifile) then
      if (lb > ip) buf(1:lb-ip)=buf(ip+1:lb)
      lb=lb-ip
      ip=0
      mread=min(int(lbuf-lb,8),ifile-ipos+1)
      read(iu2,pos=ipos,iostat=ierr) buf(lb+1:lb+mread)
      if (ierr /= 0) goto 900
      ipos=ipos+mread
      lb=lb+mread
    endif
    do k=1,nc
      if (i >= n) exit
      if (ip+nw > lb) then
        ierr=-1  !end of file
        goto 900
      endif
      i=i+1
      !Usual form: '  1.0000000000E+00' or ' -1.0000000000E+00'
      fast= buf(ip+1:ip+1) == ' ' .and. buf(ip+4:ip+4) == '.' .and. &
        buf(ip+15:ip+15) == 'E' .and. &
        (buf(ip+2:ip+2) == ' '.or.buf(ip+2:ip+2) == '-')
      if (fast) then
        mant=ichar(buf(ip+3:ip+3))-48
        fast= mant >= 0 .and. mant <= 9
        do id=5,14
          ie=ichar(buf(ip+id:ip+id))-48
          fast=fast .and. ie >= 0 .and. ie <= 9
          mant=10*mant+ie
        enddo
        id=ichar(buf(ip+17:ip+17))-48
        ie=ichar(buf(ip+18:ip+18))-48
        fast=fast .and. id >= 0.and.id <= 9.and.ie >= 0.and.ie <= 9
        ie=10*id+ie
        if (buf(ip+16:ip+16) == '-') ie=-ie
        ie=ie-10  !mant is an integer, 10 digits after the point
        if (mant == 0) ie=0
        fast=fast .and. abs(ie) <= 48
      endif
      if (fast) then
        !mant and p10 (or q10) are exact, so this rounds correctly.
        if (abs(ie) > 22) then
          if (ie > 0) then
            am=dble(mant)
            t1=am*s10(1,ie)
            t2=am*s10(2,ie)
            t3=am*s10(3,ie)
            t4=am*s10(4,ie)
            sm=t1+t2          !sum= sm+er, with sm.ge.er
            er=((t1-sm)+t2)+t3+t4
            a(i)=sm+er
            !Error of sum is below 1.e-17*sm. If that could change
            !the rounding, use 16-byte arithmetic.
            if (sm+(er-1.d-17*sm) /= sm+(er+1.d-17*sm)) &
              a(i)=real(mant*q10(ie),8)
          else
            a(i)=real(mant/q10(-ie),8)
          endif
        elseif (ie >= 0) then
          a(i)=dble(mant)*p10(ie)
        else
          a(i)=dble(mant)/p10(-ie)
        endif
        if (buf(ip+2:ip+2) == '-') a(i)=-a(i)
      else
        read(buf(ip+1:ip+nw),'(e18.10)',iostat=ierr) a(i)
        if (ierr /= 0) goto 900
      endif
      ip=ip+nw
    enddo
    !Next record
    k=index(buf(ip+1:min(ip+400,lb)),char(10))
    if (k == 0) then
      ip=lb  !last record without end of line
    else
      ip=ip+k
    endif
  enddo
  ierr=0
  ipos=ipos-(lb-ip)

900 continue
  close(iu2)
  return
end subroutine rdc_read

end module rdc_read_mod
