!
!
subroutine tdnpadiag(icall)
  implicit integer (i-n), real*8 (a-h,o-z)
  character*8 icall

!..................................................................
!     sets up call to NPA diagnostic, Version 1.0
!..................................................................

  include 'param.h'
  include 'comm.h'
  character*8 iplotnbi

  write(*,*)
  write(*,*)'tdnpadiag, time step ',n


!     Call npa routines to calc and plot output....

  if (noplots == "enabled1") then
    iplotnbi='no'
  else
    iplotnbi='yes'
  endif

  do l=1,lrzmax
    tr1(l)=reden(kelec,l)
  end do
  call tdnpa0(rrz(0:lrzmax),tr1(1),icall,iplotnbi) !YuP[2021-11-03] added (0:lrz)

  return
end
