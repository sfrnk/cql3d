module frsplft_mod
  use error_m, only: run_error, txt
  implicit none
  private
  public :: frsplft

contains

subroutine frsplft(lrz,oldx,oldf,npts,ynewx,ynewf)
  use param_m
  integer :: lrz, npts
  integer :: l

!..................................................................
!     Interpolates with splines between cql3d radial mesh and the
!     (finer) NFREYA radial mesh.
!..................................................................

  integer, parameter :: nwka = 3*lrza+1
  real(dp) :: work(nwka), oldx(*), oldf(*), ynewx(*), ynewf(*), secondd(lrza), tab(3)
  integer :: i1p(2), itab(3)

  i1p(1)=4 !=4 means cubic spline; requires at least 4 points
  i1p(2)=4
  if(lrz < 4)then !YuP[2021-11-17] added check/stop for coeff1
    call run_error('frsplft','beams need lrz of 4 or more, not '//txt(lrz))
    !Actually, it could work for lrz=3;
    !Use i1p()=2 (first derivative is given),
    !Need values of 1st derivatives at rho=0 and rho=1.
  endif
  call coeff1(lrz,oldx,oldf,secondd,i1p,1,work)
  itab(1)=1
  itab(2)=0
  itab(3)=0
  do l=1,npts
    call terp1(lrz,oldx,oldf,secondd,ynewx(l),1,tab,itab)
    ynewf(l)=tab(1)
  end do
  return
end subroutine frsplft

end module frsplft_mod
