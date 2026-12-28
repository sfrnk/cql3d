module tdxin23d_mod
  use profaxis_mod, only: profaxis1
  implicit none
  private
  public :: tdxin23d

contains

subroutine tdxin23d(a,rya,klrz,ngn,nso,k,kk,expn1,expm1)
  use param_m, only: dp
  integer :: klrz, ngn, nso, k, kk
  real(dp) :: expn1, expm1
  integer :: ll
  real(dp) :: e0, e1, e_out
  save

!..................................................................
!     Fill in input arrays between center and edge parabolically.
!..................................................................

  real(dp) :: rya(0:klrz), a(ngn,nso,0:klrz)
  e0=a(k,kk,0) !YuP[2019-12-29]
  e1=a(k,kk,1) !YuP[2019-12-29]
  do ll=1,klrz
    call profaxis1(e_out,expn1,expm1,e0,e1,rya(ll)) !YuP[2019-12-29]
    a(k,kk,ll)=e_out !YuP[2019-12-29]
  enddo
  return
end subroutine tdxin23d

end module tdxin23d_mod
