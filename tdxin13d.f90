
!
!
subroutine tdxin13d(a,rya,klrz,m,k,expn1,expm1)
  use param_m, only: dp
  implicit none
  integer :: klrz, m, k
  real(dp) :: expn1, expm1
  integer :: ll
  real(dp) :: e0, e1, e_out
  save

!.............................................................
!     this is a utility parabolic "fill in" routine
!.............................................................

  real(dp) :: rya(0:klrz), a(m,0:klrz)
  e0=a(k,0) !YuP[2019-12-29]
  e1=a(k,1) !YuP[2019-12-29]
  do ll=1,klrz
    call profaxis1(e_out,expn1,expm1,e0,e1,rya(ll)) !YuP[2019-12-29]
    a(k,ll)=e_out !YuP[2019-12-29]
  enddo
  return
end subroutine tdxin13d
