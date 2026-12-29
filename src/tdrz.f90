module tdrz_mod
  implicit none
  private
  public :: tdrz

contains

subroutine tdrz
! Radial mesh in cm: rz (surfaces) and rrz (between them), from rya and from rrz as tdxinitl
! leaves it, normalized. Called once, after the flux surfaces are known. radcoord only says what
! rya is: the radius in cm comes from the toroidal flux in all cases (eqrz of eqrhopsi).
  use param_m
  use input_m
  use mesh_m
  use species_m
  use equil_m
  integer :: k

  ryam(0:lrzmax)=rrz(0:lrzmax)
  ryam(lrzmax)=1.
  call rho2cm(lrzmax,rya(1),rz(1))
  call rho2cm(lrzmax-1,ryam(1),rrz(1))
  rrz(lrzmax)=rzmax

!     Neutral density for the NPA diagnostic (the other forms are set in tdxinitl)
  if (ipronn == "exp") then
    do k=1,npaproc
      if (npa_process(k) /= 'notset' .and. k /= 5) enn(1:lrzmax,k)=ennscal(k)*ennb(k)* &
        exp((rz(1:lrzmax)-rzmax)/ennl(k))
    enddo
  endif
end subroutine tdrz

subroutine rho2cm(m,rho,r)
! Radius r in cm of surfaces with the normalized radius rho (like rya). For radcoord other
! than "sqtorflx" by a spline r(rho), for "polflx" r(sqrt(rho)): both are straight at the axis.
  use input_m
  use equil_m
  use param_m, only: dp
  integer, intent(in) :: m
  real(dp), intent(in) :: rho(m)
  real(dp), intent(out) :: r(m)
  real(dp) :: x(nconteqn+1), y(nconteqn+1), d2(nconteqn+1), work1(3*nconteqn+4), s(m), tab(3)
  integer :: i, k, i1(2), it(3)

  if (eqmod /= "enabled" .or. radcoord == "sqtorflx") then
    r=rho*rzmax
    return
  endif

  k=nconteqn
  x(1:k)=eqrho(1:k)/rhomax
  y(1:k)=eqrz(1:k)
  if (x(k) < 1.-1.e-10) then    ! the last contour is a little inside of the edge
    k=k+1
    x(k)=1.
    y(k)=rzmax
  endif
  s=rho
  if (radcoord == "polflx") then
    x(1:k)=sqrt(x(1:k))
    s=sqrt(rho)
  endif
  i1=4
  it=[1,0,0]
  call coeff1(k,x,y,d2,i1,1,work1)
  do i=1,m
    call terp1(k,x,y,d2,s(i),1,tab,it)
    r(i)=tab(1)
  enddo
end subroutine rho2cm

end module tdrz_mod
