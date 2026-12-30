module tdsetsxr_mod
  use bcast_mod, only: bcast
  use tddsig_mod, only: haugyp, tddsig
  implicit none
  private
  public :: tdsetsxr

contains

subroutine tdsetsxr(ien)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use sxr_m
  use work_m
  use param_m, only: dp
  integer :: ien
  integer :: i, j, m
  real(dp) :: hy2
  real(dp), allocatable :: ds(:,:), thet(:)
  save

!......................................................................
!     This subroutine computes the time independent piece of the SXR
!     (BREMSSTRAHLUNG) diagnostic. It involves an integral over the
!     differential scattering cross sections for electron-ion and
!     electron-electron collisions.
!     Argument ien of tdsetsxr is the photon energy index, indicating
!     photon energy enk(ien) in units of mc**2.
!     The results of the integration will be put into
!     sigsxr(1:jx,0:msxr,1:nen,2), where jx refers to the velocity
!     dimension, msxr the Legendre polynomial dimension, nen the
!     dimension of the photon energy spectrum, and the last
!     argument is for e-i and e-e collisions.
!......................................................................

!

!     Compute cos and sin arrays. Determine Legendre polynomials out to
!     order msxr.
!
  jval_(ien)=jx
  do j=1,jx
    if (tcsgm1(j)*fions(kelec) > en_(ien)) then
      jval_(ien)=j-1
      go to 307
    endif
  end do
307 continue
  if (ien > 1) go to 70
  temc1(1)=0.
  temc1(iy)=pi
  hy2=temc1(iy)/dfloat(iy-1)
  do i=2,iy-1
    temc1(i)=temc1(i-1)+hy2
  end do
  do i=1,iy
    temc2(i)=cos(temc1(i))
    temc3(i)=sin(temc1(i))
  end do
  do i=2,iy-1
    temc3(i)=twopi*temc3(i)*(temc1(i+1)-temc1(i-1))*0.5
  end do
  temc3(1)=pi*temc1(2)**2*0.25
  temc3(iy)=temc3(1)
  do i=1,iy
    pleg(0,i)=1.
    if (msxr == 0) cycle
    pleg(1,i)=temc2(i)
    do m=2,msxr
      pleg(m,i)=((2*m-1)*temc2(i)*pleg(m-1,i)-(m-1)*pleg(m-2,i))/m
    end do
  end do
70 continue
  call bcast(sigsxr(1,0,ien,1),zero,jx*(msxr+1))
  call bcast(sigsxr(1,0,ien,2),zero,jx*(msxr+1))

!.......................................................................
!     compute the integral.
!     Loop over Legendre coefficients.
!.......................................................................

!.......................................................................
!     For e-ion emission, use Z=1, and adjust in loop
!       using sigsxr for Zeff.ne.1, including Elwert factor
!     The cross section does not depend on m: ds has it for all angles
!     and velocities, calculated once, with all threads. (temc1 is the
!     master thread's own.)
!.......................................................................

  allocate(ds(jval_(ien):jx,iy),thet(iy))
  thet(1:iy)=temc1(1:iy)
  !$omp parallel do private(i,j) schedule(dynamic)
  do i=1,iy
    do j=jval_(ien),jx
      ds(j,i)=tddsig(enk(ien),x(j)*vnorm/clight,thet(i),one)
    end do
  end do
  !$omp end parallel do

  do m=0,msxr

!.......................................................................
!     Loop over theta (angle)
!.......................................................................

    do i=1,iy

!.......................................................................
!     Loop over velocity
!.......................................................................

      do j=jval_(ien),jx
        sigsxr(j,m,ien,1)=sigsxr(j,m,ien,1)+temc3(i)*pleg(m,i)* &
          ds(j,i)*x(j)*cint2(j)*vnorm/gamma(j)*one_
      end do
    end do
  end do

!.......................................................................
!     For e-e emission
!.......................................................................

  if (softxry /= "e-ion") then
    !$omp parallel do private(i,j) schedule(dynamic)
    do i=1,iy
      do j=jval_(ien),jx
        ds(j,i)=haugyp(gamm1(j)*restmkev,enk(ien)*restmkev,thet(i))
        !YuP[01-2011] replaced 512 by restmkev
      end do
    end do
    !$omp end parallel do
    do m=0,msxr

!.......................................................................
!     Loop over theta (angle)
!.......................................................................

      do i=1,iy

!.......................................................................
!     Loop over velocity
!.......................................................................

        do j=jval_(ien),jx
          sigsxr(j,m,ien,2)=sigsxr(j,m,ien,2)+temc3(i)*pleg(m,i)* &
            ds(j,i)*x(j)*cint2(j)*vnorm/gamma(j)*one_
        end do
      end do
    end do
  endif
  deallocate(ds,thet)

  return
end subroutine tdsetsxr

end module tdsetsxr_mod
