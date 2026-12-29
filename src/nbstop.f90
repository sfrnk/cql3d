! Stopping of a neutral hydrogen beam (H, D, T) in a plasma.
!
! nbstop        inverse mean free path in each zone of the FREYA mesh
! sigcx, sigii  charge exchange with, and ionization by, hydrogen ions, for atoms in the
!               ground state: R.K. Janev, D. Reiter, U. Samm, report Juel-4105 (2003),
!               eq. 44 and 40
! sigei         ionization by electrons, eq. 14 there
! The same fits and coefficients are in cross_sections.py of centrifugal-mirror-0d.
!
! In a dense plasma an atom can be excited first and ionized from the excited state. This
! raises the stopping by up to 40%. The factor for it, and the effect of impurities, are
! from the fit of S. Suzuki et al., Plasma Phys. Control. Fusion 40 (1998) 2097, eq. 28.
! !SF[2026-12-29] Its coefficients were taken from suzuki.c of ASCOT5, not from the paper.
!
! Energies are in keV/amu (sigei: eV), densities in cm**-3, cross sections in cm**2.
module nbstop_mod
  use error_m, only: txt, warn
  use param_m, only: dp
  implicit none
  private
  public :: nbstop, sigcx, sigii, sigei, sigvei, sigbar, fmulti

  real(dp), parameter :: pi = 3.14159265358979324_dp
  real(dp), parameter :: vamu = 4.3765e7_dp    ! speed for 1 keV/amu, cm/s, as in freya
  real(dp), parameter :: vel = 5.9310e7_dp     ! sqrt(2*1 eV/electron mass), cm/s
  real(dp), parameter :: ryd = 13.6_dp         ! ionization energy, eV, as in the fit

  ! Suzuki, density factor: A3 to A7, for 10-100 and 100-10000 keV/amu, for H, D, T
  real(dp), parameter :: am(5,2,3) = reshape([ &
    0.0137_dp, 0.454_dp,  0.403_dp,   -0.220_dp, 0.0666_dp, &
    0.0105_dp, 0.547_dp, -0.102_dp,    0.360_dp, -0.0298_dp, &
    0.0139_dp, 0.454_dp,  0.465_dp,   -0.273_dp, 0.0751_dp, &
    0.0105_dp, 0.547_dp, -0.0403_dp,   0.345_dp, -0.0288_dp, &
    0.0139_dp, 0.453_dp,  0.491_dp,   -0.294_dp, 0.0788_dp, &
    0.0105_dp, 0.547_dp, -0.00577_dp,  0.336_dp, -0.0282_dp],[5,2,3])

  ! Suzuki, impurities: mass number, and for both energy ranges the coefficients of
  ! [1, U, lnN, U*lnN] * [1, lnE, lnE**2], with U=ln(Te/keV) and N=ne/1.e13
  integer, parameter :: nzfit = 6
  integer, parameter :: mzfit(nzfit) = [4, 11, 12, 14, 16, 56]    ! He B C N O Fe
  real(dp), parameter :: bz(4,3,2,nzfit) = reshape([ &
    -0.792_dp, 0.420e-1_dp, 0.530e-1_dp, -0.139e-1_dp, 0.301_dp, -0.264e-1_dp, &
    -0.299e-1_dp, 0.607e-2_dp, 0.272e-3_dp, 0.611e-2_dp, 0.347e-2_dp, -0.919e-3_dp, &
    0.231_dp, 0.343_dp, -0.185_dp, -0.162e-1_dp, 0.105_dp, -0.703e-1_dp, &
    0.531e-1_dp, 0.342e-2_dp, -0.838e-2_dp, 0.415e-2_dp, -0.335e-2_dp, -0.221e-3_dp, &
    0.122_dp, 0.527e-1_dp, -0.430e-3_dp, -0.318e-2_dp, -0.151_dp, -0.364e-1_dp, &
    0.343e-2_dp, 0.151e-2_dp, 0.420e-1_dp, 0.692e-2_dp, -0.141e-2_dp, -0.290e-3_dp, &
    -0.732_dp, 0.183e-1_dp, -0.155_dp, -0.172e-1_dp, 0.321_dp, 0.946e-2_dp, &
    0.397e-1_dp, 0.420e-2_dp, -0.204e-1_dp, -0.619e-3_dp, -0.224e-2_dp, -0.254e-3_dp, &
    0.161_dp, 0.598e-1_dp, -0.336e-2_dp, -0.426e-2_dp, -0.157_dp, -0.396e-1_dp, &
    0.460e-2_dp, 0.219e-2_dp, 0.391e-1_dp, 0.711e-2_dp, -0.144e-2_dp, -0.385e-3_dp, &
    -0.101e1_dp, -0.865e-2_dp, -0.124_dp, -0.145e-1_dp, 0.391_dp, 0.161e-1_dp, &
    0.298e-1_dp, 0.332e-2_dp, -0.248e-1_dp, -0.104e-2_dp, -0.152e-2_dp, -0.189e-3_dp, &
    0.139_dp, 0.606e-1_dp, -0.306e-2_dp, -0.455e-2_dp, -0.133_dp, -0.394e-1_dp, &
    0.399e-2_dp, 0.236e-2_dp, 0.335e-1_dp, 0.690e-2_dp, -0.124e-2_dp, -0.405e-3_dp, &
    -0.102e1_dp, -0.139e-1_dp, -0.979e-1_dp, -0.117e-1_dp, 0.375_dp, 0.156e-1_dp, &
    0.224e-1_dp, 0.254e-2_dp, -0.226e-1_dp, -0.889e-3_dp, -0.104e-2_dp, -0.139e-3_dp, &
    0.111_dp, 0.541e-1_dp, -0.346e-3_dp, -0.368e-2_dp, -0.108_dp, -0.347e-1_dp, &
    0.193e-2_dp, 0.181e-2_dp, 0.280e-1_dp, 0.604e-2_dp, -0.841e-3_dp, -0.317e-3_dp, &
    -0.102e1_dp, -0.148e-1_dp, -0.674e-1_dp, -0.917e-2_dp, 0.359_dp, 0.143e-1_dp, &
    0.139e-1_dp, 0.184e-2_dp, -0.209e-1_dp, -0.732e-3_dp, -0.502e-3_dp, -0.949e-4_dp, &
    -0.110e-1_dp, 0.202e-1_dp, 0.946e-3_dp, -0.409e-2_dp, -0.666e-2_dp, -0.117e-1_dp, &
    -0.236e-3_dp, 0.202e-2_dp, 0.408e-2_dp, 0.185e-2_dp, -0.648e-4_dp, -0.313e-3_dp, &
    -0.820_dp, -0.636e-2_dp, 0.542e-1_dp, 0.395e-2_dp, 0.202_dp, 0.806e-3_dp, &
    -0.200e-2_dp, -0.178e-2_dp, -0.610e-2_dp, 0.651e-3_dp, 0.175e-2_dp, 0.146e-3_dp], &
    [4,3,2,nzfit])

contains

subroutine nbstop(ebeam,abeam,nz,nion,atw,zne,zni,zte,zti,zzi,slen)
! Inverse mean free path slen(1:nz), 1/cm, for a beam of ebeam keV and mass number abeam.
!     nion       ions, with mass number atw(k), density zni(i,k) and charge zzi(i,k).
!                Those with charge 1 are hydrogen, the others impurities.
!     zne, zte   electron density and temperature (keV); zti: ion temperature (keV)
! This is ne*sigma_H*(1+(Zeff-1)*S) as in the paper, with Zeff from the impurities given.
! The hydrogen ions are those which make the plasma neutral: zni gives only the mixture of
! H, D and T. So a plasma with impurities that are not given (nimp=0) has enough ions.
  integer, intent(in) :: nz, nion
  real(dp), intent(in) :: ebeam, abeam, atw(:), zne(:), zni(:,:), zte(:), zti(:), zzi(:,:)
  real(dp), intent(out) :: slen(:)
  integer :: i, k, ibeam
  real(dp) :: ea, vb, fm, dh, si, sh, z

  ea=ebeam/abeam
  vb=vamu*sqrt(ea)
  ibeam=min(3,max(1,nint(abeam)))
  do i=1,nz
    fm=fmulti(ea,zne(i),ibeam)
    dh=0.
    si=0.
    do k=1,nion
      if (nint(zzi(i,k)) /= 1) cycle
      dh=dh+zni(i,k)
      si=si+zni(i,k)*sigbar(ea,zti(i)/atw(k))
    enddo
    if (dh > 0.) then
      si=fm*si/dh
    else
      si=fm*sigbar(ea,zti(i)/2._dp)
    endif
    sh=si+fm*sigvei(zte(i))/vb
    slen(i)=zne(i)*sh
    do k=1,nion
      z=zzi(i,k)
      if (nint(z) == 1) cycle
      if (any(mzfit == nint(atw(k)))) then
        slen(i)=slen(i)+zni(i,k)*z*(z-1.)*simp(nint(atw(k)),ea,zne(i),zte(i))*sh
      else
        if (i == 1) call warn('nbstop','no fit of the beam stopping by an impurity: '// &
          'the scaling of Olson is used','(mass number '//txt(nint(atw(k)))//')')
        slen(i)=slen(i)+zni(i,k)*(sigolson(ea,z)-z*si)
      endif
    enddo
  enddo
end subroutine nbstop

elemental real(dp) function sigcx(e)
! Charge exchange H(1s) + H+
  real(dp), intent(in) :: e
  real(dp) :: x
  x=max(e,1.e-4_dp)
  sigcx=1.e-16_dp*3.2345_dp*log(235.88_dp/x+2.3713_dp) &
    /(1.+3.8371e-2_dp*x+3.8068e-6_dp*x**3.5_dp+1.1832e-10_dp*x**5.4_dp)
end function sigcx

elemental real(dp) function sigii(e)
! Ionization of H(1s) by H+
  real(dp), intent(in) :: e
  real(dp) :: x
  x=max(e,1.e-3_dp)
  sigii=1.e-16_dp*2.016e-3_dp*(exp(3.7154_dp*log(x)-3.9890e-2_dp*x)/(1.+0.31413_dp*x**2.1254_dp) &
    +6.3990e3_dp*exp(-61.897_dp/x)*log(1.+9.2731e3_dp*x)/x)
end function sigii

elemental real(dp) function sigei(e)
! Ionization of H(1s) by electrons of e eV
  real(dp), intent(in) :: e
  real(dp) :: x, y
  x=max(e/ryd,1._dp)
  y=1.-1./x
  sigei=1.e-13_dp/(ryd**2*x)*(0.18450_dp*log(x)+y*(-0.032226_dp+y*(-0.034539_dp &
    +y*(1.4003_dp+y*(-2.8115_dp+y*2.2986_dp)))))
end function sigei

pure real(dp) function sigvei(te)
! Average of sigei*v over Maxwellian electrons of te keV, cm**3/s: Simpson in u=ln(E/ryd)
  real(dp), intent(in) :: te
  integer, parameter :: n = 80
  integer :: i
  real(dp) :: t, h, e, s
  t=1.e3_dp*max(te,1.e-3_dp)
  h=log(1.+40.*t/ryd)/n
  s=0.
  do i=1,n    ! zero at u=0
    e=ryd*exp(i*h)
    s=s+sigei(e)*(e/t)**2*exp(-e/t)*merge(1._dp,2._dp*(1+mod(i,2)),i == n)
  enddo
  sigvei=2.*vel*sqrt(t/pi)*s*h/3.
end function sigvei

pure real(dp) function sigbar(ea,ti)
! Average of (sigcx+sigii)*v over Maxwellian ions, divided by the speed of the beam.
! ti: temperature divided by the mass number of the ions, keV/amu
  real(dp), intent(in) :: ea, ti
  integer, parameter :: n = 64
  integer :: i
  real(dp) :: vb, vt, g, h, s, a
  vb=sqrt(ea)    ! speeds in units of vamu
  vt=sqrt(max(ti,1.e-6_dp))
  a=max(0._dp,vb-6.*vt)
  h=(vb+6.*vt-a)/n
  s=0.
  do i=1,n    ! the ends contribute nothing
    g=a+(i-0.5)*h
    s=s+g**2*(sigcx(g**2)+sigii(g**2))*(exp(-((g-vb)/vt)**2)-exp(-((g+vb)/vt)**2))
  enddo
  sigbar=s*h/(sqrt(pi)*vt*ea)
end function sigbar

elemental real(dp) function whigh(e)
! Weight of the fits for more than 100 keV/amu: they are joined between 80 and 125
  real(dp), intent(in) :: e
  real(dp) :: x
  x=min(1._dp,max(0._dp,log(e/80._dp)/log(125._dp/80._dp)))
  whigh=x*x*(3.-2.*x)
end function whigh

elemental real(dp) function fmulti(ea,dne,ibeam)
! Increase of the stopping by ionization in more than one step. Below 10 keV/amu there
! is no fit, and the value there is used. ibeam: 1 H, 2 D, 3 T
  real(dp), intent(in) :: ea, dne
  integer, intent(in) :: ibeam
  integer :: m
  real(dp) :: e, x, f(2)
  e=min(1.e4_dp,max(10._dp,ea))
  x=log(e)
  do m=1,2
    f(m)=(1.-exp(-am(1,m,ibeam)*dne*1.e-13_dp))**am(2,m,ibeam) &
      *(am(3,m,ibeam)+x*(am(4,m,ibeam)+x*am(5,m,ibeam)))
  enddo
  fmulti=1.+f(1)+whigh(e)*(f(2)-f(1))
end function fmulti

pure real(dp) function simp(m,ea,dne,te)
! S of an impurity with mass number m: stopping is increased by the factor 1+(Zeff-1)*S
  integer, intent(in) :: m
  real(dp), intent(in) :: ea, dne, te
  integer :: iz, l
  real(dp) :: e, x, u, w(4), s(2)
  iz=findloc(mzfit,m,1)
  e=min(1.e4_dp,max(10._dp,ea))
  x=log(e)
  u=log(min(50._dp,max(1._dp,te)))
  w(1)=1.
  w(2)=u
  w(3)=log(dne*1.e-13_dp)
  w(4)=w(3)*u
  do l=1,2
    s(l)=sum(w*(bz(:,1,l,iz)+x*(bz(:,2,l,iz)+x*bz(:,3,l,iz))))
  enddo
  simp=s(1)+whigh(e)*(s(2)-s(1))
end function simp

elemental real(dp) function sigolson(ea,z)
! Loss of the electron to an ion of charge z: R.E. Olson et al., Phys. Rev. Lett. 41
! (1978) 163
  real(dp), intent(in) :: ea, z
  real(dp) :: x
  x=ea/(32.*z)
  sigolson=4.6e-16_dp*z*(1.-exp(-x))/x
end function sigolson

end module nbstop_mod
