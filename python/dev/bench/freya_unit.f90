! Test of the parts of NFREYA: random numbers, cross sections, and the path in the plasma.
! freya_test.py builds and runs it.
program freya_unit
  use frpart_mod
  use mpi_m
  use nbstop_mod, only: sigcx, sigei, sigii, sigvei
  use param_m, only: dp
  use zfreya_mod, only: inject, plasmabox
  use, intrinsic :: iso_fortran_env, only: int64
  implicit none
  integer :: nbad = 0

  call mpi_start
  call numbers
  call normal
  call sections
  call attenuation
  if (nbad > 0) error stop 1
  call mpi_finish

contains

subroutine check(what,ok,x)
  character(*), intent(in) :: what
  logical, intent(in) :: ok
  real(dp), intent(in) :: x
  print '(a,t58,1p,e11.3,2x,a)',what,x,merge('ok  ','FAIL',ok)
  if (.not.ok) nbad=nbad+1
end subroutine check

subroutine numbers
! Threefry-4x32-20: the values published with Random123 (kat_vectors), D.E. Shaw Research
  integer(int64) :: c(4,3), k(4,3), r(4,3), x(4)
  integer :: i
  c=0
  k=0
  c(:,2)=4294967295_int64
  k(:,2)=4294967295_int64
  c(:,3)=[int(z'243f6a88',int64),int(z'85a308d3',int64),int(z'13198a2e',int64),int(z'03707344',int64)]
  k(:,3)=[int(z'a4093822',int64),int(z'299f31d0',int64),int(z'082efa98',int64),int(z'ec4e6c89',int64)]
  r(:,1)=[int(z'9c6ca96a',int64),int(z'e17eae66',int64),int(z'fc10ecd4',int64),int(z'5256a7d8',int64)]
  r(:,2)=[int(z'2a881696',int64),int(z'57012287',int64),int(z'f6c7446e',int64),int(z'a16a6732',int64)]
  r(:,3)=[int(z'59cd1dbb',int64),int(z'b8879579',int64),int(z'86b5d00c',int64),int(z'ac8b6d84',int64)]
  do i=1,3
    call threefry(c(:,i),k(:,i),x)
    call check('threefry: wrong words, vector '//char(48+i),all(x == r(:,i)),1._dp*count(x /= r(:,i)))
  enddo
end subroutine numbers

subroutine normal
! Moments, over particles with a few numbers each, as they are used
  integer, parameter :: np = 200000
  type(rstream) :: s
  real(dp) :: a, b, u, m(4), mu(2)
  integer :: i
  m=0.
  mu=0.
  do i=1,np
    call rstart(s,16807._dp,1,i,1,1)
    u=runif(s)
    call rnorm2(s,a,b)
    mu=mu+[u,u**2]/np
    m=m+[a+b,a**2+b**2,a**4+b**4,a*b]/(2*np)
  enddo
! limits: 4 standard deviations
  call check('uniform: mean-1/2',abs(mu(1)-0.5) < 4./sqrt(12._dp*np),mu(1)-0.5)
  call check('uniform: mean square-1/3',abs(mu(2)-1./3.) < 4.*sqrt(4./45./np),mu(2)-1./3.)
  call check('normal: mean',abs(m(1)) < 4./sqrt(2._dp*np),m(1))
  call check('normal: variance-1',abs(m(2)-1.) < 4./sqrt(1._dp*np),m(2)-1.)
  call check('normal: fourth moment-3',abs(m(3)-3.) < 4.*sqrt(48._dp/np),m(3)-3.)
  call check('normal: correlation of a pair',abs(m(4)) < 2./sqrt(1._dp*np),m(4))
end subroutine normal

subroutine sections
! Against sigma_cx_janev, sigma_ion_i_janev, sigma_ion_e_janev and sigmav_ion_e_janev of
! cross_sections.py (centrifugal-mirror-0d)
  real(dp), parameter :: e(5) = [1._dp,10._dp,40._dp,100._dp,500._dp]
  real(dp), parameter :: cx(5) = [1.704921270e-15_dp,7.546505934e-16_dp,1.654910766e-16_dp, &
    9.978520638e-18_dp,6.136806019e-21_dp]
  real(dp), parameter :: ii(5) = [1.474104225e-19_dp,1.938995282e-17_dp,1.338377865e-16_dp, &
    1.134345929e-16_dp,3.499158594e-17_dp]
  real(dp), parameter :: ei(4) = [2.993483530e-17_dp,5.570618966e-17_dp,1.144348176e-17_dp, &
    1.494479808e-18_dp]
  real(dp), parameter :: sv(3) = [2.805131804e-08_dp,2.104625651e-08_dp,9.366873406e-09_dp]
  real(dp) :: x
  x=maxval(abs(sigcx(e)/cx-1.))
  call check('charge exchange, relative difference',x < 1.e-8,x)
  x=maxval(abs(sigii(e)/ii-1.))
  call check('ionization by ions',x < 1.e-8,x)
  x=maxval(abs(sigei([20._dp,100._dp,1000._dp,10000._dp])/ei-1.))
  call check('ionization by electrons',x < 1.e-8,x)
  x=maxval(abs([sigvei(0.1_dp),sigvei(1._dp),sigvei(10._dp)]/sv-1.))
  call check('ionization by electrons, average',x < 1.e-4,x)
end subroutine sections

subroutine attenuation
! A thin beam across a plasma with round flux surfaces: born ions in each half of each zone,
! against the integral of slen*exp(-integral of slen) along the path
  integer, parameter :: mi = 65, mj = 65, nz = 20, np = 400000, nstep = 200000
  type(plasmabox) :: g
  type(rstream) :: s
  real(dp) :: r(mi), z(mj), psi(mi,mj), slen(nz), p0(3), p(3), v(3), pz, t, dt, x, tau, chi, w, &
    p1(0:2*nz), n1(0:2*nz)
  integer :: i, iz, j, k, m, nused
  g=plasmabox(rin=100.,rmax=200.,zmin=-50.,zmax=50.,mi=mi,mj=mj,nz=nz,dri=(mi-1)/100.,dzi=(mj-1)/100., &
    psiax=0.,dpsi=45.**2,lsqrt=.true.)
  r=[(100.+100.*(i-1)/(mi-1),i=1,mi)]
  z=[(-50.+100.*(j-1)/(mj-1),j=1,mj)]
  do j=1,mj
    psi(:,j)=(r-150.)**2+z(j)**2
  enddo
  slen=[(0.04_dp*(1.-0.9*((i-0.5)/nz)**2),i=1,nz)]
  p0=[260._dp,-20._dp,3._dp]
  v=[-3.e8_dp,0.5e8_dp,0.2e8_dp]
  w=sqrt(sum(v**2))

! the exact zone, without a mesh
  p1=0.
  tau=0.
  dt=200./w/nstep
  do i=1,nstep
    t=(i-0.5)*dt
    p=p0+v*t
    x=sqrt((sqrt(p(1)**2+p(2)**2)-150.)**2+p(3)**2)/45.*nz
    if (x >= nz) then
      if (tau > 0.) exit      ! through
      cycle
    endif
    iz=int(x)+1
    k=iz
    if (sqrt(p(1)**2+p(2)**2) < 150.) k=nz+iz
    x=slen(iz)*w*dt
    p1(k)=p1(k)+exp(-tau)*(1.-exp(-x))
    tau=tau+x
  enddo
  p1(0)=exp(-tau)

  n1=0.
  do m=1,np
    call rstart(s,5._dp,3,m,0,0)
    p=p0
    call inject(s,g,mi,psi,r,z,slen,maxval(slen),p,v,iz,pz)
    k=iz
    if (iz > 0 .and. sqrt(p(1)**2+p(2)**2) < 150.) k=nz+iz
    n1(k)=n1(k)+1.
  enddo
  call check('path: fraction that goes through, difference',abs(n1(0)/np-p1(0)) &
    < 4.*sqrt(p1(0)*(1.-p1(0))/np),n1(0)/np-p1(0))
! The mesh moves the limits of the zones by up to (mesh width)**2/8*psi''. This is added to
! the statistical error.
  chi=0.
  nused=0
  do k=1,2*nz
    if (p1(k)*np < 20.) cycle
    nused=nused+1
    chi=chi+(n1(k)-np*p1(k))**2/(np*p1(k)+(0.01*np*p1(k))**2)
  enddo
  call check('path: ions born in each zone, chi**2/zones',chi/nused < 1.8 .and. nused > 25,chi/nused)
end subroutine attenuation

end program freya_unit
