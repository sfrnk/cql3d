! Path of one neutral particle of a beam: from the source (sorspt1) through the apertures to
! the pivot point (rotate), and into the plasma (inject). From NFREYA of ONETWO.
! Everything here works on one particle and changes only its arguments.
module zfreya_mod
  use error_m, only: run_error, txt
  use frpart_mod, only: rnorm2, rstream, runif
  use param_m, only: dp, nap
  implicit none
  private
  public :: beamline, inject, neutralized, plasmabox, rotate, sorspt1

  ! What the apertures and the source of one beam need. Lengths in cm.
  type :: beamline
    logical :: circ, lps                   ! bshape is "circ", "rect-lps"
    logical :: two                         ! two sources (nsourc=2)
    real(dp) :: height, width              ! bheigh, bwidth
    real(dp) :: hfoc, vfoc, hdiv, vdiv     ! bhfoc, bvfoc; bhdiv, bvdiv in radian/sqrt(2)
    real(dp) :: frac                       ! sfrac1
    integer :: naptr, iatype(nap)          ! apertures; 1-4 source, 5-9 beam axis
    real(dp) :: aheigh(nap), awidth(nap), alen(nap)
    real(dp) :: hofset, vofset, blenp      ! bhofset, bvofset
    real(dp) :: ct, st, ctp, stp           ! angles from source axis to beam axis
    real(dp) :: cv, sv, ch, sh             ! anglev, angleh
    real(dp) :: rpivot, zpivot
  end type beamline

  ! The box around the plasma and the mesh of the poloidal flux
  type :: plasmabox
    real(dp) :: rin, rmax, zmin, zmax
    integer :: mi, mj, nz                  ! size of the mesh, number of zones
    real(dp) :: dri, dzi                   ! 1/mesh width
    real(dp) :: psiax, dpsi                ! flux on axis, and from there to the edge
    logical :: lsqrt                       ! zones are equal in sqrt(flux), else in flux
  end type plasmabox

contains

real(dp) function neutralized(e)
! Fraction of a beam of e keV/amu that is neutral after the neutralizer: from a table,
! interpolated quadratically in the logarithm
  real(dp), intent(in) :: e
  integer, parameter :: n = 15
  real(dp), parameter :: x(n) = [4._dp,6._dp,8._dp,10._dp,20._dp,30._dp,40._dp,60._dp, &
    80._dp,100._dp,200._dp,300._dp,400._dp,600._dp,800._dp]
  real(dp), parameter :: y(n) = [8.95e-1_dp,8.75e-1_dp,8.70e-1_dp,8.65e-1_dp,8.20e-1_dp, &
    7.25e-1_dp,6.25e-1_dp,4.40e-1_dp,2.90e-1_dp,1.90e-1_dp,2.40e-2_dp,5.25e-3_dp, &
    1.20e-3_dp,1.60e-4_dp,5.40e-5_dp]
  integer :: i
  real(dp) :: a, b, c
  do i=2,n-2
    if (x(i) >= e) exit
  enddo
  a=(e-x(i))*(e-x(i+1))/((x(i-1)-x(i))*(x(i-1)-x(i+1)))
  b=(e-x(i-1))*(e-x(i+1))/((x(i)-x(i-1))*(x(i)-x(i+1)))
  c=(e-x(i-1))*(e-x(i))/((x(i+1)-x(i-1))*(x(i+1)-x(i)))
  neutralized=exp(a*log(y(i-1))+b*log(y(i))+c*log(y(i+1)))
end function neutralized

subroutine sorspt1(s,b,vbeam,isourc,p,v)
! Position p and velocity v at the source, in coordinates of the source: origin in its
! center, and x along its axis, against the direction of the beam.
!     isourc     1, or -1 for the second (lower or left) source
  type(rstream), intent(inout) :: s
  type(beamline), intent(in) :: b
  real(dp), intent(in) :: vbeam
  integer, intent(out) :: isourc
  real(dp), intent(out) :: p(3), v(3)
  real(dp) :: thy, thz

  isourc=1
  if (b%two) then
    if (runif(s) > b%frac) isourc=-1
  endif
  p(1)=0.
  do
    p(2)=runif(s)-0.5_dp
    p(3)=runif(s)-0.5_dp
    if (.not.b%circ .or. p(2)**2+p(3)**2 <= 0.25_dp) exit
  enddo
  p(2)=p(2)*b%width
  p(3)=p(3)*merge(b%width,b%height,b%circ)

  v=[-1._dp,-p(2)/b%hfoc,-p(3)/b%vfoc]
  if (b%lps) then
!   long pulse source of DIII-D: only the upper and lower modules are inclined
    v(2)=0.
    if (abs(p(3)) <= 12.) v(3)=0.
  endif
  v=v*(vbeam/sqrt(sum(v**2)))
  call rnorm2(s,thz,thy)
  v(2)=v(2)+thy*b%hdiv*v(1)
  v(3)=v(3)+thz*b%vdiv*v(1)
end subroutine sorspt1

subroutine rotate(b,isourc,p,v,lost)
! From the source through all apertures to the pivot point.
!     p, v     in: coordinates of the source. out: x, y horizontal, z vertical, origin in
!              the center of the torus; x-axis through the pivot point
!     lost     the particle is stopped by an aperture
  type(beamline), intent(in) :: b
  integer, intent(in) :: isourc
  real(dp), intent(inout) :: p(3), v(3)
  logical, intent(out) :: lost
  integer :: i, i1
  real(dp) :: a

  lost=.true.
  i1=0
  if (b%two) then
!   apertures on the axis of the source
    a=0.
    do i=1,b%naptr
      if (b%iatype(i) > 4) exit
      p=p-v*((b%alen(i)-a)/v(1))
      a=b%alen(i)
      if (.not.passes(b,i,p(2),p(3))) return
      i1=i
    enddo
!   turn to the axis of the beam, and move the origin there
    call turn(p(1),p(3),b%ct,-isourc*b%st)
    call turn(v(1),v(3),b%ct,-isourc*b%st)
    call turn(p(1),p(2),b%ctp,-isourc*b%stp)
    call turn(v(1),v(2),b%ctp,-isourc*b%stp)
    p(2)=p(2)+isourc*b%hofset
    p(3)=p(3)+isourc*b%vofset
  endif
! apertures on the axis of the beam
  a=abs(p(1))
  do i=i1+1,b%naptr
    if (b%alen(i) < a) call run_error('rotate','the distances alen of the beam apertures must '// &
      'increase: aperture '//txt(i))
    p=p-v*((b%alen(i)-a)/v(1))
    a=b%alen(i)
    if (.not.passes(b,i,p(2),p(3))) return
  enddo
! to the pivot point
  p=p-v*((b%blenp+p(1))/v(1))
  p(1)=0.
  call turn(p(1),p(3),b%cv,b%sv)
  call turn(v(1),v(3),b%cv,b%sv)
  call turn(p(1),p(2),b%ch,b%sh)
  call turn(v(1),v(2),b%ch,b%sh)
  p(1)=p(1)+b%rpivot
  p(3)=p(3)+b%zpivot
  lost=.false.
end subroutine rotate

pure subroutine turn(x,y,c,s)
  real(dp), intent(inout) :: x, y
  real(dp), intent(in) :: c, s
  real(dp) :: t
  t=x*c+y*s
  y=-x*s+y*c
  x=t
end subroutine turn

pure logical function passes(b,i,y,z)
! Whether a particle passes aperture i
  type(beamline), intent(in) :: b
  integer, intent(in) :: i
  real(dp), intent(in) :: y, z
  logical :: ly, lz
  ly=abs(y) <= 0.5*b%awidth(i)
  lz=abs(z) <= 0.5*b%aheigh(i)
  select case (b%iatype(i))
  case (1,5)    ! circ
    passes=y**2+z**2 <= (0.5*b%awidth(i))**2
  case (2,6)    ! rect
    passes=ly .and. lz
  case (3,7)    ! vert
    passes=lz
  case (4,8)    ! horiz
    passes=ly
  case default  ! d3d
    passes=abs(z) <= 24.75 .and. abs(y) <= 21.7 .and. &
      (abs(y) <= 13.45 .or. abs(z) <= 24.75*(1.-(abs(y)-13.45)/8.25))
  end select
end function passes

subroutine inject(s,g,ldp,psi,r,z,slen,smax,p,v,izone,pzone)
! Follow a particle from the pivot point into the plasma, until it is ionized.
!     slen(1:nz) inverse mean free path in each zone, and smax the largest of them. With
!                steps for smax everywhere, a collision is real with probability
!                slen/smax (method of null collisions)
!     p          in: any point of the path. out: where the particle is ionized
!     izone      zone there, or 0 if the particle goes through or past the plasma
!     pzone      poloidal flux there
  type(rstream), intent(inout) :: s
  type(plasmabox), intent(in) :: g
  integer, intent(in) :: ldp
  real(dp), intent(in) :: psi(ldp,*), r(*), z(*), slen(*), smax, v(3)
  real(dp), intent(inout) :: p(3)
  integer, intent(out) :: izone
  real(dp), intent(out) :: pzone
  real(dp) :: p0(3), t, t2, dt

  izone=0
  pzone=0.
  call timtor(g,p,v,t,t2)
  dt=1./(smax*sqrt(sum(v**2)))
  p0=p
  do
    t=t-log(runif(s))*dt
    if (t >= t2) return
    p=p0+v*t
    call zone(g,ldp,psi,r,z,sqrt(p(1)**2+p(2)**2),p(3),izone,pzone)
    if (izone <= g%nz) then
      if (runif(s)*smax <= slen(izone)) return
    endif
    izone=0
  enddo
end subroutine inject

pure subroutine zone(g,ldp,psi,r,z,rp,zp,izone,pzone)
! Poloidal flux and zone at (rp,zp): bilinear, and cubic near the magnetic axis
  type(plasmabox), intent(in) :: g
  integer, intent(in) :: ldp
  real(dp), intent(in) :: psi(ldp,*), r(*), z(*), rp, zp
  integer, intent(out) :: izone
  real(dp), intent(out) :: pzone
  integer :: i, j
  real(dp) :: a, b, x

  i=min(max(int((rp-r(1))*g%dri)+1,1),g%mi-1)
  j=min(max(int((zp-z(1))*g%dzi)+1,1),g%mj-1)
  if (minval(psi(i:i+1,j:j+1))-g%psiax >= 0.02*g%dpsi) then
    a=(rp-r(i))*g%dri
    b=(zp-z(j))*g%dzi
    pzone=(1.-b)*((1.-a)*psi(i,j)+a*psi(i+1,j))+b*((1.-a)*psi(i,j+1)+a*psi(i+1,j+1))
  else
    i=min(max(i-1,1),g%mi-3)
    j=min(max(j-1,1),g%mj-3)
    pzone=dot_product(cubic(r(i:i+3),rp),matmul(psi(i:i+3,j:j+3),cubic(z(j:j+3),zp)))
  endif
  pzone=max(pzone,g%psiax)
  x=(pzone-g%psiax)/g%dpsi
  if (g%lsqrt) x=sqrt(x)
  izone=int(min(x,2._dp)*g%nz)+1
end subroutine zone

pure function cubic(x,xp) result(w)
! Weights of four points for the cubic polynomial through them
  real(dp), intent(in) :: x(4), xp
  real(dp) :: w(4)
  integer :: i, k
  w=1.
  do i=1,4
    do k=1,4
      if (k /= i) w(i)=w(i)*(xp-x(k))/(x(i)-x(k))
    enddo
  enddo
end function cubic

subroutine timtor(g,p,v,t1,t2)
! Times when a particle, which is at p at t=0, enters and leaves the box. t2=t1 if it
! misses the box. The inner side of the box ends the path.
  type(plasmabox), intent(in) :: g
  real(dp), intent(in) :: p(3), v(3)
  real(dp), intent(out) :: t1, t2
  integer :: i, n
  real(dp) :: a, b, d, t(6), edge(2), x

  n=0
  a=v(1)**2+v(2)**2
  if (a > 0.) then
    b=v(1)*p(1)+v(2)*p(2)
    edge=[g%rin,g%rmax]
    do i=1,2
      d=b**2-a*(p(1)**2+p(2)**2-edge(i)**2)
      if (d <= 0.) cycle
      call add((-b-sqrt(d))/a)
      call add((-b+sqrt(d))/a)
    enddo
  endif
  if (v(3) /= 0.) then
    edge=[g%zmin,g%zmax]
    do i=1,2
      x=(edge(i)-p(3))/v(3)
      d=sqrt((p(1)+v(1)*x)**2+(p(2)+v(2)*x)**2)
      if (d < g%rin .or. d > g%rmax) cycle
      n=n+1
      t(n)=x
    enddo
  endif
  t1=0.
  t2=0.
  if (n < 2) return
  i=minloc(t(1:n),1)
  t1=t(i)
  t(i)=huge(a)
  t2=minval(t(1:n))
contains
  subroutine add(x)
    real(dp), intent(in) :: x
    real(dp) :: zz
    zz=p(3)+v(3)*x
    if (zz < g%zmin .or. zz > g%zmax) return
    n=n+1
    t(n)=x
  end subroutine add
end subroutine timtor

end module zfreya_mod
