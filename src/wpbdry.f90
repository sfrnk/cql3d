module wpbdry_mod
  implicit none
  private
  public :: wpbdry

contains

subroutine wpbdry(kiorj,kspec,kleft,kright,kopt)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use cqlp_m
  use dist_m
  use solver_m
  use source_m
  use trans_m
  use param_m, only: dp
  integer :: kiorj, kspec, kleft, kright, kopt
  integer :: i, iband, iforbak, iief, iieff, inewtry, ipoint, ivelmid, iyend, iystart, &
    j, k, l, ll, lsrow
  real(dp) :: dx1, dx2, f1, f2, flin

!..............................................................
!     Determine boundary conditions for parallel transport
!
!     kopt = 1: y mesh assumed constant and kiorj is the j index
!     2: y mesh non constant (over l), kiorj is the i index
!     with i.le.iyh
!
!     Note: fnhalf is the value at midpoint l+1/2.
!     For mod(nummods,10).le.4 the value at nodes l is known in f
!     mod(nummods,10)  > 4: linear or quadr. interpolation
!
!     Backward and centered schemes : impose cond. at l=1
!     Forward schemes : impose cond. at l=ls
!
!     Assumes for
!     numindx = 1: backward scheme
!     2: back/forward for cos(theta)>0 and for/backward for i>iyh
!     depending if numixts=-1,+1 resp.
!     3: forward
!     4: centered
!..............................................................

  include 'wpadvnc.h'
  flin(dx1,dx2,f1,f2)=f1-(f2-f1)*dx1/dx2
!.......................................................................

  iband=kleft+kright+1

  if (kopt == 2) go to 500

!***********************************************************************
!*********************KOPT= 1  (case y-mesh constant) ***************
!***********************************************************************

  if (sbdry == "periodic") go to 200

!.......................................................................
!l    1. Bounded mesh
!.......................................................................

  ivelmid=1
  if (mod(nummods,10) <= 4) ivelmid=0
  if (sbdry == "zeroslop") go to 120
  if (sbdry == "pseudper") go to 130

!.......................................................................
!l    1.1 Fixed boundary case: f_n+1=f_n+1/2
!.......................................................................

  if (numindx == 3) go to 1120

!     left boundary: l=1
  iystart=1
  iyend=iy_(1)
  if (numindx == 2) then
    if (numixts == +1) iystart=iyh_(1)+1
    if (numixts == -1) iyend=iyh_(1)
  endif
  do i=iystart,iyend
    bndmats(i,1,1,1)=0.0
    bndmats(i,1,kleft+1,1)=1.0
    bndmats(i,1,iband,1)=0.0
    rhspar(1,i,1)=cvmgt(f(i,kiorj,kspec,1),flin(dszp5(1), &
      dszp5(1)+dszp5(2),fnhalf(i,kiorj,kspec,1), &
      fnhalf(i,kiorj,kspec,2)),ivelmid == 0)
  end do

!     right boundary: l=ls

1120 continue
  if (numindx == 2 .or. numindx == 3) then
    iystart=1
    iyend=iy_(ls)
    if (numindx == 2) then
      if (numixts == +1) iyend=iyh_(ls)
      if (numixts == -1) iystart=iyh_(ls)+1
    endif
    do i=iystart,iyend
      bndmats(i,ls,1,1)=0.0
      bndmats(i,ls,kleft+1,1)=1.0
      bndmats(i,ls,iband,1)=0.0
      rhspar(ls,i,1)=cvmgt(f(i,kiorj,kspec,ls),flin(dszm5(ls), &
        dszm5(ls)+dszm5(ls-1),fnhalf(i,kiorj,kspec,ls-1), &
        fnhalf(i,kiorj,kspec,ls-2)),ivelmid == 0)
    end do
  endif

  return

!.......................................................................
!l    1.2 Zero slopes: f(1)=f(2) and/or f(ls)=f(ls-1)
!.......................................................................

120 continue

  if (numindx == 3) go to 1220

!     left boundary: ls=1
  iystart=1
  iyend=iy_(1)
  if (numindx == 2) then
    if (numixts == +1) iystart=iyh_(1)+1
    if (numixts == -1) iyend=iyh_(1)
  endif
  do i=iystart,iyend
    bndmats(i,1,1,1)=0.0
    bndmats(i,1,kleft+1,1)=1.0
    bndmats(i,1,iband,1)=-1.0
    rhspar(1,i,1)=0.0
  end do

!     right boundary: l=ls

1220 continue
  if (numindx == 2 .or. numindx == 3) then
    iystart=1
    iyend=iy_(ls)
    if (numindx == 2) then
      if (numixts == +1) iyend=iyh_(ls)
      if (numixts == -1) iystart=iyh_(ls)+1
    endif
    do i=iystart,iyend
      bndmats(i,ls,1,1)=-1.0
      bndmats(i,ls,kleft+1,1)=1.0
      bndmats(i,ls,iband,1)=0.0
      rhspar(ls,i,1)=0.0
    end do
  endif

  return

!.......................................................................
!l    1.3 Fixed boundary case but pseudo-periodic boundary condition
!.......................................................................

130 continue

  return

!.......................................................................
!l    2. Periodic case
!.......................................................................

200 continue

!.......................................................................
!l    2.1 Fixed value at midplane, l=1
!     Note: l-1=0 -> l_effective=3 ; l+1=2 -> l_effective=2
!.......................................................................

  return

!.......................................................................
!l    2.3 Other boundary conditions for periodic case
!.......................................................................

230 continue

  return

!.......................................................................
!l    3. Up/down symmetric case, assumes periodic mesh
!.......................................................................

300 continue

  return

!***********************************************************************
!*********************KOPT= 2 (case y-mesh non-constant *************
!***********************************************************************

500 continue

  if (sbdry == "periodic") go to 600

!.......................................................................
!l    5. Bounded mesh
!.......................................................................

  ivelmid=1
  if (mod(nummods,10) <= 4) ivelmid=0
  if (sbdry == "zeroslop") go to 520

!.......................................................................
!l    5.1 Fixed boundary case: f_n+1=f_n+1/2
!.......................................................................

  if (numindx == 3) go to 510

!.......................................................................
!     left boundary: l=1 (backward or centered schemes)

!     i<iyh+1 : numindx=1, (2,numixts=-1) or 4
  if (numindx == 2 .and. numixts == +1) go to 5111
  do j=2,jx
    bndmats(j,1,1,1)=0.0
    bndmats(j,1,kleft+1,1)=1.0
    bndmats(j,1,iband,1)=0.0
    rhspar(1,j,1)=cvmgt(f(kiorj,j,kspec,1),flin(dszp5(1), &
      dszp5(1)+dszp5(2),fnhalf(kiorj,j,kspec,1), &
      fnhalf(kiorj,j,kspec,2)),ivelmid == 0)
  end do
5111 continue

!     i>iyh : numindx=1, (2,numixts=+1) or 4
  if (numindx == 2 .and. numixts == -1) go to 5121
  iieff=iy_(1)+1-kiorj
  do j=2,jx
    bndmats(j,1,1,2)=0.0
    bndmats(j,1,kleft+1,2)=1.0
    bndmats(j,1,iband,2)=0.0
    rhspar(1,j,2)=cvmgt(f(iieff,j,kspec,1),flin(dszp5(1), &
      dszp5(1)+dszp5(2),fnhalf(iieff,j,kspec,1), &
      fnhalf(iieff,j,kspec,2)),ivelmid == 0)
  end do
5121 continue

  if (numindx == 1 .or. numindx == 4) return

!.......................................................................
!     right boundary: l=l_upper(kiorj) (forward schemes)
510 continue
  ll=l_upper(kiorj)

!     i<iyh+1 : numindx=(2,numixts=+1) or 3
  if (numindx == 2 .and. numixts == -1) go to 5131
  do j=2,jx
    bndmats(j,ll,1,1)=0.0
    bndmats(j,ll,kleft+1,1)=1.0
    bndmats(j,ll,iband,1)=0.0
    rhspar(ll,j,1)=cvmgt(f(kiorj,j,kspec,ll),flin(dszm5(ll), &
      dszm5(ll)+dszm5(ll-1),fnhalf(kiorj,j,kspec,ll-1), &
      fnhalf(kiorj,j,kspec,ll-2)),ivelmid == 0)
  end do
5131 continue

!     i>iyh : numindx=(2,numixts=-1) or 3
  if (numindx == 2 .and. numixts == +1) go to 5141
  iieff=iy_(ll)+1-kiorj
  do j=2,jx
    bndmats(j,ll,1,2)=0.0
    bndmats(j,ll,kleft+1,2)=1.0
    bndmats(j,ll,iband,2)=0.0
    rhspar(ll,j,2)=cvmgt(f(iieff,j,kspec,ll),flin(dszm5(ll), &
      dszm5(ll)+dszm5(ll-1),fnhalf(iieff,j,kspec,ll-1), &
      fnhalf(iieff,j,kspec,ll-2)),ivelmid == 0)
  end do
5141 continue

  return

!.......................................................................
!l    5.2 Zero slopes: f(1)=f(2) and/or f(l_upper(i))=f(l_upper(i)-1)
!.......................................................................

520 continue

  if (numindx == 3) go to 521

!.......................................................................
!     left boundary: l=1 (backward or centered schemes)

!     i<iyh+1 : numindx=1, (2,numixts=-1) or 4
  if (numindx == 2 .and. numixts == +1) go to 5221
  do j=2,jx
    bndmats(j,1,1,1)=0.0
    bndmats(j,1,kleft+1,1)=1.0
    bndmats(j,1,iband,1)=-1.0
    rhspar(1,j,1)=0.0
  end do
5221 continue

!     i>iyh : numindx=1, (2,numixts=+1) or 4
  if (numindx == 2 .and. numixts == -1) go to 5231
  iieff=iy_(1)+1-kiorj
  do j=2,jx
    bndmats(j,1,1,2)=0.0
    bndmats(j,1,kleft+1,2)=1.0
    bndmats(j,1,iband,2)=-1.0
    rhspar(1,j,2)=0.0
  end do
5231 continue

  if (numindx == 1 .or. numindx == 4) return

!.......................................................................
!     right boundary: l=l_upper(i) (forward schemes)
521 continue
  ll=l_upper(kiorj)

!     i<iyh+1 : numindx=(2,numixts=+1) or 3
  if (numindx == 2 .and. numixts == -1) go to 5241
  do j=2,jx
    bndmats(j,ll,1,1)=-1.0
    bndmats(j,ll,kleft+1,1)=1.0
    bndmats(j,ll,iband,1)=0.0
    rhspar(ll,j,1)=0.0
  end do
5241 continue

!     i>iyh : numindx=(2,numixts=-1) or 3
  if (numindx == 2 .and. numixts == +1) go to 5251
  iieff=iy_(ll)+1-kiorj
  do j=2,jx
    bndmats(j,ll,1,2)=-1.0
    bndmats(j,ll,kleft+1,2)=1.0
    bndmats(j,ll,iband,2)=0.0
    rhspar(ll,j,2)=0.0
  end do
5251 continue

  return

!.......................................................................
!l    6. Periodic case (for non-constant y-mesh)
!.......................................................................

600 continue

!.......................................................................
!l    6.1 Impose fixed value at l=l_upper(i), if different from ls
!     (Assumes l_lower(i)=1=l_mdpln and
!     lsbtopr(ls-l_upper(i)+2)=lsbtopr(l_upper(i))+1 for all i)
!     Note: There are 4 boundary points at l=l_upper(i) and
!     l=ls-l_upper(i)+2 for i=kiorj and i=iymax+1-kiorj
!     => by reflection, we impose that f is symmetric at theta=pi/2
!     (that is, impose mid-value at iyh: 0.5*(f(iyh_(l))+f(iyh_(l)+1)))
!
!     New try: impose u*cos(theta)*df/ds same and opposite sign, thus impose:
!     df(iyh)/dt+df(iyh+1)/dt=velsou(iyh)+velsou(iyh+1)
!     and    f(iyh+1)=f(iyh), which gives
!     2*f_n+1(iyh)=f_n+1/2(iyh)+f_n+1/2(iyh+1)+dtreff*(velsou(iyh)+velsou(iyh+1))
!.......................................................................
  inewtry=1
!%OS***************************

!     no boundary conditions for passing particles (apart from periodicity)

  if (kiorj <= itl_(1)) return

  if (inewtry == 1) go to 620

!     special case if only one point: l_lower(i)=l_upper(i)=1
  if (l_upper(kiorj) == 1) then
    do j=2,jx
      bndmats(j,1,1,1)=0.0
      bndmats(j,1,1,2)=0.0
      bndmats(j,1,kleft+1,1)=1.0
      bndmats(j,1,kleft+1,2)=1.0
      bndmats(j,1,iband,1)=0.0
      bndmats(j,1,iband,2)=0.0
      rhspar(1,j,1)=f(kiorj,j,kspec,1)
      rhspar(1,j,2)=f(iy_(1)+1-kiorj,j,kspec,1)
    end do
    return
  endif

!     Dependent on scheme for numindx=2 (thus on numixts)
!     iforbak=1 if forward scheme for theta<pi/2 and backward otherwise
!     0 if backward  "     "     "        "  forward    "
  iforbak=(numixts+1)/2
  if (numindx /= 2) iforbak=-99

!     point (i=kiorj,l=l_upper(kiorj))
  if (iforbak == 1 .or. numindx == 3) then
    ll=l_upper(kiorj)
    iief=iy_(ll)+1-kiorj
    lsrow=lsbtopr(ll)
    do j=2,jx
      bndmats(j,lsrow,1,1)=0.0
      bndmats(j,lsrow,kleft+1,1)=1.0
      bndmats(j,lsrow,iband,1)=0.0
      rhspar(lsrow,j,1)=0.5*(f(kiorj,j,kspec,ll)+f(iief,j,kspec,ll))
    end do
  endif

!     point (i=iymax+1-kiorj,l=l_upper(kiorj))
  if (iforbak == 0 .or. numindx == 3) then
    ll=l_upper(kiorj)
    iief=iy_(ll)+1-kiorj
    lsrow=lsbtopr(ll)
    do j=2,jx
      bndmats(j,lsrow,1,2)=0.0
      bndmats(j,lsrow,kleft+1,2)=1.0
      bndmats(j,lsrow,iband,2)=0.0
      rhspar(lsrow,j,2)=0.5*(f(kiorj,j,kspec,ll)+f(iief,j,kspec,ll))
    end do
  endif

!     point (i=kiorj,l=ls+2-l_upper(kiorj))
  if (numindx == 1 .or. numindx == 4 .or. iforbak == 0) then
    ll=ls+2-l_upper(kiorj)
    iief=iy_(ll)+1-kiorj
    lsrow=lsbtopr(ll)
    do j=2,jx
      bndmats(j,lsrow,1,1)=0.0
      bndmats(j,lsrow,kleft+1,1)=1.0
      bndmats(j,lsrow,iband,1)=0.0
      rhspar(lsrow,j,1)=0.5*(f(kiorj,j,kspec,ll)+f(iief,j,kspec,ll))
    end do
  endif

!     point (i=iymax+1-kiorj,l=ls+2-l_upper(kiorj))
  if (numindx == 1 .or. numindx == 4 .or. iforbak == 1) then
    ll=ls+2-l_upper(kiorj)
    iief=iy_(ll)+1-kiorj
    lsrow=lsbtopr(ll)
    do j=2,jx
      bndmats(j,lsrow,1,2)=0.0
      bndmats(j,lsrow,kleft+1,2)=1.0
      bndmats(j,lsrow,iband,2)=0.0
      rhspar(lsrow,j,2)=0.5*(f(kiorj,j,kspec,ll)+f(iief,j,kspec,ll))
    end do
  endif

  return

!.......................................................................
!l    6.2 New try (See above)
!.......................................................................

620 continue

!     special case if only one point: l_lower(i)=l_upper(i)=1
  if (l_upper(kiorj) == 1) then
    do j=2,jx
      bndmats(j,1,1,1)=0.0
      bndmats(j,1,1,2)=0.0
      bndmats(j,1,kleft+1,1)=1.0
      bndmats(j,1,kleft+1,2)=1.0
      bndmats(j,1,iband,1)=0.0
      bndmats(j,1,iband,2)=0.0
      rhspar(1,j,1)=f(kiorj,j,kspec,1)+ &
        dtreff*velsou(kiorj,j,kspec,1)
      rhspar(1,j,2)=f(iy_(1)+1-kiorj,j,kspec,1)+ &
        dtreff*velsou(iy_(1)+1-kiorj,j,kspec,1)
    end do
    return
  endif

!     Dependent on scheme for numindx=2 (thus on numixts)
!     iforbak=1 if forward scheme for theta<pi/2 and backward otherwise
!     0 if backward  "     "     "        "  forward    "
  iforbak=(numixts+1)/2
  if (numindx /= 2) iforbak=-99

!     Replace all "four" equations by corresponding values

!     points (i=kiorj,ll=l_upper(kiorj)) and (i=iy_(ll)+1-kiorj,ll=l_upper(kiorj))
  ll=l_upper(kiorj)
  iief=iy_(ll)+1-kiorj
  lsrow=lsbtopr(ll)
  do ipoint=1,2
    do j=2,jx
      bndmats(j,lsrow,1,ipoint)=0.0
      bndmats(j,lsrow,2,ipoint)=0.0
      bndmats(j,lsrow,kleft+2,ipoint)=0.0
      bndmats(j,lsrow,iband,ipoint)=0.0
      bndmats(j,lsrow,kleft+1,ipoint)=2.0
      rhspar(lsrow,j,ipoint)=f(kiorj,j,kspec,ll)+f(iief,j,kspec,ll)+ &
        dtreff*(velsou(kiorj,j,kspec,ll)+velsou(iief,j,kspec,ll))
    end do
  end do

!     points (kiorj,ls+2-l_upper(kiorj)) and (iy_(ll)+1-kiorj,ls+2-l_upper(kiorj))
  ll=ls+2-l_upper(kiorj)
  iief=iy_(ll)+1-kiorj
  lsrow=lsbtopr(ll)
  do ipoint=1,2
    do j=2,jx
      bndmats(j,lsrow,1,ipoint)=0.0
      bndmats(j,lsrow,1,ipoint)=0.0
      bndmats(j,lsrow,kleft+2,ipoint)=0.0
      bndmats(j,lsrow,iband,ipoint)=0.0
      bndmats(j,lsrow,kleft+1,ipoint)=2.0
      rhspar(lsrow,j,ipoint)=f(kiorj,j,kspec,ll)+f(iief,j,kspec,ll)+ &
        dtreff*(velsou(kiorj,j,kspec,ll)+velsou(iief,j,kspec,ll))
    end do
  end do

  return

!.......................................................................
!l    6.3 Other boundary conditions for periodic case
!.......................................................................

630 continue

  return
end subroutine wpbdry

end module wpbdry_mod
