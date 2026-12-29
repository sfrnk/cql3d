module wpinitl_mod
  use bcast_mod, only: bcast, ibcast
  use error_m, only: run_error, txt
  implicit none
  private
  public :: wpinitl

contains

subroutine wpinitl
  use input_m
  use mesh_m
  use surf_m
  use cqlp_m
  use dist_m
  use solver_m
  use mpi_m
  use param_m, only: dp
  integer :: i, ii, illend, j, k, l
  real(dp) :: cvmgt, dp999, dpi

!..............................................................
!     Initialize some arrays for CQLP case (transport along B).
!     Computes the (Chang-Cooper) weights.
!..............................................................

!.......................................................................
!     1. Weights for defining f(s+1/2)= f(s+1)*(1-dls(s)) + f(s)*dls(s)
!.......................................................................

  do k=1,ngen
    do j=1,jx
      do l=0,ls+1
        do i=1,iy_(ls)
          dls(i,j,k,l)=.5
        end do
      end do
    end do
  end do

!.......................................................................
!     Ensures correct differentiation at end of intervals
!.......................................................................

  if (sbdry /= "periodic") then
    do k=1,ngen
      do j=1,jx
        do i=1,iy_(ls)
          dls(i,j,k,0)=0.
          dls(i,j,k,ls)=1.
        end do
      end do
    end do
  endif

!.......................................................................
!     2. If the s mesh is assumed periodic, the numeration of the mesh
!     points s(l) is changed, before solving the matrix problem, in
!     order to keep a band-type matrix. The new points are indexed
!     as follows:
!     1, 2, ls, 3, ls-1, ..., ls/2, ls-(ls/2-2), ls/2+1
!     Thus, the band-width is only twice the natural width. The following
!     arrays define the above transformation between the periodic and the
!     bounded mesh and vice versa (like points anti-clockwise on circle):
!     lsbtopr(1:ls)= 1, 2, 4, 6, .., ls, ls-1, ls-3, .., 5, 3
!     lsprtob(1:ls)= 1, 2, ls, 3, ls-1, ..., ls/2, ls-(ls/2-2), ls/2+1
!
!     If 10<nummods<21, then solve a periodic system with 2(ls-1) points
!.......................................................................

  if (sbdry == "periodic") then
    do l=2,ls/2
      lsbtopr(l)=(l-1)*2
      lsbtopr(ls+2-l)=lsbtopr(l)+1
      lsprtob((l-1)*2)=l
      lsprtob((l-1)*2+1)=ls+2-l
    end do
    lsbtopr(1)=1
    lsbtopr(ls/2+1)=ls
    lsprtob(1)=1
    lsprtob(ls)=ls/2+1
!     extra points: s(0)=s(ls) and s(ls+1)=s(1)
    lsbtopr(0)=3
    lsbtopr(ls+1)=1
  else
!     bounded case: one-to-one correspondance
    do l=0,ls+1
      lsbtopr(l)=l
      lsprtob(l)=l
    end do
  endif

!.......................................................................
!l    3. Define lower and upper limit for l mesh at each value of theta
!.......................................................................

!.......................................................................
!l    3.1 Define l_lower(i); the lowest index l for which pitch angle
!     index i is defined on the local transport pitch angle mesh.
!.......................................................................

  l_lower(:)=1 !YuP[2021]
  if (iy_(1) /= iy_(ls) .or. iy_(1) /= iy_(ls/2)) then
!     cannot have periodic mesh and not full l mesh
    illend=lrors
    if (sbdry == "periodic") illend=lrors/2+1
    do l=2,illend
      do i=iyh_(l-1)+1,iyh_(l)
        l_lower(i)=l
        l_lower(iymax+1-i)=l
      end do
    end do
  endif

!.......................................................................
!l    3.2 Define l_upper(i); the highest index l for which pitch angle
!     index i is defined on the local transport pitch angle mesh.
!.......................................................................
  call ibcast(l_upper,ls,iymax)
  if (iy_(1) /= iy_(ls) .or. iy_(1) /= iy_(ls/2)) then
    illend=lrors
    if (sbdry == "periodic") illend=lrors/2+1
    do l=illend-1,1,-1
      do i=iyh_(l+1)+1,iyh_(l)
        l_upper(i)=l
        l_upper(iymax+1-i)=l
      end do
    end do
  endif

!.......................................................................
!l    3.3 Check values of l_lower and l_upper
!     So far one assumes that l=1 is where all the particles pass (min. B)
!     => l_lower(i)=1 for all i
!     For l_upper, one should have i=iyh_(l) at l=l_upper(i), i>itl_(1)
!     and l_upper(i)=ls for i<=itl_(1)
!.......................................................................

  if (iymax /= iy_(1)) call run_error('wpinitl','error in the program: iymax is not iy_(1)')
  do i=1,iymax
    if (l_lower(i) /= 1) call run_error('wpinitl','error in the program: l_lower is not '// &
      '1') !all l_lower(i)=1 for all i
  end do

  do i=1,itl_(1) ! it is "one" in (1)
    if (l_upper(i) /= ls .or. l_upper(iy_(1)+1-i) /= ls) call run_error('wpinitl', &
      'error in the program: l_upper is not ls for passing particles')
       !YuP[2021-03-11] iymax-->iy_(1)
       ![actually, it is verified above that iymax=iy_(1) ]
  end do
  do i=itl_(1)+1,iyh_(1) ! it is "one" in (1)
    if (l_upper(min(i+1,iyh_(1))) /= l_upper(i)) then
      if (i /= iyh_(l_upper(i))) then
        call run_error('wpinitl','error in the program: iyh_ and l_upper do not agree at i='// &
          txt(i))
      endif
      if (iy_(l_upper(i))+1-i /= iyh_(l_upper(iy_(1)+1-i))+1) then
        call run_error('wpinitl','error in the program: iyh_ and l_upper do not agree at i='// &
          txt(iy_(1)+1-i))
      endif
       !YuP[2021-03-11] iymax-->iy_(1)
       ![actually, it is verified above that iymax=iy_(1) ]
    endif
  end do

!.......................................................................
!l    4. Initialize some variables
!.......................................................................
!l    4.1 fnp1 (which may be used before first time-step in wparsou)
!.......................................................................

  call dcopy(iyjx2*ngen*lrors,f(0,0,1,1),1,fnp0(0,0,1,1),1)
  call dcopy(iyjx2*ngen*lrors,f(0,0,1,1),1,fnp1(0,0,1,1),1)
  if (sbdry == "periodic") then
    call dcopy(iyjx2*ngen,fnp0(0,0,1,1),1,fnp0(0,0,1,lrors+1),1)
    call dcopy(iyjx2*ngen,fnp0(0,0,1,lrors),1,fnp0(0,0,1,0),1)
    call dcopy(iyjx2*ngen,fnp1(0,0,1,1),1,fnp1(0,0,1,lrors+1),1)
    call dcopy(iyjx2*ngen,fnp1(0,0,1,lrors),1,fnp1(0,0,1,0),1)
  endif

!.......................................................................
!l    4.2 electrostatic electric field
!.......................................................................

  call bcast(elparnw(0),elpar0,ls+2)

!.......................................................................
!l    4.3 Effective value of l-1,l,l+1 for a given l (ex:ls+1->1 if period.)
!.......................................................................

  do l=2,ls-1
    lpm1eff(l,-1)=l-1
    lpm1eff(l, 0)=l
    lpm1eff(l,+1)=l+1
  end do
  if (sbdry == "periodic") then
    lpm1eff(0,-1)=ls-1
    lpm1eff(0, 0)=ls
    lpm1eff(0,+1)=1
    lpm1eff(1,-1)=ls
    lpm1eff(1, 0)=1
    lpm1eff(1,+1)=2
    lpm1eff(ls,-1)=ls-1
    lpm1eff(ls, 0)=ls
    lpm1eff(ls,+1)=1
    lpm1eff(ls+1,-1)=ls
    lpm1eff(ls+1, 0)=1
    lpm1eff(ls+1,+1)=2
  else
!     assumes 0->1 and ls+1->ls
    lpm1eff(0,-1)=1
    lpm1eff(0, 0)=1
    lpm1eff(0,+1)=2
    lpm1eff(1,-1)=1
    lpm1eff(1, 0)=1
    lpm1eff(1,+1)=2
    lpm1eff(ls,-1)=ls-1
    lpm1eff(ls, 0)=ls
    lpm1eff(ls,+1)=ls
    lpm1eff(ls+1,-1)=ls-1
    lpm1eff(ls+1, 0)=ls
    lpm1eff(ls+1,+1)=ls
  endif

!.......................................................................
!l    4.4 Value ieff of theta at l=+-1 such that one stays the same i=cst line.
!     Mainly for fixed_mu case when following the i=cst line for i>iyh.
!     Set value to -999 if mesh point does not exist.
!.......................................................................

  dp999=999 !YuP[2021-04-02] was -999, but below we use '-dp999'
  ! so here the sign should be + .
  !In the original 1997 version, the usage was
  ! ilpm1ef(i,l,-1)=cvmgt(i,-999,i.le.iyh_(lpm1eff(l,-1)))
  do l=0,ls+1
    do i=1,iyh_(lpm1eff(l,0))
      dpi=i
      ilpm1ef(i,l,-1)=cvmgt(dpi,-dp999,i <= iyh_(lpm1eff(l,-1)))
      ilpm1ef(i,l, 0)=i
      ilpm1ef(i,l,+1)=cvmgt(dpi,-dp999,i <= iyh_(lpm1eff(l,+1)))
      ii=iy_(lpm1eff(l,0))+1-i
      dpi=iy_(lpm1eff(l,-1))+1-i
      ilpm1ef(ii,l,-1)=cvmgt(dpi,-dp999, &
        i <= iyh_(lpm1eff(l,-1)))
      ilpm1ef(ii,l, 0)=ii
      dpi=iy_(lpm1eff(l,+1))+1-i
      ilpm1ef(ii,l,+1)=cvmgt(dpi,-dp999, &
        i <= iyh_(lpm1eff(l,+1)))
    end do

!     i=0 and iy_(l)+1: set to i=1 and iy_(l) respectively such that df/dtheta
!     gives derivative at i=1/2 and iy_(l)-1/2 respectively
    ilpm1ef(0,l,-1)=ilpm1ef(1,l,-1)
    ilpm1ef(0,l, 0)=1
    ilpm1ef(0,l,+1)=ilpm1ef(1,l,+1)
    ii=iy_(lpm1eff(l,0))+1
    ilpm1ef(ii,l,-1)=ilpm1ef(iy_(lpm1eff(l,0)),l,-1)
    ilpm1ef(ii,l, 0)=iy_(lpm1eff(l,0))
    ilpm1ef(ii,l,+1)=ilpm1ef(iy_(lpm1eff(l,0)),l,+1)
  end do

  return
end subroutine wpinitl

end module wpinitl_mod
