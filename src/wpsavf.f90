module wpsavf_mod
  implicit none
  private
  public :: wpsavf

contains

subroutine wpsavf
  use input_m
  use mesh_m
  use surf_m
  use cqlp_m
  use dist_m
  use solver_m
  integer :: i, j, k, l

!..............................................................
!     This routine saves various versions of the distribution
!     function.
!..............................................................

!.......................................................................

  if (relaxtsp /= "enabled" .or. n < nonavgf .or. &
    n > nofavgf) go to 200
  !Note: Default values:  relaxtsp="disabled", nonavgf=5, nofavgf=10

!.......................................................................
!l    1. relaxtsp=enabled: mix f_n and f_n+1
!.......................................................................

  do k=1,ngen
    do j=0,jx+1
      do l=0,ls+1
        do i=0,iymax+1  !YuP[2021-03-08] was i=0,iy_(l)+1
          !YuP: iy_() is decl. as iy_(lrors), i.e. No value at l=0.
          !For l=0, we could use iy.
          !Simply change iy_(l)-->iymax at any l point.
          !Some of i points may not be needed (when meshy="fixed_mu")
          !but it does not matter here. Copying the whole range in i.
          fnp0(i,j,k,l)=0.5*(fnp0(i,j,k,l)+fnp1(i,j,k,l))
          fnp1(i,j,k,l)=fnp0(i,j,k,l)
        end do
      end do
    end do
  end do
  call dcopy(iyjx2*ngen*ls,fnp1(0,0,1,1),1,f(0,0,1,1),1)
  !Why fnp1-->f_ ?  Commented [it messes up with diagnostics,
  !particularly with "9= Power computed from df/dt"]

  return

!.......................................................................
!l    2.  f=f_n+1
!.......................................................................

200 continue

  call dcopy(iyjx2*ngen*(ls+2),fnp1(0,0,1,0),1,fnp0(0,0,1,0),1)
  call dcopy(iyjx2*ngen*ls,fnp1(0,0,1,1),1,f(0,0,1,1),1)
  !Why fnp1-->f_ ?  Commented [it messes up with diagnostics,
  !particularly with "9= Power computed from df/dt"]

  return
end subroutine wpsavf

end module wpsavf_mod
