module sourcpwr_mod
  use bcast_mod, only: bcast
  implicit none
  private
  public :: sourcpwr

contains

subroutine sourcpwr(k)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use equil_m
  use source_m
  use work_m
  use param_m, only: dp
  integer :: k
  integer :: i, j
  real(dp) :: s

!..................................................................
!     This routine computes the Neutral Beam (or KO) power in Watts/cc
!..................................................................

  call bcast(tam1,zero,jx)
  do i=1,iy
    do j=1,jx
      if(gone(i,j,k,lgone(lr_)) == zero)then !YuP[2017-11-21] added.
       !YuP: added gone() check: ONLY COUNT not-lost particles.
       !YuP: This is similar to the CQL3D-FOW version (added on 03/23/2015)
        tam1(j)=tam1(j)+source(i,j,k,l_)*cynt2(i,l_)*vptb(i,lr_) !after[2022-02-11]
        !Note: tam1 is needed for sorpw_nbi below, which is only used
        !for plots and NetCDF file.
        !It has no effect on the source operator or solution.
        !The consequence of adding if(gone..) condition is
        !the drop of NBI power profile at plasma edge
        !(if lossmode is not disabled) because of banana+Larm.rad losses;
        !see tdpltjop, plot 'FSA SOURCE POWER DEN: ...';
        !Also, 'Power from NBI', and 'Power integrated over radius'
        !become smaller (values are printed in *.ps file).
      endif
    end do
  end do
  s=0.
  do j=1,jx
    s=s+tam1(j)*tcsgm1(j)*cint2(j) !tcsgm1=2*(clight/vnorm)**2*(gamma-1)
  end do

!..................................................................
!     Source power of species k in Watts/cc averaged over the flux surface
!..................................................................
  !YuP[2022-02-11] Could make a func of l_ (in CQLP - along field line)
  sorpw_nbi(k,lr_)=s*fions(k)*one_*1.6022e-16*zmaxpsii(lr_) !NBI(or KO) source
  !Note: fions(k)=.5*fmass(k)*vnorm**2/ergtkev   [for all k]
  !so "fions" could refer to electron, too.

  return
end subroutine sourcpwr

end module sourcpwr_mod
