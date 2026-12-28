module micgmbnd_mod
  use psif_mod, only: psif
  implicit none
  private
  public :: micgmbnd

contains

subroutine micgmbnd(xlbmd2)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use param_m, only: dp
  real(dp) :: xlbmd2
  integer :: l
  real(dp) :: ab, alph, delmu, hh, psi1, psi2, ul, umns, umx2, upls, ustar, ustar2, &
    uumns, uupls, uz

!......................................................................
!     This routine computes the pass/trapped boundary volume element.
!     See the user manual for mathematical details (pp. 101 and 130-131
!      of Killeen, Kerbel, McCoy, Mirin book).
!     It is called from subroutine micgnbnd.
!......................................................................

  save

  uupls=((y(itl-1,l_)+y(itl,l_))*.5)
  uumns=((y(itl,l_)+y(itl+1,l_))*.5)
  upls=cos(uupls)
  umns=cos(uumns)
  delmu=(upls-umns)*0.005
  hh=zmax(lr_)-zstar
  psi1=psif(zstar)
  psi2=psif(zmax(lr_))
  xlbmd2=0.
  do l=1,200
    uz=l
    ul=(uz-.5)*delmu+umns
    ustar2=(1.-psif(zstar)*(1.-ul**2))
    ustar=sqrt(ustar2)
    umx2=(1.-psif(zmax(lr_))*(1.-ul**2))
    alph=1./sqrt(1.-umx2/ustar2)
    ab=abs((alph+1)/(alph-1))
    xlbmd2=xlbmd2+twopi*hh*delmu*ul/ustar*alph*log(ab)
100 format(i4,3(1pe16.8),3(1pe10.2))
  end do
  return
end subroutine micgmbnd

end module micgmbnd_mod
