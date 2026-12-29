module micgnbnd_mod
  use error_m, only: run_error
  use micgmbnd_mod, only: micgmbnd
  implicit none
  private
  public :: micgnbnd

contains

subroutine micgnbnd
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use solver_m
  use param_m, only: dp
  integer :: i, ilzhfs, m
  real(dp) :: ak0, bk0, dbnd, dm, s, sm, xlbmd2, xlbnd1, xu, ybnd

!..................................................................

!     This routine computes the "average" bounce time
!     in the region of velocity space (a sliver) about the
!     pass/trapped boundary. Note that the bounce time is infinite
!     on the p/t boundary (y(itl,l_)) but the singularity is
!     integrable.
!     See the user manual for mathematical details.
!..................................................................

  ybnd=(y(itl,l_)+y(itl-1,l_))*.5
  sm=(y(itl+1,l_)+y(itl,l_))*.5
  dbnd=cos(ybnd)/coss(itl,l_)-1.
  dm=-(cos(sm)/coss(itl,l_)-1.)

  ilzhfs=lz
  if (cqlpmod == "enabled" .and. numclas == 1) ilzhfs=lz/2+1
  !YuP[2025-12-12] added cqlpmod.eq."enabled" in the above line

!..................................................................
!     For standard circular cross section model..
!..................................................................

  if (psimodel == "axitorus") then
    betta(0,lr_)=0.
    betta(1,lr_)=1.
    alm(0,lr_)=1.
    alm(1,lr_)=-.5
    do m=2,mbet
      betta(m,lr_)=-((2*m-3)*betta(m-2,lr_)-(4.*m-4.) &
        *betta(m-1,lr_))/(2*m-1)
      alm(m,lr_)=(2*m-3)/(2.*m)*alm(m-1,lr_)
    end do
    ak0=1.38629
    bk0=.5
20  continue
    s=0.
    do m=0,mbet
      s=s-alm(m,lr_)*coss(itl,l_)**(2*m+1)*betta(m,lr_)*(dm+dbnd)
    end do
    s=s+coss(itl,l_)*sinn(itl,l_) &
      *(dm*(ak0-bk0*(log(2.*dm)-1.))+dbnd*(ak0-bk0*(log(2.*dbnd)-1.)))
    xlbnd(lr_)=s*8.*zmax(lr_)

!..................................................................
!     For non-circular geometries use alternate algorithm.
!............................................................

  else
    xlbnd1=4.*pi*coss(itl,l_)*coss(itl,l_)*tau(itl,lr_)
    call micgmbnd(xlbmd2)
    xlbnd(lr_)=(dbnd+dm)*(xlbnd1)+xlbmd2
  endif
  xu=xlbnd(lr_)/(twopi*sinn(itl,l_)*dy(itl,l_)*coss(itl,l_)*2.)
  dtau(itl,ilzhfs,lr_)=xu-tau(itl,lr_)
  dtau(itu,ilzhfs,lr_)=dtau(itl,ilzhfs,lr_)
  if (lmax(itl,lr_)+1 == ilzhfs) go to 60
  if (lmax(itl,lr_)+1 > lz) call run_error('micgnbnd','the turning point of the '// &
    'trapped-passing boundary is beyond the mesh along B')
  dtau(itl,lmax(itl,lr_)+1,lr_)=0.
  dtau(itu,lmax(itl,lr_)+1,lr_)=0.
60 continue
  lmax(itl,lr_)=ilzhfs
  lmax(itu,lr_)=ilzhfs
  tau(itl,lr_)=xu
  tau(itu,lr_)=xu
  do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
    vptb(i,lr_)=abs(coss(i,l_))*tau(i,lr_)
  end do
  return
end subroutine micgnbnd

end module micgnbnd_mod
