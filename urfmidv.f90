module urfmidv_mod
  use bcast_mod, only: bcast
  implicit none
  private
  public :: urfmidv_db, urfmidv_dc

contains

subroutine urfmidv_db(jmin,jmax)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use urf_m
  use work_m
  integer :: jmin, jmax
  integer :: i, j, jmax0, jminm
  save
!..................................................................
!     This routine redefines the velocity mesh points at the
!     half mesh points (j+1/2) so that the fluxes are defined
!     conveniently for differencing. (nn=2 means db,
!     nn=3 means dc).
!     It follows the subroutine coefmidv.
!..................................................................
!..................................................................
!     Special averaging for db; accounts for the
!     fact that near v=0  db is proportional to x**2.
!     Also see loops at the end of this routine.
!..................................................................

  jmax0=min0(jmax,jx-1)
  jminm=max0(jmin-1,1)

  do j=jmin,jmax
    do i=ilim2(j),ilim1(j)
      db(i,j)=db(i,j)/xsq(j)
    end do
  end do
  call dcopy(iy,db(1,2),1,db(1,1),1)

!     This averaging extends diffusion coeff range to jmin-1:
  do j=jminm,jmax0
    do i=ilim2d(j),ilim1d(j)
      temp1(i,j)=(db(i,j)+db(i,j+1))*.5
    end do
  end do

  if(jmax == jx) call bcast(temp1(1,jx),zero,iy)

!..................................................................
!     Define db at the pass-trapped boundaries
!     Possibly extends i-range of diffusion coeff. by +/- 1.
!..................................................................
  do j=jminm,jmax
    temp1(itl,j)=.5*( temp1(itl-1,j)/vptb(itl-1,lr_)+ &
      temp1(itl+1,j)/vptb(itl+1,lr_) )*vptb(itl,lr_)
    temp1(itu,j)=.5*( temp1(itu-1,j)/vptb(itu-1,lr_)+ &
      temp1(itu+1,j)/vptb(itu+1,lr_) )*vptb(itu,lr_)
  end do

!     ilim2d, ilim1d are extended by 1 in i-direction.
!..................................................................
!     special averaging for db
!..................................................................
  do j=jminm,jmax
    do i=ilim2d(j),ilim1d(j)
      db(i,j)=temp1(i,j)*xcensq(j)
    end do
  end do

  return
end subroutine urfmidv_db

!====================================================================
!====================================================================
subroutine urfmidv_dc(jmin,jmax)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use urf_m
  use work_m
  integer :: jmin, jmax
  integer :: i, j, jmax0, jminm
  save
!..................................................................
!     This routine redefines the velocity mesh points at the
!     half mesh points (j+1/2) so that the fluxes are defined
!     conveniently for differencing.
!     It follows the subroutine coefmidv.
!..................................................................
  jmax0=min0(jmax,jx-1)
  jminm=max0(jmin-1,1)
!     This averaging extends diffusion coeff range to jmin-1:
  do j=jminm,jmax0
    do i=ilim2d(j),ilim1d(j)
      temp1(i,j)=(dc(i,j)+dc(i,j+1))*.5
    end do
  end do

  if(jmax == jx) call bcast(temp1(1,jx),zero,iy)

!..................................................................
!     Set dc=0 at pi and 0
!     Effectively implements bc dF/d(theta) = 0 at pi and 0
!..................................................................
  do j=jminm,jmax
    temp1(1,j)=0.
    temp1(iy,j)=0.
  end do

!     ilim2d, ilim1d are extended by 1 in i-direction.
  do j=jminm,jmax
    do i=ilim2d(j),ilim1d(j)
      dc(i,j)=temp1(i,j)
    end do
  end do

  return
end subroutine urfmidv_dc

end module urfmidv_mod
