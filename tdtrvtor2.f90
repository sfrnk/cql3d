module tdtrvtor2_mod
  implicit none
  private
  public :: tdtrvtor2

contains

subroutine tdtrvtor2(f1,f2,vp,vp_,kopt)
  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use trans_m
  integer :: kopt
  integer :: i, i_, ilr, iyy, j, k, l, leff

!..............................................................
!     This routine takes the function f1 defined on the full
!     velocity mesh and interpolates it onto the velocity mesh
!     on which the transport is done. The new function is f2
!     and it has the same integral as f1 (particle conserving),
!     with vp and vp_ being the weights for f1 and f2 respectively.
!     That is: sum(f1(i)*vp(i)) = sum(f2(i)*vp_(i)), i=1,iy_(l)
!
!     This new version of tdtrvtor is such that two successive calls
!     to tdtrvtor2(f1,f2,.,.,iopt) and then tdtrrtov2(f2,f1b,.,.,iopt)
!     gives f1b = f1 at each point i=1,iy_(l)

!     kopt = 1: transformation of distribution function
!     2:       "        of quasilinear term (velsou) (ADI)
!     3:       "        of transport term (spasou)   (ADI)
!
!     Assumes that vp is vp(lrindx(l)) if kopt = 1 and vp(l) otherwise,
!     where l=1,lrors
!..............................................................

  real(dp) :: f1(0:iyp1,0:jxp1,ngen,*)
  real(dp) :: f2(0:iyp1,0:jxp1,ngen,*)
  real(dp) :: vp(iy,lrza), vp_(iy,lrza)
  real(dp) :: vpeff(iy,lrza), vpeff_(iy,lrza)
!.......................................................................
!     copy weight according to option

  do l=1,lrors
    if (kopt == 1) then
      ilr=lrindx(l)
      do i=1,iy_(l)
        vpeff(i,l)=vp(i,ilr)
        vpeff_(i,l)=vp_(i,ilr)
      end do
    else
      do i=1,iy_(l)
        vpeff(i,l)=vp(i,l)
        vpeff_(i,l)=vp_(i,l)
      end do
    endif
  end do

!.......................................................................
!     kopt=3: loop over lrz instead of lrors
!.......................................................................
  leff=lrors
  if (kopt == 3) leff=lrz

  call dcopy (iyjx2*ngen*leff,f1,1,f2,1)
  do k=1,ngen
    do l=1,leff
      itl=itl_(l)
      itu=itu_(l)
      iyy=iy_(l) !-YuP-101215: Don't use iy=; it's in common /params/
                 ! Don't let overwrite the cqlinput value!

      do j=1,jx
        f2(itl-2,j,k,l)=(f1(itl-2,j,k,l)*vpeff(itl-2,l)+ &
          f1(itl-1,j,k,l)*vpeff(itl-1,l)+ &
          f1(itl,j,k,l)*vpeff(itl,l)*.5)/vpeff_(itl-2,l)
        f2(itl+2,j,k,l)=(f1(itl+2,j,k,l)*vpeff(itl+2,l)+ &
          f1(itl+1,j,k,l)*vpeff(itl+1,l)+ &
          f1(itl,j,k,l)*vpeff(itl,l)*.5)/vpeff_(itl+2,l)
        f2(itu-2,j,k,l)=f2(itl+2,j,k,l)
        f2(itu+2,j,k,l)=(f1(itu+2,j,k,l)*vpeff(itu+2,l)+ &
          f1(itu+1,j,k,l)*vpeff(itu+1,l)+ &
          f1(itu,j,k,l)*vpeff(itu,l)*.5)/vpeff_(itu+2,l)

        if (kopt == 1) then
          if (f2(itl-2,j,k,l) /= zero) then
            f_vtor(j,k,(kopt-1)*6+1,l)= &
              f1(itl-2,j,k,l)/f2(itl-2,j,k,l)
          else
            f_vtor(j,k,(kopt-1)*6+1,l)=1.0
          endif
          if(f2(itl+2,j,k,l) /= zero) then
            f_vtor(j,k,(kopt-1)*6+2,l)= &
              f1(itl+2,j,k,l)/f2(itl+2,j,k,l)
          else
            f_vtor(j,k,(kopt-1)*6+2,l)=1.0
          endif
          if(f2(itu+2,j,k,l) /= zero) then
            f_vtor(j,k,(kopt-1)*6+3,l)= &
              f1(itu+2,j,k,l)/f2(itu+2,j,k,l)
          else
            f_vtor(j,k,(kopt-1)*6+3,l)=1.0
          endif
          if (f1(itl-2,j,k,l) /= zero) then
            f_vtor(j,k,(kopt-1)*6+4,l)=f1(itl,j,k,l)/f1(itl-2,j,k,l)
          else
            f_vtor(j,k,(kopt-1)*6+4,l)=1.0
          endif
          if (f1(itl+2,j,k,l) /= zero) then
            f_vtor(j,k,(kopt-1)*6+5,l)=f1(itl,j,k,l)/f1(itl+2,j,k,l)
          else
            f_vtor(j,k,(kopt-1)*6+5,l)=1.0
          endif
          if (f1(itu+2,j,k,l) /= zero) then
            f_vtor(j,k,(kopt-1)*6+6,l)=f1(itl,j,k,l)/f1(itu+2,j,k,l)
          else
            f_vtor(j,k,(kopt-1)*6+6,l)=1.0
          endif
        endif

      end do

      do i=itl-1,itl+1
        do j=1,jx
          i_=iyy+1-i
          f2(i,j,k,l)=0.
          f2(i_,j,k,l)=0.
        end do
      end do

    end do
  end do

  return
end subroutine tdtrvtor2

end module tdtrvtor2_mod
