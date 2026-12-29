module tdtrvtor_mod
  use error_m, only: run_error, txt
  use tdtrchkd_mod, only: tdtrchkd
  implicit none
  private
  public :: tdtrvtor

contains

subroutine tdtrvtor(f1,f2)
  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use plot_m
  use trans_m
  integer :: i, i_, ilr, iyy, j, k, l

!..............................................................
!     This routine takes the distribution f1 defined on the full
!     velocity mesh and interpolates it onto the velocity mesh
!     on which the transport is done. The new distribution is f2
!     and it has the same density as f1 (particle conserving).
!..............................................................

  real(dp) :: f1(0:iyp1,0:jxp1,ngen,0:*)
  real(dp) :: f2(0:iyp1,0:jxp1,ngen,0:*)
  real(dp) :: denrad(ngen,lrorsa),denvel(ngen,lrorsa)

  call dcopy (iyjx2*ngen*(lrors+1),f1,1,f2,1)

  call tdtrchkd(f1,vpint,denvel)

!BH070419:   removing special itl,itu treatment for ipacktp=0
  if (ipacktp == 3) then

    do k=1,ngen
      do l=1,lrors
        ilr=lrindx(l)
        itl=itl_(l)
        itu=itu_(l)
        iyy=iy_(l) !-YuP-101215: Don't use iy=; it is shared (input_m)
                   ! Don't let overwrite the cqlinput value!
        do j=1,jx
          do i=itl-1,itl+1
            i_=iyy+1-i
            f2(i,j,k,l)=0.
            f2(i_,j,k,l)=0.
          end do

          if (f1(itl,j,k,l) /= zero) then
            f_lm(j,k,l)=f1(itl-1,j,k,l)/f1(itl,j,k,l)
            f_lp(j,k,l)=f1(itl+1,j,k,l)/f1(itl,j,k,l)
            f_up(j,k,l)=f1(itu+1,j,k,l)/f1(itl,j,k,l)
          else
            f_lm(j,k,l)=1.0
            f_lp(j,k,l)=1.0
            f_up(j,k,l)=1.0
          endif

          f2(itl-2,j,k,l)=(f1(itl-2,j,k,l)*vpint(itl-2,ilr)+ &
            f1(itl-1,j,k,l)*vpint(itl-1,ilr)+ &
            f1(itl,j,k,l)*vpint(itl,ilr)*.5)/vpint_(itl-2,ilr)
          f2(itl+2,j,k,l)=(f1(itl+2,j,k,l)*vpint(itl+2,ilr)+ &
            f1(itl+1,j,k,l)*vpint(itl+1,ilr)+ &
            f1(itl,j,k,l)*vpint(itl,ilr)*.5)/vpint_(itl+2,ilr)
          f2(itu+2,j,k,l)=(f1(itu+2,j,k,l)*vpint(itu+2,ilr)+ &
            f1(itu+1,j,k,l)*vpint(itu+1,ilr)+ &
            f1(itu,j,k,l)*vpint(itu,ilr)*.5)/vpint_(itu+2,ilr)
          f2(itu-2,j,k,l)=f2(itl+2,j,k,l)
        end do
      end do
    end do

  elseif (ipacktp /= 0) then
    call run_error('tdtrvtor','error in the program: ipacktp='//txt(ipacktp)//' should be 0 or 3')
  endif

  call tdtrchkd(f2,vpint_,denrad)
  return
end subroutine tdtrvtor

end module tdtrvtor_mod
