module diagxswt_mod
  use diagdens_mod, only: diagdens
  use diagentr_mod, only: diagentr
  implicit none
  private
  public :: diagxswt

contains

subroutine diagxswt(k)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use source_m
  use work_m
  use param_m, only: dp
  integer :: k
  integer :: i, j
  real(dp) :: eline, s, xline, xmidp, yline, ymidd
  save

!..................................................................
!     Routine computes density gain due to particle sources and losses
!     during the theta sweep in exsweep.
!     gains are positive - losses are negative.
!     2- density gained due to setting negative values of
!     distribution function to 0 during theta sweep.
!     3- particle source contribution.
!..................................................................

!..................................................................
!     Add in the source contribution.
!..................................................................

  sgain(3,k,l_)=xlncur(k,l_)*.5*dtr+sgain(3,k,l_) !YuP[2022-02-11] now l_ (was lr_)
  call dcopy(iyjx2,temp2(0,0),1,temp1(0,0),1)
  s=0.
  if (ineg == "disabled") go to 350

!..................................................................
!     if desired set negative values of distribution function = 0.
!..................................................................

  do j=1,jx
    do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
      if(temp2(i,j) < 0.) then
        temp1(i,j)=zero
        temp4(i,j)=-temp2(i,j)
      else ! temp2(i,j) .ge. 0.
        temp1(i,j)=temp2(i,j)
        temp4(i,j)=zero
      endif
    end do
  end do
  call diagdens(xline,xmidp,eline)
  engain(k,l_)=engain(k,l_)+eline*one_
  sgain(2,k,l_)=xline*one_
350 continue
  call dcopy(iyjx2,temp1(0,0),1,temp4(0,0),1)

!..................................................................
!     Compute power from df/dt and from setting neg f to zero.
!..................................................................

  if (n > 0 .and. n/nchec*nchec == n) then
    call diagentr(9,k)
    call diagentr(10,k)
    call dcopy(iyjx2,temp4(0,0),1,temp1(0,0),1)
  endif
  if (iactst == "disabled") go to 500

!..................................................................
!     if debugging, compute density at end of theta split
!..................................................................

  call diagdens(yline,ymidd,eline)
  yline=yline*one_
500 continue
  return
end subroutine diagxswt

end module diagxswt_mod
