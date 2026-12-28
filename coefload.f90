module coefload_mod
  use losstor_mod, only: losstor
  implicit none
  private
  public :: coefload

contains

subroutine coefload(k)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use source_m
  use trans_m
  use work_m
  integer :: k
  integer :: i, j

!..................................................................
!     This routine adds in the krook operator contribution to the
!     coefficients employed in time advancement..
!..................................................................

!..................................................................
!     toroidal loss term
!..................................................................

  call losstor(k)

!..................................................................
!     orbit loss term - see subroutine losscone.
!..................................................................

  do j=1,jx
    do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
      if(gone(i,j,k,lgone(indxlr_)) < zero) then ! lost
        !SF[2026-12-27] Speed is u/gamma (was: u)
        gon(i,j)=vnorm*x(j)/gamma(j) &
           *gone(i,j,k,lgone(indxlr_))/tau(i,lr_)
      elseif(gone(i,j,k,lgone(indxlr_)) == zero)then ! confined
        gon(i,j)=zero
      else
        gon(i,j)=(1.-exp(dtreff*gone(i,j,k,lgone(indxlr_))))/dtreff
      endif

!..................................................................
!     Add in the contributions from subroutine losstor (taulos)
!     cah when multiplied by vptb(i,lr_) and by F becomes the Krook operator
!..................................................................

      cah(i,j)=gon(i,j)-1./taulos(i,j)
    end do
  end do

  return
end subroutine coefload

end module coefload_mod
