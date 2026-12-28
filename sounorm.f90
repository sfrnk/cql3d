!*****************************************************************
module sounorm_mod
  use bcast_mod, only: bcast
  use soup_mod, only: soup
  implicit none
  private
  public :: sounorm

contains

subroutine sounorm
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use source_m
  use work_m
  use param_m, only: dp
  integer :: i, iiy, j, k, l, m
  real(dp) :: s
  save

!..................................................................
!     This routine establishes an array of normalization constants
!     which allows the code to force a particular poloidal source
!     profile. It is called only at initialization.
!..................................................................

!..................................................................
!     Set a flag.
!..................................................................

  isounor=1
  do l=1,lz

    if (cqlpmod == "enabled") then !YuP[2025-09-01] added
      iiy=iy_(l) !CQLP: iy_ at given poloidal index;
    else !CQL3D
      iiy=iy_(l_) !CQL3D: at given radial index
    endif

    do k=1,ngen
      call bcast(temp1(0,0),zero,iyjx2)
      do m=1,nso

!..................................................................
!     Call a routine which determines the non-normalized source
!     distribution for a given i and all j.
!..................................................................

        do i=1,iiy !YuP[2022-02-09] iy-->iy_()
          call soup(coss(i,l_),l,k,m) !-> get soupp array,
          !based on sem1z(*,lr) input for src localization in energy,
          !sthm1z(*,lr) localization in pitch angle,
          !szm1z(*,lr) localization in z(l).
          !Presently those inputs do not depend on l index along field line.
          do j=1,jx
            temp1(i,j)=soupp(j,lr_)
          end do
        end do

!..................................................................
!     Set the array sounor such that when the computed source
!     profile is multiplied by sounor the resulting current
!     density is unity.
!..................................................................

        s=0.
        do i=1,iiy !YuP[2022-02-09] iy-->iy_()
          do j=1,jx
            s=s+temp1(i,j)*cynt2(i,l_)*cint2(j)
          end do
        end do
        if (s /= zero) sounor(k,m,l,lr_)=1./(s*one_)
      end do !m
    end do !k

  end do ! l=1,lz

!..................................................................
!     reset the flag (subroutine soup)
!..................................................................

  isounor=0
  return
end subroutine sounorm

end module sounorm_mod
