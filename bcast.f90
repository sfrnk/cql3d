!
!
subroutine bcast(a,val,n)
  use param_m, only: dp
  implicit none
  integer :: n
  real(dp) :: val
  integer :: i

!..................................................................
!     Temporary bcast routine until I can find UNICOS equivalent
!..................................................................

  real(dp) :: a(n)
  do i=1,n
    a(i)=val
  end do
  return
end
!
!
subroutine ibcast(ia,ival,n)
  implicit none
  integer :: ival, n
  integer :: i

!..................................................................
!     Temporary bcast routine until I can find UNICOS equivalent
!..................................................................

  integer :: ia(n)
  do i=1,n
    ia(i)=ival
  end do
  return
end

! NME bcast routine for complex arrays
subroutine ccast(c,cval,n)
  use param_m, only: dp
  implicit none
  complex(dp) :: cval
  integer :: n
  integer :: i
  complex(dp) :: c(n)
  do i=1,n
    c(i)=cval
  end do
  return
end
