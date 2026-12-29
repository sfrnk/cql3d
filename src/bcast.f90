module bcast_mod
  implicit none
  private
  public :: bcast, ccast, ibcast

contains

subroutine bcast(a,val,n)
  use param_m, only: dp
  integer :: n
  real(dp) :: val
  integer :: i

!..................................................................
!     a(1:n)=val. Large arrays are divided over the threads: at the
!     first use most of the time is for getting the memory.
!..................................................................

  real(dp) :: a(n)
  !$omp parallel do private(i) if(n > 500000)
  do i=1,n
    a(i)=val
  end do
  !$omp end parallel do
  return
end subroutine bcast

subroutine ibcast(ia,ival,n)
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
end subroutine ibcast

! NME bcast routine for complex arrays
subroutine ccast(c,cval,n)
  use param_m, only: dp
  complex(dp) :: cval
  integer :: n
  integer :: i
  complex(dp) :: c(n)
  do i=1,n
    c(i)=cval
  end do
  return
end subroutine ccast

end module bcast_mod
