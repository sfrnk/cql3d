module lu_pattern_mod
  use param_m, only: i8
  implicit none
  private
  public :: lupattern

contains

integer(i8) function lupattern(n,iap,ja)
!     Checksum of the pattern of nonzeros of a sparse matrix, see luspfac
  integer :: n, iap(n+1), ja(*)
  integer :: k
  lupattern=n
  do k=1,n+1
    lupattern=ieor(ishftc(lupattern,5),int(iap(k),i8))*1099511628211_i8
  enddo
  do k=1,iap(n+1)
    lupattern=ieor(ishftc(lupattern,5),int(ja(k),i8))*1099511628211_i8
  enddo
end function lupattern

end module lu_pattern_mod
