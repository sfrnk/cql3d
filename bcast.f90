!
!
subroutine bcast(a,val,n)
  implicit integer (i-n), real*8 (a-h,o-z)

!..................................................................
!     Temporary bcast routine until I can find UNICOS equivalent
!..................................................................

  dimension a(n)
  do i=1,n
    a(i)=val
  end do
  return
end
!
!
subroutine ibcast(ia,ival,n)
  implicit integer (i-n), real*8 (a-h,o-z)

!..................................................................
!     Temporary bcast routine until I can find UNICOS equivalent
!..................................................................

  dimension ia(n)
  do i=1,n
    ia(i)=ival
  end do
  return
end

! NME bcast routine for complex arrays
subroutine ccast(c,cval,n)
  implicit integer (i-n), complex*16 (c)
  dimension c(n)
  do i=1,n
    c(i)=cval
  end do
  return
end
