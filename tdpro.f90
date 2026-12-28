!
!
real*8 function tdpro(psi,rplasm,acoef)
  implicit integer (i-n), real*8 (a-h,o-z)
!..................................................................
!     Calculate ASDEX YAG1 type profiles.
!     acoef(i),i=1,4  must be specified.
!..................................................................

  dimension acoef(4)

  x = rplasm*psi
  x2=x*x
  arg = acoef(4)
  do i=1,3
    arg = arg*x2 + acoef(4-i)
  end do
  tdpro = exp(arg)
  return
end
