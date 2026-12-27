c***********************************************************************
c       Define some Cray-like functions and real*8 related functions:
c         cvmgm, cfmgn, cvmgp, cvmgt, cvmgz
c         luf,lug
c         [daxpy,dcopy, etc. are in r8blas.f]
c         D1MACH
c         rbound
c
c***********************************************************************
c
c
c
c..................................................................
c     define some intrinsic functions that exist 
c     in CRAY FORTRAN but are not available on HPs.
c..................................................................
c
cSTANDARDS
c     CF90 and MIPSpro 7 Fortran 90 compiler extension to Fortran 90
c
cDESCRIPTION
c     At run time, k is tested.  You can use the conditional vector merge
c     (CVMG) functions when an IF statement involving arrays prevents
c     vectorization of a loop.  The compiler can vectorize almost all such
c     loops, but these functions can be used in older codes.  Scalar
c     arguments can also be used with these functions.
c
c     CVMG functions cannot be passed as arguments.  They are elemental
c     functions.
c
c     These functions test for the following:
c
c     * CVMGM tests for minus (negative).  i is returned if k < 0.  j is
c       returned if k >= 0.
c
c     * CVMGN tests for nonzero.  i is returned if k is not equal to 0.  j
c       is returned if k = 0.
c
c     * CVMGP tests for positive or zero.  i is returned if k >= 0.  j is
c       returned if k < 0.
c
c     * CVMGT tests for true.  i is returned if k is true.  j is returned if
c       k is false.
c
c     * CVMGZ tests for zero.  i is returned if k = 0.  j is returned if k
c       is not equal to 0.
c
c     These functions accept the following arguments:
c
c     i     Can be of type logical, Boolean, integer, real, or Cray pointer.
c
c           See the RETURN VALUES section of this man page for more
c           information on how the type of i affects the return value.
c
c     j     Can be of type logical, Boolean, integer, real, or Cray pointer.
c
c           See the RETURN VALUES section of this man page for more
c           information on how the type of j affects the return value.
c
c     k     Can be of type logical, Boolean, integer, real, or Cray pointer.
c
c           See the RETURN VALUES section of this man page for more
c           information on how the type of k affects the return value.
c
c
      real*8 function cvmgm(x,y,z)
      implicit integer (i-n), real*8 (a-h,o-z)
      cvmgm=y
      if (z .lt. 0.d0) cvmgm=x
      return
      end function
c
c
      real*8 function cvmgp(x,y,z)
      implicit integer (i-n), real*8 (a-h,o-z)
      cvmgp=y
      if (z .gt. 0.d0) cvmgp=x
      return
      end function
c
c
      real*8 function cvmgt(x,y,z)
      implicit integer (i-n), real*8 (a-h,o-z)
      logical z
      cvmgt=y
      if (z) cvmgt=x
      return
      end function
c
c


      integer function luf(px,parray,kn)
      implicit integer (i-n), real*8 (a-h,o-z)
c
c     THIS ROUTINE SHOULD BE A BINARY SEARCH.  IT NEEDS WORK!!!
c     luf(x,table,n) (MATHLIB) which is a function returning the index
c        of the first element in the table that is greater than x.
c
c     Elements must be strictly increasing. x.gt.table(n)==>n+1. !!!
c
      dimension parray(kn)
c
c     YuP added: check that parray(i) is increasing with i
      do i=2,kn
      !write(*,*) i,parray(i)-parray(i-1)
        if(parray(i)-parray(i-1) .lt. 0.d-15) then
          !write(*,*) 'Function LUF: parray(i)=',  parray(1:kn)
          write(*,*) 'Function LUF: array/table should be increasing.',i
          goto 5
          !STOP
        endif
      enddo

5     continue

c     find first index such that parray(luf).gt.px
      do i=1,kn
        if (parray(i) .gt. px) go to 10
      end do
 10   continue
c     luf = 1 if px.lt.parray(1) and luf=kn+1 if px>ge.parray(kn)
      luf = i
c
      return
      end function



      integer function lug(px,parray,kn,iguess)
      implicit integer (i-n), real*8 (a-h,o-z)
c
c     IGUESS is dummy.  THIS NEEDS WORK.
c     lug(x,table,n,iguess) (MATHLIB) same as luf, 
c        but with guess index iguess.
c     IDEA of this routine is a binary search, starting
c       at iguess
c
c     Elements must be strictly increasing. x.gt.table(n)==>n+1. !!!
c
      dimension parray(kn)
c
c     YuP added: check that parray(i) is increasing with i
      do i= 2,kn !max(2,iguess), kn
        if(parray(i)+1.d-8*abs(parray(i)) .lt. parray(i-1)) then
          !write(*,*) 'Function LUG: parray(i)=',  parray(1:kn)       
          write(*,*) 'Func. LUG: array/table should be increasing.',
     &     '  i,kn,p(1),p(i)=', i,kn, parray(1),parray(i)
          goto 5
          !pause
          !STOP
        endif
      enddo

5     continue

c     find first index such that parray(luf).gt.px
      do i=1,kn !YuP: do i=iguess,kn  results in 1-sinyy2*xs becoming negative.
        if (parray(i) .gt. px) go to 10
      end do
 10   continue
c     lug = 1 if px.lt.parray(1) and lug=kn+1 if px>ge.parray(kn)
      lug = i
c
      return
      end function lug



c$$$      real*8 function D1MACH (item)
c$$$c
c$$$c --- return machine-dependent floating point constants ----------------
c$$$c
c$$$      implicit none
c$$$c
c$$$      integer  item
c$$$      real*8   rmach(5)
c$$$      save     rmach
c$$$c
c$$$c990131      data     rmach(1) / 200034000000000000000b /,
c$$$c990131     .         rmach(2) / 577767777777777777776b /,
c$$$c990131     .         rmach(3) / 377224000000000000000b /,
c$$$c990131     .         rmach(4) / 377234000000000000000b /,
c$$$c990131     .         rmach(5) / 377774642023241175720b /
c$$$C     MACHINE CONSTANTS FOR THE CONVEX
c$$$C     USING THE -p8 OR -pd8 COMPILER OPTION
c$$$C
c$$$      DATA RMACH(1) / Z'0010000000000000' /
c$$$      DATA RMACH(2) / Z'7FFFFFFFFFFFFFFF' /
c$$$      DATA RMACH(3) / Z'3CC0000000000000' /
c$$$      DATA RMACH(4) / Z'3CD0000000000000' /
c$$$      DATA RMACH(5) / Z'3FF34413509F79FF' /
c$$$c
c$$$      D1MACH= rmach(item)
c$$$      return
c$$$c
c$$$      end

!Updated D1MACH by BH, 080118: see web, 
!   'd1mach revisited: no more uncommenting DATA statements' 1995.
!    David Gay and Eric Grosse,  Summary written by Bo Einarsson
!DECK D1MACH

      real*8 FUNCTION D1MACH (I)
      IMPLICIT NONE
      INTEGER :: I
      INTEGER :: IFIRST

      real*8 :: B, X
      real*8, DIMENSION(5) :: DMACH
      SAVE

      DATA IFIRST /1/

!***BEGIN PROLOGUE  D1MACH
!***PURPOSE  Return floating point machine dependent constants.
!***LIBRARY   SLATEC
!***CATEGORY  R1
!***TYPE      SINGLE PRECISION (D1MACH-S, D1MACH-D)
!***KEYWORDS  MACHINE CONSTANTS
!***AUTHOR  Fox, P. A., (Bell Labs)
!           Hall, A. D., (Bell Labs)
!           Schryer, N. L., (Bell Labs)
!***DESCRIPTION
!
!   D1MACH can be used to obtain machine-dependent parameters for the
!   local machine environment.  It is a function subprogram with one
!   (input) argument, and can be referenced as follows:
!
!        A = D1MACH(I)
!
!   where I=1,...,5.  The (output) value of A above is determined by
!   the (input) value of I.  The results for various values of I are
!   discussed below.
!
!   D1MACH(1) = B**(EMIN-1), the smallest positive magnitude.
!   D1MACH(2) = B**EMAX*(1 - B**(-T)), the largest magnitude.
!   D1MACH(3) = B**(-T), the smallest relative spacing.
!   D1MACH(4) = B**(1-T), the largest relative spacing.
!   D1MACH(5) = LOG10(B)
!
!   Assume single precision numbers are represented in the T-digit,
!   base-B form
!
!              sign (B**E)*( (X(1)/B) + ... + (X(T)/B**T) )
!
!   where 0 .LE. X(I) .LT. B for I=1,...,T, 0 .LT. X(1), and
!   EMIN .LE. E .LE. EMAX.
!
!   The values of B, T, EMIN and EMAX are provided in I1MACH as
!   follows:
!   I1MACH(10) = B, the base.
!   I1MACH(11) = T, the number of base-B digits.
!   I1MACH(12) = EMIN, the smallest exponent E.
!   I1MACH(13) = EMAX, the largest exponent E.
!
!
!***REFERENCES  P. A. Fox, A. D. Hall and N. L. Schryer, Framework for
!                 a portable library, ACM Transactions on Mathematical
!                 Software 4, 2 (June 1978), pp. 177-188.
!***ROUTINES CALLED  XERMSG
!***REVISION HISTORY  (YYMMDD)
!   790101  DATE WRITTEN
!   960329  Modified for Fortran 90 (BE after suggestions by EHG)      
!***END PROLOGUE  D1MACH
!      
      X = 1.0D0
      B = RADIX(X)
c$$$      SELECT CASE (I)
c$$$        CASE (1)
c$$$          D1MACH = B**(MINEXPONENT(X)-1) ! the smallest positive magnitude.
c$$$        CASE (2)
c$$$          D1MACH = HUGE(X)               ! the largest magnitude.
c$$$        CASE (3)
c$$$          D1MACH = B**(-DIGITS(X))       ! the smallest relative spacing.
c$$$        CASE (4)
c$$$          D1MACH = B**(1-DIGITS(X))      ! the largest relative spacing.
c$$$        CASE (5)
c$$$          D1MACH = LOG10(B)
c$$$        CASE DEFAULT
c$$$          WRITE (*, FMT = 9000)
c$$$ 9000     FORMAT ('1ERROR    1 IN D1MACH - I OUT OF BOUNDS')
c$$$          STOP
c$$$      END SELECT
      if (ifirst.eq.1) then
          DMACH(1) = B**(MINEXPONENT(X)-1) ! the smallest positive magnitude.
          DMACH(2) = HUGE(X)               ! the largest magnitude.
          DMACH(3) = B**(-DIGITS(X))       ! the smallest relative spacing.
          DMACH(4) = B**(1-DIGITS(X))      ! the largest relative spacing.
          DMACH(5) = LOG10(B)

         write(*,*)'d1mach_new_f90 : dmach(1:5)=',dmach(1:5)
         ifirst=0
         d1mach=dmach(i)
      else
         d1mach=dmach(i)
      endif
      RETURN
      END function


      real*4 function rbound(r8)
      save
c
c     Converts a real*8 argument to a real number,
c     equal to 0. (if r8=0.) or,
c     bounded in absolute value by 1.e-33 and 1.e+33.
c     This can be used to convert real*8 numbers to
c     real numbers, and to keep the resulting numbers
c     within the specified bounds.  This is necessary
c     for the PGPLOT library running on a 32-bit machine.
c     (1.e-35 was found to be too small in some cases,
c      on the DEC Alpha).
c     For a 64-bit machine, one might consider appropriate
c     adjustment of em33/ep33.
c
cBH090905      real*4 rbound
      real*8 r8,r8sign,r8abs
      real*8 em33,ep33,zero,one
      data em33/1.d-33/, ep33/1.d+33/, zero/0.d0/, one/1.d0/

      r8abs=abs(r8)
      if (r8abs.ne.zero) then
         r8sign=sign(one,r8)
         r8abs=min(r8abs,ep33)
         rbound=r8sign*max(r8abs,em33)
      else
         rbound=0.
      endif

      return
      end function
