c
c
c     lu_umfpack.f: sparse LU for the velocity-space equations, with
c     the UMFPACK library (SuiteSparse). For lu_method="umfpack" in 
c     impavnc0. Compile either this file, or lu_none.f for no library.
c     !SF[2026-12-27]
c
c     The matrix is given by rows. UMFPACK takes columns, so it gets 
c     the transposed matrix, and solves with the transposed factors.
c     The nonzero pattern of a flux surface is the same at each time
c     step, so the ordering (symbolic analysis) is saved for each 
c     surface, and redone only if the pattern changes.
c
      module lusp_umf
      use iso_c_binding
      implicit none
      type(c_ptr), allocatable, save :: psymb(:)  !for each surface
      integer*8, allocatable, save :: kpat(:)     !checksum of pattern
      type(c_ptr), allocatable, save :: pnum(:)   !factorizations
      integer, save :: nkey=0
      real(c_double), save :: cntl(20), uinfo(90)
      integer(c_int), parameter :: iat=1 !UMFPACK_At: solve A'x=b
      interface
        subroutine umfpack_di_defaults(c) bind(C)
          import
          real(c_double) :: c(*)
        end subroutine
        integer(c_int) function umfpack_di_symbolic(m,n,ap,ai,ax,ps,
     +    c,u) bind(C)
          import
          integer(c_int), value :: m,n
          integer(c_int) :: ap(*),ai(*)
          real(c_double) :: ax(*),c(*),u(*)
          type(c_ptr) :: ps
        end function
        integer(c_int) function umfpack_di_numeric(ap,ai,ax,ps,pn,
     +    c,u) bind(C)
          import
          integer(c_int) :: ap(*),ai(*)
          real(c_double) :: ax(*),c(*),u(*)
          type(c_ptr), value :: ps
          type(c_ptr) :: pn
        end function
        integer(c_int) function umfpack_di_solve(isys,ap,ai,ax,x,b,
     +    pn,c,u) bind(C)
          import
          integer(c_int), value :: isys
          integer(c_int) :: ap(*),ai(*)
          real(c_double) :: ax(*),x(*),b(*),c(*),u(*)
          type(c_ptr), value :: pn
        end function
        subroutine umfpack_di_free_symbolic(ps) bind(C)
          import
          type(c_ptr) :: ps
        end subroutine
        subroutine umfpack_di_free_numeric(pn) bind(C)
          import
          type(c_ptr) :: pn
        end subroutine
      end interface
      end module lusp_umf
c
c
      integer function lusphave()
c     1 if a sparse solver is available, else 0.
      implicit none
      lusphave=1
      return
      end
c
c
      subroutine luspfac(key,nkeys,knum,n,iap,ja,aa,flop,info)
c     Factor the matrix with rows i=1,n: columns ja(k), values aa(k),
c     k=iap(i)+1,iap(i+1). ja counts from 0, and increases in a row.
c     key=1,nkeys is the flux surface. The factorization is kept with
c     number knum=1,nkeys, until the next call with the same knum.
c     flop= number of operations. info.ne.0: failed or singular.
      use lusp_umf
      implicit none
      include 'timers.h'
      integer key,nkeys,knum,n,iap(n+1),ja(*),info
      real*8 aa(*),flop
      integer*8 ksum
      integer k
      flop=0.d0
      if (nkey.eq.0) then
        nkey=nkeys
        allocate(psymb(nkey),kpat(nkey),pnum(nkey))
        psymb=c_null_ptr
        pnum=c_null_ptr
        call umfpack_di_defaults(cntl)
        !Positions in Control(), counted from 1; see umfpack.h.
        cntl(6)=3.d0  !UMFPACK_STRATEGY= symmetric: pattern is nearly 
                      ! symmetric. Pivots off the diagonal are still 
                      ! taken when needed for stability.
        cntl(8)=0.d0  !UMFPACK_IRSTEP: no iterative refinement; the 
                      ! error is the same as with the LAPACK band solver.
      endif
      ksum=n
      do k=1,n+1
        ksum=ieor(ishftc(ksum,5),int(iap(k),8))*1099511628211_8
      enddo
      do k=1,iap(n+1)
        ksum=ieor(ishftc(ksum,5),int(ja(k),8))*1099511628211_8
      enddo
      if (c_associated(psymb(key)) .and. kpat(key).ne.ksum)
     +  call umfpack_di_free_symbolic(psymb(key))
      if (.not.c_associated(psymb(key))) then
        call tmr_start(kt_lusymb)
        info=umfpack_di_symbolic(n,n,iap,ja,aa,psymb(key),cntl,uinfo)
        call tmr_stop(kt_lusymb)
        kpat(key)=ksum
        if (info.ne.0) return
      endif
      if (c_associated(pnum(knum))) 
     +  call umfpack_di_free_numeric(pnum(knum))
      info=umfpack_di_numeric(iap,ja,aa,psymb(key),pnum(knum),
     +  cntl,uinfo)
      flop=uinfo(43)  !UMFPACK_FLOPS
      return
      end
c
c
      subroutine luspsol(knum,n,iap,ja,aa,rhs,flop,info)
c     Solve with factorization knum. rhs is replaced by the solution.
c     The matrix itself is not used, as there is no refinement.
      use lusp_umf
      implicit none
      integer knum,n,iap(n+1),ja(*),info
      real*8 aa(*),rhs(n),flop
      real*8, allocatable :: x(:)
      info=-1
      if (.not.c_associated(pnum(knum))) return
      allocate(x(n))
      info=umfpack_di_solve(iat,iap,ja,aa,x,rhs,pnum(knum),
     +  cntl,uinfo)
      flop=uinfo(85)  !UMFPACK_SOLVE_FLOPS
      rhs=x
      return
      end
