c
c
c     lu_none.f: compiled instead of lu_umfpack.f when no sparse
c     solver library is used. Then lu_method="lapack" in impavnc0.
c     !SF[2026-12-27]
c
      integer function lusphave()
c     1 if a sparse solver is available, else 0.
      implicit none
      lusphave=0
      return
      end
c
c
      subroutine luspfac(key,nkeys,knum,n,iap,ja,aa,flop,info)
      implicit none
      integer key,nkeys,knum,n,iap(*),ja(*),info
      real*8 aa(*),flop
      STOP 'luspfac: compiled without sparse solver'
      end
c
c
      subroutine luspsol(knum,n,iap,ja,aa,rhs,flop,info)
      implicit none
      integer knum,n,iap(*),ja(*),info
      real*8 aa(*),rhs(*),flop
      STOP 'luspsol: compiled without sparse solver'
      end
