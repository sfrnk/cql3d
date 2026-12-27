c     Banded LU and solve at the matrix shapes of impavnc0.
c     Link once with r8subs.f (the copy CQL3D uses) and once with
c     a tuned library:
c       gfortran -O3 -march=native -fdefault-real-8 -fdefault-double-8
c     +   bandlu.f ../../r8subs.f -o bandlu_ref   (or -lopenblas)
c     input: iy jx itl (points per half, trapped boundary)
      program bandlu
      implicit none
      integer iy,jx,itl,inew,n,ml,mu,ld,i,j,info,ib
      integer*8 t0,t1,t2,r
      integer, allocatable :: ip(:)
      real*8, allocatable :: a(:,:),b(:)
      real*8 fl,s,x
      read(*,*) iy,jx,itl
      inew=iy/2+itl-1
      n=inew*jx
      ml=inew+2
      mu=ml
      ld=2*ml+mu+1
      ib=ml+mu+1
      allocate(a(ld,n),b(n),ip(n))
      a=0.d0
      s=0.5d0
      do j=1,n
        do i=max(1,j-mu),min(n,j+ml)
c         nonzeros only near j, j+-inew, as in the 9-point stencil
          if (abs(i-j).le.2 .or. abs(abs(i-j)-inew).le.2) then
            s=mod(s*16807.d0+0.123d0,1.d0)
            a(ib+i-j,j)=s-0.5d0
          endif
        enddo
        a(ib,j)=8.d0
      enddo
      b=1.d0
      call system_clock(t0,r)
      call dgbtrf(n,n,ml,mu,a,ld,ip,info)
      call system_clock(t1)
      call dgbtrs('N',n,ml,mu,1,a,ld,ip,b,n,info)
      call system_clock(t2)
      fl=2.d0*n*dble(ml)*mu
      x=dble(t1-t0)/dble(r)
      write(*,'(a,2i5,a,i7,a,i4,a,f8.3,a,f7.2,a,f8.4,a,f6.2)')
     +  ' iy,jx',iy,jx,'  n',n,'  ml',ml,'  LU s',x,'  GF/s',fl/x/1d9,
     +  '  solve s',dble(t2-t1)/r,'  GF/s',4.d0*n*(ml+0.5d0*mu)/
     +  (dble(t2-t1)/r)/1d9
      end
