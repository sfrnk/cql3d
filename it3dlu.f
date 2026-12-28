c
c
c     it3dlu.f: iterative solver with an LU preconditioner, for
c     precond="lu" and soln_method="itsol", "it3dv", "it3drv".
c     !SF[2026-12-27]
c
c     The equations of one surface, which impavnc0 sets up as for
c     soln_method="direct", make a diagonal block of the matrix. With
c     "it3drv", tdtranspn gives the radial coupling: a term on the
c     diagonal, and terms to the two neighbor surfaces. 
c     Each block is factored on its own (UMFPACK), by the MPI rank 
c     which has the surface. The preconditioner solves first for the 
c     odd surfaces, then for the even ones with the new values at the 
c     odd ones. So it is exact without radial coupling, and the 
c     iterations do not depend on the number of ranks. The ranks 
c     exchange the solution at the edges of their blocks of surfaces, 
c     and the sums for the scalar products.
c     The equations are solved by GMRES, preconditioned from the left:
c     the residual is then an estimate of the error of f.
c     The LU factors are kept, and used in the next time steps too, as
c     long as this costs few more iterations.
c
      module it3dlu_m
      implicit none
      type lublk
        integer n
        integer, allocatable :: ia(:),ja(:)
        real*8, allocatable :: aa(:)
      end type
      type kryvec
        real*8, allocatable :: v(:)
      end type
      type(lublk), allocatable, save :: blk(:)
      real*8, allocatable, save :: brhs(:)
      logical, allocatable, save :: lufresh(:)
      logical, save :: lunew=.true.  !new LU for it3dv, it3drv
      integer, save :: niter1=0      !iterations with a new LU
      integer, save :: neq1,neq2     !equations of this rank
      integer, save :: neh1,neh2     !same, with neighbor surfaces
      logical, save :: lradial       !with radial coupling
      logical, save :: lcomm         !sums over MPI ranks
      end module it3dlu_m
c
c
      subroutine it3dput(ll,neq,ia,ja,aa,b,lmat)
c     Keep the equations of surface ll: matrix (if lmat) and rhs b.
c     Rows and columns are as for luspfac.
      use it3dlu_m
      implicit integer (i-n), real*8 (a-h,o-z)
      include 'param.h'
      include 'comm.h'
      integer ia(neq+1),ja(*)
      real*8 aa(*),b(neq)
      logical lmat
      if (.not.allocated(blk)) then
        allocate(blk(l1own:l2own),lufresh(l1own:l2own))
        lufresh=.false.
        allocate(brhs(ieq_(l1own):ieq_(l2own)+inewjx_(l2own)-1))
      endif
      if (lmat) then
        nz=ia(neq+1)
        if (allocated(blk(ll)%aa)) then
          if (size(blk(ll)%aa).lt.nz) 
     +      deallocate(blk(ll)%ia,blk(ll)%ja,blk(ll)%aa)
        endif
        if (.not.allocated(blk(ll)%aa))
     +    allocate(blk(ll)%ia(neq+1),blk(ll)%ja(nz),blk(ll)%aa(nz))
        blk(ll)%n=neq
        blk(ll)%ia(1:neq+1)=ia(1:neq+1)
        blk(ll)%ja(1:nz)=ja(1:nz)
        blk(ll)%aa(1:nz)=aa(1:nz)
        lufresh(ll)=.false.
      endif
      brhs(ieq_(ll):ieq_(ll)+neq-1)=b(1:neq)
      return
      end
c
c
      subroutine it3dslv(k,la,lb,lall)
c     Solve for species k at surfaces la to lb of this rank, starting
c     from f, and put the solution in f.
c     lall=.true.:  all surfaces together (it3dv, it3drv). All ranks
c                   call it, also those without a surface.
c     lall=.false.: one surface, la=lb (itsol).
      use it3dlu_m
      implicit integer (i-n), real*8 (a-h,o-z)
      include 'param.h'
      include 'comm.h'
      include 'timers.h'
CMPIINSERT_INCLUDE
      logical lall,lnew
      real*8, allocatable :: vx(:),vr(:),vw(:),vwgt(:)
      integer, parameter :: mkry=50    !vectors before a restart
      integer, parameter :: maxits=400 !iterations, as for ilut
      integer, parameter :: maxold=30  !same, with the LU of an 
                                       !earlier step
      integer, parameter :: minold=4   !keep LU for this many more 
                                       !iterations than with a new one
      type(kryvec) vk(mkry+1)
      real*8 hh(mkry+1,mkry),gcs(mkry),gsn(mkry),gg(mkry+1),
     +  hc(mkry+1)

      lradial=lall .and. soln_method.eq."it3drv"
      lcomm=lall .and. lrzmax.gt.1
      neq1=1
      neq2=0
      if (lb.ge.la) then
        neq1=ieq_(la)
        neq2=ieq_(lb)+inewjx_(lb)-1
      endif
      neh1=neq1
      neh2=neq2
      if (lradial) then
        if (lb.ge.la .and. la.gt.1) neh1=ieq_(la-1)
        if (lb.ge.la .and. lb.lt.lrors)
     +    neh2=ieq_(lb+1)+inewjx_(lb+1)-1
        if (.not.associated(iar_csr)) then
          nr=neq2-neq1+1
          allocate(ipofi(iy,lrz),iar_csr(neq1:neq2+1),
     +      jar_csr(4*nr),ar_csr(4*nr),STAT=istat)
          if (istat.ne.0) STOP 'it3dslv: no memory for radial terms'
        endif
      call tmr_start(kt_tdtranspn)
        call tdtranspn
c       Diagonal terms go to the blocks
        do ll=la,lb
          ie0=ieq_(ll)-1
          do i=1,blk(ll)%n
            do kr=iar_csr(ie0+i),iar_csr(ie0+i+1)-1
              if (jar_csr(kr).eq.ie0+i .and. ar_csr(kr).ne.zero) then
                do kk=blk(ll)%ia(i)+1,blk(ll)%ia(i+1)
                  if (blk(ll)%ja(kk).eq.i-1) then
                    blk(ll)%aa(kk)=blk(ll)%aa(kk)+ar_csr(kr)
                    ar_csr(kr)=zero
                  endif
                enddo
                if (ar_csr(kr).ne.zero) STOP 'it3dslv: no diagonal'
              endif
            enddo
          enddo
        enddo
      call tmr_stop(kt_tdtranspn)
      endif

c     Weights for scalar products: velocity-space volume times 
c     velocity, so that errors are measured by the flow they give.
      allocate(vx(neh1:neh2),vr(neh1:neh2),vw(neh1:neh2),
     +  vwgt(neq1:neq2))
      do ll=la,lb
        do j=1,jx
          ie0=ieq_(ll)-1+(j-1)*inew_(ll)
          vwgt(ie0+1:ie0+inew_(ll))=(cint2(j)*max(x(j),x(2)))**2
        enddo
        call impvec(1,k,ll,vx(ieq_(ll)))
      enddo

      lnew=lunew .or. .not.lall
      ntot=0       !iterations
      nold=0       !of these, with an old LU
      resid0=zero  !preconditioned residual at the start
      toler=zero
 10   continue
      if (lnew) then
        do ll=la,lb
          if (.not.lufresh(ll)) then
            call it3dfac(ll,lall)
            lufresh(ll)=.true.
          endif
        enddo
      endif

      call tmr_start(kt_gmres)
 20   continue
c     Start, or restart
      call it3dmat(vx,vw,la,lb)
      do i=neq1,neq2
        vw(i)=brhs(i)-vw(i)
      enddo
      call it3dpre(vw,vr,la,lb,lall)
      call it3ddot(vr,1,vk,vwgt,hc,0)
      beta=sqrt(hc(1))
      if (resid0.eq.zero) then
        resid0=beta
        call it3ddot(vx,1,vk,vwgt,hc,0)
        toler=max(gmres_tol*beta,1.d-13*sqrt(hc(1))) !not below roundoff
      endif
      resid=beta
      if (beta.le.toler) go to 80
      if (.not.allocated(vk(1)%v)) allocate(vk(1)%v(neq1:neq2))
      vk(1)%v=vr(neq1:neq2)/beta
      gg=zero
      gg(1)=beta
      do m=1,mkry
        ntot=ntot+1
        vr(neq1:neq2)=vk(m)%v
        call it3dmat(vr,vw,la,lb)
        call it3dpre(vw,vr,la,lb,lall)
c       Gram-Schmidt, done twice
        call it3ddot(vr,m,vk,vwgt,hc,1)
        hh(1:m,m)=hc(1:m)
        call it3ddot(vr,m,vk,vwgt,hc,1)
        hh(1:m,m)=hh(1:m,m)+hc(1:m)
        call it3ddot(vr,1,vk,vwgt,hc,0)
        hh(m+1,m)=sqrt(hc(1))
        hnew=hh(m+1,m)
c       Givens rotations
        do i=1,m-1
          t=gcs(i)*hh(i,m)+gsn(i)*hh(i+1,m)
          hh(i+1,m)=-gsn(i)*hh(i,m)+gcs(i)*hh(i+1,m)
          hh(i,m)=t
        enddo
        t=sqrt(hh(m,m)**2+hh(m+1,m)**2)
        if (t.eq.zero) t=em90
        gcs(m)=hh(m,m)/t
        gsn(m)=hh(m+1,m)/t
        hh(m,m)=t
        gg(m+1)=-gsn(m)*gg(m)
        gg(m)=gcs(m)*gg(m)
        resid=abs(gg(m+1))
        mm=m
        if (resid.le.toler .or. ntot.ge.maxits) go to 30
        if (.not.lnew .and. ntot.ge.maxold) go to 30
        if (m.lt.mkry) then
          if (.not.allocated(vk(m+1)%v))
     +      allocate(vk(m+1)%v(neq1:neq2))
          vk(m+1)%v=vr(neq1:neq2)/hnew
        endif
      enddo
 30   continue
c     Add the correction to x
      do i=mm,1,-1
        t=gg(i)
        do j=i+1,mm
          t=t-hh(i,j)*hc(j)
        enddo
        hc(i)=t/hh(i,i)
      enddo
      do i=1,mm
        vx(neq1:neq2)=vx(neq1:neq2)+hc(i)*vk(i)%v
      enddo
      if (resid.gt.toler) then
        if (ntot.ge.maxits) then
CMPIINSERT_IF_RANK_EQ_0
          WRITE(*,*)'it3dslv: no convergence. n,iterations,residual=',
     +      n,ntot,resid/resid0
CMPIINSERT_ENDIF_RANK
          STOP 'it3dslv: no convergence, see gmres_tol'
        endif
        if (.not.lnew .and. ntot.ge.maxold) then
          lnew=.true.
          nold=ntot
      call tmr_stop(kt_gmres)
          go to 10
        endif
        go to 20
      endif
 80   continue
      call tmr_stop(kt_gmres)

      if (lall) then
CMPIINSERT_IF_RANK_EQ_0
        WRITE(*,'(a,3i5,1pe10.2,l3)')
     +    'it3dslv: n,iterations,with old LU,residual,new LU=',
     +    n,ntot,nold,resid/max(resid0,em90),lnew
CMPIINSERT_ENDIF_RANK
        if (lnew) niter1=ntot-nold
        lunew= .not.lnew .and. ntot.gt.niter1+minold
      endif

      call tmr_start(kt_unpack)
      do ll=la,lb
        call impvec(2,k,ll,vx(ieq_(ll)))
      enddo
      call tmr_stop(kt_unpack)
      return
      end
c
c
      subroutine it3dfac(ll,lall)
c     LU factors of the diagonal block of surface ll
      use it3dlu_m
      implicit integer (i-n), real*8 (a-h,o-z)
      include 'param.h'
      include 'comm.h'
      include 'timers.h'
      logical lall
      knum=1
      if (lall) knum=ll
      call tmr_start(kt_dgbtrf)
      call luspfac(ll,lrors,knum,blk(ll)%n,blk(ll)%ia,blk(ll)%ja,
     +  blk(ll)%aa,flop,info)
      call tmr_stop(kt_dgbtrf)
      call tmr_flops(kt_dgbtrf,flop)
      if (info.ne.0) then
        PRINT *,'it3dfac: LU failed. n,l_,info=',n,ll,info
        STOP 'it3dfac'
      endif
      return
      end
c
c
      subroutine it3dmat(p,q,la,lb)
c     q= matrix times p. Sets p at the neighbor surfaces.
      use it3dlu_m
      implicit integer (i-n), real*8 (a-h,o-z)
      include 'param.h'
      include 'comm.h'
      real*8 p(neh1:neh2),q(neh1:neh2)
      if (lradial) call it3dhal(p)
      do ll=la,lb
        ie0=ieq_(ll)-1
        do i=1,blk(ll)%n
          s=zero
          do kk=blk(ll)%ia(i)+1,blk(ll)%ia(i+1)
            s=s+blk(ll)%aa(kk)*p(ie0+1+blk(ll)%ja(kk))
          enddo
          q(ie0+i)=s
        enddo
      enddo
      if (lradial) then
        do i=neq1,neq2
          do kk=iar_csr(i),iar_csr(i+1)-1
            q(i)=q(i)+ar_csr(kk)*p(jar_csr(kk))
          enddo
        enddo
      endif
      return
      end
c
c
      subroutine it3dpre(p,q,la,lb,lall)
c     Preconditioner: solve for q, odd surfaces first. Changes p.
      use it3dlu_m
      implicit integer (i-n), real*8 (a-h,o-z)
      include 'param.h'
      include 'comm.h'
      real*8 p(neh1:neh2),q(neh1:neh2)
      logical lall
      do iodd=1,0,-1
        if (iodd.eq.0 .and. lradial) call it3dhal(q)
        do ll=la,lb
          if (mod(ll,2).eq.iodd) then
            ie1=ieq_(ll)
            ie2=ieq_(ll)+blk(ll)%n-1
            if (iodd.eq.0 .and. lradial) then
              do i=ie1,ie2
                do kk=iar_csr(i),iar_csr(i+1)-1
                  if (jar_csr(kk).lt.ie1 .or. jar_csr(kk).gt.ie2)
     +              p(i)=p(i)-ar_csr(kk)*q(jar_csr(kk))
                enddo
              enddo
            endif
            q(ie1:ie2)=p(ie1:ie2)
            knum=1
            if (lall) knum=ll
            call luspsol(knum,blk(ll)%n,blk(ll)%ia,blk(ll)%ja,
     +        blk(ll)%aa,q(ie1),flop,info)
            if (info.ne.0) STOP 'it3dpre: solve failed'
          endif
        enddo
      enddo
      return
      end
c
c
      subroutine it3ddot(p,m,vk,vwgt,hc,iway)
c     iway=0: hc(1)= scalar product (p,p)
c     iway=1: hc(i)= (vk(i),p), i=1,m, and take these parts out of p
      use it3dlu_m
      implicit integer (i-n), real*8 (a-h,o-z)
CMPIINSERT_INCLUDE
      type(kryvec) vk(*)
      real*8 p(neh1:neh2),vwgt(neq1:neq2),hc(*)
      if (iway.eq.0) then
        hc(1)=0.d0
        do i=neq1,neq2
          hc(1)=hc(1)+vwgt(i)*p(i)*p(i)
        enddo
      else
        do iv=1,m
          s=0.d0
          do i=neq1,neq2
            s=s+vwgt(i)*vk(iv)%v(i)*p(i)
          enddo
          hc(iv)=s
        enddo
      endif
      nsum=1
      if (iway.ne.0) nsum=m
      if (lcomm) then
CMPIINSERT_IT3D_SUM
        continue
      endif
      if (iway.ne.0) then
        do iv=1,m
          do i=neq1,neq2
            p(i)=p(i)-hc(iv)*vk(iv)%v(i)
          enddo
        enddo
      endif
      return
      end
c
c
      subroutine it3dhal(p)
c     Get p at the surfaces next to those of this rank
      use it3dlu_m
      implicit integer (i-n), real*8 (a-h,o-z)
      include 'param.h'
      include 'comm.h'
CMPIINSERT_INCLUDE
      real*8 p(neh1:neh2)
CMPIINSERT_IT3D_HALO
      return
      end
