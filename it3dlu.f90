!     it3dlu.f90: iterative solver with an LU preconditioner, for
!     precond="lu" and soln_method="itsol", "it3dv", "it3drv".
!     !SF[2026-12-27]
!
!     The equations of one surface, which impavnc0 sets up as for
!     soln_method="direct", make a diagonal block of the matrix. With
!     "it3drv", tdtranspn gives the radial coupling: a term on the
!     diagonal, and terms to the two neighbor surfaces.
!     Each block is factored on its own (lusp.f90), by the MPI rank
!     which has the surface. The preconditioner solves first for the
!     odd surfaces, then for the even ones with the new values at the
!     odd ones. So it is exact without radial coupling, and the
!     iterations do not depend on the number of ranks. The ranks
!     exchange the solution at the edges of their blocks of surfaces,
!     and the sums for the scalar products.
!     The equations are solved by GMRES, preconditioned from the left:
!     the residual is then an estimate of the error of f.
!     Threads work on different surfaces, or with "itsol" they call
!     it3dslv at the same time.
!     The LU factors are kept, and used in the next time steps too, as
!     long as this costs few more iterations.
!
module it3dlu_m
  use param_m, only: dp
  implicit none
  type lublk
    integer n
    integer, allocatable :: ia(:),ja(:)
    real*8, allocatable :: aa(:)
  end type
  type kryvec
    real*8, allocatable :: v(:)
  end type
  integer, parameter :: mkry=50    !vectors before a restart
  integer, parameter :: nblock=1024  !part of a vector for one thread
  type krywrk                      !work space, kept between steps
    real(dp), allocatable :: x(:),r(:),w(:)
    real(dp), allocatable :: vwgt(:)
    type(kryvec) :: vk(mkry+1)
  end type
  type(krywrk), allocatable, save, target :: kwrk(:)  !for each thread
  type(lublk), allocatable, save :: blk(:)
  real(dp), allocatable, save :: brhs(:)
  logical, allocatable, save :: lufresh(:)
  logical, save :: lunew=.true.  !new LU for it3dv, it3drv
  integer, save :: niter1=0      !iterations with a new LU
  integer, save :: nextra=0      !more than these, all steps since then
  real(dp), save :: dtlu=0.d0    !time step for which the LU was made
  integer, save :: neq1,neq2     !equations of this rank
  integer, save :: neh1,neh2     !same, with neighbor surfaces
  logical, save :: lradial       !with radial coupling
  logical, save :: lcomm         !sums over MPI ranks
  !     With "itsol", each thread solves for another surface
  !$omp threadprivate(neq1,neq2,neh1,neh2,lradial,lcomm)
end module it3dlu_m

module it3dlu_mod
  use lusp_mod, only: luspfac, luspsol
  use tdtranspn_mod, only: tdtranspn
  implicit none
  private
  public :: impvec, it3dput, it3dslv

contains

subroutine it3dput(ll,neq,ia,ja,aa,b,lmat)
!     Keep the equations of surface ll: matrix (if lmat) and rhs b.
!     Rows and columns are as for luspfac.
  use mesh_m
  use surf_m
  use solver_m
  use param_m, only: dp
  use it3dlu_m
  use mpi_m
  integer :: ll, neq, nnz
  integer :: ia(neq+1),ja(*)
  real(dp) :: aa(*),b(neq)
  logical :: lmat
  !$omp critical (it3dput_setup)
  if (.not.allocated(blk)) then
    allocate(blk(l1own:l2own),lufresh(l1own:l2own))
    lufresh=.false.
    allocate(brhs(ieq_(l1own):ieq_(l2own)+inewjx_(l2own)-1))
  endif
  !$omp end critical (it3dput_setup)
  if (lmat) then
    nnz=ia(neq+1)
    if (allocated(blk(ll)%aa)) then
      if (size(blk(ll)%aa) < nnz) &
        deallocate(blk(ll)%ia,blk(ll)%ja,blk(ll)%aa)
    endif
    if (.not.allocated(blk(ll)%aa)) &
      allocate(blk(ll)%ia(neq+1),blk(ll)%ja(nnz),blk(ll)%aa(nnz))
    blk(ll)%n=neq
    blk(ll)%ia(1:neq+1)=ia(1:neq+1)
    blk(ll)%ja(1:nnz)=ja(1:nnz)
    blk(ll)%aa(1:nnz)=aa(1:nnz)
    lufresh(ll)=.false.
  endif
  brhs(ieq_(ll):ieq_(ll)+neq-1)=b(1:neq)
  return
end subroutine it3dput

subroutine it3dslv(k,la,lb,lall)
!     Solve for species k at surfaces la to lb of this rank, starting
!     from f, and put the solution in f.
!     lall=.true.:  all surfaces together (it3dv, it3drv). All ranks
!                   call it, also those without a surface.
!     lall=.false.: one surface, la=lb (itsol).
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use mpi_m
  use solver_m
  use threads_m
  use timers_m
  use trans_m, only: dtreff
  use param_m, only: dp
  use it3dlu_m
  integer :: k, la, lb
  integer :: i, ie0, istat, j, kk, kr, ll, m, mm, nold, nr, ntot
  real(dp) :: beta, hnew, resid, resid0, t, toler, xnrm
  logical :: lall,lnew
  type(krywrk), pointer :: q
  integer, parameter :: maxits=400 !iterations, as for ilut
!     A new LU takes the time of 2 to 5 iterations. So make one when an
!     old LU has cost more than nlucost iterations, compared with the
!     step in which it was new, and give it up during a step after
!     3*nlucost more. With another time step it is of no use.
!     !SF[2026-12-28] (was: after 30 iterations)
  integer, parameter :: nlucost=4
  integer :: maxold
  real(dp) :: hh(mkry+1,mkry),gcs(mkry),gsn(mkry),gg(mkry+1), &
    hc(mkry+1)

  !$omp critical (it3dput_setup)
  if (.not.allocated(kwrk)) allocate(kwrk(nthreads))
  if (.not.allocated(brhs)) allocate(brhs(1))  !rank without a surface
  !$omp end critical (it3dput_setup)
  q => kwrk(ithread())
  lradial=lall .and. soln_method == "it3drv"
  lcomm=lall .and. lrzmax > 1
  neq1=1
  neq2=0
  if (lb >= la) then
    neq1=ieq_(la)
    neq2=ieq_(lb)+inewjx_(lb)-1
  endif
  neh1=neq1
  neh2=neq2
  if (lradial) then
    if (lb >= la .and. la > 1) neh1=ieq_(la-1)
    if (lb >= la .and. lb < lrors) &
      neh2=ieq_(lb+1)+inewjx_(lb+1)-1
    if (.not.allocated(iar_csr)) then
      nr=neq2-neq1+1
      allocate(ipofi(iy,lrz),iar_csr(neq1:neq2+1), &
        jar_csr(4*nr),ar_csr(4*nr),STAT=istat)
      if (istat /= 0) STOP 'it3dslv: no memory for radial terms'
    endif
    call tmr_start(kt_tdtranspn)
    call tdtranspn
!       Diagonal terms go to the blocks
    !$omp parallel do private(ll,ie0,i,kr,kk) schedule(dynamic)
    do ll=la,lb
      ie0=ieq_(ll)-1
      do i=1,blk(ll)%n
        do kr=iar_csr(ie0+i),iar_csr(ie0+i+1)-1
          if (jar_csr(kr) == ie0+i .and. ar_csr(kr) /= zero) then
            do kk=blk(ll)%ia(i)+1,blk(ll)%ia(i+1)
              if (blk(ll)%ja(kk) == i-1) then
                blk(ll)%aa(kk)=blk(ll)%aa(kk)+ar_csr(kr)
                ar_csr(kr)=zero
              endif
            enddo
            if (ar_csr(kr) /= zero) STOP 'it3dslv: no diagonal'
          endif
        enddo
      enddo
    enddo
    !$omp end parallel do
    call tmr_stop(kt_tdtranspn)
  endif

!     Weights for scalar products: velocity-space volume times
!     velocity, so that errors are measured by the flow they give.
  if (allocated(q%x)) then
    if (lbound(q%x,1) /= neh1 .or. ubound(q%x,1) /= max(neh1,neh2)) then
      deallocate(q%x,q%r,q%w,q%vwgt)
      do m=1,mkry+1
        if (allocated(q%vk(m)%v)) deallocate(q%vk(m)%v)
      enddo
    endif
  endif
  if (.not.allocated(q%x)) then
    i=max(neh1,neh2)  !at least one element
    allocate(q%x(neh1:i),q%r(neh1:i),q%w(neh1:i),q%vwgt(neq1:neq2))
  endif
  !$omp parallel do if(lall) private(ll,j,ie0) schedule(dynamic)
  do ll=la,lb
    do j=1,jx
      ie0=ieq_(ll)-1+(j-1)*inew_(ll)
      q%vwgt(ie0+1:ie0+inew_(ll))=(cint2(j)*max(x(j),x(2)))**2
    enddo
    call impvec(1,k,ll,q%x(ieq_(ll)))
  enddo
  !$omp end parallel do

  lnew=lunew .or. .not.lall
  if (lall .and. dtreff /= dtlu) then
    lnew=.true.
    dtlu=dtreff
  endif
  ntot=0       !iterations
  nold=0       !of these, with an old LU
  maxold=niter1+3*nlucost
  resid0=zero  !preconditioned residual at the start
  toler=zero
10 continue
  if (lnew) then
    !$omp parallel do if(lall) private(ll) schedule(dynamic)
    do ll=la,lb
      if (.not.lufresh(ll)) then
        call it3dfac(ll,lall)
        lufresh(ll)=.true.
      endif
    enddo
    !$omp end parallel do
  endif

  call tmr_start(kt_gmres)
20 continue
!     Start, or restart
  call it3dmat(q%x,q%w,la,lb)
  call it3dvec(3,zero,brhs(neq1),q%w(neq1))
  call it3dpre(q%w,q%r,la,lb,lall)
  call it3dnrm(q%r,q%vwgt,beta)
  if (resid0 == zero) then
    resid0=beta
    call it3dnrm(q%x,q%vwgt,xnrm)
    toler=max(gmres_tol*beta,1.d-13*xnrm) !not below roundoff
  endif
  resid=beta
  if (beta <= toler) go to 80
  if (.not.allocated(q%vk(1)%v)) allocate(q%vk(1)%v(neq1:neq2))
  call it3dvec(1,one/beta,q%r(neq1),q%vk(1)%v)
  gg=zero
  gg(1)=beta
  do m=1,mkry
    ntot=ntot+1
    call it3dvec(1,one,q%vk(m)%v,q%r(neq1))
    call it3dmat(q%r,q%w,la,lb)
    call it3dpre(q%w,q%r,la,lb,lall)
    call it3dort(q%r,m,q%vk,q%vwgt,hc,hnew)
    hh(1:m,m)=hc(1:m)
    hh(m+1,m)=hnew
!       Givens rotations
    do i=1,m-1
      t=gcs(i)*hh(i,m)+gsn(i)*hh(i+1,m)
      hh(i+1,m)=-gsn(i)*hh(i,m)+gcs(i)*hh(i+1,m)
      hh(i,m)=t
    enddo
    t=sqrt(hh(m,m)**2+hh(m+1,m)**2)
    if (t == zero) t=em90
    gcs(m)=hh(m,m)/t
    gsn(m)=hh(m+1,m)/t
    hh(m,m)=t
    gg(m+1)=-gsn(m)*gg(m)
    gg(m)=gcs(m)*gg(m)
    resid=abs(gg(m+1))
    mm=m
    if (resid <= toler .or. ntot >= maxits) go to 30
    if (.not.lnew .and. ntot >= maxold) go to 30
    if (m < mkry) then
      if (.not.allocated(q%vk(m+1)%v)) &
        allocate(q%vk(m+1)%v(neq1:neq2))
      call it3dvec(1,one/hnew,q%r(neq1),q%vk(m+1)%v)
    endif
  enddo
30 continue
!     Add the correction to x
  do i=mm,1,-1
    t=gg(i)
    do j=i+1,mm
      t=t-hh(i,j)*hc(j)
    enddo
    hc(i)=t/hh(i,i)
  enddo
  do i=1,mm
    call it3dvec(2,hc(i),q%vk(i)%v,q%x(neq1))
  enddo
  if (resid > toler) then
    if (ntot >= maxits) then
      if (lroot) write(*,*)'it3dslv: no convergence. n,iterations,residual=', &
        n,ntot,resid/resid0
      STOP 'it3dslv: no convergence, see gmres_tol'
    endif
    if (.not.lnew .and. ntot >= maxold) then
      lnew=.true.
      nold=ntot
      call tmr_stop(kt_gmres)
      go to 10
    endif
    go to 20
  endif
80 continue
  call tmr_stop(kt_gmres)

  if (lall) then
    if (lroot) write(*,'(a,3i5,1pe10.2,l3)') &
      'it3dslv: n,iterations,with old LU,residual,new LU=', &
      n,ntot,nold,resid/max(resid0,em90),lnew
    if (lnew) then
      niter1=ntot-nold
      nextra=0
    else
      nextra=nextra+max(ntot-niter1,0)
    endif
    lunew= nextra > nlucost
  endif

  call tmr_start(kt_unpack)
  !$omp parallel do if(lall) private(ll)
  do ll=la,lb
    call impvec(2,k,ll,q%x(ieq_(ll)))
  enddo
  !$omp end parallel do
  call tmr_stop(kt_unpack)
  return
end subroutine it3dslv

subroutine it3dfac(ll,lall)
!     LU factors of the diagonal block of surface ll
  use mesh_m
  use surf_m
  use threads_m
  use timers_m
  use param_m, only: dp
  use it3dlu_m
  integer :: ll
  integer :: info, knum
  real(dp) :: flop
  logical :: lall
  knum=ithread()
  if (lall) knum=ll
  call tmr_start(kt_dgbtrf)
  call luspfac(ll,knum,blk(ll)%n,blk(ll)%ia,blk(ll)%ja, &
    blk(ll)%aa,flop,info)
  call tmr_stop(kt_dgbtrf)
  call tmr_flops(kt_dgbtrf,flop)
  if (info /= 0) then
    print *,'it3dfac: LU failed. n,l_,info=',n,ll,info
    STOP 'it3dfac'
  endif
  return
end subroutine it3dfac

subroutine it3dmat(p,q,la,lb)
!     q= matrix times p. Sets p at the neighbor surfaces.
  use const_m
  use mesh_m
  use surf_m
  use solver_m
  use timers_m
  use param_m, only: dp
  use it3dlu_m
  integer :: la, lb
  integer :: i, ie0, kk, ll
  real(dp) :: s
  real(dp) :: p(neh1:neh2),q(neh1:neh2)
  if (lradial) call it3dhal(p)
  !$omp parallel do if(lb > la) copyin(neh1,neh2,lradial) &
  !$omp&  private(ll,ie0,i,s,kk) schedule(dynamic)
  do ll=la,lb
    call tmr_start(kt_gmmat)
    ie0=ieq_(ll)-1
    do i=1,blk(ll)%n
      s=zero
      do kk=blk(ll)%ia(i)+1,blk(ll)%ia(i+1)
        s=s+blk(ll)%aa(kk)*p(ie0+1+blk(ll)%ja(kk))
      enddo
      if (lradial) then
        do kk=iar_csr(ie0+i),iar_csr(ie0+i+1)-1
          s=s+ar_csr(kk)*p(jar_csr(kk))
        enddo
      endif
      q(ie0+i)=s
    enddo
    call tmr_stop(kt_gmmat)
  enddo
  !$omp end parallel do
  return
end subroutine it3dmat

subroutine it3dpre(p,q,la,lb,lall)
!     Preconditioner: solve for q, odd surfaces first. Changes p.
  use mesh_m
  use surf_m
  use solver_m
  use threads_m
  use timers_m
  use param_m, only: dp
  use it3dlu_m
  integer :: la, lb
  integer :: i, ie1, ie2, info, iodd, kk, knum, ll
  real(dp) :: flop
  real(dp) :: p(neh1:neh2),q(neh1:neh2)
  logical :: lall
  do iodd=1,0,-1
    if (iodd == 0 .and. lradial) call it3dhal(q)
    !$omp parallel do if(lb > la) copyin(neh1,neh2,lradial) &
    !$omp&  private(ll,ie1,ie2,i,kk,knum,flop,info) schedule(dynamic)
    do ll=la,lb
      if (mod(ll,2) == iodd) then
        call tmr_start(kt_gmsolve)
        ie1=ieq_(ll)
        ie2=ieq_(ll)+blk(ll)%n-1
        if (iodd == 0 .and. lradial) then
          do i=ie1,ie2
            do kk=iar_csr(i),iar_csr(i+1)-1
              if (jar_csr(kk) < ie1 .or. jar_csr(kk) > ie2) &
                p(i)=p(i)-ar_csr(kk)*q(jar_csr(kk))
            enddo
          enddo
        endif
        q(ie1:ie2)=p(ie1:ie2)
        knum=ithread()
        if (lall) knum=ll
        call luspsol(knum,blk(ll)%n,q(ie1),flop,info)
        if (info /= 0) STOP 'it3dpre: solve failed'
        call tmr_stop(kt_gmsolve)
        call tmr_flops(kt_gmsolve,flop)
      endif
    enddo
    !$omp end parallel do
  enddo
  return
end subroutine it3dpre

subroutine it3dvec(iway,a,p,q)
!     iway=1: q=a*p;  iway=2: q=q+a*p;  iway=3: q=p-q
  use timers_m
  use param_m, only: dp
  use it3dlu_m
  integer :: iway
  integer :: i, i1, i2, n1, n2
  real(dp) :: a,p(neq1:neq2),q(neq1:neq2)
  n1=neq1  ! neq1, neq2 are not set in the other threads
  n2=neq2
  !$omp parallel if(lcomm) private(i1,i2,i)
  call tmr_start(kt_gmortho)
  !$omp do
  do i1=n1,n2,nblock
    i2=min(i1+nblock-1,n2)
    if (iway == 1) then
      do i=i1,i2
        q(i)=a*p(i)
      enddo
    elseif (iway == 2) then
      do i=i1,i2
        q(i)=q(i)+a*p(i)
      enddo
    else
      do i=i1,i2
        q(i)=p(i)-q(i)
      enddo
    endif
  enddo
  !$omp end do nowait
  call tmr_stop(kt_gmortho)
  !$omp end parallel
  return
end subroutine it3dvec

subroutine it3dnrm(p,vwgt,pnorm)
!     pnorm= square root of the scalar product (p,p)
  use param_m, only: dp
  use it3dlu_m
  type(kryvec) :: vk(1)
  real(dp) :: p(neh1:neh2),vwgt(neq1:neq2),hc(1),pnorm
  call it3dsum(p,0,vk,vwgt,hc,.false.,.true.)
  pnorm=sqrt(hc(1))
  return
end subroutine it3dnrm

subroutine it3dort(p,m,vk,vwgt,hc,pnorm)
!     Gram-Schmidt: hc(i)= (vk(i),p), i=1,m, and take these parts out of p.
!     pnorm= norm of what is left
  use param_m, only: dp
  use it3dlu_m
  integer :: m
  type(kryvec) :: vk(m)
  real(dp) :: p(neh1:neh2),vwgt(neq1:neq2),hc(m),pnorm
  real(dp) :: h2(m+1)
  real(dp), parameter :: small=1.d-10  !of p that may be left along vk
  call it3dsum(p,m,vk,vwgt,h2,.false.,.false.)
  hc(1:m)=h2(1:m)
!     Take them out, and see what roundoff left. Again if this is too much.
  call it3dsum(p,m,vk,vwgt,h2,.true.,.true.)
  if (sum(h2(1:m)**2) > small**2*h2(m+1)) then
    hc(1:m)=hc(1:m)+h2(1:m)
    call it3dsum(p,m,vk,vwgt,h2,.true.,.true.)
  endif
  pnorm=sqrt(h2(m+1))
  return
end subroutine it3dort

subroutine it3dsum(p,m,vk,vwgt,hc,lsub,lnorm)
!     With lsub, first p=p-sum(hc(i)*vk(i)), i=1,m
!     Then hc(i)= (vk(i),p), i=1,m, and with lnorm hc(m+1)= (p,p)
!     The sums are made for blocks of nblock values, and then added in
!     the order of the blocks: so they do not depend on the threads.
  use mpi_m
  use timers_m
  use param_m, only: dp
  use it3dlu_m
  integer :: m
  integer :: i, i1, i2, ib, iv, n1, n2, nb, nsum
  real(dp) :: s
  type(kryvec) :: vk(*)
  real(dp) :: p(neh1:neh2),vwgt(neq1:neq2),hc(*),pw(nblock)
  real(dp), allocatable :: hb(:,:)
  logical :: lsub,lnorm
  n1=neq1  ! neq1, neq2 are not set in the other threads
  n2=neq2
  nb=(n2-n1+nblock)/nblock
  nsum=m
  if (lnorm) nsum=m+1
  allocate(hb(nsum,nb))
  !$omp parallel if(lcomm) private(ib,i1,i2,iv,i,s,pw)
  call tmr_start(kt_gmortho)
  !$omp do
  do ib=1,nb
    i1=n1+(ib-1)*nblock
    i2=min(i1+nblock-1,n2)
    if (lsub) then
      do iv=1,m
        do i=i1,i2
          p(i)=p(i)-hc(iv)*vk(iv)%v(i)
        enddo
      enddo
    endif
    do i=i1,i2
      pw(i-i1+1)=vwgt(i)*p(i)
    enddo
    do iv=1,m
      s=0.d0
      !$omp simd reduction(+:s)
      do i=i1,i2
        s=s+pw(i-i1+1)*vk(iv)%v(i)
      enddo
      hb(iv,ib)=s
    enddo
    if (lnorm) then
      s=0.d0
      !$omp simd reduction(+:s)
      do i=i1,i2
        s=s+pw(i-i1+1)*p(i)
      enddo
      hb(m+1,ib)=s
    endif
  enddo
  !$omp end do nowait
  call tmr_stop(kt_gmortho)
  !$omp end parallel
  hc(1:nsum)=0.d0
  do ib=1,nb
    hc(1:nsum)=hc(1:nsum)+hb(1:nsum,ib)
  enddo
  if (lcomm) call mpi_sum_r(hc,nsum)
  return
end subroutine it3dsum

subroutine it3dhal(p)
!     Get p at the surfaces next to those of this rank
  use input_m
  use mesh_m
  use surf_m
  use mpi_m
  use param_m, only: dp
  use it3dlu_m
  integer :: ll, lown, m
  integer, dimension(2) :: irank,isend,nsend,itsend,irecv,nrecv,itrecv
  real(dp) :: p(neh1:neh2)
  if (mpisize == 1 .or. l2own < l1own .or. lrzmax == 1) return
  m=0
  do ll=l1own-1,l2own+1,l2own-l1own+2  !the two neighbors
    if (ll < 1 .or. ll > lrors) cycle
    lown=l1own
    if (ll > l2own) lown=l2own
    m=m+1
    irank(m)=iowner(ll)
    isend(m)=ieq_(lown)-neh1+1
    nsend(m)=inewjx_(lown)
    itsend(m)=lown
    irecv(m)=ieq_(ll)-neh1+1
    nrecv(m)=inewjx_(ll)
    itrecv(m)=ll
  enddo
  call mpi_halo_r(p,m,irank,isend,nsend,itsend,irecv,nrecv,itrecv)
  return
end subroutine it3dhal

subroutine impvec(iway,k,ll,vec)
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use param_m, only: dp
  integer :: iway, k, ll
  integer :: i, i1, icntsww, ihalf, ii, ipassbnd, j, jstart
!     Copy between f(,,k,ll) and the vector of unknowns for surface ll,
!     vec(1:inewjx_(ll)), in the order used in impavnc0.
!     iway=1: f to vec
!     iway=2: vec to f, also for the mirror points of trapped particles
!             (not at j=1 for lbdry="fixed", where f does not change)
!     !SF[2026-12-27] Was in impavnc0.
  real(dp) :: vec(*)

  jstart=1
  if (iway == 2 .and. lbdry(k) == "fixed") jstart=2
  do j=jstart,jx
    i1=(j-1)*inew_(ll)
!       First the right half of the trapped region, starting at iyh.
    ihalf=0
    ipassbnd=0
    if (symtrap == "enabled") then
      icntsww=0
      if (itl_(ll) < iyh_(ll)) then
        ipassbnd=iyh_(ll)-itl_(ll)+1
        icntsww=1
      endif
      do ii=1,ipassbnd
        if (iway == 1) then
          vec(i1+ii)=f(iyh_(ll)+1-ii,j,k,ll)
        else
          f(iyh_(ll)+1-ii,j,k,ll)=vec(i1+ii)
        endif
      enddo
    else
      icntsww=itl_(ll)-iyh_(ll)
    endif
!       Then in turn below itl and above itu.
    do ii=ipassbnd+1,inew_(ll)
      if (ihalf == 0) then
        i=itl_(ll)-icntsww
        ihalf=1
      else
        i=itu_(ll)+icntsww
        ihalf=0
        icntsww=icntsww+1
      endif
      if (iway == 1) then
        vec(i1+ii)=f(i,j,k,ll)
      else
        f(i,j,k,ll)=vec(i1+ii)
      endif
    enddo
!       Left half of the trapped region
    if (iway == 2 .and. symtrap == "enabled") then
      do i=iyh_(ll)+1,itu_(ll)
        f(i,j,k,ll)=f(iy_(ll)+1-i,j,k,ll)
      enddo
    endif
  enddo
  return
end subroutine impvec

end module it3dlu_mod
