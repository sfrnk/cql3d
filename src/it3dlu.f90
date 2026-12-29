!     it3dlu.f90: iterative solver with an LU preconditioner, for
!     soln_method="itsol", "it3dv", "it3drv".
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
!     iterations do not depend on the number of ranks. With "it3drv" it
!     starts from a coarse solution for all surfaces together (it3dcrs.f90),
!     which takes a half to two thirds of the iterations away. The ranks
!     exchange the solution at the edges of their blocks of surfaces,
!     and the sums for the scalar products.
!     The equations are solved by GMRES, preconditioned from the left.
!     The residual can be much smaller than the error of f, if the
!     radial diffusion in a time step is large. So the iterations stop
!     by an estimate of the error, see it3derr. !SF[2026-12-28]
!     Threads work on different surfaces, or with "itsol" they call
!     it3dslv at the same time.
!     The LU factors are kept, and used in the next time steps too, as
!     long as this costs few more iterations.
!     The general species are coupled only by coefficients from the old
!     f. So with "it3dv" and "it3drv", it3dall solves for one after the
!     other. Matrix, right-hand side and LU are kept for each of them.
!     !SF[2026-12-28]
!
module it3dlu_mod
  use error_m, only: run_error, txt
  use lusp_mod, only: luspfac, luspsol
  use it3dcrs_mod, only: crsset, crssol
  use tdtranspn_mod, only: tdtranspn
  use tdtrsweep_mod, only: tdtrsweep
  implicit none
  private
  public :: impvec, it3dall, it3dput, it3dslv

contains

subroutine it3dall
!     it3dv, it3drv: solve for all general species. All ranks call it.
  use input_m
  use mesh_m
  use surf_m
  integer :: k
  do k=1,ngen
    if (colmodl == 4 .and. k == ngen) cycle  !not advanced, see impavnc0
    call it3dslv(k,l1own,l2own,.true.)
  enddo
end subroutine it3dall

subroutine it3dput(ll,ksp,neq,ia,ja,aa,b,lmat)
!     Keep the equations of surface ll: matrix (if lmat) and rhs b.
!     ksp is the species, or 1 with "itsol".
!     Rows and columns are as for luspfac.
  use mesh_m
  use surf_m
  use solver_m
  use param_m, only: dp
  use it3dlu_m
  use mpi_m
  integer :: ll, ksp, neq, nnz
  integer :: ia(neq+1),ja(*)
  real(dp) :: aa(*),b(neq)
  logical :: lmat
  !$omp critical (it3dput_setup)
  if (.not.allocated(blk)) then
    allocate(blk(l1own:l2own,nblk3d()),lufresh(l1own:l2own,nblk3d()))
    lufresh=.false.
    allocate(brhs(ieq_(l1own):ieq_(l2own)+inewjx_(l2own)-1,nblk3d()))
  endif
  !$omp end critical (it3dput_setup)
  if (lmat) then
    nnz=ia(neq+1)
    if (allocated(blk(ll,ksp)%aa)) then
      if (size(blk(ll,ksp)%aa) < nnz) &
        deallocate(blk(ll,ksp)%ia,blk(ll,ksp)%ja,blk(ll,ksp)%aa)
    endif
    if (.not.allocated(blk(ll,ksp)%aa)) &
      allocate(blk(ll,ksp)%ia(neq+1),blk(ll,ksp)%ja(nnz),blk(ll,ksp)%aa(nnz))
    blk(ll,ksp)%n=neq
    blk(ll,ksp)%ia(1:neq+1)=ia(1:neq+1)
    blk(ll,ksp)%ja(1:nnz)=ja(1:nnz)
    blk(ll,ksp)%aa(1:nnz)=aa(1:nnz)
    lufresh(ll,ksp)=.false.
  endif
  brhs(ieq_(ll):ieq_(ll)+neq-1,ksp)=b(1:neq)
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
  integer :: i, ie0, j, ksp, kk, kr, ll, m, mm, nold, nr, ntot
  real(dp) :: amp, amp0, beta, chg, chg0, errold, hnew, resid, t, toler, xnrm
  logical :: lall,lcrs,lnew
  type(krywrk), pointer :: q
  integer, parameter :: maxits=400 !iterations with a new LU
!     A new LU takes the time of 2 to 5 iterations. So make one when an
!     old LU has cost more than nlucost iterations, compared with the
!     step in which it was new, and give it up during a step after
!     3*nlucost more. With another time step it is of no use.
!     If it was given up, make a new LU in the next 1, 3, 7, ... steps
!     before the next try.
!     !SF[2026-12-28] (was: after 30 iterations)
  integer, parameter :: nlucost=4
!     The coarse solution (lcrs) can be useless, if f changes its shape much in
!     this step, for example when strong RF or a beam starts, or if parts of f
!     are zero (ineg="enabled"). Then the error is still large after ncrstry
!     iterations, while it is below 1.d-3 if it is of use. So begin again
!     without it. The error can also stop falling later: go on without the
!     coarse solution if 4 iterations gain less than a factor of 3.
!     !SF[2026-12-28]
  integer, parameter :: ncrstry=8
  real(dp), parameter :: errtry=1.d-2
  integer :: maxold
  real(dp) :: hh(mkry+1,mkry),gcs(mkry),gsn(mkry),gg(mkry+1), &
    hc(mkry+1),zz(mkry)

  !$omp critical (it3dput_setup)
  if (.not.allocated(kwrk)) allocate(kwrk(nthreads))
  if (.not.allocated(brhs)) allocate(brhs(1,nblk3d())) !rank without a surface
  !$omp end critical (it3dput_setup)
  q => kwrk(ithread())
  ksp=1
  if (lall) ksp=k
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
        jar_csr(4*nr),ar_csr(4*nr))

    endif
    call tmr_start(kt_tdtranspn)
    call tdtranspn(k)
    if (k == 1) call tdtrsweep(1,ngen)  !frn: for the coarse equations
!       Diagonal terms go to the blocks
    !$omp parallel do private(ll,ie0,i,kr,kk) schedule(dynamic)
    do ll=la,lb
      ie0=ieq_(ll)-1
      do i=1,blk(ll,ksp)%n
        do kr=iar_csr(ie0+i),iar_csr(ie0+i+1)-1
          if (jar_csr(kr) == ie0+i .and. ar_csr(kr) /= zero) then
            do kk=blk(ll,ksp)%ia(i)+1,blk(ll,ksp)%ia(i+1)
              if (blk(ll,ksp)%ja(kk) == i-1) then
                blk(ll,ksp)%aa(kk)=blk(ll,ksp)%aa(kk)+ar_csr(kr)
                ar_csr(kr)=zero
              endif
            enddo
            if (ar_csr(kr) /= zero) call run_error('it3dslv','error in the program: a row of '// &
              'the equations has no diagonal')
          endif
        enddo
      enddo
    enddo
    !$omp end parallel do
    call tmr_stop(kt_tdtranspn)
  endif

!     Weights for scalar products: velocity-space volume times
!     velocity, so that errors are measured by the flow they give, and
!     relative to f at each surface. Else a cold surface at the edge
!     can be wrong if RF makes f in the center large. !SF[2026-12-28]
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
  !$omp parallel do if(lall) private(ll,j,ie0,i,t) schedule(dynamic)
  do ll=la,lb
    do j=1,jx
      ie0=ieq_(ll)-1+(j-1)*inew_(ll)
      q%vwgt(ie0+1:ie0+inew_(ll))=(cint2(j)*max(x(j),x(2)))**2
    enddo
    call impvec(1,k,ll,q%x(ieq_(ll)))
    ie0=ieq_(ll)-1
    t=zero
    do i=ie0+1,ie0+inewjx_(ll)
      t=t+q%vwgt(i)*q%x(i)**2
    enddo
    if (t > zero) q%vwgt(ie0+1:ie0+inewjx_(ll))=q%vwgt(ie0+1:ie0+inewjx_(ll))/t
  enddo
  !$omp end parallel do

!     The coarse equations are new in each step, also with an old LU
  lcrs=lradial .and. lrors > 3
  if (lcrs) then
    call crsset(k,ksp,la,lb,lcrs)
    if (.not.lcrs .and. lroot) write(*,*) &
      'it3dslv: no coarse solution in this step. n,species=',n,k
  endif

  lnew=.true.
  if (lall) then
    lnew=lunew(k) .or. dtreff /= dtlu(k) .or. nwait(k) > 0
    nwait(k)=max(nwait(k)-1,0)
    if (lnew) dtlu(k)=dtreff
  endif
  ntot=0       !iterations
  nold=0       !of these, with an old LU
  maxold=niter1(k)+3*nlucost
  toler=-one   !largest preconditioned residual allowed
  chg=zero      !change of x, and its error relative to the residual:
  amp=one      !largest values of all restarts, and since the last one
  chg0=zero
10 continue
  amp0=one
  if (lnew) then
    !$omp parallel do if(lall) private(ll) schedule(dynamic)
    do ll=la,lb
      if (.not.lufresh(ll,ksp)) then
        call it3dfac(ll,ksp,lall)
        lufresh(ll,ksp)=.true.
      endif
    enddo
    !$omp end parallel do
  endif

  call tmr_start(kt_gmres)
20 continue
!     Start, or restart
  call it3dmat(q%x,q%w,la,lb,ksp)
  call it3dvec(3,zero,brhs(neq1,ksp),q%w(neq1))
  call it3dpre(q%w,q%r,k,la,lb,ksp,lall,lcrs)
  call it3dnrm(q%r,q%vwgt,beta)
  if (toler < zero) then
    call it3dnrm(q%x,q%vwgt,xnrm)
    toler=1.d-13*xnrm !not below roundoff
  endif
  resid=beta
  if (beta <= toler) go to 80
  if (.not.allocated(q%vk(1)%v)) allocate(q%vk(1)%v(neq1:neq2))
  call it3dvec(1,one/beta,q%r(neq1),q%vk(1)%v)
  gg=zero
  gg(1)=beta
  errold=zero  !error 4 iterations ago
  do m=1,mkry
    ntot=ntot+1
    call it3dvec(1,one,q%vk(m)%v,q%r(neq1))
    call it3dmat(q%r,q%w,la,lb,ksp)
    call it3dpre(q%w,q%r,k,la,lb,ksp,lall,lcrs)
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
    call it3derr(hh,gg,m,zz,amp,chg)
    amp=max(amp,amp0)
    chg=max(chg,chg0)
    toler=max(gmres_tol*min(chg,one)/amp,1.d-13*xnrm)
    mm=m
    if (resid <= toler) go to 30
!       (.not. x <= y is also true for NaN, from an overflow in the coarse solution)
    if (lcrs .and. (.not.resid < huge(one) .or. &
      ntot == ncrstry .and. .not.resid*amp <= errtry*min(chg,one))) then
      lcrs=.false.
      amp=one
      chg=zero
      chg0=zero
      amp0=one
      go to 20
    endif
    if (lcrs .and. mod(m,4) == 0) then
      if (m > 4 .and. 3.d0*resid*amp > errold) then
        lcrs=.false.
        go to 30
      endif
      errold=resid*amp
    endif
    if (lnew .and. ntot-nold >= maxits) go to 30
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
  amp0=amp
!     The change of x since the start of the step, for the next cycle. Not
!     the largest one of all cycles: x can be far off for a while.
!     After the first cycle it is chg. !SF[2026-12-28]
  if (mm == ntot) then
    chg0=chg
  else
    !$omp parallel do if(lall) private(ll) schedule(dynamic)
    do ll=la,lb
      call impvec(1,k,ll,q%w(ieq_(ll)))  !x at the start, from f
    enddo
    !$omp end parallel do
    call it3dvec(3,zero,q%x(neq1),q%w(neq1))
    call it3dnrm(q%w,q%vwgt,chg0)
    chg=chg0
    toler=max(gmres_tol*min(chg,one)/amp,1.d-13*xnrm)
  endif
  if (.not.resid <= toler) then
    if (lnew .and. ntot-nold >= maxits) then
      call run_error('it3dslv','no convergence after '//txt(ntot)//' iterations: the error is '// &
        txt(resid*amp/min(chg,one))//', gmres_tol='//txt(gmres_tol))
    endif
    if (.not.lnew .and. ntot >= maxold) then
      lnew=.true.
      nold=ntot
      call tmr_stop(kt_gmres)
      go to 10
    endif
    go to 20
  endif
  if (lcrs) then
!       The coarse solution can make the preconditioner almost singular, for
!       instance where f is zero at some surfaces. Then the residual does not
!       show an error in this direction, and f was wrong by up to 1.d-3 of
!       its maximum. So look at it without the coarse solution, and go on if
!       it is too large. !SF[2026-12-29]
    lcrs=.false.
    go to 20
  endif
80 continue
  call tmr_stop(kt_gmres)

  if (lall) then
    if (lroot) write(*,'(a,3i5,1pe10.2,l3,i3)') &
      'it3dslv: n,iterations,with old LU,error,new LU,species=', &
      n,ntot,nold,resid*amp/max(min(chg,one),em90),lnew,k
    if (lnew) then
      niter1(k)=ntot-nold
      nextra(k)=0
      if (nold > 0) then
        nfail(k)=min(nfail(k)+1,10)
        nwait(k)=2**nfail(k)-1
      endif
    else
      nfail(k)=0
      nextra(k)=nextra(k)+max(ntot-niter1(k),0)
    endif
    lunew(k)= nextra(k) > nlucost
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

subroutine it3derr(r,g,m,z,amp,chg)
!     After m iterations of GMRES, from its triangular matrix r and the
!     rotated right-hand side g:
!     chg=  norm of the change of x since the start of this cycle
!     amp= 1/(smallest singular value of r). The error of x is up to amp
!          times the residual. By inverse iteration, z is the vector from
!          the iteration before.
  use param_m, only: dp
  use it3dlu_m, only: mkry
  integer :: i, it, m
  real(dp) :: r(mkry+1,mkry),g(mkry+1),z(mkry),w(mkry),amp,chg,s
  do i=m,1,-1
    w(i)=(g(i)-sum(r(i,i+1:m)*w(i+1:m)))/r(i,i)
  enddo
  chg=sqrt(sum(w(1:m)**2))
  z(m)=1.d0
  do it=1,3
    z(1:m)=z(1:m)/sqrt(sum(z(1:m)**2))
    do i=1,m
      w(i)=(z(i)-sum(r(1:i-1,i)*w(1:i-1)))/r(i,i)
    enddo
    do i=m,1,-1
      z(i)=(w(i)-sum(r(i,i+1:m)*z(i+1:m)))/r(i,i)
    enddo
    s=sqrt(sum(z(1:m)**2))
  enddo
  amp=sqrt(s)
end subroutine it3derr

integer function nblk3d()
!     Number of species for which equations and LU are kept
  use input_m
  nblk3d=1
  if (soln_method == "it3dv" .or. soln_method == "it3drv") nblk3d=ngen
end function nblk3d

subroutine it3dfac(ll,ksp,lall)
!     LU factors of the diagonal block of surface ll
  use mesh_m
  use surf_m
  use threads_m
  use timers_m
  use param_m, only: dp
  use it3dlu_m
  integer :: ll, ksp
  integer :: info, knum
  real(dp) :: flop
  logical :: lall
  knum=ithread()
  if (lall) knum=ll+(ksp-1)*lrors
  call tmr_start(kt_dgbtrf)
  call luspfac(ll,knum,blk(ll,ksp)%n,blk(ll,ksp)%ia,blk(ll,ksp)%ja, &
    blk(ll,ksp)%aa,flop,info)
  call tmr_stop(kt_dgbtrf)
  call tmr_flops(kt_dgbtrf,flop)
  if (info /= 0) then
    call run_error('it3dfac','LU decomposition failed on surface '//txt(ll)//', species '// &
      txt(ksp)//': info='//txt(info))
  endif
  return
end subroutine it3dfac

subroutine it3dmat(p,q,la,lb,ksp)
!     q= matrix times p. Sets p at the neighbor surfaces.
  use const_m
  use mesh_m
  use surf_m
  use solver_m
  use timers_m
  use param_m, only: dp
  use it3dlu_m
  integer :: la, lb, ksp
  integer :: i, ie0, kk, ll
  real(dp) :: s
  real(dp) :: p(neh1:neh2),q(neh1:neh2)
  if (lradial) call it3dhal(p)
  !$omp parallel do if(lb > la) copyin(neh1,neh2,lradial) &
  !$omp&  private(ll,ie0,i,s,kk) schedule(dynamic)
  do ll=la,lb
    call tmr_start(kt_gmmat)
    ie0=ieq_(ll)-1
    do i=1,blk(ll,ksp)%n
      s=zero
      do kk=blk(ll,ksp)%ia(i)+1,blk(ll,ksp)%ia(i+1)
        s=s+blk(ll,ksp)%aa(kk)*p(ie0+1+blk(ll,ksp)%ja(kk))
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

subroutine it3dpre(p,q,k,la,lb,ksp,lall,lcrs)
!     Preconditioner: solve for q, odd surfaces first. Changes p.
!     With lcrs, the even surfaces have the coarse solution before that.
  use mesh_m
  use surf_m
  use solver_m
  use threads_m
  use timers_m
  use param_m, only: dp
  use it3dlu_m
  integer :: k, la, lb, ksp
  integer :: i, ie1, ie2, info, iodd, kk, knum, ll
  real(dp) :: flop
  real(dp) :: p(neh1:neh2),q(neh1:neh2)
  logical :: lall,lcrs
  if (lcrs) call crssol(p,q,k,la,lb)
  do iodd=1,0,-1
    if (iodd == 0 .and. lradial) call it3dhal(q)
    !$omp parallel do if(lb > la) copyin(neh1,neh2,lradial) &
    !$omp&  private(ll,ie1,ie2,i,kk,knum,flop,info) schedule(dynamic)
    do ll=la,lb
      if (mod(ll,2) == iodd) then
        call tmr_start(kt_gmsolve)
        ie1=ieq_(ll)
        ie2=ieq_(ll)+blk(ll,ksp)%n-1
        if (lradial .and. (iodd == 0 .or. lcrs)) then
          do i=ie1,ie2
            do kk=iar_csr(i),iar_csr(i+1)-1
              if (jar_csr(kk) < ie1 .or. jar_csr(kk) > ie2) &
                p(i)=p(i)-ar_csr(kk)*q(jar_csr(kk))
            enddo
          enddo
        endif
        q(ie1:ie2)=p(ie1:ie2)
        knum=ithread()
        if (lall) knum=ll+(ksp-1)*lrors
        call luspsol(knum,blk(ll,ksp)%n,q(ie1),flop,info)
        if (info /= 0) call run_error('it3dpre','solve with the LU failed on surface '//txt(ll)// &
          ': info='//txt(info))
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
