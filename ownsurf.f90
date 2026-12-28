!     Flux surfaces and MPI ranks. [SF, 2026-12-27]
!
!     Each surface l_ belongs to one rank, iowner(l_), which does the
!     time advance and the power diagnostics for it. A rank owns a
!     contiguous block of surfaces, l1own to l2own. The large
!     coefficient arrays (cal ... cfl, eal, ebl, scal, di, cet, ...)
!     are only allocated for these surfaces, or, if possible, for one
!     surface per thread: their index is lcof_, ldj_, lfxsp_ (surf_m).
!     tdnflxs sets lown_ (.true. if this rank owns l_): do not
!     use these arrays where it is .false.
!     f and the small arrays are complete on all ranks after own_gthr
!     and own_diag. For plots and flux output rank 0 borrows the
!     coefficients of a surface with own_swap.
!     Without MPI the one rank owns all surfaces.
module ownsurf_mod
  use bcast_mod, only: bcast
  implicit none
  private
  public :: own_diag, own_gthr, own_swap, ownalloc

contains

subroutine ownsurf
!     Set iowner, l1own, l2own. Call after inewjx_ has been set.
  use input_m
  use mesh_m
  use surf_m
  use mpi_m
  use param_m, only: dp
  integer :: ll
  real(dp) :: wmid, wsum, wtot
  iowner=0
  if (lrzmax == 1 .and. cqlpmod /= "enabled") then
!       One surface: all ranks do the same.
    l1own=1
    l2own=lrors
    return
  elseif (cqlpmod /= "enabled" .and. (precond == "lu" .or. &
    (soln_method /= "it3dv" .and. soln_method /= "it3drv"))) then
!       Blocks with about the same number of unknowns.
    wtot=0.d0
    do ll=1,lrors
      wtot=wtot+dble(inewjx_(ll))
    enddo
    wsum=0.d0
    do ll=1,lrors
      wmid=wsum+0.5d0*dble(inewjx_(ll))
      iowner(ll)=min(int(dble(mpisize)*wmid/wtot),mpisize-1)
      wsum=wsum+dble(inewjx_(ll))
    enddo
  endif
!     Otherwise rank 0 does all surfaces: CQLP, and ILUT for all
!     surfaces together.
  l1own=1
  l2own=0
  do ll=lrors,1,-1
    if (iowner(ll) == mpirank) then
      if (l2own == 0) l2own=ll
      l1own=ll
    endif
  enddo
  return
end subroutine ownsurf

subroutine ownalloc
!     Allocate the arrays which a rank only needs for its own surfaces.
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use threads_m
  use dist_m
  use fpcoef_m
  use source_m
  use mpi_m
  integer :: istat, l1, l2, lc1, lc2, lr1, lr2, nscr
  logical :: lalldj
  if (allocated(cal)) return
  call ownsurf
  l1=l1own
  l2=l2own

!     The coefficients of a surface are only needed while a thread works on
!     this surface (achief_solve, _scale and _power), except if
!     - they are used again: ncoef, efiter, Ampere-Faraday
!     - these steps are done in different loops: all surfaces together, CQLP,
!       transport with adimeth
!     - fluxes are plotted or written.
  lkeepc= ncoef > 1 .or. efiter == "enabled" .or. ampfmod == "enabled" &
    .or. soln_method == "it3dv" .or. soln_method == "it3drv" &
    .or. cqlpmod == "enabled" .or. implct /= "enabled" &
    .or. (transp == "enabled" .and. adimeth == "enabled") &
    .or. (noplots /= "enabled1" .and. (pltflux == "enabled" &
    .or. pltvecal /= "disabled" .or. pltstrm /= "disabled")) &
    .or. netcdfvecal /= "disabled" .or. netcdfvecrf /= "disabled" &
    .or. netcdfvece /= "disabled" .or. netcdfvecc /= "disabled" &
    .or. lrzmax == 1 .or. l2-l1+1 <= nthreads
!     urfdamp2 needs dj at all surfaces
  lalldj= urfmod /= "disabled" .and. urfdmp == "secondd"
  lkeepdj= lkeepc .or. lalldj
!     tdtrchk, tdtrflx and wpcheck use fxsp at all surfaces
  lkeepfx= lkeepc .or. transp == "enabled"
  if (lroot .and. .not.lkeepc) write(*,*) &
    'ownalloc: coefficients are kept for one surface per thread'

  istat=0
  lc1=l1
  lc2=l2
  if (.not.lkeepc) then
    lc1=1
    lc2=nthreads
  endif
  allocate(cal(iy,jx,ngen,lc1:lc2),cbl(iy,jx,ngen,lc1:lc2), &
    ccl(iy,jx,ngen,lc1:lc2),cdl(iy,jx,ngen,lc1:lc2), &
    cel(iy,jx,ngen,lc1:lc2),cfl(iy,jx,ngen,lc1:lc2), &
    eal(iy,jx,ngen,2,lc1:lc2),ebl(iy,jx,ngen,2,lc1:lc2), &
    scal(iyjx*ngen,lc1:lc2),di(0:iy,0:jxp1,ngen,lc1:lc2),STAT=istat)
  if (istat /= 0) goto 90
  call bcast(cal,zero,size(cal))
  call bcast(cbl,zero,size(cbl))
  call bcast(ccl,zero,size(ccl))
  call bcast(cdl,zero,size(cdl))
  call bcast(cel,zero,size(cel))
  call bcast(cfl,zero,size(cfl))
  call bcast(eal,zero,size(eal))
  call bcast(ebl,zero,size(ebl))
  call bcast(scal,zero,size(scal))
  call bcast(di,zero,size(di))
  if (lalldj) then
    allocate(dj(0:iyp1,0:jx,ngen,lrors),STAT=istat)
  else
    allocate(dj(0:iyp1,0:jx,ngen,lc1:lc2),STAT=istat)
  endif
  if (istat /= 0) goto 90
  call bcast(dj,zero,size(dj))
  if (transp == "enabled") then
    allocate(fxsp(0:iy+1,0:jx+1,ngen,lrors),STAT=istat)
  else
    allocate(fxsp(0:iy+1,0:jx+1,ngen,lc1:lc2),STAT=istat)
  endif
  if (istat /= 0) goto 90
  call bcast(fxsp,zero,size(fxsp))
!     No particle source with nso=0
  if (nso > 0) then
    allocate(source(0:iy+1,0:jx+1,ngen,l1:l2),STAT=istat)
  else
    allocate(source(1,1,1,1),STAT=istat)
  endif
  if (istat /= 0) goto 90
  call bcast(source,zero,size(source))
!     Legendre polynomials along the orbits, index lr_. The nscr surfaces
!     before the first one are scratch space of the threads, in micxinil,
!     for surfaces of other ranks.
  lr1=1
  lr2=0
  if (l2 >= l1) then
    lr1=lrindx(l1)
    lr2=lrindx(l2)
  endif
  nscr=0
  if (mpisize > 1) nscr=nthreads
  allocate(ss(iy,lz,0:mmxp1,lr1-nscr:lr2),ssy(iy,lz,0:mx,lr1-nscr:lr2), &
    ssyy(iy,lz,0:mx,lr1-nscr:lr2),tot(iy,lz,lr1-nscr:lr2),STAT=istat)
  if (istat /= 0) goto 90
  call bcast(ss,zero,size(ss))
  call bcast(ssy,zero,size(ssy))
  call bcast(ssyy,zero,size(ssyy))
  call bcast(tot,zero,size(tot))
  return
90 write(*,*)'ownalloc: not enough memory for the coefficients'
  stop 'ownalloc'
end subroutine ownalloc

subroutine own_gthr(a,n1)
!     Complete a(n1,lrors) on all ranks from the owners.
  use mesh_m
  use surf_m
  use mpi_m
  use param_m, only: dp
  integer :: n1
  integer :: i, ll
  integer :: mcnt(0:mpisize-1),mdsp(0:mpisize-1)
  real(dp) :: a(n1,lrors)
  if (mpisize == 1) return
  mcnt=0
  do ll=1,lrors
    mcnt(iowner(ll))=mcnt(iowner(ll))+n1
  enddo
  mdsp(0)=0
  do i=1,mpisize-1
    mdsp(i)=mdsp(i-1)+mcnt(i-1)
  enddo
  call mpi_allgatherv_r(a,mcnt,mdsp)
  return
end subroutine own_gthr

subroutine own_diag(la,lb)
!     Complete the small results of the time advance (sourcee, diagscal,
!     diagimpd) on all ranks, for all surfaces (la,lb=1,lrors) or for
!     one (la=lb).
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use source_m
  use urf_m
  use param_m, only: dp
  integer :: la, lb
  integer :: i, ipass, j, k, ll, lr, m, npk
  real(dp) :: xj
  real(dp), allocatable, save :: pk(:,:)
  npk=ngen*(3*jx+33)+5
  if (.not.allocated(pk)) allocate(pk(npk,lrors))
  do ipass=1,2
    if (ipass == 2 .and. la < lb) call own_gthr(pk,npk)
    if (ipass == 2 .and. la == lb) call own_bcst(pk(1,la),npk,la)
    do ll=la,lb
      lr=lrindx(ll)
      if (ipass == 1 .and. &
        (ll < l1own .or. ll > l2own)) cycle
      m=0
      do k=1,ngen
        do j=1,jx
          call pack1(vflux(j,k,ll))
          call pack1(pwrrf(j,k,ll))
          call pack1(pwrrfs(j,k,ll))
        enddo
        do i=1,8
          call pack1(sgain(i,k,ll))
        enddo
        do i=-1,15
          call pack1(entr(k,i,ll))
        enddo
        call pack1(engain(k,ll))
        call pack1(ratio(k,lr))
        call pack1(sorpw_rf(k,lr))
        call pack1(sorpw_nbi(k,lr))
        call pack1(xlncur(k,ll))
        call pack1(eoe0(k,lr))
        call pack1(ucrit(k,ll))
        xj=dble(jxcrit(k,ll))
        call pack1(xj)
        jxcrit(k,ll)=nint(xj)
      enddo
      call pack1(xlncurt(ll))
      call pack1(srckotot(lr))
      call pack1(elecr(lr))
      call pack1(tauee(lr))
      call pack1(denfl(ll))
    enddo
  enddo
  return

contains
  subroutine pack1(v)
    real(dp) :: v
    m=m+1
    if (ipass == 1) then
      pk(m,ll)=v
    else
      v=pk(m,ll)
    endif
  end subroutine pack1
end subroutine own_diag

subroutine own_bcst(a,n1,ll)
!     Send a(n1), for surface ll, from the owner to all ranks.
  use mesh_m
  use surf_m
  use mpi_m
  use param_m, only: dp
  integer :: n1, ll
  real(dp) :: a(n1)
  call mpi_share_r(a,n1,iowner(ll))
  return
end subroutine own_bcst

subroutine own_swap(iway)
!     Plots and flux output are made by rank 0, one surface at a time.
!     iway=1: rank 0 gets the coefficients of surface l_ from the owner.
!             All ranks call this.
!     iway=2: rank 0 returns to the arrays for its own surfaces.
!     iway=3 and 4: the same for rdcb, rdcc, rdce, rdcf.
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use fpcoef_m
  use mpi_m
  use source_m
  use urf_m
  use param_m, only: dp
  integer :: iway
  real(dp), dimension(:,:,:,:), allocatable, save :: &
    q1,q2,q3,q4,q5,q6,q7,q8,q9,q10,r1,r2,r3,r4
  if (iowner(l_) == 0) return
  if (.not.lroot .and. (mod(iway,2) == 0 .or. .not.lown_)) return
  if (iway >= 3) then
    call swap(rdcb,r1)
    call swap(rdcc,r2)
    call swap(rdce,r3)
    call swap(rdcf,r4)
    return
  endif
  if (lkeepc) then     ! always, if fluxes are plotted or written
    call swap(cal,q1)
    call swap(cbl,q2)
    call swap(ccl,q3)
    call swap(cdl,q4)
    call swap(cel,q5)
    call swap(cfl,q6)
    call swap(di,q7)
    call swap(dj,q8)
    call swap(fxsp,q9)
  endif
  if (nso > 0) call swap(source,q10)
  return

contains
  subroutine swap(p,q)
    integer :: m1, m2, n1, n2, n3, nb
!     p: the array, q: keeps the storage which rank 0 has itself
    real(dp), dimension(:,:,:,:), allocatable :: p,q
    if (mod(iway,2) == 0) then
      call move_alloc(q,p)
      return
    endif
    m1=lbound(p,1)
    m2=lbound(p,2)
    n1=ubound(p,1)
    n2=ubound(p,2)
    n3=size(p,3)
    nb=size(p,1)*size(p,2)*n3
    if (lroot) then
      call move_alloc(p,q)
      allocate(p(m1:n1,m2:n2,n3,l_:l_))
      call mpi_recv_r(p,nb,iowner(l_),l_)
    else
      call mpi_send_r(p(m1,m2,1,l_),nb,0,l_)
    endif
  end subroutine swap
end subroutine own_swap

end module ownsurf_mod
