module urfpass_mod
!SF[2026-12-30] Damping of the rays and the RF diffusion coefficients urfb, urfc, in one pass.
!
! At each element the kernel (urfkern) gives the damping for power 1, as a sum with the
! weights of urfwgt. The power which arrives there is known, so the kernel times this
! power is added to the diffusion coefficients at the same time. The ray ends where
! 1.e-6 of its power is left.
!
! The rays of a rank are divided into batches, which the threads take one by one. Batches
! depend on the case only, and their sums are added in a fixed order, so the results do not
! depend on the number of threads. The rays of a batch advance together, lblock elements at
! a time: neighbours pass through the same surfaces, and find their data in the cache.
!
! A plan (type urfplan) has the elements is1 to is2 of each ray. If a ray gets further,
! another round follows, with a new plan from is2+1, and in the next call the first plan is
! extended. This happens in the first call, and later if the damping has become weaker.
  use param_m, only: dp, i8
  implicit none
  private
  public :: urfpass
  integer, parameter :: lblock = 8
  integer, parameter :: nfirst = 512       ! elements of each ray in the first round
  integer, parameter :: nbmin = 16, nbmax = 64, nelbatch = 18000   ! batches, their elements
  real(dp), parameter :: dbatch = .6d0     ! see share
  ! Sums of all batches, rows rlo to rhi, if there are several rounds or ranks
  real(dp), allocatable :: raw1(:,:,:,:), raw2(:,:,:,:)   ! (jx,iy,lrz,mrfn)
  integer, allocatable :: rlo(:,:,:), rhi(:,:,:)          ! (iy,lrz,mrfn)
  integer, parameter :: lcol = 8                          ! columns are done in blocks of lcol
  integer, allocatable :: jold1(:,:,:), jold2(:,:,:)      ! rows of urfb with values in a block

  type worksp                              ! work arrays for urfkern
    real(dp), allocatable :: c1(:), c2(:), ri(:), ks(:), ka(:), kb(:), kc(:)
    integer, allocatable :: ja(:), nj4(:)
  end type worksp

contains

subroutine urfpass(itype,nm,kopt,pfac,pray,sumb)
! Wave type itype, with nm modes: all harmonics, and all species if they share the rays.
! kopt=2: with the power in the ray file. Else the rays start with pfac times that power.
! pray(lr,1:3,mode): power to the species, collisional and linear damping (erg/s).
! sumb: sum of urfb, for the output.
  use input_m
  use mesh_m
  use mpi_m
  use surf_m
  use threads_m
  use timers_m
  use urf_m
  use urfel_m
  use urfwgt_mod, only: urfwgt
  integer, intent(in) :: itype, nm, kopt
  real(dp), intent(in) :: pfac
  real(dp), intent(out) :: pray(lrzmax,3,nm)
  real(dp), intent(inout) :: sumb
  integer :: ib, ir, is, k, krf, m, nround
  integer :: idone(nrayn), nel(nrayn)      ! elements of each ray, done and with power
  real(dp) :: pw(nrayn), p1(nrayn)         ! power at the next element, and at the first
  real(dp), allocatable :: pbat(:,:,:,:)
  logical :: ldamp, lend(nrayn), lraw, lscal(nrayn), lsecond
  type(urfplan), target :: extra
  type(urfplan), pointer :: pl

  krf=irfn(itype)
  if (.not.allocated(rlo)) then
    allocate(rlo(iy,lrz,mrfn),rhi(iy,lrz,mrfn))
    allocate(jold1((iy+lcol-1)/lcol,lrz,mrfn),source=jx+1)
    allocate(jold2((iy+lcol-1)/lcol,lrz,mrfn),source=0)
  endif
  pray=0.d0
  nel=0
  idone=0
  lend=.true.
  lscal=lrayscal(:,itype)
  do ir=1,nray(krf)
    if (nrayelt(ir,krf) < 1) cycle
    lend(ir)=mpi_worker(ir) /= mpirank
    if (kopt == 2) then
      nel(ir)=nrayelt(ir,krf)
      do is=2,nrayelt(ir,krf)
        if (delpwr(is,ir,krf) <= 1.d-6*delpwr(1,ir,krf)) then
          nel(ir)=is-1
          exit
        endif
      enddo
    else
      delpwr(1,ir,krf)=pfac*delpwr0(ir,krf)
      if (nrayelt(ir,krf) == 1) delpwr(1,ir,krf)=1.d-100
    endif
    pw(ir)=delpwr(1,ir,krf)
    p1(ir)=pw(ir)
  enddo
  lrayscal(:,itype)=.false.
  ldamp=n >= nondamp
  lsecond=n > 0 .and. urfdmp == "secondd"
  lraw=mpisize > 1
  nround=0
  do
    nround=nround+1
    pl => extra
    extra%nset=0
    if (nround == 1) pl => plans(itype)
    if (nround > 1 .or. pl%nset < 2) call urfplans(pl,itype,nm,kopt,lend,idone,nel)
    do k=1,ngen
      if (any(nrfspecies(krfn(krf:krf+nm-1)) == k)) &
        call urfwgt(k,pl%mlo(1,1,k),pl%mhi(1,1,k),lsecond,ldamp)
    enddo
    allocate(pbat(lrzmax,3,nm,pl%nb))
    !$omp parallel private(ib)
    call tmr_start(kt_urfpass)
    !$omp do schedule(dynamic,1)
    do ib=1,pl%nb
      call urfbatch(pl,ib,itype,nm,kopt,lsecond .and. ldamp,lscal,pw,p1,nel,lend, &
        pbat(1,1,1,ib))
    enddo
    !$omp end do nowait
    call threads_wait
    call tmr_stop(kt_urfpass)
    !$omp end parallel
    do ib=1,pl%nb
      pray=pray+pbat(:,:,:,ib)
    enddo
    deallocate(pbat)
    idone(pl%iry(1:pl%nq))=pl%is2(1:pl%nq)
    if (.not.all(lend)) lraw=.true.
    if (lraw) call urfadd(pl,krf,nm,nround == 1)
    if (all(lend)) exit
  enddo
  if (mpisize > 1) then
    call urfshare(itype,nm,kopt,nel,lscal)
    call urfshraw(krf,nm)
    call mpi_sum_r(pray,size(pray))
  endif
  call urfcoef(pl,krf,nm,lraw,sumb)
  if (allocated(raw1) .and. mpisize == 1) deallocate(raw1,raw2)
  ! For the next call: extend the plan if rays have become longer, or make a new one if the
  ! number of elements is no longer that of the batches
  pl => plans(itype)
  if (nround > 1) pl%nset=1
  is=sum(nel(pl%iry(1:pl%nq)))
  if (is < .7d0*pl%nel .or. is > 1.5d0*pl%nel) pl%nset=0
  call urfends(itype,nm,kopt,nel)
end subroutine urfpass

subroutine urfplans(pl,itype,nm,kopt,lend,idone,nel)
! Set a plan for the rays which have not ended: elements, batches, columns of each batch.
! With pl%nset=1 it is extended to more elements of the same rays, in the same batches.
  use input_m
  use mesh_m
  use surf_m
  use threads_m
  use timers_m
  use urf_m
  use urfel_m
  use urfelem_mod, only: urfelem
  type(urfplan), intent(inout) :: pl
  integer, intent(in) :: itype, nm, kopt, idone(nrayn), nel(nrayn)
  logical, intent(in) :: lend(nrayn)
  integer :: i, ib, iq, ir, k, krf, l, m, ns
  integer :: is0(nrayn)                    ! first element of each ray that is new
  integer(i8) :: nmem, npool(nbmax), nsum
  logical :: lnew
  krf=irfn(itype)
  lnew=pl%nset == 0
  if (lnew) then
    if (allocated(pl%iry)) deallocate(pl%iry,pl%is1,pl%is2,pl%iq1,pl%mlo,pl%mhi)
    allocate(pl%iry(nrayn),pl%is1(nrayn),pl%is2(nrayn),pl%iq1(nbmax+1))
    allocate(pl%mlo(iy,lrz,ngen),pl%mhi(iy,lrz,ngen))
    pl%nq=0
    do ir=1,nray(krf)
      if (lend(ir)) cycle
      pl%nq=pl%nq+1
      pl%iry(pl%nq)=ir
      pl%is1(pl%nq)=idone(ir)+1
      pl%is2(pl%nq)=idone(ir)
    enddo
  endif
  do iq=1,pl%nq
    ir=pl%iry(iq)
    is0(iq)=pl%is2(iq)+1
    if (kopt == 2) then
      ns=nel(ir)
    elseif (idone(ir) > 0) then
      ns=max(2*idone(ir),idone(ir)+nfirst/2)
    elseif (nrayelt0(ir,krf) > 0) then
      ns=nrayelt0(ir,krf)
      if (lnew .or. ns > pl%is2(iq)) ns=ns+max(64,ns/8)
    else
      ns=nfirst
    endif
    pl%is2(iq)=max(pl%is2(iq),min(ns,nrayelt(ir,krf)))
  enddo

  !$omp parallel private(iq)
  call tmr_start(kt_urfelem)
  !$omp do schedule(dynamic,1)
  do iq=1,pl%nq
    call urfelem(pl%iry(iq),itype,nm,pl%is2(iq))
  enddo
  !$omp end do nowait
  call threads_wait
  call tmr_stop(kt_urfelem)
  !$omp end parallel

  if (lnew) then
    pl%nel=0
    do iq=1,pl%nq
      pl%nel=pl%nel+pl%is2(iq)-pl%is1(iq)+1
    enddo
    pl%nb=max(1,min(pl%nq,max(nbmin,min(pl%nel/nelbatch,nbmax))))
  endif
  do
    if (lnew) then
      ! Batches, by the number of elements
      is0(1:pl%nq)=pl%is1(1:pl%nq)
      pl%iq1(1)=1
      nsum=0
      ib=1
      do iq=1,pl%nq
        nsum=nsum+pl%is2(iq)-pl%is1(iq)+1
        if (ib < pl%nb .and. nsum >= share(dble(ib)/pl%nb)*pl%nel) then
          ib=ib+1
          pl%iq1(ib)=iq+1
        endif
      enddo
      pl%iq1(ib+1:pl%nb+1)=pl%nq+1
      if (allocated(pl%jlo)) deallocate(pl%jlo,pl%jhi,pl%ioff)
      allocate(pl%jlo(iy,lrz,nm,pl%nb),pl%jhi(iy,lrz,nm,pl%nb),pl%ioff(iy,lrz,nm,pl%nb))
    endif
    !$omp parallel private(ib)
    call tmr_start(kt_urfelem)
    !$omp do schedule(dynamic,1)
    do ib=1,pl%nb
      call urfrows(pl,ib,itype,nm,lnew,is0,npool(ib))
    enddo
    !$omp end do nowait
    call threads_wait
    call tmr_stop(kt_urfelem)
    !$omp end parallel
    ! Fewer batches if they would take too much memory: 1 GB, or 4 times urfb and urfc
    nmem=max(128000000_i8,8_i8*iy*jx*lrz*nm)
    if (pl%nb == 1 .or. sum(npool(1:pl%nb)) <= nmem) exit
    lnew=.true.
    pl%nb=(pl%nb+1)/2
  enddo

  ! The arrays of the batches are all 0 here, since addcol leaves them so
  if (allocated(pl%pl)) then
    if (size(pl%pl) /= pl%nb) deallocate(pl%pl)
  endif
  if (.not.allocated(pl%pl)) allocate(pl%pl(pl%nb))
  !$omp parallel do private(ib) schedule(dynamic,1)
  do ib=1,pl%nb
    if (allocated(pl%pl(ib)%a1)) then
      if (size(pl%pl(ib)%a1) >= npool(ib)) cycle
      deallocate(pl%pl(ib)%a1,pl%pl(ib)%a2)
      npool(ib)=npool(ib)+npool(ib)/8
    endif
    allocate(pl%pl(ib)%a1(npool(ib)),source=0.d0)
    allocate(pl%pl(ib)%a2(merge(npool(ib),0_i8,size(wgt2,4) > 0)),source=0.d0)
  enddo
  !$omp end parallel do
  pl%mlo=jx+1
  pl%mhi=0
  do ib=1,pl%nb
    do m=1,nm
      k=nrfspecies(krfn(krf+m-1))
      do l=1,lrz
        do i=1,iy
          pl%mlo(i,l,k)=min(pl%mlo(i,l,k),pl%jlo(i,l,m,ib))
          pl%mhi(i,l,k)=max(pl%mhi(i,l,k),pl%jhi(i,l,m,ib))
        enddo
      enddo
    enddo
  enddo
  pl%nset=2
contains
  pure real(dp) function share(z)
    ! Part of the elements in the part z of the batches. The first batch has 1+dbatch times
    ! the mean, and the last one 1-dbatch, so that the threads end at nearly the same time.
    real(dp), intent(in) :: z
    share=z*(1.d0+dbatch*(1.d0-z))
  end function share
end subroutine urfplans

subroutine urfrows(pl,ib,itype,nm,lnew,is0,npool)
! Rows of each column which batch ib reaches, and their place in its arrays a1, a2.
! Without lnew they are known for the elements before is0.
  use input_m
  use mesh_m
  use urfel_m
  use urfkern_mod, only: kcols, krows
  type(urfplan), intent(inout) :: pl
  integer, intent(in) :: ib, itype, nm, is0(*)
  logical, intent(in) :: lnew
  integer(i8), intent(out) :: npool
  integer :: i, i1, i2, ic, iq, is, l, m, ja(ngeo), nj4(ngeo)
  real(dp) :: c1(jpu), c2(jpu), ri(jpu)
  if (lnew) then
    pl%jlo(:,:,:,ib)=jx+1
    pl%jhi(:,:,:,ib)=0
  endif
  do iq=pl%iq1(ib),pl%iq1(ib+1)-1
    do is=is0(iq),pl%is2(iq)
      do m=1,nm
        associate(e=>rel(pl%iry(iq),itype)%e(m,is))
        if (e%kind == 0) cycle
        i1=1
        i2=ncol0
        if (e%kind == 3) then
          call krows(3,ngeo,jpu,jx,e%wcn,e%r1,e%r2,rsxu,gamiu,geou(0,igcm,e%ll,e%l), &
            c1,c2,ri,ja,nj4,i1,i2)
        else
          call kcols(ncol0,jtsx,htsx,e%r1,e%r2,geou(0,igrcm,e%ll,e%l),ja,nj4)
        endif
        do i=i1,i2
          if (ja(i) > jx) cycle
          ic=e%i0+e%isg*i
          pl%jlo(ic,e%l,m,ib)=min(pl%jlo(ic,e%l,m,ib),ja(i))
          pl%jhi(ic,e%l,m,ib)=max(pl%jhi(ic,e%l,m,ib),ja(i)+4*nj4(i)-1)
        enddo
        end associate
      enddo
    enddo
  enddo
  npool=0
  do m=1,nm
    do l=1,lrz
      do i=1,iy
        pl%ioff(i,l,m,ib)=int(npool)-pl%jlo(i,l,m,ib)+1
        if (pl%jhi(i,l,m,ib) > 0) npool=npool+((pl%jhi(i,l,m,ib)-pl%jlo(i,l,m,ib)+8)/8)*8
      enddo
    enddo
  enddo
end subroutine urfrows

subroutine urfbatch(pl,ib,itype,nm,kopt,lcorr,lscal,pw,p1,nel,lend,pbat)
! Follow the rays of batch ib. lcorr: with the correction of urfcorr. lscal: rays for which
! scaleurf has reduced urfpwrc and urfpwrl in the last call.
  use input_m
  use mesh_m
  use timers_m
  use urf_m
  use urfel_m
  use urfelem_mod, only: elength
  type(urfplan), intent(inout) :: pl
  integer, intent(in) :: ib, itype, nm, kopt
  logical, intent(in) :: lcorr, lscal(nrayn)
  real(dp), intent(inout) :: pw(nrayn), p1(nrayn), pbat(lrzmax,3,nm)
  integer, intent(inout) :: nel(nrayn)
  logical, intent(inout) :: lend(nrayn)
  integer :: iq, iq1, iq2, ir, is, isb, krf, m, ns
  integer(i8) :: nvec(2)
  real(dp) :: p, pabs, pnext, scal
  type(worksp) :: w
  allocate(w%c1(jpu),w%c2(jpu),w%ri(jpu),w%ks(ngeo),w%ka(ngeo),w%kb(ngeo),w%kc(ngeo))
  allocate(w%ja(ngeo),w%nj4(ngeo))
  krf=irfn(itype)
  nvec=0
  pbat=0.d0
  iq1=pl%iq1(ib)
  iq2=pl%iq1(ib+1)-1
  do isb=minval(pl%is1(iq1:iq2)),maxval(pl%is2(iq1:iq2)),lblock
    do iq=iq1,iq2
      ir=pl%iry(iq)
      if (lend(ir)) cycle
      do is=max(isb,pl%is1(iq)),min(isb+lblock-1,pl%is2(iq))
        if (kopt == 2) pw(ir)=delpwr(is,ir,krf)
        pabs=0.d0
        do m=1,nm
          associate(e=>rel(ir,itype)%e(m,is))
          p=0.d0
          scal=1.d0
          if (e%kind > 0) call urfpoint(pl,ib,e,krf+m-1,m,lcorr,pw(ir),p,nvec,w)
          if (scaleurf == "enabled" .and. p+e%pc+e%pl > 1.d0) then
            ! See scaleurf in cqlinput_help. The kernel was added with the full power
            scal=1.d0/(p+e%pc+e%pl)
            if (e%kind > 0) call urfpoint(pl,ib,e,krf+m-1,m,.false.,pw(ir)*(scal-1.d0), &
              pnext,nvec,w)
            lrayscal(ir,itype)=.true.
          endif
          if (scal /= 1.d0 .or. lscal(ir)) then
            urfpwrc(is,ir,krf+m-1)=e%pc*scal
            urfpwrl(is,ir,krf+m-1)=e%pl*scal
          endif
          p=p*scal
          if (iurfcoll(krfn(krf+m-1)) == "damp_out" .and. e%kind > 0) &
            salphac(is,ir,krf+m-1)=p/elength(is,ir,krf)
          pabs=pabs+(p+e%pc*scal+e%pl*scal)
          pbat(e%lr,1,m)=pbat(e%lr,1,m)+pw(ir)*p
          pbat(e%lr,2,m)=pbat(e%lr,2,m)+pw(ir)*(e%pc*scal)
          pbat(e%lr,3,m)=pbat(e%lr,3,m)+pw(ir)*(e%pl*scal)
          end associate
        enddo
        pnext=pw(ir)*(1.d0-pabs)
        if (is == nrayelt(ir,krf) .or. (kopt == 2 .and. is == nel(ir)) .or. &
          (kopt /= 2 .and. pnext <= 1.d-6*p1(ir))) then
          nel(ir)=is
          lend(ir)=.true.
          if (lscal(ir)) then      ! beyond the end nothing is reduced
            ns=min(nrayset(ir,itype),rel(ir,itype)%n)
            do m=1,nm
              urfpwrc(is+1:ns,ir,krf+m-1)=rel(ir,itype)%e(m,is+1:ns)%pc
              urfpwrl(is+1:ns,ir,krf+m-1)=rel(ir,itype)%e(m,is+1:ns)%pl
            enddo
          endif
          exit
        endif
        if (kopt == 2) cycle
        pw(ir)=pnext
        delpwr(is+1,ir,krf)=pnext
      enddo
    enddo
  enddo
  call tmr_flops(kt_urfpass,4.d0*(19.d0*nvec(1)+28.d0*nvec(2)))
end subroutine urfbatch

subroutine urfpoint(pl,ib,e,krf,m,lcorr,pw,p,nvec,w)
! One element and mode: damping p for power 1, and the kernel times pw to batch ib.
  use input_m
  use mesh_m
  use urf_m
  use urfel_m
  use urfkern_mod, only: kcols, kern0, kernh, krows
  type(urfplan), intent(inout) :: pl
  type(relem), intent(in) :: e
  integer, intent(in) :: ib, krf, m
  logical, intent(in) :: lcorr
  real(dp), intent(in) :: pw
  real(dp), intent(out) :: p
  integer(i8), intent(inout) :: nvec(2)
  type(worksp), intent(inout) :: w
  integer :: i1, i2, k, l, ll
  logical :: lboth
  k=nrfspecies(krfn(krf))
  l=e%l
  ll=e%ll
  i1=1
  if (e%kind == 1) then
    call kern0(ncol0,jpu,jx,jtsx,htsx,xu,rsxu,e%r1,e%r2,geou(0,igcm,ll,l),geou(0,igrcm,ll,l), &
      geou(0,igrdq,ll,l),geou(0,igsn,ll,l),geou(0,igcz,ll,l),e%sk,e%a,e%br,e%bi, &
      tbes(0,1,krf),tbes(0,2,krf),e%i0,e%isg,wgt1(1,1,l,k),pw,pl%pl(ib)%a1, &
      pl%ioff(1,l,m,ib),p,nvec(1),i2,w%c1,w%c2,w%ks,w%ka,w%kb,w%kc,w%ja,w%nj4)
  else
    i2=ncol0
    if (e%kind == 2) then
      call kcols(ncol0,jtsx,htsx,e%r1,e%r2,geou(0,igrcm,ll,l),w%ja,w%nj4)
      do while (i2 > 1 .and. w%ja(i2) > jx)
        i2=i2-1
      enddo
    endif
    call krows(e%kind,ngeo,jpu,jx,e%wcn,e%r1,e%r2,rsxu,gamiu,geou(0,igcm,ll,l), &
      w%c1,w%c2,w%ri,w%ja,w%nj4,i1,i2)
    call kernh(ngeo,jpu,jx,xu,geou(0,igcm,ll,l),geou(0,igrdq,ll,l),geou(0,igsn,ll,l), &
      geou(0,igcz,ll,l),e%sk,e%a,e%br,e%bi,e%cr,e%ci,e%tau,tbes(0,1,krf),tbes(0,2,krf), &
      tbes(0,3,krf),e%i0,e%isg,wgt1(1,1,l,k),wgt2(1,1,l,k),pw,pl%pl(ib)%a1,pl%pl(ib)%a2, &
      pl%ioff(1,l,m,ib),p,nvec(2),i1,i2,w%c1,w%c2,w%ri,w%ja,w%nj4)
  endif
  if (.not.lcorr) return
  lboth=i1-1 <= itl_(l) .and. i2+1 >= itu_(l)
  if (e%kind == 3) then   ! or a resonance which ends in row jx-1
    if (.not.linside(jx) .and. linside(jx-1)) lboth=.true.
  endif
  if (lboth) p=p+urfcorr(e,krf,k)
contains
  logical function linside(j)
    integer, intent(in) :: j
    linside=w%c1(j) > w%c2(j) .and. w%c2(j) < 1.d0 .and. w%c1(j) > -1.d0
  end function linside
end subroutine urfpoint

real(dp) function urfcorr(e,krf,k)
! Correction for urfdmp="secondd" and a resonance with points on both sides of the trapped
! region. The flux at the trapped-passing boundary is shared by itl and itu, and wgtsecond
! counts each part of it at one of them. The older urfdamp2 counted all parts at each of the
! two that was in the range of the element, so twice if both were. See docs/handoff.md.
  use input_m
  use mesh_m
  use species_m
  use equil_m
  use urf_m
  use urfel_m
  use urfkern_mod, only: first_above
  type(relem), intent(in) :: e
  integer, intent(in) :: krf, k
  integer :: i, ib(3), ic, ix, j, jm, jmax, jmin, jp, l, ll, lo, lr, m, up
  integer, dimension(0:jx+1) :: i1, i2, m1, m2
  real(dp) :: col(0:jx,3), g12(0:jx), g3(0:jx), c1, c2, q, ri, s, t, u, w, zf
  l=e%l
  ll=e%ll
  lo=itl_(l)
  up=itu_(l)
  urfcorr=0.d0
  lr=e%lr
  ib=[lo-1,lo+1,up+1]
  col=0.d0
  i1=0
  i2=0
  jmin=jx+1
  jmax=0
  do j=2,jx
    q=-rsxu(j)
    if (e%kind == 3) q=q*(1.d0-e%wcn*gammi(j))
    c1=max(q*e%r1,q*e%r2)
    c2=min(q*e%r1,q*e%r2)
    if (c1 <= c2 .or. c2 >= 1.d0 .or. c1 <= -1.d0) cycle
    jmin=min(jmin,j)
    jmax=j
    i1(j)=first_above(c1,geou(1,igcm,ll,l),ngeo)
    i2(j)=first_above(c2,geou(1,igcm,ll,l),ngeo)
    do m=1,3
      i=e%isg*(ib(m)-e%i0)
      if (i < i2(j) .or. i > i1(j)) cycle
      w=anint((min(c1,geou(i,igcm,ll,l))-max(c2,geou(i-1,igcm,ll,l)))*geou(i,igrdq,ll,l))
      if (i == 1 .and. c1 > geou(1,igcm,ll,l) .and. c2 < geou(1,igcm,ll,l)) w=65535.d0
      ix=int(e%sk*geou(i,igsn,ll,l)*x(j)+1.d0)
      s=geou(i,igsn,ll,l)
      t=e%a*geou(i,igcz,ll,l)*tbes(ix,1,krf)+s*(e%br*tbes(ix,2,krf)+e%cr*tbes(ix,3,krf))
      u=s*(e%bi*tbes(ix,2,krf)+e%ci*tbes(ix,3,krf))
      ri=1.d0
      if (e%kind > 1) then
        ri=(1.d0-e%wcn*gammi(j-1))**2+(1.d0-e%wcn*gammi(j))**2
        if (j < jx) ri=3.d0/(ri+(1.d0-e%wcn*gammi(j+1))**2)
        if (j == jx) ri=2.d0/ri
      endif
      ic=ib(m)
      if (sinn(ic,l) /= 0.d0) col(j,m)=(t*t+u*u)*w*ri &
        *truncd(j)*gammi(j)*xcu(j)*vnorm3/dpsi(lr)*abs(coss(ic,l)) &
        *(e%tau*gammi(j)-sinn(ic,l)**2)/(x(j)*coss(ic,l)*sinn(ic,l))
      if (m == 2) col(j,m)=.5d0*col(j,m)   ! as in urfscale
    enddo
  enddo
  if (jmax == 0) return
  if (e%isg < 0) then
    m1=i2
    i2=iy+1-i1
    i1=iy+1-m1
  endif
  ! Range m2 to m1 of the coefficients at j+1/2, from that of rows j and j+1
  jm=max(jmin-1,1)
  jp=min(jmax+1,jx)
  m1=0
  m2=0
  do j=jm,min(jmax,jx-1)
    m2(j)=min(i2(j),i2(j+1))
    m1(j)=max(i1(j),i1(j+1))
  enddo
  m2(jm:jmax)=max(m2(jm:jmax)-1,1)
  m1(jm:jmax)=min(m1(jm:jmax)+1,iy)
  m2(jp)=m2(jmax)
  m1(jp)=m1(jmax)
  ! Fluxes at j+1/2 from the points around itl, and from itu+1
  g12=0.d0
  g3=0.d0
  do j=jm,jmax
    if (j < jx) then
      g12(j)=.5d0*(col(j,1)+col(j+1,1))*fluxb(j,1,l,k)+.5d0*(col(j,2)+col(j+1,2))*fluxb(j,2,l,k)
      g3(j)=.5d0*(col(j,3)+col(j+1,3))*fluxb(j,3,l,k)
    else
      g12(j)=col(j,1)*fluxb(j,1,l,k)+col(j,2)*fluxb(j,2,l,k)
      g3(j)=col(j,3)*fluxb(j,3,l,k)
    endif
  enddo
  zf=zmaxpsii(lr)*dvol(lr)*fmass(k)/vnorm2
  do j=jm,jp
    i=m2(j)
    ic=m1(j)
    if (j > jm) then
      i=min(i,m2(j-1))
      ic=max(ic,m1(j-1))
    endif
    if (j == jx .and. jmax == jx) i=1      ! the older urfmidv gave the last row no range
    if (i <= lo .and. ic >= up) then
      urfcorr=urfcorr+zf*tcsgm1(j)*(cynt2(up,l)*(g12(j)-g12(j-1))+cynt2(lo,l)*(g3(j)-g3(j-1)))
    endif
    ! wgtsecond has this part of the last row for all elements
    if (j == jx) urfcorr=urfcorr-zf*tcsgm1(j)*cynt2(lo,l)*(g3(j)-g3(j-1))
  enddo
end function urfcorr

subroutine addcol(pl,i,l,m,b,c,j1,j2)
! Add column i of all batches to b and c, in rows j1 to j2, and set it to 0 in the batches
  use input_m
  use urfel_m
  type(urfplan), intent(inout) :: pl
  integer, intent(in) :: i, l, m
  real(dp), intent(inout) :: b(jx), c(jx)
  integer, intent(out) :: j1, j2
  integer :: ib, j, ja, jb, mo
  j1=jx+1
  j2=0
  do ib=1,pl%nb
    jb=pl%jhi(i,l,m,ib)
    if (jb == 0) cycle
    ja=pl%jlo(i,l,m,ib)
    mo=pl%ioff(i,l,m,ib)
    associate(a1=>pl%pl(ib)%a1,a2=>pl%pl(ib)%a2)
    do j=ja,min(jb,jx)
      b(j)=b(j)+a1(mo+j)
    enddo
    a1(mo+ja:mo+jb)=0.d0
    if (size(a2) > 0) then
      do j=ja,min(jb,jx)
        c(j)=c(j)+a2(mo+j)
      enddo
      a2(mo+ja:mo+jb)=0.d0
    endif
    end associate
    j1=min(j1,ja)
    j2=max(j2,min(jb,jx))
  enddo
end subroutine addcol

subroutine urfadd(pl,krf,nm,lfirst)
! Add the batches of a plan to raw1, raw2. lfirst: the old content is not used.
  use input_m
  use mesh_m
  use threads_m
  use timers_m
  use urf_m
  use urfel_m
  type(urfplan), intent(inout) :: pl
  integer, intent(in) :: krf, nm
  logical, intent(in) :: lfirst
  integer :: i, j1, j2, l, m, mk
  real(dp) :: b(jx), c(jx)
  if (.not.allocated(raw1)) &
    allocate(raw1(jx,iy,lrz,mrfn),raw2(jx,iy,lrz,merge(mrfn,0,size(wgt2,4) > 0)))
  !$omp parallel private(b,c,i,j1,j2,l,m,mk)
  call tmr_start(kt_urfsum)
  !$omp do schedule(dynamic,1) collapse(2)
  do m=1,nm
    do l=1,lrz
      mk=krf+m-1
      do i=1,iy
        if (lfirst) then
          rlo(i,l,mk)=jx+1
          rhi(i,l,mk)=0
        endif
        b=0.d0
        c=0.d0
        call addcol(pl,i,l,m,b,c,j1,j2)
        if (j2 == 0) cycle
        call rawrows(i,l,mk,j1,j2)
        raw1(j1:j2,i,l,mk)=raw1(j1:j2,i,l,mk)+b(j1:j2)
        if (size(raw2,4) > 0) raw2(j1:j2,i,l,mk)=raw2(j1:j2,i,l,mk)+c(j1:j2)
      enddo
    enddo
  enddo
  !$omp end do nowait
  call threads_wait
  call tmr_stop(kt_urfsum)
  !$omp end parallel
end subroutine urfadd

subroutine rawrows(i,l,mk,j1,j2)
! Extend a column of raw1, raw2 to rows j1 to j2, with 0 in the new ones
  integer, intent(in) :: i, l, mk, j1, j2
  integer :: ja, jb
  ja=rlo(i,l,mk)
  jb=rhi(i,l,mk)
  if (jb == 0) then
    ja=j2+1
    jb=j2
  endif
  raw1(j1:ja-1,i,l,mk)=0.d0
  raw1(jb+1:j2,i,l,mk)=0.d0
  if (size(raw2,4) > 0) then
    raw2(j1:ja-1,i,l,mk)=0.d0
    raw2(jb+1:j2,i,l,mk)=0.d0
  endif
  rlo(i,l,mk)=min(ja,j1)
  rhi(i,l,mk)=max(jb,j2)
end subroutine rawrows

subroutine urfcoef(pl,krf,nm,lraw,sumb)
! urfb and urfc from the sums of all rays: from raw1, raw2 if lraw, else directly from the
! batches of the one plan. e and f follow from b and c, so they are not stored.
  use input_m
  use mesh_m
  use surf_m
  use tdnflxs_mod, only: tdnflxs
  use threads_m
  use timers_m
  use urf_m
  use urfel_m
  type(urfplan), intent(inout) :: pl
  integer, intent(in) :: krf, nm
  logical, intent(in) :: lraw
  real(dp), intent(inout) :: sumb
  integer :: l, m
  real(dp) :: suml(lrz,nm)
  !$omp parallel private(l,m)
  call tmr_start(kt_urfsum)
  !$omp do schedule(dynamic,1) collapse(2)
  do m=1,nm
    do l=1,lrz
      call tdnflxs(lmdpln(l))
      call coefsurf(pl,l,m,krf+m-1,lraw,suml(l,m))
    enddo
  enddo
  !$omp end do nowait
  call threads_wait
  call tmr_stop(kt_urfsum)
  !$omp end parallel
  sumb=sumb+sum(suml)
end subroutine urfcoef

subroutine coefsurf(pl,l,m,mk,lraw,sumb)
! urfcoef for one surface and mode. Symmetric about pi/2 in the trapped region. Most of
! the mesh has no waves, so only rows with values are done, now or after the last call.
  use input_m
  use mesh_m
  use surf_m
  use urf_m
  use urfel_m
  use urfwgt_mod, only: urfscale
  type(urfplan), intent(inout) :: pl
  integer, intent(in) :: l, m, mk
  logical, intent(in) :: lraw
  real(dp), intent(out) :: sumb
  integer :: i, i1, i2, ii, iq, j, ja, jb, j1(iy), j2(iy), k1(iy), k2(iy)
  real(dp) :: b(jx,iy), c(jx,iy), e, s, s2, t, fj(jx)
  fj(:)=truncd(1:jx)*gammi(1:jx)*xcu(1:jx)/vnorm4
  ! Rows j1 to j2 of each column. The trapped region has those of both sides.
  if (lraw) then
    j1(:)=rlo(:,l,mk)
    j2(:)=rhi(:,l,mk)
  else
    j1(:)=minval(pl%jlo(:,l,m,:),2)
    j2(:)=min(maxval(pl%jhi(:,l,m,:),2),jx)
  endif
  do i=itl,iy/2
    ii=iy+1-i
    j1(i)=min(j1(i),j1(ii))
    j2(i)=max(j2(i),j2(ii))
    j1(ii)=j1(i)
    j2(ii)=j2(i)
  enddo
  do iq=1,(iy+lcol-1)/lcol
    i1=(iq-1)*lcol+1
    i2=min(iq*lcol,iy)
    ja=minval(j1(i1:i2))
    jb=maxval(j2(i1:i2))
    ! All columns of a block are written in the same rows, with those that must be set to 0
    k1(i1:i2)=min(ja,jold1(iq,l,mk))
    k2(i1:i2)=max(jb,jold2(iq,l,mk))
    jold1(iq,l,mk)=ja
    jold2(iq,l,mk)=jb
  enddo
  do i=1,iy
    b(k1(i):k2(i),i)=0.d0
    c(k1(i):k2(i),i)=0.d0
    if (lraw) then
      ja=rlo(i,l,mk)
      jb=rhi(i,l,mk)
      if (jb == 0) cycle
      b(ja:jb,i)=raw1(ja:jb,i,l,mk)
      if (size(raw2,4) > 0) c(ja:jb,i)=raw2(ja:jb,i,l,mk)
    else
      call addcol(pl,i,l,m,b(1,i),c(1,i),ja,jb)
      if (jb == 0) cycle
    endif
    call urfscale(i,s,e)
    s2=sinn(i,l_)**2
    do j=max(ja,2),jb
      c(j,i)=s*e*fj(j)/x(j)*(c(j,i)*gammi(j)-s2*b(j,i))
      b(j,i)=s*fj(j)*b(j,i)
    enddo
  enddo
  do i=itl,iy/2
    ii=iy+1-i
    do j=j1(i),j2(i)
      t=b(j,i)+b(j,ii)
      b(j,i)=t
      b(j,ii)=t
      t=c(j,i)-c(j,ii)
      c(j,i)=t
      c(j,ii)=-t
    enddo
  enddo
  if (mod(iy,2) == 1) then
    i=iy/2+1
    b(j1(i):j2(i),i)=2.d0*b(j1(i):j2(i),i)
    c(j1(i):j2(i),i)=0.d0
  endif
  sumb=0.d0
  do i1=1,iy,lcol
    do j=k1(i1),k2(i1)
      do i=i1,min(i1+lcol-1,iy)
        urfb(i,j,l,mk)=b(j,i)
        urfc(i,j,l,mk)=c(j,i)
        sumb=sumb+b(j,i)
      enddo
    enddo
  enddo
end subroutine coefsurf

subroutine urfends(itype,nm,kopt,nel)
! The last elements of the rays, and the power of all modes
  use input_m
  use urf_m
  use urfel_m
  integer, intent(in) :: itype, nm, kopt, nel(nrayn)
  integer :: ir, krf, m, ns
  krf=irfn(itype)
  do ir=1,nray(krf)
    ns=nel(ir)
    if (ns == 0) cycle
    nrayelt0(ir,krf:krf+nm-1)=ns
    if (ns < nrayelt(ir,krf) .and. istarts(ir,krf) == 1) istarts(ir,krf)=-1
    do m=0,nm-1
      if (iurfcoll(krfn(krf+m)) == "damp_out") salphac(ns+1:nrayelt(ir,krf),ir,krf+m)=0.d0
    enddo
    if (kopt == 2) cycle
    delpwr(ns+1:nrayset(ir,itype),ir,krf)=1.d-100
    do m=1,nm-1
      delpwr(1:max(ns,nrayset(ir,itype)),ir,krf+m)=delpwr(1:max(ns,nrayset(ir,itype)),ir,krf)
    enddo
    nrayset(ir,itype)=ns
  enddo
end subroutine urfends

subroutine urfshare(itype,nm,kopt,nel,lscal)
! Every rank gets the results of the rays of the others. lscal: rays for which urfpwrc and
! urfpwrl may have changed in the last call.
  use input_m
  use mpi_m
  use urf_m
  use urfel_m
  integer, intent(in) :: itype, nm, kopt
  integer, intent(inout) :: nel(nrayn)
  logical, intent(in) :: lscal(nrayn)
  integer :: ipass, ir, krf, m, mk, n1, np, nr
  real(dp) :: rays(nrayn,2)
  real(dp), allocatable :: buf(:)
  krf=irfn(itype)
  nr=nray(krf)
  rays=0.d0
  do ir=1,nr
    if (mpi_worker(ir) /= mpirank) cycle
    rays(ir,1)=nel(ir)
    if (lscal(ir) .or. lrayscal(ir,itype)) rays(ir,2)=1.d0
  enddo
  call mpi_sum_r(rays,size(rays))
  nel(1:nr)=nint(rays(1:nr,1))
  ! First count, then collect, then distribute
  allocate(buf(0))
  do ipass=1,3
    np=0
    do ir=1,nr
      n1=nel(ir)
      if (kopt /= 2) call part(delpwr(1,ir,krf),n1)
      do m=1,nm
        mk=krf+m-1
        if (iurfcoll(krfn(mk)) == "damp_out") call part(salphac(1,ir,mk),n1)
        if (rays(ir,2) == 0.d0) cycle
        call part(urfpwrc(1,ir,mk),nrayelt(ir,mk))
        call part(urfpwrl(1,ir,mk),nrayelt(ir,mk))
      enddo
    enddo
    if (ipass == 1) then
      deallocate(buf)
      allocate(buf(np),source=0.d0)
    elseif (ipass == 2) then
      call mpi_sum_r(buf,np)
    endif
  enddo
contains
  subroutine part(a,ns)
    integer, intent(in) :: ns
    real(dp), intent(inout) :: a(ns)
    if (ipass == 2 .and. mpi_worker(ir) == mpirank) buf(np+1:np+ns)=a
    if (ipass == 3) a=buf(np+1:np+ns)
    np=np+ns
  end subroutine part
end subroutine urfshare

subroutine urfshraw(krf,nm)
! Sums over all ranks of raw1 and raw2, for the rows which any rank has
  use input_m
  use mesh_m
  use mpi_m
  use urf_m
  use urfel_m
  integer, intent(in) :: krf, nm
  integer :: i, ipass, ir, j1, j2, l, mk, np
  logical :: l2
  real(dp), allocatable :: rows(:,:,:,:,:), buf(:)
  allocate(rows(2,iy,lrz,nm,0:mpisize-1),source=0.d0)
  rows(1,:,:,:,mpirank)=rlo(:,:,krf:krf+nm-1)
  rows(2,:,:,:,mpirank)=rhi(:,:,krf:krf+nm-1)
  call mpi_sum_r(rows,size(rows))
  l2=size(wgt2,4) > 0
  allocate(buf(0))
  do ipass=1,3
    np=0
    do mk=krf,krf+nm-1
      do l=1,lrz
        do i=1,iy
          j1=nint(minval(rows(1,i,l,mk-krf+1,:)))
          j2=nint(maxval(rows(2,i,l,mk-krf+1,:)))
          if (j2 == 0) cycle
          ir=j2-j1+1
          if (ipass == 2) then
            call rawrows(i,l,mk,j1,j2)
            buf(np+1:np+ir)=raw1(j1:j2,i,l,mk)
            if (l2) buf(np+ir+1:np+2*ir)=raw2(j1:j2,i,l,mk)
          elseif (ipass == 3) then
            raw1(j1:j2,i,l,mk)=buf(np+1:np+ir)
            if (l2) raw2(j1:j2,i,l,mk)=buf(np+ir+1:np+2*ir)
          endif
          np=np+merge(2,1,l2)*ir
        enddo
      enddo
    enddo
    if (ipass == 1) then
      deallocate(buf)
      allocate(buf(np))
    elseif (ipass == 2) then
      call mpi_sum_r(buf,np)
    endif
  enddo
end subroutine urfshraw

end module urfpass_mod
