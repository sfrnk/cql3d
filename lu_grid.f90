!     Sparse LU for the velocity-space equations, made for their grid. For
!     lu_method="grid", see lusp.f90. It needs only dgemm of the BLAS.
!     !SF[2026-12-28]
!
!     Multifrontal method: the grid is cut in two again and again (nested
!     dissection), and the unknowns on the cuts are eliminated last. Each
!     cut, and each small rest, is a front: a full matrix with its unknowns
!     (pivots) and those later ones they are coupled to (border). After
!     elimination of the pivots, the border part is added to the front of
!     the next cut (parent).
!     Only the order comes from the grid. The structure is taken from the
!     matrix, so other couplings are allowed, but take more time if they
!     join distant points.
!
!     Pivots stay on the diagonal unless they are very small. The tail of f
!     is many decades below the maximum. Row exchanges for the largest
!     pivot mix equations of different size, and f in the tail was then
!     wrong in all digits (regression test 5).
!
module lu_grid_mod
  use input_m, only: jx
  use mesh_m, only: itl_, iy_
  use param_m, only: dp, i8
  use timers_m
  implicit none
  private
  public :: lgrfac, lgrini, lgrsol

  integer, parameter :: nleaf=24   ! unknowns of a rest that is not cut
  integer, parameter :: nsmall=24  ! pivots: up to this many without blocks
  integer, parameter :: ngemm=48   ! smallest matrix for dgemm of the library,
                                   ! which takes a global lock in every call
  real(dp), parameter :: pivexc=1.d-6   ! exchange rows below this fraction of
  real(dp), parameter :: pivmin=1.d-10  ! the column, and give up below this one

  type lgrnum                      ! a factorization
    integer :: n=0, nf=0           ! unknowns, fronts
    integer :: nmax=0              ! size of the largest front
    integer(i8) :: nu=0, nl=0, nst=0    ! size of u, l, and of the stack
    real(dp) :: flop=0.d0
    logical :: lready=.false.      ! there are factors
    logical :: lforw=.false.       ! y is the right-hand side after elimination
    integer, allocatable :: ia(:), ja(:)     ! pattern of the matrix
    integer, allocatable :: iord(:), ipos(:) ! unknown at a place, place of an unknown
    integer, allocatable :: np(:), nb(:)     ! fronts: number of pivots, border
    integer, allocatable :: ip(:), ib(:)     ! where they start (-1)
    integer, allocatable :: ipar(:)          ! parent
    integer, allocatable :: ibd(:)           ! places of the border unknowns
    integer, allocatable :: iloc(:)          ! the same, counted in the parent front
    integer, allocatable :: iz(:), kz(:), lz(:) ! matrix elements by front: number
                                                ! in the matrix, place in the front
    integer, allocatable :: ipv(:)           ! row exchanges in a front
    real(dp), allocatable :: u(:), l(:), y(:)
  end type
  type(lgrnum), allocatable, target :: gnum(:)

  real(dp), allocatable :: front(:), stack(:)
  !$omp threadprivate(front,stack)

contains

subroutine lgrini(nnum)
!     Up to nnum factorizations at a time.
  integer :: nnum
  if (.not.allocated(gnum)) allocate(gnum(nnum))
end subroutine lgrini

subroutine lgrfac(key,knum,n,iap,ja,aa,flop,info,rhs)
!     Arguments: see luspfac.
  integer :: key, knum, n, iap(n+1), ja(*), info
  real(dp) :: aa(*), flop
  real(dp), optional :: rhs(n)
  type(lgrnum), pointer :: p
  p => gnum(knum)
  if (.not.samepat(p,n,iap,ja)) then
    call tmr_start(kt_lusymb)
    call lgrorder(p,key,n)
    call lgrsymb(p,n,iap,ja)
    call tmr_stop(kt_lusymb)
  endif
  p%lforw=present(rhs)
  if (p%lforw) then
    call lgrnumf(p,aa,1,rhs,info)
  else
    call lgrnumf(p,aa,0,aa,info)
  endif
  p%lready=info == 0
  flop=p%flop
end subroutine lgrfac

subroutine lgrsol(knum,n,rhs,flop,info)
!     Arguments: see luspsol. With p%lforw, rhs is the one given to lgrfac.
  integer :: knum, n, info
  real(dp) :: rhs(n), flop
  type(lgrnum), pointer :: p
  p => gnum(knum)
  info=-1
  if (.not.p%lready) return
  if (.not.p%lforw) call lgrforw(p,rhs)
  call lgrback(p,rhs)
  if (p%lforw) p%lready=.false.  ! l was not kept
  flop=2.d0*p%nu
  if (.not.p%lforw) flop=flop+2.d0*p%nl
  info=0
end subroutine lgrsol

logical function samepat(p,n,iap,ja)
!     Is the structure in p for this pattern of nonzeros?
  type(lgrnum) :: p
  integer :: n, iap(n+1), ja(*)
  integer :: i, ndiff
  samepat=.false.
  if (p%n /= n) return
  if (p%ia(n+1) /= iap(n+1)) return
  ndiff=0
  !$omp simd reduction(+:ndiff)
  do i=1,n
    ndiff=ndiff+merge(0,1,p%ia(i) == iap(i))
  enddo
  !$omp simd reduction(+:ndiff)
  do i=1,iap(n+1)
    ndiff=ndiff+merge(0,1,p%ja(i) == ja(i))
  enddo
  samepat=ndiff == 0
end function samepat

!.......................................................................
!     Order of elimination
!.......................................................................

subroutine lgrorder(p,key,n)
!     The unknowns are numbered as in impavnc0. For each speed these are
!     the pitch angles in one of the orders
!     (1) iyh,...,itl+1, itl, itl-1,itu+1, itl-2,itu+2, ...
!     (2) iyh,iyh+1, iyh-1,iyh+2, ...    symtrap="disabled"
!     (3) itu, itl-1,itu+1, itl-2,itu+2, ...   passing region (nadjoint=1)
!     The grid has three arms, which meet at itl and itu: trapped points,
!     and passing ones at both sides. The equations of itl and itu are
!     linked by the boundary condition, and must be in the same front.
!     The last point of j=1 (v=0) is coupled to all others at j=1,2.
  type(lgrnum) :: p
  integer :: key, n
  integer :: ilo, itr, iup, iya, iyhalf, mt, nn, nth
  logical :: lboth
  integer, allocatable :: ntmp(:)
  nth=n/jx
  iya=iy_(key)
  iyhalf=iya/2
  ilo=itl_(key)
  iup=iya+1-ilo
  lboth=nth == iya                       ! order (2): both itl and itu
  mt=0
  if (nth == iyhalf+ilo-1) mt=iyhalf-ilo ! order (1)
  itr=ilo+mt                             ! last trapped point
  if (lboth) itr=iup-1
  p%n=n
  p%nf=0
  p%lready=.false.
  if (allocated(p%iord)) deallocate(p%iord,p%np,p%ip)
  allocate(p%iord(n),p%np(n),p%ip(n))
  nn=0
  call cutall(1,jx,.true.)
  if (nn /= n) error stop 'lgrorder: number of unknowns'
  allocate(ntmp(p%nf))
  ntmp=p%np(1:p%nf)
  call move_alloc(ntmp,p%np)
  allocate(ntmp(p%nf))
  ntmp=p%ip(1:p%nf)
  call move_alloc(ntmp,p%ip)
contains

  subroutine put(i,j)
!     The next unknown is the one of pitch angle i and speed j
    integer :: i, j, k
    if (lboth) then
      k=2*(i-iyhalf)
      if (i <= iyhalf) k=1-k
    elseif (i < ilo) then
      k=mt+2*(ilo-i)
    elseif (i > iup) then
      k=mt+2*(i-iup)+1
    else
      k=mt+1+ilo-i
    endif
    if (k == nth .and. j == 1) return    ! v=0 is the last of all
    nn=nn+1
    p%iord(nn)=k+(j-1)*nth
  end subroutine put

  subroutine endfront(n0)
!     All unknowns after n0 are a front
    integer :: n0
    if (nn == n0) return
    p%nf=p%nf+1
    p%np(p%nf)=nn-n0
    p%ip(p%nf)=n0
  end subroutine endfront

  recursive subroutine cutall(j1,j2,ltop)
!     All pitch angles, for speeds j1 to j2
    integer :: j1, j2
    logical :: ltop
    integer :: i, j, n0
    if (j2-j1+1 >= max(nth,3)) then
      j=(j1+j2)/2
      call cutall(j1,j-1,.false.)
      call cutall(j+1,j2,.false.)
      n0=nn
      do i=1,itr
        call put(i,j)
      enddo
      if (lboth) call put(iup,j)
      do i=iup+1,iya
        call put(i,j)
      enddo
    else
      call cutarm(ilo+1,itr,j1,j2)
      call cutarm(1,ilo-1,j1,j2)
      call cutarm(iup+1,iya,j1,j2)
      n0=nn
      do j=j1,j2
        call put(ilo,j)
        if (lboth) call put(iup,j)
      enddo
    endif
    if (ltop) then
      nn=nn+1
      p%iord(nn)=nth
    endif
    call endfront(n0)
  end subroutine cutall

  recursive subroutine cutarm(i1,i2,j1,j2)
!     Pitch angles i1 to i2 of one arm, for speeds j1 to j2
    integer :: i1, i2, j1, j2
    integer :: i, j, n0
    if (i2 < i1 .or. j2 < j1) return
    if ((i2-i1+1)*(j2-j1+1) <= nleaf) then
      n0=nn
      do j=j1,j2
        do i=i1,i2
          call put(i,j)
        enddo
      enddo
    elseif (j2-j1 >= i2-i1) then
      j=(j1+j2)/2
      call cutarm(i1,i2,j1,j-1)
      call cutarm(i1,i2,j+1,j2)
      n0=nn
      do i=i1,i2
        call put(i,j)
      enddo
    else
      i=(i1+i2)/2
      call cutarm(i1,i-1,j1,j2)
      call cutarm(i+1,i2,j1,j2)
      n0=nn
      do j=j1,j2
        call put(i,j)
      enddo
    endif
    call endfront(n0)
  end subroutine cutarm

end subroutine lgrorder

!.......................................................................
!     Structure of the fronts
!.......................................................................

subroutine lgrsymb(p,n,iap,ja)
  type(lgrnum) :: p
  integer :: n, iap(n+1), ja(*)
  integer :: i, kf, ir, k, kc, ld, m, nb, nf, np, npb, nz, q
  integer(i8) :: ist
  integer, allocatable :: ifr(:), inext(:), ihead(:), irow(:), itmp(:), mark(:)
  nf=p%nf
  nz=iap(n+1)
  if (allocated(p%ia)) deallocate(p%ia,p%ja,p%ipos,p%nb,p%ib,p%ipar,p%iz, &
    p%kz,p%lz,p%ipv)
  allocate(p%ia(n+1),p%ja(nz),p%ipos(n),p%nb(nf),p%ib(nf+1),p%ipar(nf), &
    p%iz(nf+1),p%kz(nz),p%lz(nz),p%ipv(n))
  allocate(ifr(n),ihead(nf),inext(nf),irow(nz),mark(n))
  if (.not.allocated(p%ibd)) allocate(p%ibd(10*n))
  p%ia=iap
  p%ja=ja(1:nz)
  do i=1,n
    p%ipos(p%iord(i))=i
  enddo
  do kf=1,nf
    ifr(p%ip(kf)+1:p%ip(kf)+p%np(kf))=kf
  enddo

!     Sort the matrix elements by front: the one of the unknown which is
!     eliminated first
  ihead=0
  do i=1,n
    do k=iap(i)+1,iap(i+1)
      kf=ifr(min(p%ipos(i),p%ipos(ja(k)+1)))
      irow(k)=kf
      ihead(kf)=ihead(kf)+1
    enddo
  enddo
  p%iz(1)=0
  do kf=1,nf
    p%iz(kf+1)=p%iz(kf)+ihead(kf)
    ihead(kf)=p%iz(kf)
  enddo
  do i=1,n
    do k=iap(i)+1,iap(i+1)
      kf=irow(k)
      ihead(kf)=ihead(kf)+1
      p%kz(ihead(kf))=k
      irow(k)=i
    enddo
  enddo

!     Borders: from the matrix, and from the borders of the children
!     (ihead: last child, inext: the one before)
  mark=0
  ihead=0
  inext=0
  p%ib(1)=0
  p%nmax=0
  p%nu=0
  p%nl=0
  p%nst=0
  p%flop=0.d0
  ist=0
  do kf=1,nf
    np=p%np(kf)
    npb=p%ip(kf)+np
    m=p%ib(kf)
    if (m+n-npb > size(p%ibd)) then
      allocate(itmp(size(p%ibd)*3/2+n))
      itmp(1:m)=p%ibd(1:m)
      call move_alloc(itmp,p%ibd)
    endif
    nb=0
    do q=p%iz(kf)+1,p%iz(kf+1)
      k=p%kz(q)
      call addborder(p%ipos(irow(k)))
      call addborder(p%ipos(ja(k)+1))
    enddo
    kc=ihead(kf)
    do while (kc /= 0)
      do q=p%ib(kc)+1,p%ib(kc+1)
        call addborder(p%ibd(q))
      enddo
      ist=ist-int(p%nb(kc),i8)*(p%nb(kc)+1)
      kc=inext(kc)
    enddo
    call sortint(p%ibd(m+1),nb)
    p%nb(kf)=nb
    p%ib(kf+1)=m+nb
    p%ipar(kf)=0
    if (nb > 0) then
      ir=ifr(p%ibd(m+1))
      p%ipar(kf)=ir
      inext(kf)=ihead(ir)
      ihead(ir)=kf
    endif
    p%nmax=max(p%nmax,np+nb)
    p%nu=p%nu+int(np,i8)*(np+nb)
    p%nl=p%nl+int(np,i8)*nb
    ist=ist+int(nb,i8)*(nb+1)
    p%nst=max(p%nst,ist)
    p%flop=p%flop+2.d0*np*(dble(np)**2/3.d0+dble(np)*nb+dble(nb)**2)
  enddo

!     Places of borders in the parent front, and of the matrix elements
  if (allocated(p%iloc)) deallocate(p%iloc)
  allocate(p%iloc(p%ib(nf+1)))
  do kf=1,nf
    np=p%np(kf)
    ld=lead(np+p%nb(kf))
    do i=1,np
      mark(p%ip(kf)+i)=i
    enddo
    do i=1,p%nb(kf)
      mark(p%ibd(p%ib(kf)+i))=np+i
    enddo
    kc=ihead(kf)
    do while (kc /= 0)
      do q=p%ib(kc)+1,p%ib(kc+1)
        p%iloc(q)=mark(p%ibd(q))
      enddo
      kc=inext(kc)
    enddo
    do q=p%iz(kf)+1,p%iz(kf+1)
      k=p%kz(q)
      p%lz(q)=mark(p%ipos(irow(k)))+(mark(p%ipos(ja(k)+1))-1)*ld
    enddo
  enddo

contains

  subroutine addborder(i)
    integer :: i
    if (i > npb .and. mark(i) /= kf) then
      mark(i)=kf
      nb=nb+1
      p%ibd(m+nb)=i
    endif
  end subroutine addborder

end subroutine lgrsymb

integer function lead(n)
!     First dimension of a front with n rows: a multiple of 4
  integer :: n
  lead=(n+3)/4*4
end function lead

subroutine sortint(ia,n)
  integer :: n, ia(n)
  integer :: i, igap, it, j
  igap=1
  do while (igap < n/3)
    igap=3*igap+1
  enddo
  do while (igap >= 1)
    do i=igap+1,n
      it=ia(i)
      j=i-igap
      do while (j >= 1)
        if (ia(j) <= it) exit
        ia(j+igap)=ia(j)
        j=j-igap
      enddo
      ia(j+igap)=it
    enddo
    igap=igap/3
  enddo
end subroutine sortint

!.......................................................................
!     Factorization
!.......................................................................

subroutine lgrnumf(p,aa,nr,rhs,info)
!     nr=1: eliminate in rhs too, with the result in p%y, and do not keep l.
  type(lgrnum) :: p
  integer :: nr, info
  real(dp) :: aa(*), rhs(*)
  integer :: kf, ld, mc, nb, nexc, np, np0
  integer(i8) :: iu, il, ist
  integer, allocatable :: ihead(:), inext(:)
  integer(i8), allocatable :: istk(:)

  if (allocated(front)) then
    if (size(front) < lead(p%nmax)*(p%nmax+1)) deallocate(front)
  endif
  if (.not.allocated(front)) allocate(front(lead(p%nmax)*(p%nmax+1)))
  if (allocated(stack)) then
    if (size(stack,kind=i8) < p%nst) deallocate(stack)
  endif
  if (.not.allocated(stack)) allocate(stack(p%nst))
  if (allocated(p%u)) then
    if (size(p%u,kind=i8) < p%nu .or. size(p%y) < p%n) deallocate(p%u,p%y)
  endif
  if (.not.allocated(p%u)) allocate(p%u(p%nu),p%y(p%n))
  if (nr == 0) then
    if (allocated(p%l)) then
      if (size(p%l,kind=i8) < p%nl) deallocate(p%l)
    endif
    if (.not.allocated(p%l)) allocate(p%l(p%nl))
  endif

  allocate(ihead(p%nf),inext(p%nf),istk(p%nf))
  ihead=0
  info=0
  iu=0
  il=0
  ist=0
  do kf=1,p%nf
    np=p%np(kf)
    nb=p%nb(kf)
    np0=p%ip(kf)
    ld=lead(np+nb)
    mc=np+nb+nr
    call getfront(front)
    if (np <= nsmall) then
      call elim4(ld,np,np,mc,front,ld,p%ipv(np0+1),nexc,info)
      if (info /= 0) return
    else
      call elimrec(ld,np,np,front,ld,p%ipv(np0+1),nexc,info)
      if (info /= 0) return
      if (mc > np) then
        if (nexc > 0) call exchange(np,p%ipv(np0+1),mc-np,front(1+ld*np),ld)
        call solvel(np,mc-np,front,ld,front(1+ld*np),ld)
        call submul(ld-np,mc-np,np,front(1+np),ld,front(1+ld*np),ld, &
          front(1+np+ld*np),ld)
      endif
    endif
    call putfront(front)
  enddo

contains

  subroutine getfront(a)
!     Matrix elements, and what the children left on the stack
    real(dp) :: a(ld,mc)
    integer :: i, i1, i2, idif, j, jp, kc, m, m0
    integer(i8) :: is
    a=0.d0
    if (nr == 1) then
      do i=1,np
        a(i,mc)=rhs(p%iord(np0+i))
      enddo
    endif
    call getmat(a)
    kc=ihead(kf)
    do while (kc /= 0)
      m=p%nb(kc)
      m0=p%ib(kc)
      is=istk(kc)
      i1=1
      do while (i1 <= m)   ! rows i1 to i2 are neighbors in the parent too
        i2=i1
        do while (i2 < m)
          if (p%iloc(m0+i2+1) /= p%iloc(m0+i2)+1) exit
          i2=i2+1
        enddo
        idif=p%iloc(m0+i1)-i1
        do j=1,m+nr
          jp=mc
          if (j <= m) jp=p%iloc(m0+j)
          !$omp simd
          do i=i1,i2
            a(idif+i,jp)=a(idif+i,jp)+stack(is+(j-1)*int(m,i8)+i)
          enddo
        enddo
        i1=i2+1
      enddo
      ist=min(ist,is)
      kc=inext(kc)
    enddo
  end subroutine getfront

  subroutine getmat(a)
    real(dp) :: a(*)
    integer :: q
    do q=p%iz(kf)+1,p%iz(kf+1)
      a(p%lz(q))=a(p%lz(q))+aa(p%kz(q))
    enddo
  end subroutine getmat

  subroutine putfront(a)
!     Save the rows of u, and put the border part on the stack
    real(dp) :: a(ld,mc)
    integer :: i, j
    do j=1,np+nb
      !$omp simd
      do i=1,np
        p%u(iu+(j-1)*int(np,i8)+i)=a(i,j)
      enddo
    enddo
    iu=iu+int(np,i8)*(np+nb)
    if (nr == 1) then
      p%y(np0+1:np0+np)=a(1:np,mc)
    else
      do j=1,np
        !$omp simd
        do i=1,nb
          p%l(il+(j-1)*int(nb,i8)+i)=a(np+i,j)
        enddo
      enddo
      il=il+int(np,i8)*nb
    endif
    if (nb == 0) return
    do j=1,nb+nr
      !$omp simd
      do i=1,nb
        stack(ist+(j-1)*int(nb,i8)+i)=a(np+i,np+j)
      enddo
    enddo
    istk(kf)=ist
    ist=ist+int(nb,i8)*(nb+1)
    inext(kf)=ihead(p%ipar(kf))
    ihead(p%ipar(kf))=kf
  end subroutine putfront

end subroutine lgrnumf

subroutine elim4(n,npr,np,mc,a,ld,ipv,nexc,info)
!     Eliminate columns 1:np of a(n,mc), four at a time, and update the
!     others. The first npr rows can be pivots. nexc: number of exchanges.
  integer :: n, npr, np, mc, ld, ipv(np), nexc, info
  real(dp) :: a(ld,mc)
  integer :: i, ix, j, k, kb, q
  real(dp) :: b1, b2, b3, b4, big, c1, c2, c3, c4, t
  nexc=0
  do k=1,np,4
    kb=min(4,np-k+1)
    do q=k,k+kb-1
      big=0.d0
      !$omp simd reduction(max:big)
      do i=q,n
        big=max(big,abs(a(i,q)))
      enddo
      ipv(q)=q
      if (abs(a(q,q)) < pivexc*big .or. big == 0.d0) then
        ix=q-1+maxloc(abs(a(q:npr,q)),1)
        if (abs(a(ix,q)) <= pivmin*big) then
          info=1
          return
        endif
        if (ix /= q) then
          ipv(q)=ix
          nexc=nexc+1
          do j=1,mc
            t=a(q,j)
            a(q,j)=a(ix,j)
            a(ix,j)=t
          enddo
        endif
      endif
      t=1.d0/a(q,q)
      !$omp simd
      do i=q+1,n
        a(i,q)=a(i,q)*t
      enddo
      do j=q+1,k+kb-1
        t=a(q,j)
        !$omp simd
        do i=q+1,n
          a(i,j)=a(i,j)-a(i,q)*t
        enddo
      enddo
    enddo
    if (kb == 4) then
      do j=k+4,mc-1,2
        call solve4(a(k,k),ld,a(k,j),b1,b2,b3,b4)
        call solve4(a(k,k),ld,a(k,j+1),c1,c2,c3,c4)
        !$omp simd
        do i=k+4,n
          a(i,j)=a(i,j)-a(i,k)*b1-a(i,k+1)*b2-a(i,k+2)*b3-a(i,k+3)*b4
          a(i,j+1)=a(i,j+1)-a(i,k)*c1-a(i,k+1)*c2-a(i,k+2)*c3-a(i,k+3)*c4
        enddo
      enddo
      if (mc >= k+4 .and. mod(mc-k,2) == 0) then
        call solve4(a(k,k),ld,a(k,mc),b1,b2,b3,b4)
        !$omp simd
        do i=k+4,n
          a(i,mc)=a(i,mc)-a(i,k)*b1-a(i,k+1)*b2-a(i,k+2)*b3-a(i,k+3)*b4
        enddo
      endif
    else
      do j=k+kb,mc
        do q=k,k+kb-1
          t=a(q,j)
          !$omp simd
          do i=q+1,n
            a(i,j)=a(i,j)-a(i,q)*t
          enddo
        enddo
      enddo
    endif
  enddo
end subroutine elim4

subroutine solve4(a,ld,b,b1,b2,b3,b4)
!     Solve with the lower triangle of a(4,4), with 1 on the diagonal
  integer :: ld
  real(dp) :: a(ld,4), b(4), b1, b2, b3, b4
  b1=b(1)
  b2=b(2)-a(2,1)*b1
  b3=b(3)-a(3,1)*b1-a(3,2)*b2
  b4=b(4)-a(4,1)*b1-a(4,2)*b2-a(4,3)*b3
  b(2)=b2
  b(3)=b3
  b(4)=b4
end subroutine solve4

recursive subroutine elimrec(n,npr,np,a,ld,ipv,nexc,info)
!     As elim4 with mc=np, but in halves, for many columns
  integer :: n, npr, np, ld, ipv(np), nexc, info
  real(dp) :: a(ld,np)
  integer :: n1, nexc2
  if (np <= 16) then
    call elim4(n,npr,np,np,a,ld,ipv,nexc,info)
    return
  endif
  n1=(np/2+3)/4*4
  call elimrec(n,npr,n1,a,ld,ipv,nexc,info)
  if (info /= 0) return
  if (nexc > 0) call exchange(n1,ipv,np-n1,a(1,n1+1),ld)
  call solvel(n1,np-n1,a,ld,a(1,n1+1),ld)
  call submul(n-n1,np-n1,n1,a(n1+1,1),ld,a(1,n1+1),ld,a(n1+1,n1+1),ld)
  call elimrec(n-n1,npr-n1,np-n1,a(n1+1,n1+1),ld,ipv(n1+1),nexc2,info)
  if (info /= 0) return
  if (nexc2 > 0) call exchange(np-n1,ipv(n1+1),n1,a(n1+1,1),ld)
  ipv(n1+1:np)=ipv(n1+1:np)+n1
  nexc=nexc+nexc2
end subroutine elimrec

subroutine exchange(np,ipv,mc,a,ld)
  integer :: np, ipv(np), mc, ld
  real(dp) :: a(ld,mc)
  integer :: i, j, q
  real(dp) :: t
  do j=1,mc
    do q=1,np
      i=ipv(q)
      t=a(q,j)
      a(q,j)=a(i,j)
      a(i,j)=t
    enddo
  enddo
end subroutine exchange

recursive subroutine solvel(n,mc,a,ld,b,ldb)
!     Solve for b(n,mc) with the lower triangle of a, with 1 on the diagonal
  integer :: n, mc, ld, ldb
  real(dp) :: a(ld,n), b(ldb,mc)
  integer :: i, j, k, n1
  real(dp) :: b1, b2, b3, b4
  if (n > 16) then
    n1=(n/2+3)/4*4
    call solvel(n1,mc,a,ld,b,ldb)
    call submul(n-n1,mc,n1,a(n1+1,1),ld,b,ldb,b(n1+1,1),ldb)
    call solvel(n-n1,mc,a(n1+1,n1+1),ld,b(n1+1,1),ldb)
    return
  endif
  do k=1,n-3,4
    do j=1,mc
      call solve4(a(k,k),ld,b(k,j),b1,b2,b3,b4)
      do i=k+4,n
        b(i,j)=b(i,j)-a(i,k)*b1-a(i,k+1)*b2-a(i,k+2)*b3-a(i,k+3)*b4
      enddo
    enddo
  enddo
  do k=n-mod(n,4)+1,n-1
    do j=1,mc
      do i=k+1,n
        b(i,j)=b(i,j)-a(i,k)*b(k,j)
      enddo
    enddo
  enddo
end subroutine solvel

subroutine submul(n,mc,m,a,lda,b,ldb,c,ldc)
!     c(n,mc) = c - a(n,m)*b(m,mc)
  integer :: n, mc, m, lda, ldb, ldc
  real(dp) :: a(lda,m), b(ldb,mc), c(ldc,mc)
  integer :: i, j, k
  real(dp) :: b1, b2, b3, b4, c1, c2, c3, c4
  if (n <= 0 .or. mc <= 0) return
  if (min(n,mc) >= ngemm .and. m >= nsmall) then
    call dgemm('n','n',n,mc,m,-1.d0,a,lda,b,ldb,1.d0,c,ldc)
    return
  endif
  do k=1,m-3,4
    do j=1,mc-1,2
      b1=b(k,j)
      b2=b(k+1,j)
      b3=b(k+2,j)
      b4=b(k+3,j)
      c1=b(k,j+1)
      c2=b(k+1,j+1)
      c3=b(k+2,j+1)
      c4=b(k+3,j+1)
      !$omp simd
      do i=1,n
        c(i,j)=c(i,j)-a(i,k)*b1-a(i,k+1)*b2-a(i,k+2)*b3-a(i,k+3)*b4
        c(i,j+1)=c(i,j+1)-a(i,k)*c1-a(i,k+1)*c2-a(i,k+2)*c3-a(i,k+3)*c4
      enddo
    enddo
    if (mod(mc,2) == 1) then
      b1=b(k,mc)
      b2=b(k+1,mc)
      b3=b(k+2,mc)
      b4=b(k+3,mc)
      !$omp simd
      do i=1,n
        c(i,mc)=c(i,mc)-a(i,k)*b1-a(i,k+1)*b2-a(i,k+2)*b3-a(i,k+3)*b4
      enddo
    endif
  enddo
  do k=m-mod(m,4)+1,m
    do j=1,mc
      b1=b(k,j)
      !$omp simd
      do i=1,n
        c(i,j)=c(i,j)-a(i,k)*b1
      enddo
    enddo
  enddo
end subroutine submul

!.......................................................................
!     Solution
!.......................................................................

subroutine lgrforw(p,rhs)
!     p%y = right-hand side after elimination
!     In both routines four columns are done at a time, and the border values of
!     a front are collected in b, so that all loops vectorize. The order of the
!     operations for each value is that of one column at a time.
  type(lgrnum) :: p
  real(dp) :: rhs(*)
  integer :: i, kf, ix, j, k, nb, np
  integer(i8) :: il, iu, l1, l2, l3, l4, m1, m2, m3, m4
  real(dp) :: t, t1, t2, t3, t4
  real(dp) :: b(p%nmax)
  do i=1,p%n
    p%y(i)=rhs(p%iord(i))
  enddo
  iu=0
  il=0
  do kf=1,p%nf
    np=p%np(kf)
    nb=p%nb(kf)
    k=p%ip(kf)
    do j=1,np
      ix=p%ipv(k+j)
      if (ix /= j) then
        t=p%y(k+j)
        p%y(k+j)=p%y(k+ix)
        p%y(k+ix)=t
      endif
    enddo
    do i=1,nb
      b(i)=p%y(p%ibd(p%ib(kf)+i))
    enddo
    do j=1,np-3,4
      m1=iu+(j-1)*int(np,i8)
      m2=m1+np
      m3=m2+np
      m4=m3+np
      t1=p%y(k+j)
      t2=p%y(k+j+1)-t1*p%u(m1+j+1)
      t3=p%y(k+j+2)-t1*p%u(m1+j+2)-t2*p%u(m2+j+2)
      t4=p%y(k+j+3)-t1*p%u(m1+j+3)-t2*p%u(m2+j+3)-t3*p%u(m3+j+3)
      p%y(k+j+1)=t2
      p%y(k+j+2)=t3
      p%y(k+j+3)=t4
      !$omp simd
      do i=j+4,np
        p%y(k+i)=p%y(k+i)-t1*p%u(m1+i)-t2*p%u(m2+i)-t3*p%u(m3+i)-t4*p%u(m4+i)
      enddo
      l1=il+(j-1)*int(nb,i8)
      l2=l1+nb
      l3=l2+nb
      l4=l3+nb
      !$omp simd
      do i=1,nb
        b(i)=b(i)-t1*p%l(l1+i)-t2*p%l(l2+i)-t3*p%l(l3+i)-t4*p%l(l4+i)
      enddo
    enddo
    do j=np-mod(np,4)+1,np
      t=p%y(k+j)
      m1=iu+(j-1)*int(np,i8)
      !$omp simd
      do i=j+1,np
        p%y(k+i)=p%y(k+i)-t*p%u(m1+i)
      enddo
      l1=il+(j-1)*int(nb,i8)
      !$omp simd
      do i=1,nb
        b(i)=b(i)-t*p%l(l1+i)
      enddo
    enddo
    do i=1,nb
      p%y(p%ibd(p%ib(kf)+i))=b(i)
    enddo
    iu=iu+int(np,i8)*(np+nb)
    il=il+int(np,i8)*nb
  enddo
end subroutine lgrforw

subroutine lgrback(p,sol)
!     Solve with u and p%y. Changes p%y.
  type(lgrnum) :: p
  real(dp) :: sol(*)
  integer :: i, kf, j, k, nb, np
  integer(i8) :: iu, m1, m2, m3, m4
  real(dp) :: t, t1, t2, t3, t4
  iu=p%nu
  do kf=p%nf,1,-1
    np=p%np(kf)
    nb=p%nb(kf)
    k=p%ip(kf)
    iu=iu-int(np,i8)*(np+nb)
    do j=1,nb-3,4
      t1=p%y(p%ibd(p%ib(kf)+j))
      t2=p%y(p%ibd(p%ib(kf)+j+1))
      t3=p%y(p%ibd(p%ib(kf)+j+2))
      t4=p%y(p%ibd(p%ib(kf)+j+3))
      m1=iu+(np+j-1)*int(np,i8)
      m2=m1+np
      m3=m2+np
      m4=m3+np
      !$omp simd
      do i=1,np
        p%y(k+i)=p%y(k+i)-t1*p%u(m1+i)-t2*p%u(m2+i)-t3*p%u(m3+i)-t4*p%u(m4+i)
      enddo
    enddo
    do j=nb-mod(nb,4)+1,nb
      t=p%y(p%ibd(p%ib(kf)+j))
      m1=iu+(np+j-1)*int(np,i8)
      !$omp simd
      do i=1,np
        p%y(k+i)=p%y(k+i)-t*p%u(m1+i)
      enddo
    enddo
    do j=np,4,-4
      m1=iu+(j-1)*int(np,i8)
      m2=m1-np
      m3=m2-np
      m4=m3-np
      t1=p%y(k+j)/p%u(m1+j)
      t2=(p%y(k+j-1)-t1*p%u(m1+j-1))/p%u(m2+j-1)
      t3=(p%y(k+j-2)-t1*p%u(m1+j-2)-t2*p%u(m2+j-2))/p%u(m3+j-2)
      t4=(p%y(k+j-3)-t1*p%u(m1+j-3)-t2*p%u(m2+j-3)-t3*p%u(m3+j-3))/p%u(m4+j-3)
      p%y(k+j)=t1
      p%y(k+j-1)=t2
      p%y(k+j-2)=t3
      p%y(k+j-3)=t4
      !$omp simd
      do i=1,j-4
        p%y(k+i)=p%y(k+i)-t1*p%u(m1+i)-t2*p%u(m2+i)-t3*p%u(m3+i)-t4*p%u(m4+i)
      enddo
    enddo
    do j=mod(np,4),1,-1
      m1=iu+(j-1)*int(np,i8)
      t=p%y(k+j)/p%u(m1+j)
      p%y(k+j)=t
      !$omp simd
      do i=1,j-1
        p%y(k+i)=p%y(k+i)-t*p%u(m1+i)
      enddo
    enddo
  enddo
  do i=1,p%n
    sol(p%iord(i))=p%y(i)
  enddo
end subroutine lgrback

end module lu_grid_mod
