module tdtravct_mod
  use error_m, only: run_error, txt, warn
  use param_m, only: dp
  use tdtrsweep_mod, only: tdtrsweep
  implicit none
  private
  public :: tdtravct, tdtrtarg

contains

subroutine tdtrtarg
!..............................................................
!     dentarget(k,l), the density profile which the pinch holds for
!     general species k: its density at the start of the run, or, if the
!     input gives its density as a function of time, that at present
!     (profiles has just put it into reden, see also diagscal).
!     tdchief calls it before the first time step, and in each step after
!     profiles.
!     !SF[2026-12-28] It was the density of the first Maxwellian species,
!     and for colmodl=0 the present density.
!..............................................................
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use trans_m
  integer :: k
  logical :: ltime
  if (transp /= "enabled" .or. pinch == "disabled" .or. &
    cqlpmod == "enabled") return
  do k=1,ngen
    ltime= nbctime > 0 .and. &
      (redenc(1,k) /= zero .or. enein_t(1,k,1) /= zero)
    if (n == 0 .or. ltime) dentarget(k,1:lrz)=reden(k,1:lrz)
  enddo
end subroutine tdtrtarg

subroutine tdtravct
!..............................................................
!     Radial pinch velocity d_r(i,j,k,l) (positive outwards), for each
!     general species k, at the outer face of each radial bin l, so
!     that the density stays at the target profile dentarget(k,l).
!     frn is the distribution before radial transport, on the transport
!     velocity mesh. It is the same after this routine.
!     pinch="simple": d_r=adv*d_rr, from the gradient of the target.
!     pinch="case1":  d_r=adv*d_rr, the fluxes for the change of density
!                     in this step are computed from the density alone.
!     pinch="case3":  d_r=adv*d_rr, fluxes computed from f.
!     pinch="case2":  the same, but d_r=adv does not depend on velocity.
!     With "n" appended, iterate (not with soln_method="it3drv").
!     The transport step is implicit. So the fluxes are not those of the
!     old f, but of f with the density wanted at the end of the step.
!     Else the correction is too small, by a factor of up to
!     1+4*d_rr*dttr/dr**2.
!     f also changes its shape in the step: therefore the iteration.
!     !SF[2026-12-28] New, for all general species. Before, the fluxes were
!     those of the old f, and "n" was a Newton iteration, after which f
!     was transported a second time.
!..............................................................
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use trans_m
  use mpi_m
  integer :: it, k, l
  integer, parameter :: maxit=50
  real(dp), parameter :: tol=1.d-6   !relative error of the density
  logical :: liter
  real(dp) :: dt, err
!     Density: now, wanted after this step, and that of frn
  real(dp) :: den(lrz), dnew(lrz), dfrn(lrz)
  real(dp), allocatable :: fold(:,:,:)

  if (pinch == "disabled") return
  if (lrz /= lrzmax) call run_error('tdtravct','a pinch is not possible with lrzmax > lrz')
  if ((pinch == "simple" .or. pinch == "simplen" .or. pinch == "case1" .or. &
    pinch == "case1n") .and. any(difus_vshape(1:4) /= 0.)) call run_error('tdtravct', &
    'difus_vshape is not for pinch="'//trim(pinch)//'"')

  dt=dttr
  if (soln_method == 'it3drv') dt=dtreff
  liter= soln_method /= 'it3drv' .and. (pinch == "simplen" .or. &
    pinch == "case1n" .or. pinch == "case2n" .or. pinch == "case3n")
  if (liter) allocate(fold(0:iy+1,0:jx+1,lrz))

  do k=1,ngen
    adv(k,:)=0.d0
    !$omp parallel do private(l)
    do l=lbound(d_r,4),ubound(d_r,4)
      d_r(:,:,k,l)=0.d0
    enddo
    !$omp end parallel do
    if (.not.any(d_rr(:,:,k,1:lrz-1) /= 0.)) cycle !no transport
    call pinchden(k,den)
    dnew(:)=den(:)+relaxden*(dentarget(k,1:lrz)-den(:))
!       The pinch does not hold the last surface: either it takes no part in
!       the transport, or it has what the flux at the edge leaves (f_bc_out)
    dnew(lrz)=den(lrz)

    if (pinch == "simple") then
      do l=1,lrz-1
        adv(k,l)=2.d0*(dentarget(k,l+1)-dentarget(k,l))/ &
          (dentarget(k,l+1)+dentarget(k,l))/drp5(l)*advectr
      enddo
      call pinchdr(k)
      cycle
    endif

    dfrn(:)=den(:)
    if (liter) fold(:,:,1:lrz)=frn(:,:,k,1:lrz)
    do it=1,maxit
      call pinchadv(k,den,dnew,dfrn,dt)
      if (.not.liter) then
        adv(k,:)=adv(k,:)*advectr
        call pinchdr(k)
        exit
      endif
!         Do the transport step, for the shape of the new f
      call pinchdr(k)
      frn(:,:,k,1:lrz)=fold(:,:,1:lrz)
      call tdtrsweep(k,k)
      call pinchden(k,dfrn)
      dnew(lrz)=dfrn(lrz)
      err=maxval(abs(dfrn(1:lrz-1)-dnew(1:lrz-1))/ &
        max(abs(dnew(1:lrz-1)),em90))
      if (err < tol) exit
    enddo
    if (liter) then
      frn(:,:,k,1:lrz)=fold(:,:,1:lrz)
      if (err >= tol) then
        call warn('tdtravct','the pinch does not hold the density','(step '//txt(n)// &
          ', species '//txt(k)//': error '//txt(err)//')')
      elseif (lroot) then
        write(*,'(a,2i5,i4)') 'tdtravct: n,species,iterations=',n,k,it
      endif
    endif
  enddo
end subroutine tdtravct

subroutine pinchden(k,den)
!     Density of species k in frn, flux surface average
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use equil_m
  use trans_m
  integer, intent(in) :: k
  real(dp), intent(out) :: den(lrz)
  integer :: i, id, j, l
  real(dp) :: s
  !$omp parallel do private(l,i,id,j,s) schedule(dynamic)
  do l=1,lrz
    den(l)=0.d0
    do i=1,iytr(l)
      id=idx(i,l)
      if (id == 0) cycle
      s=0.d0
      do j=1,jx
        s=s+frn(id,j,k,l)*cint2(j)
      enddo
      den(l)=den(l)+s*vpint_(id,l)*zmaxpsii(l)
    enddo
  enddo
  !$omp end parallel do
end subroutine pinchden

subroutine pinchadv(k,den,dnew,dfrn,dt)
!     adv(k,l), so that the density changes from den to dnew in the time
!     dt. The fluxes are those of frn, scaled from its density dfrn to dnew.
!     Particles per time, divided by 4*pi**2*radmaj, through the outer face
!     of bin l, inwards: tr2(l)-adv(k,l)*tr1(l).
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use equil_m
  use trans_m
  integer, intent(in) :: k
  real(dp), intent(in) :: den(lrz), dnew(lrz), dfrn(lrz), dt
  integer :: i, id, ie, j, l
  real(dp) :: d, fa, fb, ra, rb, s, s1, s2, t1(lrz), t2(lrz), w
  logical :: luni
  luni= pinch == "case2" .or. pinch == "case2n"
  !$omp parallel do private(l,i,id,ie,j,d,fa,fb,ra,rb,s1,s2,w) schedule(dynamic)
  do l=1,lrz-1
    t1(l)=0.d0
    t2(l)=0.d0
    if (pinch == "case1") then
      w=h_r(l)*drrt(k)*d_rr(1,1,k,l)
      t1(l)=w*0.5d0*(dnew(l)+dnew(l+1))
      t2(l)=w*(dnew(l+1)-dnew(l))/drp5(l)
      cycle
    endif
    ra=0.d0
    rb=0.d0
    if (dfrn(l) > 0.d0) ra=dnew(l)/dfrn(l)*zmaxpsii(l)
    if (dfrn(l+1) > 0.d0) rb=dnew(l+1)/dfrn(l+1)*zmaxpsii(l+1)
    do i=1,iytr(lrz)
      id=idx(i,l)
      ie=idx(i,l+1)
      if (id == 0 .or. ie == 0) cycle
      s1=0.d0
      s2=0.d0
      do j=1,jx
        fa=frn(id,j,k,l)*ra*vptb_(id,l)
        fb=frn(ie,j,k,l+1)*rb*vptb_(ie,l+1)
        d=drrt(k)*d_rr(id,j,k,l)
        s2=s2+cint2(j)*d*(fb-fa)
        if (luni) d=1.d0
        s1=s1+cint2(j)*d*(dl(id,j,k,l)*fa+(1.d0-dl(id,j,k,l))*fb)
      enddo
      w=h_r(l)*bovcos(id,l)*cosovb(id,l)*cynt2_(id,l)
      t1(l)=t1(l)+w*s1
      t2(l)=t2(l)+w*s2/drp5(l)
    enddo
  enddo
  !$omp end parallel do
  s=0.d0  !what has to come in through the outer face of bin l
  do l=1,lrz-1
    s=s+(dnew(l)-den(l))*dvol(l)/(4.d0*pi**2*radmaj)/dt
    if (t1(l) == 0.d0) then
      adv(k,l)=0.d0
      s=0.d0
    else
      adv(k,l)=(t2(l)-s)/t1(l)
    endif
  enddo
end subroutine pinchadv

subroutine pinchdr(k)
!     d_r from adv
  use input_m
  use mesh_m
  use trans_m
  integer, intent(in) :: k
  integer :: i, j, l
  !$omp parallel do private(l,i,j) schedule(dynamic)
  do l=1,lrz-1
    do j=1,jx
      do i=1,iy_(l)
        d_r(i,j,k,l)=adv(k,l)
        if (pinch /= "case2" .and. pinch /= "case2n") &
          d_r(i,j,k,l)=adv(k,l)*drrt(k)*d_rr(i,j,k,l)
      enddo
    enddo
  enddo
  !$omp end parallel do
end subroutine pinchdr

end module tdtravct_mod
