module tdtravct_mod
  use bcast_mod, only: bcast
  use tdtrrtov2_mod, only: tdtrrtov2
  use tdtrrtov_mod, only: tdtrrtov
  use tdtrsym_mod, only: tdtrsym
  use tdtrvtor2_mod, only: tdtrvtor2
  use tdtrvtor_mod, only: tdtrvtor
  use tdtrwtl_mod, only: tdtrwtl
  implicit none
  private
  public :: tdtravct

contains

subroutine tdtravct(f1,kprofile,ktransp)
  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use dist_m
  use equil_m
  use trans_m
  use work_m
  use mpi_m
  integer :: kprofile, ktransp
  integer :: i, id, ie, ii, iters, j, k, kp, l, lp, nn
  real(dp) :: dtfactor, f2, xtr3, ytr, ztra

!..............................................................
!     This routine calculates the advective radial transport
!     coefficient, d_r(i,j,ktransp,l), i.e., radial pinch
!     velocity (positive in dirn of increasing rho).
!     For pinch="simple", the advective coeff (and the radial
!        diff coeff) are independent of velocity.
!     For pinch="case1", the advective coeff and the
!        radial diffusion coeff are velocity independent.
!        Include geometry+relaxation, not included in "simple".
!     For pinch="case2", the advective coeff is indep of
!        velocity but the radial diffusion coeff can be
!        velocity dependent.
!     Else:  we assume that the advective coeff has the same
!        velocity dependence as the radial diffusion coeff, i.e.,
!     d_r=adv(l)*d_rr. The coefficient is computed at
!     mid-mesh radial points, i.e., at radial bin boundaries,
!     and is determined so that the density profile of
!     species ktransp is forced to equal the profile
!     reden(kprofile,l). The procedure for attaining the desired
!     density is necessarily iterative (over time step n) and
!     a relaxation coefficient relaxden (0<relaxden.le.1) may
!     be utilized. The "old" distribution is f1 (defined on the
!     transport velocity mesh).
!..............................................................

  real(dp) :: f1(0:iyp1,0:jxp1,ngen,0:*)

  real(dp) :: xx(lrza)
  logical :: check
  character(8) :: ifirst
  data ifirst /"first"/

  f2(i,j,k,l)=f1(i,j,k,l)*vptb_(i,l)/zmaxpsi(l)

!     Following ytr and xtr3 statement functions are consistent with
!     trans.h, except xtr3 uses d_rr in place of d_r (as in xtr()),
!     for case3nn below.
!     ztra(i,j,l) is ztrp(i,l)/zmaxpsi*d^3u [cynt2_=cynt2 for ipacktp=0].
  ztra(i,j,l)=cosovb(idx(i,l),l)/dvol(lrindx(l))*4.*pi**2*radmaj* &
    cynt2_(i,l)*cint2(j)
  ytr(i,l)=h_r(lrindx(l))*drrt(k)*d_rr(idx(i,l),j,k,indxlr(l))/ &
    drp5(lrindx(l))*bovcos(idx(i,l),l)
  xtr3(i,l)=-h_r(lrindx(l))*drrt(k)*d_rr(idx(i,l),j,k,indxlr(l))* &
    bovcos(idx(i,l),l)
  if (lrz /= lrzmax) stop 'tdtravct: Fixes reqd for lrz.ne.lrzmax'

!..............................................................
!     Compute two integrals that are defined on mid-mesh points.
!..............................................................

  if (pinch == 'disabled')  return
  if (ngen > 1) stop 'STOP in tdtravct: ngen.gt.1'

  if (ifirst == "first") then
    call bcast(d_r,zero,iyjx2*ngen*(lrz+1))
    ifirst="notfirst"
  endif

  dtfactor=1.e0

!     Set target density at the beginning of transport.
!     If colmodl=0, set it equal to initial density of the
!     general species.
!     (This can get generalized to a time dependent target density,
!      or to multiple species.)
  kp=kprofile
  if (n == nontran .and. colmodl == 0) then
    kp=1
    do l=1,lrz
      dentarget(l)=reden(kp,l)
    enddo
  else
    do l=1,lrz
      dentarget(l)=reden(kp,l)
    enddo
  endif

  k=ktransp

!-----------------------------------------------------------------------
!    Smoothing of density and distn in radius introduced, to avoid a
!    numerical instability which occurs with non-iterated pinch term,
!    pinch=case1,case2,case3.   YuP, 091209.
!-----------------------------------------------------------------------

  if (pinch == 'case1' .or. pinch == 'case2' &
                       .or. pinch == 'case3') then

    do i=1,iytr(lrz)
      do j=1,jx
        do l=2,lrz-1 !-YuP: smoothening the f1 radial profile:
          tr1(l)=(f1(i,j,k,l-1) + f1(i,j,k,l) + f1(i,j,k,l+1))/3.d0
        enddo !-YuP: tr1 here is used as a working array
        tr1(1)=f1(i,j,k,1)
        tr1(lrz)=f1(i,j,k,lrz)
        do l=1,lrz
!-YuP-100326: In some cases, smoothening is not good: MST tests.
        enddo
      enddo
    enddo

    do l=2,lrz-1 !-YuP: smoothening the density profile:
      tr1(l)=(reden(k,l-1) + reden(k,l) + reden(k,l+1))/3.d0
    enddo !-YuP: tr1 here is used as a working array
    tr1(1)=reden(k,1)
    tr1(lrz)=reden(k,lrz)
    do l=1,lrz
!-YuP-100326: In some cases, smoothening is not good: MST tests.
    enddo

  endif  ! On pinch

!=======================================================================
  if (pinch == "simple".or. pinch == "simplen") then
!=======================================================================

!       Check diff coeff is independent of vel.
    do ii=1,4
      if (difus_vshape(ii) /= 0.) stop 'tdtravct:pinch=simple'
    enddo
    do l=1,lrz-1
      tr1(l)= reden(1,l)                !-YuP: definition changed
      tr2(l)= (reden(1,l+1)-reden(1,l-1)) / &
                  ( drp5(l)+drp5(l-1) ) !-YuP: definition of dn/dr changed
      adv(k,l)=tr2(l)/tr1(l) *advectr   !-YuP: sign reversed
      do i=1,iy_(l)
        do j=1,jx
          d_r(i,j,k,l)=adv(k,l)*drrt(k)*d_rr(i,j,k,l)
        end do ! j
      end do ! i
    end do ! l

!=======================================================================
  elseif (pinch == "case1" .or. pinch == "case1n") then
!=======================================================================

!       Check diff coeff is independent of vel.
    do ii=1,4
      if (difus_vshape(ii) /= 0.) &
           stop 'tdtravct:pinch=case1, chx difus_vshape'
    enddo
    do l=1,lrz-1
      tr3(l)=(dentarget(l)-reden(k,l))*relaxden*dvol(l)/ &
           (4.*pi**2*radmaj)/dtreff*advectr  !-YuP: *advectr
      tr1(l)=h_r(l)*drrt(k)*d_rr(1,1,k,l)* &
           0.5*(reden(k,l)+reden(k,l+1))
      tr2(l)=h_r(l)*drrt(k)*d_rr(1,1,k,l)* &
             (reden(k,l+1)-reden(k,l))/drp5(l)*advectr !-YuP: *advectr
    enddo

!..............................................................
!     Now recursively compute the advection scale factor.
!..............................................................

    adv(k,1)=(-tr3(1)+tr2(1))/tr1(1)   !-YuP: signs corrected
    do l=2,lrz-1                       !-YuP: signs corrected:
      adv(k,l)=(-tr3(l)+tr2(l)+adv(k,l-1)*tr1(l-1)-tr2(l-1))/tr1(l)
      !!! adv(k,l)=(-tr3(l)+tr2(l))/tr1(l) ! ~same result
    enddo
    do l=1,lrz-1
      do i=1,iy_(l)
        do j=1,jx
          d_r(i,j,k,l)=adv(k,l)*drrt(k)*d_rr(i,j,k,l)
        enddo ! j
      enddo ! i
    enddo ! l

!=======================================================================
  elseif (pinch == "case2" .or. pinch == "case2n") then
!=======================================================================

!***NEED TO FIX THIS CASE TO TAKE D_RR OUT OF ADV.***
    do l=1,lrz-1
      lp=l+1
      tr1(l)=0.
      tr2(l)=0.
      call bcast(tam1,zero,jx)
      call bcast(tam2,zero,jx)
      do  i=1,iytr(lrz)
        id=idx(i,l)
        ie=idx(i,l+1)
        if (id == 0 .or. ie == 0) go to 21
        do j=1,jx
          tam1(j)=tam1(j)+(dl(id,j,k,l)*f2(id,j,k,l) &
               *cynt2_(id,l) &
               *cosovb(id,l)+cosovb(ie,lp)* &
               (1.-dl(id,j,k,l))*f2(ie,j,k,lp)*cynt2_(ie,lp)) &
               *bovcos(id,l)
          tam2(j)=tam2(j)+(cosovb(ie,lp)*f2(ie,j,k,lp) &
               *cynt2_(ie,lp) &
               -cosovb(id,l)*f2(id,j,k,l)*cynt2_(id,l)) &
               *bovcos(id,l) &
               /drp5(l)*drrt(k)*d_rr(id,j,k,l)
        enddo ! j
21      continue
      enddo ! i
      do  j=1,jx
        tr1(l)=tr1(l)+tam1(j)*cint2(j)
        tr2(l)=tr2(l)+tam2(j)*cint2(j)*advectr  !-YuP: *advectr
      enddo ! j
    enddo ! l

!..............................................................
!     Compute the number of particles (modulo 4*pi**2*radmaj)
!     which need to be gained this time step at mesh point "l".
!     Relaxation coefficient slows down the "correction" term.
!..............................................................

    do l=1,lrz-1
      tr3(l)=(dentarget(l)-reden(k,l))*relaxden*dvol(l)/ &
           (4.*pi**2*radmaj)/dtreff*advectr    !-YuP: *advectr
    enddo

!..............................................................
!     Now recursively compute the advection scale factor.
!..............................................................

    adv(k,1)=(h_r(1)*tr2(1)-tr3(1))/(h_r(1)*tr1(1))
    do l=2,lrz-1
      adv(k,l)=(-tr3(l)+h_r(l)*tr2(l)-h_r(l-1)*(tr2(l-1) &
        -adv(k,l-1)*tr1(l-1)))/(h_r(l)*tr1(l))
    enddo
    do l=1,lrz-1
      do i=1,iy_(l)
        do j=1,jx
          d_r(i,j,k,l)=adv(k,l)
        enddo ! j
      enddo ! i
    enddo ! l

!=======================================================================
  elseif (pinch == "case3" .or. pinch == "case3n") then
!=======================================================================

    do l=1,lrz-1
      lp=l+1
      tr1(l)=0.
      tr2(l)=0.
      call bcast(tam1,zero,jx)
      call bcast(tam2,zero,jx)
      do i=1,iytr(lrz)
        id=idx(i,l)
        ie=idx(i,l+1)
        if (id == 0 .or. ie == 0) cycle
        do j=1,jx
          tam1(j)=tam1(j)+(dl(id,j,k,l)*f2(id,j,k,l)*cynt2_(id,l) &
            *cosovb(id,l)+cosovb(ie,lp)* &
            (1.-dl(id,j,k,l))*f2(ie,j,k,lp)*cynt2_(ie,lp)) &
            *drrt(k)*d_rr(id,j,k,l)*bovcos(id,l)
          tam2(j)=tam2(j)+(cosovb(ie,lp)*f2(ie,j,k,lp)*cynt2_(ie,lp) &
            -cosovb(id,l)*f2(id,j,k,l)*cynt2_(id,l))*bovcos(id,l) &
            /drp5(l)*drrt(k)*d_rr(id,j,k,l)
        end do !on j
      end do !on i
      do j=1,jx
        tr1(l)=tr1(l)+tam1(j)*cint2(j)
        tr2(l)=tr2(l)+tam2(j)*cint2(j)*advectr  !-YuP: *advectr
      end do !on j
    end do !on l

!..............................................................
!     Compute the number of particles (modulo 4*pi**2*radmaj)
!     which need to be gained this time step at mesh point "l".
!     Relaxation coefficient slows down the "correction" term.
!..............................................................

    do l=1,lrz-1
!BH010423  Didn't like relaxden coeff being a divisor.
!BH010423  (Not a big problem as most runs now using relaxden=1.)
      tr3(l)=(dentarget(l)-reden(k,l))*relaxden*dvol(l)/ &
        (4.*pi**2*radmaj)/dtreff*dtfactor*advectr  !-YuP: *advectr
    end do

!..............................................................
!     Now recursively compute the advection scale factor.
!..............................................................

    adv(k,1)=(h_r(1)*tr2(1)-tr3(1))/(h_r(1)*tr1(1))
    do l=2,lrz-1
      adv(k,l)=(-tr3(l)+h_r(l)*tr2(l)-h_r(l-1)*(tr2(l-1) &
           -adv(k,l-1)*tr1(l-1)))/(h_r(l)*tr1(l))
    enddo
    do l=1,lrz-1
      do i=1,iy_(l)
        do j=1,jx
          d_r(i,j,k,l)=adv(k,l)*drrt(k)*d_rr(i,j,k,l)
        end do
      end do
    end do

!=======================================================================
  elseif (soln_method == 'it3drv' .and. pinch == "case3nn") then
!=======================================================================

!BH080503:  For soln_method=it3drv,  idx(i,l_)=i.   Using idx
!BH080503:  below for legacy purposes, although maybe not needed.
    do l=1,lrz-1
      lp=l+1
      tr1(l)=0.
      tr2(l)=0.
      call bcast(tam1,zero,jx)
      call bcast(tam2,zero,jx)
      do i=1,iytr(lrz)
        id=idx(i,l)
        ie=idx(i,l+1)
        if (id == 0 .or. ie == 0) go to 223
        do j=1,jx
          tam1(j)=tam1(j)+ztra(id,j,l)*xtr3(i,l)*(dl(id,j,k,l)* &
               f2(id,j,k,l)+(1.-dl(id,j,k,l))*f2(ie,j,k,lp))
          tam2(j)=tam2(j)+ztra(id,j,l)*ytr(i,l)* &
               (f2(ie,j,k,lp)-f2(id,j,k,l))
        enddo              !on j
223     continue
      enddo                 !on i
      do j=1,jx
        tr1(l)=tr1(l)+tam1(j)
        tr2(l)=tr2(l)+tam2(j)
      enddo                 !on j
    enddo                    !on l

!..............................................................
!     Compute the particle density which is desired
!     to be gained this time step at mesh point "l".
!     Relaxation coefficient slows down the "correction" term.
!..............................................................

    do l=1,lrz-1
      tr3(l)=(dentarget(l)-reden(k,l))*relaxden/dtreff
    enddo

!..............................................................
!     Now recursively compute the advection scale factor.
!..............................................................

    !SF[2026-12-27] tr1,tr2 include h_r and 1/dvol (in ztra, ytr
    !and xtr3). So, removed the extra h_r(l) in the denominator,
    !and added dvol(l-1)/dvol(l) to the flux through the inner
    !boundary of bin l.
    adv(k,1)=(tr3(1)-tr2(1))/tr1(1)
    do l=2,lrz-1
      adv(k,l)=(tr3(l)-tr2(l) +(tr2(l-1)+adv(k,l-1)*tr1(l-1)) &
           *dvol(l-1)/dvol(l))/tr1(l)
    enddo
    do l=1,lrz-1
      do i=1,iy_(l)
        do j=1,jx
          d_r(i,j,k,l)=adv(k,l)*drrt(k)*d_rr(i,j,k,l)
        enddo ! j
      enddo ! i
      if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
        if (lserial) write(*,'(i4,7e11.3)') &
          l, tr1(l),tr2(l),tr3(l), dentarget(l),reden(k,l), &
          h_r(l), d_r(iy/4,jx/2,k,l)
      endif
    enddo ! l

!=======================================================================
  endif                     ! on pinch
!=======================================================================

  do l=1,lrz-1
  enddo

  do l=1,lrz
    do j=1,jx
      do i=1,iy
        fxsp(i,j,1,l)=f2(i,j,1,l)
      enddo
    enddo
  enddo

!.......................................................................
!     Test if Newton Iteration for d_r to be performed.
!.......................................................................

  if (pinch /= "simplen" .and. &
      pinch /= "case1n" .and. &
      pinch /= "case2n" .and. &
      pinch /= "case3n" ) go to 999

!.......................................................................
!     Newton Iteration section, to improve estimate of radial
!     velocities required to maintain target density profile.
!     Subroutine newt is used to find the approximate solution for
!     adv(k,l) such that (dentarget(l)-reden(k,l)=0.).
!     The calculation of adv at the beginning of this subroutine
!     provides a first guess for the
!     lrz values of adv(k,l).
!     Normalization is applied to the input vector, and
!     the density solution vector.
!     See Numerical Recipes in Fortran, Sec.9.7.
!.......................................................................

  if (lserial) write(*,*) 'tdtravct: [l,adv,d_r,drp5] BEFORE NEWTON ITERATIONS:'

  do l=1,lrz-1
    if (lserial) write(*,'(i4,3e15.5)') l,adv(k,l),d_r(iy/4,jx/2,k,l),drp5(l)
    reden_norm(l)=dentarget(l)
    adv_norm(l)=adv(k,l)
    xx(l)=1.0
  enddo

  reden_norm(lrz)=dentarget(l)
  nn=lrz-1
  call newt(xx,nn,iters,check)

  if (lserial) write(*,*)'tdtravct:[l,adv,d_r,xx] AFTER NEWTON ITERATIONS:',iters

  if (check) then
    stop 'tdtravct: Newton Iteration failed'
  elseif (pinch == "simplen" .or. pinch == "case1n" .or. &
          pinch == "case3n") then
    do l=1,lrz-1
      adv(k,l)=xx(l)*adv_norm(l)
      do i=1,iy_(l)
        do j=1,jx
          d_r(i,j,k,l)=adv(k,l)*drrt(k)*d_rr(i,j,k,l)
        enddo
      enddo ! i
      if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
        if (lserial) write(*,'(i4,3e15.5)') l,adv(k,l),d_r(iy/4,jx/2,k,l),xx(l)
      endif
    enddo ! l
  elseif (pinch == "case2n") then
    do l=1,lrz-1
      adv(k,l)=xx(l)*adv_norm(l)
      do i=1,iy_(l)
        do j=1,jx
          d_r(i,j,k,l)=adv(k,l)
        enddo
      enddo ! i
      if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
        if (lserial) write(*,'(i4,3e15.5)') l,adv(k,l),d_r(iy/4,jx/2,k,l),xx(l)
      endif
    enddo ! l
  endif

999 return
end subroutine tdtravct

!=======================================================================
!=======================================================================
subroutine funcv(nn,xx,fvec)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use trans_m
  use work_m
  use param_m, only: dp
  integer :: nn
  integer :: i, j, k, l, lr
  real(dp) :: hn

!.......................................................................
!     This user input subroutine is used by newt, giving the function
!     values fvec(1:nn) resulting for input vector xx(1:nn).
!     In our case:   nn=lrz-1
!                    xx(1:nn)=adv(k,1:lrz-1)
!                    fvec=(dentarget(l)-reden(ktransp,l)),l=1,lrz-1
!.......................................................................

  real(dp) :: xx(nn),fvec(nn)

  if (nn /= (lrz-1)) stop 'funcv: nn.ne.(lrz-1)'

!     If want to transport multiple species, will need to
!     pass species index to here.
  if (ngen /= 1) stop 'funcv: Have to fix for ngen.ne.1, BH010426'
  k=1

  do l=1,lrz-1

    if (pinch == "simplen" .or. pinch == "case1n" .or. &
         pinch == "case3n") then
      adv(k,l)=xx(l)*adv_norm(l)
      do i=1,iy_(l)
        do j=1,jx
          d_r(i,j,k,l)=adv(k,l)*drrt(k)*d_rr(i,j,k,l)
        enddo
      enddo

    elseif (pinch == "case2n") then
      adv(k,l)=xx(l)*adv_norm(l)
      do i=1,iy_(l)
        do j=1,jx
          d_r(i,j,k,l)=adv(k,l)
        enddo
      enddo

    endif

  enddo

  call tdtransp1              ! Gets new distn in frn on vel mesh

!     Compute density from frn, and form fvec:

  do l=1,nn
    call bcast(tam2,zero,jx)
    lr=lrindx(l)
    do j=1,jx
      do i=1,iy_(l)
        tam2(j)=tam2(j)+frn(i,j,k,l)*cynt2(i,l)* &
          abs(coss(i,l))*tau(i,lr)
      enddo
    enddo

    hn=0.
    do j=1,jx
      hn=hn+tam2(j)*cint2(j)
    enddo

    reden(k,lr)=hn/zmaxpsi(lr)

    fvec(l)=(dentarget(l)-reden(k,lr))/reden_norm(lr)

  enddo

  return
end subroutine funcv

!=======================================================================
!=======================================================================
subroutine tdtransp1
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use dist_m
  use equil_m
  use source_m
  use trans_m
  use work_m
  use param_m, only: dp
  integer :: i, i_, ic, ii, ij, j, k, l, lu, lv
  real(dp) :: dtfactor, zs, zt

!..............................................................
!     Time advancement splitting step for transport.
!     This is slightly modified version of subroutine tdtransp,
!     prepared to Newton iteration for velocities to maintain
!     the target densities.
!..............................................................

  include 'trans.h'
  nobind="disabled"

!.......................................................................

  call dcopy(iyjx2*ngen*lrors,f(0,0,1,1),1,fvn(0,0,1,1),1)

!..............................................................
!     The velocity split for this time step is done and we assume
!     that the results of this split resides in fvn(i,j,k,l) and
!     that this is defined on the velocity or complete mesh. Since
!     the tranport equation is not advanced in the vicinity of the
!     pass/trapped boundary we first interpolate onto a new mesh
!     that that does not include these mesh points, and this is
!     accomplished in a density conserving manner.
!..............................................................

  if (nonadi == 6) then
    call tdtrvtor2(fvn(0,0,1,1),frn(0,0,1,1),vpint,vpint_,1)
  else
    call tdtrvtor(fvn,frn)
  endif

!..............................................................
!     Generate advection coefficients - then determine the
!     Chang-Cooper weights (radial direction).
!..............................................................

  call tdtrwtl

!..............................................................
!     Keep a copy for accuracy check later...
!..............................................................

!..............................................................
!     Loop over species index.
!..............................................................

  do k=1,ngen

!..............................................................
!     Loop over momentum
!..............................................................

    do ic=1,iytr(lrors)/2
      if (l_lower(ic) == lrors) cycle
      i_=iytr(lrors)+1-ic
      do ii=1,2
        i=ic
        if (ii == 2) i=i_
        lu=l_lower(i)

!..............................................................
!     Initialize the calculation (zero flux) at the innermost
!     radial mesh point seen by a particle with a given adiabatic
!     invariant if meshy="fixed_mu" or at l=1 if meshy="fixed_y".
!     In the event that there is a binding equation ((lpt(i).ne.
!     lrors) meaning a particle with a given "i" is passing at the center
!     (l=1) and at some point (lpt(i_)) becomes trapped) we will
!     also initialize at l=lrors. There will then be two initial
!     sweeps, instead on just one. One sweep will be up in "l" the
!     other down, and both terminate at lpt(i).
!..............................................................

        dtfactor=1.e0     !delr is propto 1/dttr
                          !reduces time step by 1/dtfactor
        do j=1,jx
          fg_(j,ii,lu)=delr(i,lu)*dtfactor/betr(i,lu)
          eg_(j,ii,lu)=alpr(i,lu)/betr(i,lu)
          frn(idx(i,lrors),j,k,lrors)=vptb_(idx(i,lrors), &
            lrindx(lrors))/zmaxpsi(lrindx(lrors)) &
            *frn(idx(i,lrors),j,k,lrors)
          eg_(j,ii,lrors)=0.
          fg_(j,ii,lrors)=frn(idx(i,lrors),j,k,lrors)
        end do

!..................................................................
!     Now complete the initial sweep over 1 (or 2) regions.
!..................................................................

        do l=l_lower(i)+1,lpt(i)-1
          do j=1,jx
            eg_(j,ii,l)=alpr(i,l)/(betr(i,l)-gamr(i,l) &
              *eg_(j,ii,l-1))
            fg_(j,ii,l)=(delr(i,l)*dtfactor+gamr(i,l)*fg_(j,ii,l-1)) &
              /(betr(i,l)-gamr(i,l)*eg_(j,ii,l-1))
          end do
        end do
        if (lpt(i) == lrors) go to 256

!..................................................................
!     second region, if necessary...
!..................................................................

        do l=lrors-1,lpt(i)+1,-1
          do j=1,jx
            eg_(j,ii,l)=gamr(i,l)/(betr(i,l)-alpr(i,l) &
              *eg_(j,ii,l+1))
            fg_(j,ii,l)=(delr(i,l)*dtfactor+alpr(i,l) &
              *fg_(j,ii,l+1)) &
              /(betr(i,l)-alpr(i,l)*eg_(j,ii,l+1))
          end do
        end do
256     continue
      end do
!..................................................................
!     The binding equation (at lpt(i)) is next..
!..................................................................

      i=ic
      if (lpt(i) == lrors) go to 260
      lv=lpt(i)
      if (nobind == "disabled") then

        do j=1,jx
          tam1(j)=-(gamr(i,lv)*eg_(j,1,lv-1)+gamr(i_,lv) &
            *eg_(j,2,lv-1))*.5 &
            +(betr(i,lv)+betr(i_,lv))*.5 - alpr(i,lv)*eg_(j,1,lv+1)
          tam2(j)=(gamr(i,lv)*fg_(j,1,lv-1)+gamr(i_,lv) &
            *fg_(j,2,lv-1))*.5 &
            +alpr(i,lv)*fg_(j,1,lv+1)+delr(i,lv)*dtfactor
          frn(idx(i,lpt(i)),j,k,lpt(i))=tam2(j)/tam1(j)
          frn(idx(i_,lpt(i_)),j,k,lpt(i_))=tam2(j)/tam1(j)
        end do
      else
        do j=1,jx
          tam1(j)=-(gamr(i,lv)*eg_(j,1,lv-1)) &
            +(betr(i,lv)) - alpr(i,lv)*eg_(j,1,lv+1)
          tam2(j)=(gamr(i,lv)*fg_(j,1,lv-1)) &
            +alpr(i,lv)*fg_(j,1,lv+1)+delr(i,lv)*dtfactor
          frn(idx(i,lpt(i)),j,k,lpt(i))=tam2(j)/tam1(j)
          tam3(j)=-(gamr(i_,lv)*eg_(j,2,lv-1)) &
            +(betr(i_,lv)) - alpr(i_,lv)*eg_(j,2,lv+1)
          tam4(j)=(gamr(i_,lv)*fg_(j,2,lv-1)) &
            +alpr(i_,lv)*fg_(j,2,lv+1)+delr(i_,lv)*dtfactor
          frn(idx(i_,lpt(i_)),j,k,lpt(i_))=tam4(j)/tam3(j)
        end do
      endif
260   continue

!..................................................................
!     solve for the new distribution...
!..................................................................
      do ij=1,2
        i=ic
        if (ij == 2) i=i_
        do l=lpt(i)-1,l_lower(i),-1
          do j=1,jx
            frn(idx(i,l),j,k,l)=eg_(j,ij,l)*frn(idx(i,l+1),j,k,l+1) &
              +fg_(j,ij,l)
          end do
        end do
        do l=lpt(i)+1,lrors
          do j=1,jx
            frn(idx(i,l),j,k,l)=eg_(j,ij,l)*frn(idx(i,l-1),j,k,l-1) &
              +fg_(j,ij,l)
          end do
        end do
        do l=l_lower(i),lrors
          ii=idx(i,l)
          do j=1,jx
            frn(ii,j,k,l)=frn(ii,j,k,l)/vptb_(ii,lrindx(l))* &
              zmaxpsi(lrindx(l))
          end do
        end do
      end do
    end do
  end do

  if (nobind == "enabled") then
    call tdtrsym
  endif

!.................................................................
!     Redefine frn at v=0 so it is unique.
!.................................................................

  if (nonadi /= 3) then

    do k=1,ngen
      do l=1,lrors
        zs=0.
        zt=0.
        do i=1,iytr(l)
          zs=zs+vpint_(idx(i,l),lrindx(l))
          zt=zt+vpint_(idx(i,l),lrindx(l))*frn(idx(i,l),1,k,l)
        end do
        do i=1,iytr(l)
          frn(idx(i,l),1,k,l)=zt/zs
        end do
      end do
    end do

  endif

!......................................................................
!     The distribution frn is currently defined on the transport
!     mesh - interpolate onto the velocity mesh, returning it in frn.
!......................................................................

  if (nonadi == 6) then
    call tdtrrtov2(frn(0,0,1,1),frn(0,0,1,1),vpint,vpint_,1)
  else
    call tdtrrtov(frn)
  endif

  return
end subroutine tdtransp1

!=======================================================================
!=======================================================================
subroutine newt(x,n,iters,check)
  use mpi_m
  use param_m, only: dp
  use trans_m, only: newt_f, newt_n
!
!..................................................................
!     A Newton-Raphson iteration, here used with subroutine funcv
!     to obtain radial velocities (transp='enabled') which keep
!     plasma density close to a target profile.
!     This algorithm is adapted (slightly) from Numerical Recipes.
!     See section 9.7.
!     From NR:
!     Given an initial guess x(1:n) for a root in n dimensions, find
!     the root by a GLOBALLY CONVERGENT Newton's method.  The vector
!     of functions to be zeroed, fvec(1:n), is returned by a user-
!     supplied subroutine funcv(n,x,fvec).
!     newt output variable  check is "true" for converged to local
!     minimum rather than zero, else "false" for normal return.
!
!..................................................................
!
  integer :: n, iters
  logical :: check
  real(dp) :: x(n)
!     Choose following TOLX to match value in lnsrch.
!     Choose following NP to match value in fffmin.
  integer, parameter :: NP = 300, MAXITS = 100
  real(dp), parameter :: TOLF = 1.e-6, TOLMIN = 1.e-6, TOLX = 1.e-10, STPMX = 100.
!     USES fdjac,fffmin,lnsrch,lubksb,ludcmp

  integer :: i,its,j,indx(NP)
  real(dp) :: d, den, f, fold, stpmax, sum, temp, test, fjac(NP,NP), g(NP), p(NP), &
    xold(NP)
  real(dp) :: fn,fnp5,one

  one=1.d0
  iters=0
  if (n > NP) stop 'newt: Increase NP.'

  newt_n=n
  f=fffmin(x)            ! Calls funcv
  test=0.
  do   i=1,n
    if(abs(newt_f(i)) > test)test=abs(newt_f(i))
  enddo
  if(test < .01*TOLF)return
  sum=0.
  do   i=1,n
    sum=sum+x(i)**2
  enddo
  fn=n
  stpmax=STPMX*max(sqrt(sum),fn)
  do   its=1,MAXITS
    iters=its
    call fdjac(n,x,newt_f,NP,fjac)
    do i=1,n
      sum=0.
      do   j=1,n
        sum=sum+fjac(j,i)*newt_f(j)
      enddo
      g(i)=sum
    enddo
    do   i=1,n
      xold(i)=x(i)
    enddo
    fold=f
    do   i=1,n
      p(i)=-newt_f(i)
    enddo
    call ludcmp(fjac,n,NP,indx,d)
    call lubksb(fjac,n,NP,indx,p)
    call lnsrch(n,xold,fold,g,p,x,f,stpmax,check,fffmin)
    test=0.
    do   i=1,n
      if(abs(newt_f(i)) > test)test=abs(newt_f(i))
    enddo
    if(test < TOLF)then
      check=.false.
      return
    endif
    if(check)then
      test=0.
      fnp5=.5*n
      den=max(f,fnp5)
      do   i=1,n
        temp=abs(g(i))*max(abs(x(i)),one)/den
        if(temp > test)test=temp
      enddo
      if(test < TOLMIN)then
        check=.true.
      else
        check=.false.
      endif
      return
    endif
    test=0.
    do   i=1,n
      temp=(abs(x(i)-xold(i)))/max(abs(x(i)),one)
      if(temp > test)test=temp
    enddo
    if(test < TOLX)return
  enddo
  if (lserial) write(*,*) 'MAXITS exceeded in newt'
end subroutine newt

!=======================================================================
!=======================================================================
subroutine lnsrch(n,xold,fold,g,p,x,f,stpmax,check,func)
  use mpi_m
  use param_m, only: dp
!                                                                      !
!    Description:                                                      !
!                                                                      !
!    Adopted from Numerical Recipes in FORTRAN, Chapter 9.7, 2nd ed.   !
!                                                                      !
!    Given an n-dimensional point XOLD(1:N), the value of the function !
!    and gradient there, FOLD and G(1:N), and a direction P(1:N),      !
!    finds a new point X(1:N) along the direction P from XOLD where    !
!    the function FUNC has decreased 'sufficiently'. The new function  !
!    value is returned in F. STPMAX is an input quantity that limits   !
!    the length of the steps so that you do not try to evaluate the    !
!    function in regions where it is undefined or subject to overflow. !
!    P is usually the Newton direction. The output quantity CHECK is   !
!    false on a normal; exit. It is true when X is too close to XOLD.  !
!    In a minimization algorithm, this usually signals convergence and !
!    can be ignored. However, in a zero-finding algorithm the calling  !
!    program should check whether the convergence is spurious.         !
!                                                                      !
!    Called by:       NEWT                                             !
!                                                                      !
!    Calls:           FUNC                                             !
!                                                                      !
  integer :: n
  logical :: check
  real(dp) :: f, fold, stpmax, g(n), p(n), x(n), xold(n), func
  real(dp), parameter :: ALF = 1.e-5, TOLX = 1.e-10
  EXTERNAL func
!     USES func

  integer :: i
  real(dp) :: a,alam,alam2,alamin,b,disc,f2,fold2,rhs1,rhs2,slope, &
          sum,temp,test,tmplam
  real(dp) :: zero,one
  zero=0.d0
  one=1.d0
  check=.false.
  sum=zero
  do    i=1,n
    sum=sum+p(i)*p(i)
  enddo
  sum=sqrt(sum)
  if(sum > stpmax)then
    do   i=1,n
      p(i)=p(i)*stpmax/sum
    enddo
  endif
  slope=0.
  do   i=1,n
    slope=slope+g(i)*p(i)
  enddo
  test=0.
  do   i=1,n
    temp=abs(p(i))/max(abs(xold(i)),one)
    if(temp > test)test=temp
  enddo
  alamin=TOLX/test
  alam=1.
1 continue
  do   i=1,n
    x(i)=xold(i)+alam*p(i)
  enddo
  f=func(x)
  if(alam < alamin)then
    do   i=1,n
      x(i)=xold(i)
    enddo
    check=.true.
    return
  else if(f <= fold+ALF*alam*slope)then
    return
  else
    if(alam == 1.)then
      tmplam=-slope/(2.*(f-fold-slope))
    else
      rhs1=f-fold-alam*slope
      rhs2=f2-fold2-alam2*slope
      a=(rhs1/alam**2-rhs2/alam2**2)/(alam-alam2)
      b=(-alam2*rhs1/alam**2+alam*rhs2/alam2**2)/ &
            (alam-alam2)
      if(a == zero)then
        tmplam=-slope/(2.*b)
      else
        disc=b*b-3.*a*slope
        tmplam=(-b+sqrt(disc))/(3.*a)
      endif
      if(tmplam > .5*alam)tmplam=.5*alam
    endif
  endif
  alam2=alam
  f2=f
  fold2=fold
  alam=max(tmplam,.1*alam)

  goto 1

end subroutine lnsrch

!=======================================================================
!=======================================================================
subroutine fdjac(n,x,fvec,NP,df)
  use param_m, only: dp
  integer :: n,NP
  real(dp) :: df(NP,NP), fvec(n), x(n)
  real(dp), parameter :: EPS = 1.e-7
!     USES funcv
  integer :: i,j
  real(dp) :: h,temp,f(NP)
  do   j=1,n
    temp=x(j)
    h=EPS*abs(temp)
    if(h == 0.)h=EPS
    x(j)=temp+h
    h=x(j)-temp
    call funcv(n,x,f)
    x(j)=temp
    do   i=1,n
      df(i,j)=(f(i)-fvec(i))/h
    enddo
  enddo
  return
end subroutine fdjac

!=======================================================================
!=======================================================================
real(dp) function fffmin(x)
  use param_m, only: dp
  use trans_m, only: newt_f, newt_n
  real(dp) :: x(*)
!     USES funcv
  integer :: i
  real(dp) :: sum
  call funcv (newt_n,x,newt_f)
  sum=0.
  do   i=1,newt_n
    sum=sum+newt_f(i)**2
  enddo
  fffmin=0.5*sum
  return
end function fffmin

!=======================================================================
!=======================================================================
subroutine ludcmp(a,n,NP,indx,d)
  use mpi_m
  use param_m, only: dp
  integer :: icall_count
  integer :: n,NP,indx(n)
  real(dp) :: d, a(np,np)
  real(dp), parameter :: TINY = 1.0e-20

  integer :: i,imax,j,k
  real(dp) :: aamax,dum,sum,vv(NP),zero
  save icall_count !-YuP Counting calls to subroutine

  zero=0.d0
  d=1.
  imax=1 ! YuP-2011: added. Will be re-defined.
  do  i=1,n
    aamax=0.
    do   j=1,n
      if (abs(a(i,j)) > aamax) aamax=abs(a(i,j))
    enddo
    if (aamax == zero) then
      icall_count=icall_count+1 !-YuP Counting calls
      if (lserial) write(*,*) 'singular matrix in ludcmp',icall_count
      aamax=TINY ! YuP-2011: added
    endif
    vv(i)=1./aamax
  enddo
  do  j=1,n
    do   i=1,j-1
      sum=a(i,j)
      do   k=1,i-1
        sum=sum-a(i,k)*a(k,j)
      enddo
      a(i,j)=sum
    enddo
    aamax=0.
    do i=j,n
      sum=a(i,j)
      do k=1,j-1
        sum=sum-a(i,k)*a(k,j)
      enddo
      a(i,j)=sum
      dum=vv(i)*abs(sum)
      if (dum >= aamax) then
        imax=i
        aamax=dum
      endif
    enddo
    if (j /= imax)then
      do   k=1,n
        dum=a(imax,k)
        a(imax,k)=a(j,k)
        a(j,k)=dum
      enddo
      d=-d
      vv(imax)=vv(j)
    endif
    indx(j)=imax
    if(a(j,j) == zero)a(j,j)=TINY
    if(j /= n)then
      dum=1./a(j,j)
      do   i=j+1,n
        a(i,j)=a(i,j)*dum
      enddo
    endif
  enddo
  return
end subroutine ludcmp

!=======================================================================
!=======================================================================
subroutine lubksb(a,n,np,indx,b)
  use param_m, only: dp
  integer :: n,np,indx(n)
  real(dp) :: a(np,np),b(n)
  integer :: i,ii,j,ll
  real(dp) :: sum,zero
  zero=0.d0
  ii=0
  do   i=1,n
    ll=indx(i)
    sum=b(ll)
    b(ll)=b(i)
    if (ii /= 0)then
      do   j=ii,i-1
        sum=sum-a(i,j)*b(j)
      enddo
    else if (sum /= zero) then
      ii=i
    endif
    b(i)=sum
  enddo
  do   i=n,1,-1
    sum=b(i)
    do   j=i+1,n
      sum=sum-a(i,j)*b(j)
    enddo
    b(i)=sum/a(i,i)
  enddo
  return
end subroutine lubksb

end module tdtravct_mod
