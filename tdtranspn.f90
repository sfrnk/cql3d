module tdtranspn_mod
  use tdtravct_mod, only: tdtravct
  use tdtrvtor_mod, only: tdtrvtor
  use tdtrwtl_mod, only: tdtrwtl
  implicit none
  private
  public :: tdtranspn

contains

subroutine tdtranspn(k)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use dist_m
  use equil_m
  use fpcoef_m
  use solver_m
  use source_m
  use trans_m
  use mpi_m
  use param_m, only: dp
  integer, intent(in) :: k  ! general species
  integer :: i, icntsww, icoeff, ieq, ifirst, ihalf, ii, indexsww, inew, ipassbnd, &
    iyy, j, kku, kprofile, l, npair, nrow
  integer :: icsr(lrz+1)    ! first coefficient of each surface
  real(dp) :: cc0, ccm, ccmm, ccp, sum10, sum1m, sum1p, wj1
  logical :: lcons,lsum,lpair
  include 'trans.h'
  save ifirst
  data ifirst /1/
!..............................................................
!     Radial transport matrix coefficients are generated in
!     CSR format, to be added to the velocity space coefficients
!     for full 2DVel-1Drho matrix prepartory to solution by iterative
!     sparse-matrix methods:    soln_method="it3drv".
!     "l" is the index for the radial mesh bins.
!     It is called for each general species in turn, from k=1 (only with
!     precond="lu"; "ilut" is for one species). !SF[2026-12-28]
!     tdtranspn provides an alternative (new) soln method to the
!     splitting soln implemented in tdtransp.
!     BH071105
!.......................................................................
!     f is still that of the previous step for all species if k=1.
  if (k == 1) then
    !$omp parallel do if(precond == "lu" .and. lrors > 1) private(l)
    do l=1,lrors
      fvn(:,:,1:ngen,l)=f(:,:,1:ngen,l)
    enddo
    !$omp end parallel do
  endif
!..............................................................
!     The distribution from the previous time step resides in
!     fvn(i,j,k,l).  This is now (071111) defined on the complete
!     velocity mesh (ipacktp=0,  see tdtrmuy.f90).
!     Finite difference equations have been constructed for a radial
!     diffusion + advection equation as given in the cql3d manual.
!     At each time step, the radial advection term is chosen to
!     keep the density of the diffusing particles near to a specified
!     target radial profile [see cqlinput_help and tdtravct.f90].
!     For the j=1 (v=0) points, only the equation of the theta=pi
!     (i=iy) point has transport terms: the sum over all theta. The
!     other theta points are set equal to f(i=iy,j=1, l) in the
!     velocity-space setting of coefficients (in impavnc0.f90).
!     [lbdry()="conserv", "consscal", or "conscalm"]
!     For each theta point (i) on the mesh at the outermost
!     radial bin (l=lrz), there is a smallest minor radius
!     l_lower(i) with corresponding i mesh point.
!     [Presently, only use ymesh="fixed_y" (not "fixed_mu) is fully
!     implemented, which gives l_lower(i)=1.]
!     Boundary conditions, as in tdtrsweep: zero-radial-flux at the
!     inner edge of the rya(l=l_lower(i)) radial bin. At the outer edge,
!     the surface l=lrz has no radial terms, and its f is the boundary
!     value; or, with f_bc_out >= 0, it has, and the flux through its
!     outer face follows from f_bc_out (betrop in trans.h).
!     !SF[2026-12-28]
!
!     At the outer radius, l=lrz, the trapping fraction is
!     greater than towards the magnetic axis.  Therefore, some of the
!     i-points will transform from trapped particles (for which
!     the distribution is symetric about theta=pi/2) to passing
!     particles.  At these radii, given by l=lpt(i), the trapped
!     particles at l.ge.lpt,  with given i, are connected (bound) to
!     corresponding transitting particle distributions at l=lpt-1
!     in the co-  and counter-dirns, and there is a special equation for
!     f(i,j,k,l=lpt(i)).  At other points in i,j,l space,
!     a simple 3-point difference equation holds connecting distrns
!     at l-1,l,l+1, for each i,j. [However, the passing particles
!     at lpt(i)-1 with i.gt.iyh are connected to trapped particles
!     at lpt(i) with i.lt.iyh.]
!..............................................................
!.......................................................................
!  Copy fvn to frn as in tdtransp, although they are now on same grid
!.......................................................................

  if (k == 1) call tdtrvtor(fvn,frn)

!..............................................................
!     Generate advection coefficients - then determine the
!     Chang-Cooper weights (radial direction).
!     Presently only set up for 1 general species,
!       except for pinch.eq."disabled" (adv()=0.).
!..............................................................
  if (k == 1) then
    kprofile=kelecm
    if (niong /= 0) kprofile=kionm(1)
    if (colmodl == 0) kprofile=1
    call tdtravct(frn,kprofile,1)  !Obtain d_r advection coeffs
                                   !No-op if pinch="disabled"
    call tdtrwtl              !  Sets all dl(,,,)=0.5
  endif
!.......................................................................
!.......................................................................
!  Following do loop setup from impavnc0 might be expanded for
!  other cases.  Use same eqn order as impavnc0 in full radius
!  calcs, for compatibility of the resulting CSR matrix.
!.......................................................................
!.......................................................................
!.......................................................................
!  ipofi(i,l)  (Iprime, i.e., indexsww) of i; set up this array.
!  That is, ipofi(i,l) gives the indexsww value corresponding to
!  to each i, i=1,iy.  For i within the neg v-par trapped region,
!  it uses the the indexsww for theta at symmetic points about y=pi/2.
!  The ipofi(i,l) variable facilitates calculation of corresponding
!  (i.e., given i,j)equation numbers displaced by one radial
!  mesh point.
!  It also simplifies radial differencing for each i up to the
!  flux surface where l=lpt(i) [if such condition
!  exists].
!  Recall that i counts counter-clockwise in the vpar-vperp plane,
!    i.e., in the direction of increasing pitch angle theta.
!    ipofi(1,l) will be = inew_(l)-1, ipofi(inew_(l),l)=inew_(l).
!  The indexsww values are as in subroutine impavnc0.
!.......................................................................
  if (ifirst == 1) then

    do l=1,lrz
      itl=itl_(l)
      itu=itu_(l)
      iyh=iyh_(l)
      iyy=iy_(l) !-YuP-101215: Don't use iy=; it is shared (input_m)
                 ! Don't let overwrite the cqlinput value!
      if (itl < iyh ) then
        inew=iyh + itl - 1
        ipassbnd=iyh-itl+1
      else                !i.e., itl=iyh
        inew=iyy
        ipassbnd=0       !i.e., no trapped region for iyh=itl.
                         !      however, this case not checked out.
      endif

      do i = 1,iymax
        ipofi(i,l)=0
      enddo
      ihalf=0
      icntsww=1
      if (iyh == itl) icntsww=0
      do  indexsww=1,inew
        if(indexsww <= ipassbnd) then
          i=iyh+1-indexsww
          ipofi(i,l)=indexsww
          ipofi(iyy-i+1,l)=indexsww !connects counter-i to co-i
                                   !in the trapped region
        elseif(ihalf == 0) then
          i = itl - icntsww
          ihalf = 1
          ipofi(i,l)=indexsww
        else
          i = itu + icntsww
          ihalf = 0
          icntsww = icntsww + 1
          ipofi(i,l)=indexsww
        endif
      enddo               ! on indexsww
    enddo                  ! on l

    ifirst=0
  endif                     ! on ifirst
!.......................................................................
!  Main loops setting up radial transport coefficients
!.......................................................................
  lcons= lbdry(k) == "conserv" .or. lbdry(k) == "consscal" &
    .or. lbdry(k) == "conscalm"
!     The number of coefficients of each surface: so each has its place
!     in the CSR arrays, and threads can work on different surfaces.
  if (l2own >= l1own) icsr(l1own)=1
  do l=l1own,l2own
    if (l > ltrend) then
      icsr(l+1)=icsr(l)+inewjx_(l)
    else
      npair=0
      do i=1,iy_(l)
        if (l > 1 .and. l == lpt(i) .and. (i <= iyh_(l) .or. i > itu_(l) &
          .or. itl_(l) == iyh_(l))) npair=npair+1
      enddo
      nrow=3
      if (l == 1 .or. l == lrz) nrow=2
      icsr(l+1)=icsr(l)+inew_(l)+(jx-1)*(inew_(l)*nrow+npair)
      if (lcons) icsr(l+1)=icsr(l+1)+nrow-1
    endif
  enddo

  !$omp parallel do if(precond == "lu" .and. l2own > l1own) schedule(dynamic) &
  !$omp&  private(l,ieq,icoeff,iyy,inew,ipassbnd,j,ihalf,icntsww,indexsww,i,ii,kku, &
  !$omp&  ccm,ccmm,cc0,ccp,lpair,lsum,sum1m,sum10,sum1p,wj1)
  do l=l1own,l2own   !loop over flux surfaces of this MPI rank

    ieq=ieq_(l)-1       !equation counter
    icoeff=icsr(l)-1    !CSR coefficient counter
    itl=itl_(l)
    itu=itu_(l)
    iyh=iyh_(l)
    iyy=iy_(l)
!.......................................................................
!     define effective number of unknowns in the theta direction and
!     resulting band widths
!     see below for comments on inew, etc.
!.......................................................................
!BH071029:  During work on 3d fully-implicit solve, found a problem
!BH071029:  with iyh=itl cases.  Fixing this case, and moving ipassbnd
!BH071029:  setting to here [See further notes below for ipassbnd]:
!BH071029:  [But subsequently found had problems with iyh=itl elsewhere
!BH071029:  in the code, so suggest bigger rya(1) or iy for time being.]

    if (itl < iyh ) then
      inew=iyh + itl - 1
      ipassbnd=iyh-itl+1
    else  !i.e., itl=iyh
      inew=iyy
      ipassbnd=0  !i.e., no trapped region for iyh=itl.
                  !      however, this case not checked out.
    endif

    do j=1,jx
      ihalf=0
      icntsww=1
      if (iyh == itl) icntsww=0
!..................................................................
!     indexsww is the major loop over I (theta).
!..................................................................
      do indexsww=1,inew
        if(indexsww <= ipassbnd) then
          i=iyh+1-indexsww
        elseif(ihalf == 0) then
          i = itl - icntsww
          ihalf = 1
        else
          i = itu + icntsww
          ihalf = 0
          icntsww = icntsww + 1
        endif

        ieq=ieq+1
        iar_csr(ieq)=icoeff+1   !Coeff counter at beginning of row

!             index for scaling of coeffs (saved in impavnc0):
        if (soln_method == "itsol" .or. soln_method == "itsol1" &
           .or. soln_method == "direct") then
          kku=ieq+(k-1)*iyjx_(l)  !-YuP-> version from impavnc
        else
          kku=ieq-(ieq_(l)-1)+(k-1)*iyjx_(l)
        endif

!             Radial coupling of this point: ccm to l-1 (ccmm to l-1 at
!             the mirror angle ii), cc0 to l, ccp to l+1.
        if (l <= ltrend) then
          ii=iyy+1-i
          ccm=0.d0
          ccmm=0.d0
          if (l < lrz) then
            cc0=betrp(i,l)
            ccp=alprp(i,l)
          else
            cc0=betrop(i)
            ccp=0.d0
          endif
          if (l > 1) then
            ccm=gamrp(i,l)
            if (l == lpt(i)) then !at inner radius for trapping
                                  !at the given i: couple to
                                  !passing at smaller l.
              ccm=0.5*gamrp(i,l)
              ccmm=0.5*gamrp(ii,l)
              if (l < lrz) then
                cc0=0.5*(betrp(i,l)+betrp(ii,l))
              else
                cc0=0.5*(betrop(i)+betrop(ii))
              endif
            endif
          endif
        endif
        lpair= l > 1 .and. l <= ltrend .and. l == lpt(i)

!             j=1 (v=0), conservative cases: impavnc0 replaces the last
!             equation (i=iyy) by the sum of the equations of all i, and
!             sets f(i)=f(iyy) by the others. So the last equation also
!             gets the radial terms of all i. !SF[2026-12-27] It had only
!             the terms of i=iyy, and only for lbdry="conserv".
!             !SF[2026-12-28] The terms are weighted as in impavnc0.
        lsum= j == 1 .and. lcons .and. l <= ltrend
        if (lsum) then
          if (indexsww == 1) then
            sum1m=0.d0
            sum10=0.d0
            sum1p=0.d0
          endif
          wj1=cynt2(i,l)
          if (indexsww <= ipassbnd) wj1=2.d0*wj1
          sum1m=sum1m+wj1*(ccm+ccmm)
          sum10=sum10+wj1*cc0
          sum1p=sum1p+wj1*ccp
          ccm=sum1m
          cc0=sum10
          ccp=sum1p
          lpair=.false.
        endif

        if (l <= ltrend) then

          if (j == 1 .and. .not.(lsum.and.indexsww == inew)) then
            icoeff=icoeff+1
            ar_csr(icoeff)=0.
            jar_csr(icoeff)=ieq
          else
            if (l > 1) then
              icoeff=icoeff+1
              ar_csr(icoeff)=-scal(kku,l)*ccm
              jar_csr(icoeff)=ieq_(l-1)-1+ &
                           (j-1)*inew_(l-1)+ipofi(i,l-1)
            endif
            if (lpair) then
              icoeff=icoeff+1
              ar_csr(icoeff)=-scal(kku,l)*ccmm
              jar_csr(icoeff)=ieq_(l-1)-1+ &
                           (j-1)*inew_(l-1)+ipofi(ii,l-1)
            endif
            icoeff=icoeff+1
            ar_csr(icoeff)=scal(kku,l)*cc0
            jar_csr(icoeff)=ieq
            if (l < lrz) then
              icoeff=icoeff+1
              ar_csr(icoeff)=-scal(kku,l)*ccp
              jar_csr(icoeff)=ieq_(l+1)-1+ &
                              (j-1)*inew_(l+1)+ipofi(i,l+1)
            endif
          endif

        else   !l=lrz without transport (f_bc_out < 0): just the velocity
               !distribution as boundary condition.
               !Put placeholders in the CSR matrix

          icoeff=icoeff+1
          ar_csr(icoeff)=0.0
          jar_csr(icoeff)=ieq

        endif

!     ~  i,iar_csr(ieq),jar_csr(icoeff),ar_csr(icoeff)

      enddo    ! on indexsww

    enddo       ! on j
    if (icoeff+1 /= icsr(l+1)) STOP 'tdtranspn: number of coefficients'

  enddo         ! on l
  !$omp end parallel do

!  Final element for CSR storage
  if (l2own >= l1own) iar_csr(ieq_(l2own)+inewjx_(l2own))=icsr(l2own+1)

  return
end subroutine tdtranspn

end module tdtranspn_mod
