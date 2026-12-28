!
!
subroutine impavnc0(kopt)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use dist_m
  use fpcoef_m
  use mpi_m
  use solver_m
  use timers_m
  use trans_m
  use work_m
  use param_m, only: dp, sp
  implicit none
  integer :: kopt
  integer :: i, i1, i2, ibandpieq, ibandto, icntsww, icoeff, icoeff_est, &
    icoeff_est_tot, icon, icount, icount_ampf, idist_itl, idist_itu, idistl, idistr, &
    ieq, ieq_tot, ieqp, ierr, ierr_csr, ifirst_lr, ihalf, iii, ilast_lr, inbrhs, &
    indexsww, inew, inew1, inewjmax, inewjx, inewmax, info, inr, iout, ipassbnd, &
    istat, iunit, j, jcont, k, kku, krylov1, l1, l2, lenabd, lenalu, lfil0, ll, lowd, &
    maxits, mbloc, md1abd, ml, ml_a, mlmax, mu, mu_a, mumax, n_rows_a, nabd, nadjoint, &
    neq, nvar
  real(dp) :: alambda, epsilon, fh0m, fh0p, fhm0, fhp0, flop, permtol, twopi2, xnorm, &
    z00, zrhsj1

!.................................................................
!     Impose unicity point at u=0 as boundary condition
!
!     kopt=0:
!     This routine advances the Fokker-Planck equation one time step
!     for the implicit case (implct=enabled)
!     (IMPAVNC0 calls IMPCHK which differentiates the solution and
!     compares it with the r.h.s of the advanced F.P. equation to
!     check for accuracy)
!     kopt=2: Coding still needed.  See achiefn.f comments.
!     kopt=3:
!     Calc h and g functions for iterative Amp-Far eqn solve
!.................................................................

  include 'advnce.h'

!BH080303    Using f95 intrinsic subroutine, cpu_time
  real(sp) :: tm1,tm(2)    !Dclrtns for lf95 ETIME(). See man etime.

  character(8) :: alloc, factor, dalloc
  real(dp) :: zavarj1(iymax+4)
  integer :: ijaj1(iymax+4)
  !YuP[2021-03-11] Changed iy-->iymax in declarations
  !(just in case if iy is changed by iy=iy_(l_) somewhere)
  real(dp) :: zmatcont(12)
  integer :: janelt(12)
  character(1) :: transpose

!     Sparse matrix by rows, for lu_method="umfpack" !SF[2026-12-27]
  integer, allocatable, save :: ialu(:),jalu(:)
  real(dp), allocatable, save :: aalu(:)
!     smeth: soln_method, but "direct" with precond="lu", which sets up
!     the matrix as for the direct solver. lprlu: precond="lu" is used.
!     lall3d: same, for all surfaces together. !SF[2026-12-27]
  logical :: lsparse,lprlu,lall3d
  character(8) :: smeth

!.................................................................
!     matrix declared as pointer
!     need inewjmax in common to use with pointer
!.................................................................
  integer :: ipivot(iymax*jx) ! output of subr.dgbtrf(). No need to save.
  real(dp),dimension(:,:),allocatable :: abd !(md1abd,inewjx) md1abd=3*(iymax+3)+1
  real(dp) :: ampfda(0:iymax,jx),ampfdd(0:iymax,jx)

  integer :: icount_imp   !Counter for calls to impavnc0
  data icount_imp/0/
  save inewmax, mlmax, mumax, icount_imp, icoeff, ieq, &
       ieq_tot, icoeff_est, icoeff_est_tot

  twopi2=twopi*twopi
  lprlu= soln_method /= "direct" .and. precond == "lu"
  lall3d= lprlu .and. (soln_method == "it3dv" .or. &
    soln_method == "it3drv")
  smeth=soln_method
  if (lprlu) smeth="direct"
!.......................................................................
!     Indicate progress of code
!.......................................................................

!     icount_imp counts total calls to impavnc0 (from achiefn).
!     At each time step: first call to impavnc0 is with lr_=1.
!     ifirst_lr=1 indicates lr_=1 call (otherwise ifirst_lr=0).
!     ilast_lr=1 indicates lr_=lrz call (otherwise ilast_lr=0).

! Not used anymore      icount_imp=icount_imp+1
  ifirst_lr=0
  ilast_lr=0
  if (l_ == 1 .or. lrz == 1) ifirst_lr=1
  if (l_ == lrz) ilast_lr=1

!.......................................................................
!     nadjoint is set = 0, to remove effect of Olivier Sauter's adjoint
!        operator changes for this subroutine.   This is not checked
!        out for iterative solve.  Sauter has used it with the
!        soln_methed="direct" solve, in bootstrap current calculations
!        (O.Sauter, C. Angioni, and Y.R. Lin-Liu, Pop 66, 2834 (1999).
!.......................................................................

  nadjoint=0

!.......................................................................
!     icount_ampf is a counter for the ampfmod case
!.......................................................................

  icount_ampf=1

!.......................................................................
!     define effective number of unknowns in the theta direction and
!     resulting band widths
!     see below for comments on inew, etc.
!.......................................................................

  itl=itl_(l_)
  itu=itu_(l_)

  iyjx=iyjx_(l_) !YuP[2021-03-04]added.
  ![Actually, these two lines are set in tdnflx]
  iyh=iyh_(l_) !YuP[2021-03-04]added. iyh is used in many places below
  !Note that for meshy="fixed_mu" iyh_(l_) can be less than iy/2
  !But don't use iy=iy_(l_) here! It will overwrite iy,
  !which is the namelist value, and iy is used to set dimensions
  !of many arrays.

!BH071029:  During work on 3d fully-implicit solve, found a problem
!BH071029:  with iyh=itl cases.  Fixing this case, and moving ipassbnd
!BH071029:  setting to here [See further notes below for ipassbnd]:
!BH071029:  [But subsequently found had problems with iyh=itl elsewhere
!BH071029:  in the code, so suggest bigger rya(1) or iy for time being.]
  if (itl < iyh) then
    inew= iy_(l_)/2 + itl-1 !YuP[2021-03-04] changed iy-->iy_(l_)
    ipassbnd=iyh-itl+1
  else  !i.e., itl=iyh
    inew= iy_(l_)  !YuP[2021-03-04] changed iy-->iy_(l_)
    ![2021-03-04] for meshy="fixed_mu" iy_(l_) can be less than iy
    ipassbnd=0  !i.e., no trapped region for iyh=itl,
                !as in following case.
  endif
  if (symtrap /= "enabled") then !For CQLP, symtrap has to be "disabled"
    inew=iy_(l_)  !YuP[2021-03-04] changed iy-->iy_(l_)
    !Note that for meshy="fixed_mu" iy_(l_) can be less than iy
    ipassbnd=0 ! for symtrap='disabled'
  endif
  if (nadjoint == 1 .and. symtrap == "enabled") inew=2*itl-1
  if (symtrap /= "enabled" .or. nadjoint == 1) ipassbnd=0

!     On first call to impanvc0, set up some max dimensions
  inewmax=inew
  if (meshy == "fixed_mu".or. manymat == "enabled") then
    do ll=2,lrors
      inew1=iy_(ll)/2+itl_(ll)-1
      ![2021-03-04] for meshy="fixed_mu" iy_(l_) can be less than iy
      if (symtrap /= "enabled") inew1=iy_(ll)
      if (nadjoint == 1 .and. symtrap == "enabled") &
        inew1=2*itl_(ll)-1
      if (inew1 > inewmax) inewmax=inew1
    end do
  endif
  mlmax=inewmax+2 ! YuP: not used?
  mumax=inewmax+2 ! YuP: not used?
  inewjmax=inewmax*jx

  ml=inew+2
  mu=inew+2
  if (symtrap /= "enabled" .and. cqlpmod /= "enabled") then
!     itu+1 contributes to the equation for itl
    ml=inew+3
    mu=inew+3
    mlmax=inewmax+3 ! YuP: not used?
    mumax=inewmax+3 ! YuP: not used?
  endif

  ibandto=ml+mu+1
  inewjx=inew*jx
  navnc=navnc+1
  md1abd= 3*(iymax+3)+1 ! Should be at least 2*ml+mu+1 (see below)
  !Note that for meshy="fixed_mu", iy_(l_) can be less than iy,
  !but here md1abd is used for dimensioning of abd() array

  !YuP[07-2017] Moved this part from micxinit and tdinitl,
  ! as it may depend on k in a multi-species run
  ieq_tot=0
  do ll=1,lrors
    if(symtrap == "enabled") then
      !Number of indep theta pts, for symmetric trapped region
      inew_(ll)=iy_(ll)/2+itl_(ll)-1
    else
      inew_(ll)=iy_(ll) !general case (not symmetric trapped reg.)
    endif
    inewjx_(ll)=inew_(ll)*jx   !Number eqns for ll
    ieq_tot=ieq_tot+inew_(ll)*jx
    if (ll == 1) then
      ieq_(ll)=1
    else  ! Eqn no. at beginning of each flux surface:
      ieq_(ll)=ieq_(ll-1)+inew_(ll-1)*jx
    endif
  enddo
  ieq_(lrors+1)=ieq_tot
  ieq_tot=ieq_(lrors+1)

!BH070419:   ITSOL Add, down to ....
!.................................................................
!     Set size of LAPACK and SPARSKIT2 matrices, and allocate space
!     Probably should move these calcs to it3dalloc.f
!.................................................................

  krylov=50  !Krylov subspace size, see below

  if ( smeth == 'itsol' ) then
    icoeff_est=(iymax+3)*3+(jx-1)*9*inew  !Number of coeffs + abit
    icsrij=icoeff_est
    icsrip=inewjx+1
    icsri2=2*inewjx
    icsrikry=(krylov+1)*inewjx
  endif  !  on smeth.eq.'itsol'

  if ( smeth == 'itsol1' ) then
    lapacki=ml+mu+1
    lapackj=inewjx
    icsrij=lapacki*lapackj
    icsrip=lapackj+1
    icsri2=2*lapackj
    icsrikry=(krylov+1)*lapackj
  endif  !  on smeth.eq.'itsol1'

  if ( smeth == 'it3dv' .and. ifirst_lr == 1 ) then
     ! no transport here
    icoeff_est_tot=0
    do ll=1,lrors
      icoeff_est=(iy_(ll)+2)*3+(jx-1)*9*inew_(ll) !Number coeffs + abit
      icoeff_est_tot=icoeff_est_tot+icoeff_est
    enddo
    icsrij=icoeff_est_tot
    icsrip=ieq_tot+1
    icsri2=2*ieq_tot
    icsrikry=(krylov+1)*ieq_tot
  endif

  if ( smeth == 'it3drv' .and. ifirst_lr == 1 ) then
    icoeff_est_tot=0
    do ll=1,lrors
      icoeff_est=(iy_(ll)+2)*3+(jx-1)*9*inew_(ll) & !Number coeffs + abit
                + 2*inew_(ll)*jx  !  for additional Drr coeffs
      icoeff_est_tot=icoeff_est_tot+icoeff_est
    enddo
    icsrij=icoeff_est_tot
    icsrip=ieq_tot+1
    icsri2=2*ieq_tot ! for jw_ilu(icsri2) can be just ieq_tot ?
    icsrikry=(krylov+1)*ieq_tot
    ! Above gives storage for the velocity space coeffs.
    ! Additional storage is needed for the radial coeff matrix
    ! This data will be stored in ar_csr, jar_csr, iar_csr
    icsrijr=ieq_tot*3   ! roughly .le.3 coeffs per equation
    ! Also require larger matrix to contain the CSR addition of
    ! the velocity and radial space coeff matrices.
    icsrijc=icsrij+2*ieq_tot !sum of a_csr and off-diagon. ar_csr
  endif

!     Largest possible size: ilut keeps up to lfil elements in each row
!     of L and of U, and the diagonal. Memory is only taken for the part
!     that is used. !SF[2026-12-27] Was at least 50 million.
  iwk_ilu=min(dble(icsrip)*(2*min(lfil,icsrip)+1)+2.d0,2.1d9)

!     Allocate it3d related storage [No-op for soln_method='direct']

  if(smeth /= 'direct') then
    if(allocated(rhs0)) then  !-YuP  New logic for allocation
      ! rhs0 and other arrays are already allocated => do nothing
    else ! Not allocated yet
      call it3dalloc
    endif
  endif

!     So, no confusion:
  if (smeth == 'itsol1') &
                   call bcast(abd_lapack(1,1),zero,icsrij)

  if (smeth == 'itsol' .or. smeth == 'itsol1') then
    call bcast(a_csr(1),zero,icsrij)
    call ibcast(ja_csr(1),0,icsrij)
    call ibcast(ia_csr(1),0,icsrip)
  elseif (smeth == 'it3dv') then
    if (ifirst_lr == 1) then
      call bcast(a_csr(1),zero,icsrij)
      call ibcast(ja_csr(1),0,icsrij)
      call ibcast(ia_csr(1),0,icsrip)
    endif
  elseif (smeth == 'it3drv') then
    if (ifirst_lr == 1) then
!BH080429   Problem:  ipofi only calculated once in code, in tdtranspn.
      call bcast(a_csr(1),zero,icsrij)
      call ibcast(ja_csr(1),0,icsrij)
      call ibcast(ia_csr(1),0,icsrip)
      call bcast(ar_csr(1),zero,icsrijr)
      call ibcast(jar_csr(1),0,icsrijr)
      call ibcast(iar_csr(1),0,icsrip)
      call bcast(ac_csr(1),zero,icsrijc)
      call ibcast(jac_csr(1),0,icsrijc)
      call ibcast(iac_csr(1),0,icsrip)
    endif
  endif

!     Copy current distribution into f_..   YuP: moved to tdchief:

!..................................................................
!     Logic for allocation/deallocation
!..................................................................

!     allocate once for all time-step

!-YuP  C--MPIREPLACE_ALLOC
!-YuP: Now allocation is based on first call to impavnc0
!     Special case for multiple calls at n=nstop
     !-YuP  Problem: called during first iteration of eflditer;
     ! Should be after last nefiter iteration (which is unknown).
     ! Not really necessary to allocate at last time step?

!     deallocate once at last time-step
!-YuP C--MPIREPLACE_DEALLOC !-YuP: no deallocation anymore

!..................................................................
!     Allocate space for abd and ipivot.
! YuP-101231  New logic for allocation:
! simply check whether the array is already allocated or not.
!..................................................................
  lsparse= smeth == 'direct' .and. &
    (lu_method == 'umfpack' .or. lprlu)
  if (lsparse) then
    !At most 12 coeffs in a row, except inew+1 in one row for j=1.
    lenalu=12*inewjx+iymax+4
    if (allocated(jalu)) then
      if (size(jalu) < lenalu .or. size(ialu) < inewjx+1) &
        deallocate(ialu,jalu,aalu)
    endif
    if (.not.allocated(jalu)) &
      allocate(ialu(inewjx+1),jalu(lenalu),aalu(lenalu))
  elseif (smeth == 'direct'.or.smeth == 'itsol1') then
    lenabd=md1abd*inewjmax
    if(md1abd < (2*ml+mu+1))then
      STOP 'impavnc0/direct: md1abd.lt.(2*ml+mu+1) detected. stop'
    endif
    if(iyjx < inewjx)then
      write(*,*)'iyjx,inew*jx,inewjx_(l_)=',iyjx,inewjx,inewjx_(l_)
      STOP 'impavnc0/direct: iyjx.lt.inewjx detected. stop'
    endif
    if(size(rhs) < inewjx)then
      STOP 'impavnc0/direct: size(rhs).lt.inewjx detected. stop'
    endif
    if(ALLOCATED(abd))then
     ! abd and ipivot are already allocated => do nothing
      abd=zero !YuP[2019-04-24] was absent
      ipivot=0 !YuP[2019-04-24] was absent
    else ! Not allocated yet
      ![2019-04-24] abd() is used in subr.dgbtrf and dgbtrs with dims abd(md1abd,inewjx)
      !So changing allocation to
      allocate(abd(md1abd,inewjx),STAT=istat) !YuP[2019-04-24] !Big size ~3*jx*iy^2
      ![2019-04-24] The problem is - inewjx may change from one flux surface
      ! to another, and that is what inewjmax was trying to account for
      !(it is the maximum of inew*jx = (iyh+itl-1)*jx over all flux surfaces).
      ! However, notice that impavnc0 is called sequentially
      ! starting from ll=1 (smallest rho) to larger rho, and the region
      ! with passing particles is gradually reduced,
      !  i.e., inew=(iyh+itl-1) is reduced.
      ! Then, we can use the abd() storage defined during very 1st call,
      ! i.e., during ll=1 call, when inew*jx is largest.
      abd=zero
      ipivot=0 !call ibcast(ipivot,0,iyjx)
     ! will preset the values to zero in loop k=1,ngen
    endif
  endif ! on soln_method= direct or itsol1

!.................................................................
!     loop over all time advanced (general) species..
!.................................................................

  do k=1,ngen

!..................................................................
!     if (colmodl.eq.4) f(i,j,ngen,l_) contains a drifting Maxwellian
!     whose momentum corresponds to that of the general electron
!     species contained in f(i,j,kelecg,l_);
!     the purpose of this species is to cool the general electrons
!     without absorbing net momentum;
!     the species is treated as a background or fixed field and is
!     updated only with respect to its momentum if the general
!     electron species momentum changes during the time step.
!..................................................................

    if (colmodl == 4 .and. k == ngen) cycle

!.................................................................
!     normalized time step..
!.................................................................

    rbgn=1./dtreff

!.................................................................
!     The routine coefstup(k) does the following:
!     Preset all coefficients to zero. da, db, and dc are the three
!     coefficients associated with the velocity (v) flux while
!     dd, de, df are associated with the theta flux. The contribution
!     from the Krook operator (cah(i,j)*f(i,j,l_)) is stored in cah.
!     Note cah does not contribute to da through df. These six
!     coefficients incorporate only wave-particle, collisional and
!     d.c. electric field effects. The ion source is represented
!     through so(i,j).
!     The routine coefstup(k) adds into the above arrays all the
!     relevant physics.
!.................................................................

    call tmr_start(kt_coefstup)
    call coefstup(k)
    call tmr_stop(kt_coefstup)

!.................................................................
!     The matrix is factorized at every call. A factorization is used
!     again only by the second solve for ampfmod="enabled" (kopt=3),
!     which follows on the same surface: see go to 10 below.
!     SF[2026-12-27] With ncoef>1 and ngen=1, the factorization of the
!     previous time step was used, but only the one of the last solved
!     surface is kept: f was NaN after two steps.
!.................................................................

    factor="enabled"

!.................................................................
!     The coefficients of the equation are currently defined on the
!     same mesh as the distribution function f. The fluxes are best
!     defined (from the point of view of differencing and particle
!     conservation) on mid meshpoints. We undertake here to
!     interpolate the coefficients as needed to either (i,j+1/2)
!     (velocity flux) or to (i+1/2,j) (theta flux).
!     Finally to enforce boundary conditions (zero flux in general
!     except at the pass/trapped boundary) certain coefficients
!     are zeroed out or suitably averaged at specific mesh points.
!     The numbers 1,2,3 appearing in the calls below signify
!     which coefficient is being treated.

!     first the velocity flux..
!.................................................................

    call tmr_start(kt_coefmid)
    call coefmidv(da,1)
    call coefmidv(db,2)
    call coefmidv(dc,3)

!.................................................................
!     the theta flux..
!.................................................................

    call coefmidt(dd,1)
    call coefmidt(de,2)
    call coefmidt(df,3)

!.................................................................
!     The differencing is done ala Chang and Cooper as generalized
!     by Karney to 2-D. This requires defining a couple of arrays
!     di(i,j,k,l_) and dj(i,j,k,l_) which are used to define f
!     at mid mesh points:
!     to wit f(i,j+1/2,k,l_)=f(i,j+1,k,l_)*(1.-dj(i,j,k,l_))+
!     f(i,j,k,l_)*dj(i,j,k,l_). Similarly for theta.
!     The routines coefwtj and coefwti are used to
!     determine the dj and di arrays.
!.................................................................

    call coefwtj(k)
    call coefwti(k)
    call tmr_stop(kt_coefmid)

!.................................................................
!     Loop-back point for ampfmod calculations
!.................................................................

10  continue
    call tmr_start(kt_assemble)

!.................................................................
!     Proceed to setup coeffs and call the Gaussian elimination routine.
!     i indexes theta, j indexes speed and ieq keeps a running total. It
!     is necessary to separate out the various boundary equations
!     from the the inner 9-point equation. Boundary equations can
!     involve from 1 to 12 points (or unknowns) depending on location
!     in velocity space.  In addition, lbdry(k)='conserv'.or.'consscal'
!     is a special case at j=1 involving inew unknowns.

!     ieq will keep track of which equation is being considered
!     below. This defines the row of the matrix being inverted. The
!     theta mesh points (index i) are incremented in the inner
!     loop.
!.................................................................

    if (smeth == "itsol" .or. smeth == "itsol1" &
        .or. smeth == "direct") then
      ieq=0
      icoeff=0         !  CSR coefficient storage counter (ITSOL)
    elseif(smeth == 'it3dv' .or. smeth == 'it3drv') then
       ! reset counters only at first flux surface on new time-step
      if ( ifirst_lr == 1 ) then
        ieq=0
        icoeff=0      !  CSR coefficient storage counter
      endif
    endif

!.................................................................
!     abd is the band matrix in a format expected by the sgbtrf routine.
!     That is, if a(i,j) is the matrix to invert, we have:
!     abd(iband+i-j,j) = a(i,j), with iband = ml+mu+1=total bandwidth
!     As if each column is moved up/down such that each diagonal element
!     is at abd(iband,j).  NOTE:  i,j in this comment designate the row
!     and column, respectively, of the general matrix a(,) to be
!     inverted, not the velocity space locations.
!
!     if factor .eq. "enabled" then we have to recompute the entire
!     matrix in preparation for factorization. Otherwise all
!     that has to be done is to recompute the r.h.s.  - The
!     code has to be called with factor .eq. "enabled" before it
!     can be called with factor="disabled".
!
!     See below for comments on unknowns numbering
!.................................................................

    if (factor == "disabled") then   !Using prior factorization...


!.......................................................................
!               Modification for ampfmod.eq."enabled" to obtain Kupfer
!               g funtion.
!               This code section only to be used for factor.eq.disabled
!.......................................................................

      if (ampfmod == "enabled".and. kopt == 3 .and.icount_ampf == 2 &
           .and.cqlpmod /= "enabled" .and. k == kelec) then
!
!BH140101: RHS from BA coeffs for tor E field
!
        if (lcetx /= l_) call coefefld
        call bcast(ampfda,zero,SIZE(ampfda))
        call bcast(ampfdd,zero,SIZE(ampfdd))

!   Set up the ampfda/ampfdd coeffs, and shift to bin bndries
!   (Following coefedad, and above.  See, also, 131231 notes.)
!   (Could dimension by 1:lrz also, and set up once for all l_.)
        do j=1,jx
          do i=1,iy_(l_) !YuP[2021-03-04]
             ![2021-03-04] for meshy="fixed_mu" iy_(l_) can be less than iy
            ampfda(i,j)=bnumb(k)/fmass(k)*cex(i,j)*300.d0
            ampfdd(i,j)=bnumb(k)/fmass(k)*cet(i,j)*300.d0
            ! Note: cex and cet coeffs are 0 in the trapped cone.
          enddo
        enddo
        call coefmidv(ampfda,1)
        call coefmidt(ampfdd,1)


        ipassbnd=iyh+1-itl ! here: ampfmod case
        if (symtrap /= "enabled") ipassbnd=0  ! here: ampfmod case
        do j=1,jx
          ihalf=0
          icntsww=1
          if (iyh == itl) icntsww=0
          if (symtrap /= "enabled") icntsww=itl-iyh
          do indexsww=1,inew
            ieq=ieq+1
            if(j == 1)then !YuP: for 'g' function, should be true for any lbdry
              rhs(ieq)=0.d0 !for 'g' function, it should be true for any lbdry
            else ! YuP: j>1, any lbdry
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

              !For scal(neq,l_) :
              neq=ieq+(k-1)*iyjx   ! for multiple species (k.gt.1)

              alambda= vptb(i,lr_) ! ZOW or Hybrid-FOW

              fh0p=fh(i,j+1,1,l_)+fh(i,j,1,l_)
              fh0m=fh(i,j,1,l_)+fh(i,j-1,1,l_)
              fhp0=fh(i+1,j,1,l_)+fh(i,j,1,l_)
              fhm0=fh(i,j,1,l_)+fh(i-1,j,1,l_)
!BH170407  Following had very small effect on a test (see a_change.h),
!BH170407  and have concern it could affect stability of the solution.

              rhs(ieq)=half*( &
                    (ampfda(i,j)*fh0p &
                   -ampfda(i,j-1)*fh0m) &
                   /cint2(j) &
                   +(ampfdd(i,j)*fhp0 &
                   -ampfdd(i-1,j)*fhm0) &
                   /(xsq(j)*cynt2(i,l_)/twopi))

              rhs(ieq)=rhs(ieq)*scal(neq,l_)

            endif        ! On if j.eq.1
          enddo           ! On indexsww
        enddo              ! On j
      endif                 ! On ampfmod/kopt

    else  ! factor.ne."disabled", i.e. FACTORIZE

!.......................................................................
!
!     reinitialize to zero matrix and rhs
!
      if (smeth == 'direct' .or. smeth == 'itsol1') then
        if (lsparse) then
          ialu(1)=0
        else
          abd=zero !YuP[2019-04-24] was 0.
          ipivot(1:inewjx_(l_))=0
        endif
        do i=1,inewjx_(l_)
          rhs(i)=zero !YuP[2019-04-24] was 0.
        enddo
      elseif (smeth == 'itsol') then
        do i=1,inewjx_(l_)
          rhs(i)=zero !YuP[2019-04-24] was 0.
        enddo
      elseif (ifirst_lr == 1) then  ! for it3dv and it3drv
        do i=1,ieq_tot
          rhs(i)=zero !YuP[2019-04-24] was 0.
        enddo
      endif

!..................................................................
!     The next set of variables are defined for use in code for
!     performing the second compression.  The value I is defined as
!     in the past and IEQ is incremented by unity each iteration.
!     However, due to the remapping of equation (node) number to
!     (i,j) pair of coordinates, the value of I "jumps" around.
!
!     As the index IEQ increases (for a given value of J), we start
!     at I=IYH (iy/2) and move clockwise to I=itl-1. Then we alternate
!     between the left and right sides, moving clockwise on the right
!     side and CCW on the left side.  As an example, for the case
!     of iy=16, itl=5, a sequence of inew=12 (12=iyh + itl-1) terms is
!     repeated for each value of J (n=12*(j-1))
!
!     ieq=n+1, n+2,  n+3,  n+4, n+5, n+6 , n+7 , n+8 , n+9 , n+10, n+11, n+12
!     i =iyh,iyh-1,itl+1,itl,itl-1,itu+1,itl-2,itu+2,itl-3,itu+3,itl-4,itu+4
!     (in this case, iyh-2=6=itl+1, itu=iy+1-itl=12)
!
!     ipassbnd is the number of pitch-angle-points from iyh to itl (i.e.,
!     number of points to trapped-passing boundary at itl, including iyh).
!
!     idistl - the distance, from point (i,j) to point (i+1,j)
!
!     idistr - the distance, from point (i,j) to point (i-1,j)
!
!     IHALF is used during the mapping of ieq (node number) to
!     values of I (mesh point I,J). IHALF is 0 if I<=iyh, otherwise
!     IHALF=1.
!     ICNTSWW - keeps track of the amount to add to ITL (IHALF=0)
!     or ITU (IHALF=1) to obtain current I value.
!
!     if (symtrap.ne."enabled") => no symmetry in trapping region =>
!     compute all the iy mesh points:
!     iyh,iyh+1,iyh-1,iyh+2,...,1,iy (=> assumes iyh=iy/2)
!
!     nadjoint=1: Solve the adjoint equation. As f_adj=0 in trapped region,
!     solve in passing region only (i<itl, i>itu) and  at i=itu, setting
!     f_adj(itu)=0, and f(itl)=f(itu) as boundary cond.
!     The first point is i=itu, then itl-1,itu+1,... =>inew=2*itl-1
!..................................................................

!..................................................................
!     do loop 12 is the major loop over j (momentum).
!..................................................................

      zrhsj1=zero !YuP[2019-04-24] was 0.
      call bcast(zavarj1,zero,iymax+4)
      zmatcont=zero !YuP[2019-04-24] added
      janelt=0  !YuP[2019-07-12] added
      call ibcast(ijaj1,0,iymax+4)

      do j=1,jx

        icntsww=1
        if (itl == iyh) icntsww=0
        if (symtrap /= "enabled") icntsww=itl-iyh
        ihalf=0
        if (nadjoint == 1 .and. symtrap == "enabled") then
          icntsww = 0
          ihalf = 1
        endif
        idistl = -1
        idistr = 1
        if (symtrap == "enabled") then
          idist_itl= 2
          idist_itu= 0 ! not used in this case
        elseif (symtrap == "disabled") then
          idist_itl= 3
          idist_itu= 1
        else ! "fow" (not happening here)
          idist_itl= itu-itl+1
          idist_itu=-idist_itl
        endif

!..................................................................
!     indexsww is the major loop over I (theta).
!..................................................................

        do indexsww=1,inew

          if(indexsww <= ipassbnd) then
            i=iyh+1-indexsww
          elseif(ihalf == 0) then
            i = itl - icntsww
            ihalf = 1
            idistr = 2
            idistl = -2
            if (symtrap /= "enabled") then
              if (i == iyh) idistl=+1
            else
              if (i == itl-1) idistl=-1
            endif
          else
            i = itu + icntsww
            ihalf = 0
            icntsww = icntsww + 1
            idistr = -2
            idistl = 2
            if(symtrap /= "enabled" .and. i == iyh+1) idistr=-1
          endif

!.................................................................
!     Separate out various boundary equations:
!     itl (itu) is the lower (upper) p/t boundary.
!     iyh is the mesh point index just below pi/2.
!     iy is the mesh point index of pi and
!     jx is the maximum velocity mesh point index.
!     For the current equation being considered (equation number
!     ieq) define the columns of the sparse matrix of order
!     iyjx where non-zero elements are to be found. This number
!     will vary from 1 to 12 elements in a given row depending
!     on whether the equation is an interior equation (9) or
!     a pass/trapped equation (12 in general) or another
!     boundary equation (1 or 2 or 4 or 6 or 8).
!     For lbdry(k).eq. ("conserv" or "consscal"),
!     the j=1 conservation equations give larger iy bandwidth,
!     linking j=1,i=inew to all j=2 distribution values (i=1,inew).
!..................................................................
          alambda= vptb(i,lr_) ! ZOW

          ieq=ieq+1
          ibandpieq=ibandto + ieq

          if(lbdry(k) == "fixed" .or. &
             lbdry(k) == "scale" .or. lbdry(k) == "scale_n0")then
            ! YuP[07-24-2014] Put j=1 case BEFORE itl/itu (goto31)
            ! There is no trap-pass bndry for j=1
            if (j == 1) go to 2
          endif

          if (i == itu .and. cqlpmod /= "enabled") go to 31
          if (i == itu .and. nadjoint == 1.and.symtrap == "enabled") &
            go to 31
          if (j == jx) go to 1
          if (j == 1) go to 2
          if (i == 1) go to 3
          if (i == iy_(l_)) go to 4 !YuP[2021-03] iy-->iy_(l_)
          ![2021-03-04] for meshy="fixed_mu" iy_(l_) can be less than iy
          if (i == itl .and. cqlpmod /= "enabled") go to 5
          if (i == iyh .and. symtrap == "enabled") goto 998

!.................................................................
!     Define the r.h.s.
!.................................................................

          rhs(ieq)=z00(i,j,k)

!.................................................................
!     Non-boundary region, nine point scheme.
!     Most of (i,j) points (internal)
!..................................................................

          janelt(1)=ieq-inew+idistr
          janelt(2)=ieq-inew
          janelt(3)=ieq-inew+idistl
          janelt(4)=ieq+idistr
          janelt(5)=ieq
          janelt(6)=ieq+idistl
          janelt(7)=ieq+inew+idistr
          janelt(8)=ieq+inew
          janelt(9)=ieq+inew+idistl
          nvar=9

!.................................................................
!     Define the 9 coefficients of the left hand side
!     for example xmm(i,j)*f(i-1,j-1,l_)+ x0m(i,j-1)*f(i,j-1,l_) +..
!     + seven other terms on left side = z00(i,j,k)
!     xmm, xpm, t0m, z00 etc are statement functions defined in
!     advnce.h
!
!     abd stores the transposed of the band matrix in the LAPACK sgbtrf format
!.................................................................

          zmatcont(1)=xmm(i,j)
          zmatcont(2)=x0m(i,j)
          zmatcont(3)=xpm(i,j)
          zmatcont(4)=xm0(i,j)
          zmatcont(5)=x00(i,j)
          zmatcont(6)=xp0(i,j)
          zmatcont(7)=xmp(i,j)
          zmatcont(8)=x0p(i,j)
          zmatcont(9)=xpp(i,j)

!     Normalize equation
          call impnorm(xnorm,zmatcont,rhs(ieq),nvar)

          go to 5000

998       continue

!.................................................................
!     Added for the case i=iyh - using symmetry the "+1" points
!     are the same as the ith point - therefore, the coeffients are
!     added and one element removed.
!     (if symtrap=enabled)
!.................................................................

          rhs(ieq)=z00(i,j,k)

          janelt(1)=ieq-inew+idistr
          janelt(2)=ieq-inew
          janelt(3)=ieq+idistr
          janelt(4)=ieq
          janelt(5)=ieq+inew+idistr
          janelt(6)=ieq+inew
          nvar=6

          zmatcont(1)=xmm(i,j)
          zmatcont(2)=x0m(i,j)+xpm(i,j)
          zmatcont(3)=xm0(i,j)
          zmatcont(4)=x00(i,j)+xp0(i,j)
          zmatcont(5)=xmp(i,j)
          zmatcont(6)=x0p(i,j)+xpp(i,j)

          call impnorm(xnorm,zmatcont,rhs(ieq),nvar)

          go to 5000

!.................................................................
!     j=1 (means velocity=0 boundary condition)
!     Impose all points equal to f(iy_(l_),1,k,l_) and add equations
!     at all i onto eq. for i=iy_(l_).
!     First consider case where f is fixed at v=0 for
!     (lbdry.ne.("conserv" or "consscal")):
!     Do not fill in matrix, will be done after "5000 continue"
!..................................................................

2         continue ! j=1 (v=0) point (totally iy_(l_), or "inew" points)
          if (lbdry(k) == "fixed") then
            janelt(1)=ieq
            nvar=1
            zmatcont(1)=one !YuP[2019-04-24] was 1.
            rhs(ieq)=f_(iyh,1,k,l_) ! f_ at previous t-step
            xnorm=one !YuP[2019-04-24] was 1.
            go to 5000
          endif

          if(lbdry(k) == "scale")then
            ! Set f(j=1) to mean of f_(j=2,i) (mean over i).
            ! Notice: variation of f() along pitch-angle
            ! can be factor of 2.
            ! This is consistent with assumption that the new f()
            ! should be nearly Maxwellian at v~0, so that df/dv=0 at v=0.
            ! The overall magnitude of distribution will be set
            ! by rescaling to a target density (see diagscal)
            ! Add to the matrix: f(j=1)=rhs=f_mean(j=2) :
            janelt(1)=ieq
            nvar=1
            zmatcont(1)=one !YuP[2019-04-24] was 1.
            xnorm=one !YuP[2019-04-24] was 1.
            rhs(ieq)=f_(iyh,1,k,l_) !original (same as mean(f_(:,j=1,k,l_))
            !rhs(ieq)=f_(iyh,2,k,l_) ! j=2 at prev.step ! gives neg.dens.
            !rhs(ieq)= f_max !unstable
            !rhs(ieq)= f_min ! results in neg.dens.
            !rhs(ieq)= f_mean !unstable: jiggles in n(rho), enrgy(rho)

            ! Another version: impose df/dv =0 (for each i).
            ! Differencing corresponds to f(j=1,i)-f(j=2,i) =0.
            ! Tests: not stable in runs with lossmode+bootstrap.
            ! In runs with only lossmode (no bootstrap) - ok.

            go to 5000
          endif ! "scale"

!..................................................................
! "conserv"   Now the conservative boundary condition. i=1 first...
!.................................................................
          if (i == 1) then
            rhs(ieq)=z00(i,j,k)

            janelt(1)=ieq
            janelt(2)=ieq+idistl
            janelt(3)=ieq+inew
            janelt(4)=ieq+inew+idistl
            nvar=4
!
            zmatcont(1)=x00(i,j)
            zmatcont(2)=xp0(i,j)
            zmatcont(3)=x0p(i,j)
            zmatcont(4)=xpp(i,j)

            call impnorm(xnorm,zmatcont,rhs(ieq),nvar)
            go to 5000

!.................................................................
!     Now for the case j=1 and i=iy_(l_) (theta=pi).
!.................................................................

          elseif (i == iy_(l_)) then !YuP[2021-03-04] iy-->iy_(l_)
            ![2021-03-04] for meshy="fixed_mu" iy_(l_) can be less than iy
            rhs(ieq)=z00(i,j,k)

            janelt(1)=ieq+idistr
            janelt(2)=ieq
            janelt(3)=ieq+inew+idistr
            janelt(4)=ieq+inew
            nvar=4
!
            zmatcont(1)=xm0(i,j)
            zmatcont(2)=x00(i,j)
            zmatcont(3)=xmp(i,j)
            zmatcont(4)=x0p(i,j)

            call impnorm(xnorm,zmatcont,rhs(ieq),nvar)
            go to 5000

!.................................................................
!     j=1 ,i=itl
!.................................................................

          elseif (i == itl .and. cqlpmod /= "enabled") then
            rhs(ieq)=z00(i,j,k)

            janelt(1)=ieq+idistr
            janelt(2)=ieq+idistr+inew
            janelt(3)=ieq
            janelt(4)=ieq+inew
            janelt(5)=ieq+idistl
            janelt(6)=ieq+idistl+inew
!     itu+1
            if (symtrap == "enabled") then
              janelt(7)=ieq+2
              janelt(8)=ieq+inew+2
            else
              janelt(7)=ieq+3
              janelt(8)=ieq+inew+3
            endif

            nvar=8
!
            zmatcont(1)=tm0(j)
            zmatcont(2)=tmp(j)
            zmatcont(3)=t00(j)
            zmatcont(4)=t0p(j)
            zmatcont(5)=tp0(j)
            zmatcont(6)=tpp(j)
            zmatcont(7)=tu0(j)
            zmatcont(8)=tup(j)

            call impnorm(xnorm,zmatcont,rhs(ieq),nvar)
            go to 5000

!.................................................................
!     j=1, i=iyh
!.................................................................

          elseif(i == iyh .and. symtrap == "enabled") then
            rhs(ieq)=z00(i,j,k)

            janelt(1)=ieq+idistr
            janelt(2)=ieq
            janelt(3)=ieq+inew+idistr
            janelt(4)=ieq+inew
            nvar=4
!
            zmatcont(1)=xm0(i,j)
            zmatcont(2)=x00(i,j)+xp0(i,j)
            zmatcont(3)=xmp(i,j)
            zmatcont(4)=x0p(i,j)+xpp(i,j)

            call impnorm(xnorm,zmatcont,rhs(ieq),nvar)
            go to 5000

!.................................................................
!     case j=1, i not equal 1 or iy_(l_) or ...
!.................................................................

          else
            rhs(ieq)=z00(i,j,k)

            janelt(1)=ieq+idistr
            janelt(2)=ieq
            janelt(3)=ieq+idistl
            janelt(4)=ieq+inew+idistr
            janelt(5)=ieq+inew
            janelt(6)=ieq+inew+idistl
            nvar=6
!
            zmatcont(1)=xm0(i,j)
            zmatcont(2)=x00(i,j)
            zmatcont(3)=xp0(i,j)
            zmatcont(4)=xmp(i,j)
            zmatcont(5)=x0p(i,j)
            zmatcont(6)=xpp(i,j)
            call impnorm(xnorm,zmatcont,rhs(ieq),nvar)
            go to 5000
          endif

!.................................................................
!     i=1 case (theta=0) : j=2,3,4.....,jx-1
!.................................................................

3         continue
          rhs(ieq)=z00(i,j,k)

          janelt(1)=ieq-inew
          janelt(2)=ieq-inew+idistl
          janelt(3)=ieq
          janelt(4)=ieq+idistl
          janelt(5)=ieq+inew
          janelt(6)=ieq+inew+idistl
          nvar=6
!
          zmatcont(1)=x0m(i,j)
          zmatcont(2)=xpm(i,j)
          zmatcont(3)=x00(i,j)
          zmatcont(4)=xp0(i,j)
          zmatcont(5)=x0p(i,j)
          zmatcont(6)=xpp(i,j)

          call impnorm(xnorm,zmatcont,rhs(ieq),nvar)

          go to 5000
4         continue

!.................................................................
!     i=iy case (theta=pi) : j=2,3,4,......,jx-1
!.................................................................

          rhs(ieq)=z00(i,j,k)

          janelt(1)=ieq-inew+idistr
          janelt(2)=ieq-inew
          janelt(3)=ieq+idistr
          janelt(4)=ieq
          janelt(5)=ieq+inew+idistr
          janelt(6)=ieq+inew
          nvar=6
!
          zmatcont(1)=xmm(i,j)
          zmatcont(2)=x0m(i,j)
          zmatcont(3)=xm0(i,j)
          zmatcont(4)=x00(i,j)
          zmatcont(5)=xmp(i,j)
          zmatcont(6)=x0p(i,j)

          call impnorm(xnorm,zmatcont,rhs(ieq),nvar)

          go to 5000

5         continue

!.................................................................
!     Pass-trapped boundary (lower): all velocities except v=0.
!     (if symtrap=enabled)
!.................................................................

          rhs(ieq)=z00(i,j,k)

          janelt(1)=ieq-inew+idistr
          janelt(2)=ieq+idistr
          janelt(3)=ieq+inew+idistr
          janelt(4)=ieq-inew
          janelt(5)=ieq
          janelt(6)=ieq+inew
          janelt(7)=ieq-inew+idistl
          janelt(8)=ieq+idistl
          janelt(9)=ieq+inew+idistl
!     itu+1
          if (symtrap == "enabled") then
            janelt(10)=ieq+2-inew
            janelt(11)=ieq+2
            janelt(12)=ieq+inew+2
          else
            janelt(10)=ieq+3-inew
            janelt(11)=ieq+3
            janelt(12)=ieq+inew+3
          endif
          nvar=12
!
          zmatcont(1)=tmm(j)
          zmatcont(2)=tm0(j)
          zmatcont(3)=tmp(j)
          zmatcont(4)=t0m(j)
          zmatcont(5)=t00(j)
          zmatcont(6)=t0p(j)
          zmatcont(7)=tpm(j)
          zmatcont(8)=tp0(j)
          zmatcont(9)=tpp(j)
          zmatcont(10)=tum(j)
          zmatcont(11)=tu0(j)
          zmatcont(12)=tup(j)

          call impnorm(xnorm,zmatcont,rhs(ieq),nvar)

          go to 5000

1         continue

!.................................................................
!     Upper boundary j=jx...
!     if pass/trapped boundary (and j=jx) then go to 7
!.................................................................

          if (i == itl .and. cqlpmod /= "enabled") go to 7

!.................................................................
!     if theta=pi go to 14; if theta=0 go to 13
!.................................................................

          if (i == iy_(l_)) go to 14 !YuP[2021-03-04] iy-->iy_(l_)
          ![2021-03-04] for meshy="fixed_mu" iy_(l_) can be less than iy
          if (i == 1) go to 13
          if(i == iyh .and. symtrap == "enabled") goto 991

!.................................................................
!     inner theta points at v=vmax (hyperbolic)
!.................................................................

          rhs(ieq)=z00(i,j,k)

          janelt(1)=ieq-inew+idistr
          janelt(2)=ieq+idistr
          janelt(3)=ieq-inew
          janelt(4)=ieq
          janelt(5)=ieq+idistl-inew
          janelt(6)=ieq+idistl
          nvar=6
!
          zmatcont(1)=xmm(i,j)
          zmatcont(2)=xm0(i,j)
          zmatcont(3)=x0m(i,j)
          zmatcont(4)=x00(i,j)
          zmatcont(5)=xpm(i,j)
          zmatcont(6)=xp0(i,j)

          call impnorm(xnorm,zmatcont,rhs(ieq),nvar)

          go to 5000

991       continue

!.......................................................................
!     i=iyh and symtrap=enabled
!.......................................................................
          rhs(ieq)=z00(i,j,k)

          janelt(1)=ieq-inew+idistr
          janelt(2)=ieq+idistr
          janelt(3)=ieq-inew
          janelt(4)=ieq
          nvar=4
!
          zmatcont(1)=xmm(i,j)
          zmatcont(2)=xm0(i,j)
          zmatcont(3)=x0m(i,j)+xpm(i,j)
          zmatcont(4)=x00(i,j)+xp0(i,j)

          call impnorm(xnorm,zmatcont,rhs(ieq),nvar)

          go to 5000

7         continue

!.................................................................
!     v=vmax ; theta=pass/trapped bndry
!     (if symtrap=enabled)
!.................................................................

          rhs(ieq)=z00(i,j,k)

          janelt(1)=ieq-inew+idistr
          janelt(2)=ieq+idistr
          janelt(3)=ieq-inew
          janelt(4)=ieq
          janelt(5)=ieq+idistl-inew
          janelt(6)=ieq+idistl
!     itu+1
          if (symtrap == "enabled") then
            janelt(7)=ieq+2-inew
            janelt(8)=ieq+2
          else
            janelt(7)=ieq+3-inew
            janelt(8)=ieq+3
          endif

          nvar=8
!
          zmatcont(1)=tmm(jx)
          zmatcont(2)=tm0(jx)
          zmatcont(3)=t0m(jx)
          zmatcont(4)=t00(jx)
          zmatcont(5)=tpm(jx)
          zmatcont(6)=tp0(jx)
          zmatcont(7)=tum(jx)
          zmatcont(8)=tu0(jx)

          call impnorm(xnorm,zmatcont,rhs(ieq),nvar)

          go to 5000

14        continue

!..................................................................
!     v=vmax , theta=pi
!.................................................................

          rhs(ieq)=z00(i,j,k)

          janelt(1)=ieq
          janelt(2)=ieq+idistr
          janelt(3)=ieq-inew
          janelt(4)=ieq-inew+idistr
          nvar=4
!
          zmatcont(1)=x00(i,j)
          zmatcont(2)=xm0(i,j)
          zmatcont(3)=x0m(i,j)
          zmatcont(4)=xmm(i,j)

          call impnorm(xnorm,zmatcont,rhs(ieq),nvar)

          go to 5000
13        continue

!.................................................................
!     v=vmax, theta=0
!.................................................................

          rhs(ieq)=z00(i,j,k)

          janelt(1)=ieq
          janelt(2)=ieq+idistl
          janelt(3)=ieq+idistl-inew
          janelt(4)=ieq-inew

          nvar=4
!
          zmatcont(1)=x00(i,j)
          zmatcont(2)=xp0(i,j)
          zmatcont(3)=xpm(i,j)
          zmatcont(4)=x0m(i,j)

          call impnorm(xnorm,zmatcont,rhs(ieq),nvar)

          go to 5000

31        continue

!.................................................................
!     i=itu
!     if symtrap.ne.enabled .or. nadjoint.eq.1
!.................................................................

          rhs(ieq)=z00(i,j,k)

          if (nadjoint == 1 .and. symtrap == "enabled") then
!     set f(itu)=0
            janelt(1)=ieq
            nvar=1
            zmatcont(1)=one !YuP[2019-04-24] was 1.0
            rhs(ieq)=zero !YuP[2019-04-24] was 0.

          else if (j == 1) then

            janelt(1)=ieq+idistr
            janelt(2)=ieq+inew+idistr
            janelt(3)=ieq
            janelt(4)=ieq+inew
            janelt(5)=ieq+idistl
            janelt(6)=ieq+inew+idistl
            janelt(7)=ieq+1
            janelt(8)=ieq+inew+1
            nvar=8
!
            zmatcont(1)=tp0(j)
            zmatcont(2)=tpp(j)
            zmatcont(3)=t00(j)
            zmatcont(4)=t0p(j)
            zmatcont(5)=tu0(j)
            zmatcont(6)=tup(j)
            zmatcont(7)=tm0(j)
            zmatcont(8)=tmp(j)
          else if (j == jx) then

            janelt(1)=ieq-inew+idistr
            janelt(2)=ieq+idistr
            janelt(3)=ieq-inew
            janelt(4)=ieq
            janelt(5)=ieq-inew+idistl
            janelt(6)=ieq+idistl
            janelt(7)=ieq+1-inew
            janelt(8)=ieq+1
            nvar=8
!
            zmatcont(1)=tpm(jx)
            zmatcont(2)=tp0(jx)
            zmatcont(3)=t0m(jx)
            zmatcont(4)=t00(jx)
            zmatcont(5)=tum(jx)
            zmatcont(6)=tu0(jx)
            zmatcont(7)=tmm(jx)
            zmatcont(8)=tm0(jx)

          else

            janelt(1)=ieq-inew+idistr
            janelt(2)=ieq+idistr
            janelt(3)=ieq+inew+idistr
            janelt(4)=ieq-inew
            janelt(5)=ieq
            janelt(6)=ieq+inew
            janelt(7)=ieq-inew+idistl
            janelt(8)=ieq+idistl
            janelt(9)=ieq+inew+idistl
            janelt(10)=ieq+1-inew
            janelt(11)=ieq+1
            janelt(12)=ieq+inew+1
            nvar=12
!
            zmatcont(1)=tpm(j)
            zmatcont(2)=tp0(j)
            zmatcont(3)=tpp(j)
            zmatcont(4)=t0m(j)
            zmatcont(5)=t00(j)
            zmatcont(6)=t0p(j)
            zmatcont(7)=tum(j)
            zmatcont(8)=tu0(j)
            zmatcont(9)=tup(j)
            zmatcont(10)=tmm(j)
            zmatcont(11)=tm0(j)
            zmatcont(12)=tmp(j)

          endif

          call impnorm(xnorm,zmatcont,rhs(ieq),nvar)

          go to 5000

!..................................................................
!     After an equation has been set, code jumps to 5000
!..................................................................

5000      continue

!.......................................................................
!     SOLN_METHOD='direct'/'itsol1': put normalized contribs into matrix
!.......................................................................

          if (smeth == 'direct'.or.smeth == 'itsol1') then

!BH050804 bugfix, adding following if clause:
            if(lbdry(k) /= "conserv" .and. lbdry(k) /= "consscal" &
               .and. lbdry(k) /= "conscalm")then !SF[2026-12-27]

              if (lsparse) then
                call luspadd(ieq,nvar,janelt,zmatcont,ialu,jalu,aalu)
              else
                do jcont=1,nvar
                  abd(ibandpieq-janelt(jcont),janelt(jcont))= &
                    zmatcont(jcont)
                end do
              endif

            else  !i.e.,lbdry(k).eq. ("conserv" or "consscal")


              if (j /= 1) then

                if (lsparse) then
                  call luspadd(ieq,nvar,janelt,zmatcont,ialu,jalu,aalu)
                else
                  do jcont=1,nvar
                    abd(ibandpieq-janelt(jcont),janelt(jcont))= &
                      zmatcont(jcont)
                  end do
                endif

              else  !i.e., j=1

!.......................................................................
!     for j=1 impose f(i)=cst condition
!.......................................................................

                do icon=1,nvar
                  if (janelt(icon) <= inew) then
!     (i,j=1) contributions -> (iy,1) point
                    zavarj1(1)=zavarj1(1)+zmatcont(icon)*xnorm !here direct
                  else
!     (i,j=2) contributions -> (i,2) point
                    zavarj1(janelt(icon)-inew+1)= &
                      zavarj1(janelt(icon)-inew+1)+zmatcont(icon)*xnorm
                    ijaj1(janelt(icon)-inew+1)=janelt(icon)
                  endif
                end do
                zrhsj1=zrhsj1+rhs(ieq)*xnorm

!     modify matrix and right-hand-side
!     assumes point iy is the last of the j=1 sequence
!
                if (ieq < inew) then
!     i<iy,j=1: f(i)-f(iy)=0.
                  nvar=2
                  zmatcont(1)=0.5
                  zmatcont(2)=-0.5
                  janelt(1)=ieq
                  janelt(2)=inew
                  rhs(ieq)=zero !YuP[2019-04-24] was 0.
                  xnorm=2.d0 !YuP[2019-04-24] was 2.0
                  if (lsparse) then
                    call luspadd(ieq,nvar,janelt,zmatcont,ialu,jalu,aalu)
                  else
                    do jcont=1,nvar
                      abd(ibandpieq-janelt(jcont),janelt(jcont))= &
                        zmatcont(jcont)
                    end do
                  endif
                else
!     i=iy
!   Replace equation by sum of equations for i=1,iy,
!   using f(i)=f(iy), i=1,iy-1.
!   Thus, number of contributions should be at most mu to the
!   right of (i=iy,j=1) point => inew+1.
!   Bug fix, Olivier Sauter, 030509: right of (i=iy,j=1) point => mu+1.
                  ijaj1(1)=ieq
!   Bug fix, Olivier Sauter, 030509:     nvar=mu + 1
                  nvar=inew + 1
                  rhs(ieq)=zrhsj1
                  call impnorm(xnorm,zavarj1,rhs(ieq),nvar)
                  if (lsparse) then
                    call luspadd(ieq,nvar,ijaj1,zavarj1,ialu,jalu,aalu)
                  else
                    do jcont=1,nvar
                      abd(ibandpieq-ijaj1(jcont),ijaj1(jcont))=zavarj1(jcont) !here direct
                    end do
                  endif
                endif  ! on ieq.lt.new/else

              endif  ! on j.ne.1/else

            endif  ! on lbdry(k)

          endif  ! on smeth.eq.'direct'
                 !   .or.smeth.eq.'itsol1'

!.......................................................................

!.......................................................................
!      SOLN_METHOD='itsol',  put normalized contribs into matrix
!.......................................................................

          if (smeth == 'itsol') then

            ia_csr(ieq)=icoeff+1   ! Coeff counter at beginning of row

!BH050804 bugfix, adding following if clause:
            if(lbdry(k) /= "conserv" .and. lbdry(k) /= "consscal" &
               .and. lbdry(k) /= "conscalm")then !SF[2026-12-27]

              do jcont=1,nvar
                icoeff=icoeff+1
                a_csr(icoeff)=zmatcont(jcont)
                ja_csr(icoeff)=janelt(jcont)
              end do

            else   !i.e., lbdry(k).eq.('conserv' or 'consscal')


              if (j /= 1) then

                do jcont=1,nvar
                  icoeff=icoeff+1
                  a_csr(icoeff)=zmatcont(jcont)
                  ja_csr(icoeff)=janelt(jcont)
                end do

              else   !  i.e., j=1
!.......................................................................
!     for j=1 impose f(i)=cst condition
!.......................................................................

                do icon=1,nvar
                  if (janelt(icon) <= inew) then
!     (i,j=1) contributions -> (iy,1) point
                    zavarj1(1)=zavarj1(1)+zmatcont(icon)*xnorm !here itsol
                  else
!     (i,j=2) contributions -> (i,2) point
                    zavarj1(janelt(icon)-inew+1)= &
                      zavarj1(janelt(icon)-inew+1)+zmatcont(icon)*xnorm !here itsol
                    ijaj1(janelt(icon)-inew+1)=janelt(icon)
                  endif
                end do
                zrhsj1=zrhsj1+rhs(ieq)*xnorm

!     modify matrix and right-hand-side
!     assumes point iy is the last of the j=1 sequence
!
                if (ieq < inew) then
!     i<iy,j=1: f(i)-f(iy)=0.
                  nvar=2
                  zmatcont(1)=0.5
                  zmatcont(2)=-0.5
                  janelt(1)=ieq
                  janelt(2)=inew
                  rhs(ieq)=zero !YuP[2019-04-24] was 0.
                  xnorm=2.d0 !YuP[2019-04-24] was 2.0
                  do jcont=1,nvar
                    icoeff=icoeff+1
                    a_csr(icoeff)=zmatcont(jcont)
                    ja_csr(icoeff)=janelt(jcont)
                  end do
                else
!     i=iy
!   Replace equation by sum of equations for i=1,iy,
!   using f(i)=f(iy), i=1,iy-1.
!   Thus, number of contributions should be at most mu to the
!   right of (i=iy,j=1) point => inew+1.
!   Bug fix, Olivier Sauter, 030509: right of (i=iy,j=1) point => mu+1.
                  ijaj1(1)=ieq
!   Bug fix, Olivier Sauter, 030509:     nvar=mu + 1
                  nvar=inew + 1
                  rhs(ieq)=zrhsj1
                  call impnorm(xnorm,zavarj1,rhs(ieq),nvar) !here itsol
                  do jcont=1,nvar
                    icoeff=icoeff+1
                    a_csr(icoeff)=zavarj1(jcont) !here itsol
                    ja_csr(icoeff)=ijaj1(jcont)
                  end do
                endif  ! on ieq

              endif  ! on j

            endif  ! on lbdry(k)

          endif  ! on smeth.eq.'itsol'

!.......................................................................
!      SOLN_METHOD='it3dv' or 'it3drv', put normed contribs into matrix
!.......................................................................

          if ( smeth == 'it3dv' .or. &
               smeth == 'it3drv') then

            ia_csr(ieq)=icoeff+1   ! Coeff counter at beginning of row

!BH050804 bugfix, adding following if clause:
            if(lbdry(k) /= "conserv" .and. lbdry(k) /= "consscal" &
               .and. lbdry(k) /= "conscalm")then !SF[2026-12-27]

              do jcont=1,nvar
                icoeff=icoeff+1
                a_csr(icoeff)=zmatcont(jcont)
                ja_csr(icoeff)=janelt(jcont)
              end do

            else   !i.e., lbdry(k).eq.("conserv".or."consscal")


              if (j /= 1) then

                do jcont=1,nvar
                  icoeff=icoeff+1
                  a_csr(icoeff)=zmatcont(jcont)
                  ja_csr(icoeff)=janelt(jcont)
                end do

              else   !  i.e., j=1
!.......................................................................
!     for j=1 impose f(i)=cst condition
!.......................................................................

                do icon=1,nvar
                  if ((janelt(icon)-(ieq_(l_)-1)) <= inew) then
!     (i,j=1) contributions -> (iy,1) point
                    zavarj1(1)=zavarj1(1)+zmatcont(icon)*xnorm !here it3drv
                  else
!     (i,j=2) contributions -> (i,2) point
                    zavarj1((janelt(icon)-(ieq_(l_)-1))-inew+1)= &
                      zavarj1((janelt(icon)-(ieq_(l_)-1))-inew+1)+ &
                      zmatcont(icon)*xnorm
                    ijaj1((janelt(icon)-(ieq_(l_)-1))-inew+1)= &
                      janelt(icon)-(ieq_(l_)-1)
                  endif
                end do
                zrhsj1=zrhsj1+rhs(ieq)*xnorm

!     modify matrix and right-hand-side
!     assumes point iy is the last of the j=1 sequence
!
                if ((ieq-(ieq_(l_)-1)) < inew) then
!     i<iy,j=1: f(i)-f(iy)=0.
                  nvar=2
                  zmatcont(1)=0.5
                  zmatcont(2)=-0.5
                  janelt(1)=ieq
                  janelt(2)=inew+(ieq_(l_)-1)
                  rhs(ieq)=zero !YuP[2019-04-24] was 0.
                  xnorm=2.d0 !YuP[2019-04-24] was 2.0
                  do jcont=1,nvar
                    icoeff=icoeff+1
                    a_csr(icoeff)=zmatcont(jcont)
                    ja_csr(icoeff)=janelt(jcont)
                  end do
                else
!     i=iy
!   Replace equation by sum of equations for i=1,iy,
!   using f(i)=f(iy), i=1,iy-1.
!   Thus, number of contributions should be at most mu to the
!   right of (i=iy,j=1) point => inew+1.
!   Bug fix, Olivier Sauter, 030509: right of (i=iy,j=1) point => mu+1.
                  ijaj1(1)=ieq - (ieq_(l_)-1)
!   Bug fix, Olivier Sauter, 030509:     nvar=mu + 1
                  nvar=inew + 1
                  rhs(ieq)=zrhsj1
                  call impnorm(xnorm,zavarj1,rhs(ieq),nvar)
                  do jcont=1,nvar
                    icoeff=icoeff+1
                    a_csr(icoeff)=zavarj1(jcont) !here it3drv
                    ja_csr(icoeff)=ijaj1(jcont) + (ieq_(l_)-1)
                  end do
                endif  ! on ieq

              endif  ! on j

            endif  ! on lbdry(k)

          endif  ! on smeth.eq.'it3dv' or 'it3drv'

!.......................................................................
!     Save scaling for reuse by no-factorize solution or radial transp
!.......................................................................
          if (smeth == "itsol" .or. smeth == "itsol1" &
             .or. smeth == "direct") then

            kku=ieq+(k-1)*iyjx  !-YuP-> version from impavnc
          else ! for soln_method it3dv or it3drv
            kku=ieq-(ieq_(l_)-1)+(k-1)*iyjx
          endif
          scal(kku,l_)=one/xnorm !!YuP[2019-04-24] was 1./xnorm

!..................................................................
!     End of major j and I loops..
!..................................................................
        end do
      end do

!..................................................................
!     Final element for CSR storage
!..................................................................

      if ( smeth /= 'direct' ) then
        ia_csr(ieq+1)=icoeff+1  !CSR storage includes coeff count+1
                                !recorded at last eqn+1.

!         Estimating number of coeffs per flux surface
!         to compare with actual number:
!         Check coeff storage:
        if (icoeff > size(a_csr)) then
          WRITE(*,*)'impavnc0:icoeff.gt.size(a_csr)'
          STOP
        endif
      endif  ! on smeth.ne.'direct'

      if (smeth == 'itsol') then
        iunit=39
        i1=1
        i2=icoeff
      endif  ! on solution_meth=itsol

!..................................................................
!     Next endif is the end for "if(factor.eq."disabled") then".
!     Thus matrix and rhs are defined
!..................................................................

    endif     ! on factor
    call tmr_stop(kt_assemble)

    if (smeth == 'itsol' .or. smeth == 'itsol1') then
      n_rows_A=inewjx
    elseif (smeth == 'it3dv'.or. smeth == 'it3drv') then
      n_rows_A=ieq_tot
    endif


!..................................................................
!     SOLN_METHOD = 'it3drv':
!     Calculate the CSR matrix of coeffs
!     Add the coefficients into the above velocity space coeffs
!..................................................................

    if (smeth == 'it3drv' .and. ilast_lr == 1) then
      call tmr_start(kt_tdtranspn)
      call tdtranspn

! Use SPARSKIT (in BLASSM/blassm.f) CSR addition routine aplb,
! Computes matrix sum:    C = A+B, in CSR format
! nzmax	= integer. The  length of the arrays c and jc.
!         aplb will stop if the result matrix C  has a number
!         of elements that exceeds nzmax. See ierr.
! ierr	= integer. serving as error message.
!         ierr = 0 means normal return,
!         ierr .gt. 0 means that aplb stopped while computing the
!         i-th row  of C with i=ierr, because the number
!         of elements in C exceeds nzmax.
! work arrays:
! iw	= integer work array of length equal to the number of
!         columns in A.

      ieqp=54
      i1=1
      i2=iar_csr(ieqp)

      call aplb(ieq_tot,ieq_tot,1,a_csr,ja_csr,ia_csr, &
                ar_csr,jar_csr,iar_csr,ac_csr,jac_csr,iac_csr, &
                icsrijc,jw_ilu,ierr)
      call tmr_stop(kt_tdtranspn)

!MPIINSERT_IF_RANK_EQ_0
      WRITE(*,*)'impavnc0 aft.aplb: ieq_tot, iyjx*lrz, ierr', &
                  ieq_tot,iyjx*lrz,ierr
!MPIINSERT_ENDIF_RANK

      ieqp=54
      i1=1
      i2=iac_csr(ieqp)

!BH070419:   Add for iterative sparse matrix solve, down to
!BH070419:   Call direct solve Gaussian.....
!..................................................................
!     This is for soln_method='itsol1'.
!     [This method uses abd_lapack which is ml+mu+1 wide, and
!     uses much more storage than necessary.   The preferred
!     method is soln_method='itsol' which directly populates
!     the CSR coeff matrix.]
!
!     Put matrix into SPARSKIT format, i.e., compressed sparse row
!     storage, CSR.  This is done with SPARSKIT2 routine bndscr,
!     which converts from LAPACK storage format.
!     In the present case, their are 1+ml leading rows in abd(,)
!     which have no input values.   LAPACK storage format
!     does not include these dummy rows.
!     Create Harwell/Boeing formatted matrix for plotting, and
!     call SPARSKIT2 routine which plots outline of matrix entries.
!..................................................................

!NOTE:  There are a lot of 0.0d0 entries in abd_lapack
!NOTE:  which we can eliminate.   Best would be to set up
!NOTE:  a_csr,ja_csr,ia_csr directly from the above
!NOTE:  coefficient calculation.   Then would have a much
!NOTE:  smaller sparse coeff set, and consequently much
!NOTE:  faster execution.
!       [Now done with soln_method='itsol']

!       i_orig,j_orig refer to original A(,) coeff array
!       before adjustment to lapack order.

    endif  ! on smeth.eq.'it3drv' and ilast_lr


    if (smeth == 'itsol1') then

      icount=0
      do j=1,inewjx
        do i=1,ml+mu+1
          abd_lapack(i,j)=abd(ml+i,j)
        enddo
      enddo

      nabd=ml+mu+1
      lowd=ml+mu+1
      ml_a=ml
      mu_a=mu
      call bndcsr(n_rows_A,abd_lapack,nabd,lowd,ml_a,mu_a, &
                  a_csr,ja_csr,ia_csr,icsrij,ierr_csr)
      if (ierr_csr /= 0) then
        WRITE(*,*)'impavnc0/bndcsr: STOP ierr_csr=',ierr_csr
        stop
      endif

    endif  !  on smeth.eq.'itsol1'


    if (smeth == 'itsol' .or. smeth == 'itsol1') then
110   format(10(1pe10.2))
111   format(10i10)
    endif  ! on soln_method itsol or itsol1


    if ( (smeth == 'it3dv')  .and. &
         ilast_lr == 1 .and. n == 1  ) then
!        write out coeffs in a format which can be compared directly
!        with soln_method=itsol output.
      iunit=39
      i1=0  !beginning of coeff print for given surface
      i2=0  !end of coeff print for given surface
      l1=1  !eqn number at beginning of given flux surface
      l2=1  !eqn number at beginning of next flux surface
      do ll=1,lrz
        i1=i2+1
        l1=l2
        if (ll < lrz) then
          l2=ieq_(ll+1)
          i2=ia_csr(l2)-1
        else
          l2=ieq_tot+1
          i2=ia_csr(l2)-1
        endif
      enddo
    endif  ! on soln_method .eq. it3dv

    if (smeth == 'itsol' .or. smeth == 'itsol1' .or. &
        smeth == 'it3dv'.or.smeth == 'it3drv') then

!     Call ilut preconditioner, following SPARSKIT:rilut.f test
!      subroutine ilut(n,a,ja,ia,lfil,droptol,alu,jlu,ju,iwk,w,jw,ierr)

      ierr=0
      lfil0=min(lfil,n_rows_A)

      call cpu_time(tm1)
      call tmr_start(kt_ilut)
!BH070523:  Change array input to be first element,
!BH070523:  per compiler results for lf95 by Ershov:
! On return:
! alu,jlu = matrix stored in Modified Sparse Row (MSR) format containing
!           the L and U factors together.
! ju      = integer array of length n containing the pointers to
!           the beginning of each row of U in the matrix alu,jlu.
! ierr    = integer. Error messages.  0 is succesful return.
!
!
!  For soln_method .eq. 'it3dv' or 'it3drv', only call at end
!  of coeff setup over ll=1,lrz flux surfaces.
        ! Additional arguments used in ilutp:
      permtol= 0.5d0 ! 0.d0 -> means never permute
      mbloc=   n_rows_A
      !iperm_ilu(2*n) is output.
      ! If permtol=0. and mbloc=n_rows_A,
      ! the result from ilutp() is identical to result from ilut()
      !

      if ( smeth == "itsol" .or. smeth == "itsol1" ) then
        call ilut (n_rows_A,a_csr,ja_csr,ia_csr,lfil0, &
             droptol,alu,jlu,ju,iwk_ilu,w_ilu, &
             jw_ilu,ierr)
                          !Setup up above, since vv size dependency
        do i=1,n_rows_A
          rhs0(i)=rhs(i)    !Copy rhs, for input to pgmres since
                            !pgmres modifies this input.
        enddo
      elseif(smeth == 'it3dv') then
         ! perform soln only at last flux surface (l_=lrz)
        if ( ilast_lr == 1 ) then
          call ilut (n_rows_A,a_csr,ja_csr,ia_csr,lfil0, &
               droptol,alu,jlu,ju,iwk_ilu,w_ilu, &
               jw_ilu,ierr)
!MPIINSERT_IF_RANK_EQ_0
!MPIINSERT_ENDIF_RANK
          do i=1,n_rows_A
            rhs0(i)=rhs(i) !Copy rhs, for input to pgmres since
                           !this input is modified.
          enddo
        endif
      elseif(smeth == 'it3drv') then
         ! perform soln only at last flux surface (l_=lrz)
        if ( ilast_lr == 1 ) then
          call ilut (n_rows_A,ac_csr,jac_csr,iac_csr,lfil0, &
               droptol,alu,jlu,ju,iwk_ilu,w_ilu, &
               jw_ilu,ierr)
!MPIINSERT_IF_RANK_EQ_0
!MPIINSERT_ENDIF_RANK
          do i=1,n_rows_A
            rhs0(i)=rhs(i) !Copy rhs, for input to pgmres since
                           !this input is modified.
          enddo
        endif
      endif

      call tmr_stop(kt_ilut)
      call cpu_time(tm(1))
      tm1= tm(1) - tm1
      if (ierr /= 0) then
        WRITE(*,*)'impavnc0 after ilut: ierr=',ierr
        STOP 'if ierr=-2 or -3, reduce lfil or increase iwk_ilu'
        ! Try to reduce lfil (say, to 10) or increase iwk_ilu
      endif


!      Iterative solve using:
!       subroutine pgmres(n, im, rhs, sol, vv, eps, maxits, iout,
!     *                    aa, ja, ia, alu, jlu, ju, ierr)

      krylov1=krylov        !Size of kylov subspace, whatever that is?

!.......................................................................
!     Initial soln sol for the iterative method is
!     soln at the start of the time step.  At the  first time
!     step it will be either a Maxwellian or a restart distribution.
!
!     For each j (velocity) value, take the first ipassbnd # of elements
!     from f and place them in the right half of trapped
!     region starting at iyh.
!.......................................................................

      if (smeth == "itsol" .or. smeth == "itsol1") then

        l1=l_
        l2=l_

      elseif(smeth == 'it3dv' .or. smeth == 'it3drv') then
                               ! perform soln
                               ! only at last flux surface (l_=lrz).
        if ( ilast_lr == 1 ) then
          l1=1
          l2=lrz
        else
          l1=0
          l2=-1              !i.e., following ll do-loop is no-op
        endif
      endif

      iii=0                   !end of eqns for previous surface
      do ll=l1,l2
        call impvec(1,k,ll,sol(iii+1))
        iii=iii+inewjx_(ll)
      enddo

!     Set prmres error tolerance and max iterations internally:
      epsilon=gmres_tol
      maxits=400 !200
      iout=0 !38 ! 0 means no writing to fort.iout file.
               ! Writing into this file causes problems for MPI (I/O).
               ! Keep it 0, to avoid slow runs ! YuP[04-2017]
               ! Alternatively, set in your batch script:
               ! export FORT_BUFFERED=1
               !(or the csh equivalent: setenv FORT_BUFFERED 1)
               ! At NERSC, it was the default in before 2017
               ! but it caused problems with some
               ! newer compilers.
               ! It seems its removal causes the I/O to take longer.
               ! Yuri, the underscores gave bcompare a rought time. Remove this line.


      call cpu_time(tm1)
      call tmr_start(kt_gmres)

!--------------------------------------------------------------
!--------------------------------------------------------------
!     Put sol into rhs vector (i.e., as in soln from direct solve)
      if ( smeth == "itsol" .or. smeth == "itsol1" ) then
        call pgmres(n_rows_A,krylov1,rhs0,sol,vv,epsilon, &
             maxits,iout,a_csr,ja_csr,ia_csr,alu, &
             jlu,ju,ierr)
        rhs(1:n_rows_A)=sol(1:n_rows_A)
      elseif(smeth == 'it3dv') then
                               ! perform soln
                               ! only at last flux surface (l_=lrz).
        if ( ilast_lr == 1 ) then
!MPIINSERT_IF_RANK_EQ_0
!MPIINSERT_ENDIF_RANK
          call pgmres(n_rows_A,krylov1,rhs0,sol,vv,epsilon, &
               maxits,iout,a_csr,ja_csr,ia_csr,alu, &
               jlu,ju,ierr)
!MPIINSERT_IF_RANK_EQ_0
!MPIINSERT_ENDIF_RANK
          do inr = 1,n_rows_A
            rhs(inr)=sol(inr)
            !-> rhs(1:n_rows_A)=sol(1:n_rows_A) results in stack overflow
          enddo
        endif
      elseif(smeth == 'it3drv') then
                               ! perform soln
                               ! only at last flux surface (l_=lrz).
        if ( ilast_lr == 1 ) then

!MPIINSERT_IF_RANK_EQ_0
!MPIINSERT_ENDIF_RANK
          call pgmres(n_rows_A,krylov1,rhs0,sol,vv,epsilon, &
               maxits,iout,ac_csr,jac_csr,iac_csr,alu, &
               jlu,ju,ierr)
!MPIINSERT_IF_RANK_EQ_0
!MPIINSERT_ENDIF_RANK

          do inr = 1,n_rows_A
            rhs(inr)=sol(inr)
            !-> rhs(1:n_rows_A)=sol(1:n_rows_A) results in stack overflow
          enddo
        endif
      endif

      call tmr_stop(kt_gmres)
      call cpu_time(tm(1))
      tm1= tm(1) - tm1
      if (ierr /= 0) then
!MPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)'impavnc0 after pgmres, ierr=',ierr
        WRITE(*,*)'ierr=1 converg. not achieved in itmax iterations'
        WRITE(*,*)' -1 Initial guess seems to be the exact solution'
!MPIINSERT_ENDIF_RANK
        STOP 'ierr.ne.0, from pgmres'
      endif

    endif  ! on   smeth.eq.'itsol' .or. smeth.eq.'itsol1'
           ! .or. smeth.eq.'it3dv' .or. smeth.eq.'it3drv'

!..................................................................
!     Call direct solve Gaussian elimination algorithm.
!..................................................................

    if (lprlu) then
!       Iterative, with LU as preconditioner (it3dlu.f)
      call it3dput(l_,inewjx,ialu,jalu,aalu,rhs, &
        factor /= "disabled")
      if (lall3d) cycle !tdchief calls it3dslv after all surfaces
      call it3dslv(k,l_,l_,.false.)

    elseif (smeth == 'direct') then
!
      call cpu_time(tm1)

!     factorize matrix
!_cray  64-bit-compiler uses sgbtrf (from lapack library).
!_pc    32-bit-compiler uses dgbtrf (from lapack library).
      if (factor /= "disabled") then

        call tmr_start(kt_dgbtrf)
        if (lsparse) then
          call luspfac(l_,lrors,1,inewjx,ialu,jalu,aalu,flop,info)
          call tmr_stop(kt_dgbtrf)
          call tmr_flops(kt_dgbtrf,flop)
        else
          call dgbtrf(inewjx,inewjx,ml,mu,abd(1:md1abd,1:inewjx),md1abd, &
                      ipivot(1:inewjx),info)
          call tmr_stop(kt_dgbtrf)
          call tmr_flops_gbtrf(kt_dgbtrf,inewjx,ml,mu,ipivot)
        endif ! lsparse
        if (info /= 0) then
          if (.not.lsparse) &
            WRITE(*,*)' sum(abd),sum(ipivot)=',inewjx,md1abd, &
            sum(abd),sum(ipivot), size(abd),size(ipivot)
          PRINT *, &
            'ERR after sgbtrf in impavnc0: n,l_,kopt,icount_ampf,info,factor', &
            n,l_,kopt,icount_ampf,info,factor
          stop 'impavnc0 1'
        endif
      endif ! factor .ne. "disabled"

!     solve system
!_cray  64-bit-compiler uses sgbtrs (from lapack library).
!_pc    32-bit-compiler uses dgbtrs (from lapack library).

      call cpu_time(tm1)

      inbrhs = 1
      transpose = 'n'
      call tmr_start(kt_dgbtrs)
      if (lsparse) then
        call luspsol(1,inewjx,ialu,jalu,aalu,rhs,flop,info)
        call tmr_stop(kt_dgbtrs)
        call tmr_flops(kt_dgbtrs,flop)
      else
        call dgbtrs(transpose,inewjx,ml,mu,inbrhs, &
             abd(1:md1abd,1:inewjx),md1abd, &
             ipivot(1:inewjx),rhs(1:inewjx),inewjx,info)
        call tmr_stop(kt_dgbtrs)
        call tmr_flops(kt_dgbtrs,dble(inewjx)*(4.d0*ml+2.d0*mu+1.d0))
      endif ! lsparse

      if (info /= 0) then
        PRINT *,' warning after sgbtrs in impavnc0: info = ',info
        stop 'impavnc0 2'
      endif

    endif  !on smeth.eq.'direct'
    call tmr_start(kt_unpack)


!     Deallocate it3d related storage
       !-YuP  Problem: called during first iteration of eflditer;
       ! Should be after last nefiter iteration (which is unknown).
       ! Not really necessary to deallocate?

!     Copy the solution rhs to f
    if (smeth == "itsol" .or. smeth == "itsol1" &
         .or. smeth == "direct") then
      l1=l_
      l2=l_
    elseif(smeth == 'it3dv' .or. smeth == 'it3drv') then
                          ! soln performed only at last flux surface
      if ( ilast_lr == 1 ) then
        l1=1
        l2=lrz
      else
        l1=0
        l2=-1           !i.e., following ll do-loop is no-op
      endif
    endif  ! On soln_method

    iii=0                   !end of eqns for previous surface
    do ll=l1,l2
      if (.not.lprlu) call impvec(2,k,ll,rhs(iii+1))

      if (  ampfmod == "enabled" .and. kopt == 3 &
            .and. cqlpmod /= "enabled") then
        if(icount_ampf == 2)then ! this is fg=='g' function
          f(1:iymax,1,k,ll)=0.d0 !this is 'g' function: should be 0 at j=1
          f(1:iymax,0,k,ll)=0.d0 !this is 'g' function: should be 0 at j=0
        endif
      endif


      iii=iii+inewjx_(ll)
    enddo  !  On ll ; finished with updating f
    call tmr_stop(kt_unpack)

     ! Note, with MPI, and smeth.eq.'direct',
     ! parallelization is done over ll (l_) index.
     ! mpirank=0 is not doing calculations, only receiving data.

!.......................................................................
!     ampfmod="enabled"/kopt=3 section, to calculate time-advance
!     toroidal electric field according to Ampere_Faraday equations.
!.......................................................................

    if (  ampfmod == "enabled" .and. kopt == 3 &
          .and. cqlpmod /= "enabled") then

      if (icount_ampf == 1) then

              !             Store new f into fh
        fh(0:iymax+1,0:jx+1,1,l_)=f(0:iymax+1,0:jx+1,kelec,l_)
        !YuP[05-2017] corrected dcopy in the above line:
        !was iyjx2*ngen, but we only copy one species (kelec)
        factor="disabled"
        icount_ampf=2 !next, re-define rhs() for the 'g' function equations
        go to 10 ! return, for finding fg next

      elseif (icount_ampf == 2) then

      !             g function is in f, store into fg
        fg(0:iymax+1,0:jx+1,1,l_)=f(0:iymax+1,0:jx+1,kelec,l_)
        !YuP[05-2017] corrected dcopy in the above line:
        !was iyjx2*ngen, but we only copy one species (kelec)
!             Restore f with f_, and return.
        f(0:iymax+1,0:jx+1,kelec,l_)=f_(0:iymax+1,0:jx+1,kelec,l_)
        !YuP[05-2017] corrected dcopy in the above line:
        !was iyjx2*ngen, but we only copy one species (kelec)
        go to 999
      endif

    endif

!.................................................................
!     Differentiate the solution and compare with r.h.s.
!.................................................................
    if (smeth /= 'it3dv' .or. smeth /= 'it3drv') then
      if (iactst /= "disabled") call impchk(k)
    endif

!.......................................................................
!     compute vel source term needed in transport eq. for ADI method
!.......................................................................
    if (adimeth == "enabled" .and. transp == "enabled" &
      .and. n >= nonadi) call tdtrvsou(k)

!..................................................................
!     End of "k" (species) loop.
!..................................................................
  end do ! k



     !-YuP  Problem: called during first iteration of eflditer;
     ! Should be after last nefiter iteration (which is unknown).
     ! Not really necessary to deallocate?
999 continue



  return
end subroutine impavnc0


subroutine impvec(iway,k,ll,vec)
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use param_m, only: dp
  implicit none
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
end


subroutine luspadd(ieq,nvar,jcol,coef,ialu,jalu,aalu)
  use param_m, only: dp
  implicit none
!     Append row ieq, with nvar coefficients coef in columns jcol, to
!     the sparse matrix. Rows come in order. The columns are sorted.
!     If a column is given twice, the last coefficient is used, as in
!     the band storage. Columns are counted from 0 in jalu.
!     !SF[2026-12-27]
  integer :: ieq,nvar,jcol(nvar),ialu(*),jalu(*),jv,k,k0,k1
  real(dp) :: coef(nvar),aalu(*)
  k0=ialu(ieq)
  k1=k0
  do jv=1,nvar
    k=k1
    do while (k > k0)
      if (jalu(k) <= jcol(jv)-1) exit
      k=k-1
    enddo
    if (k > k0 .and. jalu(max(k,1)) == jcol(jv)-1) then
      aalu(k)=coef(jv)
    else
      jalu(k+2:k1+1)=jalu(k+1:k1)
      aalu(k+2:k1+1)=aalu(k+1:k1)
      jalu(k+1)=jcol(jv)-1
      aalu(k+1)=coef(jv)
      k1=k1+1
    endif
  enddo
  ialu(ieq+1)=k1
  return
end




!=======================================================================
!=======================================================================
real(dp) function z00(i,j,k)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use fpcoef_m
  use source_m
  use trans_m
  use work_m
  use param_m, only: dp
  implicit none
  integer :: i, j, k
  integer :: iboot
  real(dp) :: t00l_, t00u_, t0ml_, t0mu_, t0pl_, t0pu_, z00f, z00itl, z00itl1, &
    z00itu1, z00t
  include 'advnce.h'

!      CONTAINS     PG90 at GA couldn't accept this construct,
!                   complaining that functions in advnce.h were
!                   being redefined.

!     removed this construct for franklin.nerc.gov: pg compiler

!.......................................................................
!     z00 is the right hand side of the equation, and holds the
!     explicit-in-time rhs of the FP difference equations.
!
!     The terms involving the factors bsl, bsu , x**_ and t0**_
!     are related to calculation of the bootstrap effect.
!     We assume virtually that the distribution is skewed asymetrically
!     in the trapped region...that is we assume (virtually) that
!     f(itl).ne.f(itu) and that the difference is driven by
!     a df/dr term through bsl and bsu. Since this term involves f at
!     different radial positions, it cannot figure into the solution
!     implicitly, that is, it is differenced explicitly. The resulting
!     contributions appear below. There will be contributions from
!     i=itl-1, itu+1, itl and itu only.
!     All contributions are zero elsewhere, and are zero everywhere
!     if bootcalc= "disabled".   (Refer to Harvey et al, 1993 Sherwood
!     Theory Mtg; E. Westerhof and A.G. Peters, Computer Physics Comm.,
!     Vol. 95, p. 131-138 (1996).)
!.......................................................................


!     statement functions for itl or itu [depracated in f95]

  t0ml_(j)=qz(j)*( &
    cl(itl-1,j-1)*dj(itl,j-1,k,l_)*eym5(itl,l_)) &
    +r2y(j)*(-de(itl-1,j)*(1.-di(itl-1,j-1,k,l_))) &
    /(2.*dx(j))

  t00l_(j)= &
    +qz(j)*( &
    -cl(itl-1,j)*dj(itl,j,k,l_)*eym5(itl,l_) &
    +cl(itl-1,j-1)*(1.-dj(itl,j-1,k,l_))*eym5(itl,l_)) &
    +r2y(j)*(dd(itl-1,j)*(1.-di(itl-1,j,k,l_)) &
    +df(itl-1,j)*eym5(itl,l_))

  t0pl_(j)=qz(j)*( &
    -cl(itl-1,j)*eym5(itl,l_)*(1.-dj(itl,j,k,l_))) &
    +r2y(j)*de(itl-1,j)/(2.*dx(j))*(1.-di(itl-1,j+1,k,l_))


  t0mu_(j)=qz(j)*( &
    -cl(itu+1,j-1)*dj(itu,j-1,k,l_)*eyp5(itu,l_)) &
    +r2y(j)*( &
    +de(itu,j)*di(itu,j-1,k,l_))/(2.*dx(j))

  t00u_(j)= &
    +qz(j)*( &
    +cl(itu+1,j)*dj(itu,j,k,l_)*eyp5(itu,l_) &
    -cl(itu+1,j-1)*(1.-dj(itu,j-1,k,l_))*eyp5(itu,l_)) &
    +r2y(j)*( &
    -dd(itu,j) &
    *di(itu,j,k,l_) &
    +df(itu,j)*eyp5(itu,l_))

  t0pu_(j)=qz(j)*( &
    +cl(itu+1,j)*(1.-dj(itu,j,k,l_))*eyp5(itu,l_)) &
    +r2y(j)*( &
    -de(itu,j)*di(itu,j+1,k,l_)/ &
    (2.*dx(j)))



!  Test if bootstrap calc is needed (giving iboot=1)
  iboot=0
  if (bootcalc /= "disabled" .and. &
       (i == (itl-1).or.i == itl.or. &
        i == itu.or.i == (itu+1))) iboot=1

  z00f=vptb(i,lr_)*(f_(i,j,k,l_)/dtreff+so(i,j)) + &
       spasou(i,j,k,lspas_)

  if (iboot == 1) then
    if (i == (itl-1)) then
!              itl-1 case:
      z00itl1=z00f &
           -xpm(i,j)*bsl(j-1,k,l_)-xp0(i,j)*bsl(j,k,l_) &
           -xpp(i,j)*bsl(j+1,k,l_)
      z00t=z00itl1
    else
!              itu+1 case:
      if (i == (itu+1))then
        z00itu1=z00f &
             -xmm(i,j)*bsu(j-1,k,l_)-xm0(i,j)*bsu(j,k,l_) &
             -xmp(i,j)*bsu(j+1,k,l_)
        z00t=z00itu1
!              itl (or itu)case:
      else
        z00itl=z00f &
             -(t0ml_(j)*bsl(j-1,k,l_)+t00l_(j)*bsl(j,k,l_) &
             +t0pl_(j)*bsl(j+1,k,l_)+t0mu_(j)*bsu(j-1,k,l_) &
             +t00u_(j)*bsu(j,k,l_)+t0pu_(j)*bsu(j+1,k,l_))
        z00t=z00itl
      endif
    endif
    z00=z00t

  else ! iboot=0
    z00=z00f
  endif

end function z00


!      end of file impavnc0.f
