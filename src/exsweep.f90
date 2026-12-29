module exsweep_mod
  use bsl_mod, only: bsl
  use bsu_mod, only: bsu
  use coefmidt_mod, only: coefmidt
  use coefmidv_mod, only: coefmidv
  use coefstup_mod, only: coefstup
  use coefwti_mod, only: coefwti
  use coefwtj_mod, only: coefwtj
  use diagxswt_mod, only: diagxswt
  use diagxswx_mod, only: diagxswx
  use exsweept_mod, only: exsweept
  use exsweepx_mod, only: exsweepx
  implicit none
  private
  public :: exsweep

contains

subroutine exsweep
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use fpcoef_m
  use trans_m
  use work_m
  use param_m, only: dp
  integer :: i, j, jj, k
  real(dp) :: s, t

!..................................................................
!     Time advancement routine - uses splitting scheme
!     (called if implct.ne.enabled)
!..................................................................


  include 'advnce.h'
!.......................................................................

  navnc=navnc+1

!..................................................................
!     Copy current distribution into f_.
!..................................................................

  call dcopy(iyjx2*ngen,f(0,0,1,l_),1,f_(0,0,1,l_),1)

!..................................................................
!     loop over all time advanced species..
!..................................................................

  do k=1,ngen

!..................................................................
!     normalized time step..
!..................................................................

    rbgn=1./dtr

!..................................................................
!     The routine coefstup(k) does the following:
!     Preset all coefficients to zero. da, db, and dc are the three
!     coefficients asscoiated with the velcoity (v) flux while
!     dd, de, df are associated with the theta flux. The contribution
!     from the Krook operator (cah(i,j)*f(i,j,l_)) is stored in cah.
!     Note cah does not contribute to da through df. These six
!     coefficients incorporate only wave-particle, collisional and
!     d.c. electric field effects. The ion source is represented
!     through so(i,j).
!     The routine coefstup(k) adds into the above arrays all the relevan
!     physics.
!..................................................................

    call coefstup(k)

!..................................................................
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
!..................................................................

!..................................................................
!     first the velocity flux..
!..................................................................

    call coefmidv(da,1)
    call coefmidv(db,2)
    call coefmidv(dc,3)

!..................................................................
!     the theta flux..
!..................................................................

    call coefmidt(dd,1)
    call coefmidt(de,2)
    call coefmidt(df,3)

!..................................................................
!     The differencing is done ala Chang and Cooper as generalized
!     by Karney to 2-D. This requires defining a couple of arrays
!     di(i,j,k,l_) and dj(i,j,k,l_) which are used to define f at mid mesh
!     points: to wit f(i,j+1/2,k,l_)=f(i,j+1,k,l_)*(1.-dj(i,j,k,l_))+
!     f(i,j,k,l_)*dj(i,j,k,l_). Similarly for theta.
!     The routine coefwtj and coefwti are used to
!     determine the dj and di arrays.
!..................................................................

    call coefwtj(k)
    call coefwti(k)

!..................................................................
!     copy the distribution function into temp1
!..................................................................

    call dcopy(iyjx2,f(0,0,k,l_),1,temp1(0,0),1)
    temp2=zero  ! also the edges, which are copied to f

!..................................................................
!     Initialize at x=0 for the forward recursion of the velocity
!     sweep. This boundary condition is a conservative 0 flux condition.
!     The quantities egg and fgg defined below in the forward recursion
!     will be used in the backward recursion to compute f (at n+1/2).
!     f(i,j,l_)=egg(i,j)*f(i,j+1,l_)+fgg(i,j)
!..................................................................

!dir$ ivdep
    do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)

!..................................................................
!     da(i,0)=db(i,0)=dc(i,0)=0 forces G(i,0)=0. Thus the equation at
!     x=0 is effectively
!
!     df/dt = G(i,1)*integration coefficient
!
!     Recall the quantity G(i,j) is really defined at G(i,j+1/2).
!..................................................................

      fgg(i,1)=delx(i,1)/betx(i,1)
      egg(i,1)=alpx(i,1)/betx(i,1)
    end do

!..................................................................
!     Complete the forward recursion for egg and fgg
!..................................................................

    do j=2,jxm1
!dir$ ivdep
      do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
        egg(i,j)=alpx(i,j)/(betx(i,j)-gamx(i,j)*egg(i,j-1))
        fgg(i,j)=(delx(i,j)+gamx(i,j)*fgg(i,j-1))/ &
          (betx(i,j)-gamx(i,j)*egg(i,j-1))
      end do
    end do

!..................................................................
!     A boundary equation is needed at x=xmax (j=jx). This is
!     effectively a free fall (hyperbolic) condition if characteristics
!     are leaving the system and zero flux with f(i,jx,l_) approximately
!     zero if characteristics are entering the system.
!     Note that we have arbitrarily set db(i,jx)=db(i,jx-1)=dc(i,jx)=
!     dc(i,jx-1)=0 for all i for purposes of time advancement. If
!     advection dominates (da dominates) setting diffusion equal to
!     zero does not pose a problem. If diffusion dominates then xmax
!     has to have been chosen high enough that f is close to zero. Thus
!     setting db and dc equal to zero here should not disturb the
!     solution.
!
!     Determine temc1 and temc2 such that
!
!     f(i,jx,l_)=temc1(i)*f(i,jx-1,l_)+temc2(i)
!..................................................................

!dir$ ivdep
    do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
      temc1(i)=gamx(i,jx)/betx(i,jx)
      temc2(i)=delx(i,jx)/betx(i,jx)
    end do

!..................................................................
!     Solve for f(i,jx,l_)=temp2 using the coefficients for the equation
!     developed in do loops 60 and 40.
!..................................................................

    do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
      temp2(i,jx)=(temc1(i)*fgg(i,jx-1)+temc2(i)) &
        /(1.-temc1(i)*egg(i,jx-1))
    end do

!..................................................................
!     Backsolve to determine solution at end of velocity split.
!..................................................................

    do jj=1,jxm1
      j=jx-jj
      do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
        temp2(i,j)=egg(i,j)*temp2(i,j+1)+fgg(i,j)
      end do
    end do

!..................................................................
!     if desired call routine to check accuracy of differencing
!..................................................................

    if (iactst /= "disabled") call exsweepx(k)

!..................................................................
!     compute density diagnostics and if desired set negative values
!     of distribution function to 0
!..................................................................

    call diagxswx(k)
!..................................................................
!     store distribution function after velocity split in fxsp
!..................................................................

    call dcopy(iyjx2,temp1(0,0),1,fxsp(0,0,k,lfxsp_),1)

!..................................................................
!     velocity split done - commence with theta split
!
!
!     There will be three (forward) sweeps all of which tie into each
!     other at the pass/trapped boundary. Begin the forward sweeps at
!     y=0, pi/2 and pi. They terminate at  y(itl,l_), y(itl,l_) or y(itu
!     (the lower or upper p/t boundary. All sweeps utilize 0 flux
!     boundary conditions at the outside edges.
!..................................................................

!dir$ ivdep
    do j=2,jx
      egg(1,j)=alpy(1,j)/bety(1,j)
      egg(iyh,j)=gamy(iyh,j)/bety(iyh,j)
      egg(iy_(l_),j)=gamy(iy_(l_),j)/bety(iy_(l_),j)
      fgg(1,j)=dely(1,j)/bety(1,j)
      fgg(iyh,j)=dely(iyh,j)/bety(iyh,j)
      fgg(iy_(l_),j)=dely(iy_(l_),j)/bety(iy_(l_),j)
    end do

!..................................................................
!     complete the first sweep over the three regions of the theta mesh
!..................................................................

    do i=2,itl-1
!dir$ ivdep
      do j=2,jx
        egg(i,j)=alpy(i,j)/(bety(i,j)-gamy(i,j)*egg(i-1,j))
        fgg(i,j)=(dely(i,j)+gamy(i,j)*fgg(i-1,j))/(bety(i,j) &
          -gamy(i,j)*egg(i-1,j))
      end do
    end do
    do i=iy_(l_)-1,iy_(l_)+2-itl,-1
      do j=2,jx
        egg(i,j)=gamy(i,j)/(bety(i,j)-alpy(i,j)*egg(i+1,j))
        fgg(i,j)=(dely(i,j)+alpy(i,j)*fgg(i+1,j))/(bety(i,j) &
          -alpy(i,j)*egg(i+1,j))
      end do
    end do
    do i=iyh-1,itl+1,-1
      do j=2,jx
        egg(i,j)=gamy(i,j)/(bety(i,j)-alpy(i,j)*egg(i+1,j))
        fgg(i,j)=(dely(i,j)+alpy(i,j)*fgg(i+1,j))/(bety(i,j) &
          -alpy(i,j)*egg(i+1,j))
      end do
    end do

!..................................................................
!     At the pass/trapped boundary conservation conditions hold. The
!     r.h.s. of the Fokker-Planck equation will be proportional to:
!
!     -H(itl-1/2) + 2.*H(itl+1/2) + H(itu+1/2).
!
!     This translates to an equation of the form:
!
!     -alpha*f(itl+1,l_) +beta*f(itl,l_) -gamma*f(itl+1,l_) -alpa*f(itu
!
!     = delta(itl)
!
!     and these coefficients are near neighbors to alpy, bety, etc
!     used at the other points of the domain. Compute alpha - delta
!     and store them in tam1-tam5
!..................................................................

    do j=2,jx
      tam1(j)=alpy(itl,j)
      tam2(j)=.5*(bety(itl,j)+bety(itu,j))
      tam3(j)=.5*gamy(itl,j)
      tam4(j)=.5*alpy(itu,j)
      tam5(j)=.5*(dely(itl,j)+dely(itu,j))
    end do

!..................................................................
!     The equation whose coefficients are defined in do loop 180
!     involves f at the points itl+1, itl-1, itu+1 as well as itl.
!     The recursive equations developed in do loops 120, 140, 160
!     can be employed to recast this equation so that it has only
!     one unknown: f(itl,j,l_). Solve for f(itl,j,l_)=f(itu,j,l_).
!..................................................................

    do j=2,jx
      tam6(j)=tam2(j)-tam1(j)*egg(itl+1,j)-tam3(j)*egg(itl-1,j)- &
        tam4(j)*egg(iy_(l_)+2-itl,j)
      tam7(j)=tam5(j)+tam1(j)*fgg(itl+1,j)+tam3(j)*fgg(itl-1,j)+ &
        tam4(j)*fgg(iy_(l_)+2-itl,j)
      temp2(itl,j)=tam7(j)/tam6(j)
      temp2(itu,j)=temp2(itl,j)
    end do

!..................................................................
!     backsolve over three regions to obtain distribution
!..................................................................

    do i=itl-1,1,-1
!dir$ ivdep
      do j=2,jx
        temp2(i,j)=egg(i,j)*temp2(i+1,j)+fgg(i,j)
      end do
    end do
    do i=itl+1,iyh
!dir$ ivdep
      do j=2,jx
        temp2(i,j)=egg(i,j)*temp2(i-1,j)+fgg(i,j)
      end do
    end do
    do i=iy_(l_)+2-itl,iy_(l_)
!dir$ ivdep
      do j=2,jx
        temp2(i,j)=egg(i,j)*temp2(i-1,j)+fgg(i,j)
      end do
    end do

!..................................................................
!     Add the contribution of krook operator + source at v=0.
!     At x=0 f is clearly isotropic and will be averaged
!     over theta below.
!..................................................................

    do i=1,iy_(l_)
      temc1(i)=.5*so(i,1)+temp1(i,1)*rbgn
      temc2(i)=rbgn-.5*cah(i,1)
      temp2(i,1)=temc1(i)/temc2(i)
    end do

!..................................................................
!     update f in upper half of trapping region using symmetry.
!..................................................................

    do j=1,jx
!dir$ ivdep
      do i=itl+1,iyh
        temp2(iy_(l_)+1-i,j)=temp2(i,j) !!YuP[2021-03-11] iy-->iy_(l_)
      end do
    end do

!..................................................................
!     difference solution - compare with right side.
!..................................................................

    if (iactst /= "disabled") call exsweept(k)

!..................................................................
!     compute density diagnostics and set negative values of f to 0.
!..................................................................

    call diagxswt(k)

!..................................................................
!     redefine f at v=0 so it is unique
!..................................................................

    s=0.
    t=0.
    do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
      s=s+vptb(i,lr_)*cynt2(i,l_)
      t=t+vptb(i,lr_)*cynt2(i,l_)*temp2(i,1)
    end do
    do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
      temp1(i,1)=t/s
    end do

!..................................................................
!     store new distribution in f.
!..................................................................

    call dcopy(iyjx2,temp1(0,0),1,f(0,0,k,l_),1)
  end do
  return
end subroutine exsweep

end module exsweep_mod
