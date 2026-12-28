module diagentr_mod
  use bcast_mod, only: bcast
  use bsl_mod, only: bsl
  use bsu_mod, only: bsu
  use coefefad_mod, only: coefefad
  use coefegad_mod, only: coefegad
  use coefload_mod, only: coefload
  use coefmidv_mod, only: coefmidv
  use coefrfad_mod, only: coefrfad
  use coefsyad_mod, only: coefsyad
  use diagwrng_mod, only: diagwrng
  implicit none
  private
  public :: diagentr, diagentr_vol, gfi, gfu

contains

subroutine diagentr(lefct,k)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use dist_m
  use equil_m
  use fpcoef_m
  use source_m
  use trans_m
  use urf_m
  use work_m
  use param_m, only: dp
  integer :: lefct, k
  integer :: i, iperiod, j
  real(dp) :: const, constm, gfi_n, gfi_o, gfu_n, gfu_o, s, s_cynt2, tim1, timedf, &
    timeon, timespn, tott, xrf

!..................................................................
!     This routine computes the FSA energy transfer diagnostics
!     in Watts/cc.
!     Lefct defines the physical process under consideration.
!     Entr(k,lefct,l_) will contain the energy transfer to species "k"
!     from process lefct
!
!     lefct =
!
!     -1  means power to species "k" from background Maxwellian electrons
!     is computed.  This number (reflecting collisions) will in general
!     be negative, since the Maxwellians normally are at
!     a lower average energy than the general species.
!
!     0 means power to species "k" from all background Maxwellian ions
!     is computed.  This number (reflecting collisions) will usually
!     be negative, since the Maxwellians normally are at
!     a lower average energy than the heated general species.
!
!     1 reflects collisional power transfer to species "k" from all
!     general species (includes self-collisions - a measure of error).
!
!     2 reflects power to "k" from D.C. electric field.
!
!     3 reflects power to "k" from RF wave field.
!
!     4 entr(k,4,l_) will equal the sum of all PHYSICAL processes
!     contributing to energy transfer between and to species.
!
!     5 Ion beam source power transfer.

!     6 Loss orbit energy transfer (subroutine losscone).

!     7 Toroidal losses (subroutine losstor).
!
!     8 Power lost to system due to particles advecting over x=xmax
!     terminator.
!
!     9 Power computed from df/dt. Should equal entr(k,4,l_). In other
!     words 9 comes from the l.h.s. of the equation and 4 from the
!     r.h.s of the equation. [BH180807: Check if calc'd before or
!     after density rescaling.  Particles could be lost off the grid,
!     then rescaled back to, for example, achieve a SS.  See 13.]
!
!     10 Power gained by setting negative values of f(i,j,l_)
!     to zero after each time step.
!     This is not a physical process, but an error diagnostic.
!
!     11 Power due to synchrotron radiation (should be negative).
!
!     12 Power due to phenomenological energy losses (should
!     be negative).
!
!     13 Power due to rescaling density (BH180807: Need to add this calc).
!
!     14-

!BH180906:  Need to add power related to distr function scaling.
!
!

  include 'advnce.h'
  ncentr=ncentr+1

!..................................................................
!     Zero out coefficient arrays.
!..................................................................

  call bcast(da,zero,iyjxp1)
  call bcast(db,zero,iyjxp1)
  call bcast(dc,zero,iyjxp1)
  dd=zero !YuP[2019-07-08] added initialization;
  de=zero !YuP[2019-07-08] added initialization; used by hfi,hfu
  df=zero !YuP[2019-07-08] added initialization; used by hfi,hfu

!..................................................................
!     Accordng to the value of lefct, execute a jump.
!..................................................................

  if (lefct /= 4) entr(k,lefct,l_)=0.

  if (lefct == -1) then
    do j=1,jx
      do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
        !Note that for meshy="fixed_mu" iy_(l_) can be less than iy
        da(i,j)=eal(i,j,k,1,lcof_)
        db(i,j)=ebl(i,j,k,1,lcof_)
        dc(i,j)=0.
      end do
    end do
    go to 1000  !l 227

  elseif (lefct == 0) then
    do j=1,jx
      do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
        !Note that for meshy="fixed_mu" iy_(l_) can be less than iy
        da(i,j)=eal(i,j,k,2,lcof_)
        db(i,j)=ebl(i,j,k,2,lcof_)
        dc(i,j)=0.
      end do
    end do
    go to 1000  !l 227

  elseif (lefct == 1) then
    if (colmodl == 1) go to 3000
    do j=1,jx
      do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
        !Note that for meshy="fixed_mu" iy_(l_) can be less than iy
        da(i,j)=cal(i,j,k,lcof_)-(eal(i,j,k,1,lcof_)+eal(i,j,k,2,lcof_))
        db(i,j)=cbl(i,j,k,lcof_)-(ebl(i,j,k,1,lcof_)+ebl(i,j,k,2,lcof_))
        dc(i,j)=ccl(i,j,k,lcof_)
      end do
    end do
    go to 1000  !l 227

  else if (lefct == 2) then
    if (abs(elecfld(lr_)) < 1.e-9 .or. n < nonel .or. n > &
      noffel) go to 3000
    call coefefad(k)
    go to 1000

  elseif (lefct == 3) then
    xrf=0.
    if (vlhplse /= "disabled" .and. (vlhmod == "enabled".or. &
      vlfmod == "enabled")) then
      if (vlhplse == "tauee") then
        timespn=tauee(lr_)*(vlhpon+vlhpoff)
        timeon=tauee(lr_)*vlhpon
      else
        timespn=vlhpon+vlhpoff
        timeon=vlhpon
      endif
      iperiod=timet/timespn
      tim1=iperiod*timespn
      timedf=timet-tim1
      if (timedf <= timeon) then
        call coefrfad(k,xrf)
        go to 1000
      endif
    else if (n >= nonrf(k) .and. n < noffrf(k)) then
      call coefrfad(k,xrf)
      go to 1000
    endif
    go to 3000

  elseif (lefct == 4) then
    go to 3000

  elseif (lefct == 5) then
    if (nso == 0) go to 3000 ! source is not allocated
    if (n < nonso(k,1) .or. n > noffso(k,1)) go to 3000
    call bcast(tam1,zero,jx)
    if (l_ == lmdpln_) then !For CQLP, source is set at l_=1 only
      call dcopy(iyjx2,source(0,0,k,l_),1,so,1) !after[2022-02-11]
    else
      so=0.d0
    endif
    do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
      !Note that for meshy="fixed_mu" iy_(l_) can be less than iy
      do j=1,jx
        tam1(j)=tam1(j)+so(i,j)*cynt2(i,l_)*vptb(i,lr_)
      end do
    end do
    s=0.
    do j=1,jx
      s=s+tam1(j)*tcsgm1(j)*cint2(j)
    end do
    entr(k,lefct,l_)=s*fions(k)*one_*1.602e-16*zmaxpsii(lr_)
    go to 2000

  elseif (lefct == 6 .or. lefct == 7) then
    if(lefct == 6) then
      call coefload(k)
      call dcopy(iyjx2,gon(0,0),1,temp1(0,0),1)
      go to 105
    endif
    call coefload(k)
    do j=1,jx
      do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
        !Note that for meshy="fixed_mu" iy_(l_) can be less than iy
        temp1(i,j)=1./taulos(i,j)
      end do
    end do
105 continue
    call bcast(tam1,zero,jx)
    do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
      !Note that for meshy="fixed_mu" iy_(l_) can be less than iy
      do j=1,jx
        tam1(j)=tam1(j)-f(i,j,k,l_)*temp1(i,j) &
          *vptb(i,lr_)*cynt2(i,l_)
      end do
    end do
    s=0.
    do j=1,jx
      s=s+tam1(j)*cint2(j)*tcsgm1(j)
    end do
    entr(k,lefct,l_)=s*one_*fions(k)*1.602e-16*zmaxpsii(lr_)
    go to 2000

  elseif (lefct == 8) then
    entr(k,8,l_)=sgain(4,k,l_)/dtreff*tcsgm1(jx)*fions(k) &
      *1.602e-16*zmaxpsii(lr_)
    go to 2000

  elseif (lefct == 9) then
    call bcast(tam1,zero,jx)
    do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
      !Note that for meshy="fixed_mu" iy_(l_) can be less than iy
      do j=1,jx
        tam1(j)=tam1(j)+vptb(i,lr_)*(f(i,j,k,l_) &
          -f_(i,j,k,l_))*cynt2(i,l_)
      end do
    end do
    s=0.
    do j=1,jx
      s=s+tam1(j)*tcsgm1(j)*cint2(j)
    end do
    entr(k,9,l_)=s*one_*fions(k)*1.602e-16*zmaxpsii(lr_)/dtreff
    go to 3000

  elseif (lefct == 10) then
    entr(k,10,l_)=engain(k,l_)*1.602e-16*fions(k)/dtreff* &
      zmaxpsii(lr_)
    go to 2000

  elseif (lefct == 11) then
    if (k /= kelecg .or. syncrad == "disabled") go to 3000
    call coefsyad(k)
    go to 1000

  elseif (lefct == 12) then
    if(tauegy(k,lr_) <= 0.)  go to 3000
    call coefegad(k)

  elseif (lefct >= 13) then
    call diagwrng(5)
  endif

!..................................................................
!     Compute the power by evaluating the r.h.s. of the pde.
!..................................................................

1000 continue
  call bcast(tam1,zero,jx)
  call bcast(tam2,zero,jx)
!..................................................................
!     Redefine the coefficients at the j+1/2 mesh points
!..................................................................
  call coefmidv(da,1)
  call coefmidv(db,2)
  call coefmidv(dc,3)

!..................................................................
!     If splitting scheme was utilized..
!..................................................................

  if (implct == "disabled") then
    call dcopy(iyjx2,f_(0,0,k,l_),1,temp1(0,0),1)
  endif

!..................................................................
!     Collisional or RF powers, from fluxes
!..................................................................

  !YuP: this (i,j)-loop is the main "drain" for cpu time
  do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
    !Note that for meshy="fixed_mu" iy_(l_) can be less than iy
    !09-09-2015 checked: almost no change when skipping i=1 and i=iy
    s_cynt2=cynt2(i,l_)
    if (cqlpmod /= "enabled") then
      if (i >= itl .and. i <= iyh) s_cynt2=2.*cynt2(i,l_)
      ! Factor of 2 above because of skipping half trapped region?
      if (i > iyh .and. i <= itu) cycle !next i
    endif
    if (implct == "disabled") then
      gfu_o=gfu(i,0,k)
      do j=1,jx-1
        gfu_n=gfu(i,j,k)
        tam1(j)=tam1(j)+(gfu_n-gfu_o)*s_cynt2 ! Difference of fluxes
        tam2(j)=tam2(j)+(gfu_n+gfu_o)*0.5*s_cynt2 ! Median flux
        gfu_o=gfu_n
      end do
    else  !i.e., implct case
      gfi_o=gfi(i,0,k)
      do j=1,jx-1
        gfi_n=gfi(i,j,k)
        tam1(j)=tam1(j)+(gfi_n-gfi_o)*s_cynt2 ! Difference of fluxes
        tam2(j)=tam2(j)+(gfi_n+gfi_o)*0.5*s_cynt2 ! Median flux
        gfi_o=gfi_n !2x-faster way of calc. SUM[gfi(i,j)-gfi(i,j-1)]
      end do
    endif
  end do ! i
  tott=0.
  do j=1,jx-1
    tott=tott+tam1(j)*tcsgm1(j)  !tcsgm1=2*(clight/vnorm)**2*(gamma-1)
  end do

!..................................................................
!     Above collisional calc uses power=integral du**3*energy*df/dt.
!     Would be interesting to compare with calc after u-integration
!     by parts, which sums up gfu*(u/gamma).  [BH180803].
!..................................................................

!..................................................................
!     Compute the local (in v) RF power deposition and cumulative sum
!..................................................................

  const= 1.602e-16*zmaxpsii(lr_)*fions(k)*one_
  constm= 1.e-7*vnorm**2*fmass(k)*zmaxpsii(lr_)*one_
  if (lefct == 3) then
    do j=1,jx
      ![YuP 09-09-2015] The above expression is based on
      !difference of fluxes, like (F_j+0.5 - F_j-0.5)/dx .
      !Such form is prone to numerical errors because effectively
      !it involves the 2nd deriv. of distr.func.
      !Better - integrate analytically by parts,
      !then - the power is expressed through the flux itself
      !(not a derivative of flux). This is how it is done for powurf
      !(or powrf array), so why not the same approach here, too?
      ! Here is the alternative expression, based on flux
      !(instead of deriv. of flux):
      pwrrf(j,k,l_)= -tam2(j)*constm*x(j)*gammi(j)
      !With this version, The profile of pwrrf is much better -
      !no negative part, and no "spikes" in plot versus x(j).
      !The total integrated powers - same as with original version.
      !BH180808: Actually, there is no particular problem with the
      ! negative part of pwrrf(j,,), or s"spikes".  After the
      ! integration by parts, a different understanding of pwrrf(j,,)
      ! may emerge.  I always thought the neg part pwrrf(j,,)
      ! represented the effect of digging out of the distribution
      ! function by the RF diffusion, and QL diffusing these
      ! particles to higher velocity.
    end do ! j

  !YuP[2019-07-08]For no-RF runs, all these values are supposed to be zero:
  !Initially they are zero (see the beginning of this subr.),
  !but after a call coefmidv(db,2) [see few lines above]
  ! the values of db(i,j) are reset to a small non-zero value em40,
  ! and it results in non-zero values of RF power in diagentr(*,lefct=3)
  ! After commenting that line in coefmidv,
  ! the values of pwrrf are 0. (in no-RF runs).

    pwrrfs(1,k,l_)=dx(1)*pwrrf(1,k,l_)
    do j=2,jx
      pwrrfs(j,k,l_)=pwrrfs(j-1,k,l_)+dx(j)*pwrrf(j,k,l_)
    enddo
  endif ! lefct.eq.3

  entr(k,lefct,l_)=tott*const
2000 entr(k,4,l_)=entr(k,4,l_)+entr(k,lefct,l_)
3000 continue
  return
end subroutine diagentr
!
!
!=====================================================================

subroutine diagentr_vol
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use equil_m
  integer :: k, ll, llefct, lrr

!     Integrate the FSA power densities over volume.

  if (cqlpmod == "enabled") return

!BH050616:  There is a code misfunction below, wherein
!           entrintr(k,lefct) appears not to be zeroed
!           out from time-step to time step in the
!           following.  However, when write(*,*) statements
!           are enabled, the problem disappears.  Have not
!           been able to track down problem.  Will try with
!           updated lf95 compiler at GA.
!           BH added the if(ll.eq.1)-statement below, and
!           code seems to be executing OK....  But needs more work!

!BH120807:  corrected previous use of do lefect=-1,15, since conflict w
!BH120807:  subrtine arg.  Maybe this was cause of BH050616 prblm below?
  do llefct=-1,15
    do k=1,ngen
      entrintr(k,llefct)=0.0
      do ll=1,lrz
!BH050616:  Added if statement since above zeroing of entrintr
!BH050616:  is not working?
         !YuP/commented: if(ll.eq.1) entrintr(k,llefct)=0.0
         !YuP[2023-01-03] It seems the issue is resolved after
         !making entrintr() a pointer (was - static allocation).
        lrr=lrindx(ll)
        entrintr(k,llefct)=entrintr(k,llefct)+ &
             entr(k,llefct,ll)*dvol(lrr)
      enddo
    enddo
  enddo

  return
end subroutine diagentr_vol

!
!
!=====================================================================

real(dp) function gfi(i,j,k)
!..................................................................
!     Express the velocity flux at (i,j+1/2)
!..................................................................
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use fpcoef_m
  use trans_m
  use work_m
  use param_m, only: dp
  integer :: i, j, k
  real(dp) :: gfii
  include 'advnce.h'

  if((i /= itl .and. i /= itu) .or. symtrap /= "enabled") then
    gfii= dc(i,j)*0.5*dyi(i,l_)*(fpjp(i,j)-fpj0(i-1,j))
  else
    gfii= &
      +cl(itl-1,j)*eyp5(itl-1,l_)*(fpjp(itl-1,j)-fpj(itl-1,j)) &
      +2.*cl(itl+1,j)*eyp5(itl,l_)*(fpj(itl+1,j)-fpj(itl,j)) &
      +cl(itu+1,j)*eyp5(itu,l_)*(fpj(itu+1,j)-fpj0(itu,j))
  endif

  gfi=da(i,j)*fpj(i,j) &
     +db(i,j)*exp5(j)*(f(i,j+1,k,l_)-f(i,j,k,l_)) +gfii

end function gfi

!
!
!=====================================================================

real(dp) function gfu(i,j,k)
!..................................................................
!     Define the flux related quantities G ( H not needed for
!     the power calculation) used in the r.h.s. of the FP eqn.
!..................................................................
  use const_m
  use mesh_m
  use surf_m
  use dist_m
  use fpcoef_m
  use trans_m
  use work_m
  use param_m, only: dp
  integer :: i, j, k
  real(dp) :: gfuu
  include 'advnce.h'

  if(i /= itl  .and. i /= itu) then
    gfuu=dc(i,j)*(f1j(i+1,j)-f1j(i-1,j))*0.5*dyi(i,l_)
  else
    gfuu=cdf(j)
  endif

  gfu=da(i,j)*f2j(i,j) &
     +db(i,j)*(temp2(i,j+1)-temp2(i,j))*exp5(j) +gfuu

end function gfu
!
!=====================================================================
!

end module diagentr_mod
