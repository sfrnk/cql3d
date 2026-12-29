module bsl_mod
  use lookup_mod, only: lookup
  use param_m, only: dp
  implicit none
  private
  public :: bsl, bsl_alloc
  real(dp), allocatable :: bsl_s(:,:,:)  ! (0:jx+1,lrz,ngen), jumps for bootupdt="disabled"

contains

subroutine bsl_alloc
  use input_m
  if (bootcalc == "disabled" .or. allocated(bsl_s)) return
  allocate(bsl_s(0:jx+1,lrz,ngen))
  bsl_s=0.d0
end subroutine bsl_alloc

real(dp) function bsl(jj,kk,ll)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use equil_m
  use param_m, only: dp
  integer :: jj, kk, ll
  integer :: irrr, jjj
  real(dp) :: bsl_, bsum, dfdr, f_irrr, p1, p2, p3, qb_mc, rban, rrr, weightl, weightu
!      f_ is passed in a module

!.........................................................................
!     This routine is used to compute the skewing effect at the p/t bndry
!     due to the bootstrap effect. It is not used if bootcalc="disabled",
!     or if advnce="explicit" or if lrz=1
!     Subroutine bsl is for the lower theta tp-bndry at i=itl.
!     There is also a separate subroutine bsu for the upper itu bndry.
!.........................................................................
! YuP[2019-12-12] migrated corrections from CQL3D-FOW version
!     YuP [2014-05-22] Corrected dfdr definition, and also rban.
!     See comment in bsu.f90.

  bsl=0.
  if (bootcalc == "disabled") return
  if (implct /= "enabled" .or. lrz == 1 .or. n < nonboot) return
  if (jj <= 2) return  ! YuP[07-24-2014] added:
                      ! df/dtheta should be 0 for j=1 and 2,
                      ! so do not apply bootstrap modifications.
                      ! Tests: difference in 4th-5th digit

  qb_mc=bnumb(kk)*charge*bthr(ll)/(fmass(kk)*clight)

  jjj=max(jj,1)   ! to limit from below, for x(jjj)
  jjj=min(jjj,jx) ! to limit from above, for x(jjj)
  rban= 0.45*cursign*x(jjj)*coss(itl_(ll),ll)*vnorm/qb_mc
  ! YuP [140522] factor 0.45 added in rban

  if (bootcalc == "method1") then

    if (n == nonboot.or.bootupdt == "enabled") then
      if (ll == 1) then
        p1=rpcon(ll+1)-rpcon(ll)
        p2=rpcon(ll+2)-rpcon(ll+1)
        p3=rpcon(ll+2)-rpcon(ll)
        dfdr=-(p1+p3)/(p1*p3)*f_(itl_(ll),jj,kk,ll) &
             +p3/(p1*p2)*f_(itl_(ll+1),jj,kk,ll+1) &
             -p1/(p2*p3)*f_(itl_(ll+2),jj,kk,ll+2)
      elseif (ll == lrz) then
        p1=rpcon(ll-1)-rpcon(ll-2)
        p2=rpcon(ll)-rpcon(ll-1)
        p3=rpcon(ll)-rpcon(ll-2)
        dfdr=+p2/(p1*p3)*f_(itl_(ll-2),jj,kk,ll-2) &
             -p3/(p1*p2)*f_(itl_(ll-1),jj,kk,ll-1) &
             +(p2+p3)/(p2*p3)*f_(itl_(ll),jj,kk,ll)
      else ! 1<ll<lrz
        p1=rpcon(ll)-rpcon(ll-1)
        p2=rpcon(ll+1)-rpcon(ll)
        p3=rpcon(ll+1)-rpcon(ll-1)
        dfdr=(f_(itl_(ll+1),jj,kk,ll+1)-f_(itl_(ll-1),jj,kk,ll-1))/ &
          p3 !-> same results as above dfdr, up to 4th digit
      endif
      bsl_=-bootsign*dfdr*rban
      bsl_s(jj,ll,kk)=bsl_  ! save into array
    else  ! n>nonboot
      bsl_=bsl_s(jj,ll,kk)  ! use saved array
    endif ! n=nonboot

!     Limit the jump at trapped-passing boundary to 0.2*(distn functn).
!     If getting larger values, should probably at least consider
!     method2.  (BH).
!     YuP: usually the jump is smaller: small change if skipped.
    bsum=abs(0.2*f_(itl_(ll),jj,kk,ll))
    bsl=sign(one,bsl_)*min(bsum,abs(bsl_))
    bsl=bsl_ ! uncomment to skip the above.
    ! For fast ions, the jump could be larger than 0.2*f,
    ! so, restricting the jump to 0.2f results in under-estimation
    ! of current.  On the other hand, at small rho and large energies,
    ! there should be no jump at all - pinch orbits disappear.

  elseif (bootcalc == "method2") then

!       Assuming positive current here (should be generalized).
    rrr=rpcon(ll)-rban ! rban carries the sign of vpar
    if(rrr > MAXVAL(rlimiter)) then
       ! out of plasma -> lost orbit
      f_irrr= 1.383896526737250d-87
      ! can be a large jump because of loss cone:
      bsl= f_irrr - f_(itl_(ll),jj,kk,ll)
    elseif(rpcon(ll)-abs(rban) < rmcon(1)) then
      f_irrr= 1.383896526737250d-87
      ! No jump, for now. Orbits are too large
      !(maybe no pinch orbits at all at small rho & large energy):
      bsl= 0.d0 ! f_irrr - f_(itl_(ll),jj,kk,ll)
    else ! rmag<rrr<rpcon(lrzmax)
      rrr=max(rpcon(1),rrr) ! in case rmag<rrr<rpcon(1)
      call lookup(rrr,rpcon(1),lrzmax,weightu,weightl,irrr)
      f_irrr= weightl*f_(itl_(irrr-1),jj,kk,irrr-1) &
             +weightu*f_(itl_(irrr),jj,kk,irrr)
      bsl= f_irrr - f_(itl_(ll),jj,kk,ll)
    endif
    bsl_s(jj,ll,kk)=bsl ! save into array

  endif

  return
end function bsl

end module bsl_mod
