module cfpsumlm_mod
  implicit none
  private
  public :: cfpsumlm

contains

subroutine cfpsumlm(k,madd,nlm,llm,mlm,ndj,ndlm,tt)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use equil_m
  use fpcoef_m
  use solver_m
  use timers_m
  use param_m, only: dp
  integer :: i, ii, iiy, ilm, imx, iw, j, kk, l, m, nj
  real(dp) :: a1, a2, a2i, a3, a4, anr1, anr2, ax, ay, s1, s1i, s2, s2i, s3, s3i, s4, &
    s4i, s5, s5i

!..................................................................
!     Contribution of general species k (as the background species)
!     to the collisional coefficients cal,...,cfl of all general
!     species at the present surface l_: sum over the Legendre order m
!     and bounce average (sum over the poloidal position l).
!     Called from cfpcoefn and cfpcoefr.
!
!     All sums have the form
!       C(i,j) = sum over (l,m) of W(i,lm)*T(j,lm),
!     where W has the Legendre functions ss, ssy, ssyy at the local
!     pitch angle and the weights of the bounce average, and T has the
!     velocity integrals. They are done as matrix products, with dgemm.
!     W=0 where the orbit i does not reach the position l.
!     The coefficients for species kk differ by a constant factor only.
!
!     Input:
!       madd=   2 for machine="mirror", else 1
!       nlm=    number of (l,m) pairs
!       llm(n),mlm(n)= l and m of the pair n. CQLP: llm=ls_
!       ndj,ndlm= first two dimensions of tt (ndlm.ge.nlm)
!       tt(j,n,1:6)= velocity-dependent factors of ca [ss], cb [ss],
!               cc and ce [ssy], cd [ssy], cf [ss], cf [ssyy],
!               including gamefac(j,k).
!
!     !SF[2026-12-27] Replaces the loops over i,j for each l and m in
!     cfpcoefn and cfpcoefr; same result to roundoff.
!..................................................................

  integer :: k,madd,nlm,ndj,ndlm,llm(ndlm),mlm(ndlm)
  real(dp) :: tt(ndj,ndlm,6)

  real(dp), allocatable, save :: ww(:,:,:), bb(:,:,:)
  integer, save :: nwsav=0, ntsav=0
  !$omp threadprivate(ww,bb,nwsav,ntsav)
  logical :: lsymm

  if (nlm == 0) return
  iiy=iy_(l_)
  if (nlm > nwsav .or. iymax > ntsav) then
    if (allocated(ww)) deallocate(ww,bb)
    allocate(ww(iymax,nlm,5),bb(iymax,jx,6))
    nwsav=nlm
    ntsav=iymax
  endif

  call tmr_start(kt_cfpsumm)
!..................................................................
!     Weights, W. ww(,,1): ca,cb; 2: cc; 3: cd,ce; 4,5: cf
!..................................................................
  lsymm= symtrap == "enabled" .and. madd /= 2
  do ilm=1,nlm
    l=llm(ilm)
    m=mlm(ilm)
    do iw=1,5
      do i=1,iymax
        ww(i,ilm,iw)=zero
      enddo
    enddo
    imx=imax(l,lr_)
    !In trapped region: no contribution from m=1,3,5... to the
    !bounce average (YuP-111202). Not for CQLP, which has
    !symtrap="disabled".
    if (symtrap == "enabled" .and. mod(m,2) == 1) imx=min(imx,itl)
    do i=1,imx
      ii=iiy+1-i
      s1=ss(i,l,m,lr_)
      s1i=ss(ii,l,m,lr_)
      s2=ssy(i,l,m,lr_)
      s2i=ssy(ii,l,m,lr_)
      s3=sinz(i,l,lr_)*s2
      s3i=sinz(ii,l,lr_)*s2i
      s4=sinz(i,l,lr_)*s1
      s4i=sinz(ii,l,lr_)*s1i
      s5=sinz(i,l,lr_)*ssyy(i,l,m,lr_)
      s5i=sinz(ii,l,lr_)*ssyy(ii,l,m,lr_)
      if (lsymm .and. i >= itl+1 .and. i <= iyh) then
        !Symmetrize in trapped region: ca,cb,cf are even around
        !pi/2, and cc,cd,ce are odd.
        s1=half*(s1+s1i)
        s1i=s1
        s2=half*(s2-s2i)
        s2i=-s2
        s3=half*(s3-s3i)
        s3i=-s3
        s4=half*(s4+s4i)
        s4i=s4
        s5=half*(s5+s5i)
        s5i=s5
      endif
      if (cqlpmod == "enabled") then
        a1=one
        a2=one
        a2i=one
        a3=one
        a4=one
      else
        !Weights of the bounce average
        ax=abs(coss(i,l_))*dtau(i,l,lr_)
        ay=tot(i,l,lr_)/sqrt(bbpsi(l,lr_))
        a1=ax
        if (eqsym /= "none") then    !i.e. up-down symm
          !bounce interval: additional contribution
          if (l /= lz .and. l == lmax(i,lr_)) &
            a1=ax+dtau(i,l+1,lr_)*abs(coss(i,l_))
        else                         !eqsym="none"
          if (l < lz_bmax(lr_) .and. l == lmax(i,lr_)) then
            !trapped, with tips between l and l+1 (above midplane)
            a1=ax+dtau(i,l+1,lr_)*abs(coss(i,l_))
          elseif (l > lz_bmax(lr_).and.l == lmax(i+iyh,lr_)) then
            !trapped, with tips between l and l-1 (below midplane)
            a1=ax+dtau(i,l-1,lr_)*abs(coss(i,l_))
          endif
        endif
        a2=ax*tot(i,l,lr_)
        a2i=ax*tot(ii,l,lr_)
        a3=ax*ay
        a4=ax*ay*tot(i,l,lr_)
      endif
      ww(i,ilm,1)=a1*s1
      ww(i,ilm,2)=a2*s2
      ww(i,ilm,3)=a3*s3
      ww(i,ilm,4)=a4*s4
      ww(i,ilm,5)=a4*s5
      if (madd /= 2 .or. cqlpmod == "enabled") then
        ww(ii,ilm,1)=a1*s1i
        ww(ii,ilm,2)=a2i*s2i
        ww(ii,ilm,3)=a3*s3i
        ww(ii,ilm,4)=a4*s4i
        ww(ii,ilm,5)=a4*s5i
      endif
    end do
  end do

!..................................................................
!     Matrix products. bb(,,1:6)= ca,...,cf, for j=2,jx
!..................................................................
  nj=jx-1
  call dgemm('N','T',iiy,nj,nlm,one,ww(1,1,1),iymax,tt(2,1,1),ndj, &
    zero,bb(1,2,1),iymax)
  call dgemm('N','T',iiy,nj,nlm,one,ww(1,1,1),iymax,tt(2,1,2),ndj, &
    zero,bb(1,2,2),iymax)
  call dgemm('N','T',iiy,nj,nlm,one,ww(1,1,2),iymax,tt(2,1,3),ndj, &
    zero,bb(1,2,3),iymax)
  call dgemm('N','T',iiy,nj,nlm,one,ww(1,1,3),iymax,tt(2,1,4),ndj, &
    zero,bb(1,2,4),iymax)
  call dgemm('N','T',iiy,nj,nlm,one,ww(1,1,3),iymax,tt(2,1,3),ndj, &
    zero,bb(1,2,5),iymax)
  call dgemm('N','T',iiy,nj,nlm,one,ww(1,1,4),iymax,tt(2,1,5),ndj, &
    zero,bb(1,2,6),iymax)
  call dgemm('N','T',iiy,nj,nlm,one,ww(1,1,5),iymax,tt(2,1,6),ndj, &
    one,bb(1,2,6),iymax)
  call tmr_stop(kt_cfpsumm)
  call tmr_flops(kt_cfpsumm,14.d0*iiy*nj*nlm)

!..................................................................
!     Add to each general species kk, including charge, ln(Lambda)
!     and mass coefficients.
!..................................................................
  call tmr_start(kt_cfpbavg)
  do kk=1,ngen
    if (colmodl == 4) then
      if (kk == kelecg .and. k == kelecg) cycle
      if (kk /= kelecg .and. k == ngen) cycle
    endif
    anr1=gama(kk,k)*satioz2(k,kk)*one_
    if (anr1 < em90) cycle
    anr2=anr1*satiom(kk,k)
    do j=2,jx
      do i=1,iiy
        cal(i,j,kk,lcof_)=cal(i,j,kk,lcof_)+anr2*bb(i,j,1)
        cbl(i,j,kk,lcof_)=cbl(i,j,kk,lcof_)+anr1*bb(i,j,2)
        ccl(i,j,kk,lcof_)=ccl(i,j,kk,lcof_)+anr1*bb(i,j,3)
        cdl(i,j,kk,lcof_)=cdl(i,j,kk,lcof_)+anr2*bb(i,j,4)
        cel(i,j,kk,lcof_)=cel(i,j,kk,lcof_)+anr1*bb(i,j,5)
        cfl(i,j,kk,lcof_)=cfl(i,j,kk,lcof_)+anr1*bb(i,j,6)
      end do
    end do
  end do
  call tmr_stop(kt_cfpbavg)
  call tmr_flops(kt_cfpbavg,12.d0*nj*iiy*ngen)

  return
end subroutine cfpsumlm

end module cfpsumlm_mod
