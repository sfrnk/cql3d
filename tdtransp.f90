module tdtransp_mod
  use tdtravct_mod, only: tdtravct
  use tdtrchk_mod, only: tdtrchk
  use tdtrrtov2_mod, only: tdtrrtov2
  use tdtrrtov_mod, only: tdtrrtov
  use tdtrsym_mod, only: tdtrsym
  use tdtrvtor2_mod, only: tdtrvtor2
  use tdtrvtor_mod, only: tdtrvtor
  use tdtrwtl_mod, only: tdtrwtl
  implicit none
  private
  public :: tdtransp

contains

subroutine tdtransp
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use dist_m
  use equil_m
  use source_m
  use trans_m
  use work_m
  use param_m, only: dp
  integer :: i, i_, ic, ii, ij, j, k, kprofile, l, lu, lv
  real(dp) :: zs, zt
!..............................................................
!     Time advancement splitting step for radial transport.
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
!     Presently only set up for 1 general species,
!       except for pinch.eq."disabled" (adv()=0.).
!..............................................................
  kprofile=kelecm
  if (niong /= 0) kprofile=kionm(1)
  if (colmodl == 0) kprofile=1
  call tdtravct(frn,kprofile,1)  !No-op if pinch="disabled"
  call tdtrwtl
!..............................................................
!     Keep a copy for accuracy check later...
!..............................................................
  call dcopy(iyjx2*ngen*(lrors+1),frn,1,frn_2,1)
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
!     sweeps, instead of just one. One sweep will be up in "l" the
!     other down, and both terminate at lpt(i).
!..............................................................
        do j=1,jx
          fg_(j,ii,lu)=delr(i,lu)/betr(i,lu)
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
            fg_(j,ii,l)=(delr(i,l)+gamr(i,l)*fg_(j,ii,l-1)) &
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
            fg_(j,ii,l)=(delr(i,l)+alpr(i,l) &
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
            +alpr(i,lv)*fg_(j,1,lv+1)+delr(i,lv)
          frn(idx(i,lpt(i)),j,k,lpt(i))=tam2(j)/tam1(j)
          frn(idx(i_,lpt(i_)),j,k,lpt(i_))=tam2(j)/tam1(j)
        end do
      else
        do j=1,jx
          tam1(j)=-(gamr(i,lv)*eg_(j,1,lv-1)) &
            +(betr(i,lv)) - alpr(i,lv)*eg_(j,1,lv+1)
          tam2(j)=(gamr(i,lv)*fg_(j,1,lv-1)) &
            +alpr(i,lv)*fg_(j,1,lv+1)+delr(i,lv)
          frn(idx(i,lpt(i)),j,k,lpt(i))=tam2(j)/tam1(j)
          tam3(j)=-(gamr(i_,lv)*eg_(j,2,lv-1)) &
            +(betr(i_,lv)) - alpr(i_,lv)*eg_(j,2,lv+1)
          tam4(j)=(gamr(i_,lv)*fg_(j,2,lv-1)) &
            +alpr(i_,lv)*fg_(j,2,lv+1)+delr(i_,lv)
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
!     ~         l,j,i,d_r(i,j,k,l),d_rr(i,j,k,l)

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

  call tdtrchk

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
end subroutine tdtransp

end module tdtransp_mod
