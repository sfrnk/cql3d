module tdtrsweep_mod
  implicit none
  private
  public :: tdtrsweep

contains

subroutine tdtrsweep(k1,k2)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use equil_m
  use source_m
  use trans_m
  use work_m
  use param_m, only: dp
  integer, intent(in) :: k1, k2
  integer :: i, i_, ic, ii, ij, j, k, l, lu, lv
  real(dp) :: zal(jx), zbe(jx), zde(jx), zga(jx)
!..............................................................
!     Implicit radial transport step: solves the tridiagonal equations
!     for frn, for species k1 to k2, each momentum and pitch angle. For tdtransp,
!     and for the iteration for the pinch velocity in tdtravct.
!     The threads take different pitch angles.
!..............................................................
  include 'trans.h'
!..............................................................
!     Loop over species index.
!..............................................................
  do k=k1,k2
!..............................................................
!     Loop over momentum
!..............................................................
    !$omp parallel do private(ic,i,i_,ii,ij,j,l,lu,lv,zal,zbe,zde,zga) schedule(dynamic)
    do ic=1,iytr(lrors)/2
      if (l_lower(ic) > ltrend) cycle
      i_=iytr(lrors)+1-ic
      do ii=1,2
        i=ic
        if (ii == 2) i=i_
        lu=l_lower(i)
!..............................................................
!     Initialize the calculation (zero flux) at the innermost
!     radial mesh point seen by a particle with a given adiabatic
!     invariant if meshy="fixed_mu" or at l=1 if meshy="fixed_y".
!     In the event that there is a binding equation ((lpt(i).le.
!     ltrend) meaning a particle with a given "i" is passing at the center
!     (l=1) and at some point (lpt(i_)) becomes trapped) we will
!     also initialize at l=lrors. There will then be two initial
!     sweeps, instead of just one. One sweep will be up in "l" the
!     other down, and both terminate at lpt(i).
!     At l=lrors f keeps its value. With f_bc_out >= 0 there is an
!     equation also for lrors, with the flux through its outer face.
!..............................................................
        if (ltrend == lrors) then
          do j=1,jx
            if (lu < lrors) then
              fg_(j,ii,lu)=delr(i,lu)/betr(i,lu)
              eg_(j,ii,lu)=alpr(i,lu)/betr(i,lu)
            endif
            eg_(j,ii,lrors)=gamr(i,lrors)/betro(i)
            fg_(j,ii,lrors)=delr(i,lrors)/betro(i)
          end do
        else
          do j=1,jx
            fg_(j,ii,lu)=delr(i,lu)/betr(i,lu)
            eg_(j,ii,lu)=alpr(i,lu)/betr(i,lu)
            frn(idx(i,lrors),j,k,lrors)=vptb_(idx(i,lrors), &
              lrindx(lrors))/zmaxpsi(lrindx(lrors)) &
              *frn(idx(i,lrors),j,k,lrors)
            eg_(j,ii,lrors)=0.
            fg_(j,ii,lrors)=frn(idx(i,lrors),j,k,lrors)
          end do
        endif
!..................................................................
!     Now complete the initial sweep over 1 (or 2) regions.
!..................................................................
        do l=l_lower(i)+1,min(lpt(i),lrors)-1
          do j=1,jx
            zal(j)=alpr(i,l)
            zbe(j)=betr(i,l)
            zga(j)=gamr(i,l)
            zde(j)=delr(i,l)
          end do
          do j=1,jx
            zbe(j)=zbe(j)-zga(j)*eg_(j,ii,l-1)
            eg_(j,ii,l)=zal(j)/zbe(j)
            fg_(j,ii,l)=(zde(j)+zga(j)*fg_(j,ii,l-1))/zbe(j)
          end do
        end do
        if (lpt(i) > lrors) then
          if (lu < lrors) then
            do j=1,jx
              fg_(j,ii,lrors)=(delr(i,lrors)+gamr(i,lrors)*fg_(j,ii,lrors-1)) &
                /(betro(i)-gamr(i,lrors)*eg_(j,ii,lrors-1))
            end do
          endif
          do j=1,jx
            frn(idx(i,lrors),j,k,lrors)=fg_(j,ii,lrors)
          end do
        endif
        if (lpt(i) > ltrend) go to 256
!..................................................................
!     second region, if necessary...
!..................................................................
        do l=lrors-1,lpt(i)+1,-1
          do j=1,jx
            zal(j)=alpr(i,l)
            zbe(j)=betr(i,l)
            zga(j)=gamr(i,l)
            zde(j)=delr(i,l)
          end do
          do j=1,jx
            zbe(j)=zbe(j)-zal(j)*eg_(j,ii,l+1)
            eg_(j,ii,l)=zga(j)/zbe(j)
            fg_(j,ii,l)=(zde(j)+zal(j)*fg_(j,ii,l+1))/zbe(j)
          end do
        end do
256     continue
      end do
!..................................................................
!     The binding equation (at lpt(i)) is next..
!..................................................................
      i=ic
      if (lpt(i) > ltrend) go to 260
      lv=lpt(i)
      if (lv == lrors) then ! no neighbor outside

        do j=1,jx
          tam1(j)=-(gamr(i,lv)*eg_(j,1,lv-1)+gamr(i_,lv) &
            *eg_(j,2,lv-1))*.5+(betro(i)+betro(i_))*.5
          tam2(j)=(gamr(i,lv)*fg_(j,1,lv-1)+gamr(i_,lv) &
            *fg_(j,2,lv-1))*.5+delr(i,lv)
        end do
        do j=1,jx
          frn(idx(i,lv),j,k,lv)=tam2(j)/tam1(j)
          frn(idx(i_,lv),j,k,lv)=tam2(j)/tam1(j)
        end do
      else if (nobind == "disabled") then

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
        do l=min(lpt(i),lrors)-1,l_lower(i),-1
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
    !$omp end parallel do
  end do
  return
end subroutine tdtrsweep

end module tdtrsweep_mod
