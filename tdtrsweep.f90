module tdtrsweep_mod
  implicit none
  private
  public :: tdtrsweep

contains

subroutine tdtrsweep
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
  integer :: i, i_, ic, ii, ij, j, k, l, lu, lv
!..............................................................
!     Implicit radial transport step: solves the tridiagonal equations
!     for frn, for each species, momentum and pitch angle. For tdtransp,
!     and for the iteration for the pinch velocity in tdtravct.
!     The threads take different pitch angles.
!..............................................................
  include 'trans.h'
!..............................................................
!     Loop over species index.
!..............................................................
  do k=1,ngen
!..............................................................
!     Loop over momentum
!..............................................................
    !$omp parallel do private(ic,i,i_,ii,ij,j,l,lu,lv) schedule(dynamic)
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
