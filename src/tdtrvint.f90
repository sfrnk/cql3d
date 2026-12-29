module tdtrvint_mod
  use bcast_mod, only: bcast
  use error_m, only: run_error, txt
  implicit none
  private
  public :: tdtrvint

contains

subroutine tdtrvint ! CQL3D only (not CQLP)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use equil_m
  use plot_m
  use solver_m
  integer :: i, i1, i2, ii, il, ill, ilr, l, m

!..............................................................
!     This routine creates some integration coefficients on the
!     transport mesh.
!..............................................................

  if (transp == "disabled") return

  call bcast(vpint_,zero,iy*lrzmax)
  call bcast(cynt2_,zero,iy*lrz)
  call bcast(vptb_,zero,iy*(lrzmax+1))
  call bcast(bovcos,zero,(iy+1)*(lrz+1))
  call bcast(cosovb,zero,(iy+1)*(lrz+1))

  do l=1,lrors
    ilr = lrindx(l)
    itl=itl_(l)
    itu=itu_(l)
    iyh=iyh_(l)
    do i=1,iy_(l)
      vpint_(i,ilr)=vpint(i,ilr)
      cynt2_(i,l)=cynt2(i,l)
      vptb_(i,ilr)=vptb(i,ilr)
    end do

!BH070419:   removing special itl,itu treatment for ipacktp=0
    if (ipacktp == 3) then

      vpint_(itl-2,ilr)=vpint(itl-2,ilr)+vpint(itl-1,ilr)+ &
        .5*vpint(itl,ilr)
      vpint_(itl-1,ilr)=0.
      vpint_(itl,ilr)=0.
      vpint_(itl+1,ilr)=0.
      vpint_(itu+1,ilr)=0.
      vpint_(itu,ilr)=0.
      vpint_(itu-1,ilr)=0.
      vpint_(itl+2,ilr)=vpint(itl+2,ilr)+vpint(itl+1,ilr)+ &
        .5*vpint(itl,ilr)
      vpint_(itu-2,ilr)=vpint_(itl+2,ilr)
      vpint_(itu+2,ilr)=vpint_(itl-2,ilr)
      cynt2_(itl-2,l)=cynt2(itl-2,l)+cynt2(itl-1,l)+.5*cynt2(itl,l)
      cynt2_(itl-1,l)=0.
      cynt2_(itl,l)=0.
      cynt2_(itl+1,l)=0.
      cynt2_(itu+1,l)=0.
      cynt2_(itu,l)=0.
      cynt2_(itu-1,l)=0.
      cynt2_(itl+2,l)=cynt2(itl+2,l)+cynt2(itl+1,l)+cynt2(itl,l)*.5
      cynt2_(itu-2,l)=cynt2_(itl+2,l)
      cynt2_(itu+2,l)=cynt2_(itl-2,l)
      vptb_(itl-2,ilr)=vpint_(itl-2,ilr)/cynt2_(itl-2,l)
      vptb_(itl+2,ilr)=vpint_(itl+2,ilr)/cynt2_(itl+2,l)
      vptb_(itu-2,ilr)=vptb_(itl+2,ilr)
      vptb_(itu+2,ilr)=vptb_(itl-2,ilr)
      vptb_(itl-1,ilr)=0.
      vptb_(itl,ilr)=0.
      vptb_(itl+1,ilr)=0.
      vptb_(itu+1,ilr)=0.
      vptb_(itu,ilr)=0.
      vptb_(itu-1,ilr)=0.

    elseif (ipacktp /= 0) then
      call run_error('tdtrvint','error in the program: ipacktp='//txt(ipacktp)//' should be 0 or 3')
    endif

  end do

!..............................................................
!     Define the Jacobian of the transformation between (E,mu) and
!     and (theta,v) coordinates here. The procedure utilized below
!     is done to assure conservation in the transport difference
!     scheme. The evaluation coss(i,l)/bmidplne(l) is to be
!     avoided. In any event, we exclude the factor m**2/gamma
!     which does not depend on pitch angle.
!..............................................................

  do l=1,lrors
    if (meshy == "fixed_mu") then
      do i=1,iytr(l)/2
        m=iytr(lrors)+1-i
        cosovb(idx(i,l),l)=cynt2_(idx(i,lrors),lrors)/ &
          cynt2_(idx(i,l),l)*coss(idx(i,lrors),lrors)/ &
          bmidplne(lrindx(lrors))
        cosovb(idx(m,l),l)=cynt2_(idx(m,lrors),lrors)/ &
          cynt2_(idx(m,l),l)*coss(idx(m,lrors),lrors)/ &
          bmidplne(lrindx(lrors))
      end do
    else if (meshy == "fixed_y") then
!     The cells in pitch angle next to the trapped-passing boundary have
!     a different width on each surface. As for fixed_mu, cynt2_*cosovb
!     must not depend on l, else particles get lost between surfaces.
!     !SF[2026-12-28] cosovb and bovcos were 1.
      do i=1,iytr(lrors)
        il=idx(i,l)
        cosovb(il,l)=cynt2_(idx(i,lrors),lrors)/cynt2_(il,l)
      end do
    endif
  end do
  if (meshy == "fixed_y") then
    do l=1,lrors
      m=min(l+1,lrors)
      do i=1,iytr(lrors)
        il=idx(i,l)
        bovcos(il,l)=.5*(1./cosovb(il,l)+1./cosovb(idx(i,m),m))
      end do
    end do
  endif
  if (meshy /= "fixed_mu") go to 500
  do l=1,lrors-1
    do i=1,iytr(l)/2
      ii=iytr(lrors)+1-i
      i2=idx(ii,l+1)
      i1=idx(ii,l)

      ill=idx(i,l+1)
      il=idx(i,l)
      if(meshy == "fixed_mu") then
        bovcos(il,l)=.5*(1./cosovb(il,l)+ 1./cosovb(ill,l+1))
        bovcos(i1,l)=.5*(1./cosovb(i1,l)+ 1./cosovb(i2,l+1))
      else
        bovcos(il,l)=one
        bovcos(i1,l)=one
      endif
    end do
  end do
  do i=1,iytr(lrors) !SF[2026-12-28] outer face, for f_bc_out >= 0
    bovcos(idx(i,lrors),lrors)=1./cosovb(idx(i,lrors),lrors)
  end do
500 continue
  do i=1,iymax
    bovcos(i,0)=0.
    cosovb(i,0)=0.
  end do
  return
end subroutine tdtrvint

end module tdtrvint_mod
