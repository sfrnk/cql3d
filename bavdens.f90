module bavdens_mod
  use bcast_mod, only: bcast
  use exlin_mod, only: exlin
  use psif_mod, only: psif
  implicit none
  private
  public :: bavdens

contains

subroutine bavdens(k) !CQL3D only
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use equil_m
  use solver_m
  use work_m
  use param_m, only: dp
  integer :: k
  integer :: i, iii, l, lrange
  real(dp) :: ax, qq, xx, y1, y2
  save

!..........................................................
!     This routine computes the bounce average of certain
!     density related quantities.
!.............................................................

  do i=1,iymax !!YuP[2021-03-11] iy-->iymax
    bavdn(i,lr_)=reden(k,lr_)
    bavpd(i,lr_)=batot(i,lr_)*sinn(i,lmdpln_)*reden(k,lr_)
  end do

!..................................................................
!     Exit if locquas.ne. "enabled"
!..................................................................

  if (kelecg > 0.or.locquas == "disabled".or.kelecm /= k) return
  call bcast(temc3,zero,iymax)
  call bcast(temc4,zero,iymax)

  lrange=lz
  !This line should not be important - for CQLP only:
  if (cqlpmod == "enabled" .and. numclas == 1) lrange=lz/2+1
  !YuP[2025-12-12] added cqlpmod.eq."enabled" in the above line

  do l=1,lrange
    do i=1,imax(l,lr_)

      ! 1. All orbits that reach/pass a given poloidal node l:
      ! passing (i<itl), or trapped that could reach/pass this l;
      ! also includes Last Trapped, with tip at l=lz_bmax
      !(for such particle, lmax(itl)=lz_bmax; see micxinil)
      ax=dtau(i,l,lr_)/tau(i,lr_)
      y1=densz(l,ngen+1,negyrg,lr_)
      temc3(i)=temc3(i)+y1*ax
      temc4(i)=temc4(i)+(y1/bbpsi(l,lr_))*ax

    ! 2a. Trapped, with tips between l and l+1 (ABOVE midplane):
      if (l == lmax(i,lr_) .and. l < lz_bmax(lr_)) then
        ! Add contribution from orbit tip:
        ax=dtau(i,l+1,lr_)/tau(i,lr_)
        y1=densz(l,  ngen+1,negyrg,lr_)
        y2=densz(l+1,ngen+1,negyrg,lr_)
        xx=zboun(i,lr_)
        qq=exlin(y1,y2,z(l,lr_),z(l+1,lr_),xx)
        temc3(i)=temc3(i)+qq*ax
        temc4(i)=temc4(i)+(qq/psif(zboun(i,lr_)))*ax
      endif

      ! 2b. Trapped, with tips between l and l-1 (BELOW midplane):
      if (l == lmax(i+iyh,lr_) .and. l > lz_bmax(lr_)) then
        ! Add contribution from orbit tip:
        ax=dtau(i,l-1,lr_)/tau(i,lr_)
        y1=densz(l,  ngen+1,negyrg,lr_)
        y2=densz(l-1,ngen+1,negyrg,lr_)
        xx=zboun(i,lr_)
        qq=exlin(y1,y2,z(l,lr_),z(l-1,lr_),xx)
        temc3(i)=temc3(i)+qq*ax
        temc4(i)=temc4(i)+(qq/psif(zboun(i,lr_)))*ax
      endif

    end do
  end do ! l

  ! Symmetrize around pitch=pi/2
  do i=1,iyh
    iii=iy_(l_)+1-i  !YuP[2021-03-11] iy-->iy_(l_)
    temc3(iii)=temc3(i)
    temc4(iii)=temc4(i)
  end do
  !SF[2026-12-27] Was: copied to bavdn(1,1) for any lr_
  call dcopy(iymax,temc3,1,bavdn(1,lr_),1)

  ! Symmetrize around pitch=pi/2
  do i=2,iyh
    iii=iy_(l_)+1-i  !YuP[2021-03-11] iy-->iy_(l_)
    bavpd(i,lr_)=(temc4(i)/sinn(i,lmdpln_)**2 &
      -temc3(i))*tann(i,lmdpln_)**2*sinn(i,lmdpln_)
    bavpd(iii,lr_)=+bavpd(i,lr_)
  end do
  bavpd(1,lr_)=0.
  bavpd(iy_(l_),lr_)=0. !YuP[2021-03-11] iy-->iy_(l_)

  return
end subroutine bavdens

end module bavdens_mod
