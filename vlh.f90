module vlh_mod
  use bcast_mod, only: bcast
  use vlhbplt_mod, only: vlhbplt
  use vlhd_mod, only: vlhd
  implicit none
  private
  public :: vlh

contains

subroutine vlh(action)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use urf_m
  use param_m, only: dp
  integer :: i, i0, ii, istat, j, l, nmod
  real(dp) :: ax, vll, vprp
  character(*) :: action
  save

!.................................................................
!mnt  subroutine vlh is a fixed diffusion magnitude Landau
!mnt  damping model designed with electron heating in the
!mnt  lower hybrid range of frequencies in mind.
!mnt  subroutine vlh requires: nrf.eq.1 .and. vlhmod.eq."enabled"
!.................................................................
!

  if (action /= "setup") return

  mrfn=vlhmodes

  if(allocated(cqlb)) then
    ! cqlb-cqlf are already allocated => do nothing
  else ! Not allocated yet
    allocate(cqlb(iy,jx,lrz,mrfn),STAT=istat)
    allocate(cqlc(iy,jx,lrz,mrfn),STAT=istat)
    allocate(cqle(iy,jx,lrz,mrfn),STAT=istat)
    allocate(cqlf(iy,jx,lrz,mrfn),STAT=istat)
  endif
  ! Called once per surface: clear only the present one.
  cqlb(:,:,indxlr_,:)=zero
  cqlc(:,:,indxlr_,:)=zero
  cqle(:,:,indxlr_,:)=zero
  cqlf(:,:,indxlr_,:)=zero

  do nmod=1,mrfn
    call bcast (bqlm,zero,iyjx)
    do j=1,jx
      do l=1,lz
        do i=1,iy
          i0=min(i,iy+1-i) !SF[2026-12-27] for lmax(), below
          vll=x(j)*cosz(i,l,lr_)*vnorm/gamma(j)
          vprp=x(j)*sinz(i,l,lr_)*vnorm/gamma(j)
          if (eqsym /= "none") then !i.e. up-down symm
             !if not bounce interval
            if(l == lz .or. l /= lmax(i0,lr_)) then
              ax=dtau(i,l,lr_)/tau(i,lr_)
            else !bounce interval: additional contribution
              ax=(dtau(i,l,lr_)+dtau(i,l+1,lr_))/tau(i,lr_)
            endif
          else    !eqsym="none"
            if (l < lz_bmax(lr_) .and. l == lmax(i0,lr_)) &
                 then
                 !trapped, with tips between l and l+1 (above midplane)
              ax=(dtau(i,l,lr_)+dtau(i,l+1,lr_))/tau(i,lr_)
              !-YuP  Note: dtau(i,l+1,lr_)=0
            elseif (l > lz_bmax(lr_).and.l == lmax(i0+iyh,lr_)) &
                 then
                 !trapped, with tips between l and l-1 (below midplane)
              ax=(dtau(i,l,lr_)+dtau(i,l-1,lr_))/tau(i,lr_) !NB:l-1
              !-YuP  Note: dtau(i,l-1,lr_)=0
            else
                 !passing (i<itl), or trapped but with tips at other l;
                 !also, at l=lz_bmax, includes last trapped particle i=itl
                 !(for such particle, lmax(itl)=lz_bmax; see micxinil)
              ax=dtau(i,l,lr_)/tau(i,lr_)
            endif
          endif
          bqlm(i,j)=ax*vptb(i,lr_) &
            *vlhd(vll,vprp,pol(l,lr_),nmod)*cosz(i,l,lr_)**2

          if (bqlm(i,j) == zero) cycle

          if (vlhprprp(nmod) == "parallel") then

            cqlb(i,j,indxlr_,1)=cqlb(i,j,indxlr_,1)+bqlm(i,j)*xsq(j)
            cqlc(i,j,indxlr_,1)=cqlc(i,j,indxlr_,1)-bqlm(i,j)*x(j) &
              *sinn(i,l_)/coss(i,l_)
            cqle(i,j,indxlr_,1)=cqle(i,j,indxlr_,1)-bqlm(i,j)*x(j) &
              *sinn(i,l_)**2/coss(i,l_)
            cqlf(i,j,indxlr_,1)=cqlf(i,j,indxlr_,1)+bqlm(i,j) &
              *sinn(i,l_)**3/coss(i,l_)**2

          elseif (vlhprprp(nmod) == "perp") then

            cqlb(i,j,indxlr_,1)=cqlb(i,j,indxlr_,1)+bqlm(i,j)*xsq(j) &
              *sinz(i,l,lr_)**2/cosz(i,l,lr_)**2
            !SF[2026-12-27] Next 3: was cqlb(...)+ in rhs
            cqlc(i,j,indxlr_,1)=cqlc(i,j,indxlr_,1)+bqlm(i,j)*x(j) &
              *sinn(i,l_)/coss(i,l_)
            cqle(i,j,indxlr_,1)=cqle(i,j,indxlr_,1)+bqlm(i,j)*x(j) &
              *sinn(i,l_)**2/coss(i,l_)
            cqlf(i,j,indxlr_,1)=cqlf(i,j,indxlr_,1)+bqlm(i,j) &
              *cosz(i,l,lr_)**2*sinn(i,l_) &
              /(bbpsi(l,lr_)*coss(i,l_)**2)

          endif

        end do
      end do
    end do

  end do

  do j=1,jx
    do i=itl,iyh
      ii=iy+1-i
      !SF[2026-12-27] Average over i and ii (both directions of
      !motion of a trapped particle), as in vlf and urfb0. Was:
      !half of the value at i, correct only if there is no
      !diffusion at v_par<0.
      cqlb(i,j,indxlr_,1)= &
           (cqlb(i,j,indxlr_,1)+cqlb(ii,j,indxlr_,1))*.5
      cqlc(i,j,indxlr_,1)= &
           (cqlc(i,j,indxlr_,1)-cqlc(ii,j,indxlr_,1))*.5
      cqle(i,j,indxlr_,1)= &
           (cqle(i,j,indxlr_,1)-cqle(ii,j,indxlr_,1))*.5
      cqlf(i,j,indxlr_,1)= &
           (cqlf(i,j,indxlr_,1)+cqlf(ii,j,indxlr_,1))*.5
      cqlb(ii,j,indxlr_,1)=  cqlb(i,j,indxlr_,1)
      cqlc(ii,j,indxlr_,1)= -cqlc(i,j,indxlr_,1)
      cqle(ii,j,indxlr_,1)= -cqle(i,j,indxlr_,1)
      cqlf(ii,j,indxlr_,1)=  cqlf(i,j,indxlr_,1)
    end do
  end do

!..................................................................
!     Taper diffusion over last 10 point of velocity,
!     if ineg="trunc_d"
!..................................................................

  if (ineg == "trunc_d") then
    if (jx <= 11) stop 'vlh: Need to set jx>11'
    do j=jx-11,jx
      do i=1,iy
        cqlb(i,j,indxlr_,1)=truncd(j)*cqlb(i,j,indxlr_,1)
        cqlc(i,j,indxlr_,1)=truncd(j)*cqlc(i,j,indxlr_,1)
        cqle(i,j,indxlr_,1)=truncd(j)*cqle(i,j,indxlr_,1)
        cqlf(i,j,indxlr_,1)=truncd(j)*cqlf(i,j,indxlr_,1)
      end do
    end do
  endif

!.................................................................
!     Plotting diffusion coefficient
!.................................................................
  call vlhbplt

  return
end subroutine vlh

end module vlh_mod
