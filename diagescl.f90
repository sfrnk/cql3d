!******************************************************************
module diagescl_mod
  use bcast_mod, only: bcast
  implicit none
  private
  public :: diagescl

contains

subroutine diagescl(k)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use dist_m
  use equil_m
  use urf_m
  use work_m
  use param_m, only: dp
  integer :: k
  integer :: i, j
  real(dp) :: c0t, denscl, dratio, drift, fmxwl, hn, ovthesq, pfrac, svll, thta, &
    xllaveg, xlndneg

!...
!mnt  This routine scales the electron distribution function to maintain
!mnt  charge neutrality.
!mnt  It is used iff (colmodl.eq.4 .and. k.eq.kelecg)
!...

  integer, parameter :: naccel=100
  if (k /= kelecg .or. colmodl /= 4) return

!...
!mnt  Compute the new density..
!...

  vnorm2=vnorm*vnorm
  if (n >= naccel) then
    call dcopy(iyjx2,fxsp(0,0,kelecg,lfxsp_),1,temp2(0,0),1)
  else
    call dcopy(iyjx2,f(0,0,kelecg,l_),1,temp2(0,0),1)
  endif
  call bcast(tam4,zero,jx)
  do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
    do j=1,jx
      tam4(j)=tam4(j)+vptb(i,lr_)*temp2(i,j)*cynt2(i,l_)
    end do
  end do
  xlndneg=0.
  do j=1,jx
    xlndneg=xlndneg+tam4(j)*cint2(j)
  end do
  call bcast(tam4,zero,jx)
  do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
    do j=1,jx
      tam4(j)=tam4(j)+x(j)*coss(i,l_)*temp2(i,j)*cynt2(i,l_)
    end do
  end do
  svll=0.
  do j=1,jx
    svll=svll+tam4(j)*cint2(j)
  end do
  c0t=sqrt(1.-1./psimx(lr_))
  pfrac=1./(1.-c0t**3)
  xllaveg=svll*zmaxpsi(lr_)*pfrac/xlndneg
  if (cqlpmod /= "enabled") then
    thta=fmass(ngen)*clite2/(temp(ngen,lr_)*ergtkev)
    ovthesq=fmass(ngen)/(temp(ngen,lr_)*ergtkev)
  else ! (cqlpmod.eq."enabled")
    thta=fmass(ngen)*clite2/(temppar(ngen,ls_)*ergtkev)
    ovthesq=fmass(ngen)/(temppar(ngen,ls_)*ergtkev)
  endif
  do j=1,jx
    fmxwl=exp(-gamm1(j)*thta)
    if (relativ == "disabled") then
      do i=1,itl
        drift=ovthesq*xllaveg*x(j)*coss(i,l_)*vnorm2
        f(i,j,ngen,l_)=fmxwl*(1.+drift)
        f(iy_(l_)-i+1,j,ngen,l_)=fmxwl*(1.-drift)
      end do
      do i=itl+1,itu-1
        f(i,j,ngen,l_)=fmxwl
      end do
    else
      do i=1,itl
        drift=2.*thta*(sqrt(1.+cnorm2i*xllaveg*x(j)*coss(i,l_))-1.)
        f(i,j,ngen,l_)=fmxwl*(1.+drift)
        f(iy_(l_)-i+1,j,ngen,l_)=fmxwl*(1.-drift) !YuP[2021-03-11] iy-->iy_(l_)
      end do
      do i=itl+1,itu-1
        f(i,j,ngen,l_)=fmxwl
      end do
    endif
  end do
  call dcopy(iyjx2,f(0,0,ngen,l_),1,temp2(0,0),1)
  call bcast(tam4,zero,jx)
  do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
    do j=1,jx
      tam4(j)=tam4(j)+vptb(i,lr_)*temp2(i,j)*cynt2(i,l_)
    end do
  end do
  hn=0.
  do j=1,jx
    hn=hn+tam4(j)*cint2(j)
  end do
  dratio=1.
  denscl=dratio*xlndneg/hn
  call dscal(iyjx2,denscl,f(0,0,ngen,l_),1)
  return
end subroutine diagescl

end module diagescl_mod
