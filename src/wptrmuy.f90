module wptrmuy_mod
  use error_m, only: run_error
  implicit none
  private
  public :: wptrmuy

contains

subroutine wptrmuy
!Called from tdinitl when  cqlpmod.eq."enabled"
!  .and. meshy.eq."fixed_mu" .and. tfac.lt.0.0
  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use cqlp_m
  use solver_m
  use mpi_m
  integer :: i, iextra, ii, ilmax, ilshalf, itrap, iyhtr, iypass, l, ll, lmindy
  real(dp) :: zdmumax, zdmupas, zrat, ztfac

  real(dp) :: zmunod(iymax+lsa),zmidth0(lsa+2),zyfix(lsa+1)
  !YuP[2021-03-11] Changed iy-->iymax in declarations
  !(just in case if iy is changed by iy=iy_(l_) somewhere)

!..............................................................
!     Special mu mesh such that at each position l, y(iyh_(l),l) is
!     close to pi/2.
!.......................................................................

  ztfac=abs(tfac)
  iyhtr=iymax/2
  ilshalf=ls
  !YuP[2021]: Probably need to enforce iy/2 > ls-1, otherwise
  !  iypass=iyhtr-ilshalf+1 == iy/2 -ls+1 may become 0 or negative
  if (sbdry == "periodic") ilshalf=ls/2+1
  if (lserial) write(*,*)'wptrmuy0 sbdry,ilshalf,ls ',sbdry,ilshalf,ls
  itrap=ilshalf-1
  if (ztfac <= 1.0) then
    do l=2,ilshalf
      zmunod(ilshalf+1-l)=psis(1)/psis(l)*cos(epsthet)**2
    end do
  else if (ztfac <= 2.0) then
    do l=2,itrap
      zmunod(ilshalf+1-l)=psis(1)/(0.5*(psis(l)+psis(l+1)))
    end do
    zmunod(1)=psis(1)/psis(ilshalf)*cos(epsthet)**2
  else
!     angle at midplane ends at pi/2 at surface s, will be mid-angles at theta0
    do l=2,ilshalf
      zmidth0(ilshalf+1-l)=asin(sqrt(psis(1)/psis(l)))
    end do
    zmidth0(ilshalf)=pi/2.
    lmindy=1
    do l=2,ilshalf-2
      if (zmidth0(l+1)-zmidth0(l) <= &
        zmidth0(lmindy+1)-zmidth0(lmindy)) lmindy=l
    end do
!     smallest interval at lmindy, put y point in middle
    zyfix(lmindy+1)=0.5*(zmidth0(lmindy)+zmidth0(lmindy+1))
    do l=lmindy+1,ilshalf-2
      zyfix(l+1)=2.*zmidth0(l)-zyfix(l)
    end do
    do l=lmindy,1,-1
      zyfix(l)=2.*zmidth0(l)-zyfix(l+1)
    end do
!     check mesh
    if (lserial) write(6,'(/," y mesh in trap region at s=1:",/,(1p10e13.4))') &
      (zyfix(l),l=1,ilshalf-1)
    if (lserial) write(6,'(/," (y(i)+y(i+1))/2 at s=1:",/,(1p10e13.4))') &
      (0.5*(zyfix(l)+zyfix(l+1)),l=1,ilshalf-1)
    if (lserial) write(6,'(/," y-mid mesh in trap region :",/,(1p10e13.4))') &
      (zmidth0(l),l=1,ilshalf)
    do l=1,ilshalf-2
      if (zyfix(l+1) <= zyfix(l)) call run_error('wptrmuy','the pitch angle mesh is not '// &
        'monotonic: change the mesh along the field line (z, lz)')
    end do
!     insert in sin**2 array
    do l=1,itrap
      zmunod(l)=sin(zyfix(l))**2
    end do
  endif

  zrat=iyhtr*(1.-zmunod(1))/dfloat(itrap)
  if (zrat <= 1.5) then
    iypass=iyhtr-ilshalf+1
    zdmupas=zmunod(1)/dfloat(iypass)
    if (lserial) write(*,*)'wptrmuy1: iyhtr,ilshalf,itrap',iyhtr,ilshalf,itrap
    !40,80,79; or     75,81,80 then iypass= 75-81+1=-5
    do i=1,iypass
      mun(i)=dfloat(i-1)*zdmupas
    end do
    do l=1,itrap
      mun(iypass+l)=zmunod(l)
    end do
  else
    iypass=int(iyhtr*zmunod(1))
    zdmupas=zmunod(1)/dfloat(iypass)
    if (lserial) write(*,*)'wptrmuy2: iypass',iypass
    do i=1,iypass+1
      mun(i)=dfloat(i-1)*zdmupas
    end do
    iextra=iyhtr-iypass-itrap
    if (lserial) write(*,*)'wptrmuy3: iextra',iextra
    do ii=1,iextra
      zdmumax=0.0
      do ll=1,itrap-1
        if (zmunod(ll+1)-zmunod(ll) > zdmumax) then
          ilmax=ll
          zdmumax=zmunod(ll+1)-zmunod(ll)
        endif
      end do
      do ll=itrap+1,ilmax+2,-1
        zmunod(ll)=zmunod(ll-1)
      end do
      zmunod(ilmax+1)=0.5*(zmunod(ilmax)+zmunod(ilmax+2))
      itrap=itrap+1
    end do
!
    if (lserial) write(*,*)'wptrmuy4: itrap',itrap
    do l=2,itrap
      mun(iypass+l)=zmunod(l)
    end do
  endif

  return
end subroutine wptrmuy

end module wptrmuy_mod
