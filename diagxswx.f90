module diagxswx_mod
  use bcast_mod, only: bcast
  use bsl_mod, only: bsl
  use bsu_mod, only: bsu
  use coefmidt_mod, only: coefmidt
  use coefmidv_mod, only: coefmidv
  use coefstup_mod, only: coefstup
  use diagdens_mod, only: diagdens
  use diagentr_mod, only: diagentr, gfu
  implicit none
  private
  public :: diagxswx

contains

subroutine diagxswx(k)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use dist_m
  use fpcoef_m
  use source_m
  use trans_m
  use work_m
  use param_m, only: dp
  integer :: k
  integer :: i, j, lefct
  real(dp) :: eline, xline, xmidp, yline, ymidd
  save

!..................................................................
!     routine computes density gain due to partlcle sources and losses
!     during the during velocity sweep in exsweep.
!     gains are positive - losses are negative.
!     1- density gained due to setting negative values of
!     distribution function to 0 during velocity sweep.
!     3- particle source contribution.
!     4- particle loss due to flux at high velocity end.
!     5- bad orbits (part of krook operator)
!     6- toroidal losses(part of krook operator)
!     Further - the normalized velocity flux at mesh point x(j+.5) is pu
!     into vflux(j,k,l_).
!..................................................................

  include 'advnce.h'

!..................................................................
!     sgain(i,k) will contain the local gain in density due to
!     process i for species k during this time step.
!..................................................................

  sgain(1,k,l_)=0.
  sgain(2,k,l_)=0.
  sgain(3,k,l_)=0.
  sgain(4,k,l_)=0.
  sgain(5,k,l_)=0.
  sgain(6,k,l_)=0.
  sgain(7,k,l_)=0.
  sgain(8,k,l_)=0.
  call bcast(tam5,zero,jx)
  call bcast(tam6,zero,jx)
  call bcast(tam7,zero,jx)
  call bcast(vflux(1,k,l_),zero,jx)

!..................................................................
!     Collect contributions from various pieces of the Krook operator.
!..................................................................

  do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
    call bcast(tam8,zero,jx)
    do j=1,jx
      tam5(j)=tam5(j)+vptb(i,lr_)*dtr*gon(i,j)* &
        temp2(i,j)*cynt2(i,l_)
      tam6(j)=tam6(j)-vptb(i,lr_)*dtr/taulos(i,j) &
        *temp2(i,j)*cynt2(i,l_)
      tam7(j)=tam7(j)-vptb(i,lr_)*dtr*tam8(j) &
        *temp2(i,j)*cynt2(i,l_)
    end do
  end do

!..................................................................
!     integrate over velocity.
!..................................................................

  do j=1,jx
    sgain(5,k,l_)=sgain(5,k,l_)+tam5(j)*cint2(j)*one_
    sgain(6,k,l_)=sgain(6,k,l_)+tam6(j)*cint2(j)*one_
    sgain(7,k,l_)=sgain(7,k,l_)+tam7(j)*cint2(j)*one_
  end do

!..................................................................
!     Determine the fraction of particles leaving a sphere of
!     radius x(j) in a tauee(lr_) time. Also determine the density loss
!     due to particles leaving the domain at the high velocity end.
!..................................................................

  do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
    sgain(4,k,l_)=sgain(4,k,l_)+one_*gfu(i,jx,k)*cynt2(i,l_)*dtr
    do j=1,jx
      vflux(j,k,l_)=vflux(j,k,l_)+one_*gfu(i,j,k)*cynt2(i,l_)
    end do
  end do

  if(cqlpmod /= "enabled")then !YuP[2021-03-30] CQL3D/CQLP treatment
    do j=1,jx
      vflux(j,k,l_)=vflux(j,k,l_)/xlndn(k,lr_)*tauee(lr_)
    enddo
  else !cqlpmod.eq."enabled"
    do j=1,jx
      vflux(j,k,l_)=vflux(j,k,l_)/xlndn(k,lr_)*tauee(ls_)
    enddo
  endif

!..................................................................
!     Particle source term.
!..................................................................

  sgain(3,k,l_)=xlncur(k,l_)*dtr*0.5 !YuP[2022-02-11] now l_ (was lr_)

!..................................................................
!     if ineg  .eq. "enabled" set negative values of f to zero.
!..................................................................

  if (n == 0 .or. n/nchec*nchec /= n)  go to 90

!..................................................................
!     determine energy transfer diagnostics
!..................................................................

  entr(k,4,l_)=0.
  do lefct=-1,8
    call diagentr(lefct,k)
  end do
  call diagentr(11,k)
  call diagentr(12,k)
  call coefstup(k)
  call coefmidv(da,1)
  call coefmidv(db,2)
  call coefmidv(dc,3)
  call coefmidt(dd,1)
  call coefmidt(de,2)
  call coefmidt(df,3)
90 continue
  call dcopy(iyjx2,temp2(0,0),1,temp1(0,0),1)
  if (ineg == "disabled") go to 400

  do j=1,jx
    do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
      if(temp2(i,j) < 0.) then
        temp1(i,j)=zero
        temp4(i,j)=-temp2(i,j)
      else ! temp2(i,j) .ge. 0.
        temp1(i,j)=temp2(i,j)
        temp4(i,j)=zero
      endif
    end do
  end do

!..................................................................
!     routine diagdens will compute density gained by setting negative
!     values of distribution to 0.
!..................................................................

  call diagdens(xline,xmidp,eline)
  engain(k,l_)=eline*one_
  sgain(1,k,l_)=xline*one_
400 continue

!..................................................................
!     if debugging,compute density at end of velocity split
!..................................................................

  if (iactst == "disabled") go to 500
  call dcopy(iyjx2,temp1(0,0),1,temp4(0,0),1)
  call diagdens(yline,ymidd,eline)
  yline=yline*one_
500 continue
  return
end subroutine diagxswx

end module diagxswx_mod
