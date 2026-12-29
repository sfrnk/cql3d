module diagdenz_mod
  use bcast_mod, only: bcast
  use cfpleg_mod, only: cfpleg
  implicit none
  private
  public :: diagdenz

contains

subroutine diagdenz
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use dist_m
  use equil_m
  use source_m
  use work_m
  use param_m, only: dp
  integer :: ileff, iorbend, iorbstr, j, k, ku, l, nw, ny
  real(dp) :: denn
  save

!..................................................................
!     Computes density as a function of angle= twopi*z(l,lr_)/zmax(lr_)
!     and as a function of energy range. The results are used as
!     diagnostics in plots, on in the event that locquas="enabled"
!     to establish the background electron density as a function of
!     poloidal angle to maintain LOCAL (in z) quasi-neutrality.
!     negyrg is the number of energy bins over which we will be
!     computing density. For each energy range [eegy(ny,1,k,lr_)
!     ,eegy(ny,2,k,lr_)]
!     the velocity range associated with it must be determined.
!     The indicator will be jegy(ny,1,k,lr_) (lower) and
!     jegy(ny,2,k,lr_) (upper). Note that the
!     final energy bin or range is forced to be the entire energy range.
!..................................................................

  if (negyrg < 1) return
  do k=1,ngen

!..................................................................
!     Determine the lower and upper momentum indices for the given
!     energy range.
!..................................................................

    do ny=1,negyrg

!..................................................................
!     ny=negyrg forces consideration of complete energy range.
!..................................................................

      if (ny == negyrg) then
        jegy(ny,1,k,lr_)=1
        jegy(ny,2,k,lr_)=jx
        eegy(negyrg,1,k,lr_)=0.
        eegy(negyrg,2,k,lr_)=fions(k)*tcsgm1(jx)
        cycle
      endif
      do j=2,jx
        if (fions(k)*tcsgm1(j) > eegy(ny,1,k,lr_)) go to 104
      end do
      jegy(ny,1,k,lr_)=0
      go to 108
104   continue
      jegy(ny,1,k,lr_)=j-1
      do j=2,jx
        if (fions(k)*tcsgm1(j) > eegy(ny,2,k,lr_)) go to 107
      end do
      jegy(ny,2,k,lr_)=jx
      go to 108
107   jegy(ny,2,k,lr_)=j
108   continue
      if (jegy(ny,1,k,lr_) >= jegy(ny,2,k,lr_)) jegy(ny,1,k,lr_)=0
    end do ! ny=1,negyrg
  end do ! k=1,ngen
  call bcast(xlndnz,zero,size(xlndnz)) !shape: (ngen+1,max(negyrg,1))

!..................................................................
!     xlndnz(k,ny) will eventually hold the line integrated density
!
!     densz(l,k,ny,lr_) will contain the local density at z(l,lr_) (partic
!..................................................................

  if (cqlpmod /= "enabled") then
    iorbstr=1
    iorbend=lz
  else ! (cqlpmod.eq."enabled")
    iorbstr=l_
    iorbend=l_
  endif
  do k=1,ngen
    call dcopy(iyjx2,f(0,0,k,l_),1,temp3(0,0),1)
    do l=iorbstr,iorbend
      ileff=l
      if (cqlpmod == "enabled") ileff=ls_
      call cfpleg(0,ileff,1)
      do ny=1,negyrg
        if (jegy(ny,1,k,lr_) == 0 .or. eegy(ny,2,k,lr_) < 1.e-15) &
          cycle
        densz(l,k,ny,lr_)=0.
        do j=jegy(ny,1,k,lr_),jegy(ny,2,k,lr_)
          densz(l,k,ny,lr_)=densz(l,k,ny,lr_)+cint2(j) &
              *tam1(j)*one_*twopi*2.
        end do
        xlndnz(k,ny)=xlndnz(k,ny)+densz(l,k,ny,lr_) &
          *dz(ileff,lr_)/bbpsi(ileff,lr_)
      end do
    end do
  end do

!..................................................................
!     Now determine local electron density for locquas="enabled"
!     calculations
!..................................................................

  if (kelecg > 0 .or. locquas == "disabled") return
  nw=negyrg
  xlndnz(ngen+1,nw)=0.
  do l=iorbstr,iorbend
    densz(l,ngen+1,nw,lr_)=0.0
    ileff=l
    if (cqlpmod == "enabled") ileff=ls_
    do k=1,ngen
      densz(l,ngen+1,nw,lr_)=densz(l,ngen+1,nw,lr_) &
        +densz(l,k,nw,lr_)*bnumb(k)
    end do
    xlndnz(ngen+1,nw)=xlndnz(ngen+1,nw) &
      +densz(l,ngen+1,nw,lr_)*dz(ileff,lr_) &
      /bbpsi(ileff,lr_)
  end do
  denn=0.
  do ku=ngen+1,ntotal
    if (ku == kelecm) cycle
    !SF[2026-12-27] Skip copies of general species, which are
    !already counted above, and added factor bnumb().
    if (kg_copy(ku) /= 0) cycle
    denn=denn+reden(ku,lr_)*bnumb(ku)
  end do
  xlndnz(ngen+1,nw)=xlndnz(ngen+1,nw)+denn*zmaxpsi(lr_)
  do l=iorbstr,iorbend
    densz(l,ngen+1,nw,lr_)=densz(l,ngen+1,nw,lr_)+denn
  end do
  return
end subroutine diagdenz

end module diagdenz_mod
