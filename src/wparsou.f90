module wparsou_mod
  use bcast_mod, only: bcast
  implicit none
  private
  public :: wparsou

contains

subroutine wparsou
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use cqlp_m
  use solver_m
  use source_m
  use trans_m
  use param_m, only: dp
  integer :: i, ief, ii, iief, iieff, il1, il12, il2, im1t1m2, imend, imshft1, &
    imshft2, imstrt, ip1t1m2, ipend, ipshft1, ipshft2, ipstrt, j, k, l, l1, l12, l2, &
    ll
  real(dp) :: zp1to, zspa2to, zspato, ztrders, zvel2to, zvelto

!.......................................................................
!     This routine computes the spatial source term, due to the parallel
!     transport operator applied on f_n, needed for the velocity split
!     with the ADI (Alternating Direction Implicit) method.
!.......................................................................

  real(dp) :: zdns(lrors)  !local, changed to lrors (YuP)
  real(dp) :: zdnspa(lrors),zdnvel(lrors),zdnp1(lrors)  !local, changed to lrors (YuP)
  real(dp) :: zdnspa2(iymax),zdnvel2(iymax)
  real(dp) :: zspa2i(iymax/2),zvel2i(iymax/2)
  real(dp) :: zdnuspa(jx),zdnuvel(jx)

  include 'wpadvnc.h'
!.......................................................................
!     with new try if sbdry=periodic .and. laddbnd=1 (see wpbdry)
!.......................................................................

!     restarted runs read spasou from restart file
  if (n == 0 .and. (nlrestrt /= "disabled")) return

  if (n == 0) return

  call bcast(spasou(0,0,1,1),zero,iyjx2*ngen*lrors)
  call bcast(zdns,zero,lrors)
  call bcast(zdnspa,zero,lrors)
  call bcast(zdnvel,zero,lrors)
  call bcast(zdnp1,zero,lrors)
  call bcast(zdnspa2,zero,iymax)
  call bcast(zdnvel2,zero,iymax)
  call bcast(zspa2i,zero,iymax/2)
  call bcast(zvel2i,zero,iymax/2)
  call bcast(zdnuspa,zero,jx)
  call bcast(zdnuvel,zero,jx)

!     standard case: numindx=0 or 1
  ipshft2=0
  ipshft1=-1
  imshft2=0
  imshft1=-1
!     l loop between 1+i.strt and l_upper(i)+i.end, with .=p or m for i< or >iyh
  ipstrt=+1
  ipend=0
  imstrt=+1
  imend=0
  if (numindx == 2) then
    ipshft2=(numixts+1)/2
    ipshft1=(numixts-1)/2
    imshft2=-(numixts-1)/2
    imshft1=-(numixts+1)/2
    ipstrt=-(numixts-1)/2
    ipend=-(numixts+1)/2
    imstrt=(numixts+1)/2
    imend=(numixts-1)/2
  else if (numindx == 3) then
    ipshft2=+1
    ipshft1=0
    imshft2=+1
    imshft1=0
    ipstrt=0
    ipend=-1
    imstrt=0
    imend=-1
  else if (numindx == 4) then
    ipshft2=+1
    ipshft1=-1
    imshft2=+1
    imshft1=-1
    ipstrt=+1
    ipend=-1
    imstrt=+1
    imend=-1
  endif
  if (sbdry == "periodic") then
    ipstrt=0
    ipend=0
    imstrt=0
    imend=0
  endif
  ip1t1m2=ipshft1*(1-ipshft2)
  im1t1m2=imshft1*(1-imshft2)
  if (lmidvel == 0) ip1t1m2=0
  if (lmidvel == 0) im1t1m2=0

!.......................................................................
!l    1. Loop over general species
!.......................................................................

  do k=1,ngen

!.......................................................................
!l    2. Loop over theta in [0,pi/2]
!.......................................................................

    do i=1,iymax/2
      if (l_upper(i) == 1) cycle

!.......................................................................
!l    3. Loop over all possible l for given i and numerical scheme
!.......................................................................

      do l=1+ipstrt*imstrt,l_upper(i)-ipend*imend

!.......................................................................
!l    3.0 new try
!.......................................................................

        if (sbdry == "periodic" .and. laddbnd == 1 .and. &
          l == l_upper(i) .and. l_upper(i) /= ls) then
          do j=2,jx
!     points A_i and A_ii (notes p. Num(13))
            spasou(i,j,k,l)= &
              (fnp1(i,j,k,l)-fnhalf(i,j,k,l))/dtreff-velsou(i,j,k,l)
            zdns(l)=zdns(l)+spasou(i,j,k,l)*cynt2(i,l)*cint2(j)
            iief=iy_(l)+1-i
            spasou(iief,j,k,l)= &
              (fnp1(iief,j,k,l)-fnhalf(iief,j,k,l))/dtreff &
              -velsou(iief,j,k,l)
            zdns(l)=zdns(l)+spasou(iief,j,k,l)*cynt2(iief,l) &
              *cint2(j)

!     points B_i and B_ii (notes p. Num(13))
            ll=ls+2-l_upper(i)
            spasou(i,j,k,ll)= &
              (fnp1(i,j,k,ll)-fnhalf(i,j,k,ll))/dtreff &
              -velsou(i,j,k,ll)
            zdns(ll)=zdns(ll)+spasou(i,j,k,ll)*cynt2(i,ll)*cint2(j)
            iief=iy_(ll)+1-i
            spasou(iief,j,k,ll)= &
              (fnp1(iief,j,k,ll)-fnhalf(iief,j,k,ll))/dtreff &
              -velsou(iief,j,k,ll)
            zdns(ll)=zdns(ll)+spasou(iief,j,k,ll)*cynt2(iief,ll)* &
              cint2(j)
          end do
          cycle
        endif

!.......................................................................
!l    3.1 l in [1,l_upper(i)]
!.......................................................................

        if (l < 1+ipstrt .or. l > l_upper(i)+ipend .or. &
          ilpm1ef(i,l,ipshft1) == -999 .or. &
          ilpm1ef(i,l,ipshft2) == -999) go to 312

!.......................................................................
!l    3.1.1 cos(theta)>0
!.......................................................................

        l1=lpm1eff(l,ipshft1)
        l2=lpm1eff(l,ipshft2)
        l12=lpm1eff(l,ipshft1+ipshft2)
        ztrders=vnorm*coss(i,l)/(ipshft2*dszp5(l)-ipshft1*dszm5(l))
        do j=2,jx
          spasou(i,j,k,l+ip1t1m2)=-x(j)*ztrders* &
            (fnp1(i,j,k,l2)-fnp1(i,j,k,l1))
          zdns(l)=zdns(l)+spasou(i,j,k,l+ip1t1m2)*cynt2(i,l) &
            *cint2(j)
        end do

!.......................................................................
!l    3.1.2 cos(theta) < 0
!.......................................................................

312     continue

        if (l < 1+imstrt .or. l > l_upper(i)+imend .or. &
          ilpm1ef(i,l,imshft1) == -999 .or. &
          ilpm1ef(i,l,imshft2) == -999) go to 320

        iieff=iy_(l)+1-i
        l1=lpm1eff(l,imshft1)
        il1=ilpm1ef(iieff,l,imshft1)
        l2=lpm1eff(l,imshft2)
        il2=ilpm1ef(iieff,l,imshft2)
        l12=lpm1eff(l,imshft1+imshft2)
        il12=ilpm1ef(iieff,l,imshft1+imshft2)
        ztrders=vnorm*coss(iieff,l)/ &
          (imshft2*dszp5(l)-imshft1*dszm5(l))
        do j=2,jx
          spasou(iieff,j,k,l+im1t1m2)=-x(j)*ztrders* &
            (fnp1(il2,j,k,l2)-fnp1(il1,j,k,l1))
          zdns(l)=zdns(l)+spasou(iieff,j,k,l+im1t1m2)* &
            cynt2(iieff,l)*cint2(j)
        end do

320     if (sbdry /= "periodic" .or. l_upper(i) == ls .or. l == 1) &
          cycle

!.......................................................................
!l    3.2 point ll=ls+2-l, i.e. bottom half cross-section. Not yet treated
!     in 3.1 if particle is trapped.
!     Thus: l in [ls+2-l_upper(i),ls]
!.......................................................................

        ll=ls+2-l

        if (ilpm1ef(i,ll,ipshft1) == -999 .or. &
          ilpm1ef(i,ll,ipshft2) == -999) go to 322

!.......................................................................
!l    3.2.1 cos(theta)>0, ll>ls/2+1
!.......................................................................

        l1=lpm1eff(ll,ipshft1)
        l2=lpm1eff(ll,ipshft2)
        l12=lpm1eff(ll,ipshft1+ipshft2)
        ztrders=vnorm*coss(i,ll) &
          /(ipshft2*dszp5(ll)-ipshft1*dszm5(ll))
        do j=2,jx
          spasou(i,j,k,ll+ip1t1m2)=-x(j)*ztrders* &
            (fnp1(i,j,k,l2)-fnp1(i,j,k,l1))
          zdns(ll)=zdns(ll)+spasou(i,j,k,ll+ip1t1m2)*cynt2(i,ll)* &
            cint2(j)
        end do

!.......................................................................
!l    3.2.2 cos(theta) < 0, ll>ls/2+1
!.......................................................................

322     continue

        if (ilpm1ef(i,ll,imshft1) == -999 .or. &
          ilpm1ef(i,ll,imshft2) == -999) cycle

        iieff=iy_(ll)+1-i
        l1=lpm1eff(ll,imshft1)
        il1=ilpm1ef(iieff,ll,imshft1)
        l2=lpm1eff(ll,imshft2)
        il2=ilpm1ef(iieff,ll,imshft2)
        l12=lpm1eff(ll,imshft1+imshft2)
        il12=ilpm1ef(iieff,ll,imshft1+imshft2)
        ztrders=vnorm*coss(iieff,ll)/ &
          (imshft2*dszp5(ll)-imshft1*dszm5(ll))
        do j=2,jx
          spasou(iieff,j,k,ll+im1t1m2)=-x(j)*ztrders* &
            (fnp1(il2,j,k,l2)-fnp1(il1,j,k,l1))
          zdns(ll)=zdns(ll)+spasou(iieff,j,k,ll+im1t1m2)* &
            cynt2(iieff,ll)*cint2(j)
        end do

      end do
    end do
  end do

!%OSc interpolate on node points

!     check spasou and velsou total densities
  do k=1,ngen
    do j=1,jx
      do l=1,lrors
        do i=1,iy_(l)
          zdnp1(l)=zdnp1(l)+fnp1(i,j,k,l)*cynt2(i,l)*cint2(j)
          zdnspa(l)=zdnspa(l)+spasou(i,j,k,l)*cynt2(i,l)*cint2(j)
          zdnvel(l)=zdnvel(l)+velsou(i,j,k,l)*cynt2(i,l)*cint2(j)
        end do
        do i=1,iyh_(l)
          ii=iymax+1-i !YuP[2021-03-11] why not iymax-->iy_(l) ? Not sure
          ief=iy_(l)+1-i
          zdnspa2(i)=zdnspa2(i)+spasou(i,j,k,l)*cynt2(i,l)*cint2(j) &
            *dsz(l)/dsz(1)/lrors
          zdnspa2(ii)=zdnspa2(ii)+spasou(ief,j,k,l)*cynt2(ief,l)* &
            cint2(j)*dsz(l)/dsz(1)/lrors
          zdnvel2(i)=zdnvel2(i)+velsou(i,j,k,l)*cynt2(i,l)*cint2(j) &
            *dsz(l)/dsz(1)/lrors
          zdnvel2(ii)=zdnvel2(ii)+velsou(ief,j,k,l)*cynt2(ief,l)* &
            cint2(j)*dsz(l)/dsz(1)/lrors
          zdnuspa(j)=zdnuspa(j)+(spasou(i,j,k,l)*cynt2(i,l)+ &
            spasou(ief,j,k,l)*cynt2(ief,l))* &
            cint2(j)*dsz(l)/dsz(1)/lrors
          zdnuvel(j)=zdnuvel(j)+(velsou(i,j,k,l)*cynt2(i,l)+ &
            velsou(ief,j,k,l)*cynt2(ief,l))* &
            cint2(j)*dsz(l)/dsz(1)/lrors
        end do
      end do
    end do
  end do
!
  zp1to=0.0
  zspato=0.0
  zvelto=0.0
  do l=1,lrors
    zp1to=zp1to+dsz(l)/dsz(1)*zdnp1(l)/lrors
    zspato=zspato+dsz(l)/dsz(1)*zdnspa(l)/lrors
    zvelto=zvelto+dsz(l)/dsz(1)*zdnvel(l)/lrors
  end do

  zspa2to=0.0
  zvel2to=0.0
  do i=1,iymax
    zspa2to=zspa2to+zdnspa2(i)
    zvel2to=zvel2to+zdnvel2(i)
  end do
  do i=1,iymax/2
    zspa2i(i)=zdnspa2(i)+zdnspa2(iymax+1-i)
    zvel2i(i)=zdnvel2(i)+zdnvel2(iymax+1-i)
  end do

  return
end subroutine wparsou

end module wparsou_mod
