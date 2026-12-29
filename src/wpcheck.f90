module wpcheck_mod
  use bcast_mod, only: bcast
  use error_m, only: run_error, txt
  implicit none
  private
  public :: wpcheck

contains

subroutine wpcheck
  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use cqlp_m
  use dist_m
  use solver_m
  use source_m
  use trans_m
  use mpi_m
  integer :: i, i2, ii, iief, iieff, iieffc, iieffd, iieffe, iieffm, il1, il12, il2, &
    ila, ilb, im1t1m2, im2t1p1, imend, imshft1, imshft2, imstrt, int, ip1t1m2, &
    ip2t1p1, ipend, ipshft1, ipshft2, ipstrt, itest1, itest2, j, k, l, l1, l12, l2, &
    la, lb, ll
  real(dp) :: sumleft, sumlftn, sumrigt, zerabs, zerror, zfcen, zsum2th, zsum2thb, &
    zsumi3, zsumi4, zsumr1, zsumr1b, zsumr2, zsumr2b, zsums, ztra1, ztra2, ztra2l, &
    ztrders, zvelmid

!..............................................................
!     This routine checks the accuracy of the parallel time advancement
!     split by evaluating the rhs (in fxsp) and the lhs (in f) of the
!     difference equation and then comparing. Aggregate sums (sumleft and
!     sumright) are also computed. Errors should be near round-off.
!..............................................................

  real(dp) :: zermx(51,lsa), zsumj3(iymax,lsa)
  integer :: imx(51,lsa), jmx(51,lsa)
  real(dp) :: zermxii(51,lsa)
  integer :: imxii(51,lsa), jmxii(51,lsa)
  real(dp) :: zdiffj(iymax,lsa),zdiffi(jx,lsa),zsumj4(iymax,lsa)
  real(dp) :: zdns(lrors),zdns1(lrors)  !local, changed to lrors (YuP)
  real(dp) :: zdnsr1(lrors),zdnsr2(lrors)  !local, changed to lrors (YuP)
  real(dp) :: zdnsb(lrors),zdnsr1b(lrors),zdnsr2b(lrors)
  real(dp) :: zdn2th(iymax),zdn2thb(iymax)
  real(dp) :: zdnsth(iymax),zdnsthb(iymax)
  !YuP[2021-03-11] Changed iy-->iymax in declarations
  !(just in case if iy is changed by iy=iy_(l_) somewhere)

  include 'wpadvnc.h'
!.......................................................................

  call bcast(fxsp(0,0,1,1),zero,iyjx2*ngen*lrors)
  call bcast(f(0,0,1,1),zero,iyjx2*ngen*lrors)
  call bcast(zdns,zero,lrors)
  call bcast(zdnsb,zero,lrors)
  call bcast(zdns1,zero,lrors)
  call bcast(zdnsr1,zero,lrors)
  call bcast(zdnsr2,zero,lrors)
  call bcast(zdnsr1b,zero,lrors)
  call bcast(zdnsr2b,zero,lrors)
  call bcast(zdn2th,zero,iymax)
  call bcast(zdn2thb,zero,iymax)
  call bcast(zdnsth,zero,iymax)
  call bcast(zdnsthb,zero,iymax)

!.......................................................................
!l    0. Parameters determining numerical scheme
!.......................................................................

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
  ip2t1p1=ipshft2*(1+ipshft1)
  im2t1p1=imshft2*(1+imshft1)

  zvelmid=1.d0
  if (mod(nummods,10) <= 4 .and. lmidvel /= 0) zvelmid=0.5d0
  zfcen=0.5d0
  if (numindx == 4 .or. lmidvel == 0) zfcen=1.d0

!.......................................................................
!l    1. Loop over general species
!.......................................................................

  do k=1,ngen
    sumleft=0.d0
    sumlftn=0.d0
    sumrigt=0.d0
!     j=1:
    j=1
    do l=1,ls
      do i=1,iyh_(l)
        ii=iy_(l)+1-i
        zdns1(l)=zdns1(l)+cint2(j)*(fnp1(i,j,k,l)*cynt2(i,l)+ &
          fnp1(ii,j,k,l)*cynt2(ii,l))
      end do
    end do

!.......................................................................
!l    2. Loop over theta in [0,pi/2]
!.......................................................................

    do i=1,iymax/2
      ii=iymax+1-i ! Here l=1, so that iy_(1)=iymax
      if (l_upper(i) == 1) then
        ii=iy_(1)+1-i
        do j=2,jx
          zdns1(1)=zdns1(1)+cint2(j)*(fnp1(i,j,k,1)*cynt2(i,1)+ &
            fnp1(ii,j,k,1)*cynt2(ii,1))
        end do
        cycle
      endif

!.......................................................................
!l    3. Loop over all possible l for given i and numerical scheme
!.......................................................................

      do l=1+ipstrt*imstrt,l_upper(i)-ipend*imend

!.......................................................................
!l    3.0 new try
!.......................................................................

        if (sbdry == "periodic" .and. laddbnd == 1 .and. &
          l == l_upper(i) .and. l_upper(i) /= ls) then
          iief=iy_(l)+1-i
          ii=iymax+1-i !YuP: why iymax?
          ll=ls+2-l_upper(i)
          ztra2=cynt2(i,l)*(ipshft2*dszp5(l)-ipshft1*dszm5(l))/ &
            dtreff
          ztra2l=cynt2(i,ll)*(ipshft2*dszp5(ll)-ipshft1*dszm5(ll))/ &
            dtreff
          do j=2,jx
!     points A_i and A_ii (notes p. Num(13))
            f(i,j,k,l)=(fnp1(i,j,k,l)-fnhalf(i,j,k,l))*ztra2* &
              cint2(j)
            fxsp(i,j,k,l)=f(i,j,k,l)
            f(ii,j,k,l)=(fnp1(iief,j,k,l)-fnhalf(iief,j,k,l))*ztra2 &
              *cint2(j)
            fxsp(ii,j,k,l)=f(ii,j,k,l)

!     points B_i and B_ii (notes p. Num(13))
            f(i,j,k,ll)=(fnp1(i,j,k,ll)-fnhalf(i,j,k,ll))*ztra2l* &
              cint2(j)
            fxsp(i,j,k,ll)=f(i,j,k,ll)
            f(ii,j,k,ll)=(fnp1(iief,j,k,ll)-fnhalf(iief,j,k,ll))* &
              ztra2l*cint2(j)
            fxsp(ii,j,k,ll)=f(ii,j,k,ll)
            sumleft=sumleft+f(i,j,k,l)+f(ii,j,k,l)+f(i,j,k,ll)+ &
              f(ii,j,k,ll)
            sumrigt=sumrigt+fxsp(i,j,k,l)+fxsp(ii,j,k,l)+ &
              fxsp(i,j,k,ll)+fxsp(ii,j,k,ll)
            zdns(l)=zdns(l)+(f(i,j,k,l)+f(ii,j,k,l))/ &
              (ipshft2*dszp5(l)-ipshft1*dszm5(l))
            zdns(ll)=zdns(ll)+(f(i,j,k,ll)+f(ii,j,k,ll))/ &
              (ipshft2*dszp5(ll)-ipshft1*dszm5(ll))
            zdns1(l)=zdns1(l)+(fnp1(i,j,k,l)+fnp1(iief,j,k,l))* &
              cynt2(i,l)*cint2(j)
            zdns1(ll)=zdns1(ll)+(fnp1(i,j,k,ll)+fnp1(iief,j,k,ll))* &
              cynt2(i,ll)*cint2(j)

          end do
          cycle
        endif

!.......................................................................
!l    3.1 l in [1,l_upper(i)]
!.......................................................................

        itest1=0
        if (l < 1+ipstrt .or. l > l_upper(i)+ipend .or. &
          ilpm1ef(i,l,ipshft1) == -999 .or. &
          ilpm1ef(i,l,ipshft2) == -999) go to 312
        itest1=1

!.......................................................................
!l    3.1.1 cos(theta)>0
!.......................................................................

        ztra1=cynt2(i,l)*(ipshft2*dszp5(l)-ipshft1*dszm5(l))
        ztra2=ztra1/dtreff
        l1=lpm1eff(l,ipshft1)
        l2=lpm1eff(l,ipshft2)
        l12=lpm1eff(l,ipshft1+ipshft2)
        ztrders=vnorm*coss(i,l)/(ipshft2*dszp5(l)-ipshft1*dszm5(l))
        do j=2,jx
          f(i,j,k,l)= &
            (zfcen*fnp1(i,j,k,l)+(1.d0-zfcen)*fnp1(i,j,k,l12) &
            -fnhalf(i,j,k,l+ip1t1m2))*ztra2*cint2(j)
          fxsp(i,j,k,l)=ztra1*cint2(j)* &
            (zvelmid*velsou(i,j,k,l+ip1t1m2)+ &
            (1.d0-zvelmid)*velsou(i,j,k,l+ip2t1p1) &
            -x(j)*ztrders*(fnp1(i,j,k,l2)-fnp1(i,j,k,l1)))
          sumleft=sumleft+f(i,j,k,l)
          sumrigt=sumrigt+fxsp(i,j,k,l)
          zdns(l)=zdns(l)+f(i,j,k,l)/ &
            (ipshft2*dszp5(l)-ipshft1*dszm5(l))
          zdnsth(i)=zdnsth(i)+f(i,j,k,l)/ &
            (ipshft2*dszp5(l)-ipshft1*dszm5(l))
          sumlftn=sumlftn+(fnp1(i,j,k,l)-f_(i,j,k,l))*ztra2*cint2(j)
          zdns1(l)=zdns1(l)+fnp1(i,j,k,l)*cynt2(i,l)*cint2(j)
          zdnsr1(l)=zdnsr1(l)+(zvelmid*velsou(i,j,k,l+ip1t1m2)+ &
            (1.d0-zvelmid)*velsou(i,j,k,l+ip2t1p1))*cynt2(i,l) &
            *cint2(j)
          zdnsr2(l)=zdnsr2(l)-x(j)*ztrders* &
            (fnp1(i,j,k,l2)-fnp1(i,j,k,l1))*cynt2(i,l)*cint2(j)
          zdn2th(i)=zdn2th(i)-x(j)*ztrders* &
            (fnp1(i,j,k,l2)-fnp1(i,j,k,l1))*cynt2(i,l)*cint2(j)
        end do

!.......................................................................
!l    3.1.2 cos(theta) < 0
!.......................................................................

312     continue

        if (l < 1+imstrt .or. l > l_upper(i)+imend .or. &
          ilpm1ef(i,l,imshft1) == -999 .or. &
          ilpm1ef(i,l,imshft2) == -999) go to 320
        itest1=itest1+10

        iieff=iy_(l)+1-i
        ztra1=cynt2(iieff,l)*(imshft2*dszp5(l)-imshft1*dszm5(l))
        ztra2=ztra1/dtreff
        l1=lpm1eff(l,imshft1)
        il1=ilpm1ef(iieff,l,imshft1)
        l2=lpm1eff(l,imshft2)
        il2=ilpm1ef(iieff,l,imshft2)
        l12=lpm1eff(l,imshft1+imshft2)
        il12=ilpm1ef(iieff,l,imshft1+imshft2)
        la=lpm1eff(l,im1t1m2)
        ila=ilpm1ef(iieff,l,im1t1m2)
        lb=lpm1eff(l,im2t1p1)
        ilb=ilpm1ef(iieff,l,im2t1p1)
        ztrders=vnorm*coss(iieff,l)/ &
          (imshft2*dszp5(l)-imshft1*dszm5(l))
        do j=2,jx
          f(ii,j,k,l)=(zfcen*fnp1(iieff,j,k,l)+(1.d0-zfcen)* &
            fnp1(il12,j,k,l12)-fnhalf(ila,j,k,la))*ztra2*cint2(j)
          fxsp(ii,j,k,l)=ztra1*cint2(j)* &
            (zvelmid*velsou(ila,j,k,la)+ &
            (1.d0-zvelmid)*velsou(ilb,j,k,lb) &
            -x(j)*ztrders*(fnp1(il2,j,k,l2)-fnp1(il1,j,k,l1)))
          sumleft=sumleft+f(ii,j,k,l)
          sumrigt=sumrigt+fxsp(ii,j,k,l)
          zdns(l)=zdns(l)+f(ii,j,k,l)/ &
            (ipshft2*dszp5(l)-ipshft1*dszm5(l))
          zdnsth(ii)=zdnsth(ii)+f(ii,j,k,l)/ &
            (ipshft2*dszp5(l)-ipshft1*dszm5(l))
          sumlftn=sumlftn+(fnp1(iieff,j,k,l)-f_(iieff,j,k,l))*ztra2* &
            cint2(j)
          zdns1(l)=zdns1(l)+fnp1(iieff,j,k,l)*cynt2(iieff,l) &
            *cint2(j)
          zdnsr1(l)=zdnsr1(l)+(zvelmid*velsou(ila,j,k,la)+ &
            (1.d0-zvelmid)*velsou(ilb,j,k,lb))*cynt2(iieff,l)*cint2(j)
          zdnsr2(l)=zdnsr2(l)-x(j)*ztrders* &
            (fnp1(il2,j,k,l2)-fnp1(il1,j,k,l1))*cynt2(iieff,l) &
            *cint2(j)
          zdn2th(ii)=zdn2th(ii)-x(j)*ztrders* &
            (fnp1(il2,j,k,l2)-fnp1(il1,j,k,l1))*cynt2(iieff,l) &
            *cint2(j)
        end do

320     if (sbdry /= "periodic" .or. l_upper(i) == ls .or. l == 1) &
          cycle

!.......................................................................
!l    3.2 point ll=ls+2-l, i.e. bottom half cross-section. Not yet treated
!     in 3.1 if particle is trapped.
!     Thus: l in [ls+2-l_upper(i),ls]
!.......................................................................

        ll=ls+2-l

        itest2=0
        if (ilpm1ef(i,ll,ipshft1) == -999 .or. &
          ilpm1ef(i,ll,ipshft2) == -999) go to 322
        itest2=1

!.......................................................................
!l    3.2.1 cos(theta)>0, ll>ls/2+1
!.......................................................................

        ztra1=cynt2(i,ll)*(ipshft2*dszp5(ll)-ipshft1*dszm5(ll))
        ztra2=ztra1/dtreff
        l1=lpm1eff(ll,ipshft1)
        l2=lpm1eff(ll,ipshft2)
        l12=lpm1eff(ll,ipshft1+ipshft2)
        ztrders=vnorm*coss(i,ll) &
          /(ipshft2*dszp5(ll)-ipshft1*dszm5(ll))
        do j=2,jx
          f(i,j,k,ll)=(zfcen*fnp1(i,j,k,ll)+ &
            (1.d0-zfcen)*fnp1(i,j,k,l12) &
            -fnhalf(i,j,k,ll+ip1t1m2))*ztra2*cint2(j)
          fxsp(i,j,k,ll)=ztra1*cint2(j)* &
            (zvelmid*velsou(i,j,k,ll+ip1t1m2)+ &
            (1.d0-zvelmid)*velsou(i,j,k,ll+ip2t1p1) &
            -x(j)*ztrders*(fnp1(i,j,k,l2)-fnp1(i,j,k,l1)))
          sumleft=sumleft+f(i,j,k,ll)
          sumrigt=sumrigt+fxsp(i,j,k,ll)
          zdns(ll)=zdns(ll)+f(i,j,k,ll)/ &
            (ipshft2*dszp5(ll)-ipshft1*dszm5(ll))
          zdnsth(i)=zdnsth(i)+f(i,j,k,ll)/ &
            (ipshft2*dszp5(ll)-ipshft1*dszm5(ll))
          sumlftn=sumlftn+(fnp1(i,j,k,ll)-f_(i,j,k,ll))*ztra2 &
            *cint2(j)
          zdns1(ll)=zdns1(ll)+fnp1(i,j,k,ll)*cynt2(i,ll)*cint2(j)
          zdnsr1(ll)=zdnsr1(ll)+(zvelmid*velsou(i,j,k,ll+ip1t1m2)+ &
            (1.d0-zvelmid)*velsou(i,j,k,ll+ip2t1p1))*cynt2(i,ll) &
            *cint2(j)
          zdnsr2(ll)=zdnsr2(ll)-x(j)*ztrders* &
            (fnp1(i,j,k,l2)-fnp1(i,j,k,l1))*cynt2(i,ll)*cint2(j)
          zdn2th(i)=zdn2th(i)-x(j)*ztrders* &
            (fnp1(i,j,k,l2)-fnp1(i,j,k,l1))*cynt2(i,ll)*cint2(j)
        end do

!.......................................................................
!l    3.2.2 cos(theta) < 0, ll>ls/2+1
!.......................................................................

322     continue

        if (ilpm1ef(i,ll,imshft1) == -999 .or. &
          ilpm1ef(i,ll,imshft2) == -999) go to 330
        itest2=itest2+10

        iieff=iy_(ll)+1-i
        ztra1=cynt2(iieff,ll)*(imshft2*dszp5(ll)-imshft1*dszm5(ll))
        ztra2=ztra1/dtreff
        l1=lpm1eff(ll,imshft1)
        il1=ilpm1ef(iieff,ll,imshft1)
        l2=lpm1eff(ll,imshft2)
        il2=ilpm1ef(iieff,ll,imshft2)
        l12=lpm1eff(ll,imshft1+imshft2)
        il12=ilpm1ef(iieff,ll,imshft1+imshft2)
        la=lpm1eff(ll,im1t1m2)
        ila=ilpm1ef(iieff,ll,im1t1m2)
        lb=lpm1eff(ll,im2t1p1)
        ilb=ilpm1ef(iieff,ll,im2t1p1)
        ztrders=vnorm*coss(iieff,ll)/ &
          (imshft2*dszp5(ll)-imshft1*dszm5(ll))
        do j=2,jx
          f(ii,j,k,ll)=(zfcen*fnp1(iieff,j,k,ll)+(1.d0-zfcen)* &
            fnp1(il12,j,k,l12)-fnhalf(ila,j,k,la))*ztra2*cint2(j)
          fxsp(ii,j,k,ll)=ztra1*cint2(j)* &
            (zvelmid*velsou(ila,j,k,la)+ &
            (1.d0-zvelmid)*velsou(ilb,j,k,lb) &
            -x(j)*ztrders*(fnp1(il2,j,k,l2)-fnp1(il1,j,k,l1)))
          sumleft=sumleft+f(ii,j,k,ll)
          sumrigt=sumrigt+fxsp(ii,j,k,ll)
          zdns(ll)=zdns(ll)+f(ii,j,k,ll)/ &
            (ipshft2*dszp5(ll)-ipshft1*dszm5(ll))
          zdnsth(ii)=zdnsth(ii)+f(ii,j,k,ll)/ &
            (ipshft2*dszp5(ll)-ipshft1*dszm5(ll))
          sumlftn=sumlftn+(fnp1(iieff,j,k,ll)-f_(iieff,j,k,ll))* &
            ztra2*cint2(j)
          zdns1(ll)=zdns1(ll)+fnp1(iieff,j,k,ll)*cynt2(iieff,ll)* &
            cint2(j)
          zdnsr1(ll)=zdnsr1(ll)+(zvelmid*velsou(ila,j,k,la)+ &
            (1.d0-zvelmid)*velsou(ilb,j,k,lb))*cynt2(iieff,ll) &
            *cint2(j)
          zdnsr2(ll)=zdnsr2(ll)-x(j)*ztrders* &
            (fnp1(il2,j,k,l2)-fnp1(il1,j,k,l1))*cynt2(iieff,ll) &
            *cint2(j)
          zdn2th(ii)=zdn2th(ii)-x(j)*ztrders* &
            (fnp1(il2,j,k,l2)-fnp1(il1,j,k,l1))*cynt2(iieff,ll) &
            *cint2(j)
        end do

330     continue
        if (itest1 /= 11) then
!     missing point theta<pi/2, l
          if (itest1 == 0 .or. itest1 == 10) then
            do j=2,jx
              zdnsb(l)=zdnsb(l)+(zfcen*fnp1(i,j,k,l)+ &
                (1.d0-zfcen)*fnp1(i,j,k,l+ipshft1+ipshft2) &
                -fnhalf(i,j,k,l+ip1t1m2))*cynt2(i,l)*cint2(j)
              zdnsthb(i)=zdnsthb(i)+(zfcen*fnp1(i,j,k,l)+ &
                (1.d0-zfcen)*fnp1(i,j,k,l+ipshft1+ipshft2) &
                -fnhalf(i,j,k,l+ip1t1m2))*cynt2(i,l)*cint2(j)
              zdns1(l)=zdns1(l)+fnp1(i,j,k,l)*cynt2(i,l)*cint2(j)
              zdnsr1b(l)=zdnsr1b(l)+(zvelmid*velsou(i,j,k,l+ip1t1m2) &
                +(1.d0-zvelmid)*velsou(i,j,k,l+ip2t1p1))*cynt2(i,l) &
                *cint2(j)
              zdnsr2b(l)=zdnsr2b(l)-x(j)*vnorm*coss(i,l)/dszm5(l)* &
                (fnp1(i,j,k,l)-fnp1(i,j,k,l-1))*cynt2(i,l)*cint2(j)
              zdn2thb(i)=zdn2thb(i)-x(j)*vnorm*coss(i,l)/dszm5(l)* &
                (fnp1(i,j,k,l)-fnp1(i,j,k,l-1))*cynt2(i,l)*cint2(j)
            end do
          endif
!     missing point theta>pi/2, l
          if (itest1 == 0 .or. itest1 == 1) then
            iieff=iy_(l)+1-i
            iieffm=ilpm1ef(iieff,l,-1)
            iieffc=ilpm1ef(iieff,l,ipshft1+ipshft2)
            iieffd=ilpm1ef(iieff,l,ip1t1m2)
            iieffe=ilpm1ef(iieff,l,ip2t1p1)
            do j=2,jx
              zdnsb(l)=zdnsb(l)+(zfcen*fnp1(iieff,j,k,l)+ &
                (1.d0-zfcen)*fnp1(iieffc,j,k,l+ipshft1+ipshft2) &
                -fnhalf(iieffd,j,k,l+ip1t1m2))*cynt2(iieff,l) &
                *cint2(j)
              zdnsthb(ii)=zdnsthb(ii)+(zfcen*fnp1(iieff,j,k,l)+ &
                (1.d0-zfcen)*fnp1(iieffc,j,k,l+ipshft1+ipshft2) &
                -fnhalf(iieffd,j,k,l+ip1t1m2))*cynt2(iieff,l) &
                *cint2(j)
              zdns1(l)=zdns1(l)+fnp1(iieff,j,k,l)*cynt2(iieff,l) &
                *cint2(j)
              zdnsr1b(l)=zdnsr1b(l)+ &
                (zvelmid*velsou(iieffd,j,k,l+ip1t1m2)+ &
                (1.d0-zvelmid)*velsou(iieffe,j,k,l+ip2t1p1)) &
                *cynt2(iieff,l)*cint2(j)
              zdnsr2b(l)=zdnsr2b(l)-x(j)*vnorm*coss(iieff,l) &
                /dszm5(l)* &
                (fnp1(iieff,j,k,l)-fnp1(iieffm,j,k,l-1)) &
                *cynt2(iieff,l)*cint2(j)
              zdn2thb(ii)=zdn2thb(ii)-x(j)*vnorm*coss(iieff,l) &
                /dszm5(l)* &
                (fnp1(iieff,j,k,l)-fnp1(iieffm,j,k,l-1)) &
                *cynt2(iieff,l)*cint2(j)
            end do
          endif
        endif
!     ll=ls+2-l
        if (itest2 /= 11) then
!     missing point theta<pi/2, ll
          if (itest2 == 0 .or. itest2 == 10) then
            do j=2,jx
              zdns1(ll)=zdns1(ll)+fnp1(i,j,k,ll)*cynt2(i,ll) &
                *cint2(j)
              zdnsb(ll)=zdnsb(ll)+(zfcen*fnp1(i,j,k,ll)+ &
                (1.d0-zfcen)*fnp1(i,j,k,ll+ipshft1+ipshft2) &
                -fnhalf(i,j,k,ll+ip1t1m2))*cynt2(i,ll)*cint2(j)
              zdnsthb(i)=zdnsthb(i)+(zfcen*fnp1(i,j,k,ll)+ &
                (1.d0-zfcen)*fnp1(i,j,k,ll+ipshft1+ipshft2) &
                -fnhalf(i,j,k,ll+ip1t1m2))*cynt2(i,ll)*cint2(j)
              zdnsr1b(ll)=zdnsr1b(ll)+ &
                (zvelmid*velsou(i,j,k,ll+ip1t1m2)+ &
                (1.d0-zvelmid)*velsou(i,j,k,ll+ip2t1p1))*cynt2(i,ll) &
                *cint2(j)
              zdnsr2b(ll)=zdnsr2b(ll)-x(j)*vnorm*coss(i,ll) &
                /dszm5(ll)* &
                (fnp1(i,j,k,ll)-fnp1(i,j,k,ll-1))*cynt2(i,ll &
                )*cint2(j)
              zdn2thb(i)=zdn2thb(i)-x(j)*vnorm*coss(i,ll)/dszm5(ll)* &
                (fnp1(i,j,k,ll)-fnp1(i,j,k,ll-1))*cynt2(i,ll) &
                *cint2(j)
            end do
          endif
!     missing point theta>pi/2, ll
          if (itest2 == 0 .or. itest2 == 1) then
            iieff=iy_(ll)+1-i
            iieffm=ilpm1ef(iieff,ll,-1)
            iieffc=ilpm1ef(iieff,ll,ipshft1+ipshft2)
            iieffd=ilpm1ef(iieff,ll,ip1t1m2)
            iieffe=ilpm1ef(iieff,ll,ip2t1p1)
            do j=2,jx
              zdns1(ll)=zdns1(ll)+fnp1(iieff,j,k,ll)*cynt2(iieff,ll) &
                *cint2(j)
              zdnsb(ll)=zdnsb(ll)+(zfcen*fnp1(iieff,j,k,ll)+ &
                (1.d0-zfcen)*fnp1(iieffc,j,k,ll+ipshft1+ipshft2) &
                -fnhalf(iieffd,j,k,ll+ip1t1m2))*cynt2(iieff,ll) &
                *cint2(j)
              zdnsthb(ii)=zdnsthb(ii)+(zfcen*fnp1(iieff,j,k,ll)+ &
                (1.d0-zfcen)*fnp1(iieffc,j,k,ll+ipshft1+ipshft2) &
                -fnhalf(iieffd,j,k,ll+ip1t1m2))*cynt2(iieff,ll) &
                *cint2(j)
              zdnsr1b(ll)=zdnsr1b(ll)+ &
                (zvelmid*velsou(iieffd,j,k,ll+ip1t1m2)+ &
                (1.d0-zvelmid)*velsou(iieffe,j,k,ll+ip2t1p1))* &
                cynt2(iieff,ll)*cint2(j)
              zdnsr2b(ll)=zdnsr2b(ll)-x(j)*vnorm*coss(iieff,ll)/ &
                dszm5(ll)*(fnp1(iieff,j,k,ll)-fnp1(iieffm,j,k,ll-1)) &
                *cynt2(iieff,ll)*cint2(j)
              zdn2thb(ii)=zdn2thb(ii)-x(j)*vnorm*coss(iieff,ll)/ &
                dszm5(ll)*(fnp1(iieff,j,k,ll)-fnp1(iieffm,j,k,ll-1)) &
                *cynt2(iieff,ll)*cint2(j)
            end do
          endif
        endif

      end do ! l

    end do

!     compute highest errors
    do l=1,ls
      do i=1,10
        zermx(i,l) = 0.d0
        zermxii(i,l) = 0.d0
      end do
    end do ! l
!
    do ll=1,ls  ! YuP: Notice: ll here, not l
      do i=1,iyh_(ll)
        ii=iy_(ll)+1-i ! YuP[2021-03-12] iymax-->iy_(ll)
        zsumj3(i,ll) = 0.d0
        zsumj4(i,ll) = 0.d0
        zsumj3(ii,ll) = 0.d0
        zsumj4(ii,ll) = 0.d0
        do j=2,jx
          zsumj3(i,ll) = zsumj3(i,ll) + f(i,j,k,ll)
          zsumj4(i,ll) = zsumj4(i,ll) + fxsp(i,j,k,ll)
          zsumj3(ii,ll) = zsumj3(ii,ll) + f(ii,j,k,ll)
          zsumj4(ii,ll) = zsumj4(ii,ll) + fxsp(ii,j,k,ll)
          zerabs = abs(f(i,j,k,ll)-fxsp(i,j,k,ll))
          if (zerabs <= zermx(10,ll)) go to 914
          if (zerabs > zermx(1,ll)) then
            do i2=9,1,-1
              zermx(i2+1,ll) = zermx(i2,ll)
              imx(i2+1,ll) = imx(i2,ll)
              jmx(i2+1,ll) = jmx(i2,ll)
            end do
            zermx(1,ll) = zerabs
            imx(1,ll) = i
            jmx(1,ll) = j
            go to 914
          endif
          do int=9,1,-1
            if (zerabs <= zermx(int,ll) .and. &
              zerabs > zermx(int+1,ll)) then
              do i2=9,int+1,-1
                zermx(i2+1,ll) = zermx(i2,ll)
                imx(i2+1,ll) = imx(i2,ll)
                jmx(i2+1,ll) = jmx(i2,ll)
              end do
              zermx(int+1,ll) = zerabs
              imx(int+1,ll) = i
              jmx(int+1,ll) = j
              go to 914
            endif
          end do

914       zerabs = abs(f(ii,j,k,ll)-fxsp(ii,j,k,ll))
          if (zerabs <= zermxii(10,ll)) cycle
          if (zerabs > zermxii(1,ll)) then
            do i2=9,1,-1
              zermxii(i2+1,ll) = zermxii(i2,ll)
              imxii(i2+1,ll) = imxii(i2,ll)
              jmxii(i2+1,ll) = jmxii(i2,ll)
            end do
            zermxii(1,ll) = zerabs
            imxii(1,ll) = i
            jmxii(1,ll) = j
            cycle
          endif
          do int=9,1,-1
            if (zerabs <= zermxii(int,ll) .and. &
              zerabs > zermxii(int+1,ll)) then
              do i2=9,int+1,-1
                zermxii(i2+1,ll) = zermxii(i2,ll)
                imxii(i2+1,ll) = imxii(i2,ll)
                jmxii(i2+1,ll) = jmxii(i2,ll)
              end do
              zermxii(int+1,ll) = zerabs
              imxii(int+1,ll) = i
              jmxii(int+1,ll) = j
              go to 910
            endif
          end do

910       continue
        end do

        zdiffj(i,ll) = zsumj4(i,ll)-zsumj3(i,ll)
        zdiffj(ii,ll) = zsumj4(ii,ll)-zsumj3(ii,ll)
      end do

      do j=2,jx
        zsumi3 = 0.d0
        zsumi4 = 0.d0
        do i=1,iyh_(ll) !YuP[2021-03-08] was bug: 1,iyh_(l)
          ii=iy_(ll)+1-i !YuP[2021-03-12] iymax-->iy_(ll)
          zsumi3 = zsumi3 + f(i,j,k,ll) + f(ii,j,k,ll)
          zsumi4 = zsumi4 + fxsp(i,j,k,ll) + fxsp(ii,j,k,ll)
        end do
        zdiffi(j,ll) = zsumi4-zsumi3
      end do
!
    end do ! ll=1,ls

!     check solution for each species
    zerror=2.*abs(sumleft-sumrigt)/(sumleft+sumrigt)
    if (lserial) write(6,'(/," error(accuracy) in parallel transport equation =",&
    &    1pe11.3," time-step n =",i4,"  dn1/2= ",e11.3,"  dn1= ",      &
    &    e11.3)') zerror,n,sumleft,sumlftn
    if (iactst == "abort" .and. zerror > 1.e-8) call run_error('wpcheck','iactst="abort": the '// &
      'error of the solution is '//txt(zerror)//', above 1.e-8')

  end do

  zsums=0.d0
  zsumr1=0.d0
  zsumr1b=0.d0
  zsumr2=0.d0
  zsumr2b=0.d0
  zsum2th=0.d0
  zsum2thb=0.d0
  do l=1,lrors
    zsums=zsums+zdns(l)
    zsumr1=zsumr1+zdnsr1(l)
    zsumr1b=zsumr1b+zdnsr1b(l)
    zsumr2=zsumr2+zdnsr2(l)
    zsumr2b=zsumr2b+zdnsr2b(l)
  end do
  do i=1,iymax
    zsum2th=zsum2th+zdn2th(i)
    zsum2thb=zsum2thb+zdn2thb(i)
  end do

  return
end subroutine wpcheck

end module wpcheck_mod
