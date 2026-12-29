module wptramu_mod
  use bcast_mod, only: bcast
  use error_m, only: txt, warn
  use wpbdry_mod, only: wpbdry
  use wpcheck_mod, only: wpcheck
  implicit none
  private
  public :: wptramu

contains

subroutine wptramu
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
  integer :: i, iband, icol, icombin, icond, ii, ii1, iic, iieff, iieff12, iils, &
    ijdiag, ijeff, ijmat, ileff, ileft, ilento, ilslen, ilsrow, im1t1m2, imend, &
    imshft1, imshft2, imstrt, ip1t1m2, ipend, ipshft1, ipshft2, ipstrt, iright, &
    ivelmid, j, jcol, jcolumn, k, l, ll
  real(dp) :: dithta, fpithta, zdiff, zerr, zim1p2, zip1p2, zs, zt, ztrders, ztrdrt, &
    zzzl
!..............................................................
!     Time advancement for parallel transport. (meshy="fixed_mu" case)
!     Assume non-constant total number of y mesh points vs. l: iy_(l).ne.cst
!     Assume l_lower(i)=1, for all i (checked in wpinitl)
!..............................................................

  integer, parameter :: lmatsa = (lsa+1)*nbanda

  real(dp) :: zmat(lmatsa),zxdumy(lsa+1)
  real(dp) :: zmat2(lmatsa),zxdumy2(lsa+1)
  integer :: ism1(0:lsa+1), isdiag(0:lsa+1), isp1(0:lsa+1)
  integer :: imaxper(0:lsa+1), iymxper(0:lsa+1), iyhper(0:lsa+1)

  include 'wpadvnc.h'
  dithta(i,j,l)=0.5-0.5*(1/(i+1))+0.5*(1/(iy_(l)+1-i))
  fpithta(i,j,k,l)=fnhalf(i+1,j,k,l)*(1.-dithta(i,j,l)) + &
    fnhalf(i  ,j,k,l)*dithta(i,j,l)

!.......................................................................
!     0. The parameter nummods determines the numerical model used to solve
!     the equation along s. nummods is divided into classes of multiple
!     of 10: numclas=nummods/10 => [0,9]; [10,19]; [20,29] ...
!     numclas = 0: normal case
!     1: assumes up/down symmetric case and periodic condition
!     but compute equil. parameters on top half cross-section
!     on ls/2+1 points and then copy the rest in sub. wploweq
!     Otherwise, same as numclas=0 with sbdry="periodic"
!     In each class, nummods is divided into two groups:
!     mod(nummods,10) < 5: 2-D FP velocity equ. solved on nodal s points
!     > 4: velocity eq. solved at s+1/2
!     Then, in these two groups one has the following options,
!     with numindx=mod(mod(nummods,10),5)=0,1,2,3 or 4, we have:
!     If numindx = 0,1: use backward diff. scheme + bound. cond at l=1
!     2: "  back/forward depending on sign(cos(theta))
!     and on numixts
!     3: " forward diff. + bound cond at l=ls
!     4: " centered diff. + bound. cond. at l=1
!     Note: if sbdry="periodic" there might not be any extra boundary
!     conditions imposed (see wpbdry)
!.......................................................................

!.......................................................................
!l    1. Set the index shift flags and the bandwidths for solving
!     the equation as a function of s only (distance along the magnetic
!     field B).
!     If periodic boundary conditions are used, the unknowns are
!     numbered differently (see wpinitl), which doubles the
!     effective bandwidths.
!     For coss(theta)>0 : df/ds -> (f(s+ipshft2)-f(s+ipshft1))/ds_eff
!     <0 : df/ds -> (f(s+imshft2)-f(s+imshft1))/ds_eff
!.......................................................................

  ileft=1
  iright=1
  if (sbdry == "periodic") then
    ileft=2
    iright=2
  endif
  iband=ileft+iright+1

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
  zip1p2=ipshft1+ipshft2
  zim1p2=imshft1+imshft2
  ztrdrt=0.5/dtreff
  ip1t1m2=ipshft1*(1-ipshft2)
  im1t1m2=imshft1*(1-imshft2)
  if (lmidvel == 0) ip1t1m2=0
  if (lmidvel == 0) im1t1m2=0

!.......................................................................
!l    2. Construct the matrix. The equations are solved at a given species k
!     and theta i, but "simultaneously" for all momentum j. This
!     way, one can have longer inner loops over j than over l, as in
!     general jx > ls. The index j was chosen instead of i, because
!     y(i,l) mesh does not depend on j. But note that we consider the
!     equ. for i and ii=iymax+1-i "simultaneously".
!.......................................................................

!.......................................................................
!l    2.1 Initialize f_n+1/2, velsou and imaxper, iymxper, iyhper
!.......................................................................

  do l=1,ls
    imaxper(l)=imax(l,lr_)
    iymxper(l)=iy_(l)
    iyhper(l)=iyh_(l)
  end do
  call dcopy(iyjx2*ngen*lrors,f(0,0,1,1),1,fnhalf(0,0,1,1),1)
  if (sbdry == "periodic") then
    call dcopy(iyjx2*ngen,fnhalf(0,0,1,1),1,fnhalf(0,0,1,ls+1),1)
    call dcopy(iyjx2*ngen,fnhalf(0,0,1,ls),1,fnhalf(0,0,1,0),1)
    call dcopy(iyjx2*ngen,velsou(0,0,1,1),1,velsou(0,0,1,ls+1),1)
    call dcopy(iyjx2*ngen,velsou(0,0,1,ls),1,velsou(0,0,1,0),1)
    imaxper(0)=imaxper(ls)
    imaxper(ls+1)=imaxper(1)
    iymxper(0)=iymxper(ls)
    iymxper(ls+1)=iymxper(1)
    iyhper(0)=iyhper(ls)
    iyhper(ls+1)=iyhper(1)
  else
    call dcopy(iyjx2*ngen,fnhalf(0,0,1,1),1,fnhalf(0,0,1,0),1)
    call dcopy(iyjx2*ngen,fnhalf(0,0,1,ls),1,fnhalf(0,0,1,ls+1),1)
    call dcopy(iyjx2*ngen,velsou(0,0,1,1),1,velsou(0,0,1,0),1)
    call dcopy(iyjx2*ngen,velsou(0,0,1,ls),1,velsou(0,0,1,ls+1),1)
    imaxper(0)=imaxper(1)
    imaxper(ls+1)=imaxper(ls)
    iymxper(0)=iymxper(1)
    iymxper(ls+1)=iymxper(ls)
    iyhper(0)=iyhper(1)
    iyhper(ls+1)=iyhper(ls)
  endif

!.......................................................................
!l    2.1.2 Might need value of fnhalf at l=l+1/2. Node value still in f
!     (Already the case if mod(nummods,10)>4, as 2-D momentum eq.
!     solved at l+1/2)
!.......................................................................

  if (mod(nummods,10) <= 4 .and. lmidvel /= 0) then
    do k=1,ngen
      do j=1,jx
        do l=1,ls
          do i=1,min(iyhper(l+1),iyhper(l))
            fnhalf(i,j,k,l)=0.5*(fnhalf(i,j,k,l)+fnhalf(i,j,k,l+1))
            ii=iymxper(l)+1-i
            fnhalf(ii,j,k,l)=0.5*(fnhalf(ii,j,k,l)+ &
              fnhalf(iymxper(l+1)+1-i,j,k,l+1))
          end do
        end do
      end do
    end do
    if (sbdry == "periodic") then
      do k=1,ngen
        do j=1,jx
          do i=1,iyhper(ls)
            fnhalf(i,j,k,0)=0.5*(fnhalf(i,j,k,ls)+fnhalf(i,j,k,1))
            iils=iymxper(ls)+1-i
            ii1=iymxper(1)+1-i
            fnhalf(iils,j,k,0)=0.5*(fnhalf(iils,j,k,ls)+ &
              fnhalf(ii1,j,k,1))
            fnhalf(i,j,k,ls+1)=fnhalf(i,j,k,0)
            fnhalf(ii1,j,k,ls+1)=fnhalf(iils,j,k,0)
          end do
        end do
      end do
    else
      call dcopy(iyjx2*ngen,fnhalf(0,0,1,1),1,fnhalf(0,0,1,0),1)
      call dcopy(iyjx2*ngen,fnhalf(0,0,1,ls),1,fnhalf(0,0,1,ls+1) &
        ,1)
    endif
  endif
  ivelmid=1
  if (mod(nummods,10) <= 4 .and. lmidvel /= 0) ivelmid=0

!.......................................................................
!l    2.1.3 Pre-determine matrix row and band index for each l
!.......................................................................
  do l=1,lrors
    ism1(l)=1
    isdiag(l)=ileft+1
    isp1(l)=iband
    if (sbdry == "periodic" .and. (l <= 2.or. l > ls/2)) then
      if (l == 1) then
        ism1(l)=iband
        isp1(l)=iband-1
      else if (l == 2) then
        ism1(l)=ileft
      else if (l == ls/2+1) then
        isp1(l)=ileft
      else if (l == ls/2+2) then
        ism1(l)=isdiag(l)+1
        isp1(l)=1
      else
        ism1(l)=iband
        isp1(l)=1
      endif
    endif
  end do

!.......................................................................
!l    2.2 Loop over general species k
!.......................................................................

  do k=1,ngen

!     j=1 => zeroth order eq. to be solved, assuming velsou(j=1)=0
!     => f_n+1(j=1)=f_n+1/2(j=1)
    do ll=1,ls
      call bcast(fnp1(0,1,k,ll),f(1,1,k,ll),iyp1+1)
    end do

!.......................................................................
!l    2.3 Loop over theta mesh
!.......................................................................

    do i=1,iyhper(1)

!     special case if only one point: l_lower(i)=l_upper(i)=1
      if (l_upper(1) == 1) then
        do j=2,jx
          fnp1(i,j,k,1)=f(i,j,k,1)
          fnp1(iy_(1)+1-i,j,k,1)=f(iy_(1)+1-i,j,k,1)
        end do
        cycle
      endif

      !YuP: Not used in this loop? ii=iymax+1-i
      do l=1,ls
        do icol=1,iband
          do j=2,jx
            bndmats(j,l,icol,1)=0.0
            bndmats(j,l,icol,2)=0.0
          end do
        end do
        do j=2,jx
          rhspar(l,j,1)=0.0
          rhspar(ls-2+l,j,1)=0.0  !YuP: from this line, the size of rhspar
                                  !should be 2*ls-2 (in first dimension)
          rhspar(l,j,2)=0.0
        end do
      end do

!.......................................................................
!l    2.3.1 Construct matrices at each j , l and ls+2-l (if periodic)
!.......................................................................

      do l=1+ipstrt*imstrt,l_upper(i)-ipend*imend
        ilsrow=lsbtopr(l)

!.......................................................................
!l    2.3.1.1 cos(theta) > 0
!.......................................................................

        if (l < 1+ipstrt .or. l > l_upper(i)+ipend .or. &
          i > min(imaxper(l+ipshft1),imaxper(l+ipshft2))) &
          go to 2312

        ztrders=vnorm*coss(i,l)/(ipshft2*dszp5(l)-ipshft1*dszm5(l))
        do j=2,jx
          bndmats(j,ilsrow,ism1(l),1)=dfloat(ipshft1)* &
            (x(j)*ztrders+lmidvel*zip1p2*ztrdrt)
          bndmats(j,ilsrow,isdiag(l),1)=(2.-lmidvel)*ztrdrt- &
            zip1p2*x(j)*ztrders
          bndmats(j,ilsrow,isp1(l),1)=dfloat(ipshft2)* &
            (x(j)*ztrders+lmidvel*zip1p2*ztrdrt)
          rhspar(ilsrow,j,1)=cvmgt( &
            wprhsmd(ilpm1ef(i,l,ip1t1m2),j,k,lpm1eff(l,ip1t1m2)) &
            ,wprhs(ilpm1ef(i,l,ip1t1m2),j,k,lpm1eff(l,ip1t1m2)) &
            ,ivelmid == 1 .or. (ipshft1+ipshft2) == 0)
        end do

!.......................................................................
!l    2.3.1.2 cos(theta) < 0
!.......................................................................

2312    continue
        if (l < 1+imstrt .or. l > l_upper(i)+imend .or. &
          i > min(imaxper(l+imshft1),imaxper(l+imshft2))) &
          go to 2313

        iieff=iymxper(l)+1-i
        iieff12=iymxper(l+im1t1m2)+1-i
        ztrders=vnorm*coss(iieff,l) &
          /(imshft2*dszp5(l)-imshft1*dszm5(l))
        do j=2,jx
          bndmats(j,ilsrow,ism1(l),2)=dfloat(imshft1)* &
            (x(j)*ztrders+lmidvel*zim1p2*ztrdrt)
          bndmats(j,ilsrow,isdiag(l),2)=(2.-lmidvel)*ztrdrt- &
            zim1p2*x(j)*ztrders
          bndmats(j,ilsrow,isp1(l),2)=dfloat(imshft2)* &
            (x(j)*ztrders+lmidvel*zim1p2*ztrdrt)
          rhspar(ilsrow,j,2)=cvmgt(wprhsmd(iieff12,j,k,l+im1t1m2) &
            ,wprhs(iieff12,j,k,l+im1t1m2) &
            ,ivelmid == 1 .or. (imshft1+imshft2) == 0)
        end do

!.......................................................................
!l    2.3.1.3 point l=ls+2-l, i.e. bottom half cross-section, if not
!     yet treated
!.......................................................................

2313    if (sbdry /= "periodic" .or. l_upper(i) == ls .or. l == 1) &
          cycle ! next l

        ll=ls+2-l
        ilsrow=lsbtopr(ll)

!.......................................................................
!l    2.3.1.3.1 cos(theta) > 0, ll=ls+2-l
!.......................................................................

        if (i > min(imaxper(ll+ipshft1),imaxper(ll+ipshft2))) &
          go to 2314

        ztrders=vnorm*coss(i,ll) &
          /(ipshft2*dszp5(ll)-ipshft1*dszm5(ll))
        do j=2,jx
          bndmats(j,ilsrow,ism1(ll),1)=dfloat(ipshft1)* &
            (x(j)*ztrders+lmidvel*zip1p2*ztrdrt)
          bndmats(j,ilsrow,isdiag(ll),1)=(2.-lmidvel)*ztrdrt- &
            zip1p2*x(j)*ztrders
          bndmats(j,ilsrow,isp1(ll),1)=dfloat(ipshft2)* &
            (x(j)*ztrders+lmidvel*zip1p2*ztrdrt)
          rhspar(ilsrow,j,1)=cvmgt(wprhsmd(i,j,k,ll+ip1t1m2) &
            ,wprhs  (i,j,k,ll+ip1t1m2) &
            ,ivelmid == 1 .or. (ipshft1+ipshft2) == 0)
        end do

!.......................................................................
!l    2.3.1.3.2 cos(theta) < 0, ll=ls+2-l
!.......................................................................

2314    continue
        if (i > min(imaxper(ll+imshft1),imaxper(ll+imshft2))) &
          cycle
        iieff=iymxper(ll)+1-i
        iieff12=iymxper(ll+im1t1m2)+1-i
        ztrders=vnorm*coss(iieff,ll)/(imshft2*dszp5(ll)- &
          imshft1*dszm5(ll))
        do j=2,jx
          bndmats(j,ilsrow,ism1(ll),2)=dfloat(imshft1)* &
            (x(j)*ztrders+lmidvel*zim1p2*ztrdrt)
          bndmats(j,ilsrow,isdiag(ll),2)=(2.-lmidvel)*ztrdrt- &
            zim1p2*x(j)*ztrders
          bndmats(j,ilsrow,isp1(ll),2)=dfloat(imshft2)* &
            (x(j)*ztrders+lmidvel*zim1p2*ztrdrt)
          rhspar(ilsrow,j,2)=cvmgt(wprhsmd(iieff12,j,k,ll+im1t1m2) &
            ,wprhs(iieff12,j,k,ll+im1t1m2) &
            ,ivelmid == 1 .or. (imshft1+imshft2) == 0)
        end do

!.......................................................................
!     end of construction of matrix

      end do ! l

!.......................................................................
!l    2.3.2 Apply the boundary conditions
!.......................................................................

      if (sbdry /= "periodic" .or. laddbnd /= 0) &
        call wpbdry(i,k,ileft,iright,2)

!.......................................................................
!l    2.3.3 Solve the linear systems for each theta point
!l    If i>itl, combine equation for i and ii=iy-i+1, assuming
!l    perfect reflection at turning point, i.e. f(iyh)=f(iyh+1)
!.......................................................................

      ilslen=l_upper(i)-l_lower(i)+1
      if (sbdry == "periodic" .and. l_upper(i) /= ls) &
        ilslen=2*ilslen-1
      icombin=1
      if (sbdry == "periodic" .and. i > itl_(1) .and. numindx == 2 &
        .and. laddbnd == 0) icombin=2

      do j=2,jx

        do iic=1,2,icombin

!.......................................................................
!l    2.3.3.1 Arrange matrix according to band matrix solver used
!     Uses the fact that the matrix is tri-diagonal
!.......................................................................

          do jcolumn=1,iband
            do l=1,ilslen
              ijmat=(l-1)*iband+jcolumn
              zmat(ijmat)=bndmats(j,l,jcolumn,iic)
            end do
          end do

!     When combining eqs. for i and ii, one assumes that iband=5 with
!     only three non-zero element per row, at jcolumn=1, 3 and 5

          if (icombin == 2) then
!     rhs:
            ilento=2*ilslen-2
            rhspar(ilslen-1,j,1)=rhspar(ilslen-1,j,1)+ &
              rhspar(ilslen-1,j,2)
            rhspar(ilslen,j,1)=rhspar(ilslen,j,1)+rhspar(ilslen,j,2)
            do l=ilslen+1,ilento-2,2
              rhspar(l,j,1)=rhspar(ilento-l,j,2)
              rhspar(l+1,j,1)=rhspar(ilento-l+1,j,2)
            end do
            rhspar(ilento,j,1)=rhspar(1,j,2)
!     matrix:
!     point ilslen-1 (i.e. l_upper(i)):
            ijdiag=(ilslen-2)*iband+3
            zmat(ijdiag)=zmat(ijdiag)+bndmats(j,ilslen-1,3,2)
            zmat(ijdiag+2)=bndmats(j,ilslen-1,1,2)
!     point ilslen (i.e. ls+2-l_upper(i)):
            ijdiag=(ilslen-1)*iband+3
            zmat(ijdiag)=zmat(ijdiag)+bndmats(j,ilslen,3,2)
            zmat(ijdiag+2)=bndmats(j,ilslen,1,2)
!     points ilslen-2 to 2:
            do jcolumn=1,iband,2
              ijeff=(ilslen-2)*iband+(iband-jcolumn+1)
              do l=ilslen-3,2,-2
                ijeff=ijeff+2*iband
                zmat(ijeff)=bndmats(j,l,jcolumn,2)
                zmat(ijeff+iband)=bndmats(j,l+1,jcolumn,2)
              end do
            end do
!     new total number of unknown
            ilslen=2*ilslen-2
!     correct point l=3 (i.e. l=ls):
            ijdiag=(ilslen-2)*iband+3
            zmat(ijdiag+1)=zmat(ijdiag+2)
            zmat(ijdiag+2)=0.0
!     correct point l=2:
            ijdiag=(ilslen-3)*iband+3
            zmat(ijdiag+2)=bndmats(j,2,2,2)
!     point l=1:
            ijdiag=(ilslen-1)*iband+3
            zmat(ijdiag-2)=bndmats(j,1,4,2)
            zmat(ijdiag-1)=bndmats(j,1,5,2)
            zmat(ijdiag  )=bndmats(j,1,3,2)
          endif ! icombin .eq. 2

          call dcopy(ilslen*iband,zmat,1,zmat2,1)
          call dcopy(ilslen,rhspar(1,j,iic),1,zxdumy2,1)

!.......................................................................
!l    2.3.3.2 Call solver
!.......................................................................

          do l=ilslen+1,ilslen+iright
            rhspar(l,j,iic)=0.0
          end do
          zerr=1.0e-08
          call nonsym(zmat,zxdumy,rhspar(1,j,iic),ilslen,ileft &
            ,iright,zerr,icond)
          if (icond /= 0) call warn('wptramu','bad condition of the matrix in nonsym', '(icond='// &
            txt(icond)//')')

!%OS  check solution
!YuP[2021-03-08] Something is wrong here: l-ileft-1+jcol gets to -1
! but 1st dimension in rhspar starts with 0.  Commenting this part
          zdiff=0.0
          do l=1,ilslen
            zzzl=0.0
            do jcol=1,iband
            !when ileft=2 (for sbdry="periodic") , jcol=1.
            !It seems this version (two lines below) is only valid
            !when sbdry.ne."periodic" (in which case ileft=1)
            end do
            zdiff=zdiff + abs((zxdumy2(l)-zzzl)/zxdumy2(l))
          end do
          zdiff=zdiff/(1.*ilslen)

!     redistribute solution for ii points onto rhspar(.,j,2) and redefine ilslen
          if (icombin == 2) then
            ilslen=ilslen/2+1
            do l=ilslen-1,ilento-2,2
              rhspar(ilento-l,j,2)=rhspar(l,j,1)
              rhspar(ilento-l+1,j,2)=rhspar(l+1,j,1)
            end do
            rhspar(1,j,2)=rhspar(ilento,j,1)
          endif

        end do
      end do

!.......................................................................
!l    2.3.4 Copy solution onto fnp1
!.......................................................................

      do l=1,ilslen
        ileff=lsprtob(l)
        iieff=iymxper(ileff)+1-i
        do j=2,jx
          fnp1(i,j,k,ileff)=rhspar(l,j,1)
          fnp1(iieff,j,k,ileff)=rhspar(l,j,2)
        end do
      end do

!     end of loop over theta
    end do

!     end of loop over general species
  end do

  if (sbdry == "periodic") then
    call dcopy(iyjx2*ngen,fnp1(0,0,1,1),1,fnp1(0,0,1,ls+1),1)
    call dcopy(iyjx2*ngen,fnp1(0,0,1,ls),1,fnp1(0,0,1,0),1)
  else
    call dcopy(iyjx2*ngen,fnp1(0,0,1,1),1,fnp1(0,0,1,0),1)
    call dcopy(iyjx2*ngen,fnp1(0,0,1,ls),1,fnp1(0,0,1,ls+1),1)
  endif

!.......................................................................
!l    3. Check the solution
!.......................................................................
  if (scheck == "enabled") call wpcheck

!.......................................................................
!l    4. Redefine fnp1 to be unique at v=0
!.......................................................................

  if (nonadi /= 3) then

    do k=1,ngen
      do l=1,ls
        zs=0.
        zt=0.
        do i=1,iymxper(l)
          zs=zs+cynt2(i,l)
          zt=zt+cynt2(i,l)*fnp1(i,1,k,l)
        end do
        do i=1,iymxper(l)
          fnp1(i,1,k,l)=zt/zs
        end do
      end do

      if (sbdry == "periodic") then
        call dcopy(iyp1+1,fnp1(0,1,k,1),1,fnp1(0,1,k,ls+1),1)
        call dcopy(iyp1+1,fnp1(0,1,k,ls),1,fnp1(0,1,k,0),1)
      else
        call dcopy(iyp1+1,fnp1(0,1,k,1),1,fnp1(0,1,k,0),1)
        call dcopy(iyp1+1,fnp1(0,1,k,ls),1,fnp1(0,1,k,ls+1),1)
      endif

    end do

  endif

  return
end subroutine wptramu

end module wptramu_mod
