module wptrafx_mod
  use bcast_mod, only: bcast
  use error_m, only: run_error, txt, warn
  use wpbdry_mod, only: wpbdry
  use wpcheck_mod, only: wpcheck
  implicit none
  private
  public :: wptrafx

contains

subroutine wptrafx ! for meshy="fixed_y" (constant pitch-mesh)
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
  integer :: i, iband, icond, ijmat, ileff, ileft, ilend, ilslen, ilsrow, ilstart, &
    imshft1, imshft2, ipshft1, ipshft2, iright, isdiag, ism1, isp1, ivelmid, j, &
    jcolumn, k, l, ll
  real(dp) :: dithta, fpithta, zerr, zim1p2, zip1p2, zs, zt, ztra1, ztra2, ztrders, &
    ztrdert
!..............................................................
!     Time advancement for parallel transport.
!     Assumes constant total number of y mesh points vs. l: iy_(l)=cst
!..............................................................

  integer, parameter :: lmatsa = (lsa+1)*nbanda
  real(dp) :: zmat(lmatsa),zxdumy(lsa+1)
  real(dp) :: zmat2(lmatsa),zxdumy2(lsa+1)

  include 'wpadvnc.h'
  dithta(i,j,l)=0.5-0.5*(1/(i+1))+0.5*(1/(iy_(l)+1-i))
  fpithta(i,j,k,l)=fnhalf(i+1,j,k,l)*(1.-dithta(i,j,l)) + &
    fnhalf(i  ,j,k,l)*dithta(i,j,l)
!.......................................................................

  do l=1,lrors
    if (iy_(l) /= iy_(1)) call run_error('wptrafx','needs the same number of pitch angles at all l')
  end do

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
!     When sign(cos(theta)) is irrelevant, ip... parameters are used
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
  ilstart=2
  ilend=ls
  imshft2=0
  imshft1=-1
  if (numindx == 2) then
    ipshft2=(numixts+1)/2
    ipshft1=(numixts-1)/2
    imshft2=-(numixts-1)/2
    imshft1=-(numixts+1)/2
    ilstart=1
    ilend=ls
  else if (numindx == 3) then
    ipshft2=+1
    ipshft1=0
    ilstart=1
    ilend=ls-1
    imshft2=+1
    imshft1=0
  else if (numindx == 4) then
    ipshft2=+1
    ipshft1=-1
    ilstart=2
    ilend=ls-1
    imshft2=+1
    imshft1=-1
  endif
  if (sbdry == "periodic") then
    ilstart=1
    ilend=ls
  endif
  zip1p2=ipshft1+ipshft2
  zim1p2=imshft1+imshft2

!.......................................................................
!l    2. Construct the matrix. The equations are solved at a given species k
!     and momentum j, but "simultaneously" for all pitch-angle i. This
!     way, one can have longer inner loops over i than over l, as in
!     general iy > ls. The index i was chosen instead of j, because
!     most of the (i,j) arrays have i as first index.
!.......................................................................

!.......................................................................
!l    2.1 Initialize f_n+1/2
!.......................................................................

  call dcopy(iyjx2*ngen*lrors,f(0,0,1,1),1,fnhalf(0,0,1,1),1)
  if (sbdry == "periodic") then
    call dcopy(iyjx2*ngen,fnhalf(0,0,1,1),1,fnhalf(0,0,1,ls+1),1)
    call dcopy(iyjx2*ngen,fnhalf(0,0,1,ls),1,fnhalf(0,0,1,0),1)
    call dcopy(iyjx2*ngen,velsou(0,0,1,1),1,velsou(0,0,1,ls+1),1)
    call dcopy(iyjx2*ngen,velsou(0,0,1,ls),1,velsou(0,0,1,0),1)
  else
    call dcopy(iyjx2*ngen,fnhalf(0,0,1,1),1,fnhalf(0,0,1,0),1)
    call dcopy(iyjx2*ngen,fnhalf(0,0,1,ls),1,fnhalf(0,0,1,ls+1),1)
    call dcopy(iyjx2*ngen,velsou(0,0,1,1),1,velsou(0,0,1,0),1)
    call dcopy(iyjx2*ngen,velsou(0,0,1,ls),1,velsou(0,0,1,ls+1),1)
  endif

!.......................................................................
!l    2.1.2 Might need value of fnhalf at l=l+1/2. Node value still in f
!     (Already the case if mod(nummods,10)>4, as 2-D momentum eq.
!     solved at l+1/2)
!.......................................................................

  if (mod(nummods,10) <= 4 .and. numindx /= 4) then
    do k=1,ngen
      do j=1,jx
        do l=1,ls
          do i=1,iy_(min(ls,l+1))
            fnhalf(i,j,k,l)=0.5*(fnhalf(i,j,k,l)+fnhalf(i,j,k,l+1))
          end do
        end do
      end do
    end do
    if (sbdry == "periodic") then
      call dcopy(iyjx2*ngen,fnhalf(0,0,1,1),1,fnhalf(0,0,1,ls+1) &
        ,1)
      call dcopy(iyjx2*ngen,fnhalf(0,0,1,ls),1,fnhalf(0,0,1,0),1)
    else
      call dcopy(iyjx2*ngen,fnhalf(0,0,1,1),1,fnhalf(0,0,1,0),1)
      call dcopy(iyjx2*ngen,fnhalf(0,0,1,ls),1,fnhalf(0,0,1,ls+1) &
        ,1)
    endif
  endif
  ivelmid=1
  if (mod(nummods,10) <= 4) ivelmid=0

!.......................................................................
!l    2.2 Loop over general species k
!.......................................................................

  do k=1,ngen

!     j=1 => zeroth order eq. to be solved, assuming velsou(j=1)=0
!     => f_n+1(j=1)=f_n+1/2(j=1)
    do ll=0,ls+1
      call bcast(fnp1(0,1,k,ll),f(1,1,k,ll),iyp1+1)
    end do

!.......................................................................
!l    2.3 Loop over momentum j=2,jx
!.......................................................................

    do j=2,jx

      ztra1=vnorm*x(j)
      ztra2=0.5/dtreff

!.......................................................................
!l    2.3.1 Construct matrices at each theta y(i)
!.......................................................................

      do l=ilstart,ilend

!.......................................................................
!l    2.3.1.1 Determine matrix row and band index for f_s-1, f_s and f_s+1
!.......................................................................
        ism1=1
        isdiag=ileft+1
        isp1=iband
        ilsrow=lsbtopr(l)
        if (sbdry == "periodic" .and. (l <= 2.or. l > ls/2)) then
          if (l == 1) then
            ism1=iband
            isp1=iband-1
          else if (l == 2) then
            ism1=ileft
          else if (l == ilend/2+1) then
            isp1=ileft
          else if (l == ilend/2+2) then
            ism1=isdiag+1
            isp1=1
          else
            ism1=iband
            isp1=1
          endif
        endif

!.......................................................................
!l    2.3.1.2 Construct matrix in case of cst y mesh: iy_(l)=cst, all l
!.......................................................................

        if (numindx == 2 .and. l == (ipshft2*ls-ipshft1) .and. &
          sbdry /= "periodic") go to 23120

!     cos(theta)>0 schemes
        ztrders=ztra1/(ipshft2*dszp5(l)-ipshft1*dszm5(l))
        ztrdert=ztra2*dfloat(ipshft2-ipshft1)
        do i=1,iyh_(l)
          bndmats(i,ilsrow,ism1,1)= &
            dfloat(ipshft1)*(coss(i,l)*ztrders+zip1p2*ztrdert)
          bndmats(i,ilsrow,isdiag,1)=ztrdert-zip1p2*coss(i,l) &
            *ztrders
          bndmats(i,ilsrow,isp1,1)= &
            dfloat(ipshft2)*(coss(i,l)*ztrders+zip1p2*ztrdert)
          rhspar(ilsrow,i,1)=cvmgt( &
            wprhsmd(i,j,k,l+ipshft1*(1-ipshft2)) &
            ,wprhs  (i,j,k,l+ipshft1*(1-ipshft2)) &
            ,ivelmid == 1 .or. (ipshft1+ipshft2) == 0)
        end do

        if (numindx /= 2 .and. l == (imshft2*ls-imshft1) .and. &
          sbdry /= "periodic") cycle

!     cos(theta)<0 schemes
23120   continue
        ztrders=ztra1/(imshft2*dszp5(l)-imshft1*dszm5(l))
        ztrdert=ztra2*dfloat(imshft2-imshft1)
        do i=iyh_(l)+1,iy_(l)
          bndmats(i,ilsrow,ism1,1)= &
            dfloat(imshft1)*(coss(i,l)*ztrders+zim1p2*ztrdert)
          bndmats(i,ilsrow,isdiag,1)=ztrdert-zim1p2*coss(i,l) &
            *ztrders
          bndmats(i,ilsrow,isp1,1)= &
            dfloat(imshft2)*(coss(i,l)*ztrders+zim1p2*ztrdert)
          rhspar(ilsrow,i,1)=cvmgt( &
            wprhsmd(i,j,k,l+imshft1*(1-imshft2)) &
            ,wprhs(i,j,k,l+imshft1*(1-imshft2)) &
            ,ivelmid == 1 .or. (imshft1+imshft2) == 0)
        end do

!.......................................................................
!     end of construction of matrix

      end do

!.......................................................................
!l    2.3.2 Apply the boundary conditions
!.......................................................................

      call wpbdry(j,k,ileft,iright,1)

!.......................................................................
!l    2.3.3 Solve the linear systems for each theta point
!.......................................................................

      do i=1,iymax

        ilslen=ls

!.......................................................................
!l    2.3.3.1 Arrange matrix according to band matrix solver used
!     Use the fact that the matrix is tri-diagonal
!.......................................................................

        do jcolumn=1,iband
          do l=1,ilslen
            ijmat=(l-1)*iband+jcolumn
            zmat(ijmat)=bndmats(i,l,jcolumn,1)
          end do
        end do

        call dcopy(ilslen*iband,zmat,1,zmat2,1)
        call dcopy(ilslen,rhspar(1,i,1),1,zxdumy2,1)

!%OScdir$novector

!.......................................................................
!l    2.3.3.2 Call solver
!.......................................................................

        do l=ilslen+1,ilslen+iright
          rhspar(l,i,1)=0.0
        end do
        zerr=1.0e-08
        call nonsym(zmat,zxdumy,rhspar(1,i,1),ilslen,ileft,iright &
          ,zerr,icond)
        if (icond /= 0) call warn('wptrafx','bad condition of the matrix in nonsym', '(icond='// &
          txt(icond)//')')

!%OScdir$novector

      end do

!.......................................................................
!l    2.3.4 Copy solution onto fnp1
!.......................................................................

      do l=1,ilslen
        ileff=lsbtopr(l)
        do i=1,iy_(l)
          fnp1(i,j,k,l)=rhspar(ileff,i,1)
        end do
      end do

!     end of loop over momentum
    end do

!     end of loop over general species
  end do

  call dcopy(iyjx2*ngen,fnp1(0,0,1,1),1,fnp1(0,0,1,ls+1),1)
  call dcopy(iyjx2*ngen,fnp1(0,0,1,ls),1,fnp1(0,0,1,0),1)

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
        do i=1,iy_(l)
          zs=zs+cynt2(i,l)
          zt=zt+cynt2(i,l)*fnp1(i,1,k,l)
        end do
        do i=1,iy_(l)
          fnp1(i,1,k,l)=zt/zs
        end do
      end do

      if (sbdry == "periodic") then
!     Assumes ilspts=ls, i.e. solution at 0 and ls+1 not yet calculated
        call dcopy(iyp1+1,fnp1(0,1,k,1),1,fnp1(0,1,k,ls+1),1)
        call dcopy(iyp1+1,fnp1(0,1,k,ls),1,fnp1(0,1,k,0),1)
      endif

    end do

  endif

  return
end subroutine wptrafx

end module wptrafx_mod
