module wpelecf_mod
  use bsl_mod, only: bsl
  use bsu_mod, only: bsu
  implicit none
  private
  public :: wpelecf

contains

subroutine wpelecf(kopt)
  use param_m
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use cqlp_m
  use dist_m
  use fpcoef_m
  use source_m
  use trans_m
  use work_m
  use mpi_m
  integer :: kopt
  integer :: i, ik, j, k, l
  real(dp) :: ghelec, zdacofm, zdacofp, zdaij, zdaijm1, zddcof, zddij, zddim1j, &
    zdepar, zel0cof, zsumrho, ztra1, ztra2

!..............................................................
!     Computes the parallel component of the poloidal electric field due
!     to charge density along the magnetic field line, assuming toroidal
!     symmetry. The analytical solution of the Poisson equation is:
!     (with E_parallel = E_pol * B_pol/B)
!     E_parallel(s) * B(S)/B_pol(s)**2 = [E_par*B/B_pol**2](s=s_0)
!     + 4*pi* int[s_0,s] (ds'*rho(s')/B(s'))
!     where rho(s')=sum over k of q_k*reden(k,l_) is the local charge density.
!
!     kopt =  1: just compute the new E_parallel
!     2: as kopt=1 and adjust the source term velsou accordingly
!     11: same as 1, but assumes reden is already updated (to f)
!     12: same as 2, but assumes reden is already updated (to f)

!     This routine assumes that f is the updated distribution function
!..............................................................

  real(dp) :: z4pirho(lsa)

  include 'advnce.h'
  ghelec(i,j)=qz(j)*(zdaij*fpj(i,j)-zdaijm1*fpj(i,j-1)) + &
    ry(i,j)*(zddij*fpi(i,j)-zddim1j*fpi(i-1,j))
!.......................................................................

  if (n < nonelpr .or. n > noffelpr) return

!.......................................................................
!l    1. Computes the charge density.
!.......................................................................

  do l=1,ls
    z4pirho(l) = 0.0
  end do

!.......................................................................
!l    1.1 Integrate over distribution function if needed
!.......................................................................

  if (kopt <= 10) then
    do k=1,ngen
      ztra1=charge*bnumb(k)*4.*pi
      do j=1,jx
        ztra2=ztra1*cint2(j)
        do l=1,ls
          do i=1,iy_(l)
            z4pirho(l)=z4pirho(l)+ztra2*f(i,j,k,l)*cynt2(i,l)
          end do
        end do
      end do
    end do
  endif

!.......................................................................
!     1.2 Add other species, whose density is already updated
!     nkconro(i) gives the species indices which contribute to the charge
!     density.
!.......................................................................

  do ik=1,ntotal
    k=nkconro(ik)
    if (k == 0) go to 121
    if (k <= ngen .and. kopt <= 10) cycle
    ztra1=bnumb(k)*charge*4.*pi
    do l=1,ls
      z4pirho(l)=z4pirho(l)+ztra1*denpar(k,lsindx(l))
    end do
  end do
121 continue

!.......................................................................
!l    2. Compute the new parallel component of the electric field
!.......................................................................

  call dcopy(ls+2,elparnw(0),1,elparol(0),1)
  zsumrho=0.d0
  elparnw(1)=elpar0
  zel0cof=elparnw(1)/psipols(1)**2
  do l=2,ls
    zsumrho=zsumrho+0.5*dszm5(l)*(z4pirho(l-1)/psis(l-1)+ &
      z4pirho(l)  /psis(l))
    elparnw(l)=psipols(l)**2/psis(l)*(zel0cof+zsumrho)
    if (lserial) write(*,*)'wpelec: l, elparnw(l)=', l,elparnw(l)
  end do

  if (sbdry == "periodic") then
    elparnw(0)=elparnw(ls)
    elparnw(ls+1)=elparnw(1)
  else
    elparnw(0)=0.0
    elparnw(ls+1)=0.0
  endif

  return

!.......................................................................
!l    3. Adjust velsou according to the new value of E_parallel. This
!     is needed if E_parallel is recomputed at half time-steps, in
!     between the velocity split and the spatial split.
!.......................................................................

  do k=1,ngen
    ztra1=bnumb(k)*charge/fmass(k)/vnorm
    do l=1,ls
      zdepar=ztra1*(elparnw(l)-elparol(l))*0.25
      do j=1,jx
        zdacofp=-zdepar*(x(j)+x(j+1-1/(jx+1-j)))**2
        zdacofm=-zdepar*(x(j-1+1/j)+x(j))**2
        zddcof=zdepar*x(j)**2
!DIR$ NOVECTOR
        do i=1,iy_(l)
          zdaij=zdacofp*coss(i,l)
          zdaijm1=zdacofm*coss(i,l)
          zddij=zddcof*(sinn(i,l)+sinn(i+1-1/(iy_(l)+1-i),l))**2
          zddim1j=zddcof*(sinn(i-1+1/i,l)+sinn(i,l))**2
          velsou(i,j,k,l)=velsou(i,j,k,l)+ghelec(i,j)
        end do
      end do
    end do
  end do

  return
end subroutine wpelecf

end module wpelecf_mod
