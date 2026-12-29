module sigv5d_mod
  use bcast_mod, only: bcast
  use cfpleg_mod, only: cfplegm
  use sigmax_mod, only: sigmax
  implicit none
  private
  public :: sigv5d

contains

subroutine sigv5d
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use dist_m
  use equil_m
  use mpi_m
  use sigma_m
  use work_m
  use param_m, only: dp
  integer :: i, iq, iq1, iq2, iqk(4), k, kk, knumb, l, l1, mm, mmx1, ns, nsp
  integer :: isp(2,4)    ! species a and b of each reaction, 0 if there is none
  integer :: msp(ntotal), mlast(ntotal)
  real(dp) :: flklk(4), sums(4), w(lz)
!
!.......................................................................
!     Called for each flux surface.
!     This routine computes fusion reaction rate (n1*n2*sigma-v-bar),
!     for various combinations of species with density n1 and n2,
!     as specified by input variable isigmas(1:6).
!     written by m.g. mccoy, modified for CQL3D (bobH, 941102)
!
!     isigsgv1=0, reaction rate for general species colliding with self
!                 or other distribution.
!              =1, reaction rate for Max. distn. at same temp and
!                  density as the general species, colliding with self
!                  and other  distributions.
!.......................................................................

!BH110330:  Might want to do this calculation with the number of
!BH110330:  Legendre poly expansion different from mx, similar
!BH110330:  to SXR case.

  real(dp), allocatable :: flm(:,:,:),aw(:,:),b(:,:)

  !YuP[06-2016] Moved outside of if[] below.
  !Both arrays should be initialized to 0.
  call bcast(sigf(1,lr_),zero,4)
  call bcast(sigm(1,lr_),zero,4)

  if (isigsgv1 == 0) then
    mmx1=mmsv
  else
    mmx1=0
  endif

!     Species "a" and "b" of each reaction: the general species, if there
!     is one, or else the Maxwellian. iqk: index of the reaction in csv.
  iq=0
  iqk=0
  isp=0
  msp=0
  nsp=0
  do knumb=1,4
    if (isigmas(knumb) == 0) cycle
    iq=iq+1
    iqk(knumb)=iq
    do i=1,2
      isp(i,knumb)=igenrl(i,knumb)
      if (isp(i,knumb) == 0) isp(i,knumb)=imaxwln(i,knumb)
    enddo
    if (knumb >= 3) isp(2,knumb)=isp(1,knumb)
    if (isp(1,knumb) == 0 .or. isp(2,knumb) == 0) then
      isp(:,knumb)=0     !-> next reaction type
      cycle
    endif
    do i=1,2
      k=isp(i,knumb)
      if (msp(k) == 0) then
        nsp=nsp+1
        msp(k)=nsp
      endif
    enddo
!     Factor to account for like-like collisions (BobH:950307)
    flklk(knumb)=1.0
    if (knumb == 3 .or. knumb == 4) flklk(knumb)=0.5
  enddo

!BH120314: Removed isigsvg2 option, since no sensible use for it.
!BH120314: Also, maxwln distributions added below for temp1 had
!BH120314: different density normalization:
!BH120314: Distributions now normalized int*d^3x{f}=reden.
!BH120314:

!     Legendre coefficients of the distribution of each species k, for all
!     points l along the field line: flm(j,(l-1)*(mlast(k)+1)+l1+1,msp(k)).
!     A Maxwellian has only l1=0. !SF[2026-12-28] Once for each species
!     (was: again for each reaction)
  allocate(flm(jx,lz*(mmx1+1),nsp),aw(jx,lz),b(jx,lz))
  do k=1,ntotal
    if (msp(k) == 0) cycle
    if (k > ngen .or. isigsgv1 /= 0) then
      mlast(k)=0
      call bcast(temp3(0,0),zero,iyjx2)
      call sigmax(k) ! Maxwellian with density and energy of k in temp3
      call cfplegm(temp3,0,0,1,1,lz,flm(1,1,msp(k)))
    else
      mlast(k)=mmx1
      call cfplegm(f(0,0,k,l_),0,mmx1,1,1,lz,flm(1,1,msp(k)))
    endif
  enddo

!     Flux surface (i.e. volume) averages:
  do l=1,lz
    w(l)=dz(l,lr_)/bbpsi(l,lr_)/zmaxpsi(lr_)
  enddo

!     Reaction rate (n_a*n_b*<sigma*v>) for reaction knumb: sum over
!     velocities jv1,jv2, points l along the field line and Legendre
!     index l1 of
!       w(l)*feta(jv1,l)*csv(jv1,jv2;l1)*fetb(jv2,l),
!     where feta,fetb are the Legendre coefficients of distributions a,b.
!     Units: [reactions/sec/cm^3]
!     (f in cql3d is normalized to the density. It was not in cql, the
!     1D in radius, pre-cql3d radial code.)
!     Reactions 3 and 4 have the same a and b, and are done together.
  do knumb=1,3
    iq1=iqk(knumb)
    iq2=iq1
    if (knumb == 3 .and. isigmas(4) /= 0) then
      iq2=iqk(4)
      if (isigmas(3) == 0) iq1=iq2
      isp(:,3)=isp(:,4)
    endif
    k=isp(1,knumb)
    kk=isp(2,knumb)
    if (k == 0) cycle     ! no such reaction
    sums=zero
    do l1=0,min(mlast(k),mlast(kk))
      mm=mlast(k)+1
      ns=msp(k)
      do l=1,lz
        aw(:,l)=w(l)*flm(:,(l-1)*mm+l1+1,ns)
      enddo
      mm=mlast(kk)+1
      ns=msp(kk)
      do l=1,lz
        b(:,l)=flm(:,(l-1)*mm+l1+1,ns)
      enddo
      call sigsum(aw,b,k == kk,l1,iq1,iq2,sums)
    enddo ! l1 (Legendre pol. order)
    do k=knumb,4
      if (k > knumb .and. knumb < 3) exit
      if (isigmas(k) == 0) cycle
      if (isigsgv1 == 0) then
        sigf(k,lr_)=sums(iqk(k))*flklk(k)
      else
        sigm(k,lr_)=sums(iqk(k))*flklk(k)
      endif
    enddo
  end do ! reaction type

!     Watts/cm**3
  fuspwrm(1,lr_)=sigm(1,lr_)*17.6*1.602e-13
  fuspwrv(1,lr_)=sigf(1,lr_)*17.6*1.602e-13
  fuspwrm(2,lr_)=sigm(2,lr_)*18.3*1.602e-13
  fuspwrv(2,lr_)=sigf(2,lr_)*18.3*1.602e-13
  fuspwrm(3,lr_)=sigm(3,lr_)*4.03*1.602e-13
  fuspwrv(3,lr_)=sigf(3,lr_)*4.03*1.602e-13
  fuspwrm(4,lr_)=sigm(4,lr_)*3.27*1.602e-13
  fuspwrv(4,lr_)=sigf(4,lr_)*3.27*1.602e-13
!     17.6, etc : Energies of fusion products [MeV]

  if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
    if (lserial) write(*,'(a,i5,4e12.3)') &
      'sigv5d: lr_, fuspwrv(1:4,lr_)',lr_,fuspwrv(1:4,lr_)
  endif

!     BH120315:
!     Fusion reaction rates <sigma*v> are defined such that
!     the total volumetric rate (reactions /(sec*cm**3) is
!     n_i*n_j*/(1+delta_ij)<sigma*v>.  The Dirac delta accounts
!     for double counting of the reactions, in the case of like-like
!     collisions.  See Bosch and Hale, NF, p. 611-631 (1992),
!     Eqns. 10-11.  The Direc delta is the flklk factor, above.
!     The sigf above are related to <sigma*v> by
!     <sigma*v>=(1+delta_ij)*fuspwrv/(n_i*n_j*Rx_en_per_part*1.602e-13)
!     (to be compared with Table VIII, p. 625 of Bosch and Hale.)
!     That is, <sigma*v>=sigf(,)*(1+delta_ij)/(n_i*n_j).

  return
end subroutine sigv5d

subroutine sigsum(aw,b,lsame,l1,iq1,iq2,sums)
!.......................................................................
!     Add sum(jv1,jv2,l) aw(jv1,l)*csv(jv1,jv2)*b(jv2,l) to sums(iq), for
!     reactions iq1 to iq2. lsame: a and b are the same species.
!     csv is symmetric in jv1,jv2 and has the elements jv2<=jv1, so what
!     is needed is p+transpose(p), p=sum(l) aw(:,l)*b(:,l), for jv2<=jv1.
!     It is done for nb values of jv1 at a time, which fit into the cache.
!     Terms with only one of jv1,jv2 at v=0 are not used.
!     !SF[2026-12-28]
!.......................................................................
  use const_m
  use input_m
  use sigma_m
  use param_m, only: dp
  logical :: lsame
  integer :: l1, iq1, iq2
  real(dp) :: aw(jx,lz), b(jx,lz), sums(4)
  integer, parameter :: nb=120
  integer :: i0, iq, j0, j1, jv1, jv2, n
  real(dp) :: fac, s
  real(dp), allocatable :: p(:,:)

  allocate(p(jx,nb))
  fac=one
  if (lsame) fac=two     ! p is symmetric
  do j0=1,jx,nb
    j1=min(j0+nb-1,jx)
    n=j1-j0+1
    call dgemm('N','T',j1,n,lz,one,aw,jx,b(j0,1),jx,zero,p,jx)
    if (.not.lsame) &
      call dgemm('N','T',j1,n,lz,one,b,jx,aw(j0,1),jx,one,p,jx)
    do iq=iq1,iq2
      do jv1=j0,j1
        i0=iind(jv1)
        s=zero
        !$omp simd reduction(+:s)
        do jv2=2,jv1-1
          s=s+csv(i0+jv2,l1,iq)*p(jv2,jv1-j0+1)
        enddo
        s=s+half*csv(i0+jv1,l1,iq)*p(jv1,jv1-j0+1)
        sums(iq)=sums(iq)+fac*s
      enddo
    enddo
  enddo
end subroutine sigsum

end module sigv5d_mod
