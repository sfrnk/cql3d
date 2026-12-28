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
  use surf_m
  use dist_m
  use equil_m
  use mpi_m
  use sigma_m
  use work_m
  use param_m, only: dp
  integer :: i, iq, j, jv1, jv2, k, kk, knumb, l, l1, mmx1
  real(dp) :: bn1, bn2, flklk, sum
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

  real(dp), allocatable :: fla(:,:),flb(:,:),cfb(:,:),cfull(:,:), &
    suml(:)

  !YuP[06-2016] Moved outside of if[] below.
  !Both arrays should be initialized to 0.
  call bcast(sigf(1,lr_),zero,4)
  call bcast(sigm(1,lr_),zero,4)

  if (isigsgv1 == 0) then
    mmx1=mmsv
  else
    mmx1=0
  endif

  allocate(fla(jx,lz),flb(jx,lz),cfb(jx,lz),cfull(jx,jx),suml(lz))

!     Loop over nuclear reactions
  iq=0

  do knumb=1,4
    if (isigmas(knumb) == 0) cycle
    iq=iq+1
!     Species 1 (i.e., "a"):
    kk=igenrl(1,knumb)
    k=imaxwln(1,knumb)
    if(k == 0 .and. kk == 0) cycle !-> next reaction type

!BH120314: Removed isigsvg2 option, since no sensible use for it.
!BH120314: Also, maxwln distributions added below for temp1 had
!BH120314: different density normalization:
!BH120314: Distributions now normalized int*d^3x{f}=reden.
!BH120314:
!BH120314:c     Put a background Maxwellian in temp1 with energy of k,

    call bcast(temp3(0,0),zero,iyjx2)
    if (kk == 0) then  !No species 'a' general distrn.  Use maxwl.
      bn1=reden(k,lr_)
      call sigmax(k) !gives Maxwl species "a" in temp3
    else  !i.e., kk.ne.0
      bn1=reden(kk,lr_)
      if (isigsgv1 == 0) then
        do j=0,jx+1
          do i=0,iy+1
            temp3(i,j)=f(i,j,kk,l_)
          enddo
        enddo
      else
!           Generate Maxwellian in temp3 with energy and density of kk:
        call sigmax(kk)
      endif
    endif
    do j=0,jx+1
      do i=0,iy+1
        temp1(i,j)=temp3(i,j)
      enddo
    enddo

    if (knumb < 3) then  !That is, different species interacting.
                            !Reactant "b" different than "a".
!       Species 2, (i.e., "b"):
      kk=igenrl(2,knumb)
      k=imaxwln(2,knumb)
      if(k == 0 .and. kk == 0) cycle !-> next reaction type

      call bcast(temp3(0,0),zero,iyjx2)
      if (kk == 0) then
        bn2=reden(k,lr_)
        call sigmax(k)      !Maxwl in temp3
      else                   !i.e., kk.ne.0
        bn2=reden(kk,lr_)
        if (isigsgv1 == 0) then
          do j=0,jx+1
            do i=0,iy+1
              temp3(i,j)=f(i,j,kk,l_)
            enddo
          enddo
        else
!              Generate Maxwln in temp3 with energy and density of kk:
          call sigmax(kk)
        endif
      endif
      do j=0,jx+1
        do i=0,iy+1
          temp2(i,j)=temp3(i,j)
        enddo
      enddo

    else   !knumb=3 or 4

      bn2=bn1
      do j=0,jx+1
        do i=0,iy+1
          temp2(i,j)=temp1(i,j)
        enddo
      enddo

    endif

!     Factor to account for like-like collisions (BobH:950307)
    if (knumb == 3 .or. knumb == 4) then
      flklk=0.5
    else
      flklk=1.0
    endif

!     Reaction rate at each position l along field line, summed over
!     Legendre index l1 and over velocities jv1,jv2:
!       sum(l)= sum[feta(jv1,l)*csv(jv1,jv2;l1)*fetb(jv2,l)],
!     where feta,fetb are Legendre coefficients of distributions a,b.
!     csv is symmetric in jv1,jv2, and is stored for jv1.ge.jv2.
!     !SF[2026-12-27] Done as matrix products; before, with loops over
!     jv1,jv2 for each l,l1.
    suml=zero
    do l1=0,mmx1
      call cfplegm(temp1,l1,l1,1,1,lz,fla)
      if (knumb >= 3) then
        flb=fla
      else
        call cfplegm(temp2,l1,l1,1,1,lz,flb)
      endif
      do jv1=1,jx
        do jv2=1,jv1
          cfull(jv2,jv1)=csv(iind(jv1)+jv2,l1,iq)
          cfull(jv1,jv2)=cfull(jv2,jv1)
        enddo
      enddo
      do jv1=2,jx  !Terms with only one of jv1,jv2 at v=0 are not used
        cfull(1,jv1)=zero
        cfull(jv1,1)=zero
      enddo
      call dgemm('N','N',jx,lz,jx,one,cfull,jx,flb,jx,zero,cfb,jx)
      do l=1,lz
        do jv1=1,jx
          suml(l)=suml(l)+fla(jv1,l)*cfb(jv1,l)
        enddo
      enddo
    enddo ! l1 (Legendre pol. order)

    do l=1,lz
      sum=suml(l)

!     sum=sum*bn1*bn2   (Normalization of f in cql3d changed from cql).
!     cql is the 1D in radius, pre-cql3d radial code.

      sum=sum*flklk ! Reaction rate (n_a*n_b*<sigma*v>)
           ! summed over Legendre indices and dual-j indices;
           ! Units: [reactions/sec/cm^3]
           ! This value (sum) is for a given surface (lr_),
           ! given pol.angle (l),
           ! and given reaction type (knumb).

      if (isigsgv1 == 0) then
        !Flux surface (i.e. volume) averages:
        sigf(knumb,lr_)=sigf(knumb,lr_) &
          +sum*dz(l,lr_)/bbpsi(l,lr_)/zmaxpsi(lr_)
      else
        !Flux surface (i.e. volume) averages:
        sigm(knumb,lr_)=sigm(knumb,lr_) &
          +sum*dz(l,lr_)/bbpsi(l,lr_)/zmaxpsi(lr_)
      endif

    end do ! lz

  end do ! knumb=1,4 reaction type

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

end module sigv5d_mod
