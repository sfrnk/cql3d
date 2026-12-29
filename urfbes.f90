module urfbes_mod
  use aminmx_mod, only: aminmx
  use bcast_mod, only: bcast
  use error_m, only: run_error, txt
  implicit none
  private
  public :: urfbes

contains

subroutine urfbes
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use urf_m
  use mpi_m
  use param_m, only: dp
  integer :: i, iray, is, k, kmax, kmin, krf, ncalc, nhabs, nharmx
  real(dp) :: arg, bvalmin, em, emax, emin, wcemin, xkp
  save

!..................................................................
!     Routine computes three Bessel tables, J_nharm-1,J_nharm, and
!     J_nharm+1. Space is allocated. Once tables are created, subsequent
!     calls check to see if the maximum argument has increased beyond
!     table limits. If so, table is augmented.
!..................................................................

  real(dp), pointer :: besl(:)
  ! Now it's a local working array

  nharmx = 1
  do krf=1,mrfn
    nharmx=MAX(nharmx,abs(nharm(krf)))
  enddo
  if (lserial) write(*,*)'urfbes:  Before allocation, nharmx=',nharmx
  allocate(besl(nharmx+2)) !-YuP->added
  call bcast(besl,0.0,SIZE(besl))     !-YuP->added
  if (.not.allocated(jbm1)) allocate(jbm1(nbssltbl,mrfn)) !-YuP->added
  call bcast(jbm1,0.0,SIZE(jbm1))          !-YuP->added
  if (.not.allocated(jb0)) allocate(jb0(nbssltbl,mrfn))  !-YuP->added
  call bcast(jb0,0.0,SIZE(jbm1))           !-YuP->added
  if (.not.allocated(jbp1)) allocate(jbp1(nbssltbl,mrfn)) !-YuP->added
  call bcast(jbp1,0.0,SIZE(jbm1))          !-YuP->added
  if (lserial) write(*,*)'urfbes:  After allocation'

!..................................................................
!     Loop over excitation modes
!..................................................................

  do krf=1,mrfn

!..................................................................
!     Find maximum k-perp
!..................................................................

    call aminmx(wnper(1,1,krf),1,nrayelts*nrayn,1,emin,emax, &
          kmin,kmax)
    em=emax
    if (abs(emin) > emax) em=abs(emin)
    xkp=em*freqcy(krf)*twopi/clight

!..................................................................
!     Guess at minimum cyclotron frequency - leave bpol out of estimate
!     this will decrease guess.
!..................................................................

!**bh970620  Using ray data to get bvalmin:
!**bh970620  (This was necessary, to avoid neg. tor. B problem with
!**bh970620   the RFP).

    bvalmin=ep100
    do iray=1,nray(krf)
      do is=1,nrayelt(iray,krf)
        bvalmin=min(bvalmin,abs(sbtot(is,iray,krf)))
      enddo
    enddo
!       k is species to which this krf mode is to be applied:
    k=nrfspecies(krfn(krf))
    wcemin=abs(bnumb(k))*charge*bvalmin/(fmass(k)*clight)

!..................................................................
!     Maximum argument in table will be argmax - give it a 40% boost
!..................................................................

    argmax=xkp*vnorm/wcemin*1.4
    if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
      if (lserial) write(*,*)'urfbes: argmax,nharm(krf),bvalmin = ', &
                         argmax,nharm(krf),bvalmin
    endif
    bsslstp(krf)=argmax/(nbssltbl-1)
    arg=0.
    nhabs=abs(nharm(krf)) !SF[2026-12-27] for nharm<0
    do i=1,nbssltbl
      call zzbeslri(arg,nhabs+2,0,besl,ncalc)
!BH150620: Having problem with bessel calc.
!BH150620: Try letting simple accuracy loss get by ok
!BH150620:
      if (ncalc /= nhabs+2) then
        if (lserial) write(*,*)'zzbeslri accuracy loss: arg,nhabs+2,ncalc=' &
             ,arg,nhabs+2,ncalc
        if (ncalc < 0) then
          call run_error('urfbes','cannot calculate the Bessel functions for the argument '// &
            txt(arg))
        endif
      endif
      if(nharm(krf) == 0)  then
        jbm1(i,krf)=-besl(2)
        jb0(i,krf)=besl(1)
        jbp1(i,krf)=besl(2)
      elseif (nharm(krf) > 0)  then
        jbm1(i,krf)=besl(nharm(krf))
        jb0(i,krf)=besl(nharm(krf)+1)
        jbp1(i,krf)=besl(nharm(krf)+2)
      else !SF[2026-12-27] Added nharm<0: J_(-n)=(-1)**n * J_n
        jbm1(i,krf)=(-1)**(nhabs+1)*besl(nhabs+2)
        jb0(i,krf)=(-1)**nhabs*besl(nhabs+1)
        jbp1(i,krf)=(-1)**(nhabs-1)*besl(nhabs)
      endif
      arg=arg+bsslstp(krf)
    end do
    argmax=arg-bsslstp(krf)

  end do ! krf=1,mrfn

  if (lserial) write(*,*)'End urfbes'

  return
end subroutine urfbes

end module urfbes_mod
