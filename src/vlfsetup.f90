module vlfsetup_mod
  use bcast_mod, only: bcast
  use error_m, only: run_error, txt
  use vlfalloc_mod, only: vlfalloc
  implicit none
  private
  public :: vlfsetup

contains

subroutine vlfsetup
  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use urf_m
  use mpi_m
  integer :: i, j, k, kk, krf, l, ncalc, nhabs, nharmx
  real(dp) :: arg, bvalmin, deps, vlfpol_inrange, wcemin, xkp

!..................................................................
!     This routine sets up arrays for vlf urf modules
!..................................................................

!...................................................................
!     mrf is the number of RF modes  being calculated.
!     nharms(1:mrf)) is the number of cyclotron harmonics calculated,
!     starting at nharm1.
!     Both nharms().gt.1 and mrf.gt.1 are now permitted by  the
!     storage scheme [BH, 060314].
!...................................................................

  real(dp), pointer :: besl(:)
  ! Now it's a local working array

  mrf=vlfmodes   !i.e., number of wave types

  if (mrf > nmodsa) call run_error('vlfsetup','vlfmodes='//txt(mrf)//' is larger than nmodsa='// &
    txt(nmodsa)//' (param_m.f90)')

  deps=1.e-10
  do k=1,mrf
    nharms(k)=vlfharms(k)+deps
    nharm1(k)=vlfharm1(k)+deps
  enddo

!     mrfn is the number of wave "modes", that is, the sum over
!     wave types of the number of harmonics for each wave type
  mrfn=0
  do k=1,mrf
    if (nharms(k) == 0) then
      mrfn=mrfn+1
    else
      mrfn=mrfn+nharms(k)
    endif
  enddo

  if (mrfn > nmodsa) then
    call run_error('vlfsetup','too many modes and harmonics: '//txt(mrfn)//', nmodsa='// &
      txt(nmodsa)//' in param_m.f90')
  endif

!.......................................................................
!
!     Set up table krfn(1:mrfn) pointing to wave type index.
!     Set up table irfn(1:mrf) pointing to the wave mode index of
!       the lowest harmonic for each wave type.
!     Set up nharm(1:mrfn).
!     NOTE:  Cannot set these rrays earlier in code because
!            nharm is possibly read above from ray data files,
!            giving value for nharm1.
!
!.......................................................................

  k=0
  do krf=1,mrf
    do kk=1,nharms(krf)
      k=k+1
      krfn(k)=krf
      if (kk == 1) irfn(krf)=k
      nharm(k)=nharm1(krf)+(kk-1)
    enddo
  enddo

  if (lserial) write(*,*)
  if (lserial) write(*,*)'vlfsetup: mrf = ',mrf
  if (lserial) write(*,*)'vlfsetup: mrfn = ',mrfn
  if (lserial) write(*,*)'vlfsetup: irfn = ',irfn
  if (lserial) write(*,*)'vlfsetup: krfn = ',krfn
  if (lserial) write(*,*)'vlfsetup: nharm1 = ',nharm1
  if (lserial) write(*,*)'vlfsetup: nharms = ',nharms
  if (lserial) write(*,*)'vlfsetup: nharm = ',nharm

!     Duplicate ray data in sets nharms(krf) long using the first ray data
!     for each ray type krf, if there is more than one harmonic:
!     Need to do this duplication in reverse order, k=mrfn,1,-1
!     in order not to overwrite data initially stored as krf=1,mrf.

  do k=mrfn,1,-1
    freqcy(k)=vlffreq(krfn(k))
    omega(k)=twopi*vlffreq(krfn(k))
    vlfnperp(k)=vlfnperp(krfn(k))
    vlfnp(k)=vlfnp(krfn(k))
    vlfdnp(k)=vlfdnp(krfn(k))
    vlfddnp(k)=vlfddnp(krfn(k))
    vlfeplus(k)=vlfeplus(krfn(k))
    vlfemin(k)=vlfemin(krfn(k))
    vlfpol(k)=vlfpol(krfn(k))*pi/180.
    vlfdpol(k)=vlfdpol(krfn(k))*pi/180.
    vlfddpol(k)=vlfddpol(krfn(k))*pi/180.
    vlfdnorm(k)=vlfdnorm(krfn(k))
  enddo

  if (lserial) write(*,*)'vlfsetup: vlfdnorm(k),k=1,mrfn ', &
                      (vlfdnorm(k),k=1,mrfn)

  vlfpol_inrange=0.d0
  !YuP[03-2016] Scan all poloidal angles along flux surface:
  ! if vlfpol is outside of range of all pol(), print warning.
  !Note: in a mirror machine the range of pol() is limited,
  !      usually less than [-90;+90] degrees.
  ! In a tokamak (closed surfaces), it is [0;180] or [0;360] degrees
  ! depending on eqsym value.
  do k=1,mrfn
    do l=1,lz
      if( abs(pol(l,lr_)-vlfpol(k)) < 0.5*vlfdpol(k) )then
        ! ok, this pol() is near vlfpol, within the +/- vlfdpol/2 range
        vlfpol_inrange=1.0 ! value is changed
      endif
    enddo
  enddo
  if(vlfpol_inrange == 0.d0)then
    ! the above condition was not met for any vlfpol(k)
    call run_error('vlfsetup','no vlfpol is between the poloidal angles of the mesh, '// &
      txt([pol(1,lrz),pol(lz,lrz)])//' rad')
  endif

!..................................................................
!     Allocate arrays
!..................................................................
  jjx=((jx-1)/ibytes)*ibytes+ibytes

  call vlfalloc

  do j=1,jx
    sx(j)=x(j)/gamma(j)
  end do

!..................................................................
!     "l" refers to poloidal position z(l,lr_)
!     lr_ is the flux surface label.
!..................................................................

  do l=1,lz
    do i=1,iyh
      cosmz(i,l,lr_)=-.5*(cosz(i+1,l,lr_)+cosz(i,l,lr_))
      cosmz(iy+1-i,l,lr_)=-cosmz(i,l,lr_)
    end do
    cosmz(iy,l,lr_)=-cosz(iy,l,lr_)

  end do

!..................................................................
!     Fill in bessel function table.
!..................................................................
  nharmx = 1
  do k=1,mrfn
    nharmx=MAX(nharmx,abs(nharm(k)))
  enddo
  if (lserial) write(*,*)'vlfsetup:  Before allocate'
  allocate(besl(nharmx+2)) !-YuP->added
  call bcast(besl,0.0,SIZE(besl))     !-YuP->added
  if (.not.allocated(jbm1)) allocate(jbm1(nbssltbl,mrfn)) !-YuP-> modified to real
  call bcast(jbm1,0.0,SIZE(jbm1))          !-YuP-> modified to real
  if (.not.allocated(jb0)) allocate(jb0(nbssltbl,mrfn))  !-YuP-> modified to real
  call bcast(jb0,0.0,SIZE(jbm1))           !-YuP-> modified to real
  if (.not.allocated(jbp1)) allocate(jbp1(nbssltbl,mrfn)) !-YuP-> modified to real
  call bcast(jbp1,0.0,SIZE(jbm1))          !-YuP-> modified to real
  if (lserial) write(*,*)'vlfsetup:  After allocate'
!..................................................................
!     Loop over excitation modes
!..................................................................

  do k=1,mrfn

!..................................................................
!     Find maximum k-perp, accounting for aspect ratio
!..................................................................

    xkp=vlfnperp(k)*freqcy(k)*twopi/clight*solrz(1,lr_)/ &
          solrz(lz,lr_)

!..................................................................
!     Guess at minimum cyclotron frequency - leave bpol out of estimate
!     this will decrease guess.
!..................................................................

    bvalmin=fpsi(lrindx(lrors))/solr(lorbit(lr_),lr_)
    !YuP[03-2016] But in a mirror machine, Btor=0 (fpsi=0).
    bvalmin=bmidplne(lr_) !YuP[03-2016]

    wcemin=abs(bnumb(1))*charge*bvalmin/(fmass(1)*clight)

!..................................................................
!     Maximum argument in table will be argmax - give it a 40% boost
!..................................................................

    argmax=xkp*vnorm/wcemin*1.4
    if (lserial) write(*,'(a,3i6,2e12.3)')'vlfsetup: n,lr_,krf,bvalmin,argmax=', &
      n,lr_,k,bvalmin,argmax
    bsslstp(k)=argmax/(nbssltbl-1)
    arg=0.
    nhabs=abs(nharm(k)) !SF[2026-12-27] for nharm<0
    do i=1,nbssltbl
      call zzbeslri(arg,nhabs+2,0,besl,ncalc)
      if (ncalc /= nhabs+2) call run_error('vlfsetup','cannot calculate the Bessel functions '// &
        'for the argument '//txt(arg))
      if(nharm(k) == 0)  then
        jbm1(i,k)=-besl(2)
        jb0(i,k)=besl(1)
        jbp1(i,k)=besl(2)
      elseif (nharm(k) > 0)  then
        jbm1(i,k)=besl(nharm(k))
        jb0(i,k)=besl(nharm(k)+1)
        jbp1(i,k)=besl(nharm(k)+2)
      else !SF[2026-12-27] Added nharm<0: J_(-n)=(-1)**n * J_n
        jbm1(i,k)=(-1)**(nhabs+1)*besl(nhabs+2)
        jb0(i,k)=(-1)**nhabs*besl(nhabs+1)
        jbp1(i,k)=(-1)**(nhabs-1)*besl(nhabs)
      endif
      arg=arg+bsslstp(k)
    end do
    argmax=arg-bsslstp(k)

  end do ! k=1,mrfn

  return
end subroutine vlfsetup

end module vlfsetup_mod
