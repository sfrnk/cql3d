module urfsetup_mod
  use bcast_mod, only: bcast, ibcast
  use error_m, only: open_old
  use netcdfrf_mod, only: netcdfrf
  use urfalloc_mod, only: urfalloc
  use urfread__mod, only: urfread_i
  implicit none
  private
  public :: urfsetup

contains

subroutine urfsetup
  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use mpi_m
  use urf_m
  integer :: i, iray, j, krf, l

!..................................................................
!     This routine sets up arrays unique to urf module
!..................................................................

!..................................................................
!     Return if urfmod.ne."enabled"
!..................................................................

  if (urfmod /= "enabled") return

!...................................................................
!     mrf, the number of wave types, and mrfn, the number of modes (sum of the
!     harmonics of all types), are set by urfinitl.
!...................................................................

  if (lr_ == lrindx(lrz) .and. l_ == lrors) then

!-YuP 101122: This part is added to read data on number of rays---------
! It repeats part of urfread.
! If netcdf file is read, use netcdf(kopt,krf) with kopt=3 and then =4.
! kopt=3 is to only read the values of nray(krf),nharm(krf),freqcy(krf).
! kopt=4 is to read nrayelt(iray,krf).
! Other data cannot be read because arrays are not allocated yet.
1   format(2i5,1pe16.9)

    if (lroot) then
      do krf=1,mrf
        if (rfread == "netcdf") then
          call netcdfrf(3,krf)
        else
          call open_old(23,trim(rffile(krf)),'urfsetup')
          read(23,1) nray(krf),nharm(krf),freqcy(krf)
          close(unit=23)
        endif
      enddo

! Now the values of nray(krf),nharm(krf),freqcy(krf) are known.
! Check the largest nray(krf) and set nrayn=max(nray(1:mrf))
! nrayn will be used to allocate arrays, mostly in urfalloc.
      nrayn=1
      do krf=1,mrf
        nrayn= max(nrayn,nray(krf))
        write(*,'(a,2i9,e12.4)')'URFSETUP: nray(krf),nharm(krf),freqcy', &
          nray(krf),nharm(krf),freqcy(krf)
      enddo
      write(*,*)'URFSETUP: nrayn===',nrayn
    endif

    call mpi_share_n(nrayn,0)
    call mpi_share_i(nray,nmodsa,0)
    call mpi_share_i(nharm,nmodsa,0)
    call mpi_share_r(freqcy,nmodsa,0)
    call mpi_share_r(omega,nmodsa,0)
    call mpi_sync

!---> Allocation of arrays with (nrayn,mrfn) size
!---> is moved here from urfalloc.
!---> They will be needed to read the value of nrayelt(nrayn,mrfn)
    allocate(nrayelt(nrayn,mrfn))
    call ibcast(nrayelt,0,SIZE(nrayelt))
    allocate(jslofas(nrayn,mrfn))
    call ibcast(jslofas,0,SIZE(jslofas))
    allocate(nurefls(nrayn,mrfn))
    call ibcast(nurefls,0,SIZE(nurefls))
    allocate(keiks(nrayn,mrfn))
    call ibcast(keiks,0,SIZE(keiks))
    allocate(jpes(nrayn,mrfn))
    call ibcast(jpes,0,SIZE(jpes))
    allocate(jpis(nrayn,mrfn))
    call ibcast(jpis,0,SIZE(jpis))
    allocate(istarts(nrayn,mrfn))
    call ibcast(istarts,0,SIZE(istarts))
    allocate(iprmt5(nrayn,mrfn))
    call ibcast(iprmt5,0,SIZE(iprmt5))
    allocate(jhlfs(nrayn,mrfn))
    call ibcast(jhlfs,0,SIZE(jhlfs))
    allocate(sxxrt(nrayn,mrfn))
    call bcast(sxxrt,zero,SIZE(sxxrt))
    allocate(skpsi(nrayn,mrfn))
    call bcast(skpsi,zero,SIZE(skpsi))
    allocate(skth(nrayn,mrfn))
    call bcast(skth,zero,SIZE(skth))
    allocate(skphi(nrayn,mrfn))
    call bcast(skphi,zero,SIZE(skphi))
    allocate(lrayelt(nrayn,mrfn))
    call ibcast(lrayelt,0,SIZE(lrayelt))
    allocate(delpwr0(nrayn,mrfn))
    call bcast(delpwr0,zero,SIZE(delpwr0))
    allocate(nrayelt0(nrayn,mrfn))
    call ibcast(nrayelt0,0,SIZE(nrayelt0))

    if (lroot) then
!---> Read rays data file again to get nrayelt(1:nrayn,1:mrfn)
      do krf=1,mrf
        if (rfread == "netcdf") then
          call netcdfrf(4,krf)
        else
          call open_old(23,trim(rffile(krf)),'urfsetup')
          call urfread_i(krf,23)
          close(unit=23)
        endif
      enddo

! Now the values of nrayelt(iray,krf) are also known.
! Check the largest nrayelt(:,:) and set nrayelts=max(nrayelt(:,:))
! nrayelts will be used to allocate arrays, mostly in urfalloc.
      nrayelts=1
      do krf=1,mrf
        do iray=1,nray(krf)
          nrayelts= max(nrayelts,nrayelt(iray,krf))
          write(*,'(a,3i9)')'URFSETUP: iray,krf,nrayelt(iray,krf)=', &
                                       iray,krf,nrayelt(iray,krf)
        enddo
      enddo
      write(*,*)'URFSETUP: nrayelts===',nrayelts
    endif

    call mpi_share_n(nrayelts,0)
    call mpi_share_i(nrayelt,nrayn*mrfn,0)
    call mpi_sync

!..................................................................
!     Allocate arrays
!..................................................................
!       ibytes=8/machinea, a parameter.   machinea=2 works with
!       present 32- and 64-bit machines, with 32-bit intergers.
    jjx=((jx-1)/ibytes)*ibytes+ibytes

    call urfalloc
    call mpi_sync

    do j=1,jx
      sx(j)=x(j)/gamma(j)
      xmdx(j)=xmidpt(j)**2
    end do

  endif !   if (lr_.eq.lrindx(lrz) .and. l_.eq.lrors) then

!..................................................................
!     "l" refers to poloidal position z(l,lr_)
!     lr_ is the flux surface label.
!..................................................................

  do l=1,lz
    cosmz(iy,l,lr_)=-cosz(iy,l,lr_)
    do i=1,iy-1
      cosmz(i,l,lr_)=-.5*(cosz(i+1,l,lr_)+cosz(i,l,lr_))
    end do
  end do
  return
end subroutine urfsetup

end module urfsetup_mod
