module sourcee_mod
  use bcast_mod, only: bcast
  use sounorm_mod, only: sounorm
  use sourc0_mod, only: sourc0
  use sourcef_mod, only: sourcef
  use sourceko_mod, only: sourceko
  use sourcpwr_mod, only: sourcpwr
  implicit none
  private
  public :: sourcee

contains

subroutine sourcee
  use const_m
  use input_m
  use equil_m, only: zmax
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use mpi_m
  use source_m
  integer :: k, m

!..................................................................
!     Subroutine sourcee is the controlling routine for the
!     analytic  SOURCE routines, all of which begin with "sou".
!     This is a facile model, it simply computes a source
!     profile (usually Gaussian in nature) with a specified
!     current. A more sophisticated model for ions utilizes NFREYA, the
!     Monte Carlo Beam deposition code. These are the "fr" routines with
!     frmod="enabled"
!     The "sou" routines are independent of the "fr" routines and vice-
!     versa.
!     Also, calls Knock On source modules, if specified.
!..................................................................


!..................................................................
!     return if source is not to be recomputed this time step
!..................................................................

  if (nsou == 1 .or. n == 0) then
    continue
  elseif (mod(n,nsou) == 1 .and. n /= 1) then
    continue
  else
    return
  endif

!..................................................................
!     Return if the number of sources per species (nso) = 0
!..................................................................

  if (nso == 0) then
    return
  endif

!..................................................................
!     Initialization...
!..................................................................

  if (n == 0 .and. l_ == lmdpln_) then !---------------------------
     !YuP[2022-02-11] added l_.eq.lmdpln_
     !because now sourcee is called for every l_,
     !which in case of CQLP is l_=1:lz,
     !and the initialization should only be done
     !once, i.e., at l_=lmdpln_=1 point.
     !Note that subr.sounorm has internal l=1,lz loop.

!..................................................................
!     Compute constants used to determine Gaussian source profiles.
!     If soucoord="cart" specify cartesian species parameters,
!     and if soucoord="polar" specify polar parameters.
!     If soucoord="disabled", no gaussian sources.
!..................................................................

    if (soucoord /= "disabled") then
      !YuP[2022] This part should revised if we add l=1:lz index
      !into input arrays.
      do k=1,ngen
        do m=1,nso
          if (soucoord == "cart") then
            sxllm1(k,m,lr_)=sign(one,sellm1(k,m))* &
              sqrt(abs(sellm1(k,m))/fions(k))
            sxllm2(k,m,lr_)=sellm2(k,m)/fions(k)
            sxppm1(k,m,lr_)=sqrt(seppm1(k,m)/fions(k))
            sxppm2(k,m,lr_)=seppm2(k,m)/fions(k)
          else
            xem1(k,m,lr_)=sqrt(sem1(k,m)/fions(k))
            xem2(k,m,lr_)=sem2(k,m)/fions(k)
            cosm1(k,m,lr_)=cos(sthm1(k,m)*pi/180.)
            cosm2(k,m,lr_)=scm2(k,m)
            !Note: fions(k) is enorm, when k=kiong
            if (lserial) write(*,*)'sourcee: sem1',sem1(k,m)
            if (lserial) write(*,*)'sourcee: xem1,xem2,cosm1,cosm2', &
              xem1(k,m,lr_),xem2(k,m,lr_),cosm1(k,m,lr_),cosm2(k,m,lr_)
          endif
          zm1(k,m,lr_)=zmax(lr_)*szm1(k,m)
          zm2(k,m,lr_)=(zmax(lr_)*szm2(k,m))**2
          if (lserial) write(*,'(a,1p4e12.5)')'sourcee: zm1,zm2,z(lz),zmax=', &
            zm1(k,m,lr_),zm2(k,m,lr_),z(lz,lr_),zmax(lr_)
        end do
      end do
    endif  ! On soucoord

!..................................................................
!     sounor(k,m,l,lr_) will contain normalization constants
!     after the call to sounorm
!..................................................................

    call bcast(sounor(1,1,1,lr_),one,lz*ngen*nso) !YuP[2021-04] nsoa-->nso
    if (soucoord /= "disabled") then
    !------------
      call sounorm ! at n=0 only. Get sounorm(k,m,l,lr_) for every l=1:lz
      !------------
      do k=1,ngen
        do m=1,nso
          if (nonso(k,m) == 1) nonso(k,m)=0
        end do
      end do
    endif  ! On soucoord
  endif  ! On n.eq.0 -------------------------------------------

!     The source is only stored by the MPI rank which has surface l_.
!     own_diag gives xlncur, sorpw_nbi, ... to the other ranks.
  if (.not.lown_) return

  if ((ampfmod == "disabled") .or. &
      (ampfmod == "enabled" .and. it_ampf == 1) ) then !YuP[2020-01]
    !YuP[2020-01] That is, when ampfmod.eq."enabled",
    !initialize the two arrays below only at 1st iteration,
    !and then reuse them at higher iterations, i.e., it_ampf>1.
    !Note: there is if(ampfmod.eq."enabled" .and. it_ampf.gt.1)return
    !clause in sourceko.f90.
    !So, if we don't use a corresponding clause here,
    !then at it_ampf>1 the arrays source(), xlncur(1,l_)
    !will be set to 0.0 but not computed in sourceko.f90.
!..................................................................
!     Initialize the source profile to zero.
!..................................................................
    call bcast(source(0,0,1,l_),zero,iyjx2*ngen) ![2022-02-11]
!..................................................................
!     xlncur will contain the source current (/cm**2/sec).
!     In general asor*zmaxpsi(lr_)=xlncur  (asor in units particles/cc)
!..................................................................
    call bcast(xlncur(1,l_),zero,ngen) !YuP[2022-02-11] now l_ (was lr_)
  endif  !YuP[2020-01]

!..................................................................
!     Determine Gaussian+knock-on  source(i,j,k,l_) array
!..................................................................

  call sourcef

  call sourceko

!..................................................................
!     define source profile uniquely at x=0.
!..................................................................

  call sourc0

!..................................................................
!     Compute the source power.
!..................................................................
  do k=1,ngen
    if (lserial) write(*,*)'sourcee: l_,max(source)=',l_,maxval(source(:,:,k,l_))
    call sourcpwr(k) ! From source() array [may include NBI or KO]
  enddo
  return
end subroutine sourcee

end module sourcee_mod
