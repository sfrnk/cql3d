module coefstup_mod
  use bcast_mod, only: bcast
  use coefefad_mod, only: coefefad
  use coefegad_mod, only: coefegad
  use coeffpad_mod, only: coeffpad
  use coefload_mod, only: coefload
  use coefrfad_mod, only: coefrfad
  use coefsyad_mod, only: coefsyad
  implicit none
  private
  public :: coefstup

contains

subroutine coefstup(k)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use solver_m
  use source_m
  use work_m
  use param_m, only: dp
  integer :: k
  integer :: ifag, iperiod, is
  real(dp) :: tim1, timedf, timeon, timespn, xrf
  save

!..................................................................
!     This routine stores all the relevant coefficients into the
!     proper arrays for time advancement
!..................................................................

  call bcast(da,zero,iyjxp1)
  call bcast(db,zero,iyjxp1)
  call bcast(dc,zero,iyjxp1)
  call bcast(dd,zero,iyp1jx)
  call bcast(de,zero,iyp1jx)
  call bcast(df,zero,iyp1jx)
  call bcast(dbb,zero,iyjxp1)
  call bcast(dff,zero,iyp1jx)

!..................................................................
!     particle source
!..................................................................
  ifag=0
  do is=1,nso
    if (n >= nonso(k,is) .and. n < noffso(k,is)) then
      ifag=1
    endif
  end do
  if (ifag == 0) then
    call bcast(so,zero,iyjx2)
  else
    if (l_ == lmdpln_) then !after[2022-02-11]
      call dcopy(iyjx2,source(0,0,k,l_),1,so,1) !after[2022-02-11]
       !For CQLP, source is set at l_=1 only
    else
      so=0.d0
    endif
    !for CQL3D, source() is copied to so() at every l_=lr_,
    !for CQLP, source() is copied to so() only at l_=lmdpln_=1
    !  (1st point along field line), and set to 0.0 at other l_
  endif
  xrf=0.

!..................................................................
!     rf coefficients
!..................................................................

  if (vlhplse /= "disabled" .and. (vlhmod == "enabled".or. &
    vlfmod == "enabled")) then
    if (vlhplse == "tauee") then
      timespn=tauee(lr_)*(vlhpon+vlhpoff)
      timeon=tauee(lr_)*vlhpon
    else
      timespn=vlhpon+vlhpoff
      timeon=vlhpon
    endif
    iperiod=timet/timespn
    tim1=iperiod*timespn
    timedf=timet-tim1
    if (timedf <= timeon) then
      call coefrfad(k,xrf)
    endif
  else if (n >= nonrf(k) .and. n < noffrf(k)) then
    call coefrfad(k,xrf)
  endif

!..................................................................
!     parallel electric field
!..................................................................

  if (elecfld(lr_) /= 0. .and.(nonel <= n) .and.(noffel > n))then
    call coefefad(k)
  endif

!..................................................................
!     Add in the krook operator loss term..
!..................................................................

  call coefload(k)

!..................................................................
!     Add in phenomenological energy loss operator
!..................................................................

  call coefegad(k)

!..................................................................
!     Add in collisional coefficients
!..................................................................

  call coeffpad(k)

!..................................................................
!     add in synchrotron radiation losses
!..................................................................

  call coefsyad(k)

!.......................................................................
!     Add contribution of theta operator due to (mu*grad_parallel B) force
!.......................................................................

  call bcast(cthta,zero,iymax*jx) !YuP[2021-03-11] iy-->iymax

  return
end subroutine coefstup

end module coefstup_mod
