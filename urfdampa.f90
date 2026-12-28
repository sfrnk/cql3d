!
!
subroutine urfdampa(krf)
  implicit integer (i-n), real*8 (a-h,o-z)

!..................................................................
!     This routine computes the collisional or additional linear
!     damping, depending on iurfcoll and iurfl, for all
!     ray elements on all rays for UNIT power delpwr.
!     It only needs to be done once.
!..................................................................

  include 'param.h'
  include 'comm.h'

  character*8 ifirst
  save ifirst,nray0
  data ifirst/"first"/
  data nray0 /1/


!..................................................................
!     Loop over rays
!..................................................................

  do iray=nray0,nray(krf)

!..................................................................
!     Loop of ray elements
!..................................................................

    do is=1,nrayelt(iray,krf)

!..................................................................
!     Determine the length of the ray element, slngth
!..................................................................

      slngth=0.0
      if (is == 1) then
        slngth=ws(1,iray,krf)
      elseif (is < nrayelt(iray,krf)) then
        slngth=0.5*(ws(is+1,iray,krf)-ws(is-1,iray,krf))
      elseif (is == nrayelt(iray,krf)) then
        slngth=0.5*(ws(is,iray,krf)-ws(is-1,iray,krf))
      endif

!.......................................................................
!     Damping due to collisional absorption of the wave:
!.......................................................................

      if (iurfcoll(krfn(krf)) == "enabled")  then
        urfpwrc(is,iray,krf)=1.d0-exp(-salphac(is,iray,krf)*slngth)
      endif

!.......................................................................
!     damping due to additional linear absorption (e.g., ions)
!     passed from rayop file:
!.......................................................................

      if (iurfl(krfn(krf)) /= "disabled") then !"enabled" or "split"
        urfpwrl(is,iray,krf)=1.d0-exp(-salphal(is,iray,krf)*slngth)
      endif

    end do
  end do
  iray=1

110 continue

  return
end
