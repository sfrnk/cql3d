module losscone_mod
  use lossorbm_mod, only: lossorbm
  implicit none
  private
  public :: losscone

contains

subroutine losscone
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use equil_m
  use source_m
  use param_m, only: dp
  integer :: i, j, jj, k
  real(dp) :: bmod0edge, bthr0avg, bthr0edge, dbmod00, dbmod01, delb_deltarho, drpconz0, &
    drpconz1, epar, eper, gampar, gamper, gyrorad, omcnst, r_loss, rpconz_max, v2, x_loss, xmul
  save

!..................................................................
!     This routine computes the location of the loss orbits and puts
!     the information into gone(i,j,k,indxlr_).
!     [Subroutine called from ainitial. indxlr_ is set by tdnflxs(ll)
!      in a loop ll=lrors,1,-1 in tdinitl.]
!     Several loss models are available and are invoked by setting
!     lossmode(k) to the chosen "string" in the input:
!     "snk0"= orbits whose energy is less than esink
!     are lost from the system with characteristic time equal to
!     the bounce time.
!     "snk0accl"=same as "snk0" except the loss mechanism is acceler-
!     ated by factor xsinkm (input).
!     "electron" forces a loss cone for general species electrons
!     for perpendicular energies greater that eperc and parallel
!     energies greater than eparc.
!     "mirrorcc"=potential square well model for tandem mirror central
!     cell calculations; orbits passing through a potential jump
!     at the throat of magnitude ephicc(kev) are lost.
!     "mirrsnk"=combination of mirrorcc and snk0.
!     "simplban"=
!     The array gone is utilized in subroutine coefload, which
!     determines suitable Krook operator loss times, depending on the
!     local value of gone.
!..................................................................

  do k=1,ngen  !Loops down to end of the subroutine

     !YuP[09-10-2014] do not initialize gone array here.
     ! it was already done in ainalloc.
    xmul=1.

    !===========================================================
    if (lossmode(k) == "snk0" .or. lossmode(k) == "snk0accl" .or. &
         lossmode(k) == "mirrsnk") then
      if (lossmode(k) == "snk0accl") xmul=xsinkm
      if (esink > em90) then
        xsink=sqrt(esink/fions(k))
!               xsink as specified in namelist
      endif

!..................................................................
!     Find the first mesh point x "outside" the sink hole.
!..................................................................

      do j=2,jx
        if (x(j) >= xsink) go to 20
      end do
      j=jx
20    continue
      do jj=1,j
        do i=1,iy
          gone(i,jj,k,indxlr_)=-xmul
        end do
      end do

!..................................................................
!     Electron losses defined by eparc and eperc
!..................................................................

    elseif (lossmode(k) == "electron" .and. k == kelecg) then

      v2=vnorm*vnorm/(clight*clight)
      do i=1,iy
        do j=1,jx
          gampar=sqrt(1.+(coss(i,l_)*x(j))**2*v2)
          gamper=sqrt(1.+(sinn(i,l_)*x(j))**2*v2)
          epar=(gampar-1.)*restmkev !YuP[01-2011] was 512.
          eper=(gamper-1.)*restmkev !YuP[01-2011] was 512.
          if(epar > eparc(k,lr_).or.eper > eperc(k,lr_)) then
            gone(i,j,k,indxlr_)=-1.
          else
            gone(i,j,k,indxlr_)=0.
          endif
        end do
      end do

!.......................................................................
!     Simple Banana + Gyro-Orbit loss model:
!     -trapped particle bananas plus gyro-orbit width (circ plasma)
!     -greater than dist to plasma edge are lost.
!     -Circulating particles with gyro-orbit width greater than
!      distance to the edge of the plasma are lost.
!     Banana width uses poloidal magnetic field which is an average
!     of Bpol at each radius and of the edge Bpol.
!     bthr0 is at outer midplane.  Might be that bth ---at thetapol
!       =pi/2--- would be more appropriate.  Might want to check this
!       by orbit integrations.  (BobH, 011125).
!.......................................................................

    elseif (     lossmode(k) == "simplban" &
            .or. lossmode(k) == "simplbn1" &
           .or. lossmode(k) == "simplbn2") then

!         Project to (Last Closed Flux Surface)*simpbfac from flux
!         surface radii tabulated on the rya() mesh
      rpconz_max=rpconz(lrzmax)+(simpbfac-rya(lrzmax))* &
                 (rpconz(lrzmax)-rpconz(lrzmax-1))/ &
                 (rya(lrzmax)-rya(lrzmax-1))
      bthr0edge=abs(bthr0(lrzmax)+(simpbfac-rya(lrzmax))* &
                 (bthr0(lrzmax)-bthr0(lrzmax-1))/ &
                 (rya(lrzmax)-rya(lrzmax-1)))
      bmod0edge=abs(bmod0(lrzmax)+(simpbfac-rya(lrzmax))* &
                 (bmod0(lrzmax)-bmod0(lrzmax-1))/ &
                 (rya(lrzmax)-rya(lrzmax-1)))
      bthr0avg=0.5*(abs(bthr0(lr_))+bthr0edge)
      x_loss=abs(bnumb(k)*charge) &
           *(rpconz_max-rpconz(lr_))/(fmass(k)*vnorm*clight)
      r_loss=rpconz_max-rpconz(lr_)
      omcnst=abs(bnumb(k)*charge)/(fmass(k)*vnorm*clight)

!BH160403: Rethinking gyro-orbit loss.  Should evaluate bmag0 at outside
!BH160403: of banana orbit.  Banana is centered on lr_ flux surface.
!BH160403: Linearly interpolate for bmod0 at outside of the the banana.

      drpconz0=(rpconz(2)-rpconz(1))/(rya(2)-rya(1))
      drpconz1=(rpconz(lrzmax)-rpconz(lrzmax-1))/ &
               (rya(lrzmax)-rya(lrzmax-1))
      dbmod00=(bmod0(2)-bmod0(1))/(rya(2)-rya(1))
      dbmod01=(bmod0(lrzmax)-bmod0(lrzmax-1))/ &
               (rya(lrzmax)-rya(lrzmax-1))
      do i=1,iy
        do j=3,jx    !was j=1,jx ! YuP
           ! YuP[7-22-2014] skip j=1:2 (do not apply a loss cone)
           !Sometimes a loss cone at v~0 gives unstable solution
           !and issues for boundary condition at v=0.
           !Other than that, the effect from skipping j=1:2
           !is very small - difference in ~6th digit.
          if (i > itl .and. i < itu) then  !ZOW trapped particles

!BH160529 There are problems with application of NB for these models.
!BH160529 Need to first have NB birth points shifted inwards to their
!BH160529 BA radius, if they are going to be scraped off at a banana width.
!BH160529 First, compare delb with deltaRZ calc, which we will subsequently
!BH160529 implement for scrapeoff.
!BH160529 Calc orbit shift with deltarho, to be consistent with calc
!BH160529 of NB birth points (with ndeltarho='freya')
!BH160529 Note: cql3d-FOW convention for deltarho shift.
!BH170708 Note: deltarho calc in subroutine deltar enabled for ngen=1 at this time.
!BH170708       See email YuP: 2017-01-04 12:27
          ! BH: We take the abs() for deltarho, since the orbit
          !     shift is from BA radial flux surface, and outside
          !     scrapeoff will occur on first or second part of
          !     the bounce. deltarho is anti-symmetric about pi/2.
!BH170708  For backward compatibility, reset  gyrorad and delb_deltarho
            gyrorad=x(j)*abs(sinn(i,indxlr_))/(omcnst*bmod0edge)
            delb_deltarho=x(j)*abs(coss(i,indxlr_))/(omcnst* &
                   bthr0avg)
            if (lossmode(k) == 'simplban') then
              if (delb_deltarho+gyrorad > r_loss) then
                gone(i,j,k,indxlr_)=-1.
              else
                gone(i,j,k,indxlr_)=0.
              endif
            endif
!BH160529  Conclusion from comparison of above results, particularly gone0
!BH160529  (simplban, new), gone1(simplbn1, 1st adj), gone2(simplbn2, old):
!BH160529  All about the same, although simplbn2 least severe, simplbn1 is
!BH160529  most, and new method is intermediate. See log.1.simplban_extended.
!BH160529  Application of ndeltarho='freya' (a relevant correction) will
!BH160529  reduce the co-inj losses.
!BH160529

          else  ! On i

!BH-YuP140807: Should have used bmod0() for transitting particles.
!BH-YuP140807              if (x(j)*abs(sinn(i,indxlr_))/bmod0edge
!BH160529 Could do more for passing particles with deltarho....
            if (x(j)*abs(sinn(i,indxlr_))/bmod0(indxlr_) &
              > x_loss) then
              gone(i,j,k,indxlr_)=-1.
            else
              gone(i,j,k,indxlr_)=0.
            endif
          endif  ! on i
        end do
      end do
!..................................................................
!     Now for mirror cases.
!..................................................................

    else if (lossmode(k) == "mirrorcc") then

      call lossorbm(ephicc,k)

    endif      ! on lossmode(k)
    !===========================================================

    if (lossmode(k) == "mirrsnk") call lossorbm(ephicc,k)

  end do ! k  species

  return
end subroutine losscone

end module losscone_mod
