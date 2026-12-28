module restvty_mod
  implicit none
  private
  public :: restvty

contains

subroutine restvty
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use cqlp_m
  use diag_m
  use equil_m
  use solver_m
  use param_m, only: dp
  real(dp) :: resistlo

!..................................................................
!     Routine computes resistivity and related quantities
!     for electron resistivity calculations. A minimum of
!     jx=125 should be used or the electron-electron fokker-planck
!     energy transfer term will be large (should be 0).
!..................................................................

  if (kelec > ngen) return

!..................................................................
!     [ old: resist is the resistivity - the axis toroidal electric
!     field divided by the flux surface averaged parallel current. ]
!
!
!     If efflag="toroidal", then code electric field is
!                           assumed to be purely toroidal,
!                           varying like elecfld*(Rmag/R).
!     If ifflag="parallel", then code electric field is
!                           assumed to be purely parallel,
!                           varying like elecfld*(Rmag/R).
!     Code current density is purely parallel, and varies
!       on a flux surface as
!       j_par = j_midplane * B(z)/B(0)(=bpsi(l))
!     resist=Resistivity, calc'd from distn fnctn results
!                  =<E_phi/R>/<j_phi/R>, is a "toroidal" resistivity.
!                  Except, if efswtchn.eq."neo_hh" .and.
!                    cqlpmod.ne."enabled" ==>
!                    resist=(pol cross-section-area avg of E)/currpar
!                    and currpar is sum of Hinton-Hazeltine neoclassical
!                    current + runaway current.

!     resistn=<E_parall*B>/<j_parall*B>
!
!     rovsn=  <E_parall*B>/<j_parall*B>/sptzr
!
!
!     rovsloc is the local resistivity E_par/j_par(no flux averaged),
!     meaningful in cqlpmod only (CQLP)
!
!     If efswtchn="neo_hh" and cqlpmod.ne."enabled":
!                           resist= (area avg of E)/currpar
!                           rovs = resist/(H&H neoclassical value).
!.......................................................................

  if (l_ == lmdpln_) then
    resist=0.0
    resistn=0.0
  endif
  resistlo=0.0
  if (abs(currm(kelec,l_)) > 1.e-10) then

    if (l_ == lmdpln_) then

      if (efflag /= "parallel") then

        if (efswtchn == "neo_hh" .and. cqlpmod /= "enabled") then
          if (abs(currpar(lr_)) > 1.e-10)then !YuP[2020-01-02] added if()
            resist=elecfld(lr_) / 300. /(currpar(lr_)*3.e9) *rmag* &
              fpsi(lr_)  / bmod0(lr_) * onovrp(2,lr_)/ &
              psiavg(2,lr_)
          endif !YuP
        else ! For CQLP, only at l_=1 (midplane):
          resist=elecfld(lr_) / 300. / currm(kelec,l_) * rmag * &
               bmod0(lr_) / fpsi(lr_)
        endif
        resistn=elecfld(lr_) / 300. / currm(kelec,l_) * rmag * &
             fpsi(lr_)  / bmod0(lr_) * onovrp(2,lr_)/ &
             psiavg(2,lr_)

      else                          !I.E., efflag.eq."parallel"

        if (efswtchn == "neo_hh" .and. cqlpmod /= "enabled") then
          if (abs(currpar(lr_)) > 1.e-10)then !YuP[2020-01-02] added if()
            resist=elecfld(lr_)/300.*rmag*onovrp(2,lr_)/onovrp(1,lr_) &
                 /(currpar(lr_)*3.e9)
          endif !YuP
        else
          resist=elecfld(lr_) / 300. / currm(kelec,l_) * rmag * &
               onovpsir3(lr_) / onovrp(2,lr_)
        endif
        resistn=elecfld(lr_) / 300. / currm(kelec,l_) * rmag * &
             psiovr(lr_)/psiavg(2,lr_)

      endif

    endif

    if (cqlpmod == "enabled") then   !Local along fld line resist
      resistlo=elecfld(lr_)/300.*rmag*fpsi(lr_)/bmidplne(lr_)/ &
           (psis(l_)*solrs(l_)**2) / currm(kelec,l_)
!%OS  /                                                  /currm(kelec,l_)
    endif
  endif !if (abs(currm(kelec,l_)) .gt. 1.e-10)

  rovsloc(l_)=resistlo/(sptzr(l_)+em90)  !CQLP only

!..................................................................
!     rovs(lr_)=computed resistivity / Spitzer resistivity
!     Spitzer resistivity includes Zeff variation.
!..................................................................

  if (l_ == lmdpln_) then
    if (efswtchn == "neo_hh" .and. cqlpmod /= "enabled") then
      rovs(lr_)=resist/(zreshin(lr_)*sptzr(lmdpln_)+em90)
    else !(cqlpmod.eq."enabled") (at midplane only)
      rovs(lr_)=resist/(sptzr(lmdpln_)+em90)
    endif
    rovsn(lr_)=resistn/(sptzr(lmdpln_)+em90)
    elect=clight*btor*300.*resist/(radmaj*2.*pi)
    eratio=elect/(elecr(lr_)+em90)

!..................................................................
!     vparl=average parallel velocity of distribution
!..................................................................

    if(cqlpmod /= "enabled")then
      vparl=curr(kelec,lr_)/(charge*reden(kelec,lr_))
      vpovth=vparl/vth(kelec,lr_)    !CQL3D
    else !(cqlpmod.eq."enabled") ! YuP[2021-02-26]
      vparl=currm(kelec,l_)/(charge*denpar(kelec,ls_))
      vpovth=vparl/vthpar(kelec,ls_) !CQLP
    endif

!..................................................................c
!     eovedd is E-toroidal/E-Dreicer at the magnetic field
!..................................................................

    eovedd=elecfld(lr_)/(elecr(lr_)+em90)

  endif
!
  return
end subroutine restvty

end module restvty_mod
