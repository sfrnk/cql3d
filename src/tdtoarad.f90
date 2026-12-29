module tdtoarad_mod
  implicit none
  private
  public :: tdtoarad

contains

subroutine tdtoarad
  use const_m
  use input_m
  use source_m
  use mesh_m
  use species_m
  use surf_m
  use equil_m
  use param_m, only: dp
  integer :: k, m, numsrce
  real(dp) :: phot

!     Storing values on whole mesh lrzmax and equilibrium quantities
!     recall:
!     lr_     : radial index
!     l_      : spatial variable index
!     lmdpln_ : midplane at l_=lmdpln_
!

!..................................................................
!     BH091022:  Looks like a somewhat orphaned idea.  The "-z"
!                variable here a not used much elsewhere, and
!                original (non-z) variables could be used.
!                Seems to create confusion of variable names.
!                Clean it up sometime.....
!                No references to l_ or lmdpln_?
!..................................................................

!..................................................................
!     Copies flux surface dependent quantities into radial arrays
!..................................................................

!..................................................................
!     rfpwrz(k,lr_) is the local rf power deposited in species k
!     at flux surface lr_ in Watts/cc (averaged over the orbit)
!     currz(k,lr_) is the current of species k at lr_ in Amps (averaged
!     currtz(lr_) is the sum of currz(k,lr_) over ionic general species.
!     currmtz(lmdpln_) is the sum of the midplane currents over ionic species
!     curr(m)tpz(lr_) is curr(m)tz plus the electron contribution to
!     the current.
!..................................................................

  do k=1,ngen
    if (nso > 0) then
      numsrce=nso
    else
      numsrce=1
    endif
    do m=1,numsrce
      asorz(k,m,lr_)=asor(k,m,lr_)
    end do
  end do

  if (eqmod == "enabled") then
    area(lr_)=areacon(lr_)
    vol(lr_)=volcon(lr_)
    equilpsi(lr_)=epsicon(lr_)
    bmdplne(lr_)=bmidplne(lr_)
    onovrpz(lr_,1)=onovrp(1,lr_)
    onovrpz(lr_,2)=onovrp(2,lr_)
    aspin(lr_)=(rpcon(lr_)-rmcon(lr_))/(rpcon(lr_)+rmcon(lr_))
    rmconz(lr_)=rmcon(lr_)
    rpconz(lr_)=rpcon(lr_)
    fpsiz(lr_)=fpsi(lr_)
    bpolsqaz(lr_)=bpolsqa(lr_)

!..................................................................
!     Compute the plasma pressure (cgs)
!     if (kpress(k).ne. "enabled") this species is not used
!     in calculation of total pressure.
!..................................................................

    phot=0.
    do k=1,ngen
      if (kpress(k) == "disabled") cycle
      phot=phot+reden(k,lr_)*energy(k,lr_)*2./3.*ergtkev
    end do
    prest(lr_)=phot
    do k=ngen+1,ntotal
      if (kpress(k) == "disabled") cycle
      prest(lr_)=prest(lr_)+reden(k,lr_)*energy(k,lr_)*2./3.* &
        ergtkev
    end do
30  continue
  endif ! (eqmod.eq."enabled")

  !YuP[2020-01-29] Make these arrays available in general case
  ! of eqmod :
  rmconz(lr_)=rmcon(lr_)
  rpconz(lr_)=rpcon(lr_)

  return
end subroutine tdtoarad

end module tdtoarad_mod
