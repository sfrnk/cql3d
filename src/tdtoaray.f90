module tdtoaray_mod
  implicit none
  private
  public :: tdtoaray

contains

subroutine tdtoaray
  use const_m
  use input_m
  use source_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use equil_m
  use param_m, only: dp
  integer :: k, m, numsrce
  real(dp) :: phot

!     Storing values on limited lrz mesh and time-dependent quantities
!     recall:
!     lr_     : radial index
!     l_      : spatial variable index
!     lmdpln_ : midplane at l_=lmdpln_
!

  if (kelecg > 0) vfluxz(l_)=vflux(jx-1,kelecg,l_) !YuP[2023-06-30] 1-->kelecg
                     !YuP[2023]: kelecg is not always 1
  currmtz(l_)=currmt(l_)/3.e+9
  currmtpz(l_)=currmtp(l_)/3.e+9

!..................................................................
!     Copies flux surface dependent quantities into radial arrays
!..................................................................

  if (l_ /= lmdpln_) return

  do k=1,ngen
    pegyz(k,lr_)=entr(k,12,l_)
    pplossz(k,lr_)=entr(k,6,l_)
  end do
  if (kelecg /= 0) then
    psyncz(lr_)=entr(kelecg,11,l_)
  else
    psyncz(lr_)=zero
  endif

!..................................................................
!     rfpwrz(k,lr_) is the local rf power deposited in species k
!     at flux surface lr_ in Watts/cc (averaged over the orbit)
!     currz(k,lr_) is the current density of species k at lr_ in A/cm**2
!       (averaged over incremental toroidal-area at given flux surface).
!     currtz(lr_) is the sum of currz(k,lr_) over ionic general species.
!     currmtz(lmdpln_) is the sum of the midplane currents over ionic species
!     curr(m)tpz(lr_) is curr(m)tz plus the electron contribution to
!     the current.
!     1 Amp = 3.e9 statAmps
!..................................................................

  do k=1,ngen
    currz(k,lr_)=curr(k,lr_)/3.e+9
    rfpwrz(k,lr_)=entr(k,3,l_)
    if (nso > 0) then
      numsrce=nso
    else
      numsrce=1
    endif
    do m=1,numsrce
      asorz(k,m,lr_)=asor(k,m,lr_)
    end do
  end do

  currtz(lr_)=currt(lr_)/3.e+9
  currtpz(lr_)=currtp(lr_)/3.e+9

!..................................................................
!     Compute the plasma pressure (cgs)
!     if (kpress(k).ne. "enabled") this species is not used
!     in calculation of total pressure.
!..................................................................

  if (eqmod == "enabled") then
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
  endif
  return
end subroutine tdtoaray

end module tdtoaray_mod
