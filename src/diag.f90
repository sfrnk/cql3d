module diag_mod
  implicit none
  private
  public :: diag

contains

subroutine diag
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use source_m
  use param_m, only: dp
  integer :: iq, k
  real(dp) :: dentot, pelec, pinput, psou, pwrf
  save

!..................................................................
!     This routine controls the calculation of various
!     density and power diagnostics.
!     In particular, it determines density gain and loss due to
!     various physical and numerical processes.
!..................................................................

  if (n > 0) go to 20

!..................................................................
!     compute the line averaged density at time=0 summed over all
!     general species
!..................................................................

  xlndn0(lr_)=0.
  do k=1,ngen
    xlndn00(k,lr_)=xlndn(k,lr_)
    xlndn0(lr_)=xlndn0(lr_)+xlndn(k,lr_)
    do iq=1,8
      sgaint(iq,k,l_)=0.
    end do
  end do
  sgaint1(l_)=0.
  consn0(l_)=xlndn0(lr_)
  return

20 continue ! n>0
  dentot=0.

!..................................................................
!     compute cumulative in time particle density diagnostics.
!     see subs diagxswx and diagimpd.
!..................................................................

  do k=1,ngen
    do iq=1,8
      sgaint(iq,k,l_)=sgaint(iq,k,l_)+sgain(iq,k,l_)
      sgaint1(l_)=sgaint1(l_)+sgain(iq,k,l_)
      !YuP[2020] Normally, only these values are calculated:
      !sgain(3,k,l_) from NBI or KO source
      !sgain(4,k,l_) from flux of particles through j=jx boundary
      !sgain(5,k,l_) from bad orbits (krook operator)
      !sgain(6,k,l_) from toroidal losses
      !sgain(8,k,l_) from setting negative parts of distr.func. to 0.
      ![other iq can be used in runs with implct.ne.enabled]
    end do
    dentot=dentot+xlndn(k,lr_)
  end do

!..................................................................
!     compute density conservation diagnostic - the closer to
!     1.e-14 the better
!..................................................................

  consn(l_)=(dentot-xlndn0(lr_)-sgaint1(l_)) / &
    (.5*(xlndn0(lr_)+dentot))

!..................................................................
!     compute power transfer diagnostics (see sub diagentr)
!..................................................................

  do k=1,ngen
    pelec=pelec+entr(k,2,l_)
    psou=psou+entr(k,5,l_)
    pwrf=pwrf+entr(k,3,l_)
  end do

!..................................................................
!     compute the total power being added to the system through
!     d.c. electric fields, RF power, and beam sources. (this does
!     not include power required to sustain backbround species
!     at specified fixed temperatures).
!..................................................................

  pinput=pelec+pwrf+psou
  return
end subroutine diag

end module diag_mod
