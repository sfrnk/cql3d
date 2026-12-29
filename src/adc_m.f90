! Atomic data of impurities: rates for ionization, recombination and radiation (adc* routines).
module adc_m
  use param_m
  implicit none

  !     Tables for the element: charge, number of shells, occupation and energies
  integer :: nucz, nspc, nvalnc(100)
  real(dp) :: apn(100,10), aqn(100,10), sigma(10,10), qn(100,10), en(100,10), &
    ein(100,5), enm(100,5,10), fnm(100,5,10), fnn(100), enn(100)

  !     Ionization and recombination rates, and radiation, by charge state
  real(dp) :: rclion(100), rrarec(100), rdirec(100), cizlos(100), radrrc(100), &
    raddrc(100), radclx(100), radbrm(100)

  !     Charge exchange
  real(dp) :: rcxrec(100), radbcx(100)

  !     Coronal equilibrium
  real(dp) :: ceavgz, ceavgz2, cerad, celos, cefrac(100), totrec(100), totion(100), &
    totrad(100)

  !     Switches
  integer :: laden, ladtip, ltipok, leci, leciok

  !     Dielectronic recombination
  real(dp) :: cdnn(100), cdnm(100), yhnna, yhnnb, yhnnc, yhnma, yhnmb, yhnmc
  integer :: ldrmlt

  !     Neutrals for charge exchange
  real(dp) :: anneut(5), vneut(5)
  integer :: ncxb, ncxopt, ncxerr, ivunit
end module adc_m
