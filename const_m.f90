! Physical and numerical constants, and the momentum normalization. Set in ainsetpa and ainvnorm.
module const_m
  use param_m
  implicit none

  real(dp) :: clight, charge, restmkev, cnorm, cnorm2, cnorm3, clite2, cnorm2i, &
    cnormi, ergtkev, eps0, elect, em6, em8, em10, em12, em14, em37, em40, ep37, em90, &
    ep90, ep100, em100, em120, em300, four, fourpi, half, one, one_, pi, pio180, pio2, &
    proton, rgyro, rmp0, three, third, sevenhun, two, twopi, zero, realiota(0:6400)
  integer :: iota(0:6400)
end module const_m
