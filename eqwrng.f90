module eqwrng_mod
  implicit none
  private
  public :: eqwrng

contains

subroutine eqwrng(kerr)
  use mpi_m
  integer :: kerr

! print error messages - on mpirank.eq.0 only
  if (lroot) then
    write(*,*)'eqwrng(kerr) stopped with kerr=',kerr
    if (kerr == 1) then
      write(*,10010)
    elseif (kerr == 2) then
      write(*,10020)
    elseif (kerr == 3) then
      write(*,10030)
    elseif (kerr == 4) then
      write(*,10040)
    elseif (kerr == 5) then
      write(*,10050)
    elseif (kerr == 6) then
      write(*,10060)
    elseif (kerr == 7) then
      write(*,10070)
    elseif (kerr == 8) then
      write(*,10080)
    elseif (kerr == 9) then
      write(*,10090)
    elseif (kerr == 10) then
      write(*,10100)
    elseif (kerr == 11) then
      write(*,10110)
    elseif (kerr == 12) then
      write(*,10120)
    else
      write(*,10990)
    endif
  endif

10010 format("subroutine eqorbit - do loop 10 error")
10020 format("subroutine eqorbit - labels 15 to 20 - no convergence")
10030 format("subroutine eqorbit - zstep changed too often")
10040 format("subroutine eqfndpsi - no convergence")
10050 format("function eqfn - only psi model allowed is power model.")
10060 format("subroutine eqrfw")
10070 format("subroutine eqfpsi - model chosen is unavailable")
10080 format("subroutine eqfndpsi: erhocon(lr_) outside device")
10090 format("subroutine eqrhopsi - radmin too big")
10100 format("subroutine equilib-options are eqsource=eqdsk or topeol")
10110 format("subroutine equilib-nnv > nnr")
10120 format("sub equilib; nnr or nnz .gt. nnra or nnza")
10990 format("unspecified")

  stop 'eqwrng: error' ! stop at all MPI cores
end subroutine eqwrng

end module eqwrng_mod
