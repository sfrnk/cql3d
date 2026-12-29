module runaout_mod
  use error_m, only: run_error
  implicit none
  private
  public :: runaout

contains

subroutine runaout
!     Writes runaway.out: runaway density and current against time, and the
!     distribution averaged over pitch angle at up to five plot times.
!     (Was part of the plot routine pltrun.)            !SF[2026-12-28]
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use dist_m
  use mpi_m
  use plot_m
  use species_m, only: nonch
  integer :: iounit, j, ll, nframep, ns, ntm

  if (.not.lroot) return
  iounit=35
  open(unit=iounit,file='runaway.out',status='unknown')

  if (nch(1) > nonch) call run_error('runaout','error in the program: nch(1) > nonch')

  write (iounit,20001)
20001 format(3x,'time',12x,'runaway x'//)
  do ll=1,lrz
    write(iounit,20010) lrindx(ll)
20010 format(//2x,'flux surface ',i3)
    write(iounit,20015)
20015 format(//19x,'denra:'/)
    do ntm=1,nch(ll)
      write(iounit,20020) ptime(ntm,ll),pdenra(ntm,ll)
20020 format(2x,1pe12.4,2x,1pe18.10)
    enddo
    write(iounit,20016)
20016 format(//19x,'curra:'/)
    do ntm=1,nch(ll)
      write(iounit,20020) ptime(ntm,ll),pcurra(ntm,ll)
    enddo
    write(iounit,20017)
20017 format(//19x,'frac. ra-dens.:'/)
    do ntm=1,nch(ll)
      write(iounit,20020) ptime(ntm,ll),pfdenra(ntm,ll)
    enddo
    write(iounit,20018)
20018 format(//19x,'frac. ra-cur.:'/)
    do ntm=1,nch(ll)
      write(iounit,20020) ptime(ntm,ll),pfcurra(ntm,ll)
    enddo
    write(iounit,20013)
20013 format(//19x,'ucrit/c.:'/)
    do ntm=1,nch(ll)
      write(iounit,20020) ptime(ntm,ll),pucrit(ntm,ll)/cnorm
    enddo
    write(iounit,20014)
20014 format(//19x,'e/ecrit0.:'/)
    do ntm=1,nch(ll)
      write(iounit,20020) ptime(ntm,ll),peoe0(ntm,ll)
    enddo
  enddo

  write(iounit,20050)
20050 format(//2x,'Pitch Angle Averaged Distribution At Time Slices:'//)

  nframep=min(iplot,5)
  do ns=1,nframep
    write(iounit,20060) tplot(ns)
20060 format(///2x,'Time=', f9.4,'secs.'/)
    do ll=1,lrz
      write(iounit,20070) ll
20070 format(2x,i3,'th flux surface'/, &
          5x,'GAMMA',15x,'F(GAMMA)'/)
      do j=1,jx
        write(iounit,20080) gamma(j),f_aveth(j,1,ll,ns)
20080   format(1x,e16.8,2x,e20.10)
      enddo
    enddo
  enddo

  close(unit=iounit)

  return
end subroutine runaout

end module runaout_mod
