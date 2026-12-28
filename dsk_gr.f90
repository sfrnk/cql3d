module dsk_gr_mod
  implicit none
  private
  public :: dsk_gr

contains

subroutine dsk_gr
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use equil_m
  use mpi_m
  integer :: i, ilen, j, k, l
  save

!..................................................................
!     At the end of the run, this routine at the option of the user
!     writes out to disk file 'idskf' the meshes on which the
!     distribution function is calculated, and
!     (((f(i,j,k,l),i=1,iy),j=1,jx),l=1,lrors), for each species k.
!..................................................................

!BH000506:   De-activated by following goto.

  if (.not.lroot) return

  go to 999

  if (lrzmax <= 1) then
    if(idskf == "disabled".or. n /= nstop+1)  return
  else
    if(idskf == "disabled".or. n /= nstop)  return
  endif
  if(l_ /= lrors)  return
  open(unit=41,file='graph',status='unknown')
  ilen=0
  write(41,1004)  iy,jx,lrors,lrzmax
  write(41,1005)  vnorm
  write(41,1005)  ((y(i,l),i=1,iy),l=1,lrors)
  write(41,1005)  (x(j),j=1,jx)
  write(41,1005)  (rz(l),l=1,lrzmax)
  do k=1,ngen
    write(41,1005)  (((f(i,j,k,l),i=1,iy),j=1,jx),l=1,lrors)
  end do
1003 format(a80)
1004 format(5i16)
1005 format(5e16.8)
  close(unit=41)
999 return
end subroutine dsk_gr

end module dsk_gr_mod
