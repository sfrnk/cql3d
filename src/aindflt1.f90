module aindflt1_mod
  implicit none
  private
  public :: aindflt1

contains

subroutine aindflt1
  use param_m
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use equil_m
  use freya_m
  use plot_m
  use solver_m
  use work_m
  use mpi_m
  integer :: ll

!..................................................................
!     Set defaults for some basic variables depending on the
!     namelist values (all sets except frsetup) or parameter values.
!..................................................................

  do ll=0,lrors
    indxlr(ll)=ll
    indxls(ll)=ll
  enddo
  do ll=1,lrorsa
    mplot(ll)="disabled"
  enddo

  mbet=mbeta
  ntotal=ntotala
  mxp1=mx+1

!     analegco="enabled" => ngauss should be .le. 0
  analegco="enabled"
  elpar0=0.d0
  lmdpln_=lmidpln
  ipxy=min(51,iy)
  jpxy=min(101,jx+1)
  if (mod(jpxy,2) == 0) jpxy=jpxy-1
  l_=1
  lr_=l_
  ls_=1
  indxlr_=1
  indxls_=1
  impadi=0
  xmax=1.
!.......................................................................
!     lrza arrays
!.......................................................................
  if (lserial) write(*,*)'aindflt1:  lfield=',lfield
  do ll=1,lrza
    lorbit(ll)=lfield  !YuP[2021-04] lfielda-->lfield
    currxj0(ll)=0.0
  enddo
  currxj0(0)=0.0

!.......................................................................
!     lrors arrays
!.......................................................................
  do ll=1,lrors
    itl_(ll)=iy/2
    itu_(ll)=iy-itl_(ll)+1
    n_(ll)=0
    nch(ll)=1
    iy_(ll)=iy
    iyh_(ll)=iy/2
    iyjx_(ll)=iy*jx
    time_(ll)=0.d0
  end do
  timet=0.d0
  n=0

  cursign=+1.0

  frmodp="disabled"
  beamplsep="disabled"
  fr_gyrop="disabled"
  beamponp=zero
  beampoffp=zero

  src_nbi_ep="disabled" !YuP[2022-06-30] !Not ready

  nnz=nnza
  nnr=nnra

  return
end subroutine aindflt1

end module aindflt1_mod
