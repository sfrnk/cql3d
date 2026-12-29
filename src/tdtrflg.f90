module tdtrflg_mod
  use bcast_mod, only: bcast, ibcast
  implicit none
  private
  public :: tdtrflg

contains

subroutine tdtrflg ! CQL3D only (not CQLP)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use plot_m
  use trans_m
  use mpi_m
  integer :: i, ii, l

!..............................................................
!     This routine sets some mesh flag arrays to facilitate
!     coding of the transport routine
!..............................................................

  if (transp == "disabled") return

!..............................................................
!     define lpt(i); the transport mesh point l such that
!     the particle characterized by transport pitch angle index i
!     is passing at l-1 and trapped at l. If this never happens
!     set equal to ltrend+1 (which is lrors, unless f_bc_out >= 0).
!..............................................................

  ltrend=lrors-1
  if (f_bc_out >= 0.) ltrend=lrors
  do i=1,iytr(lrors)/2
    lpt(i)=ltrend+1
    if (idx(i,lrors) < itl_(lrors)) cycle
    do l=ltrend,2,-1
      if (ipacktp == 3) then !Older system for soln_method=direct,tfac=1.
        if (idx(i,l) > itl_(l) .and. idx(i,l-1) < itl_(l-1)) then
          if (idx(i,l-1) /= 0) lpt(i)=l
        endif
      elseif (ipacktp == 0) then
        if (idx(i,l) >= itl_(l) .and. idx(i,l-1) < itl_(l-1)) then
          if (idx(i,l-1) /= 0) lpt(i)=l
        endif
      endif
    end do
  end do

!..............................................................
!     Define l_lower(i); the lowest index l for which pitch angle
!     index i is defined on the local transport pitch angle mesh.
!..............................................................

  call ibcast(l_lower,1,iytr(lrors))
  do l=2,lrors
    if (iytr(l-1) < iytr(l)) then
      do i=iytr(l-1)/2+1,iytr(lrors)-iytr(l-1)/2
        l_lower(i)=l
        if (lpt(i) == l_lower(i)) lpt(i)=ltrend+1
      end do
    endif
  end do
  do i=1,iytr(lrors)/2
    ii=iytr(lrors)+1-i
    lpt(ii)=lpt(i)
  end do

  if (ioutput(1) >= 2) then !YuP[2020] diagnostic printout
    if (lserial) write(*,*)'tdtrflg:  iytr(1:lrors)=',iytr(1:lrors)
    if (lserial) write(*,*)'tdtrflg:  l_lower(1:iytr)=',l_lower(1:iytr(lrors))
    if (lserial) write(*,*)'tdtrflg:  lpt(1:iytr)=',lpt(1:iytr(lrors))
  endif
!.......................................................................
!     initialize coefficients for v to r velocity meshes transformation
!.......................................................................

  call bcast(f_vtor,one,jx*ngen*lrors*18)

  return
end subroutine tdtrflg

end module tdtrflg_mod
