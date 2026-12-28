module tdsxrplt_mod
  use aminmx_mod, only: aminmx
  implicit none
  private
  public :: tdsxrplt, tdsxrvw

contains

subroutine tdsxrplt(en,eflux,nen,nenaa, &
                    efluxt,nv,inegsxr,softxry,npa_diag,lnwidth)
!Can be called by NPA or SXR routines
  use param_m
  use mpi_m
  integer :: nen, nenaa, nv, lnwidth
  integer :: in, j, kmax, kmin, nn
  real(dp) :: decades, em100, ep100, fmax, fmax1, fmin, fmin1
  save

  real(sp) :: RTAM1(nena),RTAM2(nena)
  real(sp) :: REMAX,REMIN
!BH092022:
  real(sp) :: RBOUND

  real(sp) :: R40=0.,R41=1.
  real(sp) :: R4P1=.1,R4P2=.2,R4P8=.8,R4P45=.45,R4P9=.9
  real(sp) :: R41P44=1.44,R47=7.,R47P5=7.5,R4P5=.5
  real(sp) :: R4P15=.15,R4P85=.85

!..................................................................
!mnt  this routine plots SXR/NPA energy/particle flux spectra
!mnt  versus photon/particle energy.
!mnt  It would be simpler to have a separate tdnpaplt [BH100815].
!..................................................................

  real(dp) :: en(nenaa), eflux(nenaa,*), efluxt(nv)
  integer :: inegsxr(nv)
  character(1024) :: t_
  character(8) :: softxry,npa_diag ! Both are input args here

  if (.not.lroot) return
! make plots on mpirank.eq.0 only

  ep100=1.d100
  em100=1.d-100

  fmin=ep100
  fmax=-ep100 ! initialize to negative, will be found below
  do nn=1,nv
    if (inegsxr(nn) <= 1) cycle ! and then fmax remains negative
    call aminmx(eflux(1,nn),1,inegsxr(nn),1,fmin1,fmax1,kmin,kmax)
    fmin=min(fmin,fmin1)
    fmax=max(fmax,fmax1)
  end do
  ! Note: if inegsxr(nn).le.1 for ALL nn, then fmax remains equal
  ! to -ep100. This can happen when all sightlines missed plasma.
  !YuP[2018-02-08] Added:
  if(fmax < 0.d0)then
    write(*,*)'tdsxrplt: All sightlines missed plasma. Skip plots.'
    return
  endif

  if (fmin == fmax) fmin=.9*fmax-1.e-20
  decades=6.1
  if(decades >= 0.)  fmin=fmax/10**decades

  DO J=1,nen
    RTAM1(J)=RBOUND(en(j))
  ENDDO

  ! YuP[2018-02-08] Sometimes fmin<0. Need to check this.
  ! For now, reset to a small value

  REMIN=RBOUND(LOG10(fmin))
  REMAX=RBOUND(LOG10(fmax))

  CALL PGPAGE
  CALL PGSVP(R4P2,R4P8,R4P45,R4P9)
  CALL PGSWIN(Rtam1(1),Rtam1(nen),Remin,Remax)
  CALL PGBOX('BCNST',R40,0,'BCNSTL',R40,0)
  CALL PGSAVE
  CALL PGSCH(R41P44)

  if (softxry /= "disabled") then
    CALL PGLAB('Photon Energy k (keV)', &
       'd\u2\d\(0555)/dtdk (ergs/cm\u2\d-sec-ster-eV)', &
       'SXR Energy Flux versus Photon Energy')
  endif

  if(npa_diag /= "disabled")then
    CALL PGLAB('Particle Energy k (keV)', &
       'd\u2\dN/dtdk (#/cm\u2\d-sec-ster-eV)', &
       'NPA Flux versus Energy')
  endif

  CALL PGUNSA

  do nn=1,nv ! view lines
    if (inegsxr(nn) <= 1) cycle
    CALL PGSLW(lnwidth) ! line thickness/width
    DO J=1,inegsxr(nn)
      rtam2(J)=rbound(eflux(j,nn))
      RTAM2(J)=ABS(RTAM2(J))
      if (RTAM2(J) > em100) then
        RTAM2(J)=LOG10(RTAM2(J))
      else
        RTAM2(j)=1.0
      endif
    ENDDO ! J=1,inegsxr(nn)
    CALL PGLINE(inegsxr(nn),RTAM1,RTAM2)
  end do ! nn

  CALL PGSLW(lnwidth) ! restore line thickness/width

  if (softxry /= 'disabled') then
    write(t_,610)
  endif
  if(npa_diag /= "disabled")then
    write(t_,613)
  endif
610 format("total flux, enmin to enmax (ergs/cm**2-sec-ster):")
613 format("total flux, enmin_npa to enmax_npa (#/cm**2-sec-ster):")

  CALL PGMTXT('B',R47,-R4P1,R40,t_)

  do nn=1,nv,2
    if (nn == nv .and. ((nv/2)*2 /= nv)) then
      write(t_,612) efluxt(nv)
    else
      write(t_,611)  (efluxt(in),in=nn,nn+1)
    endif
    CALL PGMTXT('B',R47P5+R4P5*nn,R40,R40,t_)
  end do
611 format(1p4e12.2)
612 format(1pe12.2,12x)

  return
end subroutine tdsxrplt

!=======================================================================
!=======================================================================

subroutine tdsxrvw(tempp4,tempp5,tempp6)
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use mpi_m
  use sxr_m
  use param_m, only: dp, sp
  integer :: iistep, ilim, istat, j, l, ncontr_, nn

  character(8) :: pltsxrvw

  real(sp) :: ZTOP
  real(sp) :: RTAB1(LFIELD),RTAB2(LFIELD) !local
  !YuP[2021-04] Changed to lfield

  real(sp) :: PGER1,PGERNNR,PGEZNNZ
  real(sp) :: R4P15=.15,R4P85=.85,R4P9=.9,R40=0.

  real(sp), pointer :: rrtab1(:), rrtab2(:)
  real(dp) :: tempp4(*),tempp5(*),tempp6(*)
  allocate(rrtab1(iyjx),STAT=istat)
  allocate(rrtab2(iyjx),STAT=istat)

!..................................................................
!     This routine plots out the contours (flux surfaces) in a
!     poloidal plane, and overplots the SXR view cords.
!..................................................................

  if (.not.lroot) return
! make plots on mpirank.eq.0 only

  pltsxrvw="enabled"
  if (pltsxrvw == "disabled") return

  CALL PGPAGE

  if (eqsym /= "none") then
     !YuP[2020-10-26] was  ztop=2.*.5*ez(nnz)/(er(nnr)-er(1))+.05
     !Title would not show.
    ztop=.95*ez(nnz)/(er(nnr)-er(1))+.05 !YuP[2020-10-26]
  else
    ztop=.95
  endif

  CALL PGSVP(R4P15,R4P85,R4P15,ztop)

  PGER1=er(1)
  PGERNNR=er(nnr)
  PGEZNNZ=ez(nnz)
  CALL PGSWIN(PGER1,PGERNNR,-PGEZNNZ,PGEZNNZ)
  CALL PGWNAD(PGER1,PGERNNR,-PGEZNNZ,PGEZNNZ)
  CALL PGBOX('BCNST',R40,0,'BCNST',R40,0)
  CALL PGSLW(lnwidth) ! line thickness/width

  if (softxry /= "disabled") then
    CALL PGLAB('Major radius (cms)','Vert height (cms)', &
         'Flux Surfaces and SXR Chords')
  endif

  if(npa_diag /= "disabled")then
    CALL PGLAB('Major radius (cms)','Vert height (cms)', &
         'Flux Surfaces and NPA Chords')
  endif

  do l=1,lrzmax
    IF (LORBIT(L) > LFIELD) STOP 'tdsxrvw: CHECK DIM OF RTAB1/2'

    if(eqsym /= "none") then
!     Up-Down symmetric flux surfaces are plotted:
      do j=1,lorbit(l)
        RTAB1(j)=solr(lorbit(l)+1-j,l)
        RTAB2(j)=abs(solz(lorbit(l)+1-j,l))
      end do
      CALL PGLINE(LORBIT(L),RTAB1,RTAB2)
      do j=1,lorbit(l)
        RTAB1(j)=solr(lorbit(l)+1-j,l)
        RTAB2(j)=-abs(solz(lorbit(l)+1-j,l))
      end do
      CALL PGLINE(LORBIT(L),RTAB1,RTAB2)

    else
!     Full flux surface contours are plotted:
      ioutput(1)=0 !not accessible from the data modules in this subr.
      if (ioutput(1) >= 2) then !YuP[2020] diagnostic printout
        if (lserial) write(*,*)
        if (lserial) write(*,*)'tdsxrplt: l,lorbit(l)=',l,lorbit(l)
        do j=1,lorbit(l)
          if (lserial) write(*,*)'j,solr(j,l),solz(j,l)=', &
                     j,solr(j,l),solz(j,l)
        enddo
      endif
      do j=1,lorbit(l)
        RTAB1(j)=solr(lorbit(l)+1-j,l)
        RTAB2(j)=solz(lorbit(l)+1-j,l)
      enddo
      CALL PGLINE(LORBIT(L),RTAB1,RTAB2)
    endif
  end do

  if(eqsym == 'none' .and. ncontr > 3) then
    ! YuP[2015/05/03] Add LCFS, if available
    ncontr_= min(ncontr,LFIELD)
    do ilim=1,ncontr_
      RTAB1(ilim)=rcontr(ilim)
      RTAB2(ilim)=zcontr(ilim)
    enddo
    CALL PGSCI(3) !green color
    CALL PGLINE(ncontr_,RTAB1,RTAB2)
    CALL PGSCI(1) !restore black color
  endif

  iistep=0
  CALL PGSCI(2) !red color
  do nn=1,nv !View chords (sightlines)

    do j=1,lensxr(nn)
      if(j <= iyjx)  then
        RRTAB1(j)=sqrt(tempp4(iistep+j)**2+tempp5(iistep+j)**2)
        RRTAB2(j)=tempp6(iistep+j)
      else
        STOP 'tdsxrvw: Increase dimension of rrtab1,2'
      endif
    end do

    CALL PGLINE(lensxr(nn),RRTAB1,RRTAB2)

    iistep=iistep+lensxr(nn)

  end do
  CALL PGSCI(1) !restore black color

  deallocate(rrtab1,STAT=istat)
  deallocate(rrtab2,STAT=istat)

  return
end subroutine tdsxrvw

end module tdsxrplt_mod
