!
!
subroutine urfalloc
  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use mpi_m
  use urf_m
  implicit none
  integer :: ipack16, ipack16_, istat, istat_tot, lni, lniyjx, lniylz, lnj, lnjj, &
    lnurfdum, lnyxp2, nrm, nrnr2, nrnrm

  complex(dp) :: czero
!dir$ nobounds

!..................................................................
!     One measure of whether the following allocations are
!     successful is whether code is entered, then exited without
!     a code stopping fault (e.g. Segmentation fault). See istat_tot
!     comments below.
!..................................................................

!MPIINSERT_IF_RANK_EQ_0
  WRITE(*,*)'urfalloc:  Entering urfalloc'
!MPIINSERT_ENDIF_RANK

!.......................................................................
!     Allocate allocatable arrays for rf modules
!.......................................................................

  lniyjx=iy*jx*lrz*mrfn
  lniylz=iy*lz*lrzmax
  lnyxp2=iyjx2*ngen*lrors
  lnj=jx
  lni=iy
  lnjj=jjx
  nrnrm=nrayelts*nrayn*mrfn
  nrnr2=nrayelts*nrayn*2

!     ibytes16 is number of 16-bit words per integer word.
!     ipack16_ is number of integer words required to store 1 set
!     of ray data (*jjx) in the ifct1_,ifct2_ 16-bit-word arrays.
  !YuP-101207: no need to multiply by mrfn,
  !  because ifct1,2_(*,*,mrfn) includes mrfn
  ipack16_=(jjx/ibytes16)*nrayelts +1 ![2026-01-24]

  nrm=nrayn*mrfn

    !subr. pack16() is not used by urfb_version.eq.2
    !so - no need to define pack16 and to print this out.
!MPIINSERT_IF_RANK_EQ_0
  WRITE(*,*)'urfalloc: ipack16_,mrfn=',ipack16_,mrfn
!MPIINSERT_ENDIF_RANK

!...................................................................
!     Note three complex*16 arrays, cosz1, sinz1, sinz2
!     must be 2x longer than real*8 arrays.
!     Same for cwexde,cweyde and cwezde.
!     lnurfdum is length of urfdum measured in 8 byte words.
!...................................................................

  lnurfdum=4*lniyjx+lniylz+lnyxp2+8*lnj+(3*2+4)*lni+4*lnjj &
    +1*nrnr2+(9+3*2+16)*nrnrm+2*ipack16+2*ipack16+16*nrm

  czero = (0.0,0.0)


!..................................................................
!     Check on the allocate by adding up istat.
!     If not zero, problem has occurred.
!BH100830:  But, this didn't work with gfortran when nrayn parameter
!BH100830:  is  made excessively large.  Code gets Segmentation fault
!BH100830:  [presumably in urfalloc.f].  But this indicates that
!BH100830:  checking on istat is not sufficient to catch a problem
!BH100830:  of using too much memory.
!-YuP 101121: Added if(istat.eq.0) in front of call bcast() or ibcast()
!-YuP 101121: If istat=41 (not enough memory), cannot call bcast()
!-YuP 101121: because array is not allocated => results in Seg.Fault.
!..................................................................
  istat_tot=0

  allocate(urfb(iy,jx,lrz,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(urfb,zero,SIZE(urfb))
  allocate(urfc(iy,jx,lrz,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(urfc,zero,SIZE(urfc))
!YuP[03/18/2015] urfe,urff are expressed through urfb,urfc
!No need to save them.

  allocate(cosmz(iy,lz,lrzmax),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(cosmz,zero,SIZE(cosmz))
  allocate(g_(0:iyp1,0:jxp1,ngen,lrors),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(g_,zero,SIZE(g_))
  allocate(alfag(jx),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(alfag,zero,SIZE(alfag))
  allocate(argmnt(jx),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(argmnt,zero,SIZE(argmnt))
  allocate(ilim1d(jx),STAT=istat)
  if(istat == 0) call ibcast(ilim1d,0,SIZE(ilim1d))
  istat_tot=istat_tot+istat
  allocate(ilim2d(jx),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call ibcast(ilim2d,0,SIZE(ilim2d))
  allocate(ilim1dd(jx),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call ibcast(ilim1dd,0,SIZE(ilim1dd))
  allocate(ilim2dd(jx),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call ibcast(ilim2dd,0,SIZE(ilim2dd))
  allocate(sx(jx),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(sx,zero,SIZE(sx))
  allocate(xmdx(jx),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(xmdx,zero,SIZE(xmdx))
  allocate(cosz1(iy),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call ccast(cosz1,czero,SIZE(cosz1))
  allocate(sinz1(iy),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call ccast(sinz1,czero,SIZE(sinz1))
  allocate(sinz2(iy),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call ccast(sinz2,czero,SIZE(sinz2))
  allocate(thtf1(iy),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(thtf1,zero,SIZE(thtf1))
  allocate(thtf2(iy),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(thtf2,zero,SIZE(thtf2))
  allocate(alfi(iy),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(alfi,zero,SIZE(alfi))
  allocate(alfa(iy),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(alfa,zero,SIZE(alfa))
  allocate(ilim1(jjx),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call ibcast(ilim1,0,SIZE(ilim1))
  allocate(ilim2(jjx),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call ibcast(ilim2,0,SIZE(ilim2))
  allocate(ifct1(jjx),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call ibcast(ifct1,0,SIZE(ifct1))
  allocate(ifct2(jjx),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call ibcast(ifct2,0,SIZE(ifct2))
  allocate(urftmp(nrayelts*nrayn*5),STAT=istat)
  !urftmp is also used for MPI, to recv 5 arrays nrayelts*nrayn size
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(urftmp,zero,SIZE(urftmp))
  allocate(urfpwr(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(urfpwr,zero,SIZE(urfpwr))
  allocate(urfpwrc(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(urfpwrc,zero,SIZE(urfpwrc))
  allocate(urfpwrl(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(urfpwrl,zero,SIZE(urfpwrl))
  allocate(jminray(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
!MPIINSERT_IF_RANK_EQ_0
  WRITE(*,*)'urfalloc: urfpwr* allocated'
!MPIINSERT_ENDIF_RANK

  if(istat == 0) call ibcast(jminray,0,SIZE(jminray))
  allocate(jmaxray(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call ibcast(jmaxray,0,SIZE(jmaxray))
  allocate(lloc(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call ibcast(lloc,0,SIZE(lloc))
  allocate(llray(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call ibcast(llray,0,SIZE(llray))
  allocate(psiloc(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(psiloc,zero,SIZE(psiloc))
  allocate(scalurf(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(scalurf,zero,SIZE(scalurf))
  allocate(cwexde(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call ccast(cwexde,czero,SIZE(cwexde))
  allocate(cweyde(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call ccast(cweyde,czero,SIZE(cweyde))
  allocate(cwezde(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call ccast(cwezde,czero,SIZE(cwezde))
  allocate(delpwr(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(delpwr,zero,SIZE(delpwr))
  allocate(fluxn(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(fluxn,zero,SIZE(fluxn))
  allocate(seikon(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(seikon,zero,SIZE(seikon))
  allocate(spsi(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(spsi,zero,SIZE(spsi))
  allocate(sdpwr(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(sdpwr,zero,SIZE(sdpwr))
  allocate(sbtot(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(sbtot,zero,SIZE(sbtot))
  allocate(sene(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(sene,zero,SIZE(sene))
  allocate(salphac(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(salphac,zero,SIZE(salphac))
  allocate(salphal(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(salphal,zero,SIZE(salphal))
  allocate(ws(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(ws,zero,SIZE(ws))
  allocate(wr(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(wr,zero,SIZE(wr))
  allocate(wz(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(wz,zero,SIZE(wz))
  allocate(wnpar(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(wnpar,zero,SIZE(wnpar))
  allocate(wdnpar(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(wdnpar,zero,SIZE(wdnpar))
  allocate(wnper(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(wnper,zero,SIZE(wnper))
  allocate(wphi(nrayelts,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
  if(istat == 0) call bcast(wphi,zero,SIZE(wphi))

    ! if 1, it will use the original version
    !-YuP 101121:  These are usually large arrays:
  allocate(ilowp(ipack16_,nrayn,mrfn),STAT=istat) ![2026-01-24]
  !BH,YuP[2020-12-18] Changed pack-->pack16(which uses integer*2),
  !and allocation - accordingly.
  istat_tot=istat_tot+istat
!MPIINSERT_IF_RANK_EQ_0
  WRITE(*,*)'urfalloc  ilowp: istat=',istat
!MPIINSERT_ENDIF_RANK
  allocate(iupp(ipack16_,nrayn,mrfn),STAT=istat)
  !BH,YuP[2020-12-18] Changed pack-->pack16(which uses integer*2),
  !and allocation - accordingly.
  istat_tot=istat_tot+istat
!MPIINSERT_IF_RANK_EQ_0
  WRITE(*,*)'urfalloc   iupp: istat=',istat
!MPIINSERT_ENDIF_RANK
  allocate(ifct1_(ipack16_,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
!MPIINSERT_IF_RANK_EQ_0
  WRITE(*,*)'urfalloc  ifct1_: istat=',istat
!MPIINSERT_ENDIF_RANK
  allocate(ifct2_(ipack16_,nrayn,mrfn),STAT=istat)
  istat_tot=istat_tot+istat
!MPIINSERT_IF_RANK_EQ_0
  WRITE(*,*)'urfalloc  ifct2_: istat=',istat
!MPIINSERT_ENDIF_RANK
  ! istat=41 means not enough memory for allocation
  call ibcast(ilowp,0,SIZE(ilowp))
  call ibcast(iupp,0,SIZE(iupp))
  call ibcast(ifct1_,0,SIZE(ifct1_))
  call ibcast(ifct2_,0,SIZE(ifct2_))

!     Check that allocations were OK
  if (istat_tot /= 0) then
!MPIINSERT_IF_RANK_EQ_0
    WRITE(*,*)'urfalloc.f:  Problem with allocation'
    WRITE(*,*)'urfalloc.f:  Reduce param.h paramaters?'
    WRITE(*,*)'urfalloc.f:  Stopping'
!MPIINSERT_ENDIF_RANK
    STOP
  endif

!..................................................................
!     Sucessful allocation
!..................................................................
!MPIINSERT_IF_RANK_EQ_0
  WRITE(*,*)'urfalloc:  Leaving urfalloc'
!MPIINSERT_ENDIF_RANK

  return
end
