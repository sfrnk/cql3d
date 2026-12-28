module frplteq_mod
  use tdnflxs_mod, only: tdnflxs
  implicit none
  private
  public :: frplteq

contains

subroutine frplteq(xpts,ypts,zpts,rpts,vx,vy,vz,ipts,curdep, &
     nfrplt,frplt,k)
!YuP[2018-01-24] added species identification k
  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use mpi_m
  use plot_m
  integer :: i, ilim, iline, iskip, j, l, l1, nconskp, ncontr_, nline
  real(dp) :: delr, delz, r_surf, rmincon1, tora

  character(8) :: frplt

  real(dp) :: xpts(ipts),ypts(ipts),zpts(ipts),rpts(ipts)
  real(dp) :: vx(ipts),vy(ipts),vz(ipts)
  integer :: ipts,nfrplt,k !IN
  real(dp) :: curdep !Not used? Why needed?

  real(sp) :: RBOT,RTOP,ZBOT,ZTOP
  real(sp) :: R40=0.,R45=5.
  real(sp) :: R4MP2=-0.2
  real(sp) :: RTAB1(LFIELD),RTAB2(LFIELD) !local
  !YuP[2021-04] Changed to lfield

  real(sp) :: RPG1,RPG2, xyplotmax
  character(64) :: tt_

  data nconskp /2/

!..................................................................
!     frplt="enabled":
!     This routine plots out the contours (flux surfaces) on
!     which the calculations are done and it plots out some of the
!     birth points of the neutral beam source.
!     frplt="plotwrit":
!     Also outputs points to ascii file freya_points.txt.
!     frplt="write_op":
!     No plotting, just output to ascii file freya_points.txt.
!..................................................................

  if (.not.lroot) return
! make plots on mpirank.eq.0 only

  if (noplots == "enabled1") return

  if (noplots /= "enabled1" .and. n > 0) then !YuP[2022-11-17] Added if()
    !In some cases frnfreya-->frplteq can be called at each time step.
    !Don't make this plot at every time step;
    !Plot only at those selected with nplt3d(i),
    !when n.eq.nplt3d(i), iplt3d becomes ne.0.
    iplt3d=0
    do i=1,nplota
      if(n == nplt3d(i)) then
        iplt3d=i
      endif
    enddo
    if (iplt3d == 0)then
      return
    endif
  endif  !YuP[2022-11-17]

  if (frplt == "disabled") return

  if (frplt == "write_op") goto 200 !Skip plotting but save data into freya_points.txt

  write(tt_,'(a,i3,a,i6,a,1pe11.4)')'Species k=',k, &
    ';  Time step n=',n, &
    ';  t(sec)=',timet
  !YuP[2018-01-24] added species identification k, for plots

!---- PLOTS in (R,Z) ---------------------------------------------------
  rmincon1=rmincon
  if(machine == "mirror") rmincon1=-rmaxcon

  if (zmaxcon > .5*(rmaxcon-rmincon1)) then
    delr=(rmaxcon-rmincon1)*.9/(2.*zmaxcon)
    zbot=.01 !.05
    ztop=.99 !.95
    rbot=.01+(.9-delr)/2.
    rtop=.99-(.9-delr)/2.
  else
    delz=(2.*zmaxcon)*.9/(rmaxcon-rmincon1)
    rbot=.01
    rtop=.99
    zbot=.01+(.9-delz)/2.
    ztop=.99-(.9-delz)/2.
  endif
  if (lserial) write(*,*)'frplteq: rbot,rtop,zbot,ztop',rbot,rtop,zbot,ztop
  CALL PGPAGE
  CALL PGSVP(rbot,rtop,zbot,ztop)
  RBOT=rmincon
  RTOP=rmaxcon*1.2 ! give 20% more outside of last surface
  if(machine == "mirror") then
    RBOT=-RTOP ! to plot left and right sides of flux surfaces
  endif
  ZBOT=zmincon
  ZTOP=zmaxcon
  CALL PGSWIN(rbot,rtop,zbot,ztop)
  CALL PGWNAD(rbot,rtop,zbot,ztop)  ! limits
  CALL PGBOX('BCNST',R40,0,'BCNST',R40,0)
  if(machine == "mirror") then
    CALL PGLAB('X (cms)','Z (cms)', 'NBI Deposition')
  else
    CALL PGLAB('Major radius (cms)','Vert height (cms)', &
               'NBI Deposition')
  endif
  CALL PGMTXT('B',R45,R40,R40,tt_) !YuP[2018-01-24] added 'Species k='
  xyplotmax=0. ! to set limits in (X,Y) plots
  do l=1,lrz,nconskp
    l1=l
    if (l1 > lrz-nconskp) l1=lrz
    call tdnflxs(l1)
    call dcopy(lfield,solr(1,lr_),1,tlorb1,1)
    call dcopy(lfield,solz(1,lr_),1,tlorb2,1)

    do j=1,lorbit(lr_)
      solr(j,lr_)=tlorb1(lorbit(lr_)+1-j)
      solz(j,lr_)=tlorb2(lorbit(lr_)+1-j)
    end do
    do j=1,lorbit(lr_)
      RTAB1(j)=solr(j,lr_)
      RTAB2(j)=solz(j,lr_)
    enddo
    CALL PGLINE(LORBIT(LR_),RTAB1,RTAB2)
    if(machine == "mirror") then
      CALL PGLINE(LORBIT(LR_),-RTAB1,RTAB2) !mirror area to the left of Z-axis
    endif

!       if eqsym.ne."none", still need to plot lower flux surface
    if (eqsym /= "none") then
      do j=1,lorbit(lr_)
        solz(j,lr_)=-solz(j,lr_)
      end do
      DO J=1,LORBIT(LR_)
        RTAB2(J)=SOLZ(J,LR_)
      ENDDO
      CALL PGLINE(LORBIT(LR_),RTAB1,RTAB2)
      if(machine == "mirror") then
        CALL PGLINE(LORBIT(LR_),-RTAB1,RTAB2) !mirror area to the left of Z-axis
      endif
    endif

    call dcopy(lfield,tlorb1,1,solr(1,lr_),1)
    call dcopy(lfield,tlorb2,1,solz(1,lr_),1)
  end do ! l=1,lrz,nconskp

  if(ncontr > 1) then
    ! YuP[2015/05/03] Add LCFS, if available
    ncontr_= min(ncontr,LFIELD)
    r_surf= MAXVAL(rcontr)
    xyplotmax= max(xyplotmax,r_surf)
    do ilim=1,ncontr_
      RTAB1(ilim)=rcontr(ilim)
      RTAB2(ilim)=zcontr(ilim)
    enddo
    CALL PGSLS(2) ! 2-> dashed
    CALL PGLINE(ncontr_,RTAB1,RTAB2)
    if(machine == "mirror") then
      CALL PGLINE(ncontr_,-RTAB1,RTAB2) !mirror area to the left of Z-axis
    endif
    CALL PGSLS(1) ! 1-> restore solid line
  endif
  if(nlimiter > 1) then
    ! YuP[2016] Add "last surface" (plasma border), if available
    nline= min(nlimiter,LFIELD)
    r_surf= MAXVAL(rlimiter)
    xyplotmax= max(xyplotmax,r_surf)
    do ilim=1,nline
      RTAB1(ilim)=rlimiter(ilim)
      RTAB2(ilim)=zlimiter(ilim)
    enddo
    CALL PGSLW(lnwidth*2) ! bold
    CALL PGLINE(nline,RTAB1,RTAB2)
    if(machine == "mirror") then
      CALL PGLINE(nline,-RTAB1,RTAB2) !mirror area to the left of Z-axis
    endif
    CALL PGSLW(lnwidth) ! restore
  endif

!..................................................................
!     Plot nfrplt birth points. These will all be projected onto
!     one poloidal cross-section.
!..................................................................

  iskip=1+ipts/nfrplt
  if (lserial) write(*,*)'frplteq: ipts,nfrplt,iskip',ipts,nfrplt,iskip
  if (iskip == 0) then
    if (lserial) write(*,*) 'frplteq: iskip=0, beam missing plasma? '
  else
    do i=1,ipts,iskip
      RPG1=RPTS(I)
      if(machine == "mirror") then
        RPG1=XPTS(I)
        !area to the left of Z-axis is included,
        ! so the horizontal axis is X
      endif
      RPG2=ZPTS(I)
      CALL PGPT1(RPG1,RPG2,17)
      xyplotmax= max(xyplotmax,RPG1) ! limits for plots in (X,Y)
    enddo
  endif

!---- PLOTS in (X,Y) (top view) -------------------------------------------
  rbot=.1
  rtop=.9
  CALL PGPAGE
  CALL PGSVP(rbot,rtop,rbot,rtop)
  RBOT=-rmaxcon
  RTOP= rmaxcon
  CALL PGSWIN(rbot,rtop,rbot,rtop)
  CALL PGWNAD(-xyplotmax,xyplotmax,-xyplotmax,xyplotmax) ! limits
  CALL PGBOX('BCNST',R40,0,'BCNST',R40,0)
  CALL PGLAB('X (cms)','Y (cms)', &
             'NBI Deposition')
  CALL PGMTXT('B',R45,R40,R40,tt_) !YuP[2018-01-24] added 'Species k='

  ! Plot circles for the largest and smallest FP surfaces.
  nline=LFIELD ! could be other number, but RTAB1 has LFIELD size
  r_surf=rpcon(lrz)  ! R radius of largest FP surf, outboard
  do iline=1,nline
    tora= (iline-1)*twopi/(nline-1)
    RTAB1(iline)= r_surf*cos(tora)
    RTAB2(iline)= r_surf*sin(tora)
  enddo
  CALL PGLINE(nline,RTAB1,RTAB2)
  r_surf=rmcon(lrz)  ! R radius of largest FP surf, inboard
  do iline=1,nline
    tora= (iline-1)*twopi/(nline-1)
    RTAB1(iline)= r_surf*cos(tora)
    RTAB2(iline)= r_surf*sin(tora)
  enddo
  CALL PGLINE(nline,RTAB1,RTAB2)
  r_surf=rpcon(1)  ! R radius of smallest FP surf, outboard
  do iline=1,nline
    tora= (iline-1)*twopi/(nline-1)
    RTAB1(iline)= r_surf*cos(tora)
    RTAB2(iline)= r_surf*sin(tora)
  enddo
  CALL PGLINE(nline,RTAB1,RTAB2)
  r_surf=rmcon(1)  ! R radius of smallest FP surf, inboard
  do iline=1,nline
    tora= (iline-1)*twopi/(nline-1)
    RTAB1(iline)= r_surf*cos(tora)
    RTAB2(iline)= r_surf*sin(tora)
  enddo
  CALL PGLINE(nline,RTAB1,RTAB2)

  if(ncontr > 1) then
    ! YuP[2016] Add "last surface" (plasma border), if available
    nline=LFIELD ! could be other number, but RTAB1 has LFIELD size
    r_surf= MAXVAL(rcontr)
    do iline=1,nline
      tora= (iline-1)*twopi/(nline-1)
      RTAB1(iline)= r_surf*cos(tora)
      RTAB2(iline)= r_surf*sin(tora)
    enddo
    CALL PGSLS(2) ! 2-> dashed
    CALL PGLINE(nline,RTAB1,RTAB2)
    CALL PGSLS(1) ! 1 - solid
  endif
  if(nlimiter > 1) then
    ! YuP[2016] Add "last surface" (plasma border), if available
    nline=LFIELD ! could be other number, but RTAB1 has LFIELD size
    r_surf= MAXVAL(rlimiter)
    do iline=1,nline
      tora= (iline-1)*twopi/(nline-1)
      RTAB1(iline)= r_surf*cos(tora)
      RTAB2(iline)= r_surf*sin(tora)
    enddo
    CALL PGSLW(lnwidth*2) ! bold
    CALL PGLINE(nline,RTAB1,RTAB2)
    CALL PGSLW(lnwidth) ! restore
  endif

!..................................................................
!     Plot nfrplt birth points. These will all be projected onto
!     one poloidal cross-section.
!..................................................................

  iskip=1+ipts/nfrplt
  if (iskip == 0) then
    if (lserial) write(*,*) 'frplteq: iskip=0, beam missing plasma? '
  else
    do i=1,ipts,iskip
      RPG1=XPTS(I)
      RPG2=YPTS(I)
      CALL PGPT1(RPG1,RPG2,17)
    enddo
  endif

!--------------------------------------------------------------------

200 continue ! to skip plots

  if (frplt == "plotwrit" .or. frplt == "write_op") then

    if(k <= 9)then !YuP[2021-07-13] Added species number into filename
      write(tt_,'(a,i1)')  '_species',k
    else
      if (lserial) write(*,*)'Writing Freya birth points: max 9 species'
    endif
    open(unit=19,file='freya_points'//trim(tt_)//'.txt', &
         status="replace")
    write(19,1000) &
         'Freya birth points: pnt number,x,y,Z,R,vx,vy,vz (cgs)'
    do i=1,ipts
      write(19,1001) i,xpts(i),ypts(i),zpts(i),rpts(i), &
        vx(i),vy(i),vz(i)
    enddo
1000 format(a)
1001 format(i7,1x,7ES12.4E2)
    close(19)

  endif  ! On frplt

  return
end subroutine frplteq

end module frplteq_mod
