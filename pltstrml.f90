module pltstrml_mod
  use aminmx_mod, only: aminmx
  use bcast_mod, only: bcast
  use bsl_mod, only: bsl
  use bsu_mod, only: bsu
  use coefmidt_mod, only: coefmidt
  use coefstup_mod, only: coefstup
  use pack21_mod, only: pack21
  use pltcont_mod, only: pgfunc1
  implicit none
  private
  public :: pltstrml

contains

subroutine pltstrml
  use param_m
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use dist_m
  use equil_m
  use fpcoef_m
  use mpi_m
  use plot_m
  use solver_m
  use trans_m
  use work_m
  integer :: i, icend, inc, is, j, jc, jcs, jjcs, js, k, kmax, kmin, ku, luf, m, mau, &
    mcont, nc
  real(dp) :: admin, cn1, cn2, cn3, cx1, cx2, cx3, dcontr, dmax, dmaxr, dmin, dminr, &
    p15, p845, pltlimmm, rr, smaxr, sminr, swwmax, swwmin, t0t, xmaxq
!

!     This routine plots streamlines of the steady state phase
!     flow. Since the steady state solution does not represent
!     the divergence of the gradient of a function throughout the
!     domain but is sliced into thirds by the pass/trapped
!     boundary, the problem is done three times, once in the
!     passing region, then the co-passing region and then the
!     trapped region. The contours of the resulting functions
!     will represent the stream lines of the flow at steady
!     state only in each of the regions. The contours lines
!     should represent the tangent to the vector field plotted
!     in routine pltvec when all physical processes are
!     included and when the problem is at steady state.
!
!     Modified from Graflib to pgplot calls by Yuri Petrov, 090727,
!     using PGPLOT + GRAFLIBtoPGPLOT.f routines (put in pltmain.f90).
!     YuP[2018-01-04] Adjusted, to make plots of streamlines.
!
  include 'advnce.h'

  integer :: pltcase
  character(64) :: tt_
  character(64) :: tx_,ty_

  real(sp) :: RILIN !-> For PGPLOT (text output positioning)

!     PASSING ARRAYS TO PGFUNC1, FOR PGPLOT PGCONX:
  real(sp) :: xpt,ypt
  real(sp) :: RXMAXQ
  real(sp) :: RCONT(NCONTA), RTEMP1(iymax,jx), RXPTS(2), RYPTS(2)
!     wx IS V-NORM ARRAY, wy IS THETA ARRAY.  TYPE REAL.
  real(sp) :: RTAB1(iymax),RTAB2(iymax) ! local
  !YuP[2021-03-11] Changed iy-->iymax in declarations
  !(just in case if iy is changed by iy=iy_(l_) somewhere)
  real(sp) :: R40=0.,R41=1.
  real(sp) :: R46=6.,R47=7.,R48=8.,R49=9.
  real(sp) :: R4P2=.2,R4P8=.8,R4P65=.65,R4P9=.9,R4MP2=-.2

  if (.not.lroot) return
! make plots on mpirank.eq.0 only

  if (noplots == "enabled1") return

  mcont=32 !60 !YuP: looks like, from setup below,
           !     it should be at least 32
           ! If too many, there will be a mess on the plot
           ! from printing values of contour levels.

  if(allocated(wxpg)) then
    ! wx and wy are already allocated => do nothing
  else ! Not allocated yet
    allocate(wxpg(jx))
    allocate(wypg(iymax))
  endif

  if (mcont > nconta) stop 'in pltcont'

!     Streamlines are plotted in x (=u/vnorm)-space.
!     pltlim and pltlimm are used to limit region of plot to x.lt.1.

  write(t_,5000)
5000 format("Stream Function of Steady State Phase Flow")
  tt_=trim(t_) ! for the title, above plot

  do k=1,ngen !----------------------------------------------

!-----YuP[2018-01-08] revised to match cqlinput_help:
!**    pltlim= "disabled",  plots versus x (u/vnorm) from
!**                    x=0. to 1. (default:pltlim="disabled",pltlimm=1.)
!**            "x",    plot 1d and 2d plots versus x
!**                    from 0. to pltlimm.
!**            "u/c",  plot 1d and 2d plots versus u/c
!**                    from 0. to pltlimm.
!**            "energy", plot 1d plots verus energy (kev)
!**                    from 0. to pltlimm (kev).
!yup                   BUT, for 2d plots, use u/c units, not keV
    if (pltlim == "disabled") then ! whole range in x(j)
      jxpg=jx
      xmaxq=x(jxpg)
      tx_='v_parallel (u/vnorm)'
      ty_='v_perp (u/vnorm)'
    elseif (pltlim == 'u/c' .or. pltlim == 'energy') then
      if (pltlim == 'u/c') then
        pltlimmm=pltlimm
      else ! pltlim.eq.'energy'
        pltlimmm=sqrt((1.+pltlimm/restmkev)**2-1.)
      endif
      jxpg=min(luf(pltlimmm,uoc,jx),jx)
      xmaxq=uoc(jxpg)
      tx_='v_parallel (u/c)'
      ty_='v_perp (u/c)'
    elseif (tandem == "enabled" .and. fmass(k) > 1.e-27) then
      jxpg=jlwr
      xmaxq=xlwr
      tx_='v_parallel (u/vnorm)'
      ty_='v_perp (u/vnorm)'
    else ! 'x'
      pltlimmm=pltlimm
      jxpg=min(luf(pltlimmm,x,jx),jx)
      xmaxq=x(jxpg)
      tx_='v_parallel (u/vnorm)'
      ty_='v_perp (u/vnorm)'
    endif

    if (pltlim == 'u/c' .or. pltlim == 'energy') then
      do j=1,jxpg
        tam1(j)=x(j)/cnorm
      enddo
    else
      do j=1,jxpg
        tam1(j)=x(j)
      enddo
    endif

    call coefstup(k)
!
!     The coefficients of the equation are currently defined on the
!     same mesh as the distribution function f. The fluxes are best
!     defined (from the point of view of differencing and particle
!     conservation) on mid meshpoints. We undertake here to
!     interpolate the coefficients as needed to either (i,j+1/2)
!     (velocity flux) or to (i+1/2,j) (theta flux).
!     Finally to enforce boundary conditions (zero flux in general
!     except at the pass/trapped boundary) certain coefficients
!     are zeroed out or suitably averaged at specific mesh points.
!     The numbers 1,2,3 appearing in the calls below signify
!     which coefficient is being treated.
!
!     the theta flux..
!
    call coefmidt(dd,1)
    call coefmidt(de,2)
    call coefmidt(df,3)
    call bcast(temp5(0,0),zero,iyjx2)
!
!     In the case implct .eq. "disabled" copy the former values
!     of the distribution function into temporary arrays.
!
    if (implct == "disabled") then
      call dcopy(iyjx2,fxsp(0,0,k,lfxsp_),1,temp1(0,0),1)
      call dcopy(iyjx2,f(0,0,k,l_),1,temp2(0,0),1)
    endif
!
!     Now proceed with the integration over H
!
    if (implct == "enabled") then
!
!     initialization..
!
      do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
        temp4(i,1)=(hfi(i,1)+hfi(i-1,1))*.5*dxp5(1)
      end do
!
!     Now complete the integration for all x(j)
!
      do j=2,jx-1
        do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
          temp4(i,j)=(hfi(i,j)+hfi(i-1,j))*.5*dxp5(j) &
            +temp4(i,j-1)
        end do
      end do
    else
!
!     initialization..
!
      do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
        temp4(i,1)=(hfu(i,1)+hfu(i-1,1))*.5*dxp5(1)
      end do
!
!     Now complete the integration for all x(j)
!
      do j=2,jx-1
        do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
          temp4(i,j)=(hfu(i,j)+hfu(i-1,j))*.5*dxp5(j) &
            +temp4(i,j-1)
        end do
      end do
    endif
!
!     Patch in values at the pass/trapped boundary to keep
!     the contour plotter happy..
!
    do j=1,jx
      temp4(itl,j)=temp4(itl-1,j)
      temp4(itu,j)=temp4(itu+1,j)
    end do
!
    do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
      temp4(i,jx)=temp4(i,jx-1)
    end do
!
!     patch in a value at x=0
!
    do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
      temp4(i,1)=temp4(1,1)
    end do
    do i=iyh+1,itu-1
      do j=1,jx
        temp4(i,j)=temp4(iy_(l_)+1-i,j) !YuP[2021-03-11] iy-->iy_(l_)
      end do
    end do

!     This completes the definition of the function.
!     Determine maximum an minimum values in each of the
!     three regions.
!
    cn1=temp4(1,1)
    cx1=temp4(1,1)
    cx2=cx1
    cx3=cx1
    cn2=cn1
    cn3=cn1

    do j=2,jx
      call aminmx(temp4(1,j),1,itl,1,swwmin,swwmax,kmin,kmax)
      cn1=min(cn1,swwmin)
      cx1=max(cx1,swwmax)
!-sww do 60 i=1,itl
!-sww if (cn1 .gt. temp4(i,j)) cn1=temp4(i,j)
!-sww if (cx1 .lt. temp4(i,j)) cx1=temp4(i,j)
!-sww60continue
      do i=itl+1,iyh
        if (cn2 > temp4(i,j)) cn2=temp4(i,j)
        if (cx2 < temp4(i,j)) cx2=temp4(i,j)
      end do
      call aminmx(temp4(itu+1,j),1,iy_(l_)-itu,1, &
                   swwmin,swwmax,kmin,kmax)
      !YuP[2021-03-11] iy-->iy_(l_)
      cn3=min(cn3,swwmin)
      cx3=max(cx3,swwmax)
!-sww do 62 i=itu+1,iy
!-sww if (cn3 .gt. temp4(i,j)) cn3=temp4(i,j)
!-sww if (cx3 .lt. temp4(i,j)) cx3=temp4(i,j)
!-sww62continue
    end do
!
!     Scale the distribution fn. in each region
!     so that it's maximum is 1.
!
    do j=1,jx
      do i=1,itl
        temp4(i,j)=1.-(temp4(i,j)-cn1)/(cx1-cn1)
      end do
    end do

    do j=1,jx
      do i=itl+1,itu-1
        temp4(i,j)=1.-(temp4(i,j)-cn2)/(cx2-cn2)
      end do
      do i=itu,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
        temp4(i,j)=1.-(temp4(i,j)-cn3)/(cx3-cn3)
      end do
    end do
!
!     determine x-parallel and x-perp mesh
!
!BobH990608:Is there a problem here with getting desired data into tem5?
!           I.E., is temp4(0,*) temp4(*,0) wanted?
    call pack21(temp4,0,iyp1,0,jxp1,tem5,iymax,jx) !
                   !YuP[2021-03-11] iy-->iymax
!
!
!     determine the contour step size

    p15=.15
    dmaxr=log(p15)
    dminr=log(constr)
    dcontr=(dmaxr-dminr)/30.
    cont(1)=dmaxr
    do m=2,30
      cont(m)=cont(m-1)-dcontr
    end do
    do m=1,30
      cont(m)=1.-exp(cont(m))
    end do
    p845=.845
    smaxr=log(p845)
    sminr=log(constr)
    dcontr=(smaxr-sminr)/float(mcont-30)
    cont(31)=smaxr
    do m=32,mcont
      cont(m)=cont(m-1)-dcontr
    end do
    do ku=31,mcont
      cont(ku)=exp(cont(ku))
    end do

    if (pi > 3.) go to 603
    mau=mcont/3
    if (mau > jx) mau=jx
    inc=jx/mau
    cont(1)=temp5(itl+2,3)
    do nc=2,mau
      is=3+(nc-1)*inc
      if (is > jx) cycle
      cont(nc)=temp5(itl+2,is)
    end do
    cont(1)=temp5(iyh-1,3)
    do nc=2,mau
      is=3+(nc-1)*inc
      if (is > jx) cycle
      cont(nc)=temp5(iyh-1,is)
    end do
603 continue

    dmin=0.d0
    dmax=0.d0
    DO J=1,jxpg
      DO I=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
        DMIN=MIN(temp1(I,J),DMIN)
        DMAX=MAX(temp1(I,J),DMAX)
        RTEMP1(I,J)=temp4(I,J) ! the cont() levels of this function
        ! will be plotted.
      ENDDO
    ENDDO
    admin=abs(dmin)

    DO J=1,jxpg
      wxpg(J)=TAM1(J)
    ENDDO
    DO I=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
      wypg(I)=y(I,L_)
    ENDDO
    DO JS=1,mcont
      RCONT(JS)=CONT(JS)
    ENDDO
    iypg=iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
    RXMAXQ=XMAXQ

    CALL PGPAGE ! new page for each k
    CALL PGSVP(R4P2,R4P8,R4P65,R4P9)
    IF ( RXMAXQ == 0. ) THEN
      RXMAXQ=1.
    ENDIF
    CALL PGSWIN(-RXMAXQ,RXMAXQ,0.,RXMAXQ)
    CALL PGBOX('BCNST',R40,0,'BCNST',R40,0)
    CALL PGLAB(tx_,ty_,tt_)

    t0t=sin(thb(l_))/cos(thb(l_))  ! PLOT t-p boundary (ZOW cone)
    if (t0t < 1.) then
      RXPTS(1)=0.
      RYPTS(1)=0.
      RXPTS(2)=XMAXQ
      RYPTS(2)=XMAXQ*T0T
      CALL PGLINE(2,RXPTS,RYPTS)
      RXPTS(2)=-XMAXQ
      CALL PGLINE(2,RXPTS,RYPTS)
    else
      RXPTS(1)=0.
      RYPTS(1)=0.
      RXPTS(2)=XMAXQ/T0T
      RYPTS(2)=XMAXQ
      CALL PGLINE(2,RXPTS,RYPTS)
      RXPTS(2)=-XMAXQ/T0T
      CALL PGLINE(2,RXPTS,RYPTS)
    endif

    !plot v=vnorm line
    if (pltlim == 'u/c' .or. pltlim == 'energy') then
      do i=1,iymax
        RTAB1(i)= coss(i,lr_)/cnorm ! v_par/c  (cnorm is c/vnorm)
        RTAB2(i)= sinn(i,lr_)/cnorm ! v_perp/c
      enddo
    else ! v/vnorm units
      do i=1,iymax
        RTAB1(i)= coss(i,lr_) ! v_par/vnorm
        RTAB2(i)= sinn(i,lr_) ! v_perp/vnorm
      enddo
    endif
    CALL PGLINE(iymax,RTAB1,RTAB2) ! v=vnorm line (or v=vnorm/c)
    !YuP[2021-03-11] Changed iy-->iymax
    !(just in case if iy is changed by iy=iy_(l_) somewhere)

    !plot v=vth line, for the k-th gen. species
!..................................................................
!     Note: the do loop below uses vth(),
!     vth is the thermal velocity =sqrt(T/m) (at t=0 defined in ainpla).
!     But, T==temp(k,lr) can be changed in profiles.f90,
!     in case of iprote (or iproti) equal to "prbola-t" or "spline-t"
!..................................................................
    if (pltlim == 'u/c' .or. pltlim == 'energy') then
      do i=1,iymax
        RTAB1(i)= (vth(k,lr_)/clight)*coss(i,lr_) ! vth_par/c
        RTAB2(i)= (vth(k,lr_)/clight)*sinn(i,lr_) ! vth_perp/c
      enddo
    else ! v/vnorm units
      do i=1,iymax
        RTAB1(i)= (vth(k,lr_)/vnorm)*coss(i,lr_) ! vth_par/vnorm
        RTAB2(i)= (vth(k,lr_)/vnorm)*sinn(i,lr_) ! vth_perp/vnorm
      enddo
    endif
    !YuP[2021-03-11] Changed iy-->iymax
    !(just in case if iy is changed by iy=iy_(l_) somewhere)
    ! Five different line styles are available:
    ! 1 (full line), 2 (dashed), 3 (dot-dash-dot-dash), 4 (dotted),
    CALL PGSLS(4)
    CALL PGLINE(iymax,RTAB1,RTAB2) ! v=vth line
    CALL PGSLS(1) ! 1-> restore solid line
    CALL PGSLW(lnwidth) !lnwidth=3 line width in units of 0.005
    !--------------------------------------------------------
    CALL PGCONX(RTEMP1,iymax,jx,1,iymax,1,jxpg,RCONT,mcont,PGFUNC1)
    !subr.PGFUNC1(VISBLE,yplt,xplt,zplt) uses wx,wy,iiy,jxq from plot_m
    !--------------------------------------------------------
    !YuP[2021-03-11] Changed iy-->iymax
    !(just in case if iy is changed by iy=iy_(l_) somewhere)
    !Add some text on the plot:
    CALL PGSCH(R41) !(1.) ! set character size; default is 1. !YuP[2019-10-28]
    write(t_,5001) k
5001 format("Species number k=",i3)
    CALL PGMTXT('B',R46,R40,R40,t_)
    write(t_,150) n,timet
150 format("time step n=",i5,5x," time=",1pe10.2," secs")
    CALL PGMTXT('B',R47,R40,R40,t_)
    rr=rpcon(lr_) !rovera(lr_)*radmin  ! YuP[03-2016] changed to rpcon
    write(t_,151) rovera(lr_),rr
151 format( "r/a=",1pe10.3,5x," radial position (R)=",1pe12.4," cm")
    CALL PGMTXT('B',R48,R40,R40,t_)
    write(t_,153) rya(lr_), rpcon(lr_), lr_
153 format( "rya=",1pe10.3,5x," R=rpcon=",1pe10.3," cm,  Surf#",i4)
    CALL PGMTXT('B',R49,R40,R40,t_)
    ! print contour values under the plot:
    do js=1,mcont
      tempcntr(js)=cont(js)
    enddo
    write(t_,560)
560 format("Contour values:")
    RILIN=11.
    CALL PGMTXT('B',RILIN,R4MP2,R40,t_)
    jjcs=0
    do jcs=1,mcont,4
      jjcs=jjcs+1
      if(jjcs <= 20)then ! YuP[2020-08-14] Limit on printout
        write(t_,570) (tempcntr(jc),jc=jcs,min(jcs+3,mcont))
        if ((mcont/4)*4 /= mcont .and. mcont-jcs <= 2) then
          icend=4 * 16 + 1
          t_(icend:icend)="$"
        endif
        RILIN=RILIN+1.
        CALL PGMTXT('B',RILIN,R4MP2,R40,t_)
      endif
    enddo

    CALL PGSLS(1) ! restore: solid line
    CALL PGSLW(lnwidth) ! restore linewidth
    CALL PGSCH(R41) ! recover default 1.0 fontsize

  end do ! k species ------------------------------------------

570 format(4(1pe16.6))

  return
end subroutine pltstrml

end module pltstrml_mod
