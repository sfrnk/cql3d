module pltvec_mod
  use aminmx_mod, only: aminmx
  use bcast_mod, only: bcast
  use bsl_mod, only: bsl
  use bsu_mod, only: bsu
  use coefefad_mod, only: coefefad
  use coeffpad_mod, only: coeffpad
  use coefmidt_mod, only: coefmidt
  use coefmidv_mod, only: coefmidv
  use coefrfad_mod, only: coefrfad
  use coefstup_mod, only: coefstup
  use diagentr_mod, only: gfi, gfu
  use pltvectr_mod, only: pltvectr
  use prppr_mod, only: prppr
  implicit none
  private
  public :: pltvec

contains

subroutine pltvec(lefct)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use dist_m
  use fpcoef_m
  use plot_m
  use trans_m
  use work_m
  use param_m, only: dp, sp
  integer :: lefct
  integer :: i, ipxjpx, j, k, kmax, kmin
  real(dp) :: pltlimmm, rhead, rhlog, rhmax, rhmaxsww, rhmin, rhminsww, rhscale, t0t, &
    veclen, veclnth0, xll, xlu, xmaxq, xpl, xpu, xrf

!...................................................................
!     Plots fluxes with arrows..
!...................................................................

  save

  character(8) :: target
  real(sp) :: RILIN
  real(sp) :: RPG1
  real(sp) :: RPGX(2),RPGY(2)
  real(sp) :: R40=0.,R4P2=.2,R4P25=.25,R4P5=.5
  real(sp) :: R4P8=.8,R4P65=.65,R4P9=.9

  real(dp) :: xh(jpxy,ipxy),yh(jpxy,ipxy) !YuP[2020-12-17] added working array,
     ! to avoid overwriting xtail,ytail arrays

  include 'advnce.h'

!...................................................................
!     vector plot for fluxes (x-par,x-perp) coordinates
!...................................................................

!BH011228 Modifications for plotting with PGPLOT,  011228.

  if (noplots == "enabled1") return

  veclnth0=2./jpxy

  do k=1,ngen
    if (tandem == "enabled" .and. k == kionn) then
      xll=-xlwr
      xlu=xlwr
      xpl=0.
      xpu=xlwr
      veclen=xlwr*veclnth0*veclnth
      xmaxq=xlwr
      target="ionmesh"
    else
      xll=-xmax
      xlu=xmax
      xpl=0.
      xpu=xmax
      veclen=xmax*veclnth0*veclnth
      xmaxq=xmax
      target="mainmesh"
    endif

!     If pltlim.ne."disabled", then plot in xpar,xprp-space up
!     to appropriate limit:
    if (pltlim /= "disabled") then
      if (pltlim == 'x') then
        pltlimmm=pltlimm
      elseif (pltlim == 'u/c') then
        pltlimmm=pltlimm*cnorm
      elseif (pltlim == 'energy') then
        pltlimmm=sqrt((1.+pltlimm/restmkev)**2-1.)*cnorm
      endif
      xll=-pltlimmm
      xlu=pltlimmm
      xpl=0.
      xpu=pltlimmm
      veclen=pltlimmm*veclnth0*veclnth
      xmaxq=pltlimmm
    endif

    CALL PGSVP(R4P2,R4P8,R4P25,R4P5)
    RILIN=5.
!
    call bcast(da,zero,iyjxp1)
    call bcast(db,zero,iyjxp1)
    call bcast(dc,zero,iyjxp1)
    call bcast(dd,zero,iyp1jx)
    call bcast(de,zero,iyp1jx)
    call bcast(df,zero,iyp1jx)
    if (lefct == 1) go to 50    !collisions
    if (lefct == 2) go to 60    !electric field
    if (lefct == 3) go to 80    !rf
    if (lefct == 4) go to 100   !total
50  call coeffpad(k)
    CALL PGPAGE
    write(t_,200) k
    CALL PGMTXT('B',RILIN,R40,R40,t_)
    go to 120
60  if (abs(elecfld(lr_)) < 1.e-09) cycle
    call coefefad(k)

    CALL PGPAGE
    write(t_,210) k
    CALL PGMTXT('B',RILIN,R40,R40,t_)
    go to 120
80  continue ! Flux from RF only
    xrf=0.
    if (n < nonrf(k) .or. n >= noffrf(k)) go to 90
    call coefrfad(k,xrf)
90  continue
    if (xrf > 0.) then
      CALL PGPAGE
      write(t_,220) k
      CALL PGMTXT('B',RILIN,R40,R40,t_)
    endif
    go to 120
100 continue ! Total flux
    call coefstup(k)
    CALL PGPAGE
    write(t_,230) k
    CALL PGMTXT('B',RILIN,R40,R40,t_)

120 continue ! exit/continue handle

    !YuP[2020-10-26] Add this text on each type of flux plot:
    write(t_,231) !"(bottom linear, top logrithmic length of flux vector)"
    RILIN=RILIN+1.
    CALL PGMTXT('B',RILIN,R40,R40,t_)

    RILIN=RILIN+2.
    write(t_,398) n,timet,rovera(lr_)
    CALL PGMTXT('B',RILIN,R40,R40,t_)

200 format("species no.",i2,5x,"Flux Due to Coulomb Collisions")
210 format("species no.",i2,5x,"Flux Due to Electric Field")
220 format("species no.",i2,5x,"Flux Due to RF Diffusion")
230 format("species no.",i2,5x,"Total Flux in Velocity Space")
231 format("(bottom linear, top logrithmic length of flux vector)")

398 format("n=",i4,3x,"time=",1pe13.6," secs","   r/a=",1pe10.4)

!...................................................................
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
!     first the velocity flux coefficients for gfi..
!...................................................................

    call coefmidv(da,1)
    call coefmidv(db,2)
    call coefmidv(dc,3)

!...................................................................
!     the theta flux coefficients for hfi..
!...................................................................

    call coefmidt(dd,1)
    call coefmidt(de,2)
    call coefmidt(df,3)

    if (lefct == 3 .and. xrf == 0) cycle
    call bcast(temp5(0,0),zero,iyjx2)
    call bcast(temp4(0,0),zero,iyjx2)
!        In the following, tam2 and tam3 are the code fluxes Gamma_x and
!          sin(theta)*Gamma_theta interpolated onto the code mesh
!          x,theta.  temp5 and temp4 are the parallel and perpendicular
!          components of Gamma, respectively, on the x,theta-mesh.
    if (implct == "enabled") then
      do i=2,iy_(l_)-1 !YuP[2021-03-12] iy-->iy_(l_) in many places
        do j=2,jxm1
          tam2(j)=-(gfi(i,j,k)+gfi(i,j-1,k))*.5/xsq(j)
          tam3(j)=-(hfi(i,j)+hfi(i-1,j))*.5*xi(j)
          temp5(i,j)=tam2(j)*coss(i,l_)-tam3(j)
          temp4(i,j)=tam2(j)*sinn(i,l_)+tam3(j)/tann(i,l_)
        end do
      end do

    else
      temp1(0:iy_(l_)+1,0:jx+1)=f_(0:iy_(l_)+1,0:jx+1,k,l_)
      temp2(0:iy_(l_)+1,0:jx+1)=fxsp(0:iy_(l_)+1,0:jx+1,k,lfxsp_)
      do j=2,jxm1
        do i=2,iy_(l_)-1
          temp6(i,j)=-(gfu(i,j,k)+gfu(i,j-1,k))*.5/xsq(j)
        end do
      end do
      call dcopy(iyjx2,temp2(0,0),1,temp1(0,0),1)
      call dcopy(iyjx2,f(0,0,k,l_),1,temp2(0,0),1)
      do i=2,iy_(l_)-1
        do j=2,jxm1
          tam3(j)=-(hfu(i,j)+hfu(i-1,j))*.5*xi(j)
          temp5(i,j)=temp6(i,j)*coss(i,l_)-tam3(j)
          temp4(i,j)=temp6(i,j)*sinn(i,l_)+tam3(j)/tann(i,l_)
        end do
      end do
    endif
    do j=1,jx
      temp5(itl,j)=temp5(itl-1,j)
      temp5(itu,j)=temp5(itu+1,j)
      temp4(itl,j)=temp4(itl-1,j)
      temp4(itu,j)=temp4(itu+1,j)
    end do

!
!     Above gives flux flux_par(u,theta) ~ temp5, flux_perp ~ temp4.
!     The following calls to prppr and dcopy put
!     flux_par into xhead, flux_perp into yhead, on an x,y-grid.

    call dcopy(iyjx2,temp5(0,0),1,temp3(0,0),1) !temp5-->temp3

    call prppr(target,"norm",xll,xlu,xpl,xpu) !uses temp3; makes fpn

    ipxjpx=jpxy*ipxy
    call dcopy(ipxjpx,fpn,1,xhead,1)

    call dcopy(iyjx2,temp4(0,0),1,temp3(0,0),1)

    call prppr(target,"norm",xll,xlu,xpl,xpu) !uses temp3; makes fpn

    call dcopy(ipxjpx,fpn,1,yhead,1)

    do i=1,ipxy
      do j=1,jpxy
        xtail(j,i)=xpar(j)
        ytail(j,i)=xperp(i)
      end do
    end do
    xh(:,:)=xhead(:,:) !YuP[2020-12-17] Save. xhead can be adjusted below
    yh(:,:)=yhead(:,:) !YuP[2020-12-17] Save. yhead can be adjusted below

    !------- LOWER plot (linear scale for arrows) --------------
    RPG1=xmaxq
    CALL PGSWIN(-RPG1,RPG1,R40,RPG1)
    CALL PGBOX('BCNST',R40,0,'BCNST',R40,0)
    if (pltlim == 'u/c') then
      write(t_,10184)
    elseif (pltlim == 'energy') then
      write(t_,10185)
    else
      write(t_,10186)
    endif
10184 format("u/c")
10185 format("energy (keV)")
10186 format("u/unorm")
    CALL PGLAB('Parallel '//t_,'Perp '//t_,' ')
!     Plot vector field, vector lengths proportional to |flux|:

    call pltvectr(xtail,ytail,xhead,yhead,jpxy,ipxy,veclen, &
                 noplots)  ! here: LOWER plot - lin.scale

    xhead(:,:)=xh(:,:) !YuP[2020-12-17] restore. xhead could be adjusted above
    yhead(:,:)=yh(:,:) !YuP[2020-12-17] restore. yhead could be adjusted above

    !---> Plot trap-pass boundary
    t0t=sin(thb(l_))/cos(thb(l_))
    if (t0t < 1.) then
      RPGX(1)=0.
      RPGY(1)=0.
      RPGX(2)=xmaxq
      RPGY(2)=xmaxq*t0t
      CALL PGLINE(2,RPGX,RPGY)
      RPGX(2)=-xmaxq
      CALL PGLINE(2,RPGX,RPGY)
    else
      RPGX(1)=0.
      RPGY(1)=0.
      RPGX(2)=xmaxq/t0t
      RPGY(2)=xmaxq
      CALL PGLINE(2,RPGX,RPGY)
      RPGX(2)=-xmaxq/t0t
      CALL PGLINE(2,RPGX,RPGY)
    endif

    !------- TOP plot (log() scale for arrows) --------------
    rhmin=ep90
    rhmax=-ep90
    do i=1,ipxy
      do j=1,jpxy
        rheads(j)=sqrt(xhead(j,i)**2+yhead(j,i)**2)+em90
      enddo
      call aminmx(rheads,1,jpxy,1,rhminsww,rhmaxsww,kmin,kmax)
      rhmin=min(rhmin,rhminsww)
      rhmax=max(rhmax,rhmaxsww)
    enddo
    if (rhmin < rhmax*contrmin) rhmin=rhmax*contrmin
    rhscale=log(rhmax)-log(rhmin)
    do i=1,ipxy
      do j=1,jpxy
        rhead=em90+sqrt(xhead(j,i)**2+yhead(j,i)**2)
        rhlog=log(rhead)+rhscale
        if (rhlog < 0.) rhlog=0.
        xhead(j,i)=xhead(j,i)*rhlog/rhead
        yhead(j,i)=yhead(j,i)*rhlog/rhead
      end do
    end do

    CALL PGSVP(R4P2,R4P8,R4P65,R4P9)
    RPG1=xmaxq
    CALL PGSWIN(-RPG1,RPG1,R40,RPG1)
    CALL PGBOX('BCNST',R40,0,'BCNST',R40,0)
    if (pltlim == 'u/c') then
      write(t_,10184)
    elseif (pltlim == 'energy') then
      write(t_,10185)
    else
      write(t_,10186)
    endif
    CALL PGLAB(' ','Perp '//t_,' ')
!     Plot vector field, vector lengths proportional to log(abs(flux)),
!     from max(abs(flux)) to contrmin*max(abs(flux)):
    call pltvectr(xtail,ytail,xhead,yhead,jpxy,ipxy, &
         veclen,noplots) !here: Top plot: log scale for arrows

    xhead(:,:)=xh(:,:) !YuP[2020-12-17] restore. xhead could be adjusted above
    yhead(:,:)=yh(:,:) !YuP[2020-12-17] restore. yhead could be adjusted above

    !---> Plot trap-pass boundary
    t0t=sin(thb(l_))/cos(thb(l_))
    if (t0t < 1.) then
      RPGX(1)=0.
      RPGY(1)=0.
      RPGX(2)=xmaxq
      RPGY(2)=xmaxq*t0t
      CALL PGLINE(2,RPGX,RPGY)
      RPGX(2)=-xmaxq
      CALL PGLINE(2,RPGX,RPGY)
    else
      RPGX(1)=0.
      RPGX(2)=xmaxq/t0t
      RPGY(1)=0.
      RPGY(2)=xmaxq
      CALL PGLINE(2,RPGX,RPGY)
      RPGX(2)=-xmaxq/t0t
      CALL PGLINE(2,RPGX,RPGY)
    endif

  end do ! k=1,ngen
  return
end subroutine pltvec

end module pltvec_mod
