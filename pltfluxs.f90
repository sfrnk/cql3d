module pltfluxs_mod
  use aminmx_mod, only: aminmx
  use bcast_mod, only: bcast
  use bsl_mod, only: bsl
  use bsu_mod, only: bsu
  use coefefad_mod, only: coefefad
  use coefegad_mod, only: coefegad
  use coeffpad_mod, only: coeffpad
  use coefload_mod, only: coefload
  use coefmidt_mod, only: coefmidt
  use coefmidv_mod, only: coefmidv
  use coefrfad_mod, only: coefrfad
  use coefstup_mod, only: coefstup
  use coefsyad_mod, only: coefsyad
  use diagentr_mod, only: gfi
  use pltgpcv_mod, only: gpcv2d, gswd2d
  implicit none
  private
  public :: pltfluxs

contains

subroutine pltfluxs
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use dist_m
  use equil_m
  use fpcoef_m
  use trans_m
  use work_m
  use mpi_m
  use param_m, only: dp, sp
  integer :: i, iii, iu, j, jxq, k, kk, kkk, kmax, kmin, luf, midtrp
  real(dp) :: emax, emin, fmax, fmin, pltlimmm, rr, trpmd, xmaxq, xrf, xu

!...................................................................
!     Plots velocity (momentum-per-mass)  fluxes versus u,
!     for selected values of theta.
!     Do combined fluxes, and individual fluxes, per pltflux1 vector.
!...................................................................
!
!     Modified from Graflib to pgplot calls by Yuri Petrov, 090727,
!     using PGPLOT + GRAFLIBtoPGPLOT.f routines (put in pltmain.f90).
!

  save

  include 'advnce.h'

  real(sp) :: RILIN !-> For PGPLOT (text output positioning)
  real(sp) :: R41=1.,R40=0.,R4P2=.2,R4P3=.3,R4P8=.8,R4P9=.9
  !YuP[2019-10-28] see PGSVP(R4P2,R4P8,R4P3,R4P9) below

  real(dp) :: wkd(jx)
  character(64) :: TX_

!     pltflux1(1)=1. ==> sum of fluxes
!              2         collisions
!              3         parallel electric field
!              4         rf
!              5         synchrotron
!              6         Bremssstrahlung (+ phenomenological energy loss)
!              7         Krook operator slowing down

!...................................................................
!     Outer loop is over the various plots, as enabled by pltflux1
!...................................................................

  do kk=1,7

    if (pltflux1(kk) /= 1.) cycle

    do k=1,ngen

!     Do velocity and theta fluxes separately:
      do kkk=1,2
!
        call bcast(da,zero,iyjxp1)
        call bcast(db,zero,iyjxp1)
        call bcast(dc,zero,iyjxp1)
        call bcast(dd,zero,iyp1jx)
        call bcast(de,zero,iyp1jx)
        call bcast(df,zero,iyp1jx)

        go to (10,20,30,40,50,60,70),kk
10      call coefstup(k)
        write(t_,910) k
        go to 100
20      call coeffpad(k)
        write(t_,920) k
        go to 100
30      if (elecfld(lr_) < 1.e-09) go to 500
        call coefefad(k)
        write(t_,930) k
        go to 100
40      continue
        if (urfmod == "disabled" .and. vlfmod == "disabled" &
             .and. vlhmod == "disabled") go to 500
        xrf=0.
        if (n < nonrf(k) .or. n >= noffrf(k)) go to 41

        call coefrfad(k,xrf)
        if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
          if (lserial) write(*,'(a,2i6,e12.2)')'pltfluxs->coefrfad: n,lr_,sum(dbb)=', &
            n,lr_,sum(dbb)
        endif

41      continue
        if (xrf > 0.) then
          write(t_,940) k
        endif
        go to 100

50      continue
        if (syncrad == "disabled") go to 500
        call coefsyad(k)
        write(t_,950) k
        go to 100

60      continue
        if (bremsrad == "disabled" &
             .and. torloss(k) == "disabled") go to 500
        call coefegad(k)
        write(t_,960) k
        go to 100

70      call coefload(k)
        write(t_,970) k

100     continue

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
!     first the velocity flux..
!...................................................................

        call coefmidv(da,1)
        call coefmidv(db,2)
        call coefmidv(dc,3)

!...................................................................
!     the theta flux..
!...................................................................

        call coefmidt(dd,1)
        call coefmidt(de,2)
        call coefmidt(df,3)

!...................................................................
!     Fluxes
!...................................................................

        if (kkk == 1) then
          do j=1,jx
            do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
               !Note that for meshy="fixed_mu" iy_(l_) can be less than iy
              temp1(i,j)=gfi(i,j,k)
            end do
          end do
        else
          do j=1,jx
            do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
               !Note that for meshy="fixed_mu" iy_(l_) can be less than iy
              temp1(i,j)=hfi(i,j)
            end do
          end do
        endif

!...
!mnt  Plot fluxes as a function of velocity for various
!mnt  angles.
!...
        iii=(itl+iyh)/2
        trpmd=y(iii,l_)
        do i=1,iyh
          if (y(i,l_) >= trpmd) goto 220
        end do
220     continue
        midtrp=i
        imsh(1)=1
        imsh(2)=itl
        imsh(3)=midtrp
        imsh(4)=iyh
        imsh(5)=iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
        !Note that for meshy="fixed_mu" iy_(l_) can be less than iy

        if (pltlim == "disabled") then
          jxq=jx
          xmaxq=x(jxq)
          tx_='u/vnorm'
          do j=1,jxq
            tam1(j)=x(j)
          enddo
        endif

        if (tandem == "enabled" .and. fmass(k) > 1.e-27) then
          jxq=jlwr
          xmaxq=xlwr
          pltlim='x' ! YuP: reset?
          pltlimm=xmaxq
          tx_='u/vnorm'
          do j=1,jxq
            tam1(j)=x(j)
          enddo
!       If pltlim .ne. "disabled", plot versus
!       'x', 'u/c', or 'energy', up to maximum pltlimm.
        elseif (pltlim == 'x') then
          jxq=min(luf(pltlimm,x,jx),jx)
          xmaxq=x(jxq)
          tx_='u/vnorm'
          do j=1,jxq
            tam1(j)=x(j)
          enddo
        elseif (pltlim == 'u/c') then
          jxq=min(luf(pltlimm,uoc,jx),jx)
          xmaxq=uoc(jxq)
          tx_='u/c'
          do j=1,jxq
            tam1(j)=uoc(j)
          enddo
        elseif (pltlim == 'energy') then
          pltlimmm=pltlimm
          wkd(1:jx)=enerkev(1:jx,k)
          jxq=min(luf(pltlimmm,wkd,jx),jx)
          xmaxq=enerkev(jxq,k) !YuP[2018-01-08] added 2nd index (k)
          tx_='Energy (keV)'
          do j=1,jxq
            tam1(j)=enerkev(j,k) !YuP[2018-01-08] added 2nd index (k)
          enddo
        endif

        call bcast(tam4,zero,jxq)
        do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
          !Note that for meshy="fixed_mu" iy_(l_) can be less than iy
          do j=1,jxq
            tam4(j)=tam4(j)+temp1(i,j)*cynt2(i,l_)/twoint(l_)
          end do
        end do
        call aminmx(tam4,1,jxq,1,emin,emax,kmin,kmax)
        do iu=1,5
          i=imsh(iu)
          do j=1,jxq
            tam2(j)=temp1(i,j)
          end do
          call aminmx(tam2,1,jxq,1,fmin,fmax,kmin,kmax)
          if (fmin < emin) emin=fmin
          if (fmax > emax) emax=fmax
        end do
        emax=emax*1.03
        emin=emax/1.e+12

        CALL PGPAGE ! new page
        CALL PGSVP(R4P2,R4P8,R4P3,R4P9) !(.2,.8,.3,.9)
        CALL PGSCH(R41) ! set character size; default is 1.
        call GSWD2D("linlog$",tam1(1),tam1(jxq),emin,emax)
        do iu=1,6
          if (iu == 6) then
            do j=1,jxq
              tam2(j)=tam4(j)
            end do
            text(1)="avg"
            goto 290
          endif
          do j=1,jxq
            tam2(j)=f(imsh(iu),j,k,l_)
          end do
          if (iu == 1) text(1)="pll"
          if (iu == 2) text(1)="trp/ps"
          if (iu == 3) text(1)="midtrp"
          if (iu == 4) text(1)="perp"
          if (iu == 5) text(1)="pll-pi"
290       continue
          do j=1,jxq
            if(tam2(j) <= emin) tam2(j)=emin
          end do
          call GPCV2D(tam1,tam2,jxq)
          xu=float(iu)
        end do

        CALL PGLAB(tx_,' ',' ') ! YuP/added: horizontal axis label

!     Write previously set title
        RILIN=1.
        CALL PGSCH(R4P8) ! set character size; default is 1.
        CALL PGMTXT('T',RILIN,R40,R40,t_) ! Top

        rr=rpcon(lr_) !rovera(lr_)*radmin  ! YuP[03-2016] changed to rpcon
        write(t_,10020) k
10020   format("Flux vs. velocity for some angles; species number = ",i3)
        RILIN=3.
        CALL PGMTXT('B',RILIN,R40,R40,t_) ! Bottom

        write(t_,10010) n,timet
10010   format("time step (n) is",i5,5x,"time=",e14.6," secs")
        RILIN=RILIN+1.
        CALL PGMTXT('B',RILIN,R40,R40,t_)

        write(t_,10011) rovera(lr_),rr
10011   format("r/a=",e14.6,5x,"radial position (R) =",e14.6," cm")
        RILIN=RILIN+1.
        CALL PGMTXT('B',RILIN,R40,R40,t_)

        write(t_,10030)
10030   format("pll    ---- theta = 0 radians")
        RILIN=RILIN+1.
        CALL PGMTXT('B',RILIN,R40,R40,t_)

        write(t_,10031)
10031   format("pll-pi ---- theta = pi radians")
        RILIN=RILIN+1.
        CALL PGMTXT('B',RILIN,R40,R40,t_)

        write(t_,10032) y(itl,l_)
10032   format("trp/ps ---- theta = ",e13.5," radians")
        RILIN=RILIN+1.
        CALL PGMTXT('B',RILIN,R40,R40,t_)

        write(t_,10033) trpmd
10033   format("midtrp ---- theta = ",e13.5," radians")
        RILIN=RILIN+1.
        CALL PGMTXT('B',RILIN,R40,R40,t_)

        write(t_,10034) y(iyh,l_)
10034   format("perp   ---- theta = ",e13.5," radians")
        RILIN=RILIN+1.
        CALL PGMTXT('B',RILIN,R40,R40,t_)

        write(t_,10035)
10035   format("avg    ---- theta averaged over pi radians")
        RILIN=RILIN+1.
        CALL PGMTXT('B',RILIN,R40,R40,t_)

        CALL PGSCH(R41) ! recover default 1.0 fontsize

      end do
    end do ! k species
500 continue ! skipping handle
  end do

  CALL PGSCH(R41) ! recover default 1.0 fontsize

910 format("species no.",i2,5x,"combined velocity space fluxes")
920 format("species no.",i2,5x,"Fokker-Planck velocity space flux")
930 format("species no.",i2,5x,"electric field velocity space flux")
940 format("species no.",i2,5x,"RF velocity space flux")
950 format("species no.",i2,5x,"synchrotron velocity space flux")
960 format("species no.",i2,5x,"Brems+phenom velocity space flux")
970 format("species no.",i2,5x,"Krook velocity space flux")

  return
end subroutine pltfluxs

end module pltfluxs_mod
