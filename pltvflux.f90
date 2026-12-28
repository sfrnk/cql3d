module pltvflux_mod
  use aminmx_mod, only: aminmx
  implicit none
  private
  public :: pltvflux

contains

subroutine pltvflux
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use cqlp_m
  use diag_m
  use solver_m
  use work_m
  use param_m, only: dp, sp
  integer :: j, jxq, k, kmax, kmin, luf
  real(dp) :: emax, emin, pltlimmm, test, vth_l, xmaxq
!
!     Plot the fraction of the total particle density that is fluxing
!     up in velocity vs. v.  Mark the v=vth(k,lr_) position.
!..................................................................
!     vth is the thermal velocity =sqrt(T/m) (at t=0 defined in ainpla).
!     But, T==temp(k,lr) can be changed in profiles.f90,
!     in case of iprote (or iproti) equal to "prbola-t" or "spline-t"
!..................................................................

  real(sp) :: RTAM1(jx),RTAM2(jx), vth_mark
  real(sp) :: REMAX,REMIN,RILIN, RXMAXQ
  real(sp) :: R4P2=.2,R4P8=.8,R4P5=.5,R4P9=.9
  real(sp) :: R40=0.,R41=1.,R41P44=1.44,R4MP2=-.2

  real(dp) :: wkd(jx)
  character(64) :: tx_
!
  if (noplots == "enabled1") return

  do k=1,ngen !-----------------------------------------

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
    if(cqlpmod /= "enabled")then
      vth_l= vth(k,lr_)
    else !(cqlpmod.eq."enabled") ! YuP[2021-02-26]
      vth_l= vthpar(k,ls_)
    endif

    if (pltlim == "disabled") then
      jxq=jx
      xmaxq=x(jxq)
      tx_='u/vnorm'
      vth_mark=vth_l/vnorm
      do j=1,jxq-1
        TAM1(j)=0.5*(x(j)+x(j+1))
      enddo
    endif
    if (tandem == "enabled" .and. fmass(k) > 1.e-27) then
      jxq=jlwr
      xmaxq=xlwr
      tx_='u/vnorm'
      vth_mark=vth_l/vnorm
      do j=1,jxq-1
        TAM1(j)=0.5*(x(j)+x(j+1))
      enddo
   ! If pltlim .ne. "disabled", plot versus
   ! 'x', 'u/c', or 'energy', up to maximum pltlimm.
    elseif (pltlim == 'x') then
      jxq=min(luf(pltlimm,x,jx),jx)
      xmaxq=x(jxq)
      tx_='u/vnorm'
      vth_mark=vth_l/vnorm
      do j=1,jxq-1
        TAM1(j)=0.5*(x(j)+x(j+1))
      enddo
    elseif (pltlim == 'u/c') then
      jxq=min(luf(pltlimm,uoc,jx),jx)
      xmaxq=uoc(jxq)
      TX_='u/c\dlight\u'
      vth_mark=vth_l/clight
      do j=1,jxq-1
        TAM1(j)=0.5*(uoc(j)+uoc(j+1))
      enddo
    elseif (pltlim == 'energy') then
      pltlimmm=pltlimm
      wkd(1:jx)=enerkev(1:jx,k)
      jxq=min(luf(pltlimmm,wkd,jx),jx)
      xmaxq=enerkev(jxq,k) !YuP[2018-01-08] added 2nd index (k)
      do j=1,jxq-1
        TAM1(j)=0.5*(enerkev(j,k)+enerkev(j+1,k))
      enddo
      TX_='Energy (keV)'
      vth_mark=fmass(k)*vth_l**2/ergtkev ! in keV units
    endif
    RXMAXQ=XMAXQ

    do j=1,jxq-1 !YuP: use jxq-1 (was jx)
      !cYuP tam1(j)=(x(j)+x(j+1))*.5*vnorm/vth(kelec,lr_) ! v/Vth
               !YuP: or should it be vth(k,lr_) ?
      tam2(j)=vflux(j,k,l_)
    end do
    call aminmx(tam2,1,jxq-1,1,emin,emax,kmin,kmax) !YuP: use jxq-1 (was jx)

    DO J=1,jxq-1 !YuP: use jxq-1 (was jx)
      RTAM1(J)=TAM1(J) !
      RTAM2(J)=TAM2(J)
    ENDDO
    REMIN=EMIN
    REMAX=EMAX
    TEST=ABS((EMAX-EMIN)/EMAX)
    IF (TEST < 0.0001) THEN
      REMIN=REMAX-0.0001*ABS(REMAX)
    ENDIF

    CALL PGPAGE
    CALL PGSVP(R4P2,R4P8,R4P5,R4P9)
    IF ( Remax-Remin <= 1.e-16 ) THEN ! YuP [02-23-2016]
      Remax= Remin+1.e-16
    ENDIF
    CALL PGSWIN(R40,RXMAXQ,Remin,Remax) !YuP: use jxq-1 (was jx)
    CALL PGBOX('BCNST',R40,0,'BCNST',R40,0)
    CALL PGSAVE
    CALL PGSCH(R41P44)
    CALL PGLAB(tx_, ' (\gt\dei\u/n) (dn/dt)', &
         'Normalized v-flux (\gt\dei\u/n)(dn/dt)')
    CALL PGUNSA
    CALL PGLINE(jxq-1,RTAM1,RTAM2) !!YuP: use jxq-1 (was jx)

    !YuP: add line v=vth(k,lr)
    RTAM1(1)=vth_mark ! in different units, dep. on pltlim
    RTAM1(2)=vth_mark
    RTAM2(1)=Remin
    RTAM2(2)=Remax
    CALL PGSLS(2) ! 2-> dashed
    CALL PGLINE(2,RTAM1,RTAM2) ! vertical line
    CALL PGSLS(1) ! 1-> solid (restore)

    RILIN=7.5
    CALL PGMTXT('B',RILIN,R4MP2,R40,'Dashed line: u = Vthermal')

    write(t_,186) k,lr_,n
    RILIN=RILIN+1.
    CALL PGMTXT('B',RILIN,R4MP2,R40,t_)

    if(cqlpmod == "enabled")then !YuP[2021-03-03] added for CQLP:
      write(t_,10032) l_,sz(l_)
10032 format("Index along B, l=",i4, 4x, &
           "Parallel position s=",1pe14.6," cm")
      RILIN=RILIN+1.
      CALL PGMTXT('B',RILIN,R4MP2,R40,t_)
    endif

    write(t_,1861)
    RILIN=RILIN+2.
    CALL PGMTXT('B',RILIN,R4MP2,R40,t_)
    write(t_,185) tam1(1),tam2(1),tam1(2),tam2(2)
    RILIN=RILIN+1.
    CALL PGMTXT('B',RILIN,R4MP2,R40,t_)
    do j=jxq*2/3,jxq,16 !YuP: use jxq-1 (was jx)
      if (j+11 > jxq) cycle !YuP: use jxq-1 (was jx)
      write(t_,185) tam1(j),tam2(j),tam1(j+8),tam2(j+8)
      RILIN=RILIN+1.
      CALL PGMTXT('B',RILIN,R4MP2,R40,t_)
    end do
    write(t_,185) tam1(jxq-2),tam2(jxq-2),tam1(jxq-1),tam2(jxq-1)
    !YuP: use jxq-1 (was jx)

    RILIN=RILIN+1.
    CALL PGMTXT('B',RILIN,R4MP2,R40,t_)

185 format(2(1pe12.4,2x,1pe12.4,5x))

186 format("Species k = ",i4,"     Surf.#",i5,"     Time step:",i9)
1861 format(2(2x,"v/vth",9x,"normalized v-flux",2x))

  end do ! k species -------------------------------------

  CALL PGSCH(R41) ! restore character size; default is 1.

  return
end subroutine pltvflux

end module pltvflux_mod
