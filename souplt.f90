module souplt_mod
  use aminmx_mod, only: aminmx
  use pltcont_mod, only: pltcont
  use pltfofvv_mod, only: fofv
  implicit none
  private
  public :: souplt

contains

subroutine souplt
!called pltmain-->souplt, for each ll=1:lrors
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use equil_m
  use plot_m
  use source_m
  use work_m
  use param_m, only: dp, sp
  integer :: icend, itype, jc, jcs, k
  real(dp) :: crnt

!..................................................................
!     contour plots the ion source.
!..................................................................

  real(sp) :: RILIN
  real(sp) :: RTAM1(jx),RTAM2(jx)
  real(sp) :: REMAX,REMIN
  real(sp) :: R4MP2=-.2,R40=0.,R41=1.

  if (pltso == "disabled") return

  do k=1,ngen

    temp1=0.d0 ! initialize for each k species

    if (xlncur(k,l_) < 1.e-10) cycle !YuP[2022-02-11] now l_ (was lr_)
    call dcopy(iyjx2,source(0,0,k,l_),1,temp1(0,0),1) ![2022-02-11]
    write(t_,550) k
550 format(1x,"Species ",i2, &
         " Source Function (units: dist. f/sec)")
    CALL PGPAGE
    itype=3 ! means: plots are made for source
    call pltcont(k,1,t_,itype) ! for source
    crnt=xlncur(k,l_)*zmaxpsii(lr_) ! [ptcl/sec/cm^3]
        !YuP[2022-02-11] now l_ (was lr_)

    write(t_,540) crnt
540 format("Particle source rate=",1pe11.4," ptcls/cc/sec")
    RILIN=10.
    CALL PGMTXT('B',RILIN,R4MP2,R40,t_)
    write(t_,542) entr(k,5,l_)
542 format("Total source power [entr(..5..)]=",1pe11.4," W/cc")
    RILIN=RILIN+2.
    CALL PGMTXT('B',RILIN,R4MP2,R40,t_)

    write(t_,560)
560 format("Contour values:")
    RILIN=RILIN+2.
    CALL PGMTXT('B',RILIN,R4MP2,R40,t_)

    do  jcs=1,ncont,4
      write(t_,570) (tempcntr(jc),jc=jcs,min(jcs+3,ncont))
      if ((ncont/4)*4 /= ncont .and. ncont-jcs <= 2) then
        icend=4 * 16 + 1
        t_(icend:icend)="$"
      endif
      RILIN=RILIN+1.
      CALL PGMTXT('B',RILIN,R4MP2,R40,t_)

    enddo

  end do ! k species

570 format(4(1pe16.4))

!     Plot pitch angle integrated source:
  call pltsofvv

!     Plot the speed-integrated source,
!     as a function of pitch angle theta0 at the midplane

  CALL PGSCH(R41) ! restore to default font size
  return
end subroutine souplt
!
!=======================================================================
subroutine pltsofvv
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use equil_m
  use source_m
  use work_m
  use param_m, only: dp, sp
  integer :: j, jj, jxq, k, kmax, kmin, luf
  real(dp) :: fmax, fmin, pltlimmm, rr, xmaxq
!
!     Calculates the pitch angle integrated source
!**********************
!

  real(sp) :: RILIN, RXMAXQ
  real(sp) :: RTAM1(jx),RTAM2(jx), wk_tam(jx)
  real(sp) :: REMAX,REMIN
  real(sp) :: R4MP2=-.2,R40=0.,R4P2=.2,R4P8=.8,R4P45=.45,R4P9=.9
  real(sp) :: R41P44=1.44,R41=1.
  real(dp) :: wkd(jx)

  character(8) :: target
  character(8) :: tx_

  do k=1,ngen

    temp3=0.d0 ! initialize for each k species
    if (xlncur(k,l_) < 1.e-10) cycle !YuP[2022-02-11] now l_ (was lr_)
    call dcopy(iyjx2,source(0,0,k,l_),1,temp3(0,0),1) ![2022-02-11]

!-----YuP[2018-01-08] revised to match cqlinput_help:
!**    pltlim= "disabled",  plots versus x (u/vnorm) from
!**                    x=0. to 1. (default:pltlim="disabled",pltlimm=1.)
!**            "x",    plot 1d and 2d plots versus x
!**                    from 0. to pltlimm.
!**            "u/c",  plot 1d and 2d plots versus u/c
!**                    from 0. to pltlimm.
!**            "energy", plot 1d and 2d plots verus energy (kev)
!**                    from 0. to pltlimm (kev).
    if (pltlim == "disabled") then
      target="mainmesh"
      jxq=jx
      xmaxq=x(jxq)
      tx_='u/vnorm' ! or 'u/u\dnorm\u'
      do j=1,jxq
        wk_tam(j)=x(j)
      enddo
    endif

    if (tandem == "enabled" .and. fmass(k) > 1.e-27) then
      target="ionmesh"
      jxq=jlwr
      xmaxq=xlwr ! xlwr is set in cqlinput
      tx_='u/vnorm'
      do j=1,jxq
        wk_tam(j)=x(j)
      enddo
      ! If pltlim .ne. "disabled", plot versus
      ! 'x', 'u/c', or 'energy', up to maximum pltlimm.
    elseif (pltlim == 'x') then
      target="mainmesh"
      pltlimmm=pltlimm
      jxq=min(luf(pltlimmm,x,jx),jx)
      xmaxq=x(jxq) ! (upper limit)
      tx_='u/vnorm'
      do j=1,jxq
        wk_tam(j)=x(j)
      enddo
    elseif (pltlim == 'u/c') then
      target="mainmesh"
      pltlimmm=pltlimm
      jxq=min(luf(pltlimmm,uoc,jx),jx)
      xmaxq=uoc(jxq) ! (upper limit); uoc(j)=x(j)/cnorm
      tx_='u/c' ! or TX_='u/c\dlight\u'
      do j=1,jxq
        wk_tam(j)=uoc(j)
      enddo
    elseif (pltlim == 'energy') then
      target="mainmesh"
      pltlimmm=pltlimm
      wkd(1:jx)=enerkev(1:jx,k)
      jxq=min(luf(pltlimmm,wkd,jx),jx)
      xmaxq=enerkev(jxq,k) !YuP[2018-01-08] added 2nd index (k)
      tx_='Energy (keV)'
      do j=1,jxq
        wk_tam(j)=enerkev(j,k)
      enddo
    endif
    RXMAXQ=xmaxq
!-----YuP[2018-01-02] done

!       Obtain integrated distribution in tam1
    call fofv(target,"nonorm") ! uses temp3; out: tam1(j)
    !In case of isotropized distribution:
    !  Int(tam1* 2*pi * vnorm**3 * x**2 *dx) is density
    !YuP/note: It seems the value of "target" has no effect?
    !The integration[summation] is done over all j=1:jx and i=1:iy

    ! Vertical axis:
    call aminmx(tam1,1,jxq,1,fmin,fmax,kmin,kmax)

    if(fmax < em90)then
      fmax=em90
    endif

    fmin=1.e-08*fmax
    do jj=1,jxq
      if (tam1(jj) < fmin ) tam1(jj)=fmin
    enddo

    DO J=1,JXQ
      RTAM1(J)=wk_tam(J) ! either u/c or u/vnorm
      TAM2(J)=ABS(TAM1(J))
      TAM2(J)=MAX(em300,TAM2(j))
      RTAM2(J)=LOG10(TAM2(J))
    ENDDO

    REMIN=LOG10(fmin)
    REMAX=LOG10(fmax)

    CALL PGPAGE
    CALL PGSVP(R4P2,R4P8,R4P45,R4P9)
    IF ( Remax-Remin <= 1.e-16 ) THEN ! YuP [02-23-2016]
      Remax= Remin+1.e-16
    ENDIF
    CALL PGSWIN(Rtam1(1),RXMAXQ,Remin,Remax)
    CALL PGBOX('BCNST',R40,0,'BCNSTL',R40,0)
    CALL PGSAVE
    CALL PGSCH(R41P44)
    CALL PGLAB(tx_, 'Source', 'Pitch Angle Avg Source vs. u')
    CALL PGUNSA
    CALL PGLINE(JXQ,RTAM1,RTAM2)

    write(t_,10040) k
10040 format("Particle source integrated over theta0 for species",i3)

    RILIN=8.
    CALL PGMTXT('B',RILIN,R4MP2,R40,t_)

    write(t_,10041)
10041 format("(normed so int(0,1)*2pi*x**2*dx=mid-plane source)")
    RILIN=RILIN+1.
    CALL PGMTXT('B',RILIN,R4MP2,R40,t_)

    write(t_,10042) vnorm
10042 format("vnorm=",1x,1pe12.4," cm/s")
    RILIN=RILIN+1.
    CALL PGMTXT('B',RILIN,R4MP2,R40,t_)

    rr=rpcon(lr_) !rovera(lr_)*radmin  ! YuP[03-2016] changed to rpcon
    write(t_,10030) n,timet
10030 format("time step (n) is",i5,5x,"time=",1pe12.4," secs")
    RILIN=RILIN+2.
    CALL PGMTXT('B',RILIN,R4MP2,R40,t_)

    write(t_,10031) rovera(lr_),rr
10031 format("r/a=",1pe12.4,5x,"radial position (R) =",1pe12.4," cm")
    RILIN=RILIN+1.
    CALL PGMTXT('B',RILIN,R4MP2,R40,t_)

  end do ! k species

  CALL PGSCH(R41) ! restore to default font size
  return
end subroutine pltsofvv
!

end module souplt_mod
