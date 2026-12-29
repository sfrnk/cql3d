module prppr_mod
  use bcast_mod, only: bcast
  use error_m, only: run_error, txt
  implicit none
  private
  public :: prppr

contains

subroutine prppr(target,action,xll,xlu,xpl,xpu)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use plot_m
  use work_m
  use param_m, only: dp
  real(dp) :: xll, xlu, xpl, xpu
  integer :: i, i2, icase, imaxxm1, iminn, ip, ipxjpx, ipxym, j, j2, jmaxxm1, jminn, &
    jp, jp0, jpxym, luf
  real(dp) :: abit, cosse, cossll, cosslu, cossul, cossuu, dvll, dvlli, dxll, dxpp, &
    fpnt, gam, onemabit, ripos, ripos1, rjpos, rjpos1, thet, thll, thlu, thmaxx, &
    thminn, thul, thuu, w00, w01, w10, w11, xjac, xll2, xlu2, xmaxx, xmg, xmg2, xmgll, &
    xmglu, xmgr, xmgrll, xmgrlu, xmgrul, xmgruu, xmgul, xmguu, xminn, xnm, xperp2, &
    xpl2, xpu2
  character(*) :: target,action
  save

!...............................................................
!mnt  This routine takes data stored in temp3 in (y,x) coordinates
!mnt  and linearly interpolates to a quantity fpn in xpar,xperp
!mnt  coordinates.
!...............................................................

  logical :: trnsfm
  ipxjpx=jpxy*ipxy
  call bcast(fpn(1,1),zero,ipxjpx)
  trnsfm=(target == "velocity".and. relativ /= "disabled")

!     ipxy refers to xperp,
!     jpxy refers to xpar (make it odd).

  ipxym=ipxy-1
  jpxym=jpxy-1
  icase=1
  if (target == "mainmesh") then
    jminn=1
    jmaxxm1=jx-1
    iminn=1
    imaxxm1=iy_(l_)-1   !YuP[2021-03-11] iy-->iy_(l_)
    goto 30
  elseif (target == "ionmesh") then
    jminn=1
    jmaxxm1=jlwr
    iminn=1
    imaxxm1=iy_(l_)-1   !YuP[2021-03-11] iy-->iy_(l_)
    goto 30
  endif
  xll2=xll**2
  xlu2=xlu**2
  xpl2=xpl**2
  xpu2=xpu**2
  xmgll=sqrt(xll2+xpl2)
  xmglu=sqrt(xll2+xpu2)
  xmgul=sqrt(xlu2+xpl2)
  xmguu=sqrt(xlu2+xpu2)
  if (trnsfm) then
    xnm=1./(cnorm*gamma(jx))
    if (xmgll >= xnm) then
      icase=5
      call run_error('prppr','the lower corner of the plot is beyond the momentum mesh: xll='// &
        txt(xll)//', xpl='//txt(xpl))
    elseif (xmgul >= xnm) then
      icase=4
    elseif (xmglu >= xnm) then
      icase=3
    elseif (xmguu >= xnm) then
      icase=2
    else
      icase=1
    endif
    xmgrll=xmgll*cnorm*sqrt(1./(1.-xmgll))
    xmgrlu=xmglu*cnorm*sqrt(1./(1.-xmglu))
    xmgrul=xmgul*cnorm*sqrt(1./(1.-xmgul))
    xmgruu=xmguu*cnorm*sqrt(1./(1.-xmguu))
    xminn=min(xmgrll,xmgrlu,xmgrul,xmgruu)
    xmaxx=max(xmgrll,xmgrlu,xmgrul,xmgruu)
    if (icase > 1) xmaxx=1.
  else
    xminn=min(xmgll,xmglu,xmgul,xmguu)
    xmaxx=max(xmgll,xmglu,xmgul,xmguu)
  endif
  if (icase == 5) return
  cossll=xll/xmgll
  cosslu=xll/xmglu
  cossul=xlu/xmgul
  cossuu=xlu/xmguu
  abit=1.e-12
  onemabit=one-abit
  if (abs(cossll) >= onemabit) cossll=sign(onemabit,cossll)
  if (abs(cosslu) >= onemabit) cosslu=sign(onemabit,cosslu)
  if (abs(cossul) >= onemabit) cossul=sign(onemabit,cossul)
  if (abs(cossuu) >= onemabit) cossuu=sign(onemabit,cossuu)
  thll=acos(cossll)
  thlu=acos(cosslu)
  thul=acos(cossul)
  thuu=acos(cossuu)
  thminn=min(thll,thlu,thul,thuu)
  thmaxx=max(thll,thlu,thul,thuu)
  iminn=luf(thminn,y,iy_(l_))-1  !YuP[2021-03-11] iy-->iy_(l_)
  jminn=luf(xminn,x,jx)-1
  if (iminn == 0) iminn=1
  if (jminn == 0) jminn=1
  imaxxm1=luf(thmaxx,y,iy_(l_))-1 !YuP[2021-03-11] iy-->iy_(l_)
  if (icase > 1) then
    jmaxxm1=jx-1
  else
    jmaxxm1=luf(xmaxx,x,jx)-1
  endif
30 continue
  xperp(1)=xpl
  xperp(ipxy)=xpu
  xpar(1)=xll
  xpar(jpxy)=xlu
  dxpp=(xpu-xpl)/float(ipxym)
  dxll=(xlu-xll)/float(jpxym)
  dvll=dxll*vnorm
  dvlli=1./dvll

  do ip=2,ipxy
    xperp(ip)=xperp(ip-1)+dxpp
  end do

  if (xlu == (-xll)) then
!     Keeping xpar exactly antisymmetric, attempting to avoid minor
!     difficulties in unsymmetric interpolation near the v-grid edge..
    do jp=2,jpxym/2
      xpar(jp)=xpar(jp-1)+dxll
    end do
    jp0=jpxym/2+1
    xpar(jp0)=0.0
    do jp=1,jpxym/2
      xpar(jp0+jp)=-xpar(jp0-jp)
    end do
  else
    do jp=2,jpxym
      xpar(jp)=xpar(jp-1)+dxll
    end do
  endif

  do ip=1,ipxy-1
    xperp2=xperp(ip)**2
    do jp=2,jpxy-1
      xmg2=xperp2+xpar(jp)**2+1.e-26
      xmg=sqrt(xmg2)
      xmgr=xmg
      xjac=1.
      if (trnsfm) then
        xmgr=xmg*cnorm/sqrt(1.-xmg2)
        gam=sqrt(1.+xmgr*xmgr)
        xjac=cnorm*gam**5
      endif
      if (xmgr >= xmax) goto 100
      cosse=xpar(jp)/xmg
      if (abs(cosse) > 1.)  cosse=sign(one,cosse)
      thet=acos(cosse)
      do i=iminn,imaxxm1
        if (thet < y(i,l_) .or. thet >= y(i+1,l_)) cycle
        goto 70
      end do
      i=imaxxm1
70    continue
      i2=i+1
      do j=jminn,jmaxxm1
        if (xmgr < x(j) .or. xmgr >= x(j+1)) cycle
        goto 90
      end do
      j=jmaxxm1
90    continue
      j2=j+1
      ripos=(thet-y(i,l_))*eyp5(i,l_)
      rjpos=(xmgr-x(j))*exp5(j)
      ripos1=1.-ripos
      rjpos1=1.-rjpos
      w00=ripos1*rjpos1
      w01=ripos1*rjpos
      w10=ripos*rjpos1
      w11=ripos*rjpos
      fpnt=w00*temp3(i,j)+w01*temp3(i,j2)+w10*temp3(i2,j)+w11 &
        *temp3(i2,j2)
      fpn(jp,ip)=fpnt*xjac
      cycle
100   continue
      fpn(jp,ip)=0.
    end do ! jp=2,jpxy-1
  end do ! ip=1,ipxy-1

!-obsolete      wmax=0.
!-obsoletec     (The first half-interval is integrated with average(fpn)*x_perp.
!-obsoletec      Thereafter, trapazoidal integration).
!-obsolete      do 150 jp=1,jpxy
!-obsolete        s=(3.*fpn(jp,1)+fpn(jp,2))*dxpp**2/32.
!-obsolete        do 140 ip=2,ipxym
!-obsolete          s=s+fpn(jp,ip)*xperp(ip)*dxpp
!-obsolete 140    continue
!-obsolete        s=s+fpn(jp,ipxy)*xperp(ipxy)*dxpp*.5
!-obsolete        fll(jp)=s*2.*pi
!-obsolete 150  continue
!-obsoletec     if (target.eq."mainmesh") then
!-obsoletec     do 155 jp=2,jpxy
!-obsoletec     dfvlle(jp)=(fpn(jp)-fpn(jp-1))*dvlli
!-obsoletec     155   continue
!-obsoletec     elseif (target.eq."ionmesh") then
!-obsoletec     do 156 jp=2,jpxy
!-obsoletec     dfvlli(jp)=(fpn(jp)-fpn(jp-1))*dvlli
!-obsoletec     156   continue
!-obsoletec     endif
!-obsolete      if (action.eq."norm") then
!-obsolete        call aminmx(fll(1),1,jpxy,1,fmin,fmax,kmin,kmax)
!-obsolete        do 160 jp=1,jpxy
!-obsolete          fll(jp)=fll(jp)/fmax
!-obsolete 160    continue
!-obsolete      endif
  return
end subroutine prppr

end module prppr_mod
