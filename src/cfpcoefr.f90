module cfpcoefr_mod
  use bavdens_mod, only: bavdens
  use bcast_mod, only: bcast
  use cfpleg_mod, only: cfplegm
  use cfpmodbe_mod, only: cfpmodbe
  use cfpsumlm_mod, only: cfpsumlm
  use cfpsymt_mod, only: cfpsymt
  use diagescl_mod, only: diagescl
  implicit none
  private
  public :: cfpcoefr

contains

subroutine cfpcoefr
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use dist_m
  use fpcoef_m
  use timers_m
  use work_m
  use param_m, only: dp
  integer :: i, ia0, ia1, idd, ig0, ig1, ileff, iorbend, iorbstr, iswwflag, ivn, j, &
    jj, jm, jp, k, kk, l, l1, l2, l3, l4, ll1, ll2, llnd, llst, m, madd, mu1, mu2, &
    mu3, ng, nintg, nintg0, nlm
  real(dp) :: anr1, anr2, asalp, cons1, cons2, cons21, cons22, cons23, cons3, cons31, &
    cons32, cons41, cons42, delx, dgaswv, dgaswvv, dgawv, dgawvv, ebk1, ebk2, expn, &
    expon, fff, gg, gman, gmans, reltmp, rnorm, rstmss, sfac, ttta, tttb, tttf, xx, &
    xx2, xxc, xxc2
!..................................................................
!     Subroutine to calculate bounce-averaged Fokker-Planck collision
!     coefficients. Used for relativ='fully'. See Mark Franz thesis.
!     If (cqlpmod .eq. "enabled") then compute only the coefficients
!     at the orbit position l=l_ and do not perform the bounce-averages.
!..................................................................

  !SF[2026-12-27] For cfpsumlm:
  real(dp), allocatable, save :: tlm(:,:,:),vlm(:,:)
  integer, allocatable, save :: llm(:),mlm(:)
  !$omp threadprivate(tlm,vlm,llm,mlm)

!
!..................................................................
!     These represent the derivatives of the function gamma^n alpha^m
!170403: Changed index n of gman, etc. statement functions to ng, to avoid
!170403: a recent intel compiler problem which showed up for John Wright.
!..................................................................
  gman(m,ng,j)=gamman(j,m)*alphan(j,ng) ! gamma^m * alpha^-ng
  gmans(m,ng,j)=gman(m,ng,j)*asnha(j)   ! gamma^m * alpha^-ng * ln(alpha+gamma)

  ! First derivative: d(gamma^m * alpha^-n) / d(v/vnorm)
  dgawv(m,ng,j)=gman(m,ng,j)*gamman(j,-2)*alphan(j,1)* &
    ( (m-ng)*alphan(j,-2) - ng )*cnormi
  !-YuP-> New version: rearranged to improve accuracy

  ! Second derivative: d^2(gamma^m * alpha^-n) / d(v/vnorm)^2
  dgawvv(m,ng,j)=gman(m,ng,j)*alphan(j,2)*gamman(j,-2)*gamman(j,-2)* &
    (  (ng-m)*(ng-m+1)*alphan(j,-2)*alphan(j,-2) + &
       (2*ng*(ng-m+1)+m)*alphan(j,-2) + ng*(ng+1)  )*cnorm2i
  !-YuP-> New version: rearranged to improve accuracy

  ! First derivative: d(gamma^m * alpha^-n * ln(alpha+gamma)) / d(v/vnorm)
  dgaswv(m,ng,j)=dgawv(m,ng,j)*asnha(j)+ &
    gman(m,ng,j)*gamman(j,-1)*cnormi

  ! Second derivative: d^2(gamma^m * alpha^-n * ln(alpha+gamma)) / d(v/vnorm)^2
  dgaswvv(m,ng,j)=dgawvv(m,ng,j)*asnha(j) + &
    2.*alphan(j,1)*gamman(j,-2)*gamman(j,-1)* &
    ( (m-ng-0.5)*alphan(j,-2) - ng )*gman(m,ng,j)*cnorm2i
  !-YuP-> New version: rearranged to improve accuracy
  !
  ! Following the message from John Wright[04-2017, 04/03/2017] :
  ! Changed index 'n' in the above statement functions
  ! to 'ng'.  Index 'n' is also in the data modules, which causes
  ! a compilation error (bug) in new Intel compiler (2017)
  !
!..................................................................
  integer, parameter :: naccel=100
  if (n == 1) then
    continue
  elseif (mod(n,ncoef) == 1 .or. ncoef == 1) then
    continue
  else
    return
  endif
  nccoef=nccoef+1
  call bcast(cal(1,1,1,lcof_),zero,iyjx*ngen)
  call bcast(cbl(1,1,1,lcof_),zero,iyjx*ngen)
  call bcast(ccl(1,1,1,lcof_),zero,iyjx*ngen)
  call bcast(cdl(1,1,1,lcof_),zero,iyjx*ngen)
  call bcast(cel(1,1,1,lcof_),zero,iyjx*ngen)
  call bcast(cfl(1,1,1,lcof_),zero,iyjx*ngen)
  call bcast(eal(1,1,1,1,lcof_),zero,iyjx*ngen*2)
  call bcast(ebl(1,1,1,1,lcof_),zero,iyjx*ngen*2)
!..................................................................
!     if only gen. species contributions are desired execute jump..
!..................................................................
  if (colmodl == 2 ) goto 110
!..................................................................
!     if no background species exist execute jump
!..................................................................
  if (ntotal == ngen) goto 110
  iswwflag=0
  do k=ngen+1,ntotal
!..................................................................
!     If this species is not to be included as a field (background)
!     species for calculation of the collision integral, jump out.
!..................................................................
    if (kfield(k) == "disabled") cycle
!..................................................................
!     Determine the Maxwellian distribution associated with
!     background species k. This will be a relativistic Maxwellian
!     for relativistic calculations.
!..................................................................
    rstmss=fmass(k)*clite2/ergtkev
    reltmp=rstmss/temp(k,lr_)
    if (cqlpmod == "enabled") reltmp=rstmss/temppar(k,ls_)
    if (reltmp > 100. .or. relativ == "disabled") then
      ebk2=sqrt(pi/(2.*reltmp))
    else if (reltmp < .01) then
      ebk2=2.*exp(reltmp)/reltmp**2
    else
      call cfpmodbe(reltmp,ebk1,ebk2)
    endif
    rnorm=reltmp/(4.*pi*cnorm3*ebk2)
    call bcast(temp1(0,0),zero,iyjx2)
!..................................................................
!     Need extra mesh points to represent ions on a mesh meant to
!     support electrons. Need more resolution near zero.
!     Split each velocity bin into nintg pieces and integrate.
!..................................................................
!BH080215 Following cfpcoefn example
    nintg0=41.*max(1.d0,sqrt(fmass(k)/1.67e-24))
    nintg=max(nintg0,min0(51,int(x(2)/sqrt(.2*cnorm2/reltmp))))
    nintg=2*(nintg/2)+1
    do i=1,nintg
      sfac=4.+2.*(2*(i/2)-i)
      if(i == 1 .or. i == nintg) sfac=1.
      sfac=sfac/3.
      do j=2,jx
        delx=dxm5(j)/dfloat(nintg-1)
        xx=x(j)-(i-1)*delx
        xxc=xx/cnorm
        xxc2=xxc*xxc
        if(cnorm2i-em8 > 0.d0) then
          asalp=log(xxc+sqrt(xxc2+1.))
        else
          asalp=xxc
        endif
        xx2=xx*xx
        gg=sqrt(1.+xx2*cnorm2i)
        if(cnorm2i*xx2-em8 > 0.d0) then
          expn=gg-1.
        else
          expn=.5*xx2/cnorm2
        endif
        fff=sfac*rnorm*cnorm2*exp(-expn*reltmp)*delx
        temp1(1,j) =temp1(1,j)+fff*xxc2/gg
        temp1(2,j) =temp1(2,j)+fff*xxc2
        temp1(3,j) =temp1(3,j)+xxc*xxc2*fff/gg
        temp1(4,j) =temp1(4,j)+fff*xxc
        temp1(5,j) =temp1(5,j)+gg*fff*xxc
        temp1(6,j) =temp1(6,j)+fff*xxc/gg
        temp1(7,j) =temp1(7,j)+asalp*xxc2*xxc*fff/gg
        temp1(8,j) =temp1(8,j)+asalp*fff*xxc
        temp1(9,j) =temp1(9,j)+asalp*gg*fff*xxc
        temp1(10,j)=temp1(10,j)+asalp*fff*xxc/gg
        temp1(11,j)=temp1(11,j)+asalp*fff*xxc2
      end do
    end do
!..................................................................
    tam1(1)=0.
    tam2(1)=0.
    tam3(jx)=0.
    tam4(jx)=0.
    tam5(jx)=0.
    tam6(jx)=0.
    tam7(1)=0.
    tam8(1)=0.
    tam9(1)=0.
    tam10(1)=0.
    tam11(jx)=0.
!......................................................................:
!     tam3(jx)->tam6(jx), tam11(jx) and tam12(jx) represent integrals
!     from xmax of the grid to infinity.
!     The following coding performs this integration. In this case 21*xmax
!     represents infinity. The lack of this piece is most obvious when
!     ions are a general species and electrons are fixed Maxwellians.
!..................................................................
    do ll2=1,21
      sfac=4.+2.*(2*(ll2/2)-ll2)
      if( ll2 == 1 .or. ll2 == 21) sfac=1.
      sfac=sfac*x(jx)/60.
      do ll1=1,20
        xx=(realiota(ll1)+.05*realiota(ll2-1))*x(jx)
        xxc=xx/cnorm
        xxc2=xxc*xxc
        if(cnorm2i-em8 > 0.d0) then
          asalp=log(xxc+sqrt(xxc2+1.))
        else
          asalp=xxc
        endif
        xx2=xx*xx
        gg=sqrt(1+xx2*cnorm2i)
        if(cnorm2i*xx2-em8 > 0.d0) then
          expon=gg-1.
        else
          expon=.5*xx2/cnorm2
        endif
        fff=sfac*rnorm*cnorm2*exp(-expon*reltmp)
        tam3(jx)=tam3(jx)+xxc*xxc2*fff/gg
        tam4(jx)=tam4(jx)+fff*xxc
        tam5(jx)=tam5(jx)+gg*fff*xxc
        tam6(jx)=tam6(jx)+fff*xxc/gg
        tam11(jx)=tam11(jx)+asalp*fff*xxc2
      end do
    end do
!......................................................................:
    do j=2,jx
      jj=jx+1-j
      jp=jj+1
      jm=j-1
      tam1(j)  =tam1(jm)+temp1(1,j)
      tam2(j)  =tam2(jm)+temp1(2,j)
      tam3(jj) =tam3(jp)+temp1(3,jp)
      tam4(jj) =tam4(jp)+temp1(4,jp)
      tam5(jj) =tam5(jp)+temp1(5,jp)
      tam6(jj) =tam6(jp)+temp1(6,jp)
      tam7(j)  =tam7(jm)+temp1(7,j)
      tam8(j)  =tam8(jm)+temp1(8,j)
      tam9(j)  =tam9(jm)+temp1(9,j)
      tam10(j) =tam10(jm)+temp1(10,j)
      tam11(jj)=tam11(jp)+temp1(11,jp)
    end do
!..................................................................
    do j=2,jx
      temp1(1,j)=(gman(2,1,j)*(2.*tam9(j)-tam2(j))+ &
        gman(1,0,j)*(4.*tam11(j)-tam5(j)-tam3(j))+ &
        gman(0,-1,j)*(2.*tam7(j)-tam2(j))- &
        gman(0,1,j)*tam10(j)+ &
        gmans(2,1,j)*2.*tam5(j)+ &
        gmans(1,0,j)*4.*tam2(j)+ &
        gmans(0,-1,j)*2.*tam3(j)- &
        gmans(0,1,j)*tam6(j))/4.
      temp1(2,j)=(dgawv(2,1,j)*(5.*tam2(j)-2.*tam9(j))+ &
        dgawv(1,0,j)*(5.*(tam5(j)+tam3(j))-4.*tam11(j))+ &
        dgawv(0,-1,j)*(5.*tam2(j)-2.*tam7(j))- &
        dgawv(0,1,j)*3.*tam10(j)- &
        dgaswv(2,1,j)*2.*tam5(j)- &
        dgaswv(1,0,j)*4.*tam2(j)- &
        dgaswv(0,-1,j)*2.*tam3(j)- &
        dgaswv(0,1,j)*3.*tam6(j))/8.
      temp1(3,j)=(dgawvv(2,1,j)*(5.*tam2(j)-2.*tam9(j))+ &
        dgawvv(1,0,j)*(5.*(tam5(j)+tam3(j))-4.*tam11(j))+ &
        dgawvv(0,-1,j)*(5.*tam2(j)-2.*tam7(j))- &
        dgawvv(0,1,j)*3.*tam10(j)- &
        dgaswvv(2,1,j)*2.*tam5(j)- &
        dgaswvv(1,0,j)*4.*tam2(j)- &
        dgaswvv(0,-1,j)*2.*tam3(j)- &
        dgaswvv(0,1,j)*3.*tam6(j))/8.
      temp1(4,j)=dgawv(1,1,j)*(2.*tam1(j)-tam8(j))- &
        dgaswv(1,1,j)*tam4(j)- &
        dgaswv(0,0,j)*tam1(j)
    end do

!.......................................................................
!     Perform the bounce-average for the background species and introduce
!     the contribution to all general species coeff.
!.......................................................................

    if (cqlpmod /= "enabled") then
      call bavdens(k)
    else
      do i=1,iy
        !SF[2026-12-27] index l_ --> lr_, as used below
        bavdn(i,lr_)=denpar(k,ls_)
        bavpd(i,lr_)=denpar(k,ls_)*sinn(i,l_)
      end do
    endif

!     Below, eal and ebl are to save contributions to the collisional
!     coefficients cal() and cbl(i,j,k,l_) for general species k and
!     radial location l_, resulting from electrons (eal and  ebl
!     of (i,j,k,1,l_)), and resulting from the sum of the
!     effects of the background ions, (eal and ebl of (i,j,k,2,l_)).
!     eal and ebl are used later for calculating powers from the
!     general  to the Max. species.

    do kk=1,ngen
      anr1=4.*pi*cnorm*gama(kk,k)*satioz2(k,kk)*one_
      anr2=anr1*satiom(kk,k)/cnorm2
      call bcast(tem1,zero,iyjx)
      call bcast(tem2,zero,iyjx)
      do j=2,jx
        ttta=-anr2*gamman(j,1)*xsq(j)*temp1(4,j)*gamefac(j,k) !YuP[2019-07-26] k index added
        tttb=anr1*xsq(j)* &
          (gamman(j,3)*temp1(3,j)+ &
          gamman(j,1)*x(j)*temp1(2,j)*cnorm2i+ &
          .5*gamman(j,1)*temp1(1,j)*cnorm2i)*gamefac(j,k) !YuP[2019-07-26] k index added
        tttf=anr1*(gman(1,1,j)*temp1(2,j)/cnorm+ &
          .5*gamman(j,-1)*temp1(1,j)*cnorm2i)*gamefac(j,k) !YuP[2019-07-26] k index added
        do i=1,iy
          jj=i+(j-1)*iy
          tem1(jj)=ttta*vptb(i,lr_) &
            *bavdn(i,lr_)
          tem2(jj)=tttb*vptb(i,lr_) &
            *bavdn(i,lr_)
          cal(i,j,kk,lcof_)=cal(i,j,kk,lcof_)+tem1(jj)
          cbl(i,j,kk,lcof_)=cbl(i,j,kk,lcof_)+tem2(jj)
          cfl(i,j,kk,lcof_)=cfl(i,j,kk,lcof_)+tttf*vptb(i,lr_) &
            *bavpd(i,lr_)
        end do
      end do

      if(k == kelecm) then
        call daxpy(iyjx,one,tem1,1,eal(1,1,kk,1,lcof_),1)
        call daxpy(iyjx,one,tem2,1,ebl(1,1,kk,1,lcof_),1)
      else
        do i=1,nionm
          if(k == kionm(i)) then
            call daxpy(iyjx,one,tem1,1,eal(1,1,kk,2,lcof_),1)
            call daxpy(iyjx,one,tem2,1,ebl(1,1,kk,2,lcof_),1)
          endif
        end do
      endif

    end do
  end do

110 continue

!..................................................................
!     Calculate coefficients and their bounce-averages for a general species
!..................................................................

!     !SF[2026-12-28] madd is set before the jump, since it is used after 700
  madd=1
  if (machine == "mirror") madd=2
  if (colmodl == 1) goto 700

  if (colmodl == 4 .and. n >= naccel) then
    do k=1,ngen
      if (k /= ngen) then
        do j=1,jx
          do i=1,iy
            if(2.*f(i,j,k,l_)-f_(i,j,k,l_) > 0.) then
              fxsp(i,j,k,lfxsp_)= 2.*f(i,j,k,l_)-f_(i,j,k,l_)
            else
              fxsp(i,j,k,lfxsp_)= .5*f(i,j,k,l_)
            endif
          end do
        end do
      else
        call diagescl(kelecg)
        call dcopy(iyjx2,f(0,0,ngen,l_),1,fxsp(0,0,ngen,lfxsp_),1)
      endif
    end do
  else
    do k=1,ngen
      if (colmodl == 4 .and. k == ngen) call diagescl(kelecg)
    end do
  endif

!.......................................................................
!     loop over orbit mesh s(l) (for general species only)
!     CQLP case: compute only s(l_)
!.......................................................................

  if (cqlpmod /= "enabled") then
    iorbstr=1
    iorbend=lz
  else
    iorbstr=l_
    iorbend=l_
  endif
  if (.not.allocated(tlm)) then
    !SF[2026-12-27] Velocity-dependent factors, for cfpsumlm
    allocate(tlm(jx,lz*(mx+1),6),llm(lz*(mx+1)),mlm(lz*(mx+1)))
    allocate(vlm(jx,lz*(mx+1)))
  endif

!     loop over gen. species k, as background species
  do k=1,ngen
!..................................................................
!     Jump out if this species is not to be used as a background species
!..................................................................
    if (kfield(k) == "disabled") cycle

    mu1=0
    mu2=mx
    mu3=madd
    if (colmodl == 3) then
      mu1=1
      mu2=mx
      mu3=1
    endif

    if (colmodl == 4 .and. n >= naccel) then
      call dcopy(iyjx2,fxsp(0,0,k,lfxsp_),1,temp3(0,0),1)
    else
      call dcopy(iyjx2,f(0,0,k,l_),1,temp3(0,0),1)
    endif
!     Legendre coefficients for all l and m !SF[2026-12-27]
    llst=1
    llnd=lz
    if (cqlpmod == "enabled") then
      llst=ls_
      llnd=ls_
    endif
    call cfplegm(temp3,mu1,mu2,mu3,llst,llnd,vlm)
    nlm=0

    do l=iorbstr,iorbend
      ileff=l
      if (cqlpmod == "enabled") ileff=ls_

      do m=mu1,mu2,mu3

!     compute V_m_b in tam1(j), for given l, m and gen. species b
!     coeff. of Legendre decomposition of f

        do j=1,jx
          tam1(j)=vlm(j,nlm+1) !from cfplegm
        enddo

!.................................................................
!     Calculate the integrals prior to using them
!..................................................................
        tam2(1) = 0. !-YuP-> added:
        tam3(1) = 0. !-YuP-> clean-up tam2&3(1) from previous usage.
        ! Note: Generally, for l2>2, tam2&3(1) can go to inf. (v->0).
        ! But we assume that at v->0 all Legendre coeffs. are zero except m=0.
        ! Then, we are only interested in l2=-2,-1,0,+1.
        ! For such l2, tam2&3(1)->0
        call tmr_start(kt_cfpint)
        do l1=-1,m+2   !!! YuP-> Was: 0,m+2
          do l2=-1+l1,m+1
            do j=2,jx
              jm=j-1
              tam2(j)=.5*dxm5(j)* &
                (gman(l1,l2,j)*xsq(j)*tam1(j)*gamman(j,-1)+ &
                gman(l1,l2,jm)*xsq(jm)*tam1(jm)*gamman(jm,-1))
              tam3(j)=.5*dxm5(j)* &
                (gmans(l1,l2,j)*xsq(j)*tam1(j)*gamman(j,-1)+ &
                gmans(l1,l2,jm)*xsq(jm)*tam1(jm)*gamman(jm,-1))
            end do

            tamt1(1,1,l2,l1)=0.
            tamt1(2,jx,l2,l1)=0.
            tamt2(1,1,l2,l1)=0.
            tamt2(2,jx,l2,l1)=0.
            do j=2,jx
              jj=jx+1-j
              jp=jj+1
              jm=j-1
              ! X-integrals after Eq.(53) Franz Thesis
              tamt1(1,j,l2,l1) =tamt1(1,jm,l2,l1)+tam2(j)
              tamt1(2,jj,l2,l1)=tamt1(2,jp,l2,l1)+tam2(jp)
              tamt2(1,j,l2,l1) =tamt2(1,jm,l2,l1)+tam3(j)
              tamt2(2,jj,l2,l1)=tamt2(2,jp,l2,l1)+tam3(jp)
            end do
          end do ! l2=-1+l1,m+1
        end do   ! l1=0,m+2
!..................................................................
!     In this set of loops I need to sum up all the contributions to the
!     integrals and then just use these in the coefficients
!..................................................................
        do j=1,jx  !-YuP->: was j=2,jx
          tam1(j)=0.
          tam2(j)=0.
          tam3(j)=0.
          tam4(j)=0.
          tam5(j)=0.
          tam6(j)=0.
        end do
!
        do l1=0,m/2
          do l2=0,m-2*l1
            cons1=((-1.)**(l1+l2))*(2.**(-m))*choose(m,l1)* &
!BH090808  Bounds error due to choose(2*(m-l1), ).
!YP090808  Also, questionable looking df/dt in velocity space.
!YP090808  Notes also should have choose(2*(m-l1),l1), from Franz thesis
!BH090810  BUT, original choose(2*(m-l1),m) gives much more reasonable
!BH090810  looking conductivity, after fixing dims and setting of choose(,,).
!BH090810  So, sticking with original coding here until we finish with
!BH090810  verification of the physics equations.
              choose(2*(m-l1),m)*choose(m-2*l1,l2)
!..................................................................
!     Do the j+1 and j+2 terms first
!..................................................................
            do l3=0,l2+2
              cons3=cons1*choose(l2+2,l3)/dfloat(l2+2)
              ig0=m-2*l1-l3+1
              ig1=ig0+1
              ia0=m-2*l1-l3+1
              ia1=ia0-1
              ivn=mod(l3,2) + 1
              idd=3-ivn
!..................................................................
!     Psi1:  Sigma1(j+1,m-2k-j,m-2k+1)
!     Psi3:  Sigma2(j+1,m-2k-j,m-2k+1)
!..................................................................
              if(l3 <= l2+1) then
                cons2=cons1*choose(l2+1,l3)/dfloat(l2+1)
                do j=2,jx
                  tam1(j)=tam1(j)+cons2*gman(ig0,ia0,j)* &
                    ( gamman(j,1)*tamt1(ivn,j,ia1,ig0)+ &
                    alphan(j,-1)*tamt1(idd,j,ia0,ig1))
                  tam3(j)=tam3(j)-cons2*gman(ig0,ia0,j)* &
                    (asnha(j)*tamt1(idd,j,ia0,ig0)+ &
                    tamt2(ivn,j,ia0,ig0))
                  tam4(j)=tam4(j)+cons2* &
                    (dgawv(ig1,ia0,j)*tamt1(ivn,j,ia1,ig0)+ &
                    dgawv(ig0,ia1,j)*tamt1(idd,j,ia0,ig1))
                  tam5(j)=tam5(j)+cons2* &
                    (dgawvv(ig1,ia0,j)*tamt1(ivn,j,ia1,ig0)+ &
                    dgawvv(ig0,ia1,j)*tamt1(idd,j,ia0,ig1))
                  tam6(j)=tam6(j)-cons2* &
                    (dgaswv(ig0,ia0,j)*tamt1(idd,j,ia0,ig0)+ &
                    dgawv(ig0,ia0,j)*tamt2(ivn,j,ia0,ig0))
                end do
              endif
!..................................................................
!     Psi1:  Sigma2(j+2,m-2k-j,m-2k+1)
!     Psi2:  Sigma2(j+2,m-2k-j,m-2k+1)
!..................................................................
              do j=2,jx
                tam1(j)=tam1(j)-.5*cons3*gman(ig1,ia0,j)* &
                  (asnha(j)*tamt1(idd,j,ia0,ig1)+ &
                  tamt2(ivn,j,ia0,ig1))
                tam2(j)=tam2(j)+cons3*gman(ig1,ia0,j)* &
                  (asnha(j)*tamt1(idd,j,ia0,ig1)+ &
                  tamt2(ivn,j,ia0,ig1))
                tam4(j)=tam4(j)-.5*cons3* &
                  (dgaswv(ig1,ia0,j)*tamt1(idd,j,ia0,ig1)+ &
                  dgawv(ig1,ia0,j)*tamt2(ivn,j,ia0,ig1))
                tam5(j)=tam5(j)-.5*cons3* &
                  (dgaswvv(ig1,ia0,j)*tamt1(idd,j,ia0,ig1)+ &
                  dgawvv(ig1,ia0,j)*tamt2(ivn,j,ia0,ig1))
              end do
            end do  ! l3= 0 : l2+2
!.......................................................................:
!     Now need to perform the Sigma 3 terms
!     Need to check for odd or even indicies
!.......................................................................:
!     Case 1:  l2 odd
!.......................................................................:
            if(mod(l2,2) == 1) then
              cons21=cons1*(fctrl(l2+1)*(l2+2)*.5**(l2+1))/ &
                (dfloat(l2+1)*fctrl((l2+1)/2)**2)
              cons22=cons1*fctrl((l2+1)/2)**2*2.**(l2+1)/ &
                (dfloat(l2+2)*fctrl(l2+2))
              cons23=cons22*(l2+3)/dfloat(2*(l2+1))
!..................................................................
!     Psi3:  Sigma3(j+1,m-2k-j,m-2k+1)=>Sigma2(0,m-2k-j,m-2k+1) term
!..................................................................
              ig0=m-2*l1-l2
              ia0=m-2*l1+1
              do j=2,jx
                tam3(j)=tam3(j)+cons21*gman(ig0,ia0,j)* &
                  (asnha(j)*tamt1(2,j,ia0,ig0)+ &
                  tamt2(1,j,ia0,ig0))
                tam6(j)=tam6(j)+cons21* &
                  (dgaswv(ig0,ia0,j)*tamt1(2,j,ia0,ig0)+ &
                  dgawv(ig0,ia0,j)*tamt2(1,j,ia0,ig0))
              end do
              do l3=0,(l2+1)/2
!..................................................................
!     Psi3:  Sigma3(j+1,m-2k-j,m-2k+1)
!..................................................................
                if(l3 > 0) then
                  cons31=cons21*fctrl(l3)*fctrl(l3-1)* &
                    2.**(2*l3-1)/fctrl(2*l3)
                  do l4=0,2*l3-1
                    cons41=cons31*choose(2*l3-1,l4)
                    ig0=m-2*l1-l2+2*l3-1-l4
                    ig1=ig0+1
                    ia0=m-2*l1-l4+1
                    ia1=ia0-1
                    ivn=mod(l4,2)+1
                    idd=3-ivn
                    do j=2,jx
                      tam3(j)=tam3(j)+cons41*gman(ig0,ia0,j)* &
                        ( gamman(j,1)*tamt1(ivn,j,ia1,ig0)+ &
                        alphan(j,-1)*tamt1(idd,j,ia0,ig1))
                      tam6(j)=tam6(j)+cons41* &
                        (dgawv(ig1,ia0,j)*tamt1(ivn,j,ia1,ig0)+ &
                        dgawv(ig0,ia1,j)*tamt1(idd,j,ia0,ig1))
                    end do
                  end do ! l4= 0 : 2*l3-1
                endif ! if(l3.gt.0)
!..................................................................
!     Psi1:  Sigma3(j+2,m-2k-j,m-2k+1)=>Sigma1(j+2,m-2k-j,m-2k+1) term
!     Psi2:  Sigma3(j+2,m-2k-j,m-2k+1)=>Sigma1(j+2,m-2k-j,m-2k+1) term
!..................................................................
                cons31=cons22*fctrl(2*l3)*.5**(2*l3)/fctrl(l3)**2
                cons32=cons23*fctrl(2*l3)*.5**(2*l3)/fctrl(l3)**2
                do l4=0,2*l3
                  cons41=cons31*choose(2*l3,l4)
                  cons42=cons32*choose(2*l3,l4)
                  ig0=m-2*l1-l2+2*l3-l4
                  ig1=ig0+1
                  ia0=m-2*l1-l4+1
                  ia1=ia0-1
                  ivn=mod(l4,2)+1
                  idd=3-ivn
                  do j=2,jx
                    tam1(j)=tam1(j)-cons42*gman(ig0,ia0,j)* &
                      ( gamman(j,1)*tamt1(ivn,j,ia1,ig0)+ &
                      alphan(j,-1)*tamt1(idd,j,ia0,ig1))
                    tam2(j)=tam2(j)-cons41*gman(ig0,ia0,j)* &
                      ( gamman(j,1)*tamt1(ivn,j,ia1,ig0)+ &
                      alphan(j,-1)*tamt1(idd,j,ia0,ig1))
                    tam4(j)=tam4(j)-cons42* &
                      (dgawv(ig1,ia0,j)*tamt1(ivn,j,ia1,ig0)+ &
                      dgawv(ig0,ia1,j)*tamt1(idd,j,ia0,ig1))
                    tam5(j)=tam5(j)-cons42* &
                      (dgawvv(ig1,ia0,j)*tamt1(ivn,j,ia1,ig0)+ &
                      dgawvv(ig0,ia1,j)*tamt1(idd,j,ia0,ig1))
                  end do
                end do ! l4 = 0 : 2*l3
              end do ! l3
            else
!.......................................................................:
!     Case 2:  l2 even
!.......................................................................:
              cons21=cons1*(fctrl(l2+2)*.5**(l2+2))/ &
                (dfloat(l2+2)*fctrl((l2+2)/2)**2)
              cons22=cons21*(l2+3)/dfloat(2*(l2+1))
              cons23=cons1*(l2+2)*fctrl(l2/2)**2*2.**l2/ &
                (dfloat(l2+1)*fctrl(l2+1))
!..................................................................
!     Psi1:  Sigma3(j+2,m-2k-j,m-2k+1)=>Sigma2(0,m-2k-j,m-2k+1) term
!     Psi2:  Sigma3(j+2,m-2k-j,m-2k+1)=>Sigma2(0,m-2k-j,m-2k+1) term
!..................................................................
              ig0=m-2*l1-l2
              ia0=m-2*l1+1
              do j=2,jx
                tam1(j)=tam1(j)-cons22*gman(ig0,ia0,j)* &
                  (asnha(j)*tamt1(2,j,ia0,ig0)+ &
                  tamt2(1,j,ia0,ig0))
                tam2(j)=tam2(j)-cons21*gman(ig0,ia0,j)* &
                  (asnha(j)*tamt1(2,j,ia0,ig0)+ &
                  tamt2(1,j,ia0,ig0))
                tam4(j)=tam4(j)-cons22* &
                  (dgaswv(ig0,ia0,j)*tamt1(2,j,ia0,ig0)+ &
                  dgawv(ig0,ia0,j)*tamt2(1,j,ia0,ig0))
                tam5(j)=tam5(j)-cons22* &
                  (dgaswvv(ig0,ia0,j)*tamt1(2,j,ia0,ig0)+ &
                  dgawvv(ig0,ia0,j)*tamt2(1,j,ia0,ig0))
              end do
              do l3=0,l2/2+1
!..................................................................
!     Psi3:  Sigma3(j+1,m-2k-j,m-2k+1)
!..................................................................
                if (l3 <= l2/2) then
                  cons31=cons23*fctrl(2*l3)*.5**(2*l3)/ &
                    fctrl(l3)**2
                  do l4=0,2*l3
                    cons41=cons31*choose(2*l3,l4)
                    ig0=m-2*l1-l2+2*l3-l4
                    ig1=ig0+1
                    ia0=m-2*l1-l4+1
                    ia1=ia0-1
                    ivn=mod(l4,2) + 1
                    idd=3-ivn
                    do j=2,jx
                      tam3(j)=tam3(j)+cons41*gman(ig0,ia0,j)* &
                        ( gamman(j,1)*tamt1(ivn,j,ia1,ig0)+ &
                        alphan(j,-1)*tamt1(idd,j,ia0,ig1))
                      tam6(j)=tam6(j)+cons41* &
                        (dgawv(ig1,ia0,j)*tamt1(ivn,j,ia1,ig0)+ &
                        dgawv(ig0,ia1,j)*tamt1(idd,j,ia0,ig1))
                    end do
                  end do ! l4= 0 : 2*l3
                endif
!..................................................................
!     Psi1:  Sigma3(j+2,m-2k-j,m-2k+1)=>Sigma1(j+2,m-2k-j,m-2k+1) term
!     Psi2:  Sigma3(j+2,m-2k-j,m-2k+1)=>Sigma1(j+2,m-2k-j,m-2k+1) term
!..................................................................
                if(l3 > 0) then
                  cons31=cons21*fctrl(l3)*fctrl(l3-1)*2.**(2*l3-1) &
                    /fctrl(2*l3)
                  cons32=cons22*fctrl(l3)*fctrl(l3-1)*2.**(2*l3-1) &
                    /fctrl(2*l3)
                  do l4=0,2*l3-1
                    cons41=cons31*choose(2*l3-1,l4)
                    cons42=cons32*choose(2*l3-1,l4)
                    ig0=m-2*l1-l2+2*l3-1-l4
                    ig1=ig0+1
                    ia0=m-2*l1-l4+1
                    ia1=ia0-1
                    ivn=mod(l4,2) + 1
                    idd=3-ivn
                    do j=2,jx
                      tam1(j)=tam1(j)-cons42*gman(ig0,ia0,j)* &
                        ( gamman(j,1)*tamt1(ivn,j,ia1,ig0)+ &
                        alphan(j,-1)*tamt1(idd,j,ia0,ig1))
                      tam2(j)=tam2(j)-cons41*gman(ig0,ia0,j)* &
                        ( gamman(j,1)*tamt1(ivn,j,ia1,ig0)+ &
                        alphan(j,-1)*tamt1(idd,j,ia0,ig1))
                      tam4(j)=tam4(j)-cons42* &
                        (dgawv(ig1,ia0,j)*tamt1(ivn,j,ia1,ig0)+ &
                        dgawv(ig0,ia1,j)*tamt1(idd,j,ia0,ig1))
                      tam5(j)=tam5(j)-cons42* &
                        (dgawvv(ig1,ia0,j)*tamt1(ivn,j,ia1,ig0)+ &
                        dgawvv(ig0,ia1,j)*tamt1(idd,j,ia0,ig1))
                    end do
!!!     ~ m,l1,l2,l3,l4,ia1,ig0
                  end do ! l4= 0 : 2*l3-1
                endif    ! if(l3>0)
              end do ! l3= 0 : l2/2+1
            endif    ! l2 odd/even
          end do ! l2= 0 : m-2*l1
!!!     ~   tamt2(1,3,ia1,ig0),tamt2(2,3,ia1,ig0)
        end do ! l1= 0 : m/2

!..................................................................
!     Calculate the Terms in the Local Coefficients
!..................................................................
        anr1=4.*pi*cnorm
        anr2=anr1/cnorm2
        do j=2,jx
          tam7(j)=-anr2*gamman(j,1)*xsq(j)*tam6(j)
          tam8(j)=anr1*xsq(j)* &
            (gamman(j,3)*tam5(j)+ &
            gamman(j,1)*x(j)*tam4(j)*cnorm2i+ &
            .5*gamman(j,1)*tam2(j)*cnorm2i)
          tam9(j)=anr1*gamman(j,1)*(tam4(j)-xi(j)*tam1(j))
          tam10(j)=-anr2*gamman(j,-1)*tam3(j)
          tam11(j)=anr1*(gman(1,1,j)*tam4(j)/cnorm+ &
            .5*gamman(j,-1)*tam2(j)*cnorm2i)
          tam12(j)=anr1*gman(-1,2,j)*tam1(j)/cnorm2
        end do
        call tmr_stop(kt_cfpint)

!     Save the factors that depend on velocity, for this l and m.
!     The sum over l and m is done in cfpsumlm. !SF[2026-12-27]
        nlm=nlm+1
        llm(nlm)=ileff
        mlm(nlm)=m
        do j=1,jx
          tlm(j,nlm,1)=tam7(j)*gamefac(j,k)
          tlm(j,nlm,2)=tam8(j)*gamefac(j,k)
          tlm(j,nlm,3)=tam9(j)*gamefac(j,k)
          tlm(j,nlm,4)=tam10(j)*gamefac(j,k)
          tlm(j,nlm,5)=tam11(j)*gamefac(j,k)
          tlm(j,nlm,6)=tam12(j)*gamefac(j,k)
        enddo
      end do ! m (Legendre)
!     end of loop over orbit l
    end do

!     Sum over l and m, bounce average, and add to all gen. species
    call cfpsumlm(k,madd,nlm,llm,mlm,jx,lz*(mx+1),tlm)

!     end of loop over gen. species k
  end do
700 continue
!..................................................................
!     define needed coefficients at pass/trapped boundary
!..................................................................
  if (cqlpmod /= "enabled") then
    do k=1,ngen
      do j=1,jx
        cal(itl,j,k,lcof_)=0.25*vptb(itl,lr_) * ( cal(itl-1,j,k,lcof_)/ &
          vptb(itl-1,lr_)+2.*cal(itl+1,j,k,lcof_)/vptb(itl+1,lr_) &
          +cal(itu+1,j,k,lcof_)/vptb(itu+1,lr_) )
        cbl(itl,j,k,lcof_)=0.25*vptb(itl,lr_) * ( cbl(itl-1,j,k,lcof_)/ &
          vptb(itl-1,lr_)+2.*cbl(itl+1,j,k,lcof_)/vptb(itl+1,lr_) &
          +cbl(itu+1,j,k,lcof_)/vptb(itu+1,lr_) )
        cal(itu,j,k,lcof_)=cal(itl,j,k,lcof_)
        cbl(itu,j,k,lcof_)=cbl(itl,j,k,lcof_)
      end do
    end do
  endif
!..................................................................
  if (madd == 2) call cfpsymt

  do k=1,ngen
    call dscal(iyjx,one/tnorm(k),cal(1,1,k,lcof_),1)
    call dscal(iyjx,one/tnorm(k),cbl(1,1,k,lcof_),1)
    call dscal(iyjx,one/tnorm(k),ccl(1,1,k,lcof_),1)
    call dscal(iyjx,one/tnorm(k),cdl(1,1,k,lcof_),1)
    call dscal(iyjx,one/tnorm(k),cel(1,1,k,lcof_),1)
    call dscal(iyjx,one/tnorm(k),cfl(1,1,k,lcof_),1)
    call dscal(iyjx,one/tnorm(k),eal(1,1,k,1,lcof_),1)
    call dscal(iyjx,one/tnorm(k),ebl(1,1,k,1,lcof_),1)
    call dscal(iyjx,one/tnorm(k),eal(1,1,k,2,lcof_),1)
    call dscal(iyjx,one/tnorm(k),ebl(1,1,k,2,lcof_),1)
!..................................................................
!     For the case that colmodl=3, a positive definite operator
!     is not guaranteed. This is a bastardized, hybrid collisional
!     model (see the input information in the input deck or the
!     user manual) and should be used with care. Caveat emptor!
!     In any case if we get negative diffusion from the model,
!     it is set to zero to keep the code from blowing up.
!..................................................................
    if (colmodl == 3) then
      do j=1,jx
        do i=1,iy
          if(cbl(i,j,k,lcof_) < 0.) then
            cbl(i,j,k,lcof_)=em100
          endif
          if(cfl(i,j,k,lcof_) < 0.) then
            cfl(i,j,k,lcof_)=em100
          endif
        end do
      end do
    endif
  end do
  return
end subroutine cfpcoefr

end module cfpcoefr_mod
