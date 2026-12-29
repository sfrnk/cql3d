module eqrhopsi_mod
  use aminmx_mod, only: aminmx
  use eqflxavg_mod, only: eqflxavg
  use eqfpsi_mod, only: eqfpsi
  use eqonovrp_mod, only: eqonovrp
  use eqorbit_mod, only: eqorbit
  use eqvolpsi_mod, only: eqvolpsi
  use error_m, only: run_error, txt
  use exlin_mod, only: exlin
  implicit none
  private
  public :: eqrhopsi

contains

subroutine eqrhopsi(generate)
  use param_m
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use work_m
  use mpi_m
  integer :: i, iminval, ir, irc, itestl, itestr, ival, izmag, j, jpsimnl, jpsimnr, &
    jr, jrmaxp, jrpsmxl, jrpsmxr, jz, jzmaxp, jzpsimx, kmax, kmin, l, npoints
  real(dp) :: amax, areac, bmod00, bpolsqa_, bthr00, btor00, del_psi, delpsi, dr, drr, &
    drrr, dvolum, dzz, dzzz, epsicon_, eqfh, eqpmn1, eqpmn2, eqpsimax, eqpsimin, &
    eqrph, er1, er2, erlocal, ez1, ez2, ezlocal, flxavgd_, onovrp1, onovrp2, psi1, &
    psi2, psilocal, psimag_old, rmag_old, rstart, terp2, volum, z1, z2, zmag_old, &
    zmaxpsi_, zstart
  character(8) :: generate
  character(8) :: eqmirror

  integer, parameter :: nworka = 3*nconteqa+1
  real(dp) :: workk(nworka)

!..................................................................
!     This routine determines an array eqrho(eqpsi(k)) where
!     k=1,...,nconteqn, eqpsi is a value of psi (equilibrium
!     psi_poloidal) and eqrho is the associated  radial coordinate
!     (sqrt(toroidal flux),sqrt(area), sqrt(volume),
!     radial extent of flux surface, normalized poloidal flux,
!     or normalized sqrt(pol flux), according to the value
!     of radcoord.  See cqlinput_help.)
!     The eqpsi array can be provided externally
!     (generate="disabled") or it can be generated within
!     this routine (generate="enabled"). [It is called with
!     generate="enabled" from eqcoord when lr_.eq.lrzmax.]
!     Also, determines some approximate geometric quantities
!     of the eqdsk.
!..................................................................

!......................................................................
!     General, non-circular flux-surface psi values, epsi, have been
!     set up from eqdsk, topeol, or elliptical plasma models, depending
!     on eqmod.ne.'disabled' and eqsource.  epsi, at this point is an
!     decreasing function from the magnetic axis to the plasam edge.
!     For eqmod.ne.'disabled', namelist eqsource gives the source of
!     equilibrium flux surface data, giving flux (epsi) on a regular
!     cylindrical coordinate R,Z-grid.  Also provided is f=R*B_phi.
!     If eqsource="ellipse", then epsi, R, Z etc are determined
!     from a subroutine eqelpse, and f is determined arbitrarily from
!     an input parameter fpsimodl.
!     In order to solve the orbit equations it will be necessary to
!     know all the derivatives of epsi up to second order. A 2-D
!     spline package will be used. Set up the NCAR spline package.
!     Ordinarily the pol. flux psi value associated with the flux
!     surface of interest will be labeled by common variable epsicon_.
!
!     091016: Setup of 2D splines and the rmaz,zmag re-calculation
!             below has been moved up from subroutine eqorbit,
!             to facilitate de-updown-symmetrization.

!     Calls to the current subroutine eqrhospi are from eqcoord, in
!     descending order lr_=lrzmax,1,-1.
!......................................................................

  if (lr_ == lrzmax) then   !Called on first run through.
    ibd(1)=4
    ibd(2)=4
    ibd(3)=4
    ibd(4)=4
    eqmirror="disabled"
    if( eqsource == "eqdsk".and.machine == "mirror") then
      eqmirror="enabled"
    else
      eqmirror="disabled"
    endif
    if(eqsource == "mirror1" .or. eqmirror == "enabled") then
       ! in this case er(nnr) grid starts from R=0, and rmag=0.
       ! The pol.flux function has zero derivative at R=0,
       !i.e. dPSI/dR=0 at any Z.
      epsirr(1,1:nnza)=0.d0 ! at ir=1 (R=0) boundary, for all iz
      ibd(1)=2 ! means:
      !=2 the first derivative of f(x,y)==epsi(R,Z) with respect
      !to x is given at (x(1),y(j)) and placed into fxx==epsirr(1,:)
    endif

!       2D bicubic spline coeffs of poloidal flux. epsi has sign change
!       after reading eqdsk, so psimag is max psi, psilim is less.
    call coeff2(nnr,er,nnz,ez,epsi,epsirr,epsizz,epsirz,nnra,ibd, &
      wkepsi)
!..................................................................
!     Now determine the exact location of the magnetic axis. From
!     The point of view of the spline package it is somewhere
!     between er(imag-1) and er(imag+1). Use Newton iteration.
!     imag was determined in subroutine eqrhopsi.
!..................................................................

!     Simple search for more accurate rmag, based in bi-cubic spline
!     of the equilibrium data.  Above simple Newton-Raphson failed
!     for high beta (shifted flux surface) equilibria (bobh, 960309).
!     [BH091017: Maybe could be cured by better starting imag derived
!     from the input equilibrium raxis,zaxis, as below?]
!     It is assumed here that the magnetic axis is at a maximum
!     of psi.   Up-down symmetry (zmag=0.) assumed.
!
!     BH091018:  Should touchup following calc of the magnetic
!                axis with a Newton-Raphson iteration.  Inaccurate
!                magnetic axis location probably limits minimum
!                rya() which can be successfully used.
    rmag_old=rmag ! From eqdsk
    zmag_old=zmag
    psimag_old=psimag

    if (eqsym /= "none") then  !i.e., assuming mag axis at 0.
      drr=er(2)-er(1)
      dzz=ez(2)-ez(1)
      imag=nint((rmag-er(1))/drr)+1  !nint() is nearest integer
      jmag=nint((zmag-ez(1))/dzz)+1
      if(imag > 1)then
        er1=er(imag-1)
        er2=er(imag+1)
        rmag=er(imag-1)
      else ! imag=1 (could be for eqsource="mirror1"
        er1=er(1)
        er2=er(2)
        rmag=er(1)
      endif
      zmag=0.
      psi1=terp2(rmag,zmag,nnr,er,nnz,ez,epsi,epsirr,epsizz, &
           epsirz,nnra,0,0)
      npoints=101
      dr=(er2-er1)/(npoints-1)
      do i=1,npoints
        erlocal=er1+(i-1)*dr
        psilocal=terp2(erlocal,zmag,nnr,er,nnz,ez,epsi,epsirr, &
             epsizz,epsirz,nnra,0,0)
        if (psilocal > psi1) then
          psi1=psilocal
          rmag=erlocal
        endif
      enddo
      psimag=terp2(rmag,zmag,nnr,er,nnz,ez,epsi,epsirr,epsizz, &
           epsirz,nnra,0,0)
      eqpsi(1)=psimag

    else  !i.e.  No symmetrization: Uses entire equilibrium
          !      Perform 2D search for magnetic axis
      drr=er(2)-er(1)
      dzz=ez(2)-ez(1)
      imag=nint((rmag-er(1))/drr)+1  !nint() is nearest integer
      jmag=nint((zmag-ez(1))/dzz)+1
!
      if(imag > 1)then
        er1=er(imag-1)
        er2=er(imag+1)
        rmag=er(imag-1)
      else ! imag=1 (could be for eqsource="mirror1"
        er1=er(1)
        er2=er(2)
        rmag=er(1)
      endif
      zmag=ez(jmag-1)
      ez1=ez(jmag-1)
      ez2=ez(jmag+1)  ! YuP[2015/05/03] Bug fix: was imag+1
      psi1=terp2(rmag,zmag,nnr,er,nnz,ez,epsi,epsirr,epsizz, &
           epsirz,nnra,0,0)
      npoints=101
      drrr=(er2-er1)/(npoints-1)
      dzzz=(ez2-ez1)/(npoints-1)
      do i=1,npoints
        do j=1,npoints
          erlocal=er1+(i-1)*drrr
          ezlocal=ez1+(j-1)*dzzz
          psilocal=terp2(erlocal,ezlocal,nnr,er,nnz,ez,epsi,epsirr, &
               epsizz,epsirz,nnra,0,0)
          if (psilocal > psi1) then
            psi1=psilocal
            rmag=erlocal
            zmag=ezlocal
          endif
        enddo
      enddo
      psimag=terp2(rmag,zmag,nnr,er,nnz,ez,epsi,epsirr,epsizz, &
           epsirz,nnra,0,0)
      eqpsi(1)=psimag
    endif  !On eqsym

    if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
      if (lserial) write(*,*)'eqrhopsi: psilim=',psilim
      if (lserial) write(*,'(a,i6,2e13.4)')'eqrhopsi: imag, rmag_old/new =', &
                                         imag, rmag_old, rmag
      if (lserial) write(*,'(a,i6,2e13.4)')'eqrhopsi: jmag, zmag_old/new =', &
                                         jmag, zmag_old, zmag
      if (lserial) write(*,'(a,2e13.4)')'eqrhopsi: psimag_old/new', &
                                      psimag_old, psimag
      if (lserial) write(*,'(a,e13.4)')'eqrhopsi: epsi(imag,jmag)=',epsi(imag,jmag)
      if (lserial) write(*,'(a,e13.4)')'eqrhopsi: er(imag)=',er(imag)
      if (lserial) write(*,'(a,e13.4)')'eqrhopsi: ez(jmag)=',ez(jmag)
    endif

  endif   !On lr_.eq..rzmax

!..................................................................
!     This routine  is called with generate="enabled" from eqcoord
!     when lr_.eq.lrzmax.  radcoord is namelist input indicating
!     the specific definition of the radial coordinate.
!..................................................................

  if (lserial) write(*,*)'eqrhopsi: generate,radcoord: ',generate,radcoord

  if (generate == "enabled") then     ! generate eqpsi
    nzc=jmag
    if(eqsource == "ellipse") psilim=0.
    nrc=imag
    amax=epsi(nrc,nzc) ! =psimag
    imag=nrc ! =1 in mirror machine
!       Find jpsimnr such that psi~psilim
    do j=nrc,nnr ! going from imag to larger R, along Z=zmag
      if (epsi(j,nzc) < psilim .and. amax > psilim) then
        iminval=j-1
        eqpmn1=epsi(iminval,nzc)
        go to 2 ! done, found: epsi(j,nzc) is outside of psilim
      endif     !      while epsi(j-1,nzc) was inside of psilim
      if (epsi(j,nzc) > amax) then
        amax=epsi(j,nzc)
        imag=j
      endif
    end do
    iminval=nnr
    eqpmn1=epsi(nnr,nzc)
2   continue
    jpsimnr=iminval + 1 - 1/(nnr+1-iminval)
    if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
      if (lserial) write(*,*)'eqrhopsi: iminval,jpsimnr=',iminval,jpsimnr
    endif
!
!       Find jpsimnl such that psi~psilim (at the inboard)
    jpsimnl= jpsimnr ! will be over-written in  a tokamak machine
    !(but in a mirror machine, the loop is skipped because nrc=1)
    do j=nrc-1,1,-1 !going from er(imag-1) to inner smaller er
      jpsimnl=j
      if(epsi(j,nzc) < psilim) go to 4
      if (epsi(j,nzc) > amax) then
        amax=epsi(j,nzc)
        imag=j
      endif
    end do
4   continue
    eqpsimin=eqpmn1
    eqpsimax=amax

!..................................................................
!     The eqpsi array will be chosen if possible so that it is spaced
!     between the value of psi at the magnetic axis and the value of
!     psi for a flux surface that passes through:
!     the point (R=rmag,Z=radmin) if eqsource="ellipse" or "miller",
!     and psilim if eqsource = "topeol" or "eqdsk" or "mirror1".
!..................................................................

    if ( (eqsource == "ellipse")  ) then
      if (ez(nnz) < radmin) call run_error('eqrhopsi','radmin='//txt(radmin)// &
        ' is larger than the half height of the mesh, '//txt(ez(nnz)))
      do i=nzc,nnz
        if (ez(i) >= radmin) go to 6
      end do
6     continue
      ival=i
      z1=ez(ival-1)
      z2=ez(ival)
      psi1=epsi(imag,ival-1)
      psi2=epsi(imag,ival)
      eqpmn2=(psi1-psi2)/(z1-z2)*(radmin-z1)+psi1
      eqpsimin=eqpmn2
      if (eqpmn1 > eqpmn2) eqpsimin=eqpmn1
    else if (eqsource == "miller") then
      eqpsimin=psilim !YuP[2020-07-09]
      eqpsimax=psimag !YuP[2020-07-09] (Was same as for eqsource.eq."ellipse")
    else if ( (eqsource == "eqdsk")  .or. & !Includes eqmirror enabled
              (eqsource == "tsc")    .or. &
              (eqsource == "mirror1")     ) then
!..................................................................
!     If an eqdsk equilibrium or a ONETWO equilibrium is being used
!     we already know psi at the limiter.
!..................................................................
      eqpsimin=psilim
      eqpsimax=psimag
    else if (eqsource == "topeol") then
!         Prior to moving calc of 2D spline of epsi to beginning of
!         this subroutine, following call appears to be a bug (BH091016).
!         [There must have been some prior rearrangement.]
      if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
        if (lserial) write(*,*)'eqrhopsi: rmaxcon,zmag,rmag =',rmaxcon,zmag,rmag
      endif
      psilim=terp2  (rmaxcon,zmag,nnr,er,nnz,ez,epsi,epsirr, &
        epsizz,epsirz,nnra,0,0)
      eqpsimin=psilim
      psimag=terp2(rmag   ,zmag,nnr,er,nnz,ez,epsi,epsirr, &
        epsizz,epsirz,nnra,0,0)
      eqpsimax=psimag
    endif

!..................................................................
!     Determine the array of psi values..
!     (Positioned on the epsi grid if nconteq.eq."psigrid",
!     equally spaced in psi if nconteq.ne."psigrid" and
!     nconteqn is a positive number)
!..................................................................
    eqpsi=eqpsimin !initialize (not for all indexes eqpsi is set below)
    if (nconteq /= "psigrid") then
!         Equispaced from Mag axis to psilim
!         (Could be problem in eqorbit if psilim surface has separatrix.
!          Could add a psifactr here, or improve eqorbit LCFS calc. BH).
!          Alternatively, we pull back eqpsi(nconteqn) slightly, as in
!          the nconteq.eq."psigrid" case.
      delpsi=(eqpsimax-eqpsimin)/(nconteqn-1)
      do j=1,nconteqn
        eqpsi(j)=-(j-1)*delpsi+eqpsimax !from eqpsimax down to eqpsimin
      end do
      ! Adjust the last point:
!          eqpsi(nconteqn)=eqpsi(nconteqn-1)+
!     +                    0.9*(eqpsi(nconteqn)-eqpsi(nconteqn-1))
      !YuP: which is same as
      eqpsi(nconteqn)=eqpsi(nconteqn-1)-0.9*delpsi
      !So, instead of reducing by the whole delpsi,
      ! we reduce by 0.9*delpsi, to stay away from eqpsimin
    else ! nconteq = "psigrid"
!         This calc of eqpsi values chooses eqpsi(nconteqn) slightly
!         inside the psilim flux surface.
      nconteqn=0
      !for a mirror machine imag=1, so the whole range 1:nnr can be used
      do j=imag,nnr
        ! as soon as epsi(j,nzc) got outside of psilim, then:
        if (epsi(j,nzc) <= eqpsimin) then
          !YuP[03-2016]  changed to .le. (was .lt.) see notes below.
          nconteqn=nconteqn+1
          !YuP[03-2016] The above line appears to have a flaw:
          !(Note: eqpsimin=psilim, and epsi(j,nzc) and eqpsi()
          ! are descending with j).
          !It can happen that at previous step,
          ! eqpsi(nconteqn-1) was exactly equal to eqpsimin.
          ! In this case, at present step, eqpsi(nconteqn)=eqpsimin
          ! and so we got two points with same value.
          !Correction made: changed .lt. to .le.,
          ! and the definition for the last point:
          if(     (eqpsi(nconteqn-1)-eqpsimin) > &
              0.5*(eqpsi(nconteqn-2)-eqpsi(nconteqn-1)) )then
            !The previous point was far enough from psilim;
            !Form the new (last) point, slightly inside psilim :
            del_psi= eqpsi(nconteqn-2)-eqpsi(nconteqn-1)
            !Note: del_psi is positive (because eqpsi is descending)
            ![this was corrected on 2017-12-05;
            !the wrong sign got from 03-2016/cql3d-mirror-version]
            eqpsi(nconteqn)= eqpsimin+del_psi*0.1
          else
            !The previous point too close from psilim;
            !Do not form the new point;
            !consider the previous points as the last :
            nconteqn=nconteqn-1 ! un-do the increment done above.
          endif
          go to 12 ! done, quit the loop
        endif
        eqpsi(j-imag+1)=epsi(j,nzc)
        !So, epsi(imag,nzc)   --> eqpsi(1)
        !    epsi(imag+1,nzc) --> eqpsi(2)
        !    epsi(imag+2,nzc) --> eqpsi(3)
        !    ..... until epsi(j,nzc) .le. eqpsimin
        !         (got onto or outside of LCFS)
        !          Then, eqpsi(nconteqn)= eqpsimin+del_psi*0.1
        nconteqn=j-imag+1
      end do
12    continue
    endif ! nconteq .ne. "psigrid"

    ! Check that eqpsi is strictly descending:
    do j=2,nconteqn
      if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
        if (lserial) write(*,'(a,i4,e16.8)')' j,eqpsi(j)-psilim=',j,eqpsi(j)-psilim
      endif
      if(eqpsi(j)-eqpsi(j-1) >= 0.d0)then
        call run_error('eqrhopsi','psi of the surfaces must decrease, but not from '//txt(j-1)// &
          ' to '//txt(j)//': '//txt(eqpsi(j-1:j)))
      endif
    enddo

  endif  ! On generate

!..................................................................
!     Determine the volume,... of the flux surface.
!..................................................................

  eqvol(1)=0.
  eqarea(1)=0.
  do j=2,nconteqn
    if (j == 2) then
      if (eqsource /= "ellipse") then
        eqcall="enabled"
      else if (eqsource == "ellipse" .and. n == 0) then
        eqcall="enabled"
      else
        eqcall="disabled"
      endif
    else
      eqcall="disabled"
    endif
    epsicon_=eqpsi(j)

    if(machine == "toroidal")then

      rstart=0.d0 ! OUTPUT, when kopt=1
      zstart=zmag ! OUTPUT, when kopt=1
      call eqorbit(1,epsicon_,rstart,zstart) ! kopt=1
      !YuP[2020-06-30] Added kopt=2, which allows tracing surface
      ! directly from point (rstart,zstart) when it is given in INPUT
      ! (in this case value of epsicon_ is not needed).
      ! For the original design, use kopt=1,
      ! which means: find the starting point from knowledge of epsicon_
      ! and zmag coordinate (stored in the data modules).
    else
      call run_error('eqrhopsi','machine="'//trim(machine)//'" should be "toroidal"')
    endif

    eqfopsi(j)=fpsi_
    eqrpcon(j)=rpcon_
    eqrmcon(j)=rmcon_
    eqzpcon(j)=zpcon_
    eqzmcon(j)=zmcon_
    eqorb="disabled"
    call eqvolpsi(epsicon_,volum,areac)
    eqvol(j)=volum
    eqarea(j)=areac
!..................................................................
!     Compute <1./R**2>, <1./R>
!..................................................................

    call eqonovrp(epsicon_,onovrp1,onovrp2)
    eqovrp(j,1)=onovrp1
    eqovrp(j,2)=onovrp2
!
    zmaxpsi_=0.
    do l=2,lorbit_
      zmaxpsi_=zmaxpsi_+(es_(l)-es_(l-1)) &
        /(.5*bpsi_(l)+.5*bpsi_(l-1))
    end do
    if (j == nconteqn) then
      do l=1,lorbit_
        tlorb1(l)=eqbpol_(l)**2
      end do
      call eqflxavg(epsicon_,tlorb1,bpolsqa_,flxavgd_)
      bpolsqlm=bpolsqa_/bmidplne_*zmaxpsi_/eqdells_
      bpolsqlm=bpolsqlm**2
    endif
    q_(j)=2.*fpsi_*onovrp2*zmaxpsi_/(twopi*bmidplne_)
  end do ! j=2,nconteqn

  eqrpcon(1)=rmag
  eqrmcon(1)=rmag
  if(rmag > em8)then ! rmag=0 in a mirror machine
    eqovrp(1,1)=1./rmag
    eqovrp(1,2)=1./rmag**2
  endif
  call eqfpsi(eqpsimax,fpsi_,fppsi_)
  eqfopsi(1)=fpsi_

!..................................................................
!     rmaxcon=point of intersection of "largest" flx surface with
!     midplane at low B field side; rmincon analogous for high field.
!     BH140122:  This calculation could be improved upon, since there
!     BH140122:  there are sometimes problems as the LCFS is
!     BH140122:  approached.  For example, consider ONETWO type calc
!     BH140122:  of the LCFS.
!..................................................................

  rmaxcon=rpcon_
  rmincon=rmcon_
  if(machine == "mirror") rmincon=-rmaxcon ! YuP[03-2016] ok?
  if(machine == "mirror") rmincon=0.1*er(2) ! YuP[03-2016] ok?
  if(machine == "mirror") rmincon=0.d0 ! YuP[03-2016] ok?

!..................................................................
!     Determine the toroidal flux array, eqrho.
!     Also determine the area associated with the flux surface.
!..................................................................

  eqrho(1)=0.0
  if (radcoord == "sqtorflx") then
    do j=2,nconteqn
      dvolum=(eqvol(j)-eqvol(j-1))
      eqrph=(eqovrp(j,2)+eqovrp(j-1,2))*.5
      eqfh=(eqfopsi(j)+eqfopsi(j-1))*.5
      eqrho(j)=eqrho(j-1)+eqrph*dvolum*eqfh/pi*0.5
    end do
    do j=2,nconteqn
      eqrho(j)=sqrt(eqrho(j)/pi/btor)
    end do

  elseif (radcoord == "sqarea") then
    do j=2,nconteqn
      eqrho(j)=sqrt(eqarea(j)/pi)
    end do

  elseif (radcoord == "sqvol") then
    do j=2,nconteqn
      eqrho(j)=sqrt(eqvol(j)/(2.*pi**2*rmag))
    end do

  elseif (radcoord == "rminmax") then
    do j=2,nconteqn
      eqrho(j)=0.5*(eqrpcon(j)-eqrmcon(j))
    end do

  elseif (radcoord == "polflx") then
    do j=2,nconteqn
      eqrho(j)=(eqpsi(j)-psimag)/(psilim-psimag)
    enddo

  elseif (radcoord == "sqpolflx") then
    do j=2,nconteqn
      eqrho(j)=(eqpsi(j)-psimag)/(psilim-psimag)
      if (eqrho(j) /= zero) eqrho(j)=sqrt(eqrho(j))
    enddo

  endif

  if (lserial) write(*,*)'eqrhopsi: psilim,psimag',psilim,psimag
  if (lserial) write(*,*)'eqrhopsi: rmag,zmag',rmag,zmag

  if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
    if (lserial) write(*,*)'eqrhopsi: eqpsi(j),j=1,nconteqn', &
                                        (eqpsi(j),j=1,nconteqn)
    if (lserial) write(*,*)'eqrhopsi: eqrho(j),j=1,nconteqn', &
                                        (eqrho(j),j=1,nconteqn)
  endif

  rhomax=exlin(eqrho(nconteqn-1),eqrho(nconteqn), &
    eqpsi(nconteqn-1),eqpsi(nconteqn),eqpsimin)
  radmin=rhomax
  btor00=fpsi_/rpcon_
  bthr00=eqbpol_(1)
  bmod00=sqrt(btor00**2+bthr00**2)
  if (lserial) write(*,*)'eqrhospi: rhomax = ',rhomax

!.................................................................
!     Setup 1D spline coeffs for eqrho (determined according to
!     radcoord) versus eqpsi(1:nconteqn).
!..................................................................

  i1p(1)=4
  i1p(2)=4
!     Change sign of eqpsi, to get asceding order necessary
!     for coeff1.  (Remember this when using the spline coeffs.)
  do j=1,nconteqn
    eqpsi(j)=-eqpsi(j)
  enddo
  call coeff1(nconteqn,eqpsi,eqrho,d2eqrho,i1p,1,workk)
!     Change back eqpsi sign.
  do j=1,nconteqn
    eqpsi(j)=-eqpsi(j)
  enddo

!.................................................................
!     Determine the maximum axial position for the plasma.
!..................................................................
  call aminmx(solz_,1,lorbit_,1,zmincon,zmaxcon,kmin,kmax)
  if (eqsym /= "none") then
    zmaxcon=max(abs(zmincon),abs(zmaxcon))
    zmincon=-zmaxcon
  endif
  if (lserial) write(*,*)'eqrhospi: zmincon,zmaxcon',zmincon,zmaxcon

!-----------------------------------------------------------------------
!     Determine some approx geometrical factors needed to calculate
!     the aspect ratio and the elongation [Assumes up-down symm.]
!     Could check for non-up-down symmetric case, BH091023.
!-----------------------------------------------------------------------
!     left and right radius of psi=psilim surface at midplane
!     assume magnetic axis is at the midplane of the eqdsk.
  izmag=jmag
  if(machine == "mirror")then
    rgeom1=rmag
    rgeom2=rpcon_
    rgeomp= rpcon_ !
    r0geomp= er(2) ! Not relevant, just any number >0
  else
    rgeom1=exlin(er(jpsimnl),er(jpsimnl+1), &
      epsi(jpsimnl,izmag),epsi(jpsimnl+1,izmag),eqpsimin)
    rgeom2=exlin(er(jpsimnr),er(jpsimnr-1), &
      epsi(jpsimnr,izmag),epsi(jpsimnr-1,izmag),eqpsimin)
!       minor radius of plasma surface
    rgeomp=0.5 * (rgeom2 - rgeom1)
!       geometrical center of plasma surface
    r0geomp=0.5 * (rgeom1 + rgeom2)
  endif
!
  irc=nnr/2 + 1
  do jz=izmag,nnz
    jzpsimx=jz
    if (epsi(irc,jz+1) < eqpsimin) go to 101
  end do
101 continue
!
  itestl=0
  itestr=0
  jrpsmxl=irc
  jrpsmxr=irc
  do ir=1,nnr-irc
    if (epsi(irc-ir,jzpsimx) < eqpsimin .and. itestl == 0) then
      jrpsmxl=irc - ir + 1
      itestl=1
    endif
    if (epsi(irc+ir,jzpsimx) < eqpsimin .and. itestr == 0) then
      jrpsmxr=irc + ir - 1
      itestr=1
    endif
    if (itestl == 1 .and. itestr == 1) go to 103
  end do
103 continue
!
  jrmaxp=irc
  jzmaxp=jzpsimx
  do jr=jrpsmxl,jrpsmxr
    do jz=jzpsimx+1,nnz
      if (epsi(jr,jz) < eqpsimin) then
        if (jz <= jzmaxp) go to 106
        jrmaxp=jr
        jzmaxp=jz
        go to 106
      endif
    end do
106 continue
  end do

!     not very precise, but used only for diagnostic of plasma elongation
  zgeomp=exlin(ez(jzmaxp-1),ez(jzmaxp), &
    epsi(jrmaxp,jzmaxp-1),epsi(jrmaxp,jzmaxp),eqpsimin)
!
  return
end subroutine eqrhopsi

end module eqrhopsi_mod
