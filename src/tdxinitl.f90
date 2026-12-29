module tdxinitl_mod
  use bcast_mod, only: bcast
  use error_m, only: run_error, txt
  use micgetr_mod, only: micgetr
  use profaxis_mod, only: profaxis1
  use tdinterp_mod, only: tdinterp
  use tdpro_mod, only: tdpro
  use tdtscinp_mod, only: tdtscinp
  use tdxin13d_mod, only: tdxin13d
  use tdxin23d_mod, only: tdxin23d
  use tdxin33d_mod, only: tdxin33d
  implicit none
  private
  public :: tdxinitl

contains

subroutine tdxinitl
  use param_m
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use ampf_m
  use equil_m
  use mpi_m
  use solver_m
  use work_m
  integer :: ij, it, itme, itme1, j, jtm, k, k1, k2, kk, kkk, ksingul, ku, l, l1, ll, &
    lrzp, m, melec, ndif_bnumb, nga, nsame_bnumb, nsame_bnumb1
  real(dp) :: dsum, e0, e1, e_out, fmaxx, fminn, hrz, hrz1, ram, roveramp, rrmax
  save
!..................................................................
!     This routine "fills in" input data parabolically. It also
!     computes the normalized radial mesh.
!..................................................................

  real(dp) :: titmp(250),detmp(250)
  real(dp) :: tmpt(njene)  !Temporary array, as in profiles.f90

!.......................................................................

!..................................................................
!     generate radial (rho) mesh. rya will be the normalized mesh.
!     rrz will be the intermediate (mid) mesh points. Later rz
!     will be defined to be the non-normalized actual radial
!     toroidal flux mesh.
!..................................................................

  if (rzset == "enabled") then

!..................................................................
!     use prespecified  rya() radial mesh in input deck...
!..................................................................

    rya(0)=0.
    rrz(0)=0.
    do ll=1,lrzmax-1
      if (rya(ll) < rya(ll-1)) then
        call run_error('tdxinitl','rya must increase: rya('//txt(ll-1)//')='//txt(rya(ll-1))// &
          ', rya('//txt(ll)//')='//txt(rya(ll)))
      endif
      rrz(ll)=(rya(ll+1)+rya(ll))*.5
    end do
    rrz(lrzmax)=1.
    go to 21

  elseif (roveram > 1.e-5) then ! (and rzset='disabled' case)
        ! default is 1.e-6

!..................................................................
!     code determines geometric mesh with smallest inverse aspect
!     ratio mesh point prespecified.
!..................................................................

    roveramp=roveram
    hrz=(1.d0-roveramp)/(lrzmax-1)
    hrz1=hrz*rfacz
    rrz(0)=0.
    rrz(1)=roveramp
    rrz(2)=rrz(1)+hrz1
    rrmax= 1.d0-roveramp
    call micgetr(lrzmax,rrmax,hrz1,ram,ksingul)
    do ll=3,lrzmax
      rrz(ll)=rrz(ll-1)+ram*(rrz(ll-1)-rrz(ll-2))
    end do

  else  ! (roveram.le.1.e-5 and rzset='disabled' case)

!..................................................................
!     code generates radial (rho) mesh geometrically with no minimum
!     mesh point prespecified.
!..................................................................

    hrz=1./lrzmax
    hrz1=hrz*rfacz
    rrz(0)=0.
    rrz(1)=hrz1
    rrmax=one
    call micgetr(lrzmax+1,rrmax,hrz1,ram,ksingul)
    if (ksingul == 1) call run_error('tdxinitl','no radial mesh with rfacz='//txt(rfacz))
    do ll=2,lrzmax
      rrz(ll)=rrz(ll-1)+ram*(rrz(ll-1)-rrz(ll-2))
    end do

  endif  ! On rzset.eq.'enabled' and two cases of roveram

  rya(0)=0.
  do ll=1,lrzmax
    rya(ll)=(rrz(ll-1)+rrz(ll))*.5
  end do
  if (roveram > 1.e-5) rya(1)=roveram
  ! Note: this reset of rya(1) may result in non-uniform rya grid
  ! at first three points.
  ! To be sure rya grid is uniform, set roveram to a very small value
  ! like roveram=1.e-8 (any value lt.1.e-5).
  ! Example: For roveram=1.e-8, lrz=50, rfacz=1.0 (rzset='disabled')
  ! rya grid is uniform in range [0.01;0.99], with step = 0.02.

  if (lroot) then
    write(*,'(a,2e13.4)')'tdxinitl: rrmax,ram=',rrmax,ram
    do ll=1,lrzmax
      write(*,'(a,i6,2e13.4)')'tdxinitl: ll,rrz,rya=',ll,rrz(ll),rya(ll)
    enddo
  endif

21 continue

!.......................................................................
!     determine array rovera
!.......................................................................

  do ll=1,lrzmax
    rovera(ll)=rya(ll)
    if (0 < rovera(ll) .and. rovera(ll) < 1.e-8) &
      rovera(ll)=1.e-8
    if (lserial) write(*,'(a,i4,2f8.5)')'tdxinitl: ll,rya,rovera=', &
                                   ll,rya(ll),rovera(ll)
  end do

!..................................................................
!     fill in input arrays between rya=0. and rya=1.
!     This determines density, temperature, source, etc profiles as
!     functions of the normalized radial coordinate rho. If density
!     and temperatures are to be specified as functions of psi
!     poloidal flux coordinate these arrays will be overwritten
!     in subroutine eqcoord
!     If eqsource="tsc" (running with tsc):
!     iprone=iprote=iproti="disabled" (set in tdtscinp).
!..................................................................

!..................................................................
!     If running with TSC code...
!..................................................................

  if (eqsource == "tsc") then
    call tdtscinp
    lrzp=lrzmax+1
    melec=2
    if (colmodl == 0 .or. colmodl == 2) melec=1
    !YuP[05-2017] Looks like in this case only ngen=1 is allowed
    call tdinterp("free","free",rho_,anecc,npsitm,rya(0),tr(0),lrzp)
    call tdinterp("free","free",rho_,tekev,npsitm,rya(0),tr1(0), &
      lrzp)
    call tdinterp("free","free",rho_,elecf,npsitm,rya(0),tr2(0), &
      lrzp)
    ngen=1
    if (melec == 2) nmax=nspc+1
    if (melec == 1) nmax=nspc
    ntotal=nmax+ngen
    kspeci(1,1)="e"
    kspeci(2,1)="general"
    fmass(1)=9.1095e-28
    bnumb(1)=-1.
    if (melec == 2) then
      nmax=nspc+1
      kspeci(1,2)="e"
      kspeci(2,2)="maxwl"
      fmass(2)=9.1095e-28
      bnumb(2)=-1.
    endif
    do m=1,melec
      do l=0,lrzmax
        reden(m,l)=tr(l)
        temp(m,l)=tr1(l)
        elecfld(l)=tr2(l)
      end do
    end do

!     If nspc.eq.1 then present tscout file does not specify the
!     impurity charge.  For the time being, specify the nspc=1-case
!     throught the cqlinput for species melec+1.

    if (nspc /= 1)  then
      do k=1,nspc
        kspeci(1,melec+k)="ion"
        kspeci(2,melec+k)="maxwell"
        fmass(melec+k)=amass(k)
        bnumb(melec+k)=achrg(k)
      end do
    endif  ! On nspc.ne.1
    do k=melec+1,melec+1+nspc
      ku=k-melec
      do l1=1,npsitm
        titmp(l1)=tikev(ku,l1)
        detmp(l1)=anicc(ku,l1)
      end do
      call tdinterp("free","free",rho_,titmp,npsitm,rya(0),tr1(0), &
        lrzp)
      if (nspc /= 1)  then
        call tdinterp("free","free",rho_,detmp,npsitm,rya(0) &
          ,tr(0),lrzp)
      else
        do j=0,lrzmax
          reden(melec+1,j)=reden(1,j)/bnumb(melec+1)
        end do
      endif
      do l=0,lrzmax
        reden(k,l)=tr(l)
        temp(k,l)=tr1(l)
      end do
    end do
  endif  ! On eqsource.eq."tsc"

!......................................................................
!     Profiles can be entered with "parabola", "spline",
!     or "asdex" option.
!     For iprozeff.ne."disabled", there are only two different ion Z's.
!......................................................................

!     density

  do k=1,ntotal

!     If iprozeff.ne."disabled", only set electron profile here.
    if (iprozeff /= "disabled" .and. &
         (k /= kelecg .and. k /= kelecm)) cycle

    if (iprone == "parabola")  then

      call tdxin13d(reden,rya,lrzmax,ntotala,k,npwr(0),mpwr(0))

    elseif (iprone == "spline")  then

      if (enein(1,k) /= zero) then

        call tdinterp("zero","linear",ryain,enein(1,k),njene, &
             rya(1),tr(1),lrzmax)
        tr(0)=enein(1,k)
        do ll=0,lrzmax
          reden(k,ll)=tr(ll)
        end do
      else
!BH131029: Following do only correct for tr already set when
!BH131029: k.eq.kelecg??
        if (lroot) write(*,*) 'tdxinitl: Check coding here'
        do ll=0,lrzmax
          reden(k,ll)=tr(ll)/abs(bnumb(k))
        end do
      endif

    elseif (iprone == "asdex")  then

      do ll=0,lrzmax
        reden(k,ll)=1.e14*tdpro(rya(ll),radmin/100.,acoefne) &
             /abs(bnumb(k))
      end do

    endif ! iprone

  end do ! k

!......................................................................
!     Finish up with zeff and ions if iprozeff.ne."disabled"
!
!     If have 2 ion species with Zi braketing Zeff, with charge
!     neutrality, we use
!     n1=ne*(Zeff-Z2)/(Z1*(Z1-Z2)), and similarly for n2.
!     Apportion the ion density, if have .ge.2 ions with same Z.
!......................................................................
  if (iprozeff /= "disabled") then  !endif on line 484

    if (iprozeff == "parabola") then
      e0=zeffin(0) !YuP[2019-12-29]
      e1=zeffin(1) !YuP[2019-12-29]
      do ll=1,lrzmax
!BH131029:  Should be zeffscal multiplier, consistent with spline case??
        call profaxis1(e_out,npwrzeff,mpwrzeff,e0,e1,rya(ll)) !YuP[2019-12-29]
        zeff(ll)=e_out !YuP[2019-12-29]
      enddo
    elseif (iprozeff == "spline") then
      do ij=1,njene
        zeffin(ij)=zeffscal*zeffin(ij)
      enddo
      call tdinterp("zero","linear",ryain,zeffin(1),njene,rya(1), &
           zeff(1),lrzmax)
    elseif (iprozeff == "prbola-t") then
      do it=1,nbctime
        zeffc(it)=zeffscal*zeffc(it)
        zeffb(it)=zeffscal*zeffb(it)
      enddo
    elseif (iprozeff == "curr_fit") then !YuP[2019-10-31]
      do it=1,nbctime
        zeffc(it)=zeffscal*zeffc(it)
        zeffb(it)=zeffscal*zeffb(it)
      enddo
    elseif (iprozeff == "spline-t") then
       !scaled in profiles
      continue
    endif ! iprozeff.eq.

    if (lroot) write(*,*)'tdxinitl, zeff(1:lrzmax)= ',(zeff(ll),ll=1,lrzmax)

!     Check that range of bnumb for Maxl species brackets zeff
!     Skip if iprozeff=prbola-t or spline-t, since profiles called later
    if (iprozeff == "parabola" .or. iprozeff == "spline") then
      fmaxx=0.
      fminn=1000.
      do k=1,nionm
        if (lroot) write(*,*)'k,kionm(k),bnumb(kionm(k))=', &
                   k,kionm(k),bnumb(kionm(k))
        fmaxx=max(fmaxx,bnumb(kionm(k)))
        fminn=min(fminn,bnumb(kionm(k)))
      enddo
      !YuP[03-2017] For iprozeff.eq."spline", zeff() is found from spline
      !             using zeffin
      do ll=1,lrzmax
        if(zeff(ll) > fmaxx .or. zeff(ll) < fminn) then
          call run_error('tdxinitl','zeff='//txt(zeff(ll))//' at surface '//txt(ll)// &
            ' is not between the smallest and largest bnumb of the Maxwellian ions, '// &
            txt([fminn,fmaxx]))
        endif
      end do
    endif  !On iprozeff

!     Check number of ion Maxwl species with different bnumb
!     (Need at least two in order to fit zeff. Check ainsetva.f90.)
    if (nionm < 2) call run_error('tdxinitl','iprozeff needs two Maxwellian ion species')
    ndif_bnumb=1
    do k=2,nionm
      if (abs(bnumb(kionm(k))/bnumb(kionm(1))-1.) > 0.01) &
           ndif_bnumb=ndif_bnumb+1
    enddo

    if (lroot) then
      write(*,*)
      write(*,*)'tdxinitl: Number Maxl ion species w diffrnt bnumb'
      write(*,*)'tdxinitl: ndif_bnumb= ',ndif_bnumb
      write(*,*)
    endif

!     Interpolate input ion densities onto rya grid
    if (iprone == "parabola")  then

      do kk=1,nionm
        k=kionm(kk)
        call tdxin13d(reden,rya,lrzmax,ntotala,k,npwr(0),mpwr(0))
      enddo

    elseif (iprone == "spline")  then

      do kk=1,nionm
        k=kionm(kk)
        if (enein(1,k) /= zero) then
          call tdinterp("zero","linear",ryain,enein(1,k),njene, &
               rya(1),tr(1),lrzmax)
          tr(0)=enein(1,k)
          do ll=0,lrzmax
            reden(k,ll)=tr(ll)
          enddo
        else
          do ll=0,lrzmax
            reden(k,ll)=tr(ll)/abs(bnumb(k))
          enddo
        endif
      enddo
    endif ! iprone

!     If all ion species have different bnumb, then set ion densities
!     to 1, compatible with following situation of multiple ion species
!     with the same bnumb().
!     They will be recalculated below from zeff and electron density.
!
!     Save ratios of densities for Maxwl ions with same charge in reden
!     to be used in following ion density calc from zeff.
!     (First nsame_bnumb ions have same charge.  These are ion species
!     at the head of the ion species list.)

    if (nionm == ndif_bnumb) then
      nsame_bnumb=0               !i.e., =0 if all diff bnumb ions
    else
      nsame_bnumb=nionm-ndif_bnumb+1 ! .ge.2, for 2 or more the same
    endif
    if (nsame_bnumb > 0) then  !i.e., 2 or more ions have same bnumb.
                                !Densities will contain density ratios.
                                !Equal-bnumb() species at beginning of
                                !Maxl ions.
!        Renormalizing the density ratios as fractions for equal-bnumb:
      do ll=1,lrzmax
        dsum=0.
        do k=1,nsame_bnumb
          dsum=dsum+reden(kionm(k),ll)
        enddo
        do k=1,nsame_bnumb
          reden(kionm(k),ll)=reden(kionm(k),ll)/dsum
        enddo
      enddo

    endif  ! on nsame_bnumb.gt.0

!     Set rest of ion densities to 1.
    do kk=nsame_bnumb+1,nionm
      k=kionm(kk)
      do l=0,lrzmax
        reden(k,l)=one
      enddo
    enddo

!     NOTE: reden(k, ) on rhs of following reden(,) formulas is
!     density ratio, .le.1. for diff species with same bnumb.
    if (nsame_bnumb == 0) then
      nsame_bnumb1=nsame_bnumb
    else
      nsame_bnumb1=nsame_bnumb-1
    endif
    if(nionm > 0)then ![2022-05-26] added nionm condition
      do k=kionm(1),kionm(nionm)
!        For k pointing to equal-bnumb species (2 or more)
!        k1,k2 indicate bnumb values to use
        if (k <= (kionm(1)+nsame_bnumb1)) then
          k1=k
          k2=kionm(nionm)
!        For k beyond equal-bnumb species
        else
          k1=k
          k2=kionm(1)
        endif
        if (iprone == "parabola") then
          reden(k,0)=reden(kelec,0)*reden(k,0)*(zeff(1) &
               -bnumb(k2))/(bnumb(k1)-bnumb(k2))/bnumb(k1)
          !YuP: From the above, reden can be a small negative value,
          !because of a rounding error. Add lower limit =0.d0
          reden(k,0)=max(reden(k,0),zero) !YuP[2018-09-18] added
          do ll=1,lrzmax
            reden(k,ll)=reden(kelec,ll)*reden(k,ll)*(zeff(ll) &
                 -bnumb(k2))/(bnumb(k1)-bnumb(k2))/bnumb(k1)
         !YuP: From the above, reden can be a small negative value,
         !because of a rounding error. Add lower limit =0.d0
            reden(k,ll)=max(reden(k,ll),zero) !YuP[2018-09-18] added
          end do

        elseif(iprone == "spline") then
          do ll=1,lrzmax
            reden(k,ll)=reden(kelec,ll)*reden(k,ll)*(zeff(ll) &
                 -bnumb(k2))/(bnumb(k1)-bnumb(k2))/bnumb(k1)
         !YuP: From the above, reden can be a small negative value,
         !because of a rounding error. Add lower limit =0.d0
            reden(k,ll)=max(reden(k,ll),zero) !YuP[2018-09-18] added
          enddo
        endif
      end do
    endif !(nionm.gt.0) ![2022-05-26] added nionm condition

!     Copy Maxwellian ion densities to any ion general species
!     in order of the indexes.

    do k=1,niong
      if (nionm >= niong) then
        do l=0,lrzmax
          reden(kiong(k),l)=reden(kionm(k),l)
        enddo
      endif
    enddo

  endif  ! on iprozeff.eq."parabola" .or. iprozeff.eq."spline"

!     Renormalize densities using enescal
  !YuP[2022-03-10] Added distinction between time-independent
  !and time-dependent rescaling.
  if(iprone == 'spline' .or. iprone == 'parabola' &
     .or. iprone == "asdex" )then ! t-independent
    do k=1,ntotal
      do l=0,lrzmax
        reden(k,l)=enescal*reden(k,l)
      enddo
    enddo
  elseif(iprone == "spline-t" .or. iprone == "prbola-t")then
    !Time-dependent
    ![2022-03-10] moved this rescaling from profiles.f90 to tdxinitl
    redenc(1:nbctimea,1:ntotala)= enescal*redenc(:,:)
    redenb(1:nbctimea,1:ntotala)= enescal*redenb(:,:)
    enein_t(1:njenea,1:ntotala,1:nbctimea)=enescal*enein_t(:,:,:)
    !The original namelist input is rescaled,
    !so that there is no need to rescale at each time step.
  else !Just in case, if new iprone is added but forgot to include
    call run_error('tdxinitl','iprone="'//trim(iprone)//'" is not an option')
  endif

!     electron temperature

  if (iprote == "parabola" .or. iprote == 'prb-expt')then
    !Setup parabolic profiles,
    ! based on values of temp(k,lr=0) and temp(k,1) in cqlinput
    do k=1,ntotal
      if (bnumb(k) == -1.) then
        call tdxin13d(temp,rya,lrzmax,ntotala,k,npwr(k),mpwr(k))
        temp_expt_T0(k,1:lrza)=temp(k,1:lrza) ! save initial values
        !(in case of iprote.eq.'prb-expt', temp() will be dropping,
        ! see subr.profiles)
        temp_expt_T1(k,1:lrza)=temp(k,1:lrza) ! This will be set,
        !as soon as pellet reaches surface ll
      endif
    end do
  elseif (iprote == "spline")  then
    do k=1,ntotal
      if(bnumb(k) == -1.)  then
        call tdinterp("zero","linear",ryain,tein,njene,rya(1), &
             tr(1),lrzmax)
        tr(0)=tein(1)
        do ll=0,lrzmax
          temp(k,ll)=tr(ll)
        end do
      endif
    end do

  elseif(iprote == 'spl-expt')then !start (iprote.eq.'spl-expt') !YuP[2019-10-17]

    if (nbctime > 0) then
      !YuP[2019-10-17] In case of restart, we need to find a proper
      !itme in the list of bctime(itme), get temp() profile from
      !the list (actually do time interpolation between itme and itme+1
      !points) and then save this profile into temp_expt_T0(k,1:lrza)
      if (tmdmeth == "method1") then
        itme=0
        do jtm=1,nbctime
          if (timet >= bctime(jtm)) itme=jtm
        enddo
        itme1=itme+1
      endif
      if (itme == 0) then
        do l=1,njene
          tmpt(l)=tein_t(l,1) !Electron temperature
        enddo
      elseif (itme < nbctime) then
        do l=1,njene !time interpolation between itme and itme+1 points
          tmpt(l)=tein_t(l,itme)+(tein_t(l,itme1)-tein_t(l,itme)) &
                /(bctime(itme1)-bctime(itme))*(timet-bctime(itme))
        enddo
      else ! itme.ge.nbctime
        do l=1,njene
          tmpt(l)=tein_t(l,nbctime)
        enddo
      endif
      ! Now setup the profile over rya grid.
      do k=1,ntotal ! scan all, but apply only to electron species
        if(bnumb(k) == -1.)  then ! can be kelecg or kelecm
          call tdinterp("zero","linear",ryain,tmpt,njene,rya(1), &
               tr(1),lrzmax)
          tr(0)=tmpt(1)
          do ll=0,lrzmax
            temp(k,ll)=tr(ll)
            if(temp(k,ll) <= 0.001)then
              if (lroot) then
                write(*,*)'tdxinitl:temp<0.001.  tmpt(1:njene)=',tmpt
                write(*,*)'temp<0.001.  temp(k,ll)=',k,ll,temp(k,ll)
              endif
            endif
          enddo ! ll
        endif ! bnumb(k).eq.-1.
        temp_expt_T0(k,1:lrza)=temp(k,1:lrza) !save initial values
        !(in case of iprote.eq.'spl-expt', temp() will be dropping,
        ! see subr.profiles)
        temp_expt_T1(k,1:lrza)=temp(k,1:lrza) ! This will be reset,
        !as soon as pellet reaches surface ll
      enddo ! k
    endif ! nbctime.gt.0
    ! done (iprote.eq.'spl-expt') !YuP[2019-10-17]

  elseif (iprote == "asdex")  then
    do k=1,ntotal
      if(bnumb(k) == -1.)  then
        do ll=0,lrzmax
          temp(k,ll)=1.e-3*tdpro(rya(ll),radmin/100.,acoefte)
        end do
      endif
    end do
  endif

!     ions temperature

  if (iproti == "parabola"  .or. iproti == 'prb-expt')  then
    do k=1,ntotal
      if (bnumb(k) /= -1.) then
        call tdxin13d(temp,rya,lrzmax,ntotala,k,npwr(k),mpwr(k))
        temp_expt_T0(k,1:lrza)=temp(k,1:lrza) ! save initial values
        !(in case of iproti.eq.'prb-expt', temp() will be dropping,
        ! see subr.profiles)
        temp_expt_T1(k,1:lrza)=temp(k,1:lrza) ! This will be set,
        !as soon as pellet reaches surface ll
      endif
    end do

  elseif (iproti == "spline")  then
    do k=1,ntotal
      if(bnumb(k) /= -1.)  then
        call tdinterp("zero","linear",ryain,tiin,njene,rya(1), &
             tr(1),lrzmax)
        tr(0)=tiin(1)
        do ll=0,lrzmax
          temp(k,ll)=tr(ll)
        end do
      endif
    end do

  elseif(iproti == 'spl-expt')then !start (iproti.eq.'spl-expt') !YuP[2019-10-17]

    if (nbctime > 0) then
      !YuP[2019-10-17] In case of restart, we need to find a proper
      !itme in the list of bctime(itme), get temp() profile from
      !the list (actually do time interpolation between itme and itme+1
      !points) and then save this profile into temp_expt_T0(k,1:lrza)
      if (tmdmeth == "method1") then
        itme=0
        do jtm=1,nbctime
          if (timet >= bctime(jtm)) itme=jtm
        enddo
        itme1=itme+1
      endif
      if (itme == 0) then
        do l=1,njene
          tmpt(l)=tiin_t(l,1) !ion temperature
        enddo
      elseif (itme < nbctime) then
        do l=1,njene !time interpolation between itme and itme+1 points
          tmpt(l)=tiin_t(l,itme)+(tiin_t(l,itme1)-tiin_t(l,itme)) &
                /(bctime(itme1)-bctime(itme))*(timet-bctime(itme))
        enddo
      else ! itme.ge.nbctime
        do l=1,njene
          tmpt(l)=tiin_t(l,nbctime)
        enddo
      endif
      ! Now setup the profile over rya grid.
      do k=1,ntotal ! scan all, but apply only to ion species
        if(bnumb(k) /= -1.)  then ! ion species
          call tdinterp("zero","linear",ryain,tmpt,njene,rya(1), &
               tr(1),lrzmax)
          tr(0)=tmpt(1)
          do ll=0,lrzmax
            temp(k,ll)=tr(ll)
            if(temp(k,ll) <= 0.001)then
              if (lroot) then
                write(*,*)'tdxinitl:temp<0.001.  tmpt(1:njene)=',tmpt
                write(*,*)'temp<0.001.  temp(k,ll)=',k,ll,temp(k,ll)
              endif
            endif
          enddo ! ll
        endif ! bnumb(k).ne.-1.
        temp_expt_T0(k,1:lrza)=temp(k,1:lrza) !save initial values
        !(in case of iproti.eq.'spl-expt', temp() will be dropping,
        ! see subr.profiles)
        temp_expt_T1(k,1:lrza)=temp(k,1:lrza) ! This will be reset,
        !as soon as pellet reaches surface ll
      enddo ! k
    endif ! nbctime.gt.0
    ! done (iproti.eq.'spl-expt') !YuP[2019-10-17]

  elseif (iproti == "asdex")  then
    do k=1,ntotal
      if(bnumb(k) /= -1.)  then
        do ll=0,lrzmax
          temp(k,ll)=1.e-3*tdpro(rya(ll),radmin/100.,acoefte)
        end do
      endif
    end do
  endif

!100126
!     Renormalize temperatures using tescal/tiscal
  do k=1,ntotal
    if (bnumb(k) == -1.) then
      do l=0,lrzmax
        temp(k,l)=tescal*temp(k,l)
      enddo
      temp_expt_T0(k,1:lrza)=tescal*temp_expt_T0(k,1:lrza)
      temp_expt_T1(k,1:lrza)=tescal*temp_expt_T1(k,1:lrza)
    else
      do l=0,lrzmax
        temp(k,l)=tiscal*temp(k,l)
      enddo
      temp_expt_T0(k,1:lrza)=tiscal*temp_expt_T0(k,1:lrza)
      temp_expt_T1(k,1:lrza)=tiscal*temp_expt_T1(k,1:lrza)
    endif
  enddo

!     vphipl, toroidal plasma velocity for use in freya
  call bcast(vphipl,zero,lrzmax)
  if (iprovphi /= "disabled") then
    if (iprovphi == "parabola") then
      e0=vphiplin(0) !YuP[2019-12-29]
      e1=vphiplin(1) !YuP[2019-12-29]
      do ll=1,lrzmax
!BH120701:  Added in vphiscal factor.
        call profaxis1(e_out,npwrvphi,mpwrvphi,e0,e1,rya(ll)) !YuP[2019-12-29]
        vphipl(ll)=vphiscal*e_out !YuP[2019-12-29]
      enddo
    elseif (iprovphi == "spline") then
      do ij=1,njene
        vphiplin(ij)=vphiscal*vphiplin(ij)
      enddo
      call tdinterp("zero","linear",ryain,vphiplin(1),njene, &
           rya(1),vphipl(1),lrzmax)
    endif
  endif

!     neutral density

  call bcast(enn,zero,lrza*npaproca)
  if (ipronn /= "disabled") then
    do kkk=1,npaproc
      if (npa_process(kkk) /= 'notset'.and.kkk /= 5) then
        if (ipronn == "exp") then
          do ll=1,lrzmax
            enn(ll,kkk)=ennb(kkk)*exp((rya(ll)-1.)*radmin/ennl(kkk))
          enddo
        elseif (ipronn == "spline") then
          call tdinterp("zero","linear",ryain,ennin(1,kkk),njene, &
               rya(1),enn(1,kkk),lrzmax)
        endif  ! On ipronn
      endif  ! On npa_process
    enddo  ! kkk
!        Use electron density for radiation recombination:
    if (npa_process(5) == 'radrecom') then
      kkk=max(kelecg,kelecm)  !I.e., using bkgrnd distn, if avail.
      do ll=1,lrzmax
        enn(ll,5)=reden(kkk,ll)
      enddo
    endif
    do kkk=1,npaproc
      do ll=1,lrzmax
        enn(ll,kkk)=ennscal(kkk)*enn(ll,kkk)
      enddo
    enddo
  endif

!     tauegyz, eparc, eperc   ! YuP: tauegyz or tauegy?
  do k=1,ngen
    if(tauegy(k,0) > 0.) & ! YuP-101220: changed tauegyz to tauegy !
         call tdxin13d(tauegy,rya,lrzmax,ngena,k,negy(k),megy(k))
    if(torloss(k) /= "disabled")  then
      call tdxin13d(eparc,rya,lrzmax,ngena,k,ntorloss(k), &
           mtorloss(k))
      call tdxin13d(eperc,rya,lrzmax,ngena,k,ntorloss(k), &
           mtorloss(k))
    endif

!     arrays for source term
    nga=ngena
    do kk=1,nso
      call tdxin23d(sellm1z,rya,lrzmax,nga,nsoa,k,kk,npwrsou(k), &
           mpwrsou(k))
      call tdxin23d(sellm2z,rya,lrzmax,nga,nsoa,k,kk,npwrsou(k), &
           mpwrsou(k))
      call tdxin23d(szm1z,rya,lrzmax,nga,nsoa,k,kk,npwrsou(k), &
           mpwrsou(k))
      call tdxin23d(seppm1z,rya,lrzmax,nga,nsoa,k,kk,npwrsou(k), &
           mpwrsou(k))
      call tdxin23d(seppm2z,rya,lrzmax,nga,nsoa,k,kk,npwrsou(k), &
           mpwrsou(k))
      call tdxin23d(szm2z,rya,lrzmax,nga,nsoa,k,kk,npwrsou(k), &
           mpwrsou(k))
      call tdxin23d(sem1z,rya,lrzmax,nga,nsoa,k,kk,npwrsou(k), &
           mpwrsou(k))
      call tdxin23d(sem2z,rya,lrzmax,nga,nsoa,k,kk,npwrsou(k), &
           mpwrsou(k))
      call tdxin23d(sthm1z,rya,lrzmax,nga,nsoa,k,kk,npwrsou(k), &
           mpwrsou(k))
      call tdxin23d(scm2z,rya,lrzmax,nga,nsoa,k,kk,npwrsou(k), &
           mpwrsou(k))

!     Allow for possiblity to intialize asorz(k,kk,1:lrzmax) directly
      if(asorz(k,kk,0) /= -1.) then
        call tdxin23d(asorz,rya,lrzmax,nga,nsoa,k,kk,npwrsou(0), &
             mpwrsou(0))
      endif

      do ll=1,lrzmax
        asor(k,kk,ll)=asorz(k,kk,ll)
      end do
    end do
  end do

!     electric field profile
  if (eqsource /= "tsc" .and. &
      .not.(ampfmod == "enabled" .and. nlrestrt /= "disabled")) then
      !For ampfmod and nlrestrt, then restore elecfld (and f)
      !from distrfunc.nc in subroutine tdreadf.

    if (iproelec == "parabola") then
      elecfldc=elecfld(0)
      elecfldb=elecfld(1)
      call tdxin33d(elecfld,rya,lrzmax,npwrelec,mpwrelec)
!           central electric field elecfld(0) is an input.
    elseif (iproelec == "spline") then
      call tdinterp("zero","linear",ryain,elecin,njene,rya(1), &
           elecfld(1),lrzmax)
!BH171124: for iproelec=spline-t or prbola-t, elecfld set in profiles
    elseif (iproelec == "spline-t".or.iproelec == "prbola-t") then
      continue
    else
      call run_error('tdxinitl','iproelec="'//trim(iproelec)//'" is not an option')
    endif
!     Scale electric field profile
    do ij=0,lrzmax
      elecfld(ij)=elecscal*elecfld(ij)
    enddo
    elecfldc=elecscal*elecfldc
    elecfldb=elecscal*elecfldb

  endif

  return
end subroutine tdxinitl

end module tdxinitl_mod
