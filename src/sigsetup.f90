module sigsetup_mod
  use bcast_mod, only: ibcast
  use sigfn_mod, only: sigfn
  implicit none
  private
  public :: sigsetup

contains

subroutine sigsetup
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use mpi_m
  use sigma_m
  use work_m
  use param_m, only: dp
  integer :: i, iigenrl, iq, iym1, j, jfee, jsum, jv1, jv2, kk, knumb, ks, m, mtabm1, &
    na
  real(dp) :: div, els, engymax, fact, fi, hy2, sigvh, vicp, vicp2
!
  real(dp) :: vsig(jx),usq(jx),sums(jx,0:mmsv),costh(iy),wth(iy)
  integer :: inum(jx)

!     Written by m.g. mccoy, revised for cql3d by bobH (dec94).
!     Controls setting-up of fusion sigma-v-bar integration factors
!     (indep of time step).

  if (sigmamod /= "enabled") return
  if (msig == 0) return    !msig is number of different reactions,
                            !the sum of isigmas()
!     Presently , up to msig=4 nuclear rxs plus simple impact and CX
!     are treated.  Storage only setup for any 4 of these processes.
  if (msig > 4) then
    if (lserial) write(*,1000)
1000 format('Need to check code for msig.gt.4, resetting sigmamod')
    sigmamod="disabled"
    return
  endif
!
!     Various arrays must be determined for later use...
!

  do j=1,jx
    iind(j)=j*(j-1)/2
  end do
  temc1(1) = 0.
  temc1(iy)=pi
  iym1=iy-1
  hy2 = temc1(iy)/dfloat(iym1)
  do i = 2,iym1
    temc1(i) = temc1(i-1)+hy2
  end do
  do i = 1,iy
    temc2(i) = cos(temc1(i))
    temc3(i) = sin(temc1(i))
  end do
  do i = 2,iym1
    temc4(i) = twopi*temc3(i)*(temc1(i+1)-temc1(i-1))/2.
  end do
  temc4(1)=pi*temc1(2)**2/4.
  temc4(iy)=temc4(1)
  costh=temc2(1:iy)   ! shared by the threads below
  wth=temc4(1:iy)
!     The Legendre coefficients pleg are used only in this subroutine
!     for following calculation of csv.
  do i = 1,iy
    pleg(0,i) = 1.
    if (mmsv == 0) cycle
    pleg(1,i) = temc2(i)
    do m = 2,mmsv
      pleg(m,i)=((2*m-1)*temc2(i)*pleg(m-1,i)-(m-1)*pleg(m-2,i))/m
    end do
  end do
  na=0
309 continue
  na=na+1

!     The four nuclear reactions presently treated are:
!     isigmas(1)=1, then compute d+t => alpha+n
!            (2)=1               d+he3 => alpha+p
!            (3)=1               d+d => t+p
!            (4)=1               d+d => he3+n

!     For each of rxs isigmas(1:4), there must be two species,
!     each either Maxwellian or a General species.
!     The imaxwln(1:2,1:4) and igenrl(1:2,1:4) give species
!     indices in the 1:ntotal namelist list which are available
!     as the first or second collisional body, for each of the
!     reactions, indexed 1:4, (indep of whether calcd).
!     imaxwln(first or second maxwl species, reaction number)
!     igenrl(first or second general species, reaction number)
!     D+ mass: 3.3436e-24, bnumb=1.
!     T+ mass: 5.0074e-24, bnumb=1.
!     He3++ mass: 5.0064e-24, bnumb=2.
  call ibcast(imaxwln,0,8)
  call ibcast(igenrl,0,8)
  do ks=1,ntotal
    if (abs ((fmass(ks) -3.3436e-24)/fmass(ks)) > .01) cycle
!     Here, if D:
    if (ks <= ngen) go to 603
    ! Maxwellian D is available for:
    imaxwln(1,1)=ks ! D is 1st in reaction#1 (D+T  ->He4+n)
    imaxwln(1,2)=ks ! D is 1st in reaction#2 (D+He3->He4+p)
    imaxwln(1,3)=ks ! D is 1st in reaction#3 (D+D  ->T+p)
    imaxwln(1,4)=ks ! D is 1st in reaction#4 (D+D  ->He3+n)
    imaxwln(2,3)=ks ! D is 2nd in reaction#3 (D+D  ->T+p)
    imaxwln(2,4)=ks ! D is 2nd in reaction#4 (D+D  ->He3+n)
    cycle
603 igenrl(1,1)=ks
    igenrl(1,2)=ks
    igenrl(1,3)=ks
    igenrl(1,4)=ks
    igenrl(2,3)=ks
    igenrl(2,4)=ks
  end do

  do ks=1,ntotal
    if (abs((fmass(ks) - 5.007e-24)/fmass(ks)) > .01 .or. &
         ((bnumb(ks)-1d0) > .01)) cycle
!     Here, if Trit:
    if(ks <= ngen) go to 609
    ! Maxwellian T is available for:
    !imaxwln(1,1)=ks  ! D is 1st in reaction#1 (D+T  ->He4+n) BH160720, by analogy with D settings.
    !YuP: But we are checking for T (species #ks), so cannot put 'ks' into imaxwln(1,1)
    imaxwln(2,1)=ks  ! T is 2nd in reaction#1 (D+T  ->He4+n)
    cycle
609 igenrl(2,1)=ks   ! Genrl T is 2nd in reaction#1 (D+T  ->He4+n)
    !igenrl(1,1)=ks   ! D is 1st in reaction#1 (D+T  ->He4+n) BH160720, by analogy with D settings.
    !YuP: But we are checking for T (species #ks), so cannot put 'ks' into igenrl(1,1)
  end do

  do ks=1,ntotal
    if (abs((fmass(ks)-5.007e-24)/fmass(ks)) > .01 .or. &
            bnumb(ks) /= 2) cycle
!     Here, if He3:
    if (ks <= ngen) go to 623
    ! Maxwellian He3 is available for:
    !imaxwln(1,2)=ks  ! Maxwln D is 1st in reaction#2 (D+He3->He4+p) BH160720, by analogy with D settings.
    !YuP: But we are checking for He3 (species #ks), so cannot put 'ks' into imaxwln(1,2)
    imaxwln(2,2)=ks  ! He3 is 2nd in reaction#2 (D+He3->He4+p)
    cycle
623 igenrl(2,2)=ks   ! Genrl He3 is 2nd in reaction#2 (D+He3->He4+p)
    !igenrl(1,2)=ks   ! Genrl D is 1st in reaction#2 (D+He3->He4+p) BH160720, by analogy with D settings.
    !YuP: But we are checking for He3 (species #ks), so cannot put 'ks' into igenrl(1,2)
  end do

!.......................................................................
  if (lroot) then
    write(*,*)'sigsetup: Fusion Reactants in four types of reactions:'
    write(*,'(a,4i3)') &
      'sigsetup: 1st reactant (D,D,D,D)   igenrl(1,1:4)= ',igenrl(1,1:4)
    write(*,'(a,4i3)') &
      'sigsetup: 2nd reactant (T,He3,D,D) igenrl(2,1:4)= ',igenrl(2,1:4)
    write(*,'(a,4i3)') &
      'sigsetup: 1st reactant (D,D,D,D)   imaxwln(1,1:4)=',imaxwln(1,:)
    write(*,'(a,4i3)') &
      'sigsetup: 2nd reactant (T,He3,D,D) imaxwln(2,1:4)=',imaxwln(2,:)
    !----------------------------------------------------------------
    write(*,*)'sigsetup: indicator of calc. of reaction rates:'
    write(*,'(a,4i3)')'sigsetup: isigmas(1:4)=', isigmas(1:4)
  endif

!     If there is no general species, D, T or He3,
!     or Maxwellian species that can react with general or Maxwellian, then
!     sigmamod is reset to "disabled".
!.......................................................................

  iigenrl=0
  do kk=1,4 ! over reaction types
     !YuP[07-2016] check every reaction type for presence
     ! of 1st and 2nd reactant, either as general or as Maxw. species:
    if( (igenrl(1,kk)+imaxwln(1,kk) /= 0) .and. &
        (igenrl(2,kk)+imaxwln(2,kk) /= 0)      ) then
      iigenrl=iigenrl+1 ! Both reactants present,
      ! either as General species or as Maxw. species
    endif
  enddo

  if (iigenrl == 0) then
    if (lroot) then
      write(*,*)
      write(*,*) 'sigsetup:  No nuclear fusion species'
      write(*,*) 'sigsetup:  Setting sigmamod=disabled'
      write(*,*)
    endif
    sigmamod='disabled'
  endif

!BH170609: Checked whether there were results changes for a T=genrl, DT case,
!BH170609: ngen=1 using sigsetup.f90.YuP.mainline, sigsetup.f_BH, sigsetup.f90.orig
!BH170609: ==> sigsetup.f_BH chose wrong distributions, and the other two
!BH170609:     gave same results. [ Tests in Mirror_NBI.5/170609_rerun/]

!
!     next a sigma table is constructed. the values in the
!     table depend upon knumb.
!        if knumb = 1, the reaction is d+t=>alpha(3.5MeV)+n(14.1MeV)
!        if knumb = 2, the reaction is d+he3=>alpha(3.6MeV)+p(14.7MeV)
!        if knumb = 3, the reaction is d+d=>t(1.01Mev)+p(3.02MeV)
!        if knumb = 4, the reaction is d+d=>he3(.82MeV)+n(2.45MeV)
!        if knumb = 5, the reaction is hydrogenic impact ionization
!        if knumb = 6 the reaction is charge exchange
!
!     The table is stored in csv(jx*(jx+1)/2,0:mmsv,msig)
!     csv is proportional to (equal?) to I_jj'l (Eq. 18,
!     Mirin and McCoy, UCRL-98568 (April 6, 1998),
!     and Comp. Phys. Comm.?), for each sigma considered.
!
  mtabm1=mtab-1

!     Loop over sigma-v calculations
  iq=0
  do knumb=1,6
    if (isigmas(knumb) == 0) cycle
    iq=iq+1  ! Count number of sigma-v calcs.

    fi=(1.67165e-24)*vnorm**2/(ergtkev*2.)

!     For fusion, need the max energy in center of mass frame.
!     fi is normalization for relative velocity vnorm.
!     2*vnorm is max relative velocity, so max rel. energy = 4.*fi
!     For cntr of mass, fi=0.5*(mass_a*mass_b/(mass_a+mass_b))*vnorm**2
    if (knumb == 1 .or. knumb == 2) then
      fi=(6./5.)*fi
    elseif (knumb == 3 .or. knumb == 4) then
      fi=1.*fi
    else
      fi=fi
    endif

    engymax=4.*fi*xsq(jx)
    elmin=fi*xsq(2)
    delegy=(engymax-elmin)/dfloat(mtabm1)

    if (iq > msig) cycle  !Shouldn't be possible?
    els=elmin-delegy
!     svtab calculated here and used below by subroutine siggy, a table
!     look-up of the energy dependent reaction cross-section.
    do j = 1,mtab
      els=els+delegy
      svtab(j) = sigfn(els,knumb)
    end do

!     Loop over velocity
    !$omp parallel do schedule(dynamic) private(jv1,jv2,jsum,fact,sums,sigvh, &
    !$omp&  jfee,m,usq,inum,vsig,vicp,vicp2,div)
    do jv1=1,jx
      jsum=jv1*(jv1-1)/2
      fact=1.
      if (jv1 == jx) fact=.5

!     Integral over the angle between the velocities, for all
!     velocity-prime (jv2) and Legendre polynomials (m).
!     v*sigma, times weight in angle. Table look-up as in siggy.
!     !SF[2026-12-27] jv2 is the inner loop, which vectorizes: 10 times
!     faster, and the same results.
      sums(1:jv1,:)=0.
      if (knumb > 4 .and. isigtst == 1) then
        sigvh=sigvi
        if (knumb == 6) sigvh=sigvcx
        do jfee=1,iy
          do m=0,mmsv
            sums(1:jv1,m)=sums(1:jv1,m) &
              +sigvh/vnorm*pleg(m,jfee)*wth(jfee)
          enddo
        enddo
      else
        do jfee=1,iy
          do jv2=1,jv1
            usq(jv2)=max(xsq(jv1)+xsq(jv2) &
              +(-2.*x(jv1)*x(jv2))*costh(jfee),zero)
            inum(jv2)=min(max(int((fi*usq(jv2)+em90-elmin)/delegy+1.5) &
              ,1),mtab)
          enddo
          do jv2=1,jv1
            vsig(jv2)=sqrt(usq(jv2))*svtab(inum(jv2))*wth(jfee)
          enddo
          do m=0,mmsv
            do jv2=1,jv1
              sums(jv2,m)=sums(jv2,m)+vsig(jv2)*pleg(m,jfee)
            enddo
          enddo
        enddo
      endif

      do jv2=1,jv1
        if (jv2 == jx) fact=.5*fact
        jsum=jsum+1
        vicp=cint2(jv1)*cint2(jv2)*8.*pi**2
        vicp=vicp*fact
        do m = 0,mmsv
          div=2.*m+1.
          vicp2=vicp/div
          csv(jsum,m,iq)=sums(jv2,m)*vicp2*vnorm/twopi
        end do
      end do  !on jv2=1,jv1
    end do  !on jv1=1,jx
    !$omp end parallel do
  end do  !on knumb=1,6

  return
end subroutine sigsetup

end module sigsetup_mod
