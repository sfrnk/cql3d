module lossegy_mod
  use error_m, only: run_error, txt
  implicit none
  private
  public :: lossegy

contains

subroutine lossegy(k)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use impur_m
  use source_m
  use param_m, only: dp
  integer :: k
  integer :: i, j, kk, kkk, kstate
  real(dp) :: betau3, c1, c2, c2_lnc4, c3, c4, c5, coefnt, coefnt1, dens_kstate, gam1, &
    gam2, gam3, gam4, gam5, r02_alf, sigmarad, vel, z_bound, z_imp, z_state
!
!mnt  this routine computes fp coefficients corresponding to the
!mnt  bounce average of the phenomonological energy loss term,
!mnt  or a Bremsstrahlung energy loss term, for species k on the
!mnt  current surface. Called from coefegad.

!     Phenomonological loss:
!     df/dt = u**-2*d/du [1./tau(u,theta,lr_)*u**3*f/2.]
!     where   tau is energy loss time specified by
!     tau=rfact*tauegy*gamma**gamegy, u.le.vte
!     rfact*tauegy*gamma**gamegy/
!     (abs(u_par,lr_)/vte)**paregy*(u_per/vte)**pe
!     *(u/vte)**pegy),  u.gt.vte
!     rfact is a radially dependent modifier, as below.
!
!     Bremsstrahlung loss due to electron collisions with (only)
!     the Maxwellian ion species:
!     df/dt = u**-2*d/du [beta*u**3*f],
!     where beta=reden(kion,lr_)*sigmarad*clight**2/(u/gamma),
!           sigmarad=as given in Physics Vade Mecum, H.L.Anderson, Ed.,
!                    AIP, Sect. 16.07.F.
!     Sigmarad may be enhanced beyond energy brfacgm3*16.43/Z**(1/6),
!     using brfac,brfac1 (see cqlinput_help and coding below).
!     This is for purposes of stopping flow of runaway electrons
!     off the grid.

  data gam1/2.30097589089281/,   gam2/16.4312912649856/

  egylosa=zero

!     Phenomenological:

  if(tauegy(k,lr_) <= 0.)  go to 130
  coefnt=1./(2.*tauegy(k,lr_))
!     rfact modifier multiplies tau by (1.-rovera(lr_),lr_):
  if(regy(k) == "enabled") coefnt=coefnt/(1.-rovera(lr_))
!
!..................................................................
!     Note: the do loop below uses vth(),
!     vth is the thermal velocity =sqrt(T/m) (at t=0 defined in ainpla).
!     But, T==temp(k,lr) can be changed in profiles.f90,
!     in case of iprote (or iproti) equal to "prbola-t" or "spline-t"
!..................................................................
  do j=1,jx
    vel=x(j)*vnorm
    coefnt1=coefnt*xsq(j)*x(j)/gamma(j)**gamegy(k)
    if(vel <= vth(k,lr_))  then
      do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
        egylosa(i,j)=vptb(i,lr_)*coefnt1
      end do
    else
      do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
        egylosa(i,j)= &
             vptb(i,lr_)*coefnt1*(vel/vth(k,lr_))** &
             (paregy(k)+peregy(k)+pegy(k))*sincosba(i,k,lr_)
      end do
    endif
  end do
130 continue

!     Bremsstrahlung:
  if (k == kelecg .and. bremsrad == "enabled") then
    if(brfacgm3 < 1.) call run_error('lossegy','brfacgm3='//txt(brfacgm3)//' must be 1. or more')
    c1= fmass(kelecg)*clite2 ! m_e*c^2
    r02_alf= (charge**2/c1)**2/137.
    do kk=1,nionm
      kkk=kionm(kk)
      c2= r02_alf*bnumb(kkk)**2
      c3=1./bnumb(kkk)**(1./3.)
      c5=sqrt(c3)
      c4=183.*c3
      gam3=c5*gam2
      gam4=brfacgm3*gam3
      sigmarad=0.
      do j=1,jx
        if (gamm1(j) < gam1) then
          sigmarad=16./3.*c2
        elseif (gamm1(j) > gam1.and. &
               gamm1(j) <= gam3) then
          sigmarad=8.*c2*(log(gamm1(j))-1./6.)
        elseif (gamm1(j) > gam3.and. &
              gamm1(j) <= gam4) then
          sigmarad=4.*c2*(log(c4)+1./18.)
        elseif (gamm1(j) > gam4) then
          gam5=gamm1(j)-gam4
          sigmarad=4.*c2*(log(c4)+1./18.)*(1.+brfac*gam5 &
               **brfac1)
        endif
        betau3=reden(kkk,lr_)*sigmarad*clite2*gamma(j)* &
             xsq(j)/vnorm
        do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
          egylosa(i,j)=egylosa(i,j)+ &
               vptb(i,lr_)*betau3
        enddo ! i
      enddo ! j
    enddo ! kk=1,nionm

    !YuP[2020-06-22] !Contribution from partially ionized impurities.
    if(n > 0 .and. nstates > 0)then
     ! If no suitable impurity is present
     ! (example: imp_type is set to 0 in cqlinput),
     ! then nstates remains 0 ==> Effectively, no impurities.
      z_imp=bnumb_imp(nstates) !Atomic number (as in fully ionized state)
      !r02_alf= (charge**2/c1)**2/137. !Set above (in Maxw.ions section)
      c3=1./z_imp**(1./3.) !This will go under ln(), as ln(c4).
      c5=sqrt(c3)
      c4=183.*c3
      gam3=c5*gam2
      gam4=brfacgm3*gam3
      ! Add ions from impurities, all charge states:
      do kstate=0,nstates ! 0 is for neutral state.
        dens_kstate=dens_imp(kstate,lr_) !updated at each time step.
        z_state= bnumb_imp(kstate) ! Z0j in paper, for given Z state
        z_bound= z_imp-z_state ! Nej in paper (number of bound electrons)
        !Note that for neutral atom, kstate=0 and bnumb_imp(0)=0
        c2= r02_alf*(z_imp**2 + z_bound)
        !Pigarov suggested to use (Za^2 + Nbound) as a leading factor
        ! for the stopping power. (Nbound=z_bound here, in the code).
        !For a neutral gas, Nbound=Za (Za=z_imp here, the atomic number)
        ! and then the leading factor is Za*(Za+1).
        !For fully ionized state, Nbound=0,
        ! and then the leading factor is Za^2.
        !It is a small difference; for Neon (Za=10), the difference
        ! is only 10%.
        !The rest of the coding below repeats the coding above
        ! for the Maxwellian (fully ionized) ions,
        ! except reden(kion) is replaced by dens_kstate.
        c2_lnc4= 4.*c2*(log(c4)+1./18.)
        sigmarad=0.
        do j=1,jx
          if (gamm1(j) < gam1) then
            sigmarad=16./3.*c2
          elseif (gamm1(j) > gam1.and. &
                  gamm1(j) <= gam3) then
            sigmarad=8.*c2*(log(gamm1(j))-1./6.)
          elseif (gamm1(j) > gam3.and. &
                  gamm1(j) <= gam4) then
            sigmarad=c2_lnc4 ! c2_lnc4= 4.*c2*(log(c4)+1./18.)
          elseif (gamm1(j) > gam4) then
            gam5=gamm1(j)-gam4
            sigmarad=c2_lnc4*(1.+brfac*gam5**brfac1)
          endif
          betau3=dens_kstate*sigmarad*clite2*gamma(j)* &
               xsq(j)/vnorm
          do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
            egylosa(i,j)=egylosa(i,j)+ &
                 vptb(i,lr_)*betau3 !contribution is added
          enddo ! i
        enddo ! j
      enddo ! kstate
    endif ! nstates.gt.0

  endif ! (k.eq.kelecg .and. bremsrad.eq."enabled")

  return
end subroutine lossegy

end module lossegy_mod
