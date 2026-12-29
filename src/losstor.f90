module losstor_mod
  use error_m, only: run_error
  implicit none
  private
  public :: losstor

contains

subroutine losstor(k)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use equil_m
  use solver_m
  use urf_m
  use param_m, only: dp
  integer :: k
  integer :: i, j
  real(dp) :: c1, c2, ej, reffi, x4

!..................................................................
!     This routine provides a number of phenomenological loss models
!     for toroidal scenarios. In general a loss time as a function of
!     momentum is determined.
!
!     tauloss(1,k)(1,k) .lt. 0.  defaults loss times to infinity
!                   (ep90, no losses).
!
!     torloss(k)="velocity" gives a simple model dependent on three
!     loss times
!
!     torloss(k) = "flutter" gives a model similar to "velocity", but
!     dividing rather than multiplying the x part, to be able to model
!     Rechester-Rosenbluth type loss (with tauloss(3,k)=1):
!     tau = tauloss(1,k)/(1 + tauloss(2,k)*(x*vnorm)**tauloss(3,k))
!     torloss(k) = "flutter1", then further multiply by gamma**5
!     torloss(k) = "flutter2", magnetic fluctuation loss model
!                   corresponding to given fluct. level delta-B/B.
!     torloss(k) = "flutter3", further multiply "flutter2" by gamma**5.
!
!     torloss(k)="relativ" means the loss time goes like
!                 tauloss(1,k)*gamma**3
!
!     torloss(k)="energy" means all particles below an energy of
!     enloss(k) have a loss time of tauloss(1,k)
!
!     torloss(k)="shell" is like "energy" with the additional effect
!     that all particles with an energy greater than .9*enorm
!     are also lost is a loss time of tauloss(2,k).
!..................................................................

!..................................................................
!     Default values ...
!..................................................................

  if (tauloss(1,k) <= 0.) then
    tauloss(1,k)=ep90
    tauloss(2,k)=0.
    tauloss(3,k)=ep90
  endif

  do j=1,jx
    do i=1,iymax !YuP[2021-03-11] iy-->iymax
      taulos(i,j)=ep90
    enddo
  end do

!..................................................................
!     Various options - see subroutine header
!     (Skip to end if n not in on-widow)
!..................................................................

  if (n < nonloss .or. n > noffloss) go to 999

  if (torloss(k) == "velocity") then
    do j=1,jx
      if (j == 1) then
        do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
           !YuP[2019-07-03] Was i=i,iy  BUG?
          taulos(i,j)=tauloss(1,k)
        enddo
      else
        do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
          taulos(i,j)=tauloss(1,k)*(1.+tauloss(2,k) &
               *(x(j)*vnorm)**tauloss(3,k))
        enddo
      endif
    end do
  elseif (torloss(k) == "flutter" .or. &
             torloss(k) == "flutter1") then
    do j=1,jx
      if (j == 1) then
        do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
          taulos(i,j)=tauloss(1,k)
        enddo
      else
        do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
          taulos(i,j)=tauloss(1,k)/(1.+tauloss(2,k) &
               *(x(j)*vnorm)**tauloss(3,k))
        enddo
      endif
      if (torloss(k) == "flutter1") then
        do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
          taulos(i,j)=taulos(i,j) &
               *gamcub(j)*gamsqr(j)
        enddo
      endif
    end do

!     These flutter losses apply only to transiting particles:
    do j=1,jx
      do i=itl,itu
        taulos(i,j)=ep90
      enddo
    enddo

!     Magnetic fluctuation loss model, for given delta-B/B:
  elseif (torloss(k) == "flutter2" .or. &
        torloss(k) == "flutter3") then
    if(k /= kelecg) call run_error('losstor','torloss="'//trim(torloss(k))// &
      '" is only for electrons')
    c1=8.*pi*charge**4*zeff(lr_)*gama(kelec,kelec)* &
         reden(k,lr_)/fmass(k)**2/vnorm4
    c2=rhomax*rhomax*(1.-rya(lr_))**2/ &
         (4.*pi*deltabdb**2*vnorm)

    do j=1,jx
      if (j == 1) then
        do i=1,itl-1
          taulos(i,j)=ep90
        enddo
      else
!              Max nu_perp_ei collision freq occurs at v_th_ion.
        x4=max(x(j), &
             sqrt(temp(kionn,lr_)*ergtkev/fmass(kionn))/vnorm)
        x4=x4**3*x(j)
        do i=1,itl-1
          reffi=(1./(pi*2.*rmag)) +c1/(x4*coss(i,l_) &
               /gamma(j)**2)
          taulos(i,j)=min(c2*reffi &
               /(x(j)*coss(i,l_)/gamma(j)), ep90)
        enddo
      endif
      if (torloss(k) == "flutter3") then
        do i=1,itl-1
          taulos(i,j)=taulos(i,j) &
               *gamcub(j)*gamsqr(j)
        enddo
      endif
    end do

!     These flutter losses apply only to transiting particles:
    do j=1,jx
      do i=itl,iyh
        taulos(i,j)=ep90
      enddo
      do i=1,iyh
        taulos(iy_(l_)+1-i,j)=taulos(i,j)
        !YuP[2021-03-11] iy-->iy_(l_)
      enddo
    enddo

  elseif (torloss(k) == "relativ") then
    do j=1,jx
      do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
        taulos(i,j)=tauloss(1,k)*gamcub(j)
      enddo
    end do
  elseif (torloss(k) == "energy") then
    do j=1,jx
      if (fions(k)*tcsgm1(j) <= enloss(k)) then
        do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
          taulos(i,j)=tauloss(1,k)
        enddo
      else
        do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
          taulos(i,j)=ep90
        enddo
      endif
    end do
  elseif (torloss(k) == "shell") then
    do j=1,jx
      do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
        ej=fions(k)*tcsgm1(j)
        if (ej <= enloss(k)) then
          taulos(i,j)=tauloss(1,k)
        elseif (ej > .9*enorm) then
          taulos(i,j)=tauloss(2,k)
        else
          taulos(i,j)=ep90
        endif
      enddo
    end do
  endif
999 return
end subroutine losstor

end module losstor_mod
