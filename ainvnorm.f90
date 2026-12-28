module ainvnorm_mod
  use diagwrng_mod, only: diagwrng
  implicit none
  private
  public :: ainvnorm

contains

subroutine ainvnorm
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use mpi_m
  use urf_m
  use param_m, only: dp
  integer :: i, icase, k
  real(dp) :: alp, gacon2, gam1, r0
!.....................................................................
!     Determine mesh normalization constant vnorm.
!     vnorm is the maximum velocity for a non-
!     relativistic mesh. enorm is the maximum energy.
!     For a relativistic mesh vnorm goes over to maximum
!     momentum/unit rest mass.
!     Running electrons and ions in tandem as general species
!     requires special treatment.
!.....................................................................

  if (tandem == "enabled") then
    xfac=-1.
    icase=1
    enorm=enorme
    if (relativ == "disabled") then
      vnorm=sqrt(enorm*ergtkev*2./fmass(kelecg))
    else
      vnorm=sqrt((enorm*ergtkev/(fmass(kelecg)*clite2)+1.)**2-1.)* &
        clight
    endif
    xlwr=sqrt(enormi*fmass(kelecg)/(enorme*fmass(kionn)))
    xpctlwr=.65
    xmdl=1.
    xpctmdl=.35
    if (lroot) then
      write(*,*)' WARNING/ainvnorm: For tandem=enabled,               &
      &   xfac,xlwr,xpctlwr,xmdl,xpctmdl are reset'
      write(*,*)' ainvnorm: xfac,xlwr,xpctlwr,xmdl,xpctmdl=', &
                            xfac,xlwr,xpctlwr,xmdl,xpctmdl
    endif

  elseif((kenorm >= 1).and.(kenorm <= ngen).and.(enorm > 0.)) then
    icase=2
    if (relativ == "disabled") then
      vnorm=sqrt(enorm*ergtkev*2./fmass(kenorm))
    else
      vnorm=sqrt((enorm*ergtkev/(fmass(kenorm)*clite2)+1.)**2-1.)* &
        clight
    endif
  else if (vnorm > 0.) then
    icase=3
    if (relativ == "disabled") then
      enorm=fmass(1)*vnorm*vnorm/ergtkev*0.5
    else
      enorm=fmass(1)*clite2*(sqrt(1.+vnorm**2/clite2)-1.)/ergtkev
    endif
  else
    call diagwrng(1)
  endif
  vnorm2=vnorm*vnorm
  vnorm3=vnorm2*vnorm
  vnorm4=vnorm2*vnorm2
  cnorm=clight/vnorm
  cnorm2=cnorm**2
  cnorm3=cnorm**3
  if (relativ == "disabled") then
    cnorm2i=0. !YuP[07-2016] Bad way to control relativ.eq."disabled"
    cnormi=0.  !YuP[07-2016] Bad way to control relativ.eq."disabled"
  else
    cnorm2i=1./cnorm2
    cnormi=1./cnorm
  endif

!.....................................................................
!     energy conversion factor...
!.....................................................................

!DIR$ NEXTSCALAR
  do k=1,ntotal
    fions(k)=.5*fmass(k)*vnorm**2/ergtkev
  end do

!..................................................................
!     Determine some mass ratios and normalization constants.
!..................................................................

  alp=7.3e-3
  r0=2.82e-13
  gacon2=2.*alp/(r0*fmass(kelec)*clight)
  do i=1,ntotal
    do k=1,ntotal
      gamt(i,k)=fmass(i)*fmass(k)*gacon2/(fmass(i)+fmass(k))
      !YuP[2019-07-25] Just a comment: This factor, m(i)*m(k)/(m(i)+m(k))
      !is from Killeen book, Eq.(2.1.5).
      !For e-on-e Coulomb logarithm,
      !it will give me*me/(2*me) = me/2.
      !For e-on-ion, it will give me*mi/mi = me.
      ! The difference between these two types of interaction is
      ! a factor of 2, and ln(2)=0.7,
      ! so that ln(L_ei) is larger than ln(L_ee) by 0.7.
      ! In NRL Formulary, and in Hesslow-JPP2018, they are almost same.
      ! It seems this factor, m(i)*m(k)/(m(i)+m(k)),
      ! was only used in the Killeen book. The origin is unclear.
      !We can get a match with NRL if we use me/2 instead of me
      !in equation for ln(L_ei)
      ! In such a case,gamt(i,k)= (fmass(kelec)/2)*gacon2 =
      ! = alp/(r0*clight)= 0.86348152303068
    end do
  end do
  do k=1,ngen
    gam1=4.*pi*(charge*bnumb(k))**4/fmass(k)**2
    tnorm(k)=vnorm**3/(gam1*one_)
  end do
  return
end subroutine ainvnorm

end module ainvnorm_mod
