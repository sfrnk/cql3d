module diagscal_mod
  use bcast_mod, only: bcast
  implicit none
  private
  public :: diagscal

contains

subroutine diagscal(k)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use dist_m
  use equil_m
  use work_m
  use param_m, only: dp
  integer :: k
  integer :: i, j, jj
  real(dp) :: fmin, gn, ratio1, runden, sden, sden1, sden_new, swwtemp, temp_ad, thta

!..................................................................
!     This routine scales the distribution function to maintain
!     FSA constant density, or given time-dependent density.
!     It is used only if lbdry(k)="scale" or "consscal" (which uses
!     conservative differencing at v=0 and scaling of density).
!yup140806: Prior, it was only enabled for lbdry(k)="scale".
!..................................................................

  ratio(k,lr_)=1.
!yup+bh140806: Enable new "consscal" option
  if (lbdry(k) /= "scale" .and. lbdry(k) /= "consscal" .and. &
       lbdry(k) /= "conscalm") return

!..................................................................
!     Compute the new density..
!..................................................................

  !Copy f(i,j) to temp2 and temp1
  call dcopy(iyjx2,f(0,0,k,l_),1,temp2(0,0),1)
  call dcopy(iyjx2,temp2(0,0),1,temp1(0,0),1)
  call bcast(tam1,zero,jx)
  call bcast(tam4,zero,jx)

  ! Now integrate over d3v to find n0 and <n>
  do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
    do j=1,jx
      if(temp1(i,j) > zero) then
        tam1(j)=tam1(j)+temp2(i,j)*cynt2(i,l_) !for n0 (midplane)
        tam4(j)=tam4(j)+vptb(i,lr_)*temp2(i,j)*cynt2(i,l_) !<n> ZOW only
      endif
    end do
  end do
  gn=0.d0
  sden=0.
  do j=1,jx
    gn=gn+tam1(j)*cint2(j) !  n0 == Midplane density
    sden=sden+tam4(j)*cint2(j)*one_  ! <n> ZOW only
  end do
  sden=sden/zmaxpsi(lr_) !YuP[2021-11-05] added
  !This will be ised as <n_old> below.

!..................................................................
!     Determine the velocity mesh point j such that for electron
!     runaway calculations the distribution density up to x(j)
!     is held constant. Used only for lbdry(k)="fixed" calculations.
!     This option is currently inoperable.
!..................................................................
  j=jx
!..................................................................
!     runden is the RE density. Skip it from consideration.
!..................................................................
  if ( j > jx) j=jx !With present setup, it is always j=jx
  runden=0.
  do jj=1,j
    runden=runden+tam4(jj)*cint2(jj)*one_ !<n> ZOW only
  enddo
  runden=runden/zmaxpsi(lr_) !<n_RE> !YuP[2021-11-05] zmaxpsi added;
  !However: Skip runden from present setup.
  !Use sden as <n_old>, to avoid confusion with RE.

!..................................................................
!     If time-dependent density, add Maxwellian particles (at present
!     temperature temp(k,lr_), or temp_den.ne.0.) to achieve reden(k,lr_).
!     Else, scale f to original density.
!..................................................................

!YuP,BH180918: enables proper treatment of spline-t profile option,
!YuP,BH180918: adding enein_t
  if ( (nbctime > 0 .and. &
         (redenc(1,k) /= zero .or. enein_t(1,k,1) /= zero) ) &
     .or. &
       ( (imp_depos_method /= 'disabled').and. &
         (k == kelecg .or. k == kelecm)          ) &
     .or. &
       (lbdry(k) == 'conscalm') &
                                ) then
     !YuP[2020-06-24] Changed (gamafac.eq."hesslow") to (imp_depos_method.ne.'disabled')
     !   [a more general logic]
     ! Note: temp() and reden() are updated at each time step
     ! in subr.profiles()
    if (temp_den /= zero) then
      temp_ad=temp_den ! set in namelist (default is 0.d0)
    else
      temp_ad=temp(k,lr_)
    endif
    thta=fmass(k)*clite2/(temp_ad*ergtkev)
    do j=1,jx
      swwtemp=exp(-gamm1(j)*thta)
      do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
        temp1(i,j)=swwtemp !cold distribution with T=temp_ad
      enddo
    enddo
    call bcast(tam1,zero,jx)
    do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
      do j=1,jx
        tam1(j)=tam1(j)+vptb(i,lr_)*temp1(i,j)*cynt2(i,l_)
      enddo
    enddo

    sden1=0.
    do j=1,jx
      sden1=sden1+tam1(j)*cint2(j)
    enddo

    sden1=sden1/zmaxpsi(lr_)  !<n>_cold (FSA) [with T=temp_ad]

    ratio1=(reden(k,lr_)-sden)/sden1
    !reden= <n> is the new (target) density, sden= <n_old>
    ! To impose a lower limit for f() :
    fmin= 1.383896526737250d-87 ! log(1.383896526737250d-87)= -200.
    do j=1,jx
      do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
        f(i,j,k,l_)=f(i,j,k,l_)+ratio1*temp1(i,j)
        !Basically, this adjustment is
        ! f_new = f_old + (n_new-n_old)* f_cold/n_cold
        ! where f_cold/n_cold = temp1()/integral(temp1)
        ! and f_cold is set with T=temp_ad .
        ! Verify: Integrate both sides in d3v:
        ! n_new = n_old + (n_new-n_old)* n_cold/n_cold
        ! n_new = n_new
        !Danger:  Can the new f() be pulled to negative values?
        !Yes, if the source is too large (and then ratio1 is negative)
        f(i,j,k,l_)= max(f(i,j,k,l_),fmin) !impose a lower limit.
        !If this lower limit is reached, then the density cannot be
        !expected to be equal to target [=reden] (not enough "room"
        !to reduce the distribution)
      enddo
    enddo ! j
    ! Verify: integrate f_new over d3v to find n0 and <n>
    call dcopy(iyjx2,f(0,0,k,l_),1,temp2(0,0),1)
    call bcast(tam4,zero,jx)
    do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
      do j=1,jx
        if(temp2(i,j) > zero) then
          tam4(j)=tam4(j)+vptb(i,lr_)*temp2(i,j)*cynt2(i,l_) !<n>
        endif
        !Danger:  Can the new f() be pulled to negative values?
      enddo
    enddo
    sden_new=0.
    do j=1,jx
      sden_new=sden_new+tam4(j)*cint2(j)/zmaxpsi(lr_)  !<n>_new
    enddo
    write(*,'(a,3i4,4e17.9)') &
      'diagscal: n,k,lr=; f is adjusted. ratio1, nold, nnew,reden=', &
               n,k,lr_,  ratio1, &
      sden, sden_new, reden(k,l_)

  else  !---> nbctime=0 (not a time-dependent profile)

    ratio(k,lr_)=xlndn00(k,lr_)/(sden*zmaxpsi(lr_)) ! field-line-aver <n>
      !Note: xlndn(k,lr_) is the field line density, reden*zmaxpsi at t=0
    call dscal(iyjx2,ratio(k,lr_),f(0,0,k,l_),1) !rescale f
    if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
      write(*,'(a,3i4,e16.9)') &
        'diagscal: n,k,lr=;  f is rescaled by ratio()=', &
                 n,k,lr_,  ratio(k,lr_)
    endif
    ! Note: it is not always a good idea to rescale the distr.func.
    ! Example: When there is a large-power NBI source,
    ! comparing to the initial background
    ! set in cqlinput. The value of xlndn00
    ! (in ratio(k,lr_)=xlndn00(k,lr_)/(sden*zmaxpsi(lr_)) is based
    ! on the initial density, so it does not include particles from NBI.
    ! And the value of sden does include all sources.
    ! In such a case, it is better to use lbdry(k)="conserv"
  endif

  return
end subroutine diagscal

end module diagscal_mod
