module finit_mod
  use bcast_mod, only: bcast
  use error_m, only: open_old
  use lossorbm_mod, only: lossorbm
  use tdreadf_mod, only: tdreadf
  implicit none
  private
  public :: finit

contains

subroutine finit
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use solver_m
  use source_m
  use work_m
  use param_m, only: dp
  integer :: i, ids1, iimax, iimin, iu, iunit, j, k
  real(dp) :: fmc2, fpld11, fpld21, gmpeak, hn, hn0, hn1, htp, spl, stp, swwtemp, &
    swwtmp, thta, thta1
  save

!..................................................................
!     set up distributions
!     For n.eq.0, set up initial (relativistic) Maxwellians,
!       restart, or read in an initial distribution.
!     For n.eq.nfpld, add in further loading (a constant
!       plus a shifted "Maxwellian" or a read in distribution,
!       as specified through fpld).
!..................................................................

  integer :: ireturn
  data ireturn/0/
!.......................................................................

!.......................................................................
!     f from previous run (restart option), but only call at end
!     of l_=lrors,1,-1 sequence.
!.......................................................................

  if (nlrestrt /= "disabled") then
    ireturn=1
    call tdreadf(2)
  endif

  if (ireturn /= 0) return

!.......................................................................
!     f from file "fpld_dsk"
!     In opening and closing "fpld_dsk", we use that finit
!       is called in the loop do ll=lrors,1,-1 (and ll => l_).
!.......................................................................

  if ((n == 0) .and. (fpld(1,1) == -1.0)) then
    iunit=20
    if (l_ == lrors) then
      call open_old(iunit,'fpld_dsk','finit')
    endif
    do k=1,ngen
      read (iunit,1000) ((f(i,j,k,l_),i=1,iymax),j=1,jx)
                         !YuP[2021-03-11] iy-->iymax
    end do
    if (l_ == 1) then
      close(unit=iunit)
      ireturn=1
    endif
    go to 999
  endif
1000 format(5(1pe16.7))

!.......................................................................
!     normal initialization
!.......................................................................

  do k=1,ngen

!..................................................................
!     Given the temperature temp(k,lr_) in Kev, a Maxwellian distribution
!     will be generated. If relativ.ne."disabled", the Maxwellian will
!     be relativistic. Note that the distribution will be properly
!     normalized in subroutine diaggnde so that it reflects the desired
!     density.
!..................................................................

    if ((n == 0) .and. (fpld(1,1) /= -1.0)) then
      if (cqlpmod == "enabled") then
        thta=fmass(k)*clite2/(temppar(k,ls_)*ergtkev)
      else
        thta=fmass(k)*clite2/(temp(k,lr_)*ergtkev)
      endif
      do j=1,jx
        swwtemp=exp(-gamm1(j)*thta)
        do i=1,iymax !!YuP[2021-03-11] iy-->iymax
          f(i,j,k,l_)=swwtemp
        end do
      end do
    endif

!..................................................................
!     Additional loading if fpld(1,k).ne.0.
!     fpld(1,k)= a real number.gt.0.:
!       fpld(1,k)=fraction of flux surface averaged density in
!               this additional loading of f (.ge.0., .le.1.).
!       fpld(2,k)=fraction of the additional loading which is
!               in the shifted "Maxwellian" (.ge.0., .le.1.).
!       The shifted "Maxwellian" is an  energy distribution (i.e.,
!       as above) except shifted in energy to fpld(3,k) with
!       energy spread fpld(4,k))*(guassian in theta about radian angle
!       fpld(5,k), with dispersion fpld(6,k)).
!       fpld(7:10,k) windows these functions in energy and theta.
!     fpld(1,k)=-2.0 ("fpld_ds1", previously on C90):
!      Then fpld(2,k) gives fraction of total density (reden) which
!        is distributed according the read-in distribution in
!        "fpld_dsk".  Windowing of this distribution still given
!        by fpld(7:10,k).
!..................................................................

! If fpld(1,k).ne.0, then determine quantities proportional to
! the flux surface averaged densities.
! (fpld(1,k).ne.-1.0 used to be fpld(1,k).ne."fpld_dsk" on C90)

    if (n == nfpld) then
      if (fpld(1,k) /= zero .and. fpld(1,k) /= -1.0) then
        if (fpld(1,k) == -2.0) then
          fpld11=fpld(2,k)
          fpld21=1.
          ids1=1
        else
          fpld11=fpld(1,k)
          fpld21=fpld(2,k)
          ids1=0
        endif

        call bcast(tam1,zero,jx)
        call bcast(tam2,zero,jx)
        call bcast(tam3,zero,jx)
!
!  Put constant distribution in temp1, zero temp2
        call bcast(temp1(0,0),one,iyjx2)
        call bcast(temp2(0,0),zero,iyjx2)
!
! If fpld(2,k).ne.0., then set up the equatorial plane
! shifted "Maxwellian" in temp2.
        if (fpld21 /= zero) then
          if (ids1 /= 1) then
            thta1=fmass(k)*clite2/(fpld(4,k)*ergtkev)
            gmpeak=fpld(3,k)*ergtkev/(fmass(k)*clite2)
            do i=1,iymax !YuP[2021-03-11] iy-->iymax
              temc1(i)=exp(-(y(i,l_)-fpld(5,k))**2*.5/fpld(6,k))
            end do
            do j=1,jx
              swwtmp=exp(-(gamm1(j)-gmpeak)*thta1)
              do i=1,iymax !YuP[2021-03-11] iy-->iymax
                temp2(i,j)=swwtmp*temc1(i)
              end do
            end do
          else
            iunit=20
            call open_old(iunit,'fpld_dsk','finit')
            read (iunit,1000) ((temp2(i,j),i=1,iymax),j=1,jx)
            close(unit=iunit)
          endif

        endif
!
!  Window down constant and shifted "Maxwellian" preloading:

        fmc2=fmass(k)*clite2/ergtkev
        iimin=1
        do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
          if (y(i,l_) >= fpld(9,k)) then
            iimin=i
            go to 41
          endif
        end do
41      continue
        iimax=iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
        do i=iy_(l_),1,-1
          if (y(i,l_) <= fpld(10,k)) then
            iimax=i
            go to 43
          endif
        end do
43      continue

        do j=2,jx
          if (gamm1(j)*fmc2 >= fpld(7,k) .and. &
               gamm1(j)*fmc2 <= fpld(8,k)) then
            do i=1,iimin-1
              temp2(i,j)=0.
              temp1(i,j)=0.
            end do
            do i=iimax+1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
              temp2(i,j)=0.
              temp1(i,j)=0.
            end do
          else
            do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
              temp2(i,j)=0.
              temp1(i,j)=0.
            end do
          endif
        end do

!
!     Get flux surface average densities associated with
!     temp1, temp2, and f.
!     hn =density of relativistic Maxwellian
!     hn0=density of constant distribution
!     hn1=density of shifted "maxwellian"

        do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
          do j=1,jx
            tam1(j)=tam1(j)+temp1(i,j)*cynt2(i,l_)* &
              abs(coss(i,lmdpln_))*tau(i,lr_)
            tam2(j)=tam2(j)+temp2(i,j)*cynt2(i,l_)* &
              abs(coss(i,lmdpln_))*tau(i,lr_)
            tam3(j)=tam3(j)+f(i,j,k,l_)*cynt2(i,l_)* &
              abs(coss(i,lmdpln_))*tau(i,lr_)
          end do
        end do

        hn=0.0
        hn0=0.0
        hn1=0.0
        do j=1,jx
          hn0=hn0+tam1(j)*cint2(j)
          hn1=hn1+tam2(j)*cint2(j)
          hn=hn+tam3(j)*cint2(j)
        end do

! Using these densities, then scale distributions according
! to the definitions of fpld(1,k) and fpld(2,k):

        if (fpld21 == zero) then
          spl=0.
          htp=hn0
        elseif (fpld21 /= 1.) then
          spl=fpld21*hn0/((1.-fpld21)*hn1)
          htp=hn0/(1.-fpld21)
        else
          spl=1.
          htp=hn1
        endif

        if(fpld11 /= 1.) then
          stp=fpld11*hn/((1.-fpld11)*htp)
        else
          stp=1.
        endif

        if (fpld21 /= 1.) then
          do j=1,jx
            do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
              temp2(i,j)=stp*temp1(i,j)+stp*spl*temp2(i,j)
            end do
          end do
        else
          do j=1,jx
            do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
              temp2(i,j)=stp*spl*temp2(i,j)
            end do
          end do
        endif

        if (fpld11 /= 1.) then
          do j=1,jx
            do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
              f(i,j,k,l_)=f(i,j,k,l_)+temp2(i,j)
            end do
          end do
        else
          do j=1,jx
            do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
              f(i,j,k,l_)=temp2(i,j)
            end do
          end do
        endif

!     Symmetrize trapped particles
        do j=1,jx
          do i=itl+1,iyh
            iu=iy_(l_)+1-i !!YuP[2021-03-11] iy-->iy_(l_)
            f(i,j,k,l_)=0.5*(f(i,j,k,l_)+f(iu,j,k,l_))
            f(iu,j,k,l_)=f(i,j,k,l_)
          end do
        end do

      endif  !on fpld(1,k)
    endif  !On n.eq.nfpld

!..................................................................
!     If this is a mirror  calculation with a loss region
!     delete the particles on loss orbits..
    if (lossmode(k) == "mirrorcc") then
       ! YuP: how about other models, "mirrsnk" and "mirrsnk1" ?
      call lossorbm(ephicc,k)
      do j=1,jx
        do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
          if(gone(i,j,k,indxlr_) < -0.9) then
            f(i,j,k,l_)=zero
          endif
        end do
      end do
    endif
!..................................................................

  end do ! k

999 return
end subroutine finit

end module finit_mod
