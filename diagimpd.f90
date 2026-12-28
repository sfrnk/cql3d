module diagimpd_mod
  use aminmx_mod, only: aminmx
  use bcast_mod, only: bcast
  use bsl_mod, only: bsl
  use bsu_mod, only: bsu
  use diagdens_mod, only: diagdens
  use diagentr_mod, only: diagentr, gfi
  implicit none
  private
  public :: diagimpd

contains

subroutine diagimpd(k)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use dist_m
  use equil_m
  use fpcoef_m
  use solver_m
  use source_m
  use trans_m
  use work_m
  use param_m, only: dp
  integer :: k
  integer :: i, j, j0, jj, jmax, jmin, jmin_nosource, lefct, lfct
  real(dp) :: eline, eline0, eline1, f011, fadd, ffac, ffmax, ffmin, fmax, fmin, s, &
    sden, source_j, xline, xline0, xline1, xmidp, xmidp0, xmidp1
!..................................................................

!     This routine computes the density gain (loss) due to particle
!     sources (losses) from call to time advancement routine impavnc.
!     Gains are positive, losses negative.
!     The indices refer to the following processes:
!     1- density gained due to setting negative values of
!     distribution function to 0 during velocity sweep.
!     Will be zero for implicit time advancement.
!     Indices 1 and 2 used only with splitting scheme.
!     2- density gained due to setting negative values of
!     distribution function to 0 during theta sweep. (sub diagxswt)
!     Will be zero for implicit time advancement.
!     3- particle source contribution.
!     4- particle loss due to flux at high velocity end.
!     5- loss orbits (part of krook operator)
!     6- toroidal losses(part of krook operator)
!     7- fusion losses (part of krook operator)
!     8- density gained due to setting negative values of
!     distribution to 0 after call to impadv (implicit).
!BH180809: Should add calc of density change due to rescaling?
!BH180809: Done elsewhere? Yuri added plot of added particles at .ps end

!
!     Further the normalized velocity flux at mesh point x(j+.5) is put
!     into vflux(j,k,l_). In the absence of Krook or source terms
!     vflux(jx,k,l_)=1/n * dn/dt *tauee(lr_)  (n is line density).
!

!     Last the routine sets f(i,j,k,l_)=0 if f(i,j,k,l_) < 0
!     if ineg .eq. "enabled".or."trunc_d"
!..................................................................

  include 'advnce.h'

  integer :: lefcti(12)  ! local working array-index
!..................................................................
!     Call routine to scale distribution if desired.
!..................................................................

!..................................................................
!     Initialize..
!..................................................................

  temp2(0:iymax+1,0:jx+1)= f(0:iymax+1,0:jx+1,k,l_)
        !YuP[2021-03-11] Changed iy-->iymax
        !(just in case if iy is changed by iy=iy_(l_) somewhere)
  sgain(1,k,l_)=0.
  sgain(2,k,l_)=0.
  sgain(3,k,l_)=0.
  sgain(4,k,l_)=0.
  sgain(5,k,l_)=0.
  sgain(6,k,l_)=0.
  sgain(7,k,l_)=0.
  sgain(8,k,l_)=0.
  engain(k,l_)=0.
  lefcti(1)=-1
  lefcti(2)= 0
  lefcti(3)= 1
  lefcti(4)= 2
  lefcti(5)= 3
  lefcti(6)= 5
  lefcti(7)= 6
  lefcti(8)= 7
  lefcti(9)= 8
  lefcti(10)= 11
  lefcti(11)= 12
  call bcast(tam4,zero,jx)
  call bcast(tam5,zero,jx)
  call bcast(tam6,zero,jx)
!BH081125:  Added zeroing of vflux.  Otherwise, compiler dep results?
  call bcast(vflux(1,k,l_),zero,jx)

!..................................................................
!     Krook operator terms are integrated over velocity space.
!     Simultaneously, compute new density.
!..................................................................

  do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
    !Note that for meshy="fixed_mu" iy_(l_) can be less than iy
    do j=1,jx
      tam4(j)=tam4(j)+vptb(i,lr_)*temp2(i,j)*cynt2(i,l_)
!
!     Bad orbits..
      tam5(j)=tam5(j)+vptb(i,lr_)*dtreff*gon(i,j)*temp2(i,j)* &
        cynt2(i,l_)
!
!     Toroidal losses
      tam6(j)=tam6(j)-vptb(i,lr_)*dtreff/taulos(i,j) &
        *temp2(i,j)*cynt2(i,l_)
    end do
  end do

!..................................................................
!     Integrate over x (speed) to obtain relevant diagnostics
!     and the density.
!..................................................................

  sden=0.
  do j=1,jx
    sgain(5,k,l_)=sgain(5,k,l_)+tam5(j)*cint2(j)*one_ ! Bad orbits
    sgain(6,k,l_)=sgain(6,k,l_)+tam6(j)*cint2(j)*one_ ! Tor. losses
    sden=sden+tam4(j)*cint2(j)*one_
!     For diagnostic purposes to compare with tem5 at end of diaggnde:
!     Summing tam7 over j will give flux surface averaged density.
    tam7(j)=tam4(j)*cint2(j)/zmaxpsi(lr_)
  end do

!..................................................................
!     Ion source (freyasou) or electron_KO (sourceko) gain..
!..................................................................

  sgain(3,k,l_)=xlncur(k,l_)*dtreff !YuP[2022-02-11] now l_ (was lr_)

!..................................................................
!     Compute:
!     (1) losses at high velocity terminator
!     (2) normalized flux as a function of velocity
!..................................................................
  do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
    do j=1,jx
      vflux(j,k,l_)=vflux(j,k,l_)+one_*gfi(i,j,k)*cynt2(i,l_)
    end do
  end do

!..................................................................
!     Compute density lost at upper terminator (j=jx)
!..................................................................

  sgain(4,k,l_)=vflux(jx,k,l_)*dtreff ! Note: j=jx here

!..................................................................
!     Compute normalized flux
!..................................................................

  if(cqlpmod /= "enabled")then !YuP[2021-03-30] CQL3D/CQLP treatment
    do j=1,jx
      vflux(j,k,l_)=vflux(j,k,l_)*tauee(lr_)/xlndn00(k,lr_) !CQL3D
    enddo
  else !cqlpmod.eq."enabled"
    do j=1,jx
      vflux(j,k,l_)=vflux(j,k,l_)*tauee(ls_)/xlndn00(k,lr_) !CQLP
    enddo
  endif

  if (n == 0 .or. n/nchec*nchec /= n)  go to 90

!..................................................................
!     determine energy transfer diagnostics
!..................................................................

  entr(k,4,l_)=0.

  do lfct=1,11 ! cpu-intensive calc. for lefct= -1:3; 11 and 12
    lefct=lefcti(lfct) ! == -1:3; 5:8; 11,12;
    !(4 is skipped because it's a sum;  9,10 calc-ed below)
    call diagentr(lefct,k)
  enddo ! lfct

  if (k == kelecg) sorpw_rf(kelecg,lr_)=entr(k,3,l_) !-YuP
  if (k == kiong(k)) sorpw_rf(k,lr_)=entr(k,3,l_) !-YuP RF source

90 continue
  s=0.

!..................................................................
!     if ineg="enabled" or "enabled1" or "trunc_d", set f.le.0 to zero.
!..................................................................

  temp1=temp2 ! for all (0:iy+1,0:jx+1)
  call bcast(temp4,zero,iyjx2)

  if (ineg == "disabled") go to 141

  if (ineg == "enabled" .or. ineg == "enabled1" &
       .or.ineg == "trunc_d") then
  ! [YuP-101228: Was there an error? (ineg.ne."enabled")]
  !------------------------------------------------------------
  ! Before 03-2011: Set f to 0 for points where f(i,j)<0.
  ! After  03-2011: If a point f(i,j).le.0 is found,
  ! f(i,jj) is set to 0 for ALL jj.ge.jmin_nosource
  ! where jmin_nosource is the smallest j above which
  ! there is no source (for any i).
  ! For points below jmin_nosource, if f<0 is found,
  ! set f to zero for this point (as done before).
  ! As of 20110408, ineg.eq."enabled1" sets to zero
  ! as for "enabled", except don't check for source points.
  !------------------------------------------------------------
    jmin_nosource=1
    if (ineg /= "enabled1") then
              !If source is present, jmin_nosource.gt.1 will be found.
      do j=jx,1,-1 ! Scan from largest v towards zero
        if (nso == 0) goto 409 ! no source, and it is not allocated
        source_j=sum(abs(source(:,j,k,l_))) !Sum over i ![2022-02-11]
        if (source_j /= zero) then !source is present for this j-level
          jmin_nosource= j+1 ! Smallest j above which there is no source
          goto 409
        endif
      enddo
409   continue

      do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
        do j=1,jx
          if ( temp2(i,j) <= zero) then ! Found f(i,j)<=0.
             ! Set f to zero at this local point.
            temp1(i,j)=zero ! Set this f(i,j) to zero.
            temp4(i,j)=-temp2(i,j) ! For diagnostics.
            j0=max(j,jmin_nosource)
            do jj= j0,jx ! Scan all jj>=jmin_nosource
              temp1(i,jj)=zero ! Set f(i,jj) to zero.
              temp4(i,jj)=-temp2(i,jj) ! For diagnostics.
            enddo
          endif
        end do
      end do

    else ! on ineg

      f011=temp2(1,1)
      fmin=1.d-20*f011
      do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
        do j=1,jx
          if ( temp2(i,j) <= fmin) then ! Found f(i,j)<=fmin
             ! Set f to zero at this local point.
            temp1(i,j)=zero ! Set this f(i,j) to zero.
            temp4(i,j)=-temp2(i,j) ! For diagnostics.
            j0=max(j,jmin_nosource)
            do jj= j0,jx ! Scan all jj>=jmin_nosource
              temp1(i,jj)=zero ! Set f(i,jj) to zero.
              temp4(i,jj)=-temp2(i,jj) ! For diagnostics.
            enddo
          endif
        enddo ! On i
      enddo ! On j

    endif  ! On ineg.ne."enabled1"
!
!     routine diagdens will compute density gained by setting negative
!     values of distribution to 0.
!
    call diagdens(xline,xmidp,eline)
    sgain(8,k,l_)=xline*one_ ! from f<0 being set to 0.
    engain(k,l_)=eline*one_

  elseif(ineg == "renorm") then

!     find min and max of f
    fmin=ep100
    fmax=-ep100
    do j=1,jx
      call aminmx(temp1(1,j),1,jx,1,ffmin,ffmax,jmin,jmax)
      fmin=min(ffmin,fmin)
      fmax=max(ffmax,fmax)
    end do

    if(fmin < 0.) then
!     calculate line average density of f
      call dcopy(iyjx2,temp1(0,0),1,temp4(0,0),1)
      call diagdens(xline0,xmidp0,eline0)
!     add 1.1*fmin to f
      fadd=1.1*abs(fmin)
      do j=1,jx
        do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
          temp1(i,j)=fadd+temp1(i,j)
        end do
      end do
!     recalculate density
      call dcopy(iyjx2,temp1(0,0),1,temp4(0,0),1)
      call diagdens(xline1,xmidp1,eline1)
!         renormalize f to old density
      ffac=xline0/xline1
      do j=1,jx
        do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
          temp1(i,j)=ffac*temp1(i,j)
        end do
      end do
!     change of line density (/2) and line energy density
      sgain(8,k,l_)=(xline1-xline0)*one_
      engain(k,l_)=(eline1-eline0)*one_
    endif ! on fmin

  endif  ! on ineg

141 continue

  call dcopy(iyjx2,temp1(0,0),1,f(0,0,k,l_),1)

  if (n > 0 .and. n/nchec*nchec == n) then
    call diagentr(9,k)
    call diagentr(10,k)
  endif

  return
end subroutine diagimpd

end module diagimpd_mod
