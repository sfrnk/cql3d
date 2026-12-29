module sourcef_mod
  use bcast_mod, only: bcast
  use soup_mod, only: soup
  implicit none
  private
  public :: sourcef

contains

subroutine sourcef
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use diag_m
  use equil_m
  use solver_m
  use source_m
  use work_m
  use param_m, only: dp
  integer :: i, ii, iiy, j, k, l, l_end, l_start, m
  real(dp) :: ax, q1, s1, temp2frac, temp2max

!..................................................................
!     If soucoord.ne."disabled",
!     computes the source m of species k - simple Gaussian profiles.
!     If knockon.ne."disabled",
!     also calc. knock-on source of electrons (Besedin and Pankratov).
!..................................................................

  !YuP[2022-02-10] Added logics for CQLP runs.
  !The original design below finds a BA source
  !by summing up local sources along field line.
  !In CQLP, we should not do it.
  !However, all relevant arrays are independent on l index.
  !To make this work for CQLP, assume that the source is set
  !at l=1 only. Use szm1z(1,1,1)=0. in cqlinput,
  !otherwise it will not be detected.
  if(cqlpmod /= "enabled")then !YuP[2022-02-10] added:
    l_start=1
    l_end=lz  !CQL3D case
  else ! cqlpmod.eq."enabled"  CQLP case
    l_start=1
    l_end=1   !CQLP case
  endif

  do k=1,ngen
    if (soucoord /= "disabled") then

      do m=1,nso
        if (n < nonso(k,m) .or. n > noffso(k,m)) cycle
        call bcast(temp2(0,0),zero,iyjx2)
        do l=l_start,l_end  !was 1,lz

          if (cqlpmod == "enabled") then !YuP[2025-09-01] added
            iiy=iy_(l) !CQLP: iy_ at given poloidal index;
          else !CQL3D
            iiy=iy_(l_) !CQL3D: at given radial index
          endif

          if(cqlpmod /= "enabled")then !YuP[2022-02-10] CQL3D/CQLP distinction
            !--CQL3D
            !Determine the local source at z(l,lr_) in preparation for bounce-av
            do i=1,imax(l,lr_)
              ii=iiy+1-i !YuP[2021-03-11]CQL3D iy-->iy_(l_)
              call soup(cosz(i,l,lr_),l,k,m)  !theta_loc<pi/2
              do j=1,jx
                temp1(i,j)=soupp(j,lr_)
              enddo ! j
              call soup(cosz(ii,l,lr_),l,k,m)  !theta_loc>pi/2
              do j=1,jx
                temp1(ii,j)=soupp(j,lr_)
              enddo ! j
            enddo ! i
            !Do the bounce average of the source..
            do i=1,imax(l,lr_)
              ii=iiy+1-i ! !YuP[2021-03-11] iy-->iy_(l_) [Here: in l-loop]
              ax=dtau(i,l,lr_)/tau(i,lr_)
              if ((l /= lz .and. lmax(i,lr_) == l)) then
                ax=ax+dtau(i,l+1,lr_)/tau(i,lr_)
              endif
              do j=1,jx
                temp2(i,j)=temp2(i,j)+ax*temp1(i,j)
                temp2(ii,j)=temp2(ii,j)+ax*temp1(ii,j)
              enddo ! j
            enddo ! i

          else !CQLP:  no bounce-averaging

            do i=1,iiy
              call soup(cosz(i,l,lr_),l,k,m)  !all theta_loc =[0:pi]
              do j=1,jx
                temp2(i,j)=soupp(j,lr_)
              enddo ! j
            enddo ! i

          endif ! cqlpmod

        end do  ! On l

!..................................................................
!     Zero out source where less than small fraction of the
!     peak.  This facilitates use of ineg='enabled' option
!     zeroing out f where f<0 occurs, for all j above max of
!     the source.   BH120317.
!..................................................................
        temp2frac=1.d-8
        temp2max=zero
        do j=1,jx
          do i=1,iymax !!YuP[2021-03-11] iy-->iy_(l_)
            temp2max=max(temp2max,temp2(i,j))
          enddo
        enddo
        temp2frac=temp2frac*temp2max
        do j=1,jx
          do i=1,iymax !!YuP[2021-03-11] iy-->iy_(l_)
            if (temp2(i,j) < temp2frac) temp2(i,j)=zero
          enddo
        enddo

!..................................................................
!     Compute the density in preparation for scaling to achieve
!     the desired current.
!..................................................................
        s1=0.d0
        do i=1,iymax !!YuP[2021-03-11] iy-->iymax or iy_(l_)
          do j=1,jx
            s1=s1+temp2(i,j)*cynt2(i,l_)*cint2(j)*vptb(i,lr_)
            !Note: vptb(:,:)=1.d0 for CQLP runs
          end do
        end do

!..................................................................
!     Determine q1 so that the flux surface averaged current
!     will be asor (particles/sec/cc) after scaling.
!..................................................................

        q1=zero
        if (s1 /= zero) q1=asor(k,m,lr_)/s1*zmaxpsi(lr_)/one_

!..................................................................
!     scale the current to be equal to asor
!..................................................................

        call dscal(iyjx2,q1,temp2(0,0),1)
        do j=1,jx
          do i=1,iymax !!YuP[2021-03-11] iy-->iymax or iy_(l_)
            source(i,j,k,l_)=source(i,j,k,l_)+temp2(i,j) !after[2022-02-11]
          end do
        end do

!..................................................................
!     xlncur is in units of particles/cm**2 (field line density)
!..................................................................

        xlncur(k,l_)=xlncur(k,l_)+asor(k,m,lr_)*zmaxpsi(lr_)
        xlncurt(l_)=xlncurt(l_)+xlncur(k,l_)
        !YuP[2022-02-11] now l_ (was lr_)
      end do !  m=1,nso

    endif !(soucoord .ne. "disabled")
  end do ! k=1,ngen

  return
end subroutine sourcef

end module sourcef_mod
