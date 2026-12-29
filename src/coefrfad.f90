module coefrfad_mod
  use bcast_mod, only: bcast
  use error_m, only: run_error, txt
  implicit none
  private
  public :: coefrfad

contains

subroutine coefrfad(k,xrf)
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use cqlp_m
  use urf_m
  use work_m
  use param_m, only: dp
  integer :: k
  real(dp) :: xrf
  integer :: i, j, kk, krf, l
  real(dp) :: delb0, delc0, dele0, delf0

!...............................................................
!     This routine adds the RF contributions to the Fokker-Planck
!     coefficients for species k.
!...............................................................


!..................................................................
!     rf module contributions first.
!..................................................................

  call bcast(dbb(1,0),zero,iyjxp1)
  call bcast(dff(0,1),zero,iyp1jx)

  if (cqlpmod /= "enabled") then
    if (vlhmod == "enabled" .or. vlfmod == "enabled") then
!     vlhmod and vlfmod are only set up for nrf=1
      if (nrf > 1) then
        call run_error('coefrfad','vlhmod and vlfmod need nrf=1, not '//txt(nrf))
      endif
      do kk=1,nrf
        if (k == kk) then
          do krf=1,mrfn
            do j=1,jx
              do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
                dbb(i,j)=dbb(i,j)+cqlb(i,j,indxlr_,krf)
                dff(i,j)=dff(i,j)+cqlf(i,j,indxlr_,krf)
                db(i,j)=  db(i,j)+cqlb(i,j,indxlr_,krf)
                dc(i,j)=  dc(i,j)+cqlc(i,j,indxlr_,krf)
                de(i,j)=  de(i,j)+cqle(i,j,indxlr_,krf)
                df(i,j)=  df(i,j)+cqlf(i,j,indxlr_,krf)
              end do
            end do
          enddo  !On krf
          xrf=1.
        endif
      end do
    endif   ! On vlhmod.or.vlfmod enabled

  elseif (cqlpmod == "enabled" .and. vlfmod == "enabled") then

    do kk=1,nrf
!cc YuP-101220: Commenting next line, because wcqlb-wcqlf
!cc are defined for vlfmod="enabled" (but not for vlhmod="enabled")
!     vlhmod and vlfmod are only set up for nrf=1
      if (nrf > 1) then
        call run_error('coefrfad','vlhmod and vlfmod need nrf=1, not '//txt(nrf))
      endif
      if (k == kk) then
        do krf=1,mrfn
          do j=1,jx
            do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
              dbb(i,j)=dbb(i,j)+wcqlb(i,j,krf,l_)
              dff(i,j)=dff(i,j)+wcqlf(i,j,krf,l_)
              db(i,j)=db(i,j)+wcqlb(i,j,krf,l_)
              dc(i,j)=dc(i,j)+scatfrac*wcqlc(i,j,krf,l_)
              de(i,j)=de(i,j)+scatfrac*wcqle(i,j,krf,l_)
              df(i,j)=df(i,j)+scatfrac*wcqlf(i,j,krf,l_)
            end do
          end do
        enddo  !On krf
        xrf=1.
      endif
    end do

  endif   ! On cqlpmod,vlfmod enabled

!..................................................................
!     urf module contribution next
!..................................................................

!**bh930729if(urfmod.eq."enabled".and.k.eq.kelecg) then
  if (urfmod == "enabled") then
    l=indxlr_
    do krf=1,mrfn
!         Check if this rf mode is to applied to the current species k:
      if (nrfspecies(krfn(krf)) == k) then
        do j=1,jx
          do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
            delb0= urfb(i,j,l,krf)
            if(delb0 /= 0.d0)then
               !YuP[03/18/2015] urfe,urff are expr.through urfb,urfc
               !urfR23,urfR33 are expr.through urfb,urfc,urfR13
               !It can be shown that if the local delB=0, then also
               ! delC=0, delE=0, delF=0, and then all urfR** coeffs are zero.
              delc0=  urfc(i,j,l,krf)
              dele0=  delc0*sinn(i,l_)   ! urfe ! valid for ZOW&FOW
              delf0= (delc0*dele0)/delb0 ! urff ! valid for ZOW&FOW
              dbb(i,j)= dbb(i,j)+delb0
              dff(i,j)= dff(i,j)+delf0
              db(i,j)=  db(i,j) +delb0
              dc(i,j)=  dc(i,j) +scatfrac*delc0
              de(i,j)=  de(i,j) +scatfrac*dele0
              df(i,j)=  df(i,j) +scatfrac*delf0
            endif
          end do
        end do
      endif  ! on nrfspecies
    end do ! krf
    xrf=1.
  endif  ! on urfmod

!.......................................................................

!..................................................................
!     rdc module contribution next
!..................................................................

  if (rdcmod /= "disabled") then
!         !write(*,*)'coefrfad: Before rdcmod add, rdcbmax ,indxlr_=',
!     &        rdcbmax,indxlr_

    do krf=1,nrdc
!         Check if this rf mode is to applied to the current species k:
      if (nrdcspecies(krf) == k) then
        do j=1,jx
          do i=1,iy_(l_) !YuP[2021-03-11] iy-->iy_(l_)
            delb0= rdcb(i,j,krf,l_)
            if(delb0 /= 0.d0)then
! $$$                !YuP[03/18/2015] urfe,urff are expr.through urfb,urfc
! $$$                !urfR23,urfR33 are expr.through urfb,urfc,urfR13
! $$$                !It can be shown that if the local delB=0, then also
! $$$                ! delC=0, delE=0, delF=0, and then all urfR** coeffs are zero.
              delc0=  rdcc(i,j,krf,l_)
              dele0=rdce(i,j,krf,l_)
              delf0=rdcf(i,j,krf,l_)
              dbb(i,j)= dbb(i,j)+delb0
              dff(i,j)= dff(i,j)+delf0
              db(i,j)=  db(i,j) +delb0
              dc(i,j)=  dc(i,j) +scatfrac*delc0
              de(i,j)=  de(i,j) +scatfrac*dele0
              df(i,j)=  df(i,j) +scatfrac*delf0
            endif
          end do
        end do
      endif  ! on nrfspecies
    end do ! krf
    xrf=1.

  endif  !On rdcmod

  return
end subroutine coefrfad

end module coefrfad_mod
