module vlfbplt_mod
  use bcast_mod, only: bcast
  use pltcont_mod, only: pltcont
  use urfwrong_mod, only: urfwrong
  implicit none
  private
  public :: vlfbplt

contains

subroutine vlfbplt
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use cqlp_m
  use diag_m
  use equil_m
  use mpi_m
  use solver_m
  use urf_m
  use work_m
  use param_m, only: dp, sp
  integer :: i, itype, j, j1, j2, k, ks, l, l_save, luf
  real(dp) :: bcnst, omn, omn2, omomn, r1mn12, r1mn22, r40, rad1, rad2, rnpar1, &
    rnpar2, rr, signn, signom, upar01, upar02, upar11, upar12, upar21, upar22, uu01, &
    uu02, vlfddnpa, vlfdnpar, vlfnpar, vlfnper, vpar11dv, vpar21dv, vparu, wce, wx

!..................................................................
!     plots rf cqlb coefficient as a contour plot.
!..................................................................

  character(8) :: pltvlfb
  character(8) :: pltovlp
  real(sp) :: RTAB1(iymax),RTAB2(iymax) ! local, for PGPLOT
  !YuP[2021-03-11] Changed iy-->iymax in declarations
  !(just in case if iy is changed by iy=iy_(l_) somewhere)

  real(sp) :: R47=7.,R48=8.,R49=9.,R410=10.,R411=11.,R412=12.,R413=13.

  save pltvlfb,pltovlp
  data pltvlfb /'enabled'/
  data pltovlp /'enabled'/

  if (.not.lroot) return
! make plots on mpirank.eq.0 only

  if (noplots == "enabled1") return
  if (pltvlfb /= "enabled") return

  if (pltovlp == "enabled".and. mrfn > 1) then

    if (cqlpmod /= "enabled") then
      call bcast(temp1(0,0),zero,iyjx2)

      do k=1,mrfn
        do j=1,jx
          do i=1,iy
            temp1(i,j)=cqlb(i,j,indxlr_,k)
          end do
        end do
        CALL PGPAGE
        itype=5 ! means: plots are made for vlfb
        call pltcont(1,1,'Contours of CqlB vs. v_parallel,v_perp', &
                       itype)
        write(t_,552) lr_
552     format("Flux surface number",i3,"; all modes")
        CALL PGMTXT('B',R410,R40,R40,t_)
      end do

    elseif (cqlpmod == "enabled") then

!       Save l_ (just in case), and pass l_=l to pltcont.
!       Restore at end of loop.
      l_save=l_
      do l=1,lz
        l_=l

        call bcast(temp1(0,0),zero,iyjx2)  !temp1(0:iyp1,0:jxp1)

        do k=1,mrfn
          do j=1,jx
            do i=1,iy
              temp1(i,j)=wcqlb(i,j,k,l)
            end do
          end do
          CALL PGPAGE
          itype=5 ! means: plots are made for urfb
          call pltcont(1,1,'Contours of CqlB vs. v_parallel,v_perp', &
                       itype)
          write(t_,552) lr_
          CALL PGMTXT('B',R410,R40,R40,t_)
        end do

      enddo
      l_=l_save

    endif ! cqlpmod selection

  endif !  mrfn.gt.1

  ! Next part - for both mrfn=1 and mrfn>1
  if (cqlpmod /= "enabled") then

    do k=1,mrfn

!..................................................................
!     Compute vpar21/vte and vpar11/vte normalized velocities
!     following vlf.f90 (or urfpack).
!..................................................................
      rr=solrz(1,lr_)
      if (vlfnpvar == "constant") then
        vlfnpar=vlfnp(k)
        vlfdnpar=vlfdnp(k)
        vlfddnpa=vlfddnp(k)
        vlfnper=vlfnperp(k)
      elseif (vlfnpvar == "1/R") then
        vlfnpar=vlfnp(k)*rpcon(lr_)/rr
        vlfdnpar=vlfdnp(k)*rpcon(lr_)/rr
        vlfddnpa=vlfddnp(k)*rpcon(lr_)/rr
        vlfnper=vlfnperp(k)*rpcon(lr_)/rr
      else
        stop 'error in vlf input'
      endif
      ks=1
      bcnst=abs(bnumb(ks))*charge/(fmass(ks)*clight)
      wx=0.5
      wce=bcnst*bmidplne(lr_)

      signn=1.
      if (vlfnp(k) < 0.) signn=-1.
      omomn=1.
      signom=1.

      if (nharm(k) == 0 .or. kiong(1) == 1) then
        if (kiong(1) == 1) then
          omn=nharm(k)*bcnst*bmidplne(lr_)/omega(k)
          omomn=1.0-omn
          signom=sign(one,omomn)
        endif

        vparu=clight*signom*omomn/ &
          (signn*vlfnpar-wx*(vlfdnpar+vlfddnpa))
        vparl=clight*signom*omomn/ &
          (signn*vlfnpar+wx*(vlfdnpar+vlfddnpa))

        vpar21dv=vparl/vth(1,lr_)
        vpar11dv=vparu/vth(1,lr_)

      elseif (nharm(k) > 0) then

        rnpar1=signn*vlfnpar-wx*(vlfdnpar+vlfddnpa)
        rnpar2=signn*vlfnpar+wx*(vlfdnpar+vlfddnpa)
        r1mn12=1.-rnpar1*rnpar1
        r1mn22=1.-rnpar2*rnpar2
        omn=nharm(k)*bcnst*bmidplne(lr_)/omega(k)
        omn2=omn*omn
        rad1=omn2-r1mn12
        rad2=omn2-r1mn22

!..................................................................
!     Ray outside of pinch point. No reson. (omega(k) will be .gt. omega_ce).
!..................................................................

        if (rad1 <= 0.0.and.rad2 <= 0.0)  then

!..................................................................
!     set flag to skip this ray element
!..................................................................

          upar21=0.0
          upar11=0.0
          go to 20
        endif

!..................................................................
!     The following case should not be possible:
!..................................................................

        if (rad1 > 0.0.and.rad2 < 0.0)  call urfwrong(6)

        if (rad2 > 0.0.and.rad1 <= 0.0)  then
          upar01=0.0
          uu01=0.0
        else
          upar01=clight*omn*rnpar1/(r1mn12*vnorm)
          uu01=clight*sqrt(rad1)/(r1mn12*vnorm)
        endif
        upar02=clight*omn*rnpar2/(r1mn22*vnorm)
        uu02=clight*sqrt(rad2)/(r1mn22*vnorm)

!..................................................................
!     upar11 and upar12 are parallel momentum-per-mass limits of the
!     resonance ellipse associated with rnpar1..., upar12 and upar22,
!     associated with rnpar2.
!..................................................................

        upar11=upar01-uu01
        upar12=upar01+uu01
        upar21=upar02-uu02
        upar22=upar02+uu02

20      continue

        j1=luf(abs(upar21),x,jx)
        j2=luf(abs(upar11),x,jx)
        vpar21dv=upar21*vnorm/gamma(j1)/vth(1,lr_)
        vpar11dv=upar11*vnorm/gamma(j2)/vth(1,lr_)

      endif

      do  j=1,jx
        do  i=1,iy
          temp1(i,j)=cqlb(i,j,indxlr_,k)
        enddo
      enddo

      CALL PGPAGE
      itype=5 ! means: plots are made for vlfb
      call pltcont(1,1,'Contours of CqlB vs. v_parallel,v_perp',itype)
      write(t_,660) lr_,k
      CALL PGMTXT('B',R410,R40,R40,t_)
      write(t_,661) vpar21dv,vpar11dv
      CALL PGMTXT('B',R411,R40,R40,t_)

    end do

!..................................................................
!
!     cqlpmod.eq."enabled" case
!
!..................................................................

  elseif (cqlpmod == "enabled") then

!     Save l_ (just in case), and pass l_=l to pltcont.
!     Restore at end of loop.
    l_save=l_
    do l=1,lz

      do k=1,mrfn

!..................................................................
!     Compute vpar21/vte and vpar11/vte normalized velocities
!     following vlf.f90 (or urfpack).
!..................................................................
        rr=solrz(1,lr_)
        if (vlfnpvar == "constant") then
          vlfnpar=vlfnp(k)
          vlfdnpar=vlfdnp(k)
          vlfddnpa=vlfddnp(k)
          vlfnper=vlfnperp(k)
        elseif (vlfnpvar == "1/R") then
          vlfnpar=vlfnp(k)*rpcon(lr_)/rr
          vlfdnpar=vlfdnp(k)*rpcon(lr_)/rr
          vlfddnpa=vlfddnp(k)*rpcon(lr_)/rr
          vlfnper=vlfnperp(k)*rpcon(lr_)/rr
        else
          stop 'error in vlf input'
        endif
        ks=1
        bcnst=abs(bnumb(ks))*charge/(fmass(ks)*clight)
        wx=0.5
        wce=bcnst*bmidplne(lr_)

        signn=1.
        if (vlfnp(k) < 0.) signn=-1.
        omomn=1.
        signom=1.

        if (nharm(k) == 0 .or. kiong(1) == 1) then
          if (kiong(1) == 1) then
            omn=nharm(k)*bcnst*bmidplne(lr_)/omega(k)
            omomn=1.0-omn
            signom=sign(one,omomn)
          endif

          vparu=clight*signom*omomn/ &
            (signn*vlfnpar-wx*(vlfdnpar+vlfddnpa))
          vparl=clight*signom*omomn/ &
            (signn*vlfnpar+wx*(vlfdnpar+vlfddnpa))

          vpar21dv=vparl/vth(1,lr_)
          vpar11dv=vparu/vth(1,lr_)

        elseif (nharm(k) > 0) then

          rnpar1=signn*vlfnpar-wx*(vlfdnpar+vlfddnpa)
          rnpar2=signn*vlfnpar+wx*(vlfdnpar+vlfddnpa)
          r1mn12=1.-rnpar1*rnpar1
          r1mn22=1.-rnpar2*rnpar2
          omn=nharm(k)*bcnst*bmidplne(lr_)/omega(k)
          omn2=omn*omn
          rad1=omn2-r1mn12
          rad2=omn2-r1mn22

!..................................................................
!     Ray outside of pinch point. No reson. (omega(k) will be .gt. omega_ce).
!..................................................................

          if (rad1 <= 0.0.and.rad2 <= 0.0)  then

!..................................................................
!     set flag to skip this ray element
!..................................................................

            upar21=0.0
            upar11=0.0
            go to 30
          endif

!..................................................................
!     The following case should not be possible:
!..................................................................

          if (rad1 > 0.0.and.rad2 < 0.0)  call urfwrong(6)

          if (rad2 > 0.0.and.rad1 <= 0.0)  then
            upar01=0.0
            uu01=0.0
          else
            upar01=clight*omn*rnpar1/(r1mn12*vnorm)
            uu01=clight*sqrt(rad1)/(r1mn12*vnorm)
          endif
          upar02=clight*omn*rnpar2/(r1mn22*vnorm)
          uu02=clight*sqrt(rad2)/(r1mn22*vnorm)

!..................................................................
!     upar11 and upar12 are parallel momentum-per-mass limits of the
!     resonance ellipse associated with rnpar1..., upar21 and upar22,
!     associated with rnpar2.
!..................................................................

          upar11=upar01-uu01
          upar12=upar01+uu01
          upar21=upar02-uu02
          upar22=upar02+uu02

30        continue

          j1=luf(abs(upar21),x,jx)
          j2=luf(abs(upar11),x,jx)
          vpar21dv=upar21*vnorm/gamma(j1)/vth(1,lr_)
          vpar11dv=upar11*vnorm/gamma(j2)/vth(1,lr_)

        endif

        do j=1,jx
          do i=1,iy
            temp1(i,j)=wcqlb(i,j,k,l)
          end do
        end do
        CALL PGPAGE
        itype=5 ! means: plots are made for vlfb
        call pltcont(1,1,'Contours of CqlB vs. v_parallel,v_perp',itype)

        write(t_,660) lr_,k
        CALL PGMTXT('B',R410,R40,R40,t_)
        write(t_,661) vpar21dv,vpar11dv
        CALL PGMTXT('B',R411,R40,R40,t_)

      end do

    enddo
    l_=l_save

  endif

660 format("Flux surface number",1x,i3,"   mode=",i1)
661 format("vpar21/vth=",1pe15.7,"   vpar11/vth=",1pe15.7)

  return
end subroutine vlfbplt

end module vlfbplt_mod
