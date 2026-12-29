module urfpack_mod
  use error_m, only: run_error, txt
  use tdnflxs_mod, only: tdnflxs
  use urfedge_mod, only: urfedge
  use urfpackm_mod, only: pack16
  implicit none
  private
  public :: urfpack

contains

subroutine urfpack
  use param_m
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use equil_m
  use urf_m
  use mpi_m
  use threads_m
  use timers_m
  integer :: icount_outside_er, icount_outside_ez, iold(jx), ii1, ilwjx, iray, is, iupjx, j, &
    jmax, jmin, k, krf, l, ll, locatn, luf, nray0
  real(dp) :: bcnst, omn, omn2, omomn, r1mn12, r1mn22, rad1, rad2, rnpar1, rnpar2, &
    rray, signn, signom, thetapol, upar01, upar02, upar11, upar12, upar21, upar22, &
    uperpstr, uu01, uu02, vl, vparl, vparu, vres1, vres2, vu, wx, zray

!.......................................................................
!     This routine determines arrays which contain data
!     distilled from the ray tracing routines. Each time the subroutine
!     urfb0 is called it uses and reuses the information computed
!     and stored in this routine.
!.......................................................................

  data nray0 /1/

!.......................................................................
!     Uses library routines:
!     luf(x,table,n) (MATHLIB) which is a function returning the index
!        of the first element in the table that is greater than x.
!        Elements must be strictly increasing. x.gt.table(n)==>n+1.
!     lug(x,table,n,iguess) (MATHLIB) same as luf,
!        but with guess index iguess.
!     pack16/unpack16, as below.
!.......................................................................

  wx=.5

!..................................................................
!     Loop over modes (or harmonics) and flux surfaces..
!..................................................................

  do krf=1,mrfn
    if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
      if (lserial) write(*,*)'urfpack: krf(1:mrfn) = ', krf
    endif

!       k is general species to which this krf mode is to be applied:
    k=nrfspecies(krfn(krf))
    bcnst=abs(bnumb(k))*charge/(fmass(k)*clight)

    !$omp parallel private(l,icount_outside_er,icount_outside_ez,iold,ii1,ilwjx, &
    !$omp&  iray,is,iupjx,j,jmax,jmin,ll,locatn,omn,omn2,omomn,r1mn12,r1mn22,rad1, &
    !$omp&  rad2,rnpar1,rnpar2,rray,signn,signom,thetapol,upar01,upar02,upar11, &
    !$omp&  upar12,upar21,upar22,uperpstr,uu01,uu02,vl,vparl,vparu,vres1,vres2,vu, &
    !$omp&  zray)
    call tmr_start(kt_urfpack)
    !$omp do schedule(dynamic)
    do l=1,lrz
      call tdnflxs(lmdpln(l))

!..................................................................
!     Loop over rays
!..................................................................

      icount_outside_ez=0  ! only for printout
      icount_outside_er=0  ! only for printout

      do iray=nray0,nray(krf)

!.......................................................................
!     Loop of ray elements - jump out if ray element does not contribute
!     to current flux surface or if data has been stored previously.
!.......................................................................

        do is=1,nrayelt(iray,krf)

          if(lr_ /= lloc(is,iray,krf)) cycle

!..................................................................
!     lrayelt is 0 during the first call to urfpack.  If rays are
!     extended, lrayelt will contain the previous values of nrayelt.
!..................................................................

          if (lrayelt(iray,krf) >= is) cycle

!.......................................................................
!     The arrays ilim1 and ilim2 defined in this routine will be stored
!     in packed form in array ilowp and iupp. The number of bits
!     utilized from each number in ilim1 or ilim2 will be the rightmost
!     16 bits of each word. The routine pack16 accomplishes
!     compression. The variable "locatn" pinpoints the address
!     in the packed array where the first of the jx contributions
!     from a given ray element will be stored.
!     jjx is the first multiple of 8 greater than jx .
!     Similary, ifct1 and ifct2 are stored in packed form in ifct1_
!     and ifct2_, in 16 bit (i.e., 2 byte) form. locatn specifies
!     the storage location in the compressed arrays.
!
!     From man pack on Cray C90 and J90 (after one or more "q"):
!      NAME
!           PACK - Compresses stored data
!      SYNOPSIS
!      IMPLEMENTATION
!           Cray PVP systems
!      DESCRIPTION
!           PACK compresses stored data.  The following is a list
!           of valid arguments for this routine.
!           p         On exit, vector of packed data.
!           nbits     Number of rightmost bits of data in each
!                     partial word; must be 1, 2, 4, 8, 16, or 32.
!           u         Vector of partial words to be compressed.
!           nw        Number of partial words to be compressed.
!
!           PACK takes the 1, 2, 4, 8, 16, or 32 rightmost bits
!           of several partial words and concatenates them
!           into full 64-bit words.
!     The code has been modified to also treat the 32-bit interger
!        (machinea=2) case.  (BobH, 990308).
!     subroutines pack/unpack are for 8-bit words, pack16/unpack16
!     are for 16-bit words.
!.......................................................................

          ! Start of ray element is in the packed arrays
          locatn=jjx*(is-1)+1

!.......................................................................
!     Determine the poloidal angle on the flux surface where the ray
!     element contributes.
!     rray is the major radius R location where it contributes and
!     zray is the Z location (distance above or below the midplane).
!..................................................................

          !-------------------------
          !YuP[04-2016]: adjust Zray,Rray if got outside of equil grid
          zray=wz(is,iray,krf)
          if(zray > ez(nnz))then
            !For a mirror machine: ray can get outside of zbox
            !which defines the border of ez() equilibrium grid
            ![so that zbox=ez(nnz)-ez(1)]
            if (icount_outside_ez == 0) then
              if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
                if (lserial) write(*,*)'urfpack: Ray elements outside of ez grid'
              endif
            endif
            icount_outside_ez=icount_outside_ez+1 !for a printout
            if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
              if (lserial) write(*,*)'urfpack: zray>ez; iray,is,icount_outside_ez', &
                                           iray,is,icount_outside_ez
            endif
            ! Make an adjustment:
            zray=ez(nnz)
            !This correction is ok for a tokamak, too,
            !although not likely to happen.
          endif
          if(zray < ez(1))then
            if (icount_outside_ez == 0) then
              if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
                if (lserial) write(*,*)'urfpack: Ray elements outside of ez grid'
              endif
            endif
            icount_outside_ez=icount_outside_ez+1 !for a printout
            if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
              if (lserial) write(*,*)'urfpack: zray<ez; iray,is,icount_outside_ez', &
                                           iray,is,icount_outside_ez
            endif
            ! Similarly, Make an adjustment:
            zray=ez(1)
          endif
          !-------------------------
          rray=wr(is,iray,krf)
          if(rray > er(nnr))then
            !For a mirror machine: ray can get outside of
            !er() equilibrium grid
            ![so that zbox=ez(nnz)-ez(1)]
            ! Make an adjustment:
            rray=er(nnr)
            !This correction is ok for a tokamak, too,
            !although not likely to happen.
          endif
          if(rray < er(1))then ! this cannot happen, but ok to add.
            ! Similarly, Make an adjustment:
            rray=er(1)
          endif
          !-------------------------

!..................................................................
!     rmag is the location of the magnetic axis
!..................................................................

!BH091012:  For consistency with other thetapol defns
!BH091012:  (and non-updown symmetry).
          if (eqsym /= "none") then  !up-down symmetrize: abs(zz-zmag)
            thetapol=atan2(abs(zray-zmag),rray-rmag) ! in [0,pi]
            !but can be only [0; +pi/2) range in mirror machine
          else  !i.e., no up-down symmetrization
            thetapol=atan2(zray-zmag,rray-rmag)
            if (thetapol < zero) thetapol=thetapol+twopi !in [0,pi2)
          endif

!..................................................................
!     Determine the relevant index "ll" on the computational poloidal
!     mesh - this will differ slightly from the exact value thetapol.
!..................................................................

          ll=luf(thetapol,pol(1,lr_),lz)
          if (ll > lz) then
            if (abs(thetapol-pol(lz,lr_)) < em12*thetapol) then
               ! just a small over-shooting
              ll=lz-1 ! YuP: or maybe ll=lz ?
              thetapol= pol(lz,lr_) !YuP: adjusted
            else
              if(machine == "mirror")then
                ! Field lines can only go from 0 to pi/2,
                ! or (normally) less. Ray element can be between
                ! this given lr surface and the lower lr-1.
                ! Try lr-1
                if(lr_ == 1)then !ray is inside 1st surface, near Z=Zmax
                  ll=lz
                  thetapol= pol(lz,lr_) !adjusted
                else !(lr_.ge.2) then
                   ! Or do same as for lr_=1 :
                  ll=lz
                  thetapol= pol(lz,lr_) !adjusted
                endif
                if(ll > lz) then ! still could not find: stop the run
                  call run_error('urfpack','no poloidal angle found for a ray at R='//txt(rray)// &
                    ', Z='//txt(zray))
                endif
              else ! tokamak
                call run_error('urfpack','no poloidal angle found for ray '//txt(iray)// &
                  ', element '//txt(is)//', wave '//txt(krf))
              endif
            endif
          endif ! ll>lz problem

          if (ll > 1) then
            if (pol(ll,lr_)-thetapol > thetapol-pol(ll-1,lr_)) &
              ll=ll-1
          endif
          llray(is,iray,krf)=ll

          signn=1.
          if (wnpar(is,iray,krf) < 0) signn=-1.

          omomn=1.0
          signom=1.0

!..................................................................
          if (nharm(krf) == 0 .or. kiongg(k) == k)  then
!..................................................................

!..................................................................
!     Lower Hybrid/Fast Wave, or non-relativistic ions
!..................................................................

!..................................................................
!     Determine the local minimum and maximum parallel speed for
!     which we assume a resonance.
!     For nharm(krf)=0, if vparl has opposite sign from vparu, damping
!     will be be omitted.  Generally, this occurs when npar goes
!     through zero and hence the wave resonance is beyond the grid.
!     Sign reversal on vl,vu (and cosmz) is to accomodate luf.
!     Velocity integration limits are worked out using the
!     abs(wnpar).  Limits for negative wnpar can be obtained from
!     the abs(wnpar)-results by reflection about theta=pi/2.
!
!     The ion damping case is treated non-relativistically,
!     including the cyclotron damping.  The NR resonances are similar
!     to the electron case, in that the resonant velocity is
!     independent of perpendicular velocity.
!..................................................................

            if (kiongg(k) == k) then
              omn=nharm(krf)*bcnst*sbtot(is,iray,krf)/omega(krf)
              omomn=1.0-omn
              signom=sign(one,omomn)
            endif

            vparu=clight*signom*omomn/ &
              (signn*wnpar(is,iray,krf)-wdnpar(is,iray,krf)*wx)
            vparl=clight*signom*omomn/ &
              (signn*wnpar(is,iray,krf)+wdnpar(is,iray,krf)*wx)

            if(vparl*vparu > 0.)  then
              vl=-abs(vparl/vnorm)
              vu=-abs(vparu/vnorm)
            else
              vl=-1.1
              vu=-1.2
            endif

!..................................................................
!     Determine the lowest index in the velocity mesh that experiences
!     a resonance. sx is the normalized speed mesh, whereas x in the
!     momentum mesh.
!     jmin will be .gt.1.  If abs(vl) is off the mesh, jmin=jx+1
!..................................................................

            jmin=luf(-vl,sx,jx)
            jminray(is,iray,krf)=jmin
            jmaxray(is,iray,krf)=jx
            if (jmin > jx) cycle
            if (jmin == 1) call run_error('urfpack','no resonance region found for v_perp=0: '// &
              'the resonance is at the first momentum point')
            do j=1,jmin-1
              ilim2(j)=0
              ilim1(j)=0
            end do

!..................................................................
!     Determine the lowest(highest) theta index for which there is a
!     resonance at speed mesh sx(j)
!..................................................................

            ilim2(jmin)=luf(vu/sx(jmin),cosmz(1,ll,lr_),iyh)
            ilim1(jmin)=luf(vl/sx(jmin),cosmz(1,ll,lr_),iyh)

            !YuP[04-2016] adjusted the range in theta around resonance
            !to have at least 3 points
            !YuP[04-2016] done: adjusted
            call urfedge(ilim1(jmin),ilim2(jmin),vl/sx(jmin), &
              vu/sx(jmin),ll,lr_,jmin)

            ilim2(jx)=luf(vu/sx(jx),cosmz(1,ll,lr_),iyh)
            ilim1(jx)=luf(vl/sx(jx),cosmz(1,ll,lr_),iyh)
            !YuP[04-2016] adjusted the range in theta around resonance
            !to have at least 3 points
            !YuP[04-2016] done: adjusted
            call urfedge(ilim1(jx),ilim2(jx),vl/sx(jx),vu/sx(jx), &
              ll,lr_,jx)

            iupjx=ilim2(jx)
            ilwjx=ilim1(jx)
            do j=jmin+1,jx-1
              ilim2(j)=luf(vu/sx(j),cosmz(ilim2(j-1),ll,lr_),iupjx- &
                ilim2(j-1))-1+ilim2(j-1)
              ilim1(j)=luf(vl/sx(j),cosmz(ilim1(j-1),ll,lr_),ilwjx- &
                ilim1(j-1))-1+ilim1(j-1)
                !YuP[04-2016] adjusted the range in theta around resonance
                !to have at least 3 points
                !YuP[04-2016] done: adjusted
              call urfedge(ilim1(j),ilim2(j),vl/sx(j),vu/sx(j), &
                ll,lr_,j)
            end do

!..................................................................
          elseif (nharm(krf) > 0)  then
!..................................................................

!..................................................................
!     Relativistic cyclotron damping case.  rnpar1 is the lower n_parallel
!     and rnpar2 is the upper one.  The associated resonance velocities
!     (not momentum-per-mass) are vpar1 and vpar2.  ilim1(j) and ilim2(j)
!     are the lower and upper limits of the pitch angle index.
!
!     Also, if rnpar1 and rnpar2 have opposite signs, damping is again
!       omitted.  This can give inaccuracies for very close to
!       perpendicular propagation.  It can be mitigated by choosing
!       small wdnpar.
!..................................................................

            rnpar1=signn*wnpar(is,iray,krf)-wx*wdnpar(is,iray,krf)
            rnpar2=signn*wnpar(is,iray,krf)+wx*wdnpar(is,iray,krf)
            r1mn12=1.-rnpar1*rnpar1
            r1mn22=1.-rnpar2*rnpar2

            omn=nharm(krf)*bcnst*sbtot(is,iray,krf)/omega(krf)
            omn2=omn*omn
            rad1=omn2-r1mn12
            rad2=omn2-r1mn22
!
            if (rnpar1*rnpar2 <= 0.) then
              jminray(is,iray,krf)=jx+1
              cycle
            endif

!..................................................................
!     Ray outside of pinch point. No reson. (omega(krf) will be
!     .gt. omega_ce). Indicate skipping of the ray element by taking
!     jminray(is,iray,krf)=jx+1.
!..................................................................

            if (rad1 <= 0.0.and.rad2 <= 0.0)  then

!..................................................................
!     set flag t skip this ray element
!..................................................................

              jminray(is,iray,krf)=jx+1
              cycle
            endif

!..................................................................
!     The following case should not be possible:
!..................................................................

            if (rad1 > 0.0.and.rad2 < 0.0) call run_error('urfpack','error in the program: the '// &
              'ends of the resonance do not agree')

!..................................................................
!     Note: We let uu01 and uu02 become negative for npar**2 > 1.
!           This helps the logic go through for this case,
!           with minimum changes from the npar**2<1 case.
!..................................................................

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

!               Set rnpar1, rnpar2 .gt.1.0, for npar**2>1 case:
            if (rnpar1 > 1.) upar12=1.1
            if (rnpar2 > 1.) upar22=1.1

            jmin=luf(abs(upar21),x,jx)
            jminray(is,iray,krf)=jmin
            jmax=luf(upar22,x,jx)-1
            jmaxray(is,iray,krf)=jmax
!***  if(jmin.gt.jx.or.jmin.eq.jmax)  go to 20
!***  Try a less restricted condition, compatible with urfb0,...
            if(jmin > jx)  cycle

            if(jmin == 1)  call run_error('urfpack','no resonance region found for v_perp=0: '// &
              'the resonance is at the first momentum point')

            do j=1,jmin-1
              ilim1(j)=0
              ilim2(j)=0
            end do
            do j=jmax+1,jx
              ilim1(j)=0
              ilim2(j)=0
            end do

!..................................................................
!     Treat cases of (nharm(krf)*omega_ce/omega(krf)).le.1,
!     and .gt.1, separately
!..................................................................

            if (omn <= 1.)  then
!*bh*940227if(x(jmin).le.upar11)then
              if(x(jmin) <= upar11 .or. rad1 <= 0.0)  then
                vres1=clight/vnorm ! c*bh*940227
                ilim2(jmin)=1
              else
                vres1=clight*(1.-omn/gamma(jmin))/(rnpar1*vnorm)
                ilim2(jmin)=luf(-vres1/sx(jmin),cosmz(1,ll,lr_),iyh)
              endif
              vres2=clight*(1.-omn/gamma(jmin))/(rnpar2*vnorm)
              ilim1(jmin)=luf(-vres2/sx(jmin),cosmz(1,ll,lr_),iyh)
              ii1=ilim1(jmin)
              call urfedge(ii1,ilim2(jmin),-vres2/sx(jmin), &
                -vres1/sx(jmin),ll,lr_,jmin)
              do j=jmin+1,jmax
                if(x(j) <= upar11)  then
                  ilim2(j)=1
                  vres2=clight*(1.-omn/gamma(j))/(rnpar2*vnorm)
                  ilim1(j)=luf(-vres2/sx(j),cosmz(1,ll,lr_),iyh)
                elseif (x(j) < upar12)  then
                  vres1=clight*(1.-omn/gamma(j))/(rnpar1*vnorm)
                  vres2=clight*(1.-omn/gamma(j))/(rnpar2*vnorm)
                  ilim2(j)=luf(-vres1/sx(j),cosmz(1,ll,lr_),iyh)
                  ilim1(j)=luf(-vres2/sx(j),cosmz(1,ll,lr_),iyh)
                else
                  ilim2(j)=1
                  vres2=clight*(1.-omn/gamma(j))/(rnpar2*vnorm)
                  ilim1(j)=luf(-vres2/sx(j),cosmz(1,ll,lr_),iyh)
                endif
                ii1=ilim1(j)
                call urfedge(ii1,ilim2(j),-vres2/sx(j),-vres1/sx(j), &
                  ll,lr_,j)
              end do

            else

!...............................................................
!     nharm(krf)*omega_ce/omega(krf) .gt.1 - case:
!...............................................................

              uperpstr=sqrt(omn*omn-1.)*clight/vnorm
              if(x(jmin) <= abs(upar11))  then
!bh940227
                vres1=clight*(1.-omn/gamma(jmin))/(rnpar1*vnorm)
                ilim1(jmin)=iy
              else
                vres1=clight*(1.-omn/gamma(jmin))/(rnpar1*vnorm)
                ilim1(jmin)=luf(-vres1/sx(jmin),cosmz(1,ll,lr_),iy)
              endif
              vres2=clight*(1.-omn/gamma(jmin))/(rnpar2*vnorm)
              ilim2(jmin)=luf(-vres2/sx(jmin),cosmz(1,ll,lr_),iy)
              ii1=ilim1(jmin)
              call urfedge(ii1,ilim2(jmin),-vres1/sx(jmin), &
                -vres2/sx(jmin),ll,lr_,jmin)
              do j=jmin+1,jmax
                vres1=clight*(1.-omn/gamma(j))/(rnpar1*vnorm)
                vres2=clight*(1.-omn/gamma(j))/(rnpar2*vnorm)
                if(x(j) <= abs(upar11))  then
                  ilim1(j)=iy
                  ilim2(j)=luf(-vres2/sx(j),cosmz(1,ll,lr_),iy)
                  ii1=ilim1(j)
                  call urfedge(ii1,ilim2(j),-vres1/sx(j), &
                    -vres2/sx(j),ll,lr_,j)
                elseif (x(j) < uperpstr)  then
                  ilim2(j)=luf(-vres2/sx(j),cosmz(1,ll,lr_),iy)
                  ilim1(j)=luf(-vres1/sx(j),cosmz(1,ll,lr_),iy)
                  ii1=ilim1(j)
                  call urfedge(ii1,ilim2(j),-vres1/sx(j), &
                    -vres2/sx(j),ll,lr_,j)
                elseif(x(j) < upar12)  then
                  ilim2(j)=luf(-vres1/sx(j),cosmz(1,ll,lr_),iy)
                  ilim1(j)=luf(-vres2/sx(j),cosmz(1,ll,lr_),iy)
                  ii1=ilim1(j)
                  call urfedge(ii1,ilim2(j),-vres2/sx(j), &
                    -vres1/sx(j),ll,lr_,j)
                elseif (x(j) < upar22)  then
                  ilim2(j)=1
                  ilim1(j)=luf(-vres2/sx(j),cosmz(1,ll,lr_),iy)
                  ii1=ilim1(j)
                  call urfedge(ii1,ilim2(j),-vres2/sx(j), &
                    -vres1/sx(j),ll,lr_,j)
                endif

              end do

            endif

!..................................................................
!     End of nharm(krf) if construction:
!..................................................................

          endif

!..................................................................
!     Check for errors
!..................................................................

          do j=1,jx
            if(max(ilim1(j),ilim2(j)) > iy) call run_error('urfpack', 'the resonance region '// &
              'goes beyond the pitch angle mesh at j='//txt(j))
          end do

!..................................................................
!     Reflect about pi/2 for negative k_par
!..................................................................

          if (signn*signom < 0.) then
            do j=1,jx
              iold(j)=ilim2(j)
            end do
            do j=1,jx
              ilim2(j)=iy+1-ilim1(j)
              ilim1(j)=iy+1-iold(j)
            end do
            do j=1,jx
              iold(j)=ifct1(j)
            end do
            do j=1,jx
              ifct1(j)=ifct2(j)
              ifct2(j)=iold(j)
            end do
          endif

!..................................................................
!     Pack results in 2 byte chunks (ilowp and iupp) and
!     2 byte chunks (ifct1_ and ifct2_) to save space.
!..................................................................

          call pack16(ilowp(locatn,iray,krf),8,ilim1,jjx)
          call pack16( iupp(locatn,iray,krf),8,ilim2,jjx)
          !BH,YuP[2020-12-18] Changed pack-->pack16(which uses integer*2)
          call pack16(ifct1_(locatn,iray,krf),8,ifct1,jjx)
          call pack16(ifct2_(locatn,iray,krf),8,ifct2,jjx)

        end do ! is=1,nrayelt(iray,krf)
      end do ! iray=nray0,nray(krf)

!.......................................................................
!     end of loop over flux surfaces
!.......................................................................
    end do !  l=1,lrz
    !$omp end do nowait
    call threads_wait
    call tmr_stop(kt_urfpack)
    !$omp end parallel
    call tdnflxs(lmdpln(lrz))

    do iray=1,nray(krf)
      lrayelt(iray,krf)=nrayelt(iray,krf)
    end do

  end do     !end of loop over modes krf=1,mrfn

  if (ioutput(1) >= 1) then !YuP[2020] Useful diagnostic printout
    if (lserial) write(*,*)'URFpacked ifct1 to ifct1_; Sizes=', &
               size(ifct1),size(ifct1_)
  endif

  if (lserial) write(*,*)'urfpack:  END'
  return
end subroutine urfpack

end module urfpack_mod
