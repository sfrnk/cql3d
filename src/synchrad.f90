module synchrad_mod
  implicit none
  private
  public :: synchrad

contains

subroutine synchrad !called for each lr_ (indxlr_)
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use equil_m
  use fpcoef_m
  use urf_m
  use mpi_m
  use param_m, only: dp
  integer :: i, j
  real(dp) :: bphiob4, bsq, bthob4, coefnt, coefnt1, reffm2, sync1, sync2

!..................................................................
!     This routine computes  synchrotron radiation loss coefficients
!     for electrons.
!     syncrad="disabled","gyro","geom", or "gyrogeom".
!     The relativistic coefficients have been calculated
!     using the hueristic approach of Bernstein and Baxter.
!     (I.B. Bernstein and D.C. Baxter, Phys. Fluids 24,
!      p. 108 (1981), Appendix A (not equation given in main text).)
!     Plus
!     synchrotron radiation due to toroidal and poloidal rotation
!     (BH + Paul Parks, March 2000).
!..................................................................

!     Temporary, for writing/printing:
  real(dp) :: synca_gyro(jx),syncd_gyro(jx)
  real(dp) :: synca_geom(jx),syncd_geom(jx)

  if ((syncrad == "disabled") .or. (kelecg == 0)) return

  !synca=0.d0 !call bcast(synca,zero,iyjx*lrz) !DO NOT wipe data for all lr!
  !syncd=0.d0 !call bcast(syncd,zero,iyjx*lrz) !BUG fixed by YuP[2023-06-30]

  if (syncrad == "gyro" .or. syncrad == "gyrogeom") then

    coefnt=(2.*(charge*bnumb(kelecg))**4*bmod0(lr_)**2)/ &
      (3.*clight**5*fmass(kelecg)**3)
    do  j=1,jx
      do  i=1,iy
        synca(i,j)=coefnt*vptb(i,lr_)*sinn(i,l_)**2*xcu(j)* &
             psicu(i,lr_)*gamma(j) ! A ~gamma  (YuP: correct)
        syncd(i,j)=coefnt*vptb(i,lr_)*xsq(j)*gammi(j)* &
             sinn(i,l_)**2/coss(i,l_)* &
             (psisq(i,lr_)-sinn(i,l_)**2*psicu(i,lr_)) ! D ~1/gamma  (YuP: correct)
      enddo
    enddo

  endif !(syncrad.eq."gyro" .or. syncrad.eq."gyrogeom")

  if (syncrad == "geom" .or. syncrad == "gyrogeom") then
  !syncrad="geom" or "gyrogeom" is N/A for a mirror machine.
    synca_geom=0.d0 !call bcast(synca_geom,zero,jx) !For printout
    syncd_geom=0.d0 !call bcast(syncd_geom,zero,jx) !For printout
    coefnt1=2.*(charge*bnumb(kelecg))**2/(3.*clight**3*fmass(kelecg))
    bsq=bthr(lr_)**2+btoru(lr_)**2
    bphiob4=(btoru(lr_)**2/bsq)**2
    bthob4=(bthr(lr_)**2/bsq)**2
    reffm2=onovrp(2,lr_)*bphiob4 + pi/areacon(lr_)*bthob4

    !Curvature-B related terms
    do  j=1,jx
      do  i=1,iy
        sync1=  +coefnt1*vptb(i,lr_)* &
             xcu(j)*xsq(j)*vnorm2*gamma(j)*reffm2* &
             (1.-2.*sinn(i,l_)**2*psiba(i,lr_)+ &
             sinn(i,l_)**4*psisq(i,lr_)) ! was A ~1/gamma  (YuP: wrong)
             !YuP[2020-06-18] Corrected error in the above: Should be A ~gamma
             !See YuP_2020_Synchrotron_derivations.pdf
        synca(i,j)=synca(i,j)+sync1
        sync2=  -coefnt1*vptb(i,lr_)* &
             xcu(j)*x(j)*vnorm2*gammi(j)*reffm2* &
             sinn(i,l_)**2/coss(i,l_)* &
             (1.-2.*sinn(i,l_)**2*psiba(i,lr_)+ &
             sinn(i,l_)**4*psisq(i,lr_))
        syncd(i,j)=syncd(i,j)+sync2 ! D ~1/gamma  (YuP: correct)
        if (i == 1) then
          synca_geom(j)=synca_geom(j)+  sync1
          syncd_geom(j)=syncd_geom(j)+  sync2
        endif
      enddo !i
    enddo !j

  endif !(syncrad.eq."geom" .or. syncrad.eq."gyrogeom")

  if (ioutput(1) >= 2) then !YuP[2020] diagnostic printout
    if(syncrad == "gyro")then !YuP[2023-06-28] added if()
     !Shorter printout:
      if (lserial) write(*,'(a,i3,1p2e12.5)')' synchrad:  l_,  synca,  syncd=', &
        indxlr_, synca(iyh,jx), syncd(iyh,jx)
    endif
    if (syncrad == "geom" .or. syncrad == "gyrogeom") then
     !syncrad.eq."gyrogeom" is N/A to a mirror machine (getting NaNs)
      if (lserial) write(*,*) 'synchrad: synca_geom: ',synca_geom
      if (lserial) write(*,*) 'synchrad: syncd_geom: ',syncd_geom
    endif
  endif

  return
end subroutine synchrad

end module synchrad_mod
