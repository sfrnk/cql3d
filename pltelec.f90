module pltelec_mod
  use aminmx_mod, only: aminmx
  implicit none
  private
  public :: pltelec

contains

subroutine pltelec
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use source_m
  use work_m
  use param_m, only: dp, sp
  integer :: kmax, kmin, l
  real(dp) :: b, fmax, fmin
  save

!mnt  this routine plots electron density as a function of poloidal angl
!

  real(sp) :: RTAM1(lz),RTAM2(lz) !YuP[2021-04] lza-->lz
  real(sp) :: RPGMIN,RPGMAX
  real(sp) :: RILIN
  real(sp) :: R40=0.,R4P2=.2,R4P8=.8,R4P45=.45,R4P95=.95

  if (noplots == "enabled1") return
  call aminmx(densz(1,ngen+1,negyrg,lr_),1,lz,1,fmin,fmax,kmin,kmax)
  if (fmin == fmax) fmin=.9*fmax-1.e-20

  CALL PGPAGE
  CALL PGSVP(R4P2,R4P8,R4P45,R4P95)

  DO L=1,LZ
    RTAM1(L)=pol(L,lr_)
  ENDDO

  RPGMIN=fmin
  RPGMAX=fmax

  IF ( RPGMAX-RPGMIN <= 1.e-16 ) THEN ! YuP [02-23-2016]
    RPGMAX= RPGMIN+1.e-16
  ENDIF
  CALL PGSWIN(RTAM1(1),RTAM1(LZ),RPGMIN,RPGMAX)

  do l=1,lz
    RTAM2(L)=densz(l,ngen+1,negyrg,lr_)
  end do
  CALL PGLINE(LZ,RTAM1,RTAM2)

3002 continue

  RILIN=1.
  CALL PGMTXT(B,RILIN,R40,R40,T_)
  write(t_,611) kelec,n,timet
  RILIN=RILIN+1.
  CALL PGMTXT(B,RILIN,R40,R40,T_)
  write(t_,612) xlndnz(ngen+1,negyrg)
  RILIN=RILIN+1.
  CALL PGMTXT(B,RILIN,R40,R40,T_)
610 format("Density as a function of poloidal angle(=pi*z/zmax)")
611 format("species ",i3, " (electrons)   n= ",i5,"  time= ",1pe14.4)
612 format("density (line-integration) =",1pe16.5)
  return
end subroutine pltelec

end module pltelec_mod
