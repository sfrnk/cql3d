module pltdnz_mod
  use aminmx_mod, only: aminmx
  use pltelec_mod, only: pltelec
  implicit none
  private
  public :: pltdnz

contains

subroutine pltdnz
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use work_m
  use param_m, only: dp, sp
  integer :: k, kmax, kmin, l, ny
  real(dp) :: fmax, fmin, fu, xu, xv

!     plot the density as a function of poloidal angle for a given
!     set of energy ranges.
!

  real(sp) :: RTAM1(lz),RTAM2(lz) !YuP[2021-04] lza-->lz
  real(sp) :: RPGMIN,RPGMAX
  real(sp) :: RILIN,PGCOORD

  real(sp) :: R40=0.,R4P2=.2,R4P8=.8,R4P45=.45,R4P95=.95

  CALL PGSAVE

!
  if (noplots == "enabled1") return
  if (pltdn == "disabled") return
  do k=1,ngen
    fu=.99999
    do ny=1,negyrg
      call aminmx(densz(1,k,ny,lr_),1,lz,1,fmin,fmax,kmin,kmax)
      fmax=fmax+em90
      tam1(ny)=fmax
      tam2(ny)=fmin
      if (fmin/fmax < fu) fu=fmin/fmax
    end do

    CALL PGPAGE
    CALL PGSVP(R4P2,R4P8,R4P45,R4P95)

    DO L=1,LZ
      RTAM1(L)=pol(l,lr_)
    ENDDO
    RPGMIN=fu
    RPGMAX=1.

    CALL PGSWIN(RTAM1(1),RTAM1(LZ),RPGMIN,RPGMAX)
    CALL PGBOX('BCNST',R40,0,'BCNST',R40,0)

    xu=negyrg
    do ny=1,negyrg
      if (jegy(ny,1,k,lr_) == 0 .or. eegy(ny,2,k,lr_) < 1.e-15) &
        cycle
      xv=ny-1
      do l=1,lz
        tz1(l)=densz(l,k,ny,lr_)/tam1(ny)
      end do

      DO L=1,LZ
        RTAM2(L)=tz1(l)
      ENDDO
      CALL PGSLS(MOD(NY,5))
      CALL PGLINE(LZ,RTAM1,RTAM2)

    end do
    CALL PGLAB('Poloidal angle (radians)','Normalized density', &
         'Density as a function of poloidal angle(=pi*z/zmax) ')

    PGCOORD=-.15
    write(T_,611)
611 FORMAT("(curves are normalized to a maximum of 1.)")
    RILIN=5.
    CALL PGMTXT('B',RILIN,PGCOORD,R40,T_)
    write(T_,6111)
6111 FORMAT( &
      "(Line order: full,dashed,dot-dash,dotted,dash-dot-dot-dot)")
    RILIN=RILIN+1.
    CALL PGMTXT('B',RILIN,PGCOORD,R40,T_)
    write(t_,612) k,rovera(lr_),n,timet
612 FORMAT( &
      "species",i2,"  r/a=",1pe8.2,"  n=",i5,"  time= ",1pe11.4)
    RILIN=RILIN+2.
    CALL PGMTXT('B',RILIN,PGCOORD,R40,T_)

    RILIN=RILIN+1.
    do ny=1,negyrg
      RILIN=RILIN+1.
      write(t_,3003) eegy(ny,1,k,lr_),eegy(ny,2,k,lr_)
      CALL PGMTXT('B',RILIN,PGCOORD,R40,T_)
      RILIN=RILIN+1.
      write(t_,3004) tam1(ny)
      CALL PGMTXT('B',RILIN,PGCOORD,R40,T_)
    end do

3003 format("lower egy =",1pe10.2," kev;  upper egy =",1pe10.2,"kev")
3004 format("maximum density on this curve  =",1pe16.5,"/cm**3")

    if (k == ngen.and.kelecg == 0.and.locquas == "enabled$") &
      call pltelec

  end do

  CALL PGUNSA

  return
end subroutine pltdnz

end module pltdnz_mod
