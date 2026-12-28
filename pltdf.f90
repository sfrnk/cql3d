module pltdf_mod
  use pltcont_mod, only: pltcont
  implicit none
  private
  public :: pltdf

contains

subroutine pltdf
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use plot_m
  use work_m
  use param_m, only: sp
  integer :: i, icend, itype, j, jc, jcs, k

!..................................................................
!     if (pltd.eq."enabled" or pltd.eq."color") then
!     subroutine pltdf contour plots the distribution function, f
!     if (pltd.eq."df"  or "df_color") then
!     subroutine pltdf also plots the difference between f
!     at the current time and f at the previous time
!     step.
!..................................................................

  real(sp) :: RILIN
  real(sp) :: R40=0.,R4MP2=-0.2

  if (noplots == "enabled1") return

  if (pltd == "disabled") return

  do k=1,ngen

    ! This part is plotted for any pltd.ne.'disabled'

    call dcopy(iyjx2,f(0,0,k,l_),1,temp1(0,0),1)
    write(t_,550) k
550 format(1x,"Species ",i2," Distribution Function Contour Plot")
    CALL PGPAGE
    itype=1 ! means: plots are made for distr.func f
    call pltcont(k,1,t_,itype) !for f()  pltcase=1 means log10 scale
    write(t_,560)
560 format("Contour values:")
    RILIN=10.
    CALL PGMTXT('B',RILIN,R4MP2,R40,t_)

    do jcs=1,ncont,4
      write(t_,570) (tempcntr(jc),jc=jcs,min(jcs+3,ncont))
      if ((ncont/4)*4 /= ncont .and. ncont-jcs <= 2) then
        icend=4 * 16 + 1
        t_(icend:icend)="$"
      endif
      RILIN=RILIN+1.
      CALL PGMTXT('B',RILIN,R4MP2,R40,t_)
    end do

    if (n == 0) cycle

    ! Additionally, plot f(n+1)-f(n)
    if (pltd == "df" .or. pltd == "df_color")then

      do i=1,iy_(l_)  !YuP[2021-03-11] iy-->iy_(l_)
        do j=1,jx
          temp1(i,j)=f(i,j,k,l_)-f_(i,j,k,l_)
        end do
      end do
      write(t_,530) k,n
530   format(1x, &
        "Contours of df/dt for species",i2,1x,"during timestep",i5)
      CALL PGPAGE
      itype=2 ! means: plots are made for df
      call pltcont(k,1,t_,itype) ! for df
      RILIN=10.
      write(t_,560)
      CALL PGMTXT('B',RILIN,R4MP2,R40,t_)

      do jcs=1,ncont,4
        write(t_,570) (tempcntr(jc),jc=jcs,min(jcs+3,ncont))
        if ((ncont/4)*4 /= ncont .and. ncont-jcs <= 2) then
          icend=4 * 16 + 1
          t_(icend:icend)="$"
        endif
        RILIN=RILIN+1.
        CALL PGMTXT('B',RILIN,R4MP2,R40,t_)
      end do

    endif !  pltd.eq."df" .or. pltd.eq."df_color"

  end do ! k

570 format(4(1pe16.6))

  return
end subroutine pltdf

end module pltdf_mod
