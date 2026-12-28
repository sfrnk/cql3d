! Work arrays, without meaning outside of the routine that uses them.
module work_m
  use param_m
  implicit none

  !YuP[2021-04-14] Remaining arrays related to lz are pointers now:
  real(dp), allocatable :: den_of_s(:), den_of_s1(:), den_of_s2(:)
  real(dp), allocatable :: tz1(:), tz2(:)  !(lz)

  !YuP[2023-01-03] Made it a pointer.
  !Previously - static array, it was causing floating-point exception
  !and other issues.

  !..................................................................
  !     Next follow variables and arrays not dimensioned by lrza.
  !..................................................................

  !..................................................................
  !     SCALARS.....
  !..................................................................

  character(512) :: t_
  integer :: impadi

  !YuP[2022-05-31]

  integer :: ipad1, nccoef, ncentr, navnc, ipad2

  !..................................................................
  !     VECTORS.....
  !..................................................................

  character(8) :: text(4)

  integer :: ipad3, i1p(2), itab(3), ipad4, imsh(20)
  real(dp) :: tab(3), frbuf(1024), ws2d(2500)
  real(dp), allocatable :: sg(:), sgx(:), sgxx(:), sh(:), shx(:), shxx(:), shxxx(:), &
    tam1(:), tam2(:), tam3(:), tam4(:), tam5(:), tam6(:), tam7(:), tam8(:), tam9(:), &
    tam10(:), tam11(:), tam12(:), tam13(:), tam14(:), tam15(:), tam16(:), tam17(:), &
    tam18(:), tam19(:), tam20(:), tam21(:), tam22(:), tam23(:), tam24(:), tam25(:), &
    tam26(:), tam27(:), tam28(:), tam29(:), tam30(:), temc1(:), temc2(:), temc3(:), &
    temc4(:), fll(:), rheads(:), dfvlle(:), dfvlli(:)
  integer, allocatable :: itemc1(:), itemc2(:)
  real(dp), allocatable :: fl(:,:)  ![2022-03-19] Added 2nd dim: 1:lrors
  real(dp), allocatable :: fl1(:), fl2(:), xm(:,:), dbb(:,:), dd(:,:), de(:,:), &
    df(:,:), dff(:,:), cah(:,:), cthta(:,:), gon(:,:), so(:,:), tal(:,:), tbl(:,:), &
    tfl(:,:), pleg(:,:), feta(:,:), fetb(:,:), wflux(:,:,:)

  !     NB:  rhs set up here for full 3d set of eqns (BH070525)
  real(dp), allocatable :: rhs(:), sovt(:,:,:,:), tamt1(:,:,:,:), tamt2(:,:,:,:), &
    da(:,:), db(:,:), dc(:,:), ca(:,:), cb(:,:), cc(:,:), cd(:,:), ce(:,:), cf(:,:)
  integer, allocatable :: item1(:), item2(:), item3(:), item4(:), item5(:), item6(:)

  real(dp), allocatable :: tem1(:), tem2(:), tem3(:), tem4(:), tem5(:), tem6(:)

  real(dp), allocatable :: egg(:,:), fgg(:,:)

  real(dp), allocatable :: xhead(:,:), xtail(:,:), ytail(:,:), yhead(:,:)

  real(dp), allocatable :: fpn(:,:)

  real(dp), allocatable :: temp1(:,:), temp2(:,:), temp3(:,:), temp4(:,:), temp5(:,:), &
    temp6(:,:)

  real(dp), allocatable :: xllji(:,:), xppji(:,:)
  real(dp) :: tr(0:lrza), tr1(0:lrza), tr2(0:lrza), tr3(0:lrza), tr4(0:lrza), &
    tr5(0:lrza)

  ! Each thread has its own copy of what the loops over the flux surfaces use.
  ! They are allocated by workalloc. (To see what else threads would share:
  ! audit/shared_writes.py.)
  !$omp threadprivate(tam1, tam2, tam3, tam4, tam5, tam6, tam7, tam8, tam9, tam10, &
  !$omp&  tam11, tam12, tam13, tam14, tam15, tam16, tam17, tam18, tam19, tam20, tam30, &
  !$omp&  sg, sgx, sgxx, sh, shx, shxx, shxxx, temc1, temc2, temc3, temc4, den_of_s, &
  !$omp&  den_of_s1, fl1, fl2, cah, cthta, egg, fgg, da, db, dc, dbb, dd, de, df, dff, &
  !$omp&  gon, so, temp1, temp2, temp3, temp4, temp5, temp6, tamt1, tamt2, tem1, tem2, &
  !$omp&  rhs, feta, fetb, navnc, nccoef, ncentr)
end module work_m
