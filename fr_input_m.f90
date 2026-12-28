! Input variables and namelist of the NBI routines. frinitl sets the defaults.
module fr_input_m
  use param_m
  implicit none

  integer :: nprim, nimp

  character(8) :: ashape(nap,kb), bshape(kb)
  real(dp) :: anglev(kb), angleh(kb), aheigh(nap,kb), awidth(nap,kb), bcur(kb), &
    alen(nap,kb), bleni(kb), blenp(kb), bhofset(kb), bvofset(kb), bptor(kb), &
    bheigh(kb), bwidth(kb), bhfoc(kb), bvfoc(kb), bhdiv(kb), bvdiv(kb), beamon, btime, &
    ebkev(kb), fbcur(ke,kb), ds_tk, fe_tk, ranseed, relnub, sfrac1(kb), rpivot(kb), &
    zpivot(kb), timbplt(5)
  integer :: naptr, mf, nbeams, npart, npskip, ne_tk, nsourc
  real(dp) :: fionx, hdepsmth
  real(dp) :: psicutoff  ! Remove NBI source at psi outside of psicutoff

  !................................................................

  character(8) :: frplt, frmod, fr_gyro, beamplse, multiply
  character(8) :: src_nbi_e  ![2022-06-30] Add source to e_general matching NBI sources

  !(Not ready)

  integer :: ibcur, ibcx, iborb, ibslow, inubpat, npat(2), itrapfi  !     ONETWO DIVERGENCE
  real(dp) :: smooth, bmsprd
  integer :: nfrplt
  integer :: multiplyn
  real(dp) :: beampon, beampoff  ![2022-06-30] Add source to e_general matching NBI sources

  !(Not ready)

  !................................................................

  integer :: iexcit, ilorent, mstate, kdene, kdeni, kdenz, ksvi, ksvz, ksve, krad, &
    ngh, ngl, izstrp(kimp)

  !................................................................

  real(dp) :: xdebug(20)
  integer :: nouthx

  !................................................................

  !.......................................................................

  character(8) :: read_birth_pts
  character(128) :: birth_pts_files(24)
  integer :: nbirth_pts_files, nbirth_pts

  !.......................................................................

  character(8) :: nameb

  ! In the namelist, but not used:
  real(dp) :: a1rf, a2rf, wrfe, wrfi, rfzone, betalm
  integer :: nbinject, nrfzon, ichmod, iyoka, ishot, itime

  !***********************************************************************
  !     Namelist variables for the NFREYA fr.... routines
  !***********************************************************************
  !................................................................
  !     Freya namelist variables.   It is not safe to put these
  !     into the main cql3d namelists in input_m.f90, as there could
  !     be duplication of variable names.
  !................................................................
  namelist/frsetup/ timbplt,beamon,btime,nameb,relnub &
    ,anglev,angleh,ashape,aheigh,awidth,bcur,bptor,blenp,bshape &
    ,bleni,bheigh,bwidth,bhfoc,bvfoc,bhdiv,bvdiv,ebkev,fbcur,nbeams &
    ,naptr,alen,bvofset,bhofset,nsourc,sfrac1,mf,npart,npskip &
    ,rpivot,zpivot,ranseed,fionx,nbinject &
    ,xdebug &
    ,a1rf,a2rf,wrfe,wrfi,nrfzon,rfzone,ichmod,betalm &
    ,beamplse,beampon,beampoff &
   !     ONETWO DIVERGENCE
    ,nimp,nprim,frmod,fr_gyro,smooth,multiply,multiplyn,bmsprd &
    ,frplt,nfrplt,inubpat,npat &
    ,ibcur,ibcx,ibslow,iborb,iyoka,ishot,itime &
    ,itrapfi &
    ,iexcit,ilorent,mstate,izstrp,kdene &
    ,kdeni,kdenz,ksvi,ksvz,ksve,krad,ngh,ngl,nouthx &
    ,hdepsmth &
    ,birth_pts_files,nbirth_pts_files,nbirth_pts,read_birth_pts &
    ,ne_tk,ds_tk,fe_tk &
   !     Remove NBI source at psi outside of psicutoff:
    ,psicutoff &
    ,src_nbi_e ![2022-06-30] Add source to e_general matching NBI sources
end module fr_input_m
