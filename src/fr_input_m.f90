! Input variables and namelist of the NBI routines. frinitl sets the defaults.
module fr_input_m
  use param_m
  implicit none

  integer :: nprim, nimp

  character(8) :: ashape(nap,kb), bshape(kb)
  real(dp) :: anglev(kb), angleh(kb), aheigh(nap,kb), awidth(nap,kb), bcur(kb), &
    alen(nap,kb), bleni(kb), blenp(kb), bhofset(kb), bvofset(kb), bptor(kb), &
    bheigh(kb), bwidth(kb), bhfoc(kb), bvfoc(kb), bhdiv(kb), bvdiv(kb), &
    ebkev(kb), fbcur(ke,kb), ds_tk, fe_tk, ranseed, sfrac1(kb), rpivot(kb), &
    zpivot(kb)
  integer :: naptr, nbeams, npart, npskip, ne_tk, nsourc
  real(dp) :: psicutoff  ! Remove NBI source at psi outside of psicutoff

  !................................................................

  character(8) :: frplt, frmod, fr_gyro, beamplse, multiply

  integer :: iborb, inubpat, npat(2) !     ONETWO DIVERGENCE
  real(dp) :: smooth, bmsprd
  integer :: nfrplt
  integer :: multiplyn
  real(dp) :: beampon, beampoff

  !................................................................

  integer :: iexcit

  !................................................................


  !.......................................................................

  character(8) :: read_birth_pts
  character(128) :: birth_pts_files(24)
  integer :: nbirth_pts_files, nbirth_pts

  !***********************************************************************
  !     Namelist variables for the NFREYA fr.... routines
  !***********************************************************************
  !................................................................
  !     Freya namelist variables.   It is not safe to put these
  !     into the main cql3d namelists in input_m.f90, as there could
  !     be duplication of variable names.
  !................................................................
  namelist/frsetup/ &
    anglev,angleh,ashape,aheigh,awidth,bcur,bptor,blenp,bshape, &
    bleni,bheigh,bwidth,bhfoc,bvfoc,bhdiv,bvdiv,ebkev,fbcur,nbeams, &
    naptr,alen,bvofset,bhofset,nsourc,sfrac1,npart,npskip, &
    rpivot,zpivot,ranseed, &
    beamplse,beampon,beampoff, &
   !     ONETWO DIVERGENCE
    nimp,nprim,frmod,fr_gyro,smooth,multiply,multiplyn,bmsprd, &
    frplt,nfrplt,inubpat,npat, &
    iborb,iexcit, &
    birth_pts_files,nbirth_pts_files,nbirth_pts,read_birth_pts, &
    ne_tk,ds_tk,fe_tk, &
   !     Remove NBI source at psi outside of psicutoff:
    psicutoff
end module fr_input_m
