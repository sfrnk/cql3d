! Equilibrium, flux surfaces and geometry (eq* routines, micxiniz).
module equil_m
  use param_m
  implicit none

  real(dp) :: bmod0(lrza), btor0(lrza), bthr(lrza), btoru(lrza), bthr0(lrza), &
    eps(lrza)
  integer :: lorbit(lrza)  !YuP[2022-02-11] changed lmdpln size to lrorsa
  real(dp) :: psimx(lrza), pibzmax(lrza), psidz(lrza), qsafety(lrza), r0geom(lrza), &
    r0drdz(0:lrza), rgeom(lrza), zgeom(lrza), zmaxpsi(0:lrza), zmaxi(0:lrza), &
    zmaxpsii(0:lrza), vphipl(lrza)

  real(dp) :: alm(0:mbeta,lrza), betta(0:mbeta,lrza), symm, eratio, eovsz, eovedd, fc, &
    r0geomp, rgeomp, zgeomp, rgeom1, rgeom2, psir, xconn, zstar
  real(dp) :: zmax(0:lrza)  ! length of the field line, from the midplane to the end of the z mesh
  real(dp), allocatable :: solrz(:,:), solzz(:,:)
  real(dp), allocatable :: bpolz(:,:), btorz(:,:)  ! Equil.field at pol.angle grid (lz)  ! (lz,lrzmax)

  ! YuP: [added Apr/2014] area and volume of a cell associated with each
  !                     (R,Z) point on flux surface, (R,Z)==(solrz,solzz)

  real(dp), allocatable :: thtab(:,:), bbpsi(:,:), es(:,:), bpsi(:,:), d2bpsi(:,:), &
    d2solrz(:,:), d2solzz(:,:), d2bpolz(:,:), d2btorz(:,:), d2thtpol(:,:), d2es(:,:), &
    thtpol(:,:), waa(:,:,:), wbb(:,:,:)
  real(dp) :: toteqd, cursign
  real(dp) :: bsign=1.  ! sign of Btor in the eqdsk file (equilib) or of eq_miller_btor

  ! rz, rrz: radius in cm of the surfaces and of the points between them, from the toroidal
  ! flux for any radcoord; rzmax at the edge. ryam: rrz normalized like rya (radcoord).
  real(dp) :: ryam(0:lrza), rzmax
  real(dp) :: rrz(0:lrza), drp5(0:lrza), dpsi(0:lrza), dpsidrho(lrza), h_r(0:lrza), &
    area(0:lrza), equilpsp(0:lrza), equilpsi(0:lrza), areamid(0:lrza), volmid(0:lrza), &
    psivalm(lrza), rpconz(lrza), rmconz(lrza), rpmconz(0:lrza), bpolsqaz(0:lrza), &
    aspin(lrza), trapfrac(lrza), bmdplne(lrza), d2bmdpl(lrza), dvol(lrza), &
    darea(lrza), rz(0:lrza), vol(0:lrza), onovrpz(lrza,2)

  !******************************************************************
  !     BEGIN arrays for EQUILIBRIUM MODEL (eq..) (NON-CIRCULAR CROSS
  !     SECTIONS).
  !******************************************************************

  real(dp) :: areacon(lrza), bmidplne(lrza), bpolsqa(lrza), eqdells(lrza), &
    epsicon(lrza), erhocon(lrza), fpsi(lrza), flxavgd(lrza), psiovr(lrza), &
    psiavg(2,lrza), onovrp(2,lrza), onovpsir3(lrza), rpcon(lrza), rmcon(lrza), &
    zpcon(lrza), zmcon(lrza), volcon(lrza), fppsi(lrza), pppsi(lrza), es_bmax(lrza), &
    bpsi_max(lrza), bpsi_min(lrza), z_bmax(lrza), bpsi_z_bmax(lrza), dlpgpsii(lrza), &
    dlpsii(lrza)
  integer :: lbpsi_max(lrza), lbpsi_min(lrza), lz_bmax(lrza)

  integer :: nnz, nnr

  character(8) :: eqorb, eqcall

  real(dp) :: bpolsqlm, psimag, psilim, rmaxcon, rmincon, rhomax, zmag, zmaxcon, &
    zmincon, zshift
  integer :: imag, jmag, nmag, nrc, nzc, nfp, nnv, iupdn

  integer :: ibd(4)
  real(dp) :: eqpsi(nconteqa), eqvol(nconteqa), eqfopsi(nconteqa), q_(nconteqa), &
    eqrho(nconteqa), d2eqrho(nconteqa), eqrz(nconteqa), eqarea(nconteqa), eqrpcon(nconteqa), &
    eqrmcon(nconteqa), eqzpcon(nconteqa), eqzmcon(nconteqa), d2fpsiar(nnra), ez(nnza), &
    dummyaz(nnza), fpsiar(nnra), ffpar(nnra), d2ffpar(nnra), qar(nnra), d2qar(nnra), &
    prar(nnra), d2prar(nnra), ppar(nnra), d2ppar(nnra), psiar(nnra), er(nnra), &
    dummyar(nnra), wkepsi(nrz3p1a)

  real(dp) :: epsi(nnra,nnza), epsirr(nnra,nnza), epsizz(nnra,nnza), &
    epsirz(nnra,nnza), dummypsi(nnra,nnza), eqovrp(nconteqa,2)

  integer :: lorbit_, lbpsi_max_, lbpsi_min_
  real(dp) :: rmcon_, rpcon_, zmcon_, zpcon_, bthr_, btoru_, eqdells_, fpsi_, fppsi_, &
    zmax_, btor0_, bthr0_, es_bmax_, bpsi_max_, bpsi_min_, bmidplne_

  !YuP[2021-04] collected arrays related to field line tracing:
  real(dp), allocatable :: solr_(:), solz_(:), es_(:), eqbpol_(:), bpsi_(:)
  real(dp), allocatable :: thtpol_(:), eqdell_(:), tlorb1(:), tlorb2(:)  ! (lfield)
  real(dp), allocatable :: work(:)  !(was tlfld1a, now 3*lfield+1)  !used in micxiniz, eqorbit, as input in coeff1()

  !Careful - there are other 'work' arrays defined locally in other subroutines

  !..................................................................
  !     Allocatable arrays allocated in subroutine eqalloc
  !..................................................................

  real(dp), allocatable :: drpmconz(:), eqdell(:,:), eqbpol(:,:), solr(:,:), solz(:,:)

  !------------------
  !BH,YuP[2021-01-21] added a time-dependent variable
  !to save data from data files.
  real(dp), allocatable :: dens_imp_t(:,:,:)  !(0:nstates,1:njene,1:nbctime)

  !Only needed when read_data='nimrod'.
  !Note that dens_imp_t() is not a namelist var, it is just a storage
  !for density of ionization states at time slices.
  !--------------------------------------------------------------------

  !.......................................................................
  !     Arrays for finite orbit width (FOW) calculations
  !.......................................................................

  real(dp) :: psi_lim, psi_mag, r_axis, z_axis  ![cgs]

  real(dp), allocatable :: rcontr(:), zcontr(:), rlimiter(:), zlimiter(:)
  integer :: ncontr, nlimiter  !-> Last closed flux surface  !-> Limiter surface [cm]

  ! Setup by call equilib()

  real(dp) :: ermin, ermax, ezmin, ezmax  ! Limits of equilibrium
  !$omp threadprivate(zstar)
end module equil_m
