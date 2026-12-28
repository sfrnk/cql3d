! Densities, currents, powers and other diagnostics.
module diag_m
  use param_m
  implicit none

  integer, allocatable :: nch(:)

  real(dp), allocatable :: consn(:), consn0(:), currmtp(:), currmt(:), rovsloc(:), &
    sptzr(:), thb(:), twoint(:)
  real(dp) :: currt(lrza), currxj0(0:lrza), currtp(lrza), currxj(0:lrza), &
    currpar(lrza), curreq(lrza), zreshin(lrza), zreskim(lrza), rovsc(lrza), &
    rovsc_hi(lrza), curtor(lrza), curpol(lrza), ccurtor(0:lrza), ccurpol(0:lrza), &
    etll0(lrza), rovs(lrza), rovsn(lrza), xlndn0(lrza), srckotot(lrza), elecr(lrza), &
    denfl(lrza), denfl1(lrza), denfl2(lrza)

  !YuP[2021-03-17] Collected tauee,taueeh,starnue  here,
  !and made as pointers.
  !It seems the only reason why we need them
  !over full grid (lrzmax or lsmax) is because of printout in tdoutput.
  !Anyway, they are set over full grid in the CQL3D or CQLP,
  !see, e.g. starnue(lr_) or starnue(ls_)

  !..................................................................
  !     2-D ARRAYS
  !..................................................................

  !YuP[2021-03] Rearranged, to collect lrorsa arrays together
  !(those are used in both CQL3D and CQLP,
  !but with different meaning of l_ index),
  !and made them into pointers.
  !For future CQL4D development: need to "split" l_ index into two.

  integer, allocatable :: jchang(:,:)  !(ngen,lrors)
  real(dp), allocatable :: currm(:,:), energym(:,:)  !(ngen,lrors)
  real(dp) :: curr(ngena,lrza), hnis(ngena,lrza), ratio(ngena,lrza), wpar(ngena,lrza), &
    wperp(ngena,lrza), xlndn00(ngena,lrza), xlncur(ngena,lrza), xlndn(ngena,lrza), &
    xlndnr(ntotala,lrza), energyr(ntotala,lrza), currr(ngena,lrza), &
    xlndnv(ntotala,lrza), energyv(ntotala,lrza), currv_(ngena,lrza), eoe0(ngena,lrza)

  !YuP[2021-04-09] collected RE-related arrays, made them into pointers
  integer, allocatable :: jxcrit(:,:)  !(ngen,lrors)
  real(dp), allocatable :: ucrit(:,:), denra(:,:), curra(:,:), fdenra(:,:), &
    fcurra(:,:)  !(ngen,lrors)

  real(dp), allocatable :: entrintr(:,:)  !!!(ngen,-1:15)  ![2023-01] was entrintr(ngena,-1:15)
  real(dp) :: resist, resistn, vparl, vpovth
  real(dp), allocatable :: consnp(:,:), ptime(:,:), sptzrp(:,:), pefld(:,:), &
    rovsp(:,:), restp(:,:), restnp(:,:), vflux(:,:,:), densz(:,:,:,:), pcurr(:,:,:), &
    pcurrm(:,:,:), pdens(:,:,:), pdenm(:,:,:), pengy(:,:,:), pengym(:,:,:), &
    pdenra(:,:), pcurra(:,:), pfdenra(:,:), pfcurra(:,:), pucrit(:,:), peoe0(:,:), &
    psrc(:,:), peoed(:,:), currv(:,:,:), currvs(:,:)

  real(dp), allocatable :: pentr(:,:,:,:)  !!!(nonch,ngen,-1:15,lrors)

  real(dp), allocatable :: constp(:,:)  !!!(nonch,lrors)

  real(dp), allocatable :: sigmtt(:,:), sigftt(:,:)  !!!(nonch,4)
  real(dp), allocatable :: entr(:,:,:)  !!!(ngen,-1:15,lrors)

  !****************************************************************
  !     BEGIN arrays for 3-d (td..) driver.
  !****************************************************************

  !..................................................................
  !     scalars used in CQL3D
  !..................................................................

  real(dp) :: li, currtza, currtpza, conserv, fom, fomp, fompla, fomtot, flxout
  !     smooth_ is used in subroutine frsmooth
  real(dp) :: eden, edenlavg, etemp, ethtemp, edntmp, pden, pdntmp, psynct
  real(dp) :: smooth_, totcurza, total, total0, totcurtt

  !..................................................................
  !     all arrays used only in CQL3D
  !..................................................................

  real(dp) :: jparb(lrza), jparbt(lrza), jparbp(lrza)

  !YuP[2021-03] Rearranged, to collect lrorsa arrays together
  !(those are used in both CQL3D and CQLP,
  !but with different meaning of l_ index)
  !and converted to pointers.
  !For future CQL4D development: need to "split" l_ index into two.
  integer, allocatable :: iytr(:)  !(lrors)
  real(dp), allocatable :: currmtz(:), currmtpz(:), vfluxz(:)  !(lrors)
  real(dp) :: currz(ngena,lrza), currtpz(lrza), currtz(lrza), currza(ngena), &
    currtzi(0:lrza), currtpzi(0:lrza), totcurzi(0:lrza), totcurz(lrza), &
    gkpwrz(ngena,lrza), rfpwrz(ngena,lrza), psyncz(lrza), pegyz(ngena,lrza), &
    pplossz(ngena,lrza), wparzt(ngena), wperpzt(ngena), pegyt(ngena), pplosst(ngena), &
    rfpwrt(ngena), gkpwrt(ngena), energyt(ntotala), bscurma(2,2), bscurm(0:lrza,2,2), &
    bscurmi(0:lrza,2,2)

  real(dp) :: bscurm_n(lrza), reden_n(lrza), energy_n(lrza)  !YuP[2019-12-18]
  real(dp) :: curra_n(lrza)  !YuP[2020-10-31]  !YuP[2019-12-18] for save/restore,

  !when making iterations involving jbs current.
  real(dp) :: currpar_starnue(lrza), sig_starnue(lrza)  !YuP[2019-12-19]
  real(dp) :: currpar_starnue0(lrza), sig_starnue0(lrza)  !YuP[2019-12-19]
  real(dp) :: currpar_starnue_n(lrza), sig_starnue_n(lrza)  !YuP[2019-12-19]
  real(dp) :: currpar_starnue0_n(lrza), sig_starnue0_n(lrza)  !YuP[2019-12-19]

  real(dp) :: sorpwtza
end module diag_m
