module ntdstore_mod
  use restvty_mod, only: restvty
  implicit none
  private
  public :: ntdstore

contains

subroutine ntdstore
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use equil_m
  use plot_m
  use solver_m
  integer :: is, k
  save
!

  if (n /= nchec*(n/nchec)) return
  if (nch(l_) == nonch) nch(l_) =0
  call restvty
  nch(l_)=nch(l_)+1
  if (n == 0) nch(l_)=1
  ptime(nch(l_),l_)=timet
  do k=1,ngen
    if (cqlpmod /= "enabled") then
      pdens(nch(l_),k,l_)=xlndn(k,lr_)/zmaxpsi(lr_) ! <n>_FSA ZOW only

      pdenm(nch(l_),k,l_)=reden(k,lr_)   !  n_midplane
      pengy(nch(l_),k,l_)=energy(k,lr_)   ! <energy>_FSA
      pengym(nch(l_),k,l_)=energym(k,lr_) ! energy at midplane
      if (efswtchn == "neo_hh".and.k == kelecg) then
        pcurr(nch(l_),k,l_)=currpar(lr_)
      else
        pcurr(nch(l_),k,l_)=curr(k,lr_)/3.e9 !A/cm2, <jpar>_FSA
      endif
      pcurrm(nch(l_),k,l_)=currm(k,lr_)/3.e9 !A/cm2, jpar at midplane
      pefld(nch(l_),l_)=elecfld(lr_)
    else ! (cqlpmod.eq."enabled")
      pdens(nch(l_),k,l_)=denpar(k,ls_)
      pengy(nch(l_),k,l_)=enrgypa(k,ls_)
      pcurr(nch(l_),k,l_)=currm(k,l_)/3.e9
      pefld(nch(l_),l_)=elecfld(lr_)
    endif
    do is=-1,15
      pentr(nch(l_),k,is,l_)=entr(k,is,l_)
    end do
  end do

  if (cqlpmod /= "enabled") then !YuP: Could be extended to CQLP?
    k=1
    pdenra(nch(l_),l_)=denra(k,l_)   !YuP[2021-04] (k,lr_) --> (k,l_)
    pcurra(nch(l_),l_)=curra(k,l_)/3.e9 !YuP[2021-04] (k,lr_) --> (k,l_)
    pfdenra(nch(l_),l_)=fdenra(k,l_) !YuP[2021-04] (k,lr_) --> (k,l_)
    pfcurra(nch(l_),l_)=fcurra(k,l_) !YuP[2021-04] (k,lr_) --> (k,l_)
    pucrit(nch(l_),l_)=ucrit(k,l_)   !YuP[2021-04] (k,lr_) --> (k,l_)
    peoe0(nch(l_),l_)=eoe0(k,lr_)
    psrc(nch(l_),l_)=srckotot(lr_)
    peoed(nch(l_),l_)=elecfld(lr_)/elecr(lr_)
  endif

  consnp(nch(l_),l_)=consn(l_)
  constp(nch(l_),l_)=conserv
60 continue
  if (kelecg == 0) go to 70
  if (n < nonel .or. n > noffel) go to 70
  if (l_ == lmdpln_) then
    restp(nch(l_),lr_)=resist
    restnp(nch(l_),lr_)=resistn
    sptzrp(nch(l_),l_)=sptzr(l_) !For CQLP, it means at midplane only (l_=1)
    if (cqlpmod /= "enabled") rovsp(nch(l_),lr_)=rovs(lr_)
  endif
  vpov(nch(l_),l_)=vpovth !YuP[2021-04]Should be func of l_. Not used anyway
  if (cqlpmod == "enabled") rovsp(nch(l_),l_)=rovsloc(l_)
  !YuP[2021-03-02] Changed rovsp(nch(l_),ls_) --> rovsp(nch(l_),l_)
  ! Note: rovsp(nonch,lrors) so it is set over FPE grid; why ls_ ?
  !YuP/suggestion: For CQLP, set sptzrp(nch(l_),l_)=sptzr(l_)
  ! for each given l_ along fld line. It could be a function of l_
  ! if temppar is a function of l_, for example.
70 continue

  return
end subroutine ntdstore

end module ntdstore_mod
