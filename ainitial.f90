

subroutine ainitial
  implicit integer (i-n), real*8 (a-h,o-z)
  save

!............................................................
!     initializes the driver.
!............................................................

  include 'param.h'
  include 'comm.h'
  include 'timers.h'
  include 'name.h'
!MPIINSERT_INCLUDE
!.......................................................................

  if (n > 0) return

!...........................................................
!     call a routine which calculates mesh integration
!     coefficients
! YuP[Sept-2014] moved this part outside of ainitial:
! needed for proper work of FOW-logic.
! See notes in tdinitl, after if(fow.ne.'disabled')...
!...........................................................

!.....................................................................
!     call orbit bounce time routine.  Also orbit shift calc.
! YuP[Sept-2014] moved this part outside of ainitial:
! needed for proper work of FOW-logic.
! See notes in tdinitl, after if(fow.ne.'disabled')...
!.....................................................................

!.....................................................................
!     bounce average various geometrical quantities..
!.....................................................................

  if (l_ == lmdpln_) call bavgmax
!     In CQL3D case, lmdpln_=radial_index (which is l_ in this case),
!     so this condition is met at every l_;
!     In CQLP, lmdpln_=1, while l_ is index along field line,
!     so the above condition is only met at l_=1.

!.......................................................................
!     Redefine vptb=1.0 if CQLP
!.......................................................................

  if (cqlpmod == "enabled" .and. l_ == lmdpln_) call wpvptb
!     In CQLP, lmdpln_=1

!..............................................................
!     Evaluate an additional integration coefficient.
!..............................................................

  if (l_ == lmdpln_) call micxinim

!...........................................................
!     call routine which initializes distribution functions.
!...........................................................

  call finit

!.....................................................................
!     compute the orbit loss krook operator and the toroidal
!     loss operator
!.....................................................................
!yup [07-14-2014] Moved losscone in front of diaggnde, so that
!                 gone() array is available in diaggnde, at n=0.
  if (l_ == lmdpln_) then
    call losscone
  endif

!...........................................................
!     call routine to calculate energies and densities.
!...........................................................

  call diaggnde

!.....................................................................
!     Call plasma resistivity diagnostic...
!.....................................................................

  call efield
  call restvty

!...........................................................
!     call driver routine which initializes analytic sources.
!...........................................................

  call tmr_start(kt_source)
  if (l_ == lmdpln_) call sourcee !before[2022-02-11]
  call tmr_stop(kt_source)
!     The owner of the surface has computed the source
  if (nso > 0) call own_diag(l_,l_)
!     In CQL3D case, lmdpln_=radial_index (which is l_ in this case),
!     so the above condition is met at every l_;
!     In CQLP, lmdpln_=1, while l_ is index along field line,
!     so the above condition was only met at l_=1.
  !For CQLP, now the source is set at every l_ (field line point):
  !call sourcee !YuP[2022-02-11] For every l_, even in CQLP case
  !The above does not work, so in case of CQLP, set source at l_=1 only.

!.......................................................................
!     Call RF module if this is a 2-D calculation and if the RF
!     module is appended.
!.......................................................................

  if (lrzmax == 1 .or.(cqlpmod == "enabled".and.l_ == lmdpln_)) then
    if (nrf >= 1) then
      if (vlfmod == "enabled") then
        call vlf("setup")
      elseif (vlhmod == "enabled") then
        call vlh("setup")
      else
        do ku=1,ngen
          if (lown_) call diagentr(3,ku)
        end do
      endif
    endif
  endif

  if (lrzmax > 1 .and. nrf >= 1 .and. vlhmod == "enabled") &
       call vlh("setup")

  if (lrzmax > 1 .and. nrf >= 1 .and. vlfmod == "enabled") &
       call vlf("setup") ! Added YuP[03-2016] Calling vlf for lrz>1

!.....................................................................
!     Call conservation diagnostic routine..
!.....................................................................

  call diag

!.....................................................................
!     Call time plot storage routine...
!.....................................................................

  call ntdstore

!.....................................................................
!     Call plotting routine...
!.....................................................................

  call tmr_start(kt_plots)
  call pltmain
  call tmr_stop(kt_plots)

!.....................................................................
!     print out some parameters
!.......................................................................

  call tmr_start(kt_output)
  if (lrzmax == 1 .and.(cqlpmod /= "enabled")) call tdoutput(1)
  call tmr_stop(kt_output)
  !YuP[2021-02-26] added (cqlpmod.ne."enabled")


  return
end
