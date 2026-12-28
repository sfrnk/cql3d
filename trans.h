!     trans.h

!..............................................................
!     If the transport model is utilized, define the alpha, beta
!     gamma and delta for the tridiagonal sweep option next.
!     h_r defined =H*rho=del_V/del_rho/(4*pi**2*R0)
!     For new soln_method="it3drv" option:
!     BH080307:
!     In alprp,betrp,gamrp, a zmaxpsi(l) factor is added
!     BH080410:
!     vptb/zmaxpsi factor at appropriate l absorbed into each
!     alprp,betrp,gamrp.
!     BH171226:
!     For difus_io(k)= "drrin" and "drrdrin":
!     Added scale factor drrt(k) for d_rr and drt(k) for d_r.  These
!     scale factors are defaulted to 1d0, and set with function
!     difus_io_scale(,).  The d_rr (and d_r for difus_io(k).eq."drrdrin"
!     are not changed by the scale factor, rather the scale factors
!     are applied as appropriate.
!..............................................................

real(dp), external :: cvmgt
real(dp) :: ztr, ztrp, ytr, xtr, alpr, alprp, betr, betrp, gamr, gamrp, delr, f1l, &
  sfu, sfup, yout, betro, betrop

ztr(i,l)=cosovb(idx(i,l),l)/dvol(lrindx(l))*4.*pi**2*radmaj
ztrp(i,l)=cosovb(idx(i,l),l)/dvol(lrindx(l))*4.*pi**2*radmaj* &
          zmaxpsi(lrindx(l))
ytr(i,l)=h_r(lrindx(l))*drrt(k)*d_rr(idx(i,l),j,k,indxlr(l))/ &
  drp5(lrindx(l))*bovcos(idx(i,l),l)
! BH080410:  Changing sign of xtr (compatible with usual positive
! BH080410:  radial drift in the positive radial direction.
!            Need to check have changed sign for
!            soln_method=direct, transp=enabled case.
!     The drt(k) scale factor is only applied for difus_io(k).eq.
!     "drrdrin"; else d_r is calculated from the scaled d_rr.
xtr(i,l)=cvmgt(-h_r(lrindx(l))*drt(k)*d_r(idx(i,l),j,k,indxlr(l))* &
  bovcos(idx(i,l),l),-h_r(lrindx(l))*d_r(idx(i,l),j,k,indxlr(l))* &
  bovcos(idx(i,l),l),difus_io(k) == "drrdrin")

alpr(i,l)=ztr(i,l)*(ytr(i,l)+xtr(i,l)*(1.-dl(idx(i,l),j,k,l)))
alprp(i,l)=ztrp(i,l)*(ytr(i,l)+xtr(i,l)*(1.-dl(idx(i,l),j,k,l)))* &
  vptb_(idx(i,l+1),lrindx(l+1))*zmaxpsii(lrindx(l+1))
betr(i,l)=ztr(i,l)*(ytr(i,l)-xtr(i,l)*dl(idx(i,l),j,k,l)+ &
  ytr(i,l-1)+xtr(i,l-1)*(1.-dl(idx(i,l-1),j,k,l-1)))+1./dttr
! BH071109:  Removing 1./dttr for soln_method="it3drv"
betrp(i,l)=ztrp(i,l)*(ytr(i,l)-xtr(i,l)*dl(idx(i,l),j,k,l)+ &
  ytr(i,l-1)+xtr(i,l-1)*(1.-dl(idx(i,l-1),j,k,l-1)))* &
  vptb_(idx(i,l),lrindx(l))*zmaxpsii(lrindx(l))
gamr(i,l)=ztr(i,l)*(ytr(i,l-1)-xtr(i,l-1)*dl(idx(i,l-1),j,k,l-1))
gamrp(i,l)=ztrp(i,l)*(ytr(i,l-1)-xtr(i,l-1)* &
  dl(idx(i,l-1),j,k,l-1))* &
  vptb_(idx(i,l-1),lrindx(l-1))*zmaxpsii(lrindx(l-1))
! SF[2026-12-28] The last surface with f_bc_out >= 0: the flux through its
! outer face is diffusive, to a point at the distance drp5(lrzmax) with 
! f*vptb/zmaxpsi equal to f_bc_out times that of the last surface. d_rr is
! that of the last surface, or of the one before if it is not set there.
yout(i)=h_r(lrindx(lrors))*drrt(k)*merge(d_rr(idx(i,lrors),j,k,indxlr(lrors)), &
  d_rr(idx(i,lrors-1),j,k,indxlr(lrors-1)), &
  d_rr(idx(i,lrors),j,k,indxlr(lrors)) /= 0.)/drp5(lrindx(lrors))* &
  bovcos(idx(i,lrors),lrors)*(1.-f_bc_out)
betro(i)=ztr(i,lrors)*(yout(i)+ytr(i,lrors-1)+xtr(i,lrors-1)* &
  (1.-dl(idx(i,lrors-1),j,k,lrors-1)))+1./dttr
betrop(i)=ztrp(i,lrors)*(yout(i)+ytr(i,lrors-1)+xtr(i,lrors-1)* &
  (1.-dl(idx(i,lrors-1),j,k,lrors-1)))* &
  vptb_(idx(i,lrors),lrindx(lrors))*zmaxpsii(lrindx(lrors))
delr(i,l)=frn(idx(i,l),j,k,l)/dttr*vptb_(idx(i,l),lrindx(l))* &
  zmaxpsii(lrindx(l)) + velsou(idx(i,l),j,k,l)* &
  zmaxpsii(lrindx(l))

f1l(i,j,k,l)=frn(idx(i,l),j,k,l)*vptb_(idx(i,l),lrindx(l))* &
  zmaxpsii(lrindx(l))*dl(idx(i,l),j,k,l)+ &
  frn(idx(i,l+1),j,k,l+1)*vptb_(idx(i,l+1),lrindx(l)+1) &
  *zmaxpsii(lrindx(l)+1)*(1.-dl(idx(i,l),j,k,l))

!     SF[2026-12-27] Changed sign on d_r in sfu, to be consistent with
!     xtr above (changed by BH080410), and with sfup.
sfu(i,j,k,l)=drrt(k)*d_rr(idx(i,l),j,k,indxlr(l)) &
  *(frn(idx(i,l+1),j,k,l+1) &
  *vptb_(idx(i,l+1),lrindx(l)+1)*zmaxpsii(lrindx(l)+1)- &
  frn(idx(i,l),j,k,l)* &
  vptb_(idx(i,l),lrindx(l))*zmaxpsii(lrindx(l)))/drp5(lrindx(l))- &
  cvmgt(drt(k)*d_r(idx(i,l),j,k,indxlr(l))*f1l(i,j,k,l), &
  d_r(idx(i,l),j,k,indxlr(l))*f1l(i,j,k,l), &
  difus_io(k) == "drrdrin")

!BH080425:  Changed sign on d_r, consistent above BH080410
sfup(i,j,k,l)=drrt(k)*d_rr(idx(i,l),j,k,indxlr(l))* &
  (frn(idx(i,l+1),j,k,l+1)*vptb_(idx(i,l+1),lrindx(l)+1)* &
  zmaxpsii(lrindx(l)+1)-frn(idx(i,l),j,k,l)* &
  vptb_(idx(i,l),lrindx(l))*zmaxpsii(lrindx(l)))/drp5(lrindx(l))- &
  cvmgt(drt(k)*d_r(idx(i,l),j,k,indxlr(l))*f1l(i,j,k,l), &
  d_r(idx(i,l),j,k,indxlr(l))*f1l(i,j,k,l), &
  difus_io(k) == "drrdrin")
!*************************************************************
