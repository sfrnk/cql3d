!     advnce.h
!***********************************************************************
!***********************************************************************

!..................................................................
!     advnce contains the statement functions utilized by splitting
!     or implicit time advancement routines and by their
!     diagnostic routines.
!..................................................................

!..................................................................
!     Define some integration coefficients.
!..................................................................


real(dp), external :: cvmgt
real(dp) :: qz, ry, cl, r2y, dithta, f1j, f2j, f1i, f2i, alpx, betx, gamx, cdf, delx, &
  alpy, bety, gamy, dely, hfu, xmm, x0m, xpm, xm0, x00, xp0, xmp, x0p, xpp, tmm, tm0, &
  tmp, t0m, t00, t0p, tpm, tp0, tpp, tum, tu0, tup, fpj, fpjp, fpj0, fpip, fpi0, fpi, &
  hfi

qz(j)=1./cint2(j)
ry(i,j)=dx(j)*twopi/(cynt2(i,l_)*cint2(j))
cl(i,j)=.25*vptb(itl,lr_)/vptb(i,lr_)*dc(i,j)
r2y(j)=ry(itl,j)*.5
dithta(i,j,l_)=merge(zero,merge(one,half,i == iy_(l_)),i == 0)

!###########################################################
!     Statement functions for explicit time advancement (splitting)
!     follow.
!###########################################################

!..................................................................
!     Using Chang-Cooper weights dj(i,j,k,l_) and di(i,j,k,l_) define
!     the weighted averages of the distribution function:
!     f1* - before split;    f2* - after split
!..................................................................

!      f1j(i,j)=temp1(i,j+1)*(1.-dj(i,j,k,l_))+temp1(i,j)*dj(i,j,k,l_)
!      f2j(i,j)=temp2(i,j+1)*(1.-dj(i,j,k,l_))+temp2(i,j)*dj(i,j,k,l_)
!      f1i(i,j)=temp1(i+1,j)*(1.-di(i,j,k,l_))+temp1(i,j)*di(i,j,k,l_)
!      f2i(i,j)=temp2(i+1,j)*(1.-di(i,j,k,l_))+temp2(i,j)*di(i,j,k,l_)
! YuP-101228: same as above, but re-arranged to have one '*'
f1j(i,j)=temp1(i,j+1) + (temp1(i,j)-temp1(i,j+1))*dj(i,j,k,ldj_)
f2j(i,j)=temp2(i,j+1) + (temp2(i,j)-temp2(i,j+1))*dj(i,j,k,ldj_)
f1i(i,j)=temp1(i+1,j) + (temp1(i,j)-temp1(i+1,j))*di(i,j,k,lcof_)
f2i(i,j)=temp2(i+1,j) + (temp2(i,j)-temp2(i+1,j))*di(i,j,k,lcof_)

!..................................................................
!     The first half of the splitting scheme consists of forward and
!     backward sweeps in the "x" or velocity direction. The forward
!     sweep requires the coefficients alpx betx gamx and the r.h.s.
!     delx of the equation:
!
!     -alpx(i,j)*f(i,j+1,l_) +betx(i,j)*f(i,j,l_) -gamx(i,j)*f(i,j-1,l_)
!
!     =delx(i,j)
!
!     Boundary conditions at x=0  (x=xmax)  that is j=1 (j=jx)
!     automatically force gamx(i,1) (alpx(i,jx)) to be zero.
!..................................................................

alpx(i,j) = (da(i,j)*(1.-dj(i,j,k,ldj_)) &
  +db(i,j)*exp5(j)) * qz(j)

betx(i,j) = (db(i,j)*exp5(j) &
  +db(i,j-1)*exm5(j) &
  -da(i,j)*dj(i,j,k,ldj_) &
  +da(i,j-1)* (1.-dj(i,j-1,k,ldj_))) * qz(j) &
  -vptb(i,lr_)*cah(i,j) &
  +vptb(i,lr_)*rbgn

gamx(i,j) = (-da(i,j-1)*dj(i,j-1,k,ldj_) &
  +db(i,j-1)*exm5(j)) * qz(j)

!..................................................................
!     The quantity delx is complicated by the averaging done at the
!     pass/trapped boundary (i=itl).
!
!     Define the appropriate average at the p/t boundary
!..................................................................


cdf(j) = (cl(itl-1,j)*(f1j(itl,j)-f1j(itl-1,j)) &
  *eyp5(itl-1,l_) &
  +2.*cl(itl+1,j)*(f1j(itl+1,j)-f1j(itl,j))*eyp5(itl,l_) &
  +cl(itu+1,j)*(f1j(itu+1,j)-f1j(itu,j))*eyp5(itu,l_))

delx(i,j) = cvmgt( &
  (dc(i,j)*(f1j(i+1,j)-f1j(i-1,j))*0.5*dyi(i,l_) &
  -dc(i,j-1)*(f1j(i+1,j-1)-f1j(i-1,j-1))*0.5*dyi(i,l_)) *qz(j), &
  (cdf(j)-cdf(j-1)) * qz(j)*ident(i), &
  iota(i) /= itl .and. iota(i) /= itu) &
  +vptb(i,lr_)*.5*so(i,j) &
  +vptb(i,lr_)*temp1(i,j)*rbgn

!..................................................................
!     The sweep (y) requires the coefficients alpy, bety, gamy, and the
!     r.h.s. dely to the equation:
!
!     -alpy(i,j)*f(i+1,j,l_) +bety(i,j)*f(i,j,l_) -gamy(i,j)*f(i-1,j,l_)
!
!     = dely(i,j)
!
!     Boundary conditions at y=0 and y=pi automatically force gamy(1,j)
!     and alpy(iy,j) to be equal to zero.
!..................................................................

alpy(i,j) = (dd(i,j)*(1.-di(i,j,k,lcof_)) &
  +df(i,j)*eyp5(i,l_)) *ry(i,j)

bety(i,j) = (-dd(i,j)*di(i,j,k,lcof_) &
  +df(i,j)*eyp5(i,l_) &
  +dd(i-1,j)*(1.-di(i-1,j,k,lcof_)) &
  +df(i-1,j)*eym5(i,l_)) *ry(i,j) &
  +vptb(i,lr_)*rbgn

gamy(i,j) = -ry(i,j)*(dd(i-1,j)*di(i-1,j,k,lcof_) &
  -df(i-1,j)*eym5(i,l_))

dely(i,j) = ry(i,j)*0.5*dxi(j)*(de(i,j)*(f1i(i,ifp(j))-f1i(i,j-1)) &
  -de(i-1,j)*(f1i(i-1,ifp(j))-f1i(i-1,j-1))) &
  +vptb(i,lr_)*rbgn*temp1(i,j) &
  +vptb(i,lr_)*.5*so(i,j)

!..................................................................
!     Define the flux related quantities G and H the are used in
!     the r.h.s. of the Fokker-Planck equation.
!..................................................................
!-YuP: Moved gfu to diagentr.f, to avoid cvmgt() construct

hfu(i,j)=dd(i,j)*f2i(i,j) &
  +de(i,j)*(f1i(i,ifp(j))-f1i(i,j-1))*0.5*dxi(j) &
  +df(i,j)*(temp2(i+1,j)-temp2(i,j))*eyp5(i,l_)


!..................................................................
!     End splitting scheme time advancement statement functions...
!..................................................................


!######################################################
!     Begin implicit time advancement statement functions..
!######################################################

!..................................................................
!     advnce contains all of the parameters, arrays, and function
!     statements necessary to create the sparse matrix which represents
!     the implicit set of Fokker-Planck equations. The matrix is inverted
!     via Gaussian elimination (White routines ZSGBFA,ZSGBZL)

!
!     Below are statement functions which are used to determine
!     the matrix to be inverted. The i and j are the indices of the
!     equation considered - i being the theta index, j the velocity
!     index. On the left hand side the "m" stands for minus, the "p"
!     for plus and the "u" for upper pass/trapped mesh point itu and
!     "0" for neutral. The "x" stands for coefficients that hold
!     everywhere but the pass/trapped boundary and the "t" for
!     the equation at the pass/trapped boundary. For example,
!     the equation which represents the mesh point (i,j) involves
!     a sum of products of the distribution function on the left
!     hand side. The quantity which multiplies f(i-1,j,l_) is
!     xm0(i,j).
!
!     In terms of coefficients in Killeen et al.(1986) book
!     within a multiplicative constant:
!     da(i,j)=A_i,j+1/2      db(i,j)=B_i,j+1/2      dc(i,j)=C_i,j+1/2
!     dd(i,j)=D_i+1/2,j      de(i,j)=D+i+1/2,j      df(i,j)=F_i+1/2,j
!     di(i,j)=delta_i+1/2,j  dj(i,j)=delta_i,j+1/2
!
!.......................................................................

xmm(i,j)=(-qz(j)*dc(i,j-1)*dj(i-1,j-1,k,ldj_)*dyi(i,l_) &
  -ry(i,j)*de(i-1,j)*di(i-1,j-1,k,lcof_)*dxi(j))*.5

x0m(i,j)=qz(j)*da(i,j-1)*dj(i,j-1,k,ldj_)+ry(i,j)*(de(i,j)* &
  di(i,j-1,k,lcof_)-de(i-1,j)*(1.-di(i-1,j-1,k,lcof_)))*0.5*dxi(j) &
  -qz(j)*db(i,j-1)*exm5(j)

xpm(i,j)=(qz(j)*dc(i,j-1)*dj(i+1,j-1,k,ldj_)*dyi(i,l_)+ &
  ry(i,j)*de(i,j)*(1.-di(i,j-1,k,lcof_))*dxi(j))*.5

xm0(i,j)=qz(j)*(dc(i,j)*dj(i-1,j,k,ldj_) &
  -dc(i,j-1)*(1.-dj(i-1,j-1,k,ldj_))) &
  *0.5*dyi(i,l_)+ry(i,j)*(dd(i-1,j)*di(i-1,j,k,lcof_) &
  -df(i-1,j)*eym5(i,l_)) &
  +cthta(i,j)*dithta(i-1,j,l_)                      !Added since 1992

x00(i,j)=qz(j)* &
  (-da(i,j)*dj(i,j,k,ldj_)+da(i,j-1)*(1.-dj(i,j-1,k,ldj_)) &
  +db(i,j)*exp5(j)+db(i,j-1)*exm5(j)) &
  +ry(i,j)*(-dd(i,j)*di(i,j,k,lcof_) &
  +dd(i-1,j)*(1.-di(i-1,j,k,lcof_))+df(i,j)*eyp5(i,l_)+df(i-1,j) &
  *eym5(i,l_)) &
  -vptb(i,lr_)*(cah(i,j)-1./dtreff) &
  +cthta(i,j)*(1.-dithta(i-1,j,l_)-dithta(i,j,l_))  !Added since 1992

xp0(i,j)=qz(j)*(-dc(i,j)*dj(i+1,j,k,ldj_) &
  +dc(i,j-1)*(1.-dj(i+1,j-1,k,ldj_)))*0.5*dyi(i,l_) &
  -ry(i,j)*(dd(i,j) &
  *(1.-di(i,j,k,lcof_))+df(i,j)*eyp5(i,l_)) &
  -cthta(i,j)*(1.-dithta(i,j,l_))                   !Added since 1992

xmp(i,j)=qz(j)*dc(i,j)*(1.-dj(i-1,j,k,ldj_))*.5*dyi(i,l_)+ &
  ry(i,j)*de(i-1,j)*.5*dxi(j)*di(i-1,j+1,k,lcof_)

x0p(i,j)=qz(j)*(-da(i,j)*(1.-dj(i,j,k,ldj_))-db(i,j)*exp5(j)) &
  +ry(i,j)*(-de(i,j)*di(i,j+1,k,lcof_) &
  +de(i-1,j)*(1.-di(i-1,j+1,k,lcof_)))*0.5*dxi(j)

xpp(i,j)=-qz(j)*dc(i,j)*(1.-dj(i+1,j,k,ldj_))*0.5*dyi(i,l_) &
  -ry(i,j)*de(i,j)*(1.-di(i,j+1,k,lcof_))*0.5*dxi(j)

!.......................................................................
!     z00 is the right hand side of the equation, and holds the
!     explicit-in-time rhs of the FP difference equations.
!
!     The terms involving the factors bsl, bsu , x**_ and t0**_
!     are related to calculation of the bootstrap effect.
!     We assume virtually that the distribution is skewed asymetrically
!     in the trapped region...that is we assume (virtually) that
!     f(itl).ne.f(itu) and that the difference is driven by
!     a df/dr term through bsl and bsu. Since this term involves f at
!     different radial positions, it cannot figure into the solution
!     implicitly, that is, it is differenced explicitly. The resulting
!     contributions appear below. There will be contributions from
!     i=itl-1, itu+1, itl and itu only.
!     All contributions are zero elsewhere, and are zero everywhere
!     if bootcalc= "disabled".   (Refer to Harvey et al, 1993 Sherwood
!     Theory Mtg; E. Westerhof and A.G. Peters, Computer Physics Comm.,
!     Vol. 95, p. 131-138 (1996).)
!.......................................................................


!cc      t00l_(j)=

!cc      t00u_(j)=

!.......................................................................
!     Pass/Trapped boundary statement functions follow..
!.......................................................................


tmm(j)=-qz(j)*cl(itl-1,j-1)*dj(itl-1,j-1,k,ldj_)*eym5(itl,l_) &
  -r2y(j)*di(itl-1,j-1,k,lcof_)*de(itl-1,j)*0.5*dxi(j)

tm0(j)=qz(j)*cl(itl-1,j)*dj(itl-1,j,k,ldj_)*eym5(itl,l_) &
  -qz(j)*cl(itl-1,j-1)*(1.-dj(itl-1,j-1,k,ldj_))*eym5(itl,l_) &
  +r2y(j)*(dd(itl-1,j)*di(itl-1,j,k,lcof_) &
  -df(itl-1,j)*eym5(itl,l_))

tmp(j)=qz(j)*cl(itl-1,j)*(1.-dj(itl-1,j,k,ldj_))*eym5(itl,l_) &
  +r2y(j)*di(itl-1,j+1,k,lcof_)*de(itl-1,j)*0.5*dxi(j)

t0m(j)=qz(j)*(da(itl,j-1)*dj(itl,j-1,k,ldj_)-db(itl,j-1)*exm5(j)+ &
  cl(itl-1,j-1)*dj(itl,j-1,k,ldj_)*eym5(itl,l_)-2.*cl(itl+1,j-1)* &
  dj(itl,j-1,k,ldj_)*eyp5(itl,l_) &
  -cl(itu+1,j-1)*dj(itu,j-1,k,ldj_)*eyp5(itu,l_)) &
  +r2y(j)*(-de(itl-1,j)*(1.-di(itl-1,j-1,k,lcof_))+2.*de(itl,j) &
  *di(itl,j-1,k,lcof_)+de(itu,j)*di(itu,j-1,k,lcof_))*0.5*dxi(j)

t00(j)=vptb(itl,lr_)/dtreff &
  +qz(j)*(-da(itl,j)*dj(itl,j,k,ldj_)+db(itl,j)* &
  exp5(j)-cl(itl-1,j)*dj(itl,j,k,ldj_)*eym5(itl,l_) &
  +2.*cl(itl+1,j)*dj(itl,j,k,ldj_) &
  *eyp5(itl,l_) &
  +cl(itu+1,j)*dj(itu,j,k,ldj_)*eyp5(itu,l_) &
  +da(itl,j-1)*(1.-dj(itl,j-1,k,ldj_)) &
  +db(itl,j-1)*exm5(j) &
  +cl(itl-1,j-1)*(1.-dj(itl,j-1,k,ldj_))*eym5(itl,l_) &
  -2.*cl(itl+1,j-1)*(1.-dj(itl,j-1,k,ldj_))*eyp5(itl,l_) &
  -cl(itu+1,j-1)*(1.-dj(itu,j-1,k,ldj_))*eyp5(itu,l_)) &
  +r2y(j)*(dd(itl-1,j)*(1.-di(itl-1,j,k,lcof_)) &
  +df(itl-1,j)*eym5(itl,l_) &
  -2.*dd(itl,j)*di(itl,j,k,lcof_) &
  +2.*df(itl,j)*eyp5(itl,l_)-dd(itu,j) &
  *di(itu,j,k,lcof_) &
  +df(itu,j)*eyp5(itu,l_))-vptb(itl,lr_)*cah(itl,j)

t0p(j)=qz(j)*(-da(itl,j)*(1.-dj(itl,j,k,ldj_))-db(itl,j)*exp5(j) &
  -cl(itl-1,j)*eym5(itl,l_)*(1.-dj(itl,j,k,ldj_))+2.*cl(itl+1,j) &
  *eyp5(itl,l_)*(1.-dj(itl,j,k,ldj_)) &
  +cl(itu+1,j)*(1.-dj(itu,j,k,ldj_))*eyp5(itu,l_)) &
  +r2y(j)*(de(itl-1,j)*0.5*dxi(j)*(1.-di(itl-1,j+1,k,lcof_))- &
  2.*de(itl,j)*di(itl,j+1,k,lcof_)*0.5*dxi(j) &
  -de(itu,j)*di(itu,j+1,k,lcof_)*0.5*dxi(j) )

tpm(j)=2.*qz(j)*cl(itl+1,j-1)*eyp5(itl,l_)*dj(itl+1,j-1,k,ldj_) &
  +2.*r2y(j)*de(itl,j)*(1.-di(itl,j-1,k,lcof_))*0.5*dxi(j)

tp0(j)=-2.*qz(j)*(cl(itl+1,j)*dj(itl+1,j,k,ldj_)*eyp5(itl,l_)- &
  cl(itl+1,j-1)*(1.-dj(itl+1,j-1,k,ldj_))*eyp5(itl,l_)) &
  -2.*r2y(j)*df(itl,j)*eyp5(itl,l_) &
  -2.*r2y(j)*dd(itl,j)*(1.-di(itl,j,k,lcof_))

tpp(j)=-2*qz(j)*cl(itl+1,j)*eyp5(itl,l_)*(1.-dj(itl+1,j,k,ldj_)) &
  -2.*r2y(j)*de(itl,j)*0.5*dxi(j)*(1.-di(itl,j+1,k,lcof_))

tum(j)=qz(j)*cl(itu+1,j-1)*eyp5(itu,l_)*dj(itu+1,j-1,k,ldj_) &
  +r2y(j)*de(itu,j)*0.5*dxi(j)*(1.-di(itu,j-1,k,lcof_))

tu0(j)=-qz(j)*cl(itu+1,j)*dj(itu+1,j,k,ldj_)*eyp5(itu,l_) &
  +qz(j)*cl(itu+1,j-1)*eyp5(itu,l_)*(1.-dj(itu+1,j-1,k,ldj_)) &
  -r2y(j)*(dd(itu,j)*(1.-di(itu,j,k,lcof_)) &
  +df(itu,j)*eyp5(itu,l_))

tup(j)=-qz(j)*cl(itu+1,j)*eyp5(itu,l_)*(1.-dj(itu+1,j,k,ldj_)) &
  -r2y(j)*de(itu,j)*(1.-di(itu,j+1,k,lcof_))*0.5*dxi(j)

!..................................................................
!     Express the Chang-Cooper weighted average f(i,j+1/2,l_): fpj
!..................................................................

fpj(i,j)=f(i,j+1,k,l_)+ (f(i,j,k,l_)-f(i,j+1,k,l_))*dj(i,j,k,ldj_)

fpjp(i,j)=fpj(i+1,j) &
          +cvmgt(bsl(j,k,l_),zero,(i+1) == itl)
fpj0(i,j)=fpj(i,j) &
          +cvmgt(bsu(j,k,l_),zero,i == itu)
           !YuP-110106: error corrected:  l_

!  Note: no need to check bootcalc="disabled" or not,
!  because when bootcalc="disabled",  bsl==0 and bsu==0.

!..................................................................
!     Express the velocity flux at (i,j+1/2)
!..................................................................
!-YuP: Moved gft,gfi to diagentr.f, to avoid cvmgt() construct
!      gft(j)=
!     1  +cl(itl-1,j)*eyp5(itl-1,l_)*(fpjp(itl-1,j)-fpj(itl-1,j))
!     1  +2.*cl(itl+1,j)*eyp5(itl,l_)*(fpj(itl+1,j)-fpj(itl,j))
!     1  +cl(itu+1,j)*eyp5(itu,l_)*(fpj(itu+1,j)-fpj0(itu,j))
!
!..................................................................
!     Express the Chang-Cooper weighted average f(i+1/2,j,l_): fpi
!..................................................................

fpip(i,j)=f(i+1,j,k,l_) &
          +cvmgt(bsl(j,k,l_),zero,(i+1) == itl)
fpi0(i,j)=f(i,j,k,l_) &
          +cvmgt(bsu(j,k,l_),zero,i == itu)

!  Note: no need to check bootcalc="disabled" or not,
!  because when bootcalc="disabled",  bsl==0 and bsu==0.

fpi(i,j)=fpip(i,j)*(1.-di(i,j,k,lcof_)) + fpi0(i,j)*di(i,j,k,lcof_)

!..................................................................
!     Express the theta flux at (i+1/2,j)
!..................................................................

hfi(i,j)=dd(i,j)*fpi(i,j) &
  +de(i,j)*0.5*dxi(j)*(fpi(i,ifp(j))-fpi(i,j-1)) &
  +df(i,j)*eyp5(i,l_)*(fpip(i,j)-fpi0(i,j))

!..................................................................
!     End of statement functions used for implicit time advancement.
!..................................................................
