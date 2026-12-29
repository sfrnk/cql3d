module micxiniz_mod
  use error_m, only: run_error, txt

  use micgetr_mod, only: micgetr
  use psif_mod, only: psif
  use psifp_mod, only: psifp
  use tdxin13d_mod, only: tdxin13d
  implicit none
  private
  public :: micxiniz

contains

subroutine micxiniz
  use param_m
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use cqlp_m
  use equil_m
  use solver_m
  use work_m
  integer :: iequiv, ik, il, ksingul, l, lu
  real(dp) :: delz, dlz1, dlz2, htfg, ram
  save

!..................................................................
!     This routine determines certain constants and the mesh along
!     the magnetic field line z and sz, as well as related quantities.
!     This was part of micxinit in CQL3D.
!     These meshes are tailored to suit requirements specified by
!     the user in the namelist input.
!     Note: ls= FPE grid size; lsmax= profiles' grid size (along 's')
!..................................................................

  !For CQLP only:
  real(dp) :: zd2bpol(lfield),zd2solr(lfield),zd2solz(lfield)  !local
  !YuP[2021-04] Changed to lfield

  real(dp) :: znormsh(0:lz) !YuP[2021-03] local working array
                       !(could use 0:lsmax)

  !For CQL3D only:
  real(dp) :: wk_z(lz),wk_r(lz),wk_b(lz)  ! local work.arrays
  !Meaning of lz: Grid size along poloidal field line

!%OS  compute psi_prime as df/ds
! YuP      fpsismi(l)=(0.5-0.5*(1/(l+1))+0.5*(1/(ls+1-l)))*psis(l)+
! YuP     +  (0.5+0.5*(1/(l+1))-0.5*(1/(ls+1-l)))*psis(l+1)
! YuP: fpsismi() is not used

!.......................................................................
!l    1. Determine the field line orbit mesh z(1:lz,lr_).
!     tfacz is a mesh squeeze (nonuniformity) factor:
!     tfacz=1. means uniform mesh; tfacz < 1. means geometric mesh with
!     points closer near zero. tfacz > 1. means points closer near zmax
!     For eqsym.eq."none", tfacz=1. appears best, since z(lz,)=z(1,).
!......................................................................

  if (eqsym /= "none") then
    z(1,lr_)=0.
    z(lz,lr_)=zmax(lr_)
    htfg=tfacz*(zmax(lr_)/(lz-1))
    z(2,lr_)=htfg
    call micgetr(lz,zmax(lr_),htfg,ram,ksingul)
    if (ksingul == 1) call run_error('micxiniz','no mesh along B with tfacz='//txt(tfacz)// &
      ', lz='//txt(lz))
    do l=3,lz-1
      z(l,lr_)=z(l-1,lr_)+ram*(z(l-1,lr_)-z(l-2,lr_))
    end do
    do l=1,lz-1
      zmid(l,lr_)=0.5*(z(l,lr_)+z(l+1,lr_))
    enddo
    zmid(lz,lr_)=zmax(lr_)
    z_bmax(lr_)=zmax(lr_)
    lz_bmax(lr_)=lz
    bpsi_z_bmax(lr_)=psif(zmax(lr_))
  endif

!......................................................................
!     If eqsym.eq."none", use equispaced mesh on either side of
!     the inboard max-|B| point, with step size slightly adjusted
!     so the max-|B| point is a mesh point.

  if (eqsym == "none") then
    z_bmax(lr_)=es_bmax(lr_)
    !-YuP Was: lz_bmax(lr_)=nint(z_bmax(lr_)/zmax(lr_)*lz) !old version
    lz_bmax(lr_)= 1 + nint(z_bmax(lr_)/zmax(lr_)*(lz-1)) !-YuP Try (lz+1)/2
    dlz1=z_bmax(lr_)/(lz_bmax(lr_)-1)
    !-YuP Was: dlz2=(zmax(lr_)-z_bmax(lr_))/(lz-lz_bmax(lr_)-1) !old version
    dlz2=(zmax(lr_)-z_bmax(lr_))/(lz-lz_bmax(lr_)) !-YuP
    do l=1,lz_bmax(lr_)
      z(l,lr_)=(l-1)*dlz1                 !range: [0., z_bmax]
    enddo
    do l=lz_bmax(lr_)+1,lz
      z(l,lr_)=z_bmax(lr_)+(l-lz_bmax(lr_))*dlz2 ![z_bmax+dlz2, zmax]
    enddo
    do l=1,lz-1
      zmid(l,lr_)=0.5*(z(l,lr_)+z(l+1,lr_))
    enddo
    zmid(lz,lr_)=zmax(lr_) !-YuP: this is an extra ending point
    !-YuP Note: zmid is defined at lz-1 points;
    !-YuP The mesh z is defined at lz points,
    !-YuP  but last point = 1st point in R,Z coords.
    bpsi_z_bmax(lr_)=bpsi_max(lr_)  !New variable name for z-mesh.
  endif

!..................................................................
!l    2. Determine the bpsi array (ratio of B(z)/B(0)).
!     coeff1, terp1 are spline routines frequently utilized by CQL.
!..................................................................

  if (psimodel == "spline") then
    if (eqmod == "disabled") then
      !Now all relevant arrays are pointers of size lfield
      lorbit(lr_)=lfield
      delz=zmax(lr_)/(lfield-1)
      do lu=1,lorbit(lr_)
        es(lu,lr_)=(lu-1)*delz
        thtpol(lu,lr_)=pi*es(lu,lr_)*zmaxi(lr_)
        bpsi(lu,lr_)=(1.+eps(lr_))/(1.+eps(lr_)*cos(thtpol(lu,lr_)))
        eqbpol(lu,lr_)=bthr0(lr_)*bpsi(lu,lr_)
        solr(lu,lr_)=radmaj*(1.+eps(lr_)*cos(thtpol(lu,lr_)))
        !YuP[2020-01-29] Added:
        solz(lu,lr_)=radmaj*eps(lr_)*sin(thtpol(lu,lr_)) !assumed zmag=0.
        !recall that eps=rovera(lr_)*radmin/radmaj
        !YuP[2020-01-29] Added dlp definition for eqmod="disabled":
        eqdell(lu,lr_)=radmaj*eps(lr_)*pi/(lfield-1) !=r*pi/(lfield-1)
        !Here, it is constant along field line.
      end do
    endif ! (eqmod.eq."disabled")
    if (eqsym == "none") then
      i1p(1)=3
      i1p(2)=3
    else
      i1p(1)=2
      i1p(2)=2
      d2bpsi(lorbit(lr_),lr_)=0.
      d2bpsi(1,lr_)=0.
    endif

!-YuP: Here psif(pt) is ok; monotonically increasing with pt.

!-YuP: Here psif(pt) is bad - non-monotonic (after coeff1 interpolation)

!-YuP From print out of d2bpsi: The 2nd derivative is quite bad.
!-YuP It results in an error with spline interpolation
!-YuP in psif(pt), near B=Bmin point.
!-YuP However, if these two lines calling coeff1 are commented
!-YuP (which makes all d2bpsi remaining zeroed),
!-YuP the subsequent call of terp1 in psif(pt) is
!-YuP equivalent to a linear interpolation.
!-YuP In this case there is no problem around B=Bmin point.

    i1p(1)=4
    i1p(2)=4
    call coeff1(lorbit(lr_),es(1,lr_),thtpol(1,lr_),d2thtpol(1,lr_), &
      i1p,1,work)
    itab(1)=1
    itab(2)=0
    itab(3)=0

!..................................................................
!     Determine an evenly spaced psi array.
!..................................................................
!%OSc..................................................................
!%OSc Determine an evenly spaced (in argument) s array (arg is psi)
!%OSc..................................................................
    pol(1,lr_)=0. ! the midplane outer point
    if (eqsym == "none") then
      pol(lz,lr_)=2*pi
    else
      if(machine == "toroidal")then
        pol(lz,lr_)=pi ! midplane inner point
      else  ! mirror (only eqsym.ne."none" case, for now)
        pol(lz,lr_)=thtpol(lorbit(lr_),lr_) ! supposed to be <pi/2
      endif
    endif
    do l=2,lz-1
      call terp1(lorbit(lr_),es(1,lr_),thtpol(1,lr_),d2thtpol(1,lr_) &
        ,z(l,lr_),1,tab,itab)
      pol(l,lr_)=tab(1)
    end do

!.......................................................................
!     solrz(1:lz,lr_),solzz(1:lz,lr_)
!.......................................................................

    if (eqsym == "none") then
      i1p(1)=3
      i1p(2)=3
    else
      i1p(1)=2
      i1p(2)=2
      d2solrz(1,lr_)=0.0
      d2solrz(lorbit(lr_),lr_)=0.0
      d2solzz(1,lr_)=0.0
      d2solzz(lorbit(lr_),lr_)=0.0
      d2bpolz(1,lr_)=0.0
      d2bpolz(lorbit(lr_),lr_)=0.0
    endif
    call coeff1(lorbit(lr_),es(1,lr_),solr(1,lr_),d2solrz(1,lr_), &
         i1p,1,work)
    call coeff1(lorbit(lr_),es(1,lr_),solz(1,lr_),d2solzz(1,lr_), &
         i1p,1,work)
    call coeff1(lorbit(lr_),es(1,lr_),eqbpol(1,lr_),d2bpolz(1,lr_), &
         i1p,1,work)

    do l=1,lz
      call terp1(lorbit(lr_),es(1,lr_),solr(1,lr_),d2solrz(1,lr_), &
           z(l,lr_),1,tab,itab)
      solrz(l,lr_)=tab(1)
      call terp1(lorbit(lr_),es(1,lr_),solz(1,lr_),d2solzz(1,lr_), &
           z(l,lr_),1,tab,itab)
      solzz(l,lr_)=tab(1)
      call terp1(lorbit(lr_),es(1,lr_),eqbpol(1,lr_),d2bpolz(1,lr_), &
           z(l,lr_),1,tab,itab)
      bpolz(l,lr_)=tab(1)
    end do

! YuP[2019-12-12] migrated some corrections from CQL3D-FOW version.
    !YuP[2017-11-29] Adjustment of solzz(), solrr(), bpolz() arrays.
    !REASON: Some of surfaces can be traced towards positive Z,
    !while other - towards negative Z (example: RFP, like MST machine).
    !To avoid an error in calculation of ddarea and ddvol of cells,
    !where a cell is defined by lr+1/lr-1 and l+1/l-1 four points,
    !make all traces of surfaces to go towards positive Z,
    !for all lr indexes.
    if(machine == "toroidal")then !(no need for mirror configuration?)
      if(solzz(2,lr_) < solzz(1,lr_))then ! Z(2)<Z(1)
        ! solz is traced towards smaller(negative) Z.
        ! Make adjustment, depending on eqsym.
        if(eqsym == 'none')then ! whole surface was traced.
          ! Reverse l index, so that effectively
          ! the trace of surface goes backward, from end to beginning
          do l=1,lz
            wk_z(l)=solzz(lz-l+1,lr_)
            ! solzz(l=1)  is mapped to wk_z(lz)
            ! solzz(l=lz) is mapped to wk_z(1)
            wk_r(l)=solrz(lz-l+1,lr_)
            wk_b(l)=bpolz(lz-l+1,lr_)
          enddo
          do l=1,lz
            solzz(l,lr_)=wk_z(l)
            solrz(l,lr_)=wk_r(l)
            bpolz(l,lr_)=wk_b(l)
          enddo ! Done - the line is reversed.
        else ! half-surface (started from Z=0)
          !In this case, simply take abs() value for solzz.
          !No need to adjust solrz or bpolz because of up/dn symmetry.
          do l=1,lz
            solzz(l,lr_)=abs(solzz(l,lr_))
          enddo
        endif ! eqsym
      endif ! Z(2)<Z(1)
    endif ! machine
    !YuP[2017-11-29] DONE Adjustment of solzz(), solrr(), bpolz()

  else if(psimodel == "axitorus") then

    do l=1,lz
      pol(l,lr_)=pi*z(l,lr_)*zmaxi(lr_)
    end do

    do l=1,lz
      solrz(l,lr_)=radmaj*(1.+eps(lr_)*cos(pol(l,lr_)))
      solzz(l,lr_)=radmaj*( zmag/rmag +eps(lr_)*sin(pol(l,lr_)) ) !correct
      !Note: rmag=radmaj in this model, and zmag=0.
    end do

  endif  ! On psimodel

  bbpsi(1,lr_)=1.+em14
  do l=2,lz
    bbpsi(l,lr_)=psif(z(l,lr_))
  end do
  if (eqsym == "none") bbpsi(lz,lr_)=bbpsi(1,lr_)

!.......................................................................
!l    3. Construct mesh and profiles in CQLP mode on given flux surface
!     Note: If cqlpmod=enabled, lz=lsmax, full mesh along B
!     ls gives mesh on which FP equations are solved
!     (if periodic: sz(1)=sz(ls))
!     psis=B(s)/B(midplane), psisp=d(psis)/ds
!.......................................................................

!.......................................................................
!l    3.1 s, sz, psis, psisp and related meshes
!     Note: only one flux surface in CQLP so far (lrz=1)
!.......................................................................

  if (cqlpmod /= "enabled" .or. lr_ /= lrindx(1)) go to 999  !To END

  !-------- The rest is for CQLP only -------------------------------

!     Following, not checked for eqsym.eq."none". Possibly OK. BH090923.

!     Assumes midplane at l=1. If not, bmidplne, z mesh, bpsi etc should be
!     redefine
  do l=1,ls ! over FPE grid.
    !lsindx(l) selects points from profiles' grid,
    ! example: lsindx(1)=3, lsindx(2)=5, lsindx(3)=10
    sz(l)=z(lsindx(l),lr_) !So, sz() is over FPE grid
    psis(l)=bbpsi(lsindx(l),lr_)/bbpsi(lmdpln(indxlr(lr_)),lr_)
    psisp(l)=psifp(z(lsindx(l),lr_))/bbpsi(lmdpln(indxlr(lr_)),lr_)
  end do

!     psipols, solrs, solzs
  i1p(1)=2
  i1p(2)=2
  zd2bpol(1)=0.0
  zd2bpol(lorbit(lr_))=0.0
  call coeff1(lorbit(lr_),es(1,lr_),eqbpol(1,lr_),zd2bpol(1), &
    i1p,1,work)
  i1p(1)=2
  i1p(2)=2
  zd2solr(1)=0.0
  zd2solr(lorbit(lr_))=0.0
  call coeff1(lorbit(lr_),es(1,lr_),solr(1,lr_),zd2solr(1), &
    i1p,1,work)
  i1p(1)=4
  i1p(2)=4
  call coeff1(lorbit(lr_),es(1,lr_),solz(1,lr_),zd2solz(1), &
    i1p,1,work)
  !YuP: Then, zd2bpol,zd2solr,zd2solz are over full (profiles) grid

  itab(1)=1
  itab(2)=0
  itab(3)=0

  do l=1,ls ! over FPE grid
    call terp1(lorbit(lr_),es(1,lr_),eqbpol(1,lr_),zd2bpol(1) &
      ,sz(l),1,tab,itab)
    psipols(l)=tab(1)/bmidplne(lr_)
    call terp1(lorbit(lr_),es(1,lr_),solr(1,lr_),zd2solr(1) &
      ,sz(l),1,tab,itab)
    solrs(l)=tab(1)
    call terp1(lorbit(lr_),es(1,lr_),solz(1,lr_),zd2solz(1) &
      ,sz(l),1,tab,itab)
    solzs(l)=tab(1)
  end do
  do l=2,ls-1  ! over FPE grid
    dsz(l)=0.5*(sz(l+1)-sz(l-1))
    dszp5(l)=sz(l+1)-sz(l)
    eszp5(l)=1./dszp5(l)
    dszm5(l)=sz(l)-sz(l-1)
    eszm5(l)=1./dszm5(l)
  end do
  dsz(1)=(sz(2)-sz(1))*0.5
  dsz(ls)=(sz(ls)-sz(ls-1))*0.5
  dszm5(1)=0.0
  eszm5(1)=0.0
  dszp5(1)=sz(2)-sz(1)
  eszp5(1)=1./dszp5(1)
  dszm5(ls)=sz(ls)-sz(ls-1)
  eszm5(ls)=1./dszm5(ls)
  dszp5(ls)=0.0
  eszp5(ls)=0.0

!.......................................................................
!l    3.2 Construct parallel profile n(s) and T(s)
!.......................................................................

!     tdxin13d assumes a normalized mesh
  znormsh(0)=0.0
  do l=1,lz ! This is the profiles' grid (better use lsmax here)
    znormsh(l)=z(l,lr_)/z(lz,lr_)
  end do
!     only parabola option for n(s), T(s) so far
  do ik=1,ntotal
    call tdxin13d(denpar,znormsh,lsmax,ntotala,ik,npwr(0),mpwr(0))
    call tdxin13d(temppar,znormsh,lsmax,ntotala,ik,npwr(ik), &
      mpwr(ik))
  end do

!.......................................................................
!l    4. Define end points accordingly whether mesh is periodic or not
!.......................................................................

  if (transp /= "enabled") go to 999

  ! Here: we are still dealing with CQLP, to the end of subroutine.
  !Note: if transp=enabled then ls=lsmax
  if (sbdry /= "periodic" .and. numclas /= 1) then !CQLP here
    do ik=1,ntotal
      do il=0,lsmax+1,lsmax+1
        denpar(ik,il)=0.0
        temppar(ik,il)=0.0
      end do
    end do
    do il=0,ls+1,ls+1
      !YuP: Error? These arrays below are over FPE grid (ls)
      ![2021-02]Suggest to change lsmax-->ls here
      sz(il)=0.0
      psisp(il)=0.0
      psipols(il)=0.0
      solrs(il)=0.0
      solzs(il)=0.0
      dsz(il)=0.0
      dszm5(il)=0.0
      dszp5(il)=0.0
      eszm5(il)=0.0
      eszp5(il)=0.0
    end do
  else
!     0 <=> lsmax and lsmax+1 <=> 1
    do ik=1,ntotal
      do il=0,lsmax+1,lsmax+1
        iequiv=il/(lsmax+1)+lsmax*((lsmax+1-il)/(lsmax+1))
        denpar(ik,il)=denpar(ik,iequiv)
        temppar(ik,il)=temppar(ik,iequiv)
      end do
    end do
    do il=0,ls+1,ls+1
      !YuP: Error? These arrays below are over FPE grid (ls)
      ![2021-02]Suggest to change lsmax-->ls here
      iequiv=il/(ls+1)+ls*((ls+1-il)/(ls+1))
      sz(il)=sz(iequiv)
      psisp(il)=psisp(iequiv)
      psipols(il)=psipols(iequiv)
      solrs(il)=solrs(iequiv)
      solzs(il)=solzs(iequiv)
      dsz(il)=dsz(iequiv)
      dszm5(il)=dszm5(iequiv)
      dszp5(il)=dszp5(iequiv)
      eszm5(il)=eszm5(iequiv)
      eszp5(il)=eszp5(iequiv)
    end do
  endif

!.......................................................................
!l    5. Define dpsis/ds in the same way as df/ds in transport equation
!.......................................................................

!.......................................................................

999 continue

  return
end subroutine micxiniz

end module micxiniz_mod
