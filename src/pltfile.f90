!     Data for plots, in the main netCDF file <mnemonic>.nc: the variables
!     with names plt_*. The script plot_cql3d.py makes the figures from them
!     and from the rest of the file. [SF, 2026-12-28]
!
!     Only what the file does not have already is added. netcdfshort chooses
!     the steps for which it has f, currv, pwrrf. The plots need
!     netcdfnm="enabled" (checked in ainsetva). netcdfrw2 creates the file,
!     calls pltf_def, and closes the file after the last step. Written are:
!     - geometry, and what does not change, once: pltf_init
!     - arrays in velocity space, for the surfaces chosen with nrskip or
!       irzplt, at the steps nplot and the last one: pltf_surf
!     - radial profiles, at n=0, the steps nplt3d and the last one: pltf_prof
!     - time traces, complete, at all these steps: pltf_hist
!     - beam birth points and sight lines: pltf_beam, pltf_view
!     Nothing is written for noplots="enabled1".
!
!     A new variable needs a line "call vdef" in pltf_def, and a "call put"
!     at one of the places above, without the plt_ of its name. put does
!     nothing for a variable that is not defined, so the switches are only
!     used in pltf_def, and with ldef where the calculation takes time.
!     Reals have 4 bytes in the file. Only rank 0 writes, but all ranks call
!     pltf_init and pltf_surf.
module pltfile_mod
  use bcast_mod, only: bcast
  use coefefad_mod, only: coefefad
  use coefegad_mod, only: coefegad
  use coeffpad_mod, only: coeffpad
  use coefmidt_mod, only: coefmidt
  use coefmidv_mod, only: coefmidv
  use coefrfad_mod, only: coefrfad
  use coefstup_mod, only: coefstup
  use coefsyad_mod, only: coefsyad
  use diagentr_mod, only: gfi, gfu
  use error_m, only: warn
  use fle_mod, only: fle_fsa, fle_pol
  use fr_input_m, only: nfrplt   ! number of birth points selected
  use ownsurf_mod, only: own_swap
  use param_m, only: dp, lrorsa, nmodsa, nplota
  use tdnflxs_mod, only: tdnflxs
  implicit none
  private
  public :: pltf_beam, pltf_def, pltf_df, pltf_hist, pltf_init, pltf_prof, pltf_surf, &
    pltf_view

  integer :: ncid=-1             ! the main file; -1: not yet open
  integer :: ndim=0, dimid(40)   ! dimensions, by the names used in vdef
  character(8) :: dimname(40)
  integer :: npsurf=0            ! number of surfaces plotted
  integer :: ipsurf(lrorsa)=0    ! index in the file of surface l_, or 0
  integer :: numode=0            ! number of RF modes without a file of their own
  integer :: jumode(nmodsa)=0    ! these modes
  integer :: nso1=-1, ndrr1=-1   ! n at which source, d_rr were written ("first")

!     Lists of time steps, each with a dimension and a variable plt_<name>_n:
!     plot: arrays in velocity space; prof: profiles
  integer, parameter :: ntl = 2, ltplot = 1, ltprof = 2
  character(4), parameter :: tname(ntl) = ['plot','prof']
  integer :: mtl(ntl)=0, jtl(nplota+2,ntl)=0

!     Kinds of flux in velocity space
  integer, parameter :: nkind = 6
  character(5), parameter :: tkind(nkind) = &
    ['total','coll ','efld ','rf   ','sync ','rad  ']
  logical :: lkind(nkind)=.false.

!     Beam birth points and sight lines (1: X-ray, 2: NPA). They are first
!     calculated before the file is opened.
  integer, parameter :: nchord = 100
  real(dp), allocatable :: birth(:,:,:)
  integer :: nbirthn=-1
  character(3), parameter :: tview(2) = ['sxr','npa']
  type view
    real(dp), allocatable :: r(:,:), z(:,:)
  end type view
  type(view) :: vw(2)

contains

subroutine pltf_init
!     Write what does not depend on time, and the results for n=0.
!     Call after netcdfrw2(0).
  use param_m
  use const_m
  use input_m
  use solver_m
  use mesh_m
  use species_m
  use surf_m
  use cqlp_m
  use equil_m
  use mpi_m
  use plot_m
  use source_m
  use urf_m
  include 'netcdf.inc'
  integer :: i, ierr, k, ll, lp
  if (noplots == "enabled1") return

  call psurfs
  if (lroot) then
!       For nstop=0, netcdfrw2 has closed the file already
    if (nstop == 0) ierr=nf_open(trim(mnemonic)//'.nc',nf_write,ncid)
    do i=1,ntl
      call puti(tname(i)//'_n',jtl(1:mtl(i),i),[1],[mtl(i)])
    enddo
    call pltf_input(2)
    call puti('psurf',pack([(ll,ll=1,lrors)],ipsurf(1:lrors) > 0),[1],[npsurf])
    if (cqlpmod == "enabled") then
      call put('solrs',solrs(1:lrors),[1],[lrors])
      call put('solzs',solzs(1:lrors),[1],[lrors])
      call puti('lsindx',lsindx(1:lrors),[1],[lrors])
    endif
    if (allocated(solr)) then
      call puti('lorbit',lorbit(1:lrzmax),[1],[lrzmax])
      call put('solr',solr(1:lfield,1:lrzmax),[1,1],[lfield,lrzmax])
      call put('solz',solz(1:lfield,1:lrzmax),[1,1],[lfield,lrzmax])
    endif
    if (ncontr > 1) then
      call put('rcontr',rcontr,[1],[ncontr])
      call put('zcontr',zcontr,[1],[ncontr])
    endif
    if (nlimiter > 1) then
      call put('rlimiter',rlimiter,[1],[nlimiter])
      call put('zlimiter',zlimiter,[1],[nlimiter])
    endif
!       these models are for the first general species: coefrfad
    if (ldef('vlfb')) call puti('mode_species',[(1,k=1,mrfn)],[1],[mrfn])
    if (ldef('urfb')) then
      call puti('mode_species',[((nrfspecies(k),i=1,nharms(k)),k=1,mrf)], &
        [1],[mrfn])
      call puti('urfb_mode',jumode(1:numode),[1],[numode])
    endif
  endif

  if (lroot .and. ldef('rdc_species')) &
    call puti('rdc_species',nrdcspecies(1:nrdc),[1],[nrdc])

!     Arrays for each surface that do not change
  do ll=1,lrors
    lp=ipsurf(ll)
    if (lp == 0 .or. .not.lroot) cycle
    call tdnflxs(ll)
    do k=1,ngen
      if (ldef('gone')) &
        call put2('gone',gone(1:iymax,1:jx,k,lgone(indxlr_)),[lp,k])
      if (ldef('eegy')) then
        call puti('jegy',reshape(jegy(1:negyrg,1:2,k,lr_),[2*negyrg]), &
          [1,1,lp,k],[negyrg,2,1,1])
        call put('eegy',eegy(1:negyrg,1:2,k,lr_),[1,1,lp,k],[negyrg,2,1,1])
      endif
    enddo
    if (ldef('vlfb')) then
      do k=1,mrfn
        if (cqlpmod == "enabled") then
          call put2('vlfb',wcqlb(1:iymax,1:jx,k,ll),[lp,k])
        else
          call put2('vlfb',cqlb(1:iymax,1:jx,indxlr_,k),[lp,k])
        endif
      enddo
    endif
  enddo

!     Results for n=0
  if (lrzmax == 1) then
    do ll=1,lrors
      call tdnflxs(ll)
      call pltf_surf
    enddo
  endif
  if (.not.lroot) return
  call pltf_prof
  call pltf_hist
  if (nbirthn == 0) call put('birth',birth,[1,1,1,1],[nfrplt,7,ngen,1])
  call putview(1)
  call putview(2)
  if (nstop == 0) ierr=nf_close(ncid)
  return
end subroutine pltf_init

subroutine psurfs
!     Select the surfaces for the arrays in velocity space
  use input_m
  use mesh_m
  use surf_m
  use plot_m
  integer :: ll
  if (npsurf > 0) return
  do ll=1,lrors
    if (mplot(ll) == "disabled") cycle
    npsurf=npsurf+1
    ipsurf(ll)=npsurf
  enddo
  return
end subroutine psurfs

subroutine tlists
!     Set the lists of time steps
  use input_m
  integer :: i, k
  do i=0,nplota
    k=nstop
    if (i > 0) k=nplot(i)
!       n=0: only for one surface or CQLP, as always
    if (k > 0 .and. k <= nstop) call tadd(k,ltplot)
    k=nstop
    if (i > 0) k=nplt3d(i)
    if (k >= 0 .and. k <= nstop) call tadd(k,ltprof)
  enddo
  call tadd(0,ltprof)
  if (lrzmax == 1) call tadd(0,ltplot)
  return
end subroutine tlists

subroutine tadd(k,it)
!     Add step k to list it, in increasing order, if it is not there
  integer :: k, it
  if (any(jtl(1:mtl(it),it) == k)) return
  mtl(it)=mtl(it)+1
  jtl(mtl(it),it)=k
  call isort(jtl(1,it),mtl(it))
  return
end subroutine tadd

function itime(it) result(i)
!     Index of the present time step in list it, 0 if it is not there
  use surf_m
  integer :: it, i
  do i=mtl(it),1,-1
    if (jtl(i,it) == n) return
  enddo
  i=0
  return
end function itime

subroutine pltf_def(id)
!     Dimensions and variables, for file id, which is in define mode. The
!     switches of the input for plots choose the large arrays.
  use param_m
  use const_m
  use input_m
  use solver_m
  use mesh_m
  use species_m
  use cqlp_m
  use equil_m
  use freya_m
  use source_m
  use urf_m
  include 'netcdf.inc'
  integer :: id
  integer :: i, k, m
  logical :: lvec
  character(60) :: tdim
  if (noplots == "enabled1") return
  ncid=id
  call psurfs
  call tlists
  call pltf_input(1)

  call ddef('two',2,'twodim')
  call ddef('pitch',iymax,'ydimf')
  call ddef('u',jx,'xdimf')
  call ddef('gen',ngen,'gen_species_dim')
  call ddef('species',ntotal,'species_dim')
  call ddef('rho',lrzmax,'r0dim')
  call ddef('surf',lrors,'rdim')
  call ddef('hist',nonch,'tdim')
  call ddef('pol',lz,'zdim')
  call ddef('psurf',npsurf)
  do i=1,ntl
    call ddef(tname(i),mtl(i))
    call vdef(tname(i)//'_n',tname(i),'time steps','')
  enddo
  call vdef('psurf','psurf','index in the main file of the surfaces plotted','')

!     Geometry
!     (without equilibrium file, solr is only set for psimodel="spline")
  if (eqmod == "enabled" .or. psimodel == "spline") call ddef('orbit',lfield)
  if (ncontr > 1) call ddef('lcfs',ncontr)
  if (nlimiter > 1) call ddef('limiter',nlimiter)
  if (idim('orbit') > 0) call vdef('lorbit','rho','number of points in solr, solz','')
  call vdef('solr','orbit rho','R of the flux surfaces','cm')
  call vdef('solz','orbit rho','Z of the flux surfaces','cm')
  call vdef('rcontr','lcfs','R of the last closed surface','cm')
  call vdef('zcontr','lcfs','Z of the last closed surface','cm')
  call vdef('rlimiter','limiter','R of the limiter','cm')
  call vdef('zlimiter','limiter','Z of the limiter','cm')

!     Arrays in velocity space
  if (pltd == "df" .or. pltd == "df_color") call vdef('df', &
    'pitch u psurf gen plot','change of f in the time step, with transport','as f')
  if (nso > 0 .and. pltso /= "disabled") then
    tdim='pitch u psurf gen plot'
    if (pltso == "first" .or. pltso == "first_cl") tdim='pitch u psurf gen'
    call vdef('source',tdim,'particle source, bounce-averaged','f/s')
  endif
  if (transp == "enabled" .and. cqlpmod /= "enabled" .and. pltdrr /= "disabled") then
    tdim='pitch u psurf gen plot'
    if (pltdrr == "first" .or. pltdrr == "first_cl") tdim='pitch u psurf gen'
    call vdef('d_rr',tdim,'radial diffusion coefficient','cm**2/s')
  endif
  if (pltlos /= "disabled" .and. any(gone /= 0.d0)) &
    call vdef('gone','pitch u psurf gen', &
    'loss region: -1 lost in one transit, 0 confined','')
!     pltflux1(1:6) are the kinds of flux in tkind (7, Krook losses, has no
!     flux). pltvecc, pltvece and
!     pltvecrf apply only together with pltvecal.
  lvec=pltvecal /= "disabled"
  lkind(1)=lvec .or. pltstrm /= "disabled"
  lkind(2)=lvec .and. pltvecc /= "disabled"
  lkind(3)=lvec .and. pltvece /= "disabled"
  lkind(4)=lvec .and. pltvecrf /= "disabled"
  if (pltflux == "enabled") lkind=lkind .or. pltflux1(1:nkind) == 1.
  if (syncrad == "disabled") lkind(5)=.false.
  if (bremsrad == "disabled" .and. all(torloss(1:ngen) == "disabled")) &
    lkind(6)=.false.
  if (urfmod == "disabled" .and. rdcmod == "disabled" .and. &
    vlfmod == "disabled" .and. vlhmod == "disabled") lkind(4)=.false.
  do i=1,nkind
    if (.not.lkind(i)) cycle
    call vdef('gflux_'//trim(tkind(i)),'pitch u psurf gen plot', &
      '-x**2*(flux in x) at (i,j+1/2), '//trim(tkind(i)),'')
    call vdef('hflux_'//trim(tkind(i)),'pitch u psurf gen plot', &
      '-x*sin(y)*(flux in theta) at (i+1/2,j), '//trim(tkind(i)),'')
  enddo
  if (ngen > 1 .and. pltprpp == "enabled" .and. &
    (flemodel == "pol" .or. flemodel == "fsa")) then
!       The file has it for the last species: fl
    call ddef('upar',jfl,'xlm_dim')
    call vdef('fpar','upar psurf gen plot','distribution in u_par, on the '// &
      'mesh xl, with integral the midplane density','cm**-3')
  endif
  if (pltdn /= "disabled" .and. negyrg > 0 .and. cqlpmod /= "enabled") then
    call ddef('erange',negyrg)
    call vdef('densz','pol erange psurf gen plot', &
      'density along the orbit in ranges of energy','cm**-3')
    call vdef('eegy','erange two psurf gen','limits of the ranges','keV')
    call vdef('jegy','erange two psurf gen','limits, index in x','')
  endif
  if (vlfmod == "enabled" .or. vlhmod == "enabled") then
    call ddef('mode',mrfn)
    call vdef('vlfb','pitch u psurf mode', &
      'RF diffusion coefficient, models vlf and vlh','as urfb in the RF files')
  elseif (urfmod /= "disabled" .and. plturfb /= "disabled" .and. &
    cqlpmod /= "enabled") then
!       The files _krfNNN.nc have only the first harmonic of each wave type,
!       and there is none for a type with the ray file of the type before
!       (irffile="combine2" in urfread, which is not known yet)
    m=0
    do k=1,mrf
      do i=1,nharms(k)
        m=m+1
        lvec=i > 1
        if (ngen >= 2 .and. k > 1) lvec=lvec .or. rffile(k) == rffile(k-1)
        if (.not.lvec) cycle
        numode=numode+1
        jumode(numode)=m
      enddo
    enddo
  endif
  if (numode > 0) then
!       As in those files: last step, or all steps for netcdfshort="longer_b"
    call ddef('mode',mrfn)
    call ddef('umode',numode)
    tdim='pitch u psurf umode'
    if (netcdfshort == "longer_b") tdim='pitch u psurf umode plot'
    call vdef('urfb',tdim,'RF diffusion coefficient, harmonics that are '// &
      'not in the RF files','as urfb there')
    call vdef('urfb_mode','umode','number of the RF mode','')
  endif
  call vdef('mode_species','mode','general species of the RF mode','')
  if (rdcmod /= "disabled") call ddef('rdc',nrdc)
  call vdef('rdc_species','rdc','general species of the RF coefficients in file _rdc.n.nc','')
  call vdef('vflux','u psurf gen plot','net flux in u, tau_ei/n*dn/dt','')

!     Time traces
  call vdef('power_dfdt','hist gen surf','power density from df/dt','W/cm**3')
  call vdef('rovsp','hist surf','resistivity/Spitzer','')

!     Radial profiles
  if (cqlpmod /= "enabled") then
    call vdef('dens_fsa','gen rho prof','density, flux-surface average','cm**-3')
    call vdef('dens_nl','gen surf prof','midplane density without the loss region', &
      'cm**-3')
    if (transp == "enabled") then
      call vdef('currv_','gen rho prof','current after velocity step','A/cm**2')
    endif
    if (kelecg == 0) call vdef('currtpz','rho prof', &
      'current of the general ions with electron screening','A/cm**2')
    if (frmodp == "enabled" .or. knockon /= "disabled") call vdef('sorpw_nbi', &
      'gen rho prof','NBI (or knock-on) power','W/cm**3')
    if (sigmamod == "enabled") then
      call ddef('reaction',4,'fourdim')
      call vdef('fuspwrm','reaction surf prof','fusion power, Maxwellian','W/cm**3')
!         The main file has it for the last step: fuspwrv, fuspwrvt
      if (any(jtl(1:mtl(ltprof),ltprof) > 0 .and. jtl(1:mtl(ltprof),ltprof) < nstop)) then
        call vdef('fuspwrv','reaction surf prof', &
          'fusion power of the distributions, before the last step','W/cm**3')
        call vdef('fuspwrvt','reaction prof','its volume integral','W')
      endif
    endif
  else
!       The main file has only the radial index
    call ddef('smesh',lsmax,'zdim')
    call vdef('lsindx','surf','index of these positions in z, bbpsi','')
    call vdef('solrs','surf','R along the field line','cm')
    call vdef('solzs','surf','Z along the field line','cm')
    call vdef('vth','species psurf plot','thermal velocity, sqrt(T/m)','cm/s')
    call ddef('power',13,'thirteendim')
    call vdef('powers_t','hist power gen surf', &
      'power density, terms as in powers','W/cm**3')
    call vdef('dens_t','hist gen surf','density','cm**-3')
    call vdef('energy_t','hist gen surf','energy','keV')
    call vdef('curr_t','hist gen surf','parallel current density','A/cm**2')
    call vdef('consn_t','hist surf','error of particle conservation','')
    call vdef('denpar','species smesh prof','density','cm**-3')
    call vdef('enrgypa','species smesh prof','energy','keV')
  endif

!     Beam birth points, sight lines
  if (frmodp == "enabled" .and. nfrplt > 0) then
    call ddef('birth',nfrplt)
    call ddef('birthc',7)
    call vdef('birth','birth birthc gen prof', &
      'some birth points of the beam: x,y,z,R (cm), vx,vy,vz (cm/s)','')
  endif
  call ddef('chord',nchord)
  if (softxry /= "disabled" .and. kelecg > 0) then
    call ddef('sxr_view',nv)
!       The main file has the spectra of the first and the last step, or of all
    if (softxry /= "ncdf_all" .and. lrzmax >= 3 .and. &
      any(jtl(1:mtl(ltprof),ltprof) > 0 .and. jtl(1:mtl(ltprof),ltprof) < nstop)) then
      call ddef('sxr_en',nen,'nendim')
      call vdef('eflux','sxr_en sxr_view prof', &
        'X-ray spectra between the first and the last step','ergs/cm**2/sec/ster/eV')
    endif
  endif
  if (npa_diag /= "disabled") call ddef('npa_view',nv_npa)
  do i=1,2
    call vdef(tview(i)//'_r','chord '//tview(i)//'_view','R along the sight line','cm')
    call vdef(tview(i)//'_z','chord '//tview(i)//'_view','Z along the sight line','cm')
  enddo
  return
end subroutine pltf_def

subroutine pltf_input(iopt)
!     Text of the input file cqlinput, as a record of the run: define the
!     variable (iopt=1), write it (iopt=2).
  use input_m, only: pltinput
  include 'netcdf.inc'
  integer :: iopt
  integer :: ierr, iu, iv, m
  character(:), allocatable :: tin
  inquire(file='cqlinput',size=m)
  if (pltinput == "disabled" .or. m < 1) return
  if (iopt == 1) then
    call ddef('chars',m)
    ierr=nf_def_var(ncid,'plt_input',nf_char,1,[idim('chars')],iv)
    ierr=nf_put_att_text(ncid,iv,'long_name',29,'text of the namelist cqlinput')
  else
    ierr=nf_inq_varid(ncid,'plt_input',iv)
    if (ierr /= nf_noerr) return
    allocate(character(m) :: tin)
    open(newunit=iu,file='cqlinput',access='stream',form='unformatted', &
      status='old',action='read',iostat=ierr)
    if (ierr == 0) read(iu,iostat=ierr) tin
    if (ierr == 0) then
      ierr=nf_put_var_text(ncid,iv,tin)
      close(iu)
    else
      call warn('pltfile','cannot read cqlinput for the output file')
    endif
  endif
  return
end subroutine pltf_input

subroutine pltf_surf
!     Arrays in velocity space for surface l_, if it is one to be plotted.
!     All ranks call this, outside of parallel regions.
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use cqlp_m
  use diag_m
  use dist_m
  use equil_m
  use mpi_m
  use plot_m
  use solver_m
  use source_m
  use trans_m
  use urf_m
  use work_m
  include 'netcdf.inc'
  integer :: i, ip, j, k, lp
  logical :: l1, lso, lswap
  real(dp) :: g(iymax,jx), h(iymax,jx), s
  if (noplots == "enabled1") return
  lp=ipsurf(l_)
  if (lp == 0) return

  lso=nso > 0 .and. pltso /= "disabled"
  lswap=lso .or. pltflux == "enabled" .or. (n > 0 .and. &
    (pltvecal /= "disabled" .or. pltstrm /= "disabled"))
  if (lswap) call own_swap(1)

  if (transp /= "enabled") call pltf_df
  if (lroot) then
    ip=itime(ltplot)
    if (ldef('vth')) &
      call put('vth',vthpar(1:ntotal,ls_),[1,lp,ip],[ntotal,1,1])
    do k=1,ngen
      if (lso) then
        if (pltso /= "first" .and. pltso /= "first_cl") then
          call put2('source',source(1:iymax,1:jx,k,l_),[lp,k,ip])
        elseif (n >= nonso(1,1) .and. n <= noffso(1,1) .and. &
          (nso1 < 0 .or. nso1 == n)) then
          call put2('source',source(1:iymax,1:jx,k,l_),[lp,k])
          nso1=n
        endif
      endif
      l1=pltdrr == "first" .or. pltdrr == "first_cl"
      if (ldef('d_rr') .and. n >= nontran .and. n <= nofftran) then
        if (.not.l1) then
          call put2('d_rr',d_rr(1:iymax,1:jx,k,indxlr_),[lp,k,ip])
        elseif (ndrr1 < 0 .or. ndrr1 == n) then
          call put2('d_rr',d_rr(1:iymax,1:jx,k,indxlr_),[lp,k])
          ndrr1=n
        endif
      endif
      call put('vflux',vflux(1:jx,k,l_),[1,lp,k,ip],[jx,1,1,1])
      if (ldef('densz')) call put('densz',densz(1:lz,k,1:negyrg,lr_), &
        [1,1,lp,k,ip],[lz,negyrg,1,1,1])
      do i=1,nkind
        if (n == 0 .or. .not.lkind(i)) cycle
        call fluxes(i,k,g,h)
        call put2('gflux_'//trim(tkind(i)),g,[lp,k,ip])
        call put2('hflux_'//trim(tkind(i)),h,[lp,k,ip])
      enddo
      if (pltprpp == "enabled") call pltf_fpar(k,lp)

!       Distribution averaged over pitch angle and the flux surface, such that
!       integral(f_aveth*d(gamma)) is the density: for runaway.out
      if (iplot > 0 .and. iplot <= 5 .and. &
        (pltfvs == "enabled" .or. pltfofv == "enabled")) then
        do j=1,jx
          s=0.d0
          do i=1,iy_(l_)
            s=s+f(i,j,k,l_)*cynt2(i,l_)*vptb(i,lr_)
          enddo
          f_aveth(j,k,l_,iplot)=s/zmaxpsi(lr_)*x(j)*gamma(j)*cnorm2
        enddo
      endif
    enddo
    if (ldef('urfb')) then
      do i=1,numode
        k=jumode(i)
        if (netcdfshort == "longer_b") then
          call put2('urfb',urfb(1:iymax,1:jx,indxlr_,k),[lp,i,ip])
        else
          call put2('urfb',urfb(1:iymax,1:jx,indxlr_,k),[lp,i])
        endif
      enddo
    endif
  endif

  if (lswap) call own_swap(2)
  return
end subroutine pltf_surf

subroutine pltf_df
!     Change of f in the time step, for surface l_. For transp="enabled"
!     tdchief calls it, before tdtrfcop overwrites f_.
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use solver_m
  integer :: k
  if (n == 0 .or. ipsurf(l_) == 0 .or. .not.ldef('df')) return
  do k=1,ngen
    call put2('df',f(1:iymax,1:jx,k,l_)-f_(1:iymax,1:jx,k,l_), &
      [ipsurf(l_),k,itime(ltplot)])
  enddo
  return
end subroutine pltf_df

subroutine pltf_fpar(k,lp)
!     Distribution in u_par. fl is also an output in the main netCDF file,
!     where the last species remains, with a lower limit.
  use input_m
  use surf_m
  use plot_m
  use work_m
  integer :: k, lp
  integer :: it, m
  if (flemodel /= "pol" .and. flemodel /= "fsa") return
  if (lrz == 1) then
    call fle_pol("setup",0)
    if (cqlpmod /= "enabled") then
      call fle_pol("calc",1)  ! midplane
    else
      call fle_pol("calc",l_) ! position along the field line
    endif
  else
    call fle_fsa("setup")
    call fle_fsa("calc")
  endif
  it=itime(ltplot)
  call put('fpar',fl(1:jfl,l_),[1,lp,k,it],[jfl,1,1,1])
  m=2*((jfl+1)/2-1)
  fl(1:m,l_)=max(fl(1:m,l_),1.d-08*maxval(fl(1:m,l_)))
  return
end subroutine pltf_fpar

subroutine fluxes(kind,k,g,h)
!     Fluxes in velocity space from one part of the equation, as in
!     netcdfvec: g=-x**2*Gamma_x at (i,j+1/2), h=-x*sin(y)*Gamma_theta at
!     (i+1/2,j). kind is the index in tkind.
  use bsl_mod, only: bsl
  use bsu_mod, only: bsu
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use diag_m
  use dist_m
  use fpcoef_m
  use solver_m
  use trans_m
  use work_m
  integer :: kind, k
  real(dp) :: g(iymax,jx), h(iymax,jx)
  integer :: i, j
  real(dp) :: xrf

  include 'advnce.h'

  g=0.d0
  h=0.d0
  call bcast(da,zero,iyjxp1)
  call bcast(db,zero,iyjxp1)
  call bcast(dc,zero,iyjxp1)
  call bcast(dd,zero,iyp1jx)
  call bcast(de,zero,iyp1jx)
  call bcast(df,zero,iyp1jx)
  select case (kind)
  case (1)
    call coefstup(k)
  case (2)
    call coeffpad(k)
  case (3)
    if (abs(elecfld(lr_)) < 1.e-09) return
    call coefefad(k)
  case (4)
    xrf=0.
    if (n >= nonrf(k) .and. n < noffrf(k)) call coefrfad(k,xrf)
    if (xrf == 0.) return
  case (5)
    call coefsyad(k)
  case (6)
    call coefegad(k)
  end select
!     Coefficients at the points between the mesh points
  call coefmidv(da,1)
  call coefmidv(db,2)
  call coefmidv(dc,3)
  call coefmidt(dd,1)
  call coefmidt(de,2)
  call coefmidt(df,3)

  if (implct == "enabled") then
    do j=1,jx
      do i=1,iy_(l_)
        g(i,j)=gfi(i,j,k)
        h(i,j)=hfi(i,j)
      enddo
    enddo
  else
    temp1(0:iy+1,0:jx+1)=f_(0:iy+1,0:jx+1,k,l_)
    temp2(0:iy+1,0:jx+1)=fxsp(0:iy+1,0:jx+1,k,lfxsp_)
    do j=1,jx
      do i=1,iy_(l_)
        g(i,j)=gfu(i,j,k)
      enddo
    enddo
    temp1(0:iy+1,0:jx+1)=temp2(0:iy+1,0:jx+1)
    temp2(0:iy+1,0:jx+1)=f(0:iy+1,0:jx+1,k,l_)
    do j=1,jx
      do i=1,iy_(l_)
        h(i,j)=hfu(i,j)
      enddo
    enddo
  endif
  return
end subroutine fluxes

subroutine pltf_prof
!     Radial profiles, for the steps in list prof. Rank 0 only.
  use param_m
  use const_m
  use input_m
  use mesh_m
  use species_m
  use surf_m
  use cqlp_m
  use diag_m
  use equil_m
  use sigma_m
  use solver_m
  use source_m
  use sxr_m
  integer :: ip, k, l, lr
  real(dp) :: wk(ngen,max(lrzmax,lrors))
  if (ncid < 0) return
  ip=itime(ltprof)
  if (ip == 0) return
  lr=lrzmax

  if (cqlpmod == "enabled") then
    call put('denpar',denpar(1:ntotal,1:lsmax),[1,1,ip],[ntotal,lsmax,1])
    call put('enrgypa',enrgypa(1:ntotal,1:lsmax),[1,1,ip],[ntotal,lsmax,1])
    return
  endif
  do l=1,lr
    wk(:,l)=0.d0
    if (zmaxpsi(l) /= 0.d0) wk(:,l)=xlndn(1:ngen,l)/zmaxpsi(l)
  enddo
  call put('dens_fsa',wk,[1,1,ip],[ngen,lr,1])
  do l=1,lrors
    do k=1,ngen
      wk(k,l)=densnl(k,l)
    enddo
  enddo
  call put('dens_nl',wk,[1,1,ip],[ngen,lrors,1])
  if (n == 0) return

  call put('currv_',currv_(1:ngen,1:lr),[1,1,ip],[ngen,lr,1])
  call put('currtpz',currtpz(1:lr),[1,ip],[lr,1])
  call put('sorpw_nbi',sorpw_nbi(1:ngen,1:lr),[1,1,ip],[ngen,lr,1])
  if (ldef('fuspwrm')) call put('fuspwrm',fuspwrm(:,lrindx(1:lrors)),[1,1,ip],[4,lrors,1])
  if (n < nstop) then
    if (ldef('fuspwrv')) then
      call put('fuspwrv',fuspwrv(:,lrindx(1:lrors)),[1,1,ip],[4,lrors,1])
      call put('fuspwrvt',fuspwrvt,[1,ip],[4,1])
    endif
    if (ldef('eflux')) call put('eflux',eflux(1:nen,1:nv),[1,1,ip],[nen,nv,1])
  endif
  return
end subroutine pltf_prof

function densnl(k,ll) result(s)
!     Midplane density of f where no particles are lost
  use input_m
  use mesh_m
  use surf_m
  use dist_m
  use source_m
  integer :: k, ll
  integer :: i, j
  real(dp) :: s
  s=0.d0
  do j=1,jx
    do i=1,iy_(ll)
      if (gone(i,j,k,lgone(ll)) == 0.d0) s=s+f(i,j,k,ll)*cynt2(i,ll)*cint2(j)
    enddo
  enddo
  return
end function densnl

subroutine pltf_hist
!     Time traces, all times so far. Rank 0 only.
  use param_m
  use input_m
  use species_m
  use mesh_m
  use surf_m
  use diag_m
  include 'netcdf.inc'
  integer :: i, l, lp, m
  integer, parameter :: ient(13)=[-1,0,2,1,3,5,6,7,8,11,10,12,4] ! order of powers
  if (ncid < 0) return
  m=min(nch(1),nonch)
  do l=1,lrors
    call put('power_dfdt',pentr(1:m,1:ngen,9,l),[1,1,l],[m,ngen,1])
!       ntdstore has the index lr_ for rovsp, but l_ for CQLP
    lp=l
    if (cqlpmod /= "enabled") lp=lrindx(l)
    call put('rovsp',rovsp(1:m,lp),[1,l],[m,1])
    if (ldef('dens_t')) then
      do i=1,13
        call put('powers_t',pentr(1:m,1:ngen,ient(i),l),[1,i,1,l],[m,1,ngen,1])
      enddo
      call put('dens_t',pdens(1:m,1:ngen,l),[1,1,l],[m,ngen,1])
      call put('energy_t',pengy(1:m,1:ngen,l),[1,1,l],[m,ngen,1])
      call put('curr_t',pcurr(1:m,1:ngen,l),[1,1,l],[m,ngen,1])
      call put('consn_t',consnp(1:m,l),[1,l],[m,1])
    endif
  enddo
  return
end subroutine pltf_hist

subroutine pltf_beam(xpts,ypts,zpts,rpts,vx,vy,vz,ipts,frplt,k)
!     Birth points of the beam for species k: some of them into the file
!     for plots (frplt="enabled" or "plotwrit"), all into the text file
!     freya_points_species<k>.txt (frplt="plotwrit" or "write_op").
  use input_m
  use surf_m
  use mpi_m
  integer :: ipts, k
  real(dp) :: xpts(ipts),ypts(ipts),zpts(ipts),rpts(ipts)
  real(dp) :: vx(ipts),vy(ipts),vz(ipts)
  character(8) :: frplt
  integer :: i, iskip, m
  character(9) :: tsp
  if (.not.lroot) return
  if (noplots == "enabled1" .or. frplt == "disabled") return
  if (n > 0 .and. .not.any(nplt3d == n)) return

  if (frplt /= "write_op" .and. nfrplt > 0) then
    if (.not.allocated(birth)) allocate(birth(nfrplt,7,ngen))
    if (n /= nbirthn) birth=nf_fill()
    nbirthn=n
    iskip=1+ipts/nfrplt
    m=0
    do i=1,ipts,iskip
      m=m+1
      birth(m,:,k)=[xpts(i),ypts(i),zpts(i),rpts(i),vx(i),vy(i),vz(i)]
    enddo
    call put('birth',birth(:,:,k),[1,1,k,itime(ltprof)],[nfrplt,7,1,1])
  endif

  if (frplt == "plotwrit" .or. frplt == "write_op") then
    write(tsp,'(a,i1)') '_species',min(k,9)
    open(unit=19,file='freya_points'//trim(tsp)//'.txt',status="replace")
    write(19,1000) 'Freya birth points: pnt number,x,y,Z,R,vx,vy,vz (cgs)'
    do i=1,ipts
      write(19,1001) i,xpts(i),ypts(i),zpts(i),rpts(i),vx(i),vy(i),vz(i)
    enddo
    close(19)
  endif
1000 format(a)
1001 format(i7,1x,7ES12.4E2)
  return
end subroutine pltf_beam

subroutine pltf_view(is,xc,yc,zc,length,nview)
!     Sight lines of X-ray (is=1) or NPA (is=2): xc, yc, zc have length(i)
!     points of line i, one line after the other. nchord of them are kept.
  use input_m
  use mpi_m
  integer :: is, nview
  integer :: length(nview)
  real(dp) :: xc(*), yc(*), zc(*)
  integer :: i, j, m, m0
  if (.not.lroot .or. noplots == "enabled1") return
  if (allocated(vw(is)%r)) return
  allocate(vw(is)%r(nchord,nview),vw(is)%z(nchord,nview))
  vw(is)%r=nf_fill()
  vw(is)%z=nf_fill()
  m0=0
  do i=1,nview
    do j=1,nchord
      if (length(i) < 1) exit
      m=m0+1+nint(dble((j-1)*(length(i)-1))/dble(nchord-1))
      vw(is)%r(j,i)=sqrt(xc(m)**2+yc(m)**2)
      vw(is)%z(j,i)=zc(m)
    enddo
    m0=m0+length(i)
  enddo
  call putview(is)
  return
end subroutine pltf_view

subroutine putview(is)
  integer :: is
  if (.not.allocated(vw(is)%r)) return
  call put(tview(is)//'_r',vw(is)%r,[1,1],shape(vw(is)%r))
  call put(tview(is)//'_z',vw(is)%z,[1,1],shape(vw(is)%z))
  return
end subroutine putview

!     ------------------------- tools ---------------------------------

subroutine isort(ia,m)
  integer :: ia(*), m
  integer :: i, j, k
  do i=2,m
    k=ia(i)
    do j=i-1,1,-1
      if (ia(j) <= k) exit
      ia(j+1)=ia(j)
    enddo
    ia(j+1)=k
  enddo
  return
end subroutine isort

function nf_fill() result(v)
!     Value of what is not written, as in netcdf.inc for reals
  real(dp) :: v
  v=9.9692099683868690d+36
  return
end function nf_fill

subroutine ddef(name,length,main)
!     Dimension with this name in the calls of vdef: main, if the file has it
!     with this length, else a new one, plt_<name>
  include 'netcdf.inc'
  character(*) :: name
  character(*), optional :: main
  integer :: length
  integer :: id, ierr, m
  if (length < 1) return
  m=-1
  if (present(main)) then
    if (nf_inq_dimid(ncid,main,id) == nf_noerr) ierr=nf_inq_dimlen(ncid,id,m)
  endif
  if (m /= length) then
    ierr=nf_def_dim(ncid,'plt_'//name,length,id)
    if (ierr /= nf_noerr) call warn('pltfile','plt_'//name//': '//trim(nf_strerror(ierr)))
  endif
  ndim=ndim+1
  dimname(ndim)=name
  dimid(ndim)=id
  return
end subroutine ddef

function idim(name) result(id)
!     Dimension, -1 if it is not defined
  character(*) :: name
  integer :: id, i
  id=-1
  do i=1,ndim
    if (dimname(i) == name) id=dimid(i)
  enddo
  return
end function idim

subroutine vdef(name,dims,text,units)
!     Define a real variable. dims: names of the dimensions, the first one
!     changes fastest. If one does not exist, there is no such variable.
  include 'netcdf.inc'
  character(*) :: name, dims, text, units
  integer :: i, id(6), ierr, iv, m
  character(len(dims)+1) :: rest
  rest=dims
  m=0
  do while (len_trim(rest) > 0)
    i=index(rest,' ')
    m=m+1
    id(m)=idim(rest(1:i-1))
    if (id(m) < 0) return
    rest=rest(i+1:)
  enddo
  ierr=nf_def_var(ncid,'plt_'//name,nf_real,m,id,iv)
  if (ierr /= nf_noerr) then
    call warn('pltfile','plt_'//name//': '//trim(nf_strerror(ierr)))
    return
  endif
  ierr=nf_put_att_text(ncid,iv,'long_name',len(text),text)
  if (len(units) > 0) ierr=nf_put_att_text(ncid,iv,'units',len(units),units)
  return
end subroutine vdef

function ldef(name)
  include 'netcdf.inc'
  character(*) :: name
  integer :: iv
  logical :: ldef
  ldef=.false.
  if (ncid >= 0) ldef=nf_inq_varid(ncid,'plt_'//name,iv) == nf_noerr
  return
end function ldef

subroutine put(name,a,is,ic)
!     Write a, with first indices is and lengths ic, if the variable exists.
!     An index 0 (from itime) means: not at this time.
  include 'netcdf.inc'
  character(*) :: name
  real(dp) :: a(*)
  integer :: is(:), ic(:)
  integer :: ierr, iv
  if (ncid < 0 .or. any(ic < 1) .or. any(is < 1)) return
  if (nf_inq_varid(ncid,'plt_'//name,iv) /= nf_noerr) return
  ierr=nf_put_vara_double(ncid,iv,is,ic,a)
!     nf_erange: a number too large for 4 bytes; the others are written
  if (ierr /= nf_noerr .and. ierr /= nf_erange) call warn('pltfile','plt_'//name//': '// &
    trim(nf_strerror(ierr)))
  return
end subroutine put

subroutine puti(name,ia,is,ic)
  character(*) :: name
  integer :: ia(:), is(:), ic(:)
  call put(name,dble(ia),is,ic)
  return
end subroutine puti

subroutine put2(name,a,is)
!     Write an array (pitch, u) for the other indices is
  character(*) :: name
  real(dp) :: a(:,:)
  integer :: is(:)
  integer :: ic(size(is))
  ic=1
  call put(name,a,[1,1,is],[size(a,1),size(a,2),ic])
  return
end subroutine put2

end module pltfile_mod
