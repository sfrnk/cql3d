module rdc_multi_mod
  use netcdfrf_mod, only: netcdf_rdcb
  use rdc_bplt_mod, only: rdc_bplt
  use rdc_read_mod, only: rdc_read
  use tdnflxs_mod, only: tdnflxs
  implicit none
  private
  public :: rdc_multi

contains

subroutine rdc_multi
  use const_m
  use input_m
  use mesh_m
  use surf_m
  use equil_m
  use urf_m
  use work_m
  use mpi_m
  use param_m, only: dp, i8
  integer :: i, i_psi, i_upar, i_uprp, icoef, ii, ioff, istat, istep, iunit, j, kode, &
    krf, l1, l2, ll, n_psi, n_upar, n_uprp, nval
  real(dp) :: b0f0, c0e0, dxpar, dxpdxp, dxprp, enormc, gammac, &
    rdcbmax, rdcbmax0, rdcbmax1, scaled, &
    sum_neg_dtt, sum_neg_duu, sum_pos_dtt, sum_pos_duu, upar_max, upar_min, uprp_max, &
    uprp_min, vc_cgs, vc_cgs2, xpar_max, xpar_min, xprp_max, xprp_min
!
!     RF diffusion coefficients rdcb, rdcc, rdce, rdcf(iy,jx,nrdc,l_)
!     from the files of a full-wave or orbit code (AORSA, DC),
!     rdcmod="format1"/"aorsa": rdcfile(1:nrdc), or "format2":
!     du0u0_grid and one file du0u0_r### for each radius.
!     An rdcfile can be text or binary, see doc/rdc_binary_format.md.
!     The first 8 characters of the file tell which it is.
!
!     Every MPI rank reads the data of the surfaces which it owns (see
!     ownsurf.f90) from the files. The data for one coefficient at one
!     radius (a plane, on a upar,uperp-grid) is read, clipped and
!     interpolated at a time, so that no more than one plane per thread
!     is in memory. !SF[2026-12-27] Was: rank 0 read the complete files, and
!     sent them to all.
!

  real(dp), allocatable :: upar(:),uprp(:),rho_a(:),plane(:,:), &
    tmp(:,:),buf(:)
  real(dp) :: vn(4),vmax(4)
  integer(i8) :: nplane,nvals,nread,nleft,irec,ipos,ipos0,lcoef,lrec,lfile
  integer :: iu, nzero
  logical :: lbin, regular
  character(3) :: i_psi_index
  character(8) :: magic

  if (lserial) write(*,*) 'Begin rdc_multi'

  l1=l1own
  l2=min(l2own,lrz)
  allocate(rdcb(iy,jx,nrdc,l1:l2),rdcc(iy,jx,nrdc,l1:l2), &
    rdce(iy,jx,nrdc,l1:l2),rdcf(iy,jx,nrdc,l1:l2),STAT=istat)
  if (istat /= 0) call allocate_error("rdcb, sub rdc_multi",0,istat)
  !$omp parallel do private(ll)
  do ll=l1,l2
    rdcb(:,:,:,ll)=zero
    rdcc(:,:,:,ll)=zero
    rdce(:,:,:,ll)=zero
    rdcf(:,:,:,ll)=zero
  enddo
  !$omp end parallel do

3310 format(1p6e18.10)
309 format(10i10)

  do krf=1,nrdc

!.................................................................
!     Dimensions and grid
!.................................................................

    iunit=14
    lbin=.false.
    if (rdcmod == 'format1' .or. rdcmod == 'aorsa') then
      open(unit=iunit,file=rdcfile(krf),status='old',iostat=kode, &
         action='read',access='stream',form='unformatted')
      if (kode == 0) then
        read(iunit,iostat=kode) magic
        lbin=kode == 0 .and. magic == 'CQLRDC01'
        if (.not.lbin) close(iunit)
      endif
    endif
    if (lbin) then
      kode=0   ! opened above
    elseif (rdcmod == 'format1' .or. rdcmod == 'aorsa') then
      open(unit=iunit,file=rdcfile(krf),status='old',iostat=kode, &
         action='read',access='stream',form='formatted')
      if (kode /= 0) then
        write(*,*) &
            'File rdcfile(krf) cannot be opened, rdcmod.ne.disabled'
        STOP
      endif
    else
!       format2: coding only set up for nrdc=1.
      open(unit=iunit,file='du0u0_grid',status='old',iostat=kode, &
         action='read',access='stream',form='formatted')
      if (kode /= 0) then
        write(*,*) &
          'File du0u0_grid cannot be opened, rdcmod.ne.disabled'
        STOP
      endif
    endif

    if (lbin) then
      read(iunit,iostat=kode) n_uprp,n_upar,n_psi,nzero, &
        vc_cgs,upar_min,upar_max
      inquire(unit=iunit,size=lfile)
      if (kode /= 0 .or. min(n_uprp,n_upar,n_psi) < 1 .or. nzero /= 0 .or. &
        lfile /= 48+8*(int(n_psi,i8)+n_uprp+n_upar) &
        +32*int(n_uprp,i8)*n_upar*n_psi) then
        write(*,*)'rdc_multi: wrong size or byte order of the binary file ', &
          trim(rdcfile(krf)),'. n_uprp,n_upar,n_psi,bytes=', &
          n_uprp,n_upar,n_psi,lfile
        STOP 'rdc_multi: see doc/rdc_binary_format.md'
      endif
    else
      read (iunit, 309) n_uprp   !number of uprp points
      read (iunit, 309) n_upar   !number of upar points
      read (iunit, 309) n_psi    !number of radial points
      read (iunit, 3310) vc_cgs  !Max vel (or momentum-rest-mass,
                                 ! if relativistic) on the grid
      read (iunit, 3310) upar_min,upar_max  !Generally, -1. +1.
    endif
    uprp_min=0.d0
    uprp_max=upar_max  !Max uprp is assumed to = max upar.

    if (lserial) write(*,*)'rdc_multi: n_uprp,n_upar,n_psi', &
                          n_uprp,n_upar,n_psi
    if (lserial) write(*,*)'rdc_multi: upar_min,upar_max,uprp_min,uprp_max', &
                          upar_min,upar_max,uprp_min,uprp_max
    if (lserial) write(*,*)'rdc_multi: vc_cgs=',vc_cgs

!     Check enorm for rf full-wave data:
    vc_cgs2=vc_cgs*vc_cgs
    gammac=sqrt(1.d0+vc_cgs2/clite2)
    if ((gammac-1.d0) < 1.e-6) then
      enormc=0.5d0*fmass(1)*(vc_cgs)**2/ergtkev
    else
      enormc=(gammac-1.d0)*fmass(1)*clite2/ergtkev
    endif
    if (lserial) write(*,*)'Enorm in rdc_multi, gammac =',enormc,gammac

!     The radial mesh of the data is assumed to be the same as (or
!     close to) the lrz surfaces, or, with istep=2, to have twice as
!     many points. Then every 2nd point is used.
!     Future modification: Interpolate to the cql3d radial mesh.
    istep=1
    if (n_psi /= lrz .and. int((n_psi+1.1)/2) == lrz) istep=2
    if (n_psi/istep /= lrz) then
      write(*,*)'rdc_multi:  n_psi.ne.lrz'
      STOP
    endif

    nplane=int(n_uprp,8)*n_upar
    nvals=nplane*n_psi
    allocate(uprp(n_uprp),upar(n_upar),rho_a(n_psi),STAT=istat)
    if (istat /= 0) call allocate_error("upar, sub rdc_multi",0, &
      istat)

!     The velocity grids are assumed to be equi-spaced.  Renormalize
!     to account for possible vc_cgs.ne.vnorm
    xpar_max=upar_max*vc_cgs/vnorm
    xpar_min=upar_min*vc_cgs/vnorm
    xprp_max=uprp_max*vc_cgs/vnorm
    xprp_min=uprp_min*vc_cgs/vnorm
    dxpar=(xpar_max-xpar_min)/(n_upar-1)
    dxprp=(xprp_max-xprp_min)/(n_uprp-1)
    dxpdxp=dxpar*dxprp

!     To put the coefficients in code units
    vn(1)=vnorm4
    vn(2)=vnorm3
    vn(3)=vnorm3
    vn(4)=vnorm2

    vmax=0.d0

!.................................................................
!     Read the coefficients, and put them on the cql3d grid
!.................................................................

    if (lbin) then

!       As below, but unformatted, and each plane has its fixed place
      read(iunit) rho_a,uprp,upar
      inquire(unit=iunit,pos=ipos0)
      close(iunit)
      if (lroot) write(*,*)'rdc_multi, binary file: n_psi,rho_a', &
              n_psi,(rho_a(i_psi),i_psi=1,n_psi)
      call setgrid

      !$omp parallel private(icoef,i_psi,ll,ipos,kode,iu,buf,plane,tmp) &
      !$omp&  reduction(max:vmax)
      allocate(plane(n_uprp,n_upar),tmp(n_uprp,n_upar),buf(nplane))
      open(newunit=iu,file=rdcfile(krf),status='old',action='read', &
        access='stream',form='unformatted')
      !$omp do collapse(2) schedule(dynamic)
      do icoef=1,4
        do i_psi=1,n_psi
          ll=i_psi/istep
          if (mod(i_psi,istep) /= 0 .or. ll < l1 .or. ll > l2) cycle
          ipos=ipos0+8*((icoef-1)*nvals+(i_psi-1)*nplane)
          read(iu,pos=ipos,iostat=kode) buf
          call readcheck
          call setplane(icoef,ll,0,buf,plane,tmp,vmax)
        enddo
      enddo
      !$omp end do
      close(iu)
      deallocate(plane,tmp,buf)
      !$omp end parallel

    elseif (rdcmod == 'format1' .or. rdcmod == 'aorsa') then

!       Normalized radius rho_a, uprp, upar (normalized to vc_cgs)
      read (iunit, 3310) (rho_a(i_psi), i_psi = 1, n_psi)
      read (iunit, 3310) (uprp(i_uprp), i_uprp = 1, n_uprp)
      read (iunit, 3310) (upar(i_upar), i_upar = 1,n_upar)
      if (lroot) write(*,*)'rdc_multi w format1: n_psi,rho_a', &
              n_psi,(rho_a(i_psi),i_psi=1,n_psi)
      call setgrid

!       Then follow cqlb, cqlc, cqle, cqlf, each for all radii, with 6
!       values per line. If all lines have the usual length, each
!       plane can be read directly. This is so if the file has the
!       expected size, with 1 or 2 characters at the end of a line.
      inquire(unit=iunit,pos=ipos0,size=lfile)
      do lrec=109,110
        lcoef=nvals/6*lrec
        if (mod(nvals,6_8) /= 0) lcoef=lcoef+18*mod(nvals,6_8) &
          +lrec-108
!         AORSA adds a line with the mass of the species, which is not used
        regular=lfile == ipos0-1+4*lcoef .or. &
          lfile == ipos0-1+4*lcoef+18+lrec-108
        if (regular) exit
      enddo
      if (.not.regular) then
        if (lroot) write(*,*)'rdc_multi: unusual line lengths in rdcfile, so', &
          ' every MPI rank reads all of it'
      endif

      close(iunit)

      if (regular) then
        !$omp parallel private(icoef,i_psi,ll,irec,ioff,ipos,kode,buf,plane,tmp) &
        !$omp&  reduction(max:vmax)
        allocate(plane(n_uprp,n_upar),tmp(n_uprp,n_upar),buf(nplane+12))
        !$omp do collapse(2) schedule(dynamic)
        do icoef=1,4
          do i_psi=1,n_psi
            ll=i_psi/istep
            if (mod(i_psi,istep) /= 0 .or. ll < l1 .or. ll > l2) cycle
            irec=(i_psi-1)*nplane/6
            ioff=(i_psi-1)*nplane-6*irec
            ipos=ipos0+(icoef-1)*lcoef+irec*lrec
            call rdc_read(rdcfile(krf),ipos,buf,nplane+ioff,kode)
            call readcheck
            call setplane(icoef,ll,ioff,buf,plane,tmp,vmax)
          enddo
        enddo
        !$omp end do
        deallocate(plane,tmp,buf)
        !$omp end parallel
      else
!         Whole lines are read: keep what belongs to the next plane
        allocate(plane(n_uprp,n_upar),tmp(n_uprp,n_upar),buf(nplane+12))
        ipos=ipos0
        do icoef=1,4
          nread=0
          nleft=0
          do i_psi=1,n_psi
            ll=i_psi/istep
            if (nleft > 0) buf(1:nleft)=buf(nplane+1:nplane+nleft)
            nval=min((nplane-nleft+5)/6*6,nvals-nread)
            call rdc_read(rdcfile(krf),ipos,buf(nleft+1),int(nval,8),kode)
            call readcheck
            nread=nread+nval
            nleft=nleft+nval-nplane
            if (mod(i_psi,istep) == 0 .and. ll >= l1 .and. ll <= l2) &
              call setplane(icoef,ll,0,buf,plane,tmp,vmax)
          enddo
        enddo
        deallocate(plane,tmp,buf)
      endif

    else ! format2, from separate files

      close(iunit)
      allocate(plane(n_uprp,n_upar),tmp(n_uprp,n_upar),buf(nplane+12))
      do ll=l1,l2
        i_psi=istep*ll
        write(i_psi_index,'(i3.3)') i_psi
        open(unit=iunit,file='du0u0_r'//i_psi_index,status='old', &
           iostat=kode,action='read',access='stream',form='formatted')
        if (kode /= 0) then
          write(*,*) &
            'File du0u0_r### for i_psi=',i_psi,' cannot be opened'
          STOP
        endif
!         Normalized radius rho_a, uprp, upar (normalized to vc_cgs)
        read (iunit, 3310) rho_a(i_psi)
        read (iunit, 3310) (uprp(i_uprp), i_uprp = 1,n_uprp)
        read (iunit, 3310) (upar(i_upar), i_upar = 1,n_upar)
        write(*,*)'rdc_multi w format2: i_psi,rho_a', &
          i_psi,rho_a(i_psi)
        inquire(unit=iunit,pos=ipos)
        close(iunit)
        call setgrid
        do icoef=1,4
          call rdc_read('du0u0_r'//i_psi_index,ipos,buf,nplane,kode)
          if (kode /= 0) then
            write(*,*)'rdc_multi: error reading du0u0_r###. ', &
              'coefficient,radius=',icoef,i_psi
            STOP
          endif
          call setplane(icoef,ll,0,buf,plane,tmp,vmax)
        enddo
      enddo
      deallocate(plane,tmp,buf)

    endif

    if (lserial) write(*,*)'rdc_multi: after read of rdcfile(krf), krf=',krf
    if (lserial) write(*,*)'rdc_multi: rdc_cqlbmax =',vmax(1)
    if (lserial) write(*,*)'rdc_multi: rdc_cqlfmax =',vmax(2)
    if (lserial) write(*,*)'rdc_multi: rdc_cqlbmax.1 =',vmax(3)
    if (lserial) write(*,*)'rdc_multi: rdc_cqlfmax.1 =',vmax(4)
    deallocate(uprp,upar,rho_a)

!.................................................................
!     Symmetrize, and ensure parabolic equations
!.................................................................

    sum_pos_duu=0.d0
    sum_neg_duu=0.d0
    sum_pos_dtt=0.d0
    sum_neg_dtt=0.d0
    rdcbmax1=0.d0
    rdcbmax0=0.d0
    rdcbmax=0.d0
    !$omp parallel do private(ll,i,j,ii,b0f0,c0e0,scaled) &
    !$omp&  reduction(max:rdcbmax,rdcbmax0,rdcbmax1) &
    !$omp&  reduction(+:sum_pos_duu,sum_neg_duu,sum_pos_dtt,sum_neg_dtt)
    do ll=l1,l2
      call tdnflxs(ll)
      do j=1,jx
        do i=1,iy
          rdcbmax1=max(rdcbmax1,rdcb(i,j,krf,ll))
          rdcb(i,j,krf,ll)=rdcscale(krf)*rdcb(i,j,krf,ll)
          rdcc(i,j,krf,ll)=rdcscale(krf)*rdcc(i,j,krf,ll)
          rdcf(i,j,krf,ll)=rdcscale(krf)*rdcf(i,j,krf,ll)
          rdce(i,j,krf,ll)=rdcscale(krf)*rdce(i,j,krf,ll)
!           Examining degree of non-parabolic diffusion coeffs:
!           sum pos and neg parts over mesh volumes.
!           [Could consider weighting by f/n, but the distns
!           are initially Maxwln, so might not want that.]
          sum_pos_duu= sum_pos_duu+cynt2(i,ll)*cint2(j)* &
               max(zero,rdcb(i,j,krf,ll))
          sum_neg_duu= sum_neg_duu+cynt2(i,ll)*cint2(j)* &
               min(zero,rdcb(i,j,krf,ll))
          sum_pos_dtt= sum_pos_dtt+cynt2(i,ll)*cint2(j)* &
               max(zero,rdcf(i,j,krf,ll))
          sum_neg_dtt= sum_neg_dtt+cynt2(i,ll)*cint2(j)* &
               min(zero,rdcf(i,j,krf,ll))
        enddo
      enddo

!..................................................................
!     Symmetrize about pi/2 in the trapped region.
!     !SF[2026-12-27] Was iy+1-i, wrong for surfaces with iy_(ll).lt.iy
!..................................................................

      do j=1,jx
        do i=itl,itu
          temp1(i,j)=rdcb(i,j,krf,ll)
          temp2(i,j)=rdcc(i,j,krf,ll)
          temp3(i,j)=rdce(i,j,krf,ll)
          temp4(i,j)=rdcf(i,j,krf,ll)
        enddo
      enddo
      do j=1,jx
        do i=itl,itu
          ii=iy_(ll)+1-i
          rdcb(i,j,krf,ll)=(temp1(i,j)+temp1(ii,j))*.5
          rdcc(i,j,krf,ll)=(temp2(i,j)-temp2(ii,j))*.5
          rdce(i,j,krf,ll)=(temp3(i,j)-temp3(ii,j))*.5
          rdcf(i,j,krf,ll)=(temp4(i,j)+temp4(ii,j))*.5
        enddo
      enddo

!.................................................................
!     Modifying coeffs to ensure parabolic diffusion coeffs
!.................................................................

      do j=1,jx
        do i=1,iy
           ! rdcb= Duu*|upar|*taub*u^2 /vnorm^4
           ! rdcf= Dtt*sin(theta)*|upar|*taub*u^2 /vnorm^2
           ! Diagonal diffusion elements should not be negative:
          rdcb(i,j,krf,ll)=max(rdcb(i,j,krf,ll),zero)
          rdcf(i,j,krf,ll)=max(rdcf(i,j,krf,ll),zero)
          ! rdcc= Dut*|upar|*taub*u^2 /vnorm^3
          ! rdce= Dtu*sin(theta)|upar|*taub*u^2 /vnorm^3
          ! Where one is zero, another must also be zero, and
          ! Dut=Dtu, so rdcc and rdce should have same sign:
          if (rdcc(i,j,krf,ll) == zero .or. &
              rdce(i,j,krf,ll) == zero .or. &
              rdcc(i,j,krf,ll)*rdce(i,j,krf,ll) < zero) then
            rdcc(i,j,krf,ll)=zero
            rdce(i,j,krf,ll)=zero
          endif
!     Further ensuring have parabolic equations.
          ! Ensure that  rdcb*rdcf-rdcc*rdce =0 !-YuP: =0 or >0 ??
          B0F0= rdcb(i,j,krf,ll)*rdcf(i,j,krf,ll)
          C0E0= rdcc(i,j,krf,ll)*rdce(i,j,krf,ll)
          if (B0F0 /= zero) then
            if (C0E0 > B0F0) then !-YuP: to enforce C0E0 =< B0F0
              scaled=sqrt(B0F0/C0E0)
              rdcc(i,j,krf,ll)=rdcc(i,j,krf,ll)*scaled
              rdce(i,j,krf,ll)=rdce(i,j,krf,ll)*scaled
            endif
            !-YuP: C0E0=0 => Should have rdcb*rdcf=0.
            !-YuP: Could be either rdcb=0 or rdcf=0
            !-YuP: How to choose? Leave Duu and Dtt as they are.
          else ! B0F0=0 => Should have rdcc*rdce=0.
             ! Dut=Dtu so that both should be zero:
            rdcc(i,j,krf,ll)=zero
            rdce(i,j,krf,ll)=zero
          endif
          rdcbmax0=max(rdcbmax0,rdcb(i,j,krf,ll))
        enddo ! i
      enddo ! j

!..................................................................
!     Taper diffusion over last 10 points of velocity,
!     if ineg="trunc_d"
!..................................................................

      if (ineg == "trunc_d") then
        if (jx <= 11) stop 'rdc_multi:  Need jx>11'
        do j=jx-11,jx
          do i=1,iy
            rdcb(i,j,krf,ll)=truncd(j)*rdcb(i,j,krf,ll)
            rdcc(i,j,krf,ll)=truncd(j)*rdcc(i,j,krf,ll)
            rdce(i,j,krf,ll)=truncd(j)*rdce(i,j,krf,ll)
            rdcf(i,j,krf,ll)=truncd(j)*rdcf(i,j,krf,ll)
          enddo
        enddo
      endif
      rdcbmax=max(rdcbmax,maxval(rdcb(:,:,krf,ll)))
    enddo ! ll
    !$omp end parallel do
    if (l2 >= l1) call tdnflxs(l2)

    if (lserial) write(*,*)'rdc_multi: krf=',krf,' rdcbmax.1 =',rdcbmax1
    if (lserial) write(*,*)'rdc_multi: krf=',krf,' sum_pos_duu,sum_neg_duu', &
                          krf,sum_pos_duu,sum_neg_duu
    if (lserial) write(*,*)'rdc_multi: sum_pos_dtt,sum_neg_dtt', &
                          krf,sum_pos_dtt,sum_neg_dtt
    if (lserial) write(*,*)'rdc_multi: krf=',krf,' rdcbmax.2 =',rdcbmax0
    if (lserial) write(*,*)'rdc_multi: krf=',krf,' rdcbmax.3 =',rdcbmax

!.................................................................
!     Plotting diffusion coefficient
!.................................................................
    mrfn=1

    if (pltrdc /= "disabled") then
      do ll=1,lrz
        call tdnflxs(ll)
        if (pltrdc == "one" .or. pltrdc == "enabled") then
          call rdc_bplt(1)
        else
          call rdc_bplt(krf)
        endif
      enddo
    endif

!.................................................................
!     Writing diffusion coefficient to netcdf file
!.................................................................

    if(rdc_netcdf /= "disabled") then
      if (rdc_netcdf == "one" .or. rdc_netcdf == "enabled") then
        call netcdf_rdcb(1)
      else
        call netcdf_rdcb(krf)
      endif
    endif

    if (lserial) write(*,*)' END of rdc_multi'

  enddo ! krf=1,nrdc

  return

contains

  subroutine setgrid
!     upar,uprp: normalized momentum-per-rest-mass at the minimum
!     B-field point. Normalization is adjusted to vnorm.
    do i=1,n_upar
      upar(i)=xpar_min+(i-1)*dxpar
    enddo
    do i=1,n_uprp
      uprp(i)=xprp_min+(i-1)*dxprp
    enddo
  end subroutine setgrid

  subroutine readcheck
    if (kode == 0) return
    write(*,*)'rdc_multi: error reading rdcfile. krf,', &
      'coefficient,radius=',krf,icoef,i_psi
    STOP
  end subroutine readcheck

  subroutine setplane(ic,ls1,io,buf,plane,tmp,vmax)
!     Coefficient ic (1 to 4 for b,c,e,f) at surface ls1, from
!     buf(io+1:io+nplane). Threads call this for different planes.
    integer :: ic, io, ls1
    real(dp) :: buf(*), plane(n_uprp,n_upar), tmp(n_uprp,n_upar), vmax(4)
    integer, parameter :: med_size4=4
    integer :: i, iimn, iimx, ip, j, jp, med_size, med_window, msp1
    real(dp) :: out_med, rin_med(2*med_size4+1), sgn, trim1

    do jp=1,n_upar
      do ip=1,n_uprp
        plane(ip,jp)=buf(io+ip+(jp-1)*n_uprp)/vn(ic)
      enddo
    enddo
    if (ic == 1) vmax(1)=max(vmax(1),maxval(plane))
    if (ic == 4) vmax(2)=max(vmax(2),maxval(plane))

!......................................................................
!BH110430:  For rdc_clipping='enabled',
!BH110430:  clip spikes in the diffusion coeffs which sometimes
!BH110430:  occur at the trapped passing boundary.
!BH110430:  Clipping is according to "Running Median Filters and
!BH110430:  a General Despiker", John R. Evans, Bull. Seismological
!BH110430:  Soc. Amer. (1982).
!BH110430:  If a peak exceeds trim1*median(2*med_size+1 neighbors),
!BH110430:  trim it.
!......................................................................

    if (rdc_clipping == 'enabled') then
      trim1=5.     ! Trimming factor Dij. Recommended: 4-5
      med_size=2   ! number of diff coeff values on either
                   ! side of the median value.
                   ! Recommend 2 for Duu,Dup,Dpu;  4 for Dpp
      if (ic == 4) med_size=med_size4 ! For Dpp from DC (i.e., cqlf)
      msp1=med_size+1
      med_window=2*med_size+1
      do j=1,n_uprp
        do i=1,n_upar
           ! min and max index of median window
          iimn= max(1,   i-med_size)       !limit at low i
          iimn =min(iimn,n_upar-med_window+1)  !limit at high i
          iimx= min(n_upar,i+med_size)     !limit at high i
          iimx= max(iimx,med_window)         !limit at low i
          !r8median gives median value out_med of rin_med
          ! r8median rearranges input
          rin_med(1:med_window)=plane(j,iimn:iimx)
          out_med=r8median(msp1,med_window,rin_med)
          if (abs(plane(j,i)) > abs(trim1*out_med)) &
               plane(j,i)=out_med
        enddo
      enddo
    endif

!  Invert the order of upar coord, if rdc_upar_sign.lt.0.
!  This is required for DC originated coeffs, since upar in DC is
!  pos in dirn of B-field,  but in cql3d, upar is positive when
!  in toroidal dirn.
!  For AORSA diffusion coeffs, evidently upar pos is in accord with
!  with cql3d, so use rdc_upar_sign=+1., regardless of btor in eqdsk.
!  We assume here that upar grid is symmetric about parallel vel 0.

    if (rdc_upar_sign < 0.d0) then
      tmp=plane
      sgn=1.d0
      if (ic == 2 .or. ic == 3) sgn=-1.d0
      do jp=1,n_upar
        do ip=1,n_uprp
          plane(ip,n_upar+1-jp)=sgn*tmp(ip,jp)
        enddo
      enddo
    endif
    if (ic == 1) vmax(3)=max(vmax(3),maxval(plane))
    if (ic == 4) vmax(4)=max(vmax(4),maxval(plane))

!.................................................................
!     The momemtum-per-mass (velocity) dependent data is interpolated
!     on to the cql3d grids.
!     Divide through by factor symm=2., to account for
!     AORSA calc with bounce time from banana tip to banana tip,
!     whereas present up-down symmetric cql3d calc uses
!     bounce time from equatorial plane to banana tip.
!     (Bilinear interpolation may be preferable to other possibilities,
!     as it does not introduce spurious ringing oscillations;
!     continuity of derivatives does now appear to be a strong
!     consideration for diffusion coeffs. BH)
!.................................................................

    if (ic == 1) call interp(rdcb(:,:,krf,ls1),ls1,plane)
    if (ic == 2) call interp(rdcc(:,:,krf,ls1),ls1,plane)
    if (ic == 3) call interp(rdce(:,:,krf,ls1),ls1,plane)
    if (ic == 4) call interp(rdcf(:,:,krf,ls1),ls1,plane)
  end subroutine setplane

  subroutine interp(q,ls1,plane)
    integer :: i, ipar, iprp, j, ls1
    real(dp) :: plane(n_uprp,n_upar)
    real(dp) :: w00, w01, w10, w11, xupar, xuprp
!     Interpolate plane to the cql3d grid of surface ls1
    real(dp), dimension(:,:) :: q
    do j=1,jx
      do i=1,iy
        xupar=x(j)*coss(i,ls1)
        xuprp=x(j)*sinn(i,ls1)
        if (xupar < xpar_max .and. xupar > xpar_min) then
          if (xuprp < xprp_max .and. xuprp >= xprp_min) then
            ipar=(xupar-xpar_min)/dxpar+1
            iprp=(xuprp-xprp_min)/dxprp+1
            w00=(upar(ipar+1)-xupar)*(uprp(iprp+1)-xuprp)/dxpdxp
            w01=(upar(ipar+1)-xupar)*(xuprp-uprp(iprp))/dxpdxp
            w10=(xupar-upar(ipar))*(uprp(iprp+1)-xuprp)/dxpdxp
            w11=(xupar-upar(ipar))*(xuprp-uprp(iprp))/dxpdxp
            q(i,j)=(w00*plane(iprp,ipar) &
                     +w01*plane(iprp+1,ipar) &
                     +w10*plane(iprp,ipar+1) &
                     +w11*plane(iprp+1,ipar+1))/symm
          endif
        endif
      enddo
    enddo
  end subroutine interp
end subroutine rdc_multi

real(dp) function r8median(k,n,arr)
  use param_m, only: dp
  integer :: k, n
  integer :: i, ir, j, l, mid
  real(dp) :: a, temp
!
!     Returns the kth smallest value in the array arr(1:n).
!     The input array will be rearranged to have this value
!     in location arr(k), with all smaller elements moved to
!     arr(1:k-1) (in arbitrary order) and all larger elements in
!     arr(k+1:n) (also in arbitrary order).
!     Thus, for odd n and k=n/2+1, arr(k) contains the median value.
!     Value arr(k) is returned in r8median.
!
  real(dp) :: arr(n)

  l=1
  ir=n

1 if(ir-l <= 1) then
    if(ir-l == 1) then
      if(arr(ir) < arr(l)) then
        temp=arr(l)
        arr(l)=arr(ir)
        arr(ir)=temp
      endif
    endif
    r8median=arr(k)
    return
  else
    mid=(l+ir)/2
    temp=arr(mid)
    arr(mid)=arr(l+1)
    arr(l+1)=temp
    if (arr(l+1) > arr(ir)) then
      temp=arr(l+1)
      arr(l+1)=arr(ir)
      arr(ir)=temp
    endif
    if(arr(l) > arr(ir)) then
      temp=arr(l)
      arr(l)=arr(ir)
      arr(ir)=temp
    endif
    if(arr(l+1) > arr(l)) then
      temp=arr(l+1)
      arr(l+1)=arr(l)
      arr(l)=temp
    endif
    i=l+1
    j=ir
    a=arr(l)

3   continue
    i=i+1
    if(arr(i) < a) go to 3

4   continue
    j=j-1
    if(arr(j) > a) go to 4
    if(j < i) go to 5
    temp=arr(i)
    arr(i)=arr(j)
    arr(j)=temp
    go to 3

5   arr(l)=arr(j)
    arr(j)=a
    if(j >= k) ir=j-1
    if(j <= k) l=i
  endif
  go to 1

end function r8median

end module rdc_multi_mod
