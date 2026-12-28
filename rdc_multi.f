c
c
      subroutine rdc_multi
      implicit integer (i-n), real*8 (a-h,o-z)
c
c     RF diffusion coefficients rdcb, rdcc, rdce, rdcf(iy,jx,nrdc,l_)
c     from the files of a full-wave or orbit code (AORSA, DC),
c     rdcmod="format1"/"aorsa": rdcfile(1:nrdc), or "format2":
c     du0u0_grid and one file du0u0_r### for each radius.
c
c     Every MPI rank reads the data of the surfaces which it owns (see
c     ownsurf.f) from the files. The data for one coefficient at one
c     radius (a plane, on a upar,uperp-grid) is read, clipped and
c     interpolated at a time, so that no more than one plane is in
c     memory. !SF[2026-12-27] Was: rank 0 read the complete files, and
c     sent them to all.
c
      include 'param.h'
      include 'comm.h'

      real*8, allocatable :: upar(:),uprp(:),rho_a(:),plane(:,:),
     +  tmp(:,:),buf(:),rin_med(:)
      real*8 vn(4)
      integer*8 nplane,nvals,nread,nleft,irec,ipos0,lcoef,lrec,lfile
      logical regular,need
      character*3 i_psi_index

      write(*,*) 'Begin rdc_multi'

      l1=l1own
      l2=min(l2own,lrz)
      allocate(rdcb(iy,jx,nrdc,l1:l2),rdcc(iy,jx,nrdc,l1:l2),
     +  rdce(iy,jx,nrdc,l1:l2),rdcf(iy,jx,nrdc,l1:l2),STAT=istat)
      if (istat.ne.0) call allocate_error("rdcb, sub rdc_multi",0,istat)
      rdcb=zero
      rdcc=zero
      rdce=zero
      rdcf=zero

 3310 format(1p6e18.10)
  309 format(10i10)

      do krf=1,nrdc

c.................................................................
c     Dimensions and grid
c.................................................................

      iunit=14
      if (rdcmod.eq.'format1' .or. rdcmod.eq.'aorsa') then
        open(unit=iunit,file=rdcfile(krf),status='old',iostat=kode,
     +     action='read',access='stream',form='formatted')
        if (kode.ne.0) then
          WRITE(*,*)
     +        'File rdcfile(krf) cannot be opened, rdcmod.ne.disabled'
          STOP
        endif
      else
c       format2: coding only set up for nrdc=1.
        open(unit=iunit,file='du0u0_grid',status='old',iostat=kode,
     +     action='read',access='stream',form='formatted')
        if (kode.ne.0) then
          WRITE(*,*)
     +     'File du0u0_grid cannot be opened, rdcmod.ne.disabled'
          STOP
        endif
      endif

      read (iunit, 309) n_uprp   !number of uprp points
      read (iunit, 309) n_upar   !number of upar points
      read (iunit, 309) n_psi    !number of radial points
      read (iunit, 3310) vc_cgs  !Max vel (or momentum-rest-mass,
                                 ! if relativistic) on the grid
      read (iunit, 3310) upar_min,upar_max  !Generally, -1. +1.
      uprp_min=0.d0
      uprp_max=upar_max  !Max uprp is assumed to = max upar.

      write(*,*)'rdc_multi: n_uprp,n_upar,n_psi',
     &                      n_uprp,n_upar,n_psi
      write(*,*)'rdc_multi: upar_min,upar_max,uprp_min,uprp_max',
     &                      upar_min,upar_max,uprp_min,uprp_max
      write(*,*)'rdc_multi: vc_cgs=',vc_cgs

c     Check enorm for rf full-wave data:
      vc_cgs2=vc_cgs*vc_cgs
      gammac=sqrt(1.d0+vc_cgs2/clite2)
      if ((gammac-1.d0).lt.1.e-6) then
         enormc=0.5d0*fmass(1)*(vc_cgs)**2/ergtkev
      else
         enormc=(gammac-1.d0)*fmass(1)*clite2/ergtkev
      endif
      write(*,*)'Enorm in rdc_multi, gammac =',enormc,gammac

c     The radial mesh of the data is assumed to be the same as (or
c     close to) the lrz surfaces, or, with istep=2, to have twice as
c     many points. Then every 2nd point is used.
c     Future modification: Interpolate to the cql3d radial mesh.
      istep=1
      if (n_psi.ne.lrz .and. int((n_psi+1.1)/2).eq.lrz) istep=2
      if (n_psi/istep.ne.lrz) then
         WRITE(*,*)'rdc_multi:  n_psi.ne.lrz'
         STOP
      endif

      nplane=int(n_uprp,8)*n_upar
      nvals=nplane*n_psi
      med_size4=4
      allocate(uprp(n_uprp),upar(n_upar),rho_a(n_psi),
     +  plane(n_uprp,n_upar),tmp(n_uprp,n_upar),buf(nplane+12),
     +  rin_med(2*med_size4+1),STAT=istat)
      if (istat.ne.0) call allocate_error("plane, sub rdc_multi",0,
     +  istat)

c     The velocity grids are assumed to be equi-spaced.  Renormalize
c     to account for possible vc_cgs.ne.vnorm
      xpar_max=upar_max*vc_cgs/vnorm
      xpar_min=upar_min*vc_cgs/vnorm
      xprp_max=uprp_max*vc_cgs/vnorm
      xprp_min=uprp_min*vc_cgs/vnorm
      dxpar=(xpar_max-xpar_min)/(n_upar-1)
      dxprp=(xprp_max-xprp_min)/(n_uprp-1)
      dxpdxp=dxpar*dxprp

c     To put the coefficients in code units
      vn(1)=vnorm4
      vn(2)=vnorm3
      vn(3)=vnorm3
      vn(4)=vnorm2

      rdc_cqlbmax=0.d0
      rdc_cqlfmax=0.d0
      rdc_cqlbmax1=0.d0
      rdc_cqlfmax1=0.d0

c.................................................................
c     Read the coefficients, and put them on the cql3d grid
c.................................................................

      if (rdcmod.eq.'format1' .or. rdcmod.eq.'aorsa') then

c       Normalized radius rho_a, uprp, upar (normalized to vc_cgs)
        read (iunit, 3310) (rho_a(i_psi), i_psi = 1, n_psi)
        read (iunit, 3310) (uprp(i_uprp), i_uprp = 1, n_uprp)
        read (iunit, 3310) (upar(i_upar), i_upar = 1,n_upar)
CMPIINSERT_IF_RANK_EQ_0
        WRITE(*,*)'rdc_multi w format1: n_psi,rho_a',
     +          n_psi,(rho_a(i_psi),i_psi=1,n_psi)
CMPIINSERT_ENDIF_RANK
        call setgrid

c       Then follow cqlb, cqlc, cqle, cqlf, each for all radii, with 6
c       values per line. If all lines have the usual length, each
c       plane can be read directly. This is so if the file has the
c       expected size, with 1 or 2 characters at the end of a line.
        inquire(unit=iunit,pos=ipos0,size=lfile)
        do lrec=109,110
          lcoef=nvals/6*lrec
          if (mod(nvals,6_8).ne.0) lcoef=lcoef+18*mod(nvals,6_8)
     +      +lrec-108
          regular=lfile.eq.ipos0-1+4*lcoef
          if (regular) exit
        enddo
        if (.not.regular) then
CMPIINSERT_IF_RANK_EQ_0
          WRITE(*,*)'rdc_multi: unusual line lengths in rdcfile, so',
     +      ' every MPI rank reads all of it'
CMPIINSERT_ENDIF_RANK
        endif

        do icoef=1,4
          nread=0
          nleft=0
          do i_psi=1,n_psi
            ll=i_psi/istep
            need=mod(i_psi,istep).eq.0 .and. ll.ge.l1 .and. ll.le.l2
            if (regular) then
              if (.not.need) cycle
              irec=(i_psi-1)*nplane/6
              ioff=(i_psi-1)*nplane-6*irec
              read(iunit,'()',advance='no',
     +          pos=ipos0+(icoef-1)*lcoef+irec*lrec)
              call rdc_read(iunit,buf,nplane+ioff,kode)
            else
c             Whole lines are read: keep what belongs to the next plane
              ioff=0
              if (nleft.gt.0) buf(1:nleft)=buf(nplane+1:nplane+nleft)
              nval=min((nplane-nleft+5)/6*6,nvals-nread)
              call rdc_read(iunit,buf(nleft+1),int(nval,8),kode)
              nread=nread+nval
              nleft=nleft+nval-nplane
            endif
            if (kode.ne.0) then
              WRITE(*,*)'rdc_multi: error reading rdcfile. krf,',
     +          'coefficient,radius=',krf,icoef,i_psi
              STOP
            endif
            if (need) call setplane(icoef,ll,ioff)
          enddo
        enddo
        close(iunit)

      else ! format2, from separate files

        close(iunit)
        do ll=l1,l2
          i_psi=istep*ll
          write(i_psi_index,'(i3.3)') i_psi
          open(unit=iunit,file='du0u0_r'//i_psi_index,status='old',
     +       iostat=kode,action='read',access='stream',form='formatted')
          if (kode.ne.0) then
            WRITE(*,*)
     +       'File du0u0_r### for i_psi=',i_psi,' cannot be opened'
            STOP
          endif
c         Normalized radius rho_a, uprp, upar (normalized to vc_cgs)
          read (iunit, 3310) rho_a(i_psi)
          read (iunit, 3310) (uprp(i_uprp), i_uprp = 1,n_uprp)
          read (iunit, 3310) (upar(i_upar), i_upar = 1,n_upar)
          WRITE(*,*)'rdc_multi w format2: i_psi,rho_a',
     +      i_psi,rho_a(i_psi)
          call setgrid
          do icoef=1,4
            call rdc_read(iunit,buf,nplane,kode)
            if (kode.ne.0) then
              WRITE(*,*)'rdc_multi: error reading du0u0_r###. ',
     +          'coefficient,radius=',icoef,i_psi
              STOP
            endif
            call setplane(icoef,ll,0)
          enddo
          close(iunit)
        enddo

      endif

      write(*,*)'rdc_multi: after read of rdcfile(krf), krf=',krf
      write(*,*)'rdc_multi: rdc_cqlbmax =',rdc_cqlbmax
      write(*,*)'rdc_multi: rdc_cqlfmax =',rdc_cqlfmax
      write(*,*)'rdc_multi: rdc_cqlbmax.1 =',rdc_cqlbmax1
      write(*,*)'rdc_multi: rdc_cqlfmax.1 =',rdc_cqlfmax1
      deallocate(uprp,upar,rho_a,plane,tmp,buf,rin_med)

c.................................................................
c     Symmetrize, and ensure parabolic equations
c.................................................................

      sum_pos_duu=0.d0
      sum_neg_duu=0.d0
      sum_pos_dtt=0.d0
      sum_neg_dtt=0.d0
      rdcbmax1=0.d0
      rdcbmax0=0.d0
      rdcbmax=0.d0
      do ll=l1,l2
        call tdnflxs(ll)
        do j=1,jx
          do i=1,iy
            rdcbmax1=max(rdcbmax1,rdcb(i,j,krf,ll))
            rdcb(i,j,krf,ll)=rdcscale(krf)*rdcb(i,j,krf,ll)
            rdcc(i,j,krf,ll)=rdcscale(krf)*rdcc(i,j,krf,ll)
            rdcf(i,j,krf,ll)=rdcscale(krf)*rdcf(i,j,krf,ll)
            rdce(i,j,krf,ll)=rdcscale(krf)*rdce(i,j,krf,ll)
c           Examining degree of non-parabolic diffusion coeffs:
c           sum pos and neg parts over mesh volumes.
c           [Could consider weighting by f/n, but the distns
c           are initially Maxwln, so might not want that.]
            sum_pos_duu= sum_pos_duu+cynt2(i,ll)*cint2(j)*
     +           max(zero,rdcb(i,j,krf,ll))
            sum_neg_duu= sum_neg_duu+cynt2(i,ll)*cint2(j)*
     +           min(zero,rdcb(i,j,krf,ll))
            sum_pos_dtt= sum_pos_dtt+cynt2(i,ll)*cint2(j)*
     +           max(zero,rdcf(i,j,krf,ll))
            sum_neg_dtt= sum_neg_dtt+cynt2(i,ll)*cint2(j)*
     +           min(zero,rdcf(i,j,krf,ll))
          enddo
        enddo

c..................................................................
c     Symmetrize about pi/2 in the trapped region.
c     !SF[2026-12-27] Was iy+1-i, wrong for surfaces with iy_(ll).lt.iy
c..................................................................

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

c.................................................................
c     Modifying coeffs to ensure parabolic diffusion coeffs
c.................................................................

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
               if (rdcc(i,j,krf,ll).eq.zero .or.
     +             rdce(i,j,krf,ll).eq.zero .or.
     +             rdcc(i,j,krf,ll)*rdce(i,j,krf,ll).lt.zero) then
                  rdcc(i,j,krf,ll)=zero 
                  rdce(i,j,krf,ll)=zero 
               endif
c     Further ensuring have parabolic equations.
               ! Ensure that  rdcb*rdcf-rdcc*rdce =0 !-YuP: =0 or >0 ??
               B0F0= rdcb(i,j,krf,ll)*rdcf(i,j,krf,ll)
               C0E0= rdcc(i,j,krf,ll)*rdce(i,j,krf,ll)
               if (B0F0 .ne. zero) then
                  if (C0E0.gt.B0F0) then !-YuP: to enforce C0E0 =< B0F0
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

c..................................................................
c     Taper diffusion over last 10 points of velocity, 
c     if ineg="trunc_d"
c..................................................................

        if (ineg.eq."trunc_d") then
          if (jx.le.11) stop 'rdc_multi:  Need jx>11'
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

      write(*,*)'rdc_multi: krf=',krf,' rdcbmax.1 =',rdcbmax1
      write(*,*)'rdc_multi: krf=',krf,' sum_pos_duu,sum_neg_duu',
     +                      krf,sum_pos_duu,sum_neg_duu  
      write(*,*)'rdc_multi: sum_pos_dtt,sum_neg_dtt',
     +                      krf,sum_pos_dtt,sum_neg_dtt
      write(*,*)'rdc_multi: krf=',krf,' rdcbmax.2 =',rdcbmax0
      write(*,*)'rdc_multi: krf=',krf,' rdcbmax.3 =',rdcbmax

c.................................................................
c     Plotting diffusion coefficient
c.................................................................
      mrfn=1

      if (pltrdc.ne."disabled") then
        do ll=1,lrz
          call tdnflxs(ll)
          if (pltrdc.eq."one" .or. pltrdc.eq."enabled") then
            call rdc_bplt(1)
          else
            call rdc_bplt(krf)
          endif
        enddo
      endif

c.................................................................
c     Writing diffusion coefficient to netcdf file
c.................................................................

      if(rdc_netcdf.ne."disabled") then
         if (rdc_netcdf.eq."one" .or. rdc_netcdf.eq."enabled") then
            call netcdf_rdcb(1)
         else
            call netcdf_rdcb(krf)
         endif
      endif

      write(*,*)' END of rdc_multi'

      enddo ! krf=1,nrdc

      return

      contains

      subroutine setgrid
c     upar,uprp: normalized momentum-per-rest-mass at the minimum
c     B-field point. Normalization is adjusted to vnorm.
      do i=1,n_upar
         upar(i)=xpar_min+(i-1)*dxpar
      enddo
      do i=1,n_uprp
         uprp(i)=xprp_min+(i-1)*dxprp
      enddo
      end subroutine setgrid

      subroutine setplane(ic,ls1,io)
c     Coefficient ic (1 to 4 for b,c,e,f) at surface ls1, from
c     buf(io+1:io+nplane)
      real*8, dimension(:,:), pointer :: q

      do jp=1,n_upar
         do ip=1,n_uprp
            plane(ip,jp)=buf(io+ip+(jp-1)*n_uprp)/vn(ic)
         enddo
      enddo
      if (ic.eq.1) rdc_cqlbmax=max(rdc_cqlbmax,maxval(plane))
      if (ic.eq.4) rdc_cqlfmax=max(rdc_cqlfmax,maxval(plane))

c......................................................................
cBH110430:  For rdc_clipping='enabled',
cBH110430:  clip spikes in the diffusion coeffs which sometimes
cBH110430:  occur at the trapped passing boundary.
cBH110430:  Clipping is according to "Running Median Filters and 
cBH110430:  a General Despiker", John R. Evans, Bull. Seismological
cBH110430:  Soc. Amer. (1982).
cBH110430:  If a peak exceeds trim1*median(2*med_size+1 neighbors),
cBH110430:  trim it.
c......................................................................

      if (rdc_clipping .eq. 'enabled') then
         trim1=5.     ! Trimming factor Dij. Recommended: 4-5
         med_size=2   ! number of diff coeff values on either
                      ! side of the median value.
                      ! Recommend 2 for Duu,Dup,Dpu;  4 for Dpp
         if (ic.eq.4) med_size=med_size4 ! For Dpp from DC (i.e., cqlf)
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
               if (abs(plane(j,i)).gt.abs(trim1*out_med)) 
     +              plane(j,i)=out_med
            enddo
         enddo
      endif

c  Invert the order of upar coord, if rdc_upar_sign.lt.0.
c  This is required for DC originated coeffs, since upar in DC is 
c  pos in dirn of B-field,  but in cql3d, upar is positive when
c  in toroidal dirn.
c  For AORSA diffusion coeffs, evidently upar pos is in accord with
c  with cql3d, so use rdc_upar_sign=+1., regardless of btor in eqdsk.
c  We assume here that upar grid is symmetric about parallel vel 0.

      if (rdc_upar_sign.lt.0.d0) then
         tmp=plane
         sgn=1.d0
         if (ic.eq.2 .or. ic.eq.3) sgn=-1.d0
         do jp=1,n_upar
            do ip=1,n_uprp
               plane(ip,n_upar+1-jp)=sgn*tmp(ip,jp)
            enddo
         enddo
      endif
      if (ic.eq.1) rdc_cqlbmax1=max(rdc_cqlbmax1,maxval(plane))
      if (ic.eq.4) rdc_cqlfmax1=max(rdc_cqlfmax1,maxval(plane))

c.................................................................
c     The momemtum-per-mass (velocity) dependent data is interpolated
c     on to the cql3d grids.
c     Divide through by factor symm=2., to account for
c     AORSA calc with bounce time from banana tip to banana tip,
c     whereas present up-down symmetric cql3d calc uses
c     bounce time from equatorial plane to banana tip.
c     (Bilinear interpolation may be preferable to other possibilities,
c     as it does not introduce spurious ringing oscillations;
c     continuity of derivatives does now appear to be a strong
c     consideration for diffusion coeffs. BH)
c.................................................................

      if (ic.eq.1) q=>rdcb(:,:,krf,ls1)
      if (ic.eq.2) q=>rdcc(:,:,krf,ls1)
      if (ic.eq.3) q=>rdce(:,:,krf,ls1)
      if (ic.eq.4) q=>rdcf(:,:,krf,ls1)
      do j=1,jx
         do i=1,iy
            xupar=x(j)*coss(i,ls1)
            xuprp=x(j)*sinn(i,ls1)
            if (xupar.lt.xpar_max .and. xupar.gt.xpar_min) then
               if (xuprp.lt.xprp_max .and. xuprp.ge.xprp_min) then
                  ipar=(xupar-xpar_min)/dxpar+1
                  iprp=(xuprp-xprp_min)/dxprp+1
                  w00=(upar(ipar+1)-xupar)*(uprp(iprp+1)-xuprp)/dxpdxp
                  w01=(upar(ipar+1)-xupar)*(xuprp-uprp(iprp))/dxpdxp
                  w10=(xupar-upar(ipar))*(uprp(iprp+1)-xuprp)/dxpdxp
                  w11=(xupar-upar(ipar))*(xuprp-uprp(iprp))/dxpdxp
                  q(i,j)=(w00*plane(iprp,ipar)
     +                     +w01*plane(iprp+1,ipar)
     +                     +w10*plane(iprp,ipar+1)
     +                     +w11*plane(iprp+1,ipar+1))/symm
               endif
            endif
         enddo
      enddo
      end subroutine setplane
      end


      real*8 function r8median(k,n,arr)
      implicit integer (i-n), real*8 (a-h,o-z)
c
c     Returns the kth smallest value in the array arr(1:n).
c     The input array will be rearranged to have this value
c     in location arr(k), with all smaller elements moved to
c     arr(1:k-1) (in arbitrary order) and all larger elements in
c     arr(k+1:n) (also in arbitrary order).
c     Thus, for odd n and k=n/2+1, arr(k) contains the median value.
c     Value arr(k) is returned in r8median.
c
      dimension arr(n)
      
      l=1
      ir=n
      
 1    if(ir-l .le. 1) then
         if(ir-l .eq. 1) then
            if(arr(ir) .lt. arr(l)) then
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
         if (arr(l+1) .gt. arr(ir)) then
            temp=arr(l+1)
            arr(l+1)=arr(ir)
            arr(ir)=temp
         endif
         if(arr(l) .gt. arr(ir)) then
            temp=arr(l)
            arr(l)=arr(ir)
            arr(ir)=temp
         endif
         if(arr(l+1).gt.arr(l)) then
            temp=arr(l+1)
            arr(l+1)=arr(l)
            arr(l)=temp
         endif
         i=l+1
         j=ir
         a=arr(l)

 3       continue
         i=i+1
         if(arr(i).lt.a) go to 3

 4       continue
         j=j-1
         if(arr(j) .gt. a) go to 4
         if(j .lt. i) go to 5
         temp=arr(i)
         arr(i)=arr(j)
         arr(j)=temp
         go to 3

 5       arr(l)=arr(j)
         arr(j)=a
         if(j .ge. k) ir=j-1
         if(j .le. k) l=i
      endif
      go to 1

      end
      
