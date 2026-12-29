! Deposition of neutral beams (NFREYA of ONETWO): follows the particles of all beams of one
! species, and gives their birth points as ions.
!
!SF[2026-12-29] The particles are divided over ranks and threads (frpart.f90). Every rank
! has all results at the end, the same for any number of ranks and threads.
module freya_mod
  use error_m, only: run_error, txt
  use frpart_mod, only: nbatch, part_collect, part_range, rstart, rstream
  use nbstop_mod, only: nbstop
  use zfreya_mod, only: beamline, inject, neutralized, plasmabox, rotate, sorspt1
  implicit none
  private
  public :: freya

  integer, parameter :: nv = 8                  ! numbers for each particle, see follow
  integer, parameter :: miss = -1, stopped = -2, cutoff = -3    ! instead of a zone

contains

subroutine freya(ipts,mi,mj,rin,rmax,zmin,zmax,ib1,ib2)
  use param_m
  use fr_input_m
  use fr_m, psi => p
  use input_m, only: nconteq
  use mpi_m
  use threads_m
  integer, intent(out) :: ipts                  ! number of birth points
  integer, intent(in) :: mi, mj                 ! size of the mesh of the poloidal flux
  real(dp), intent(in) :: rin, rmax, zmin, zmax ! box around the plasma
  integer, intent(in) :: ib1, ib2               ! first and last beam

! Input: the variables of frsetup, and the profiles set by frstup. Output, in fr_m:
!     bion(ie,ib)     intensity of ion beam (particles/s), before the neutralizer
!     bneut(ie,ib)    intensity of neutral beam (particles/s), after it
!     pbeam(ie,ib)    beam power to aperture (w)
!     ebeam(ie,ib)    particle energy (kev)
!     fap(ie,ib)      fraction of the particles stopped by apertures
!     fwall(ie,ib)    fraction that goes through or past the plasma, or is born outside of
!                     psicutoff
!     hibrz(i,ie,ib)  normalized hot ion birth rate in zone i
!     xpts,ypts,zpts,rpts,vx,vy,vz(1:ipts)   birth points and velocities (cm, cm/s)
!     wpts(1:ipts)    particles/s for which each of them stands
  integer :: i, ib, ic, ie, izone, m, m1, m2, nc, np
  integer :: nlost(3), icomp(2,ke*kb), last(0:ke*kb)
  real(dp) :: bntot, bptorx, volume, xnorm, atwb
  real(dp) :: vbeam(ke,kb), smax(ke,kb)
  real(dp), allocatable :: slen(:,:,:), a(:,:)
  type(beamline) :: b(kb)
  type(plasmabox) :: g

! Power of the beams, with the efficiency of the neutralizer. bcur need not be given if
! bptor is: the currents are then changed below.
  bntot=0.
  do ib=ib1,ib2
    atwb=atw(ibion(ib))
    do ie=1,ke
      ebeam(ie,ib)=ebkev(ib)/ie
      vbeam(ie,ib)=1.384e6*sqrt(1.e3*ebeam(ie,ib)/atwb)
      bion(ie,ib)=0.625e19*fbcur(ie,ib)*bcur(ib)
      bneut(ie,ib)=ie*neutralized(ebeam(ie,ib)/atwb)*bion(ie,ib)
      pbeam(ie,ib)=ebeam(ie,ib)*bneut(ie,ib)/0.625e16
      bntot=bntot+bneut(ie,ib)
    enddo
    call setbeam(ib,b(ib))
  enddo
  if (.not.(bntot > 0.)) call run_error('freya','the beams have no current: see bcur and fbcur')

  g%rin=rin
  g%rmax=rmax
  g%zmin=zmin
  g%zmax=zmax
  g%mi=mi
  g%mj=mj
  g%nz=mfm1
  g%dri=(mi-1)/(xxx(mi)-xxx(1))
  g%dzi=(mj-1)/(yyy(mj)-yyy(1))
  g%psiax=potsid(1)
  g%dpsi=potsid(mf)-potsid(1)
! !SF[2026-12-27] The zones are those of eqpsi, on which frstup gives the profiles (see
! eqrhopsi): equal in flux, or with nconteq="psigrid" nearly equal in its square root
  g%lsqrt=nconteq == "psigrid"

! Stopping: inverse mean free path
  allocate(slen(mfm1,ke,ib1:ib2))
  do ib=ib1,ib2
    do ie=1,ke
      call nbstop(ebeam(ie,ib),atw(ibion(ib)),mfm1,nprim+nimp,atw,zne,zni,zte,zti,zzi, &
        slen(:,ie,ib))
      smax(ie,ib)=maxval(slen(:,ie,ib))
      if (lroot) write(*,'(a,i3,f9.3,a,2f9.3)') ' freya: beam, keV:',ib,ebeam(ie,ib), &
        ', mean free path (cm) on axis, shortest:',1./slen(1,ie,ib),1./smax(ie,ib)
    enddo
  enddo

! Particles last(ic-1)+1 to last(ic) belong to component ic: one energy of one beam
  nc=0
  last(0)=0
  do ib=ib1,ib2
    do ie=1,ke
      nc=nc+1
      icomp(:,nc)=[ie,ib]
      last(nc)=last(nc-1)+int(bneut(ie,ib)/bntot*npart)
    enddo
  enddo
  np=last(nc)

! Follow them
  allocate(a(nv,np))
  a=0.
  call part_range(np,m1,m2)
  !$omp parallel num_threads(nthreads) private(m)
  !$omp do schedule(dynamic)
  do m=m1,m2,nbatch
    call follow(m,min(m2,m+nbatch-1),a(:,m:min(m2,m+nbatch-1)))
  enddo
  !$omp end do nowait
  call threads_wait
  !$omp end parallel
  call part_collect('freya',nv,np,a)

! Count what became of them. Each must be in one of the zones or lost.
  volume=sum(psivol(1:mfm1))
  ipts=0
  do ic=1,nc
    ie=icomp(1,ic)
    ib=icomp(2,ic)
    nlost=0
    hibrz(:,ie,ib)=0.
    m1=ipts
    do m=last(ic-1)+1,last(ic)
      izone=nint(a(2,m))
      if (izone >= 1 .and. izone <= mfm1) then
        ipts=ipts+1
        hibrz(izone,ie,ib)=hibrz(izone,ie,ib)+1.
        xpts(ipts)=a(3,m)
        ypts(ipts)=a(4,m)
        zpts(ipts)=a(5,m)
        rpts(ipts)=sqrt(a(3,m)**2+a(4,m)**2)
        vx(ipts)=a(6,m)
        vy(ipts)=a(7,m)
        vz(ipts)=a(8,m)
      elseif (izone < 0 .and. izone >= cutoff) then
        nlost(-izone)=nlost(-izone)+1
      endif
    enddo
    np=last(ic)-last(ic-1)
    if (ipts-m1+sum(nlost) /= np) call run_error('freya','error in the program: of '//txt(np)// &
      ' particles, '//txt(ipts-m1)//' are born in the plasma and '//txt(sum(nlost))//' are lost')
    fap(ie,ib)=0.
    fwall(ie,ib)=0.
    if (np == 0) cycle
    fap(ie,ib)=nlost(-stopped)/dble(np)
    fwall(ie,ib)=(nlost(-miss)+nlost(-cutoff))/dble(np)
    if (ipts > m1) hibrz(1:mfm1,ie,ib)=hibrz(1:mfm1,ie,ib)*volume/((ipts-m1)*psivol(1:mfm1))
    wpts(m1+1:ipts)=1./np    ! times bneut, below
    if (lroot) write(*,'(a,2i3,a,5i9)') ' freya: beam, energy:',ib,ie, &
      ', particles, born in plasma, cut by apertures, not ionized, outside of psicutoff:', &
      np,ipts-m1,nlost(-stopped),nlost(-miss),nlost(-cutoff)
  enddo

! bptor is the power that passes the apertures
  do ib=ib1,ib2
    if (.not.(bptor(ib) > 0.)) cycle
    bptorx=sum((1.-fap(:,ib))*pbeam(:,ib))
    if (.not.(bptorx > 0.)) cycle
    xnorm=bptor(ib)/bptorx
    bion(:,ib)=xnorm*bion(:,ib)
    bneut(:,ib)=xnorm*bneut(:,ib)
    pbeam(:,ib)=xnorm*pbeam(:,ib)
  enddo

! !SF[2026-12-29] Weights. All particles counted the same, although bptor changes the
! current of each beam by another factor: the beams had wrong shares of the source.
  ipts=0
  do ic=1,nc
    do m=last(ic-1)+1,last(ic)
      if (nint(a(2,m)) < 1) cycle
      ipts=ipts+1
      wpts(ipts)=wpts(ipts)*bneut(icomp(1,ic),icomp(2,ic))
    enddo
  enddo

contains

subroutine follow(ma,me,a)
! Particles ma to me. a(1,m)=m, a(2,m) the zone or why it is lost, a(3:8,m) birth point and
! velocity
  integer, intent(in) :: ma, me
  real(dp), intent(out) :: a(nv,ma:me)
  integer :: ic, ie, ib, isourc, iz, m
  real(dp) :: p(3), v(3), pzone
  logical :: lost
  type(rstream) :: s
  ic=1
  do m=ma,me
    do while (m > last(ic))
      ic=ic+1
    enddo
    ie=icomp(1,ic)
    ib=icomp(2,ic)
    call rstart(s,ranseed,1,m-last(ic-1),ie,ib)
    call sorspt1(s,b(ib),vbeam(ie,ib),isourc,p,v)
    call rotate(b(ib),isourc,p,v,lost)
    if (lost) then
      iz=stopped
    else
      call inject(s,g,ki,psi,xxx,yyy,slen(:,ie,ib),smax(ie,ib),p,v,iz,pzone)
      if (iz == 0) then
        iz=miss
      elseif (psicutoff /= 0. .and. -pzone < psicutoff) then
        iz=cutoff
      endif
    endif
    a(1,m)=m
    a(2,m)=iz
    a(3:5,m)=p
    a(6:8,m)=v
  enddo
end subroutine follow

end subroutine freya

subroutine setbeam(ib,b)
! What sorspt1 and rotate need for beam ib
  use fr_input_m
  integer, intent(in) :: ib
  type(beamline), intent(out) :: b
  real(dp), parameter :: rad = 0.017453292519943296_dp
  character(8), parameter :: shapes(9) = [character(8) :: 's-circ','s-rect','s-vert', &
    's-horiz','b-circ','b-rect','b-vert','b-horiz','b-d3d']
  integer :: i
  real(dp) :: x, t
  b%circ=bshape(ib) == 'circ'
  b%lps=bshape(ib) == 'rect-lps'
  b%two=nsourc > 1
  b%height=bheigh(ib)
  b%width=bwidth(ib)
  b%hfoc=bhfoc(ib)
  b%vfoc=bvfoc(ib)
  b%hdiv=bhdiv(ib)*rad/sqrt(2._dp)
  b%vdiv=bvdiv(ib)*rad/sqrt(2._dp)
  b%frac=sfrac1(ib)
  b%naptr=naptr
  b%iatype=0
  do i=1,naptr
    b%iatype(i)=findloc(shapes,ashape(i,ib),1)    ! frset has checked that it is there
!   one source: its axis is that of the beam
    if (nsourc == 1 .and. b%iatype(i) <= 4) b%iatype(i)=b%iatype(i)+4
  enddo
  b%aheigh=aheigh(:,ib)
  b%awidth=awidth(:,ib)
  b%alen=alen(:,ib)
  b%hofset=bhofset(ib)
  b%vofset=bvofset(ib)
  b%blenp=blenp(ib)
  x=sqrt(bleni(ib)**2-bvofset(ib)**2)
  t=atan2(bvofset(ib),x)
  b%ct=cos(t)
  b%st=sin(t)
  t=atan2(bhofset(ib),x)
  b%ctp=cos(t)
  b%stp=sin(t)
  b%cv=cos(anglev(ib)*rad)
  b%sv=sin(anglev(ib)*rad)
  b%ch=cos(angleh(ib)*rad)
  b%sh=sin(angleh(ib)*rad)
  b%rpivot=rpivot(ib)
  b%zpivot=zpivot(ib)
end subroutine setbeam

end module freya_mod
