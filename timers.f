c
c
c     Wall-clock timers. [SF, 2026-12-27]
c
c     timers.h.  Timers nest: time inside an inner timer is counted in
c     the inclusive but not in the exclusive time of the outer one, so
c     exclusive times add up to the time of kt_total.
c     If code jumps out of a timed block, the next tmr_stop of an outer
c     timer also closes the inner one, and the event is counted and
c     reported by tmr_report.
c     tmr_report writes <mnemonic>_timing.csv, one line per timer and
c     MPI rank, with the peak memory of the rank.  audit/timing_report.py summarizes it.
c
      subroutine tmr_init
      implicit none
      include 'timers.h'
      integer*8 now
      tmr_excl=0.d0
      tmr_incl=0.d0
      tmr_flop=0.d0
      tmr_ncal=0.d0
      ktmr_deep=0
      ktmr_bad=0
      call system_clock(now,ktmr_rate)
      ktmr_last=now
      return
      end
c
c
      subroutine tmr_start(id)
      implicit none
      include 'timers.h'
      integer id, ko
      integer*8 now, krate
      call system_clock(now,krate)
      if (ktmr_deep.gt.0) then
        ko=ktmr_stk(ktmr_deep)
        tmr_excl(ko)=tmr_excl(ko)+dble(now-ktmr_last)/dble(krate)
      endif
      if (ktmr_deep.ge.ntmrstk) stop 'tmr_start: increase ntmrstk'
      ktmr_deep=ktmr_deep+1
      ktmr_stk(ktmr_deep)=id
      ktmr_tick(ktmr_deep)=now
      ktmr_last=now
      tmr_ncal(id)=tmr_ncal(id)+1.d0
      return
      end
c
c
      subroutine tmr_stop(id)
      implicit none
      include 'timers.h'
      integer id, ko, i, ifound
      integer*8 now, krate
      call system_clock(now,krate)
      ifound=0
      do i=ktmr_deep,1,-1
        if (ktmr_stk(i).eq.id) then
          ifound=i
          exit
        endif
      enddo
      if (ifound.eq.0) then  ! never started: ignore, but count it
        ktmr_bad=ktmr_bad+1
        return
      endif
      if (ifound.ne.ktmr_deep) ktmr_bad=ktmr_bad+1
      ko=ktmr_stk(ktmr_deep)
      tmr_excl(ko)=tmr_excl(ko)+dble(now-ktmr_last)/dble(krate)
      do i=ktmr_deep,ifound,-1
        ko=ktmr_stk(i)
        tmr_incl(ko)=tmr_incl(ko)+dble(now-ktmr_tick(i))/dble(krate)
      enddo
      ktmr_deep=ifound-1
      ktmr_last=now
      return
      end
c
c
      subroutine tmr_flops(id,flops)
c     Add flops operations to timer id.
      implicit none
      include 'timers.h'
      integer id
      real*8 flops
      tmr_flop(id)=tmr_flop(id)+flops
      return
      end
c
c
      subroutine tmr_flops_gbtrf(id,n,kl,ku,ipiv)
c     Operations done by dgbtrf, from the pivots it returned.
      implicit none
      integer id, n, kl, ku, ipiv(n), j, ju, km
      real*8 flops
      flops=0.d0
      ju=1
      do j=1,n
        km=min(kl,n-j)
        ju=max(ju,min(ipiv(j)+ku,n))
        flops=flops+dble(km)*(1.d0+2.d0*dble(ju-j))
      enddo
      call tmr_flops(id,flops)
      return
      end
c
c
c     Start/stop for the MPI blocks in mpi/mpins_par.f, which cannot
c     rely on timers.h being included where they are inserted.
      subroutine tmr_on_bcast
      include 'timers.h'
      call tmr_start(kt_mpibcast)
      end
      subroutine tmr_off_bcast
      include 'timers.h'
      call tmr_stop(kt_mpibcast)
      end
      subroutine tmr_on_send
      include 'timers.h'
      call tmr_start(kt_mpisend)
      end
      subroutine tmr_off_send
      include 'timers.h'
      call tmr_stop(kt_mpisend)
      end
      subroutine tmr_on_recv
      include 'timers.h'
      call tmr_start(kt_mpirecv)
      end
      subroutine tmr_off_recv
      include 'timers.h'
      call tmr_stop(kt_mpirecv)
      end
      subroutine tmr_on_barr
      include 'timers.h'
      call tmr_start(kt_mpibarr)
      end
      subroutine tmr_off_barr
      include 'timers.h'
      call tmr_stop(kt_mpibarr)
      end
c
c
      real*8 function peak_gb()
c     Largest memory use of this process so far, in GB, or 0 if the
c     system does not tell (Linux only).
      implicit none
      character*80 line
      integer ios, kb
      peak_gb=0.d0
      open(unit=57,file='/proc/self/status',status='old',iostat=ios)
      if (ios.ne.0) return
      do
        read(57,'(a)',iostat=ios) line
        if (ios.ne.0) exit
        if (line(1:6).eq.'VmHWM:') then
          read(line(7:index(line,'kB')-1),*) kb
          peak_gb=dble(kb)*1024.d0/1.d9
          exit
        endif
      enddo
      close(57)
      return
      end
c
c
      subroutine tmr_report
      implicit integer (i-n), real*8 (a-h,o-z)
      include 'param.h'
      include 'comm.h'
      include 'timers.h'
CMPIINSERT_INCLUDE
      character*9 tmr_names(ntimers)
      real*8 buf(5,ntimers),peak_gb
      real*8, allocatable :: bufall(:,:,:)
      data tmr_names /
     +  'total'    , 'init'     , 'iniequil' , 'inimesh'  , 'inisurf'  ,
     +  'step'     , 'profil'   , 'copyf'    , 'achiefn'  , 'source'   ,
     +  'cfpmaxw'  , 'cfpleg'   , 'cfpint'   , 'cfpsumm'  , 'cfpbavg'  ,
     +  'impavnc'  , 'coefstup' , 'coefmid'  , 'assemble' , 'dgbtrf'   ,
     +  'dgbtrs'   , 'ilut'     , 'gmres'    , 'unpack'   , 'tdtranspn',
     +  'ampfsoln' , 'frstup'   , 'freya'    , 'freyasou' , 'urfchief' ,
     +  'urfread'  , 'urfpack'  , 'urfdamp0' , 'urfdamp1' , 'urfdamp2' ,
     +  'urfb0'    , 'diagscal' , 'diagcoef' , 'diagimpd' , 'diagnde'  ,
     +  'efiter'   , 'tdtransp' , 'wptrans'  , 'diagtr'   , 'fusion'   ,
     +  'sxr'      , 'npa'      , 'plots'    , 'output'   , 'netcdf'   ,
     +  'mpibcast' , 'mpisend'  , 'mpirecv'  , 'mpibarr'  ,
     +  'lusymb'   /
      nranks=1
      myrank=0
CMPIINSERT_TIMER_RANK
      allocate(bufall(5,ntimers,nranks))
      do i=1,ntimers
        buf(1,i)=tmr_ncal(i)
        buf(2,i)=tmr_incl(i)
        buf(3,i)=tmr_excl(i)
        buf(4,i)=tmr_flop(i)
        buf(5,i)=0.d0
      enddo
      buf(5,1)=dble(ktmr_bad)
      buf(5,2)=peak_gb()
      bufall(:,:,1)=buf
CMPIINSERT_TIMER_GATHER
      if (myrank.eq.0) then
        WRITE(*,'(a,i4,a,f9.3,a,3f8.3)') ' ranks:',nranks,
     +    '  time (s):',tmr_incl(kt_total),
     +    '  peak memory (GB), least, most, sum over ranks:',
     +    minval(bufall(5,2,:)),maxval(bufall(5,2,:)),
     +    sum(bufall(5,2,:))
        open(unit=57,file=trim(mnemonic)//'_timing.csv',
     +    status='replace')
        WRITE(57,'(a)')
     +    'rank,timer,calls,inclusive_s,exclusive_s,flops,mismatches,'//
     +    'peak_gb'
        do ir=1,nranks
          do i=1,ntimers
            if (bufall(1,i,ir).gt.0.d0) then
              WRITE(57,100) ir-1,trim(tmr_names(i)),bufall(1,i,ir),
     +          bufall(2,i,ir),bufall(3,i,ir),bufall(4,i,ir),
     +          nint(bufall(5,1,ir)),bufall(5,2,ir)
            endif
          enddo
        enddo
        close(57)
      endif
 100  format(i0,',',a,',',f0.0,',',es15.8,',',es15.8,',',es15.8,',',i0,
     +  ',',f0.3)
      deallocate(bufall)
      return
      end
