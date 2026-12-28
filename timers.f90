!     Report of the timers (timers_m.f90): tmr_report writes
!     <mnemonic>_timing.csv, one line per timer, MPI rank and thread, with the
!     peak memory of the rank. audit/timing_report.py summarizes it.
module timers_mod
  implicit none
  private
  public :: tmr_report

contains

real(dp) function peak_gb()
!     Largest memory use of this process so far, in GB, or 0 if the
!     system does not tell (Linux only).
  use param_m, only: dp
  character(80) :: line
  integer :: ios, kb
  peak_gb=0.d0
  open(unit=57,file='/proc/self/status',status='old',iostat=ios)
  if (ios /= 0) return
  do
    read(57,'(a)',iostat=ios) line
    if (ios /= 0) exit
    if (line(1:6) == 'VmHWM:') then
      read(line(7:index(line,'kB')-1),*) kb
      peak_gb=dble(kb)*1024.d0/1.d9
      exit
    endif
  enddo
  close(57)
  return
end function peak_gb

subroutine tmr_report
  use input_m
  use mesh_m
  use surf_m
  use mpi_m
  use threads_m
  use timers_m
  use param_m, only: dp
  integer :: i, ir, it
  character(9) :: tmr_names(ntimers)
  real(dp), allocatable :: buf(:,:,:), bufall(:,:,:,:)
  data tmr_names / &
    'total'    , 'init'     , 'iniequil' , 'inimesh'  , 'inisurf'  , &
    'step'     , 'profil'   , 'copyf'    , 'achiefn'  , 'source'   , &
    'cfpmaxw'  , 'cfpleg'   , 'cfpint'   , 'cfpsumm'  , 'cfpbavg'  , &
    'impavnc'  , 'coefstup' , 'coefmid'  , 'assemble' , 'dgbtrf'   , &
    'dgbtrs'   , 'ilut'     , 'gmres'    , 'unpack'   , 'tdtranspn', &
    'ampfsoln' , 'frstup'   , 'freya'    , 'freyasou' , 'urfchief' , &
    'urfread'  , 'urfpack'  , 'urfdamp0' , 'urfdamp1' , 'urfdamp2' , &
    'urfb0'    , 'diagscal' , 'diagcoef' , 'diagimpd' , 'diagnde'  , &
    'efiter'   , 'tdtransp' , 'wptrans'  , 'diagtr'   , 'fusion'   , &
    'sxr'      , 'npa'      , 'plots'    , 'output'   , 'netcdf'   , &
    'mpibcast' , 'mpisend'  , 'mpirecv'  , 'mpibarr'  , &
    'lusymb'   , 'thrwait'  , 'alloc'    , 'rdcmulti' , 'sigsetup' , &
    'gmsolve'  , 'gmmat'    , 'gmortho'  , 'gmcoarse' /
  allocate(buf(5,ntimers,nthreads),bufall(5,ntimers,nthreads,mpisize))
  !$omp parallel private(i,it)
  it=ithread()
  do i=1,ntimers
    buf(1,i,it)=tmr_ncal(i)
    buf(2,i,it)=tmr_incl(i)
    buf(3,i,it)=tmr_excl(i)
    buf(4,i,it)=tmr_flop(i)
    buf(5,i,it)=0.d0
  enddo
  buf(5,1,it)=dble(ktmr_bad)
  !$omp end parallel
  buf(5,2,:)=peak_gb()
  bufall(:,:,:,1)=buf
  call mpi_gather_r(buf,5*ntimers*nthreads,bufall)
  if (lroot) then
    write(*,'(a,i4,a,i4,a,f9.3,a,3f8.3)') ' ranks:',mpisize, &
      '  threads:',nthreads, &
      '  time (s):',tmr_incl(kt_total), &
      '  peak memory (GB), least, most, sum over ranks:', &
      minval(bufall(5,2,1,:)),maxval(bufall(5,2,1,:)), &
      sum(bufall(5,2,1,:))
    open(unit=57,file=trim(mnemonic)//'_timing.csv', &
      status='replace')
    write(57,'(a)') &
      'rank,thread,timer,calls,inclusive_s,exclusive_s,flops,'// &
      'mismatches,peak_gb'
    do ir=1,mpisize
      do it=1,nthreads
        do i=1,ntimers
          if (bufall(1,i,it,ir) > 0.d0) &
            write(57,100) ir-1,it-1,trim(tmr_names(i)), &
              bufall(1:4,i,it,ir),nint(bufall(5,1,it,ir)),bufall(5,2,it,ir)
        enddo
      enddo
    enddo
    close(57)
  endif
100 format(i0,',',i0,',',a,',',f0.0,',',es15.8,',',es15.8,',',es15.8,',',i0, &
    ',',f0.3)
  deallocate(bufall)
  return
end subroutine tmr_report

end module timers_mod
