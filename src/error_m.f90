! Errors and warnings. All other files stop the run only through this module, except
! timers_m.f90 (used here) and lu_grid.f90 (also built alone), which have "error stop".
!
! run_error(where,text)        stop the run on all ranks, with exit status 1. It may be
!                              called from any rank and any thread.
! input_error(where,text)      a mistake in cqlinput: print and count it, and continue with
!                              the other checks. All ranks must call it.
! input_stop(where,text)       the same if other checks would not be safe: stop at once
! input_check                  stop if there were input errors
! warn(where,text[,info])      print a warning. text is the same each time; numbers that
!                              change go in info, which is printed for the first times only.
! warn_report                  at the end of the run: list all warnings again
! check_err(istatus,text)      stop if a netCDF call failed; text says file and variable
! nc_check(istatus,ncid,vid)   the same for a call with a variable of a file
! nc_var, nc_dim               find a variable, or the length of a dimension, in an input
!                              file, or stop
! nml_check(group,ios,msg)     stop if a namelist group of cqlinput could not be read. If it
!                              has variables that were removed, list them all.
! open_old(iunit,file,where)   open an existing file, or stop
! txt(x)                       a number, or some numbers, as text for a message
module error_m
  use param_m, only: dp
  use mpi_m, only: mpirank, mpisize, lroot, mpi_stop, mpi_gather_c
  use threads_m, only: nthreads, ithread
  use surf_m, only: n, l_
  implicit none
  private
  public :: run_error, input_error, input_stop, input_check, warn, warn_report
  public :: check_err, nc_check, nc_var, nc_dim, nml_check, open_old, txt

  integer, parameter :: mwarn = 100    ! different warnings that are kept
  integer, parameter :: minfo = 5      ! times for which info is printed
  integer, parameter :: lwarn = 240
  character(lwarn-1) :: twarn(mwarn) = ' '
  integer :: kwarn(mwarn) = 0          ! how often
  integer :: nwarn = 0, ninput = 0

  ! Variables that were removed, for nml_old. The same names are in python/update_cqlinput.py
  character(48), parameter :: told(2,13) = reshape([character(48) :: &
    'lh', 'use rftype(k)="lh"', &
    'ech', 'use rftype(k)="ec"', &
    'fw', 'use rftype(k)="fw"', &
    'lrzdiff', 'lrzmax > lrz switches this on', &
    'lsdiff', 'lsmax > ls switches this on', &
    'rzset', 'rya is used if it is given', &
    'scatmod', 'scatfrac is always used, default 1.', &
    'pellet', 'use imp_depos_method="pellet"', &
    'pellet_tstart', 'use tstart_imp', &
    'iexcit', 'there is one model of the beam stopping now', &
    'read_birth_pts', 'files of NUBEAM cannot be read any more', &
    'bsign', 'the sign of Btor is taken from the eqdsk', &
    'eqdskalt', 'no eqdsk file is written any more'], [2,13])
  character(*), parameter :: tunused = ' ' // &
    'a1rf a2rf acoefne acoefte ampferr asor b00_mirror beamon betalm ' // &
    'birth_pts_files btime call_ech call_fw call_lh constr contrmin droptol ' // &
    'ds_tk epar eper eqmodel eseswtch esfac f3d_format fe_tk fionx fow ' // &
    'fpsimodl gsla gslb hdepsmth i_orb_width ibcur ibcx iborb ibox ibslow ' // &
    'ichkpnt ichmod ieqbrurf ilorent inubpat ioutime ishot itime itrapfi iuser ' // &
    'iyoka izstrp kdene kdeni kdenz komodel kpress krad ksve ksvi ksvz lfil ' // &
    'lmidpln lnwidth lossfile machine manymat mf model_dens_nd0 mstate nameb ' // &
    'nbinject nbirth_pts nbirth_pts_files ncont ne_tk ngh ngl njte njti nkorfn ' // &
    'nlotp2 nlotp3 nlotp4 nlwritf nmu nouthx npat npfi npskip nptsorb nrfstep1 ' // &
    'nrfstep2 nrfzon nsteps_orb numby outorb partner plt3d pltend pltmag ' // &
    'pltpowe pltrdc pltrst pltsig pltvflu pltview precond read_data_filenames ' // &
    'relnub rfzone rmirror scm2 sellm1 sellm2 sem1 sem2 seppm1 seppm2 ' // &
    'special_calls src_nbi_e sthm1 szm1 szm2 timbplt veclnth vlfbes wrfe wrfi ' // &
    'xdebug xprpmax ylower yreset yupper zmax '

  interface txt
    module procedure txt_i, txt_r, txt_iv, txt_rv
  end interface txt

contains

subroutine run_error(where,text)
  character(*), intent(in) :: where, text
  call stop_all(where,text,.true.)
end subroutine run_error

subroutine stop_all(where,text,lplace)
  character(*), intent(in) :: where, text
  logical, intent(in) :: lplace   ! print the rank, thread, step and surface
  ! Only one thread gets in here, and the run ends before it leaves.
  !$omp critical (error_crit)
  ! An error that all ranks find is printed by rank 0, which then ends the others. If
  ! this rank is still there after the wait, rank 0 does not have this error.
  if (.not.lroot) call wait_s(2.d0)
  write(*,'(/a)') ' >>> ERROR in '//trim(where)//': '//trim(text)
  if (lplace .and. mpisize*nthreads > 1) &
    write(*,'(a)') '     MPI rank '//txt(mpirank)//', thread '//txt(ithread())
  if (lplace .and. l_ > 0) &
    write(*,'(a)') '     time step n='//txt(n)//', flux surface l_='//txt(l_)
  write(*,'(a/)') ' >>> CQL3D STOPPED WITH AN ERROR <<<'
  flush(6)
  call mpi_stop
  !$omp end critical (error_crit)
end subroutine stop_all

subroutine wait_s(seconds)
  use, intrinsic :: iso_fortran_env, only: int64
  real(dp), intent(in) :: seconds
  integer(int64) :: i0, i1, irate
  call system_clock(i0,irate)
  do
    call system_clock(i1)
    if (dble(i1-i0) > seconds*dble(irate)) exit
  enddo
end subroutine wait_s

subroutine input_error(where,text)
  character(*), intent(in) :: where, text
  ninput=ninput+1
  if (lroot) write(*,'(a)') ' >>> INPUT ERROR ('//trim(where)//'): '//trim(text)
end subroutine input_error

subroutine input_stop(where,text)
  character(*), intent(in) :: where, text
  call input_error(where,text)
  call input_check
end subroutine input_stop

subroutine input_check
  if (ninput > 0) call stop_all('cqlinput',txt(ninput)// &
    ' input error(s), listed above. The variables are described in cqlinput_help.',.false.)
end subroutine input_check

subroutine warn(where,text,info)
  character(*), intent(in) :: where, text
  character(*), intent(in), optional :: info
  character(lwarn-1) :: t
  integer :: i, k
  t=trim(where)//': '//text
  !$omp critical (warn_crit)
  do i=1,nwarn
    if (twarn(i) == t) exit
  enddo
  k=1
  if (i <= mwarn) then
    twarn(i)=t
    kwarn(i)=kwarn(i)+1
    k=kwarn(i)
    nwarn=max(nwarn,i)
  endif
  ! Warnings of the other ranks are printed by warn_report. Most are the same for all.
  if (lroot) then
    if (present(info)) then
      if (k <= minfo) write(*,'(a)') ' WARNING from '//trim(where)//': '//trim(text)// &
        ' '//trim(info)
      if (k == minfo) write(*,'(a)') '     (not printed again)'
    elseif (k == 1) then
      write(*,'(a)') ' WARNING from '//trim(where)//': '//trim(text)
    endif
  endif
  !$omp end critical (warn_crit)
end subroutine warn

subroutine warn_report
! All ranks call this, outside of parallel regions.
  character(lwarn), allocatable :: tall(:,:)
  character(lwarn) :: tsend(mwarn)
  integer :: i, j, ir, nother
  logical :: lnew
  ! The first character says whether the warning came more than once.
  do i=1,mwarn
    tsend(i)=merge('+',' ',kwarn(i) > 1)//twarn(i)
  enddo
  allocate(tall(mwarn,0:merge(mpisize-1,0,lroot)))
  tall(:,0)=tsend
  if (mpisize > 1) call mpi_gather_c(tsend,lwarn*mwarn,tall)
  if (.not.lroot) return
  nother=0
  do ir=0,mpisize-1
    do i=1,mwarn
      if (tall(i,ir)(2:) == ' ') exit
      lnew=.true.
      do j=0,ir-1
        if (any(tall(:,j)(2:) == tall(i,ir)(2:))) lnew=.false.
      enddo
      if (.not.lnew) cycle
      if (nother == 0) write(*,'(/a)') ' Warnings in this run (+ more than once):'
      nother=nother+1
      if (ir == 0) then
        write(*,'(1x,a)') tall(i,ir)(1:1)//' '//trim(tall(i,ir)(2:))
      else
        write(*,'(1x,a)') tall(i,ir)(1:1)//' '//trim(tall(i,ir)(2:))//' (MPI rank '//txt(ir)//')'
      endif
    enddo
  enddo
  if (nother == 0) write(*,'(/a)') ' No warnings in this run'
  if (nwarn == mwarn) write(*,'(a)') '   and maybe more: only '//txt(mwarn)//' are kept'
  write(*,*)
end subroutine warn_report

subroutine check_err(istatus,text)
  integer, intent(in) :: istatus
  character(*), intent(in) :: text
  include 'netcdf.inc'
  if (istatus /= NF_NOERR) call run_error('netCDF',trim(text)//': '//trim(NF_STRERROR(istatus)))
end subroutine check_err

subroutine nc_check(istatus,ncid,vid)
!     As check_err, for a call with variable vid of file ncid
  integer, intent(in) :: istatus, ncid, vid
  character(512) :: file, name
  integer :: l
  include 'netcdf.inc'
  if (istatus == NF_NOERR) return
  file='?'
  name='?'
  if (NF_INQ_PATH(ncid,l,file) == NF_NOERR) file=file(1:min(l,len(file)))
  if (NF_INQ_VARNAME(ncid,vid,name) /= NF_NOERR) name='?'
  call check_err(istatus,'file "'//trim(file)//'", variable "'//trim(name)//'"')
end subroutine nc_check

subroutine nc_var(ncid,name,vid)
!     Find a variable of an input file, which must have it
  integer, intent(in) :: ncid
  character(*), intent(in) :: name
  integer, intent(out) :: vid
  character(512) :: file
  integer :: l
  include 'netcdf.inc'
  if (NF_INQ_VARID(ncid,name,vid) == NF_NOERR) return
  file='?'
  if (NF_INQ_PATH(ncid,l,file) == NF_NOERR) file=file(1:min(l,len(file)))
  call run_error('netCDF','the file "'//trim(file)//'" has no variable "'//name//'"')
end subroutine nc_var

subroutine nc_dim(ncid,name,length)
!     The length of a dimension of an input file, which must have it
  integer, intent(in) :: ncid
  character(*), intent(in) :: name
  integer, intent(out) :: length
  character(512) :: file
  integer :: id, l
  include 'netcdf.inc'
  if (NF_INQ_DIMID(ncid,name,id) == NF_NOERR) then
    if (NF_INQ_DIMLEN(ncid,id,length) == NF_NOERR) return
  endif
  file='?'
  if (NF_INQ_PATH(ncid,l,file) == NF_NOERR) file=file(1:min(l,len(file)))
  call run_error('netCDF','the file "'//trim(file)//'" has no dimension "'//name//'"')
end subroutine nc_dim

subroutine nml_check(group,ios,msg)
! ios and msg are from a read of this group from cqlinput, which is unit 2. The compiler may
! name the variable before the wrong one, so the line where reading stopped is shown too.
  use, intrinsic :: iso_fortran_env, only: iostat_end
  character(*), intent(in) :: group, msg
  integer, intent(in) :: ios
  character(100) :: line
  integer :: ierr
  if (ios == 0) return
  call nml_old
  if (ios == iostat_end) call stop_all('cqlinput','no namelist &'//trim(group)// &
    ', or its end (/ or &end) is missing',.false.)
  line=' '
  backspace(2,iostat=ierr)
  if (ierr == 0) read(2,'(a)',iostat=ierr) line
  if (ierr /= 0) line='?'
  call stop_all('cqlinput','namelist &'//trim(group)//': '//trim(msg)// &
    '. Reading stopped in or before the line: '//trim(adjustl(line)),.false.)
end subroutine nml_check

subroutine nml_old
! Look through cqlinput (unit 2) for variables that were removed, and stop if there are any
  character(1000) :: line
  character(32) :: name
  character(1) :: quote, c
  character(len(tunused)+100) :: list
  integer :: i, j, k, nold, ierr
  logical :: lgroup, lseen(size(told,2))
  rewind(2,iostat=ierr)
  if (ierr /= 0) return
  nold=ninput
  quote=' '
  lgroup=.false.
  lseen=.false.
  list=' '
  do
    read(2,'(a)',iostat=ierr) line
    if (ierr /= 0) exit
    do i=1,len_trim(line)
      c=line(i:i)
      if (quote /= ' ') then
        if (c == quote) quote=' '
        line(i:i)=' '
      elseif (c == '!') then
        exit
      elseif (lgroup .and. (c == '"' .or. c == "'")) then
        quote=c
      elseif (c == '&' .or. c == '$') then
        j=i+scan(line(i+1:)//' ',' ,/')-1
        lgroup= index(' setup0 setup trsetup sousetup eqsetup rfsetup frsetup fsetup ', &
          ' '//lower(line(i+1:j))//' ') > 0
      elseif (c == '/') then
        lgroup=.false.
      elseif (c == '=' .and. lgroup) then
        k=len_trim(line(:i-1))                                  ! name, or name(...)
        if (k > 0) then
          if (line(k:k) == ')') k=len_trim(line(:index(line(:k),'(',back=.true.)-1))
        endif
        j=verify(line(:k),'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_', &
          back=.true.)
        name=lower(line(j+1:k))
        if (name == ' ') cycle
        do k=1,size(told,2)
          if (told(1,k) /= name .or. lseen(k)) cycle
          lseen(k)=.true.
          call input_error('cqlinput',trim(name)//' was removed: '//trim(told(2,k)))
        enddo
        if (index(tunused,' '//trim(name)//' ') > 0 .and. &
          index(list,' '//trim(name)//',') == 0) list=trim(list)//' '//trim(name)//','
      endif
    enddo
  enddo
  if (list /= ' ') call input_error('cqlinput','these variables had no effect, or only one '// &
    'possible value, and were removed: '//list(2:len_trim(list)-1))
  if (ninput > nold) call stop_all('cqlinput','this file is for an older version. '// &
    'python/update_cqlinput.py converts it: update_cqlinput.py cqlinput cqlinput_new',.false.)
end subroutine nml_old

function lower(text)
  character(*), intent(in) :: text
  character(len(text)) :: lower
  integer :: i
  lower=text
  do i=1,len(text)
    if (text(i:i) >= 'A' .and. text(i:i) <= 'Z') lower(i:i)=achar(iachar(text(i:i))+32)
  enddo
end function lower

subroutine open_old(iunit,file,where)
  integer, intent(in) :: iunit
  character(*), intent(in) :: file, where
  integer :: ios
  character(200) :: msg
  open(unit=iunit,file=file,status='old',iostat=ios,iomsg=msg)
  if (ios /= 0) call run_error(where,'cannot open the file "'//trim(file)//'": '//trim(msg))
end subroutine open_old

! (Assignment to an allocatable string is not possible here: the makefiles switch
! automatic allocation off.)
function txt_i(i) result(t)
  integer, intent(in) :: i
  character(:), allocatable :: t
  character(12) :: b
  write(b,'(i12)') i
  allocate(t,source=trim(adjustl(b)))
end function txt_i

function txt_r(r) result(t)
  real(dp), intent(in) :: r
  character(:), allocatable :: t
  character(14) :: b
  write(b,'(1pe14.5)') r
  allocate(t,source=trim(adjustl(b)))
end function txt_r

function txt_iv(i) result(t)
  integer, intent(in) :: i(:)
  character(:), allocatable :: t
  character(13*size(i)) :: b
  write(b,'(*(i12,1x))') i
  allocate(t,source=squeeze(b))
end function txt_iv

function txt_rv(r) result(t)
  real(dp), intent(in) :: r(:)
  character(:), allocatable :: t
  character(15*size(r)) :: b
  write(b,'(1p,*(e14.5,1x))') r
  allocate(t,source=squeeze(b))
end function txt_rv

function squeeze(b) result(t)
! One blank between numbers
  character(*), intent(in) :: b
  character(:), allocatable :: t
  character(len(b)) :: c
  integer :: i, k
  c=' '
  k=0
  do i=1,len(b)
    if (b(i:i) == ' ') then
      if (k == 0) cycle
      if (c(k:k) == ' ') cycle
    endif
    k=k+1
    c(k:k)=b(i:i)
  enddo
  allocate(t,source=trim(c))
end function squeeze

end module error_m
