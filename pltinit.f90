module pltinit_mod
  use netcdfrw2_mod, only: length_char
  implicit none
  private
  public :: pltinit

contains

subroutine pltinit
  use input_m
  use mesh_m
  use surf_m
  use mpi_m
  use work_m
  integer :: ier
!................................................................
!     Initiates PGPLOT
!................................................................

  integer :: pgopen

  integer :: PG_I, PG_L, PG_C1, PG_C2, PG_NC !YuP
  character(256) :: PG_VAL ! YuP[2020-06-29] changed 16 to 256

  if (.not.lroot) return
! make plots on mpirank.eq.0 only

  if (noplots == "enabled1") return

!      Remember, pgbeg should be integer
!      Remember, pgopen should be integer
  write(t_,1000) mnemonic(1:length_char(mnemonic))
1000 format(a,".ps/VCPS") !YuP: was /VPS (vertical black&white)
                       ! Use /VCPS for vertical Color pages
  ier=PGOPEN(t_)
  CALL PGSCI(1)
  CALL PGSLW(lnwidth)
  if (lserial) write(*,*) 'PLTINIT-1 ier=1 is OK: ier=',ier

  !YuP[2018-02-07] Added:
  !inquire PGPLOT general information: use PGQINF()
  !---------- First arg is the input:
  !'VERSION'     - version of PGPLOT software in use.
  !'STATE'       - status of PGPLOT ('OPEN' if a graphics device
  !                is open for output, 'CLOSED' otherwise).
  !'USER'        - the username associated with the calling program.
  !'NOW'         - current date and time (e.g., '17-FEB-1986 10:04').
  !'DEVICE'    * - current PGPLOT device or file.
  !'FILE'      * - current PGPLOT device or file.
  !'TYPE'      * - device-type of the current PGPLOT device.
  !'DEV/TYPE'  * - current PGPLOT device and type, in a form which
  !                is acceptable as an argument for PGBEG.
  !'HARDCOPY'  * - is the current device a hardcopy device? ('YES' or
  !                'NO').
  !'TERMINAL'  * - is the current device the user's interactive
  !                terminal? ('YES' or 'NO').
  !'CURSOR'    * - does the current device have a graphics cursor?
  !                ('YES' or 'NO').
  ! Two other arg. are outputs:
  CALL PGQINF('TYPE', PG_VAL, PG_L)
  write(*,*) 'PGPLOT device type: ', PG_VAL(1:PG_L)
  CALL PGQINF('DEVICE', PG_VAL, PG_L)
  write(*,*) 'PGPLOT device: ', PG_VAL(1:PG_L)
  CALL PGQINF('USER', PG_VAL, PG_L)
  write(*,*) 'PGPLOT user: ', PG_VAL(1:PG_L)
  CALL PGQINF('NOW', PG_VAL, PG_L)
  write(*,*) 'PGPLOT time now: ', PG_VAL(1:PG_L)

  !Inquire color index range:
  CALL PGQCIR(PG_C1, PG_C2)
  PG_NC = MAX(0, PG_C2-PG_C1+1)
  write(*,*) 'Number of color indices used for image: ', PG_NC
  ! On Yuri's PC: printed --   PG_NC=240
  IF (PG_NC < 8) THEN
    write(*,*) 'Not enough colors available on this device'
    STOP
  ELSE
    write(*,*)
  END IF

  return
end subroutine pltinit

end module pltinit_mod
