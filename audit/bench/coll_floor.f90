! Floor of the collision sums in cfpcoefn.f (loops 360 and 410-460).
!   gfortran -O3 -march=native coll_floor.f90 -lopenblas -o coll_floor
!   OPENBLAS_NUM_THREADS=1 ./coll_floor [iy jx lz mx]
! For one surface, one field species and one target species it computes the six
! bounce-averaged coefficients twice: with the loops as they are in the code,
! and as matrix products
!   C(i,j) = sum over (l,m) of W(i,lm)*T(j,lm)
! where W holds the bounce weights times the Legendre functions (zero where the
! orbit does not reach l) and T the momentum integrals. Inputs are random, so
! only the operation pattern and the agreement of the results matter.
! It also times allocating and zeroing the band matrix as impavnc0 does.
program coll_floor
  implicit none
  integer, parameter :: r8 = kind(1.d0)
  integer :: iy, jx, lz, mx, i, ii, j, l, m, lm, k, rep, imx, n
  integer(8) :: c0, c1, cr
  character(20) :: arg
  real(r8), allocatable, dimension(:,:) :: ca, cb, cc, cd, ce, cf, ax, ay, tot, sinz
  real(r8), allocatable, dimension(:,:,:) :: ss, ssy, ssyy, old, new, tam
  real(r8), allocatable :: w(:,:), t(:,:), g(:), abd(:,:)
  integer, allocatable :: imax(:)
  real(r8) :: ts, tb, tn, x, y
  integer, parameter :: wt(7) = (/1, 1, 2, 3, 3, 4, 5/), tt(7) = (/2, 3, 4, 5, 4, 6, 7/), ct(7) = (/1, 2, 3, 4, 5, 6, 6/)
  iy = 300; jx = 600; lz = 60; mx = 3
  if (command_argument_count() == 4) then
    call get_command_argument(1, arg); read(arg, *) iy
    call get_command_argument(2, arg); read(arg, *) jx
    call get_command_argument(3, arg); read(arg, *) lz
    call get_command_argument(4, arg); read(arg, *) mx
  end if
  n = lz*(mx + 1)
  allocate(ca(iy,jx), cb(iy,jx), cc(iy,jx), cd(iy,jx), ce(iy,jx), cf(iy,jx))
  allocate(ax(iy,lz), ay(iy,lz), tot(iy,lz), sinz(iy,lz), imax(lz), g(jx))
  allocate(ss(iy,lz,0:mx), ssy(iy,lz,0:mx), ssyy(iy,lz,0:mx), tam(jx,2:7,n), old(iy,jx,6), new(iy,jx,6))
  call random_number(ax); call random_number(ay); call random_number(tot); call random_number(sinz)
  call random_number(ss); call random_number(ssy); call random_number(ssyy); call random_number(tam); call random_number(g)
  do l = 1, lz                                  ! orbits reach l up to imax(l); trapped ones fewer with l
    imax(l) = iy/2 - (l - 1)*(iy/2 - iy/5)/(lz - 1)
  end do
  call system_clock(c0, cr)
  old = 0; ts = 0; tb = 0
  do l = 1, lz
    ca = 0; cb = 0; cc = 0; cd = 0; ce = 0; cf = 0
    call system_clock(c0)
    do m = 0, mx
      lm = (l - 1)*(mx + 1) + m + 1
      do k = 1, imax(l)
        do ii = 0, 1
          i = k*ii - (iy + 1 - k)*(ii - 1)
          do j = 2, jx
            ca(i,j) = ca(i,j) + ss(i,l,m)*tam(j,2,lm)*g(j)
            cb(i,j) = cb(i,j) + ss(i,l,m)*tam(j,3,lm)*g(j)
            cc(i,j) = cc(i,j) + ssy(i,l,m)*tam(j,4,lm)*g(j)
            cd(i,j) = cd(i,j) + sinz(i,l)*ssy(i,l,m)*tam(j,5,lm)*g(j)
            ce(i,j) = ce(i,j) + sinz(i,l)*ssy(i,l,m)*tam(j,4,lm)*g(j)
            cf(i,j) = cf(i,j) + sinz(i,l)*(ss(i,l,m)*tam(j,6,lm) + ssyy(i,l,m)*tam(j,7,lm))*g(j)
          end do
        end do
      end do
    end do
    call system_clock(c1); ts = ts + real(c1 - c0, r8)/cr; c0 = c1
    do k = 1, imax(l)
      do ii = 0, 1
        i = k*ii - (iy + 1 - k)*(ii - 1)
        do j = 2, jx
          old(i,j,1) = old(i,j,1) + ax(i,l)*ca(i,j)
          old(i,j,2) = old(i,j,2) + ax(i,l)*cb(i,j)
          old(i,j,3) = old(i,j,3) + ax(i,l)*tot(i,l)*cc(i,j)
          old(i,j,4) = old(i,j,4) + ax(i,l)*ay(i,l)*cd(i,j)
          old(i,j,5) = old(i,j,5) + ax(i,l)*ay(i,l)*ce(i,j)
          old(i,j,6) = old(i,j,6) + ax(i,l)*ay(i,l)*tot(i,l)*cf(i,j)
        end do
      end do
    end do
    call system_clock(c1); tb = tb + real(c1 - c0, r8)/cr
  end do
  allocate(w(iy,n), t(jx,n))
  tn = 1d9
  do rep = 1, 5
    new = 0
    call system_clock(c0)
    do k = 1, 7
      do l = 1, lz
        do m = 0, mx
          lm = (l - 1)*(mx + 1) + m + 1
          do i = 1, iy
            if (min(i, iy + 1 - i) > imax(l)) then
              w(i,lm) = 0; cycle
            end if
            select case (wt(k))
            case (1); w(i,lm) = ax(i,l)*ss(i,l,m)
            case (2); w(i,lm) = ax(i,l)*tot(i,l)*ssy(i,l,m)
            case (3); w(i,lm) = ax(i,l)*ay(i,l)*sinz(i,l)*ssy(i,l,m)
            case (4); w(i,lm) = ax(i,l)*ay(i,l)*tot(i,l)*sinz(i,l)*ss(i,l,m)
            case (5); w(i,lm) = ax(i,l)*ay(i,l)*tot(i,l)*sinz(i,l)*ssyy(i,l,m)
            end select
          end do
          t(2:jx,lm) = tam(2:jx,tt(k),lm)*g(2:jx)
        end do
      end do
      call dgemm('n', 't', iy, jx - 1, n, 1.d0, w, iy, t(2,1), jx, 1.d0, new(1,2,ct(k)), iy)
    end do
    call system_clock(c1); tn = min(tn, real(c1 - c0, r8)/cr)
  end do
  x = maxval(abs(old - new))/maxval(abs(old))
  print '(a,4i5)', ' iy jx lz mx', iy, jx, lz, mx
  print '(a,f8.1,a,f8.1,a)', ' present loops: sum over m', ts*1e3, ' ms, bounce average', tb*1e3, ' ms'
  print '(a,f8.1,a,f6.1,a,f7.0,a,es8.1)', ' matrix products:         ', tn*1e3, ' ms (', 14.d0*iy*(jx - 1.d0)*n/tn/1e9, &
        ' GF/s), ratio', (ts + tb)/tn, ', max difference', x
  l = 3*(iy + 3) + 1; k = (iy/2 + iy/3)*jx
  call system_clock(c0)
  allocate(abd(l,k)); abd = 0
  call system_clock(c1); x = real(c1 - c0, r8)/cr; c0 = c1
  abd = 0; y = abd(l/2,k/2)
  call system_clock(c1)
  print '(a,f6.2,a,f6.3,a,f6.3,a)', ' band matrix', 8d-9*l*k, ' GB: first zeroing (page faults)', x, &
        ' s, second', real(c1 - c0, r8)/cr, ' s'
  c0 = c1; deallocate(abd); call system_clock(c1)
  print '(a,f6.3,a,es9.1)', ' freeing it', real(c1 - c0, r8)/cr, ' s', y
end program
