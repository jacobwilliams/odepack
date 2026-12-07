!> Benchmarks of the ODEPACK solvers: wall time per integration, with the
!! work done (steps, f and Jacobian evaluations) and a checksum of the
!! result, for problems of several kinds and sizes.
!!
!! * robertson: chemical kinetics, n = 3 (lsode, BDF, user Jacobian):
!!   the overhead per step.
!! * hires: plant physiology, n = 8 (lsode, BDF, internal Jacobian).
!! * vdp1000: Van der Pol, mu = 1000, n = 2 (lsoda: switching methods).
!! * dense: a stiff system with a full Jacobian (lsode, user Jacobian): the
!!   dense LU.
!! * bruss1d_band: the 1-D Brusselator, n = 2N (lsode, user Jacobian, banded
!!   with ml = mu = 2): the banded LU.
!! * diff2d_sparse, diff2d_band, diff2d_krylov: 2-D reaction-diffusion on an
!!   m x m grid, n = m^2 (lsodes with the sparsity given; lsode banded with
!!   ml = mu = m; lsodpk, GMRES with a Jacobi preconditioner).
!! * lsoda_*: robertson, hires, vdp1000, dense, bruss1d_band and diff2d_band
!!   again, all with lsoda (the same Jacobians, banded or full, and
!!   tolerances as above): the cases of bench/scipy_lsoda.py, which runs
!!   them with SciPy's LSODA (`pixi run bench-scipy` compares the two).
!!   And lsoda_robertson_fd and lsoda_dense_fd: robertson and dense with the
!!   internal full Jacobian, the cases of bench/libsoda/libsoda_bench.cpp
!!   with libsoda-cxx (`pixi run bench-libsoda`), which has no other.
!!
!! Each case is repeated until it has run for at least the minimum time (and
!! at least 3 times); the best and the median time of one integration are
!! reported. The statistics and the checksum (the RMS of the final y) are
!! those of the last run: a change in them means the solver did different
!! work, or computed a different result.
!!
!! Usage (pixi run bench, or bench-quick):
!!
!!     odepack_bench [--quick] [--min-time SECONDS] [--csv FILE] [FILTER]
!!
!! * `--quick`: the smallest size of each problem only, and a short minimum
!!   time (a smoke test).
!! * `--min-time`: the minimum time per case (default 0.5 s, 0.05 with
!!   `--quick`).
!! * `--csv`: also write the results to FILE (compare two such files with
!!   bench/compare.py).
!! * FILTER: only the cases whose names contain it.
!!
!! (The problem sizes are in variables of this program, which the
!! user routines see: fine for a benchmark run on one thread, but see the
!! odepack module for how to give problem data to the routines in general.)
program odepack_bench
use, intrinsic :: iso_fortran_env, only: int64, output_unit, compiler_version, compiler_options
use odepack
implicit none

real(wp), parameter :: pi = acos(-1.0_wp)

! command line
logical                       :: quick = .false.
real(wp)                      :: min_time = -1.0_wp
character(len=:), allocatable :: csv_file, filter
integer                       :: csv = -1

! problem data (seen by the user routines)
integer               :: nd = 0            !! dense: the number of equations
real(wp), allocatable :: lam(:), cmat(:,:) !! dense: the decay rates and the coupling
integer               :: nb = 0            !! bruss1d: the number of grid points (n = 2 nb)
real(wp)              :: cb = 0.0_wp       !! bruss1d: alpha (nb+1)^2
integer               :: m = 0             !! diff2d: the grid is m x m (n = m^2)
real(wp)              :: cd = 0.0_wp       !! diff2d: D (m+1)^2

integer            :: k
integer, parameter :: dense_sizes(5) = [50, 100, 250, 500, 1000], bruss_band(2) = [500, 5000] ! (nd, nb)
integer, parameter :: diff_sizes(3) = [20, 50, 100], diff_band(3) = [20, 50, 100]             ! (m)
integer, parameter :: lsoda_dense(3) = [50, 100, 250], lsoda_bruss(1) = [500], lsoda_diff(2) = [20, 50]

call command_line()
if (min_time < 0.0_wp) min_time = merge(0.05_wp, 0.5_wp, quick)

write (output_unit, '(2A)') '# compiler: ', compiler_version()
write (output_unit, '(2A)') '# options:  ', compiler_options()
write (output_unit, '(A,I0,A,ES9.2,A)') '# real kind: ', storage_size(1.0_wp), ' bits; minimum time per case: ', &
    min_time, ' s'
write (output_unit, '(A)') ''
write (output_unit, '(A24,A8,A8,2A12,3A9,A16)') 'case', 'n', 'runs', 'best (s)', 'median (s)', 'steps', &
    'f', 'jac', 'checksum'
if (allocated(csv_file)) then
    open (newunit=csv, file=csv_file, status='replace', action='write')
    write (csv, '(2A)') '# compiler: ', compiler_version()
    write (csv, '(2A)') '# options: ', compiler_options()
    write (csv, '(A,I0)') '# real kind bits: ', storage_size(1.0_wp)
    write (csv, '(A)') 'case,n,runs,best_s,median_s,steps,f_evaluations,jacobian_evaluations,checksum'
end if

call bench('robertson', 3, run_robertson)
call bench('hires', 8, run_hires)
call bench('vdp1000', 2, run_vdp)
do k = 1, merge(1, size(dense_sizes), quick)
    call setup_dense(dense_sizes(k))
    call bench('dense', nd, run_dense)
end do
do k = 1, merge(1, size(bruss_band), quick)
    nb = bruss_band(k)
    call bench('bruss1d_band', 2*nb, run_bruss_band)
end do
do k = 1, merge(1, size(diff_sizes), quick)
    m = diff_sizes(k)
    call bench('diff2d_sparse', m*m, run_diff_sparse)
end do
do k = 1, merge(1, size(diff_band), quick)
    m = diff_band(k)
    call bench('diff2d_band', m*m, run_diff_band)
end do
do k = 1, merge(1, size(diff_sizes), quick)
    m = diff_sizes(k)
    call bench('diff2d_krylov', m*m, run_diff_krylov)
end do
! the same problems with lsoda (see bench/scipy_lsoda.py)
call bench('lsoda_robertson', 3, run_lsoda_robertson)
call bench('lsoda_hires', 8, run_lsoda_hires)
call bench('lsoda_vdp1000', 2, run_vdp)
do k = 1, merge(1, size(lsoda_dense), quick)
    call setup_dense(lsoda_dense(k))
    call bench('lsoda_dense', nd, run_lsoda_dense)
end do
! robertson and dense with the internal full Jacobian (the only one of
! libsoda-cxx: see bench/libsoda/libsoda_bench.cpp)
call bench('lsoda_robertson_fd', 3, run_lsoda_robertson_fd)
do k = 1, merge(1, size(lsoda_dense), quick)
    call setup_dense(lsoda_dense(k))
    call bench('lsoda_dense_fd', nd, run_lsoda_dense_fd)
end do
do k = 1, size(lsoda_bruss)
    nb = lsoda_bruss(k)
    call bench('lsoda_bruss1d_band', 2*nb, run_lsoda_bruss_band)
end do
do k = 1, merge(1, size(lsoda_diff), quick)
    m = lsoda_diff(k)
    call bench('lsoda_diff2d_band', m*m, run_lsoda_diff_band)
end do

if (csv /= -1) close (csv)

contains

!*****************************************************************************
! the driver

subroutine command_line()
    integer                       :: i, n, l
    character(len=:), allocatable :: a
    n = command_argument_count()
    i = 1
    do while (i <= n)
        a = arg(i)
        select case (a)
        case ('--quick')
            quick = .true.
        case ('--min-time')
            i = i + 1
            a = arg(i)
            read (a, *) min_time
        case ('--csv')
            i = i + 1
            csv_file = arg(i)
        case ('-h', '--help')
            write (output_unit, '(A)') 'usage: odepack_bench [--quick] [--min-time SECONDS] [--csv FILE] [FILTER]'
            stop
        case default
            l = len(a)
            if (l > 0) then
                if (a(1:1) == '-') error stop 'odepack_bench: unknown option '//a
            end if
            filter = a
        end select
        i = i + 1
    end do
end subroutine command_line

function arg(i) result(a)
    integer, intent(in)           :: i
    character(len=:), allocatable :: a
    integer                       :: l
    if (i > command_argument_count()) error stop 'odepack_bench: an option needs a value'
    call get_command_argument(i, length=l)
    allocate (character(len=l) :: a)
    call get_command_argument(i, a)
end function arg

subroutine bench(name, n, run)
    !! time run (one integration) until min_time has passed, and report
    character(len=*), intent(in) :: name
    integer, intent(in)          :: n
    interface
        subroutine run(y, st)
            import                             :: wp, ode_stats
            real(wp), allocatable, intent(out) :: y(:)
            type(ode_stats), intent(out)       :: st
        end subroutine run
    end interface
    integer, parameter    :: max_runs = 100000
    real(wp), allocatable :: times(:), y(:)
    type(ode_stats)       :: st
    integer(int64)        :: c0, c1, rate
    real(wp)              :: total, best, median, checksum
    integer               :: runs
    character(len=32)     :: label
    write (label, '(A,"(",I0,")")') name, n
    if (allocated(filter)) then
        if (index(label, filter) == 0) return
    end if
    allocate (times(max_runs))
    total = 0.0_wp
    runs = 0
    do while ((total < min_time .or. runs < 3) .and. runs < max_runs)
        call system_clock(c0, rate)
        call run(y, st)
        call system_clock(c1)
        runs = runs + 1
        times(runs) = real(c1 - c0, wp)/real(rate, wp)
        total = total + times(runs)
    end do
    best = minval(times(1:runs))
    median = median_of(times(1:runs))
    checksum = sqrt(sum(y**2)/size(y))
    write (output_unit, '(A24,I8,I8,2ES12.4,3I9,ES16.8)') trim(label), n, runs, best, median, st%steps, &
        st%f_evaluations, st%jacobian_evaluations, checksum
    flush (output_unit)
    if (csv /= -1) write (csv, '(A,",",I0,",",I0,2(",",ES12.5),3(",",I0),",",ES17.10)') trim(label), n, runs, &
        best, median, st%steps, st%f_evaluations, st%jacobian_evaluations, checksum
end subroutine bench

function median_of(x) result(md)
    real(wp), intent(in) :: x(:)
    real(wp)             :: md
    real(wp)             :: s(size(x)), v
    integer              :: i, j, n
    ! (insertion sort: the run counts are small, and the timing is outside)
    n = size(x)
    s = x
    do i = 2, n
        v = s(i)
        j = i - 1
        do while (j >= 1)
            if (s(j) <= v) exit
            s(j + 1) = s(j)
            j = j - 1
        end do
        s(j + 1) = v
    end do
    if (mod(n, 2) == 1) then
        md = s((n + 1)/2)
    else
        md = 0.5_wp*(s(n/2) + s(n/2 + 1))
    end if
end function median_of

subroutine solve(s, t0, y0, tf, y, st)
    !! the common part: start at (t0, y0), integrate to tf
    class(ode_solver), intent(inout)   :: s
    real(wp), intent(in)               :: t0, y0(:), tf
    real(wp), allocatable, intent(out) :: y(:)
    type(ode_stats), intent(out)       :: st
    integer                            :: status
    call s%set_limits(max_steps=1000000)
    call s%start(t0, y0, status)
    if (status /= ODE_SUCCESS) error stop s%message()
    allocate (y(size(y0)))
    call s%integrate(tf, y, status)
    if (status /= ODE_SUCCESS) error stop s%message()
    st = s%stats()
end subroutine solve

!*****************************************************************************
! robertson: chemical kinetics (stiff), to t = 4e10

subroutine run_robertson(y, st)
    real(wp), allocatable, intent(out) :: y(:)
    type(ode_stats), intent(out)       :: st
    type(lsode_solver)                 :: s
    call s%initialize(3, f_rober, jac=jac_rober, method=ODE_BDF)
    call s%set_tolerances(1.0e-4_wp, [1.0e-6_wp, 1.0e-10_wp, 1.0e-6_wp])
    call solve(s, 0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp], 4.0e10_wp, y, st)
end subroutine run_robertson

subroutine f_rober(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot(1) = -0.04_wp*y(1) + 1.0e4_wp*y(2)*y(3)
    ydot(3) = 3.0e7_wp*y(2)*y(2)
    ydot(2) = -ydot(1) - ydot(3)
end subroutine f_rober

subroutine jac_rober(me, t, y, ml, mu, pd)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: ml, mu
    real(wp), intent(inout)          :: pd(:,:)
    pd(1, 1) = -0.04_wp
    pd(1, 2) = 1.0e4_wp*y(3)
    pd(1, 3) = 1.0e4_wp*y(2)
    pd(2, 1) = 0.04_wp
    pd(2, 3) = -pd(1, 3)
    pd(3, 2) = 6.0e7_wp*y(2)
    pd(2, 2) = -pd(1, 2) - pd(3, 2)
end subroutine jac_rober

!*****************************************************************************
! hires: the HIRES problem (Schaefer 1975; Hairer and Wanner, Solving ODEs
! II), to t = 321.8122

subroutine run_hires(y, st)
    real(wp), allocatable, intent(out) :: y(:)
    type(ode_stats), intent(out)       :: st
    type(lsode_solver)                 :: s
    call s%initialize(8, f_hires, method=ODE_BDF, jacobian=ODE_INTERNAL_JACOBIAN)
    call s%set_tolerances(1.0e-6_wp, 1.0e-8_wp)
    call solve(s, 0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0057_wp], 321.8122_wp, y, st)
end subroutine run_hires

subroutine f_hires(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot(1) = -1.71_wp*y(1) + 0.43_wp*y(2) + 8.32_wp*y(3) + 0.0007_wp
    ydot(2) = 1.71_wp*y(1) - 8.75_wp*y(2)
    ydot(3) = -10.03_wp*y(3) + 0.43_wp*y(4) + 0.035_wp*y(5)
    ydot(4) = 8.32_wp*y(2) + 1.71_wp*y(3) - 1.12_wp*y(4)
    ydot(5) = -1.745_wp*y(5) + 0.43_wp*y(6) + 0.43_wp*y(7)
    ydot(6) = -280.0_wp*y(6)*y(8) + 0.69_wp*y(4) + 1.71_wp*y(5) - 0.43_wp*y(6) + 0.69_wp*y(7)
    ydot(7) = 280.0_wp*y(6)*y(8) - 1.81_wp*y(7)
    ydot(8) = -ydot(7)
end subroutine f_hires

!*****************************************************************************
! vdp1000: Van der Pol, y'' = mu (1 - y^2) y' - y, mu = 1000, from y = 2,
! y' = 0 to t = 3000, about two periods (relaxation oscillations: slow,
! stiff phases and fast, nonstiff ones)

subroutine run_vdp(y, st)
    real(wp), allocatable, intent(out) :: y(:)
    type(ode_stats), intent(out)       :: st
    type(lsoda_solver)                 :: s
    call s%initialize(2, f_vdp)
    call s%set_tolerances(1.0e-6_wp, 1.0e-6_wp)
    call solve(s, 0.0_wp, [2.0_wp, 0.0_wp], 3000.0_wp, y, st)
end subroutine run_vdp

subroutine f_vdp(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    real(wp), parameter              :: mu = 1000.0_wp
    ydot(1) = y(2)
    ydot(2) = mu*(1.0_wp - y(1)**2)*y(2) - y(1)
end subroutine f_vdp

!*****************************************************************************
! dense: a stiff system with a full Jacobian,
!
!     y_i' = -lambda_i (y_i - 1) + (1/n) sum_j c_ij s(y_j),  s(y) = y^2/(1 + y^2),
!
! lambda_i from 1 to 1e4 (logarithmically spaced), c_ij = sin(i + 2j); from
! y = 0 to t = 10. (Every element of df/dy is nonzero: the LU does all its
! work, unlike that of a banded matrix stored as full, where LINPACK skips
! the zero multipliers.)

subroutine setup_dense(n)
    integer, intent(in) :: n
    integer             :: i, j
    nd = n
    lam = [(10.0_wp**(4.0_wp*real(i - 1, wp)/real(n - 1, wp)), i=1, n)]
    if (allocated(cmat)) deallocate (cmat)
    allocate (cmat(n, n))
    do j = 1, n
        do i = 1, n
            cmat(i, j) = sin(real(i + 2*j, wp))/real(n, wp)
        end do
    end do
end subroutine setup_dense

subroutine run_dense(y, st)
    real(wp), allocatable, intent(out) :: y(:)
    type(ode_stats), intent(out)       :: st
    type(lsode_solver)                 :: s
    call s%initialize(nd, f_dense, jac=jac_dense, method=ODE_BDF)
    call s%set_tolerances(1.0e-6_wp, 1.0e-6_wp)
    call solve(s, 0.0_wp, spread(0.0_wp, 1, nd), 10.0_wp, y, st)
end subroutine run_dense

subroutine f_dense(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot = -lam*(y - 1.0_wp) + matmul(cmat, y**2/(1.0_wp + y**2))
end subroutine f_dense

subroutine jac_dense(me, t, y, ml, mu, pd)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: ml, mu
    real(wp), intent(inout)          :: pd(:,:)
    integer                          :: i, j
    do j = 1, nd
        pd(:, j) = cmat(:, j)*2.0_wp*y(j)/(1.0_wp + y(j)**2)**2
    end do
    do i = 1, nd
        pd(i, i) = pd(i, i) - lam(i)
    end do
end subroutine jac_dense

!*****************************************************************************
! bruss1d: the 1-D Brusselator (Hairer, Norsett and Wanner, Solving ODEs I),
!
!     u_i' = 1 + u_i^2 v_i - 4 u_i + c (u_{i-1} - 2 u_i + u_{i+1})
!     v_i' = 3 u_i - u_i^2 v_i     + c (v_{i-1} - 2 v_i + v_{i+1})
!
! i = 1..nb, c = alpha (nb+1)^2, alpha = 1/50, u = 1 and v = 3 at the
! boundaries, u_i(0) = 1 + sin(2 pi x_i), v_i(0) = 3; to t = 10. The
! unknowns are interleaved, y = (u_1, v_1, u_2, v_2, ...), so the Jacobian
! is banded with ml = mu = 2.

subroutine run_bruss_band(y, st)
    real(wp), allocatable, intent(out) :: y(:)
    type(ode_stats), intent(out)       :: st
    type(lsode_solver)                 :: s
    call s%initialize(2*nb, f_bruss, jac=jac_bruss, method=ODE_BDF, ml=2, mu=2)
    call s%set_tolerances(1.0e-6_wp, 1.0e-6_wp)
    call solve(s, 0.0_wp, y0_bruss(), 10.0_wp, y, st)
end subroutine run_bruss_band

function y0_bruss() result(y)
    real(wp) :: y(2*nb)
    integer  :: i
    cb = (1.0_wp/50.0_wp)*real(nb + 1, wp)**2
    do i = 1, nb
        y(2*i - 1) = 1.0_wp + sin(2.0_wp*pi*real(i, wp)/real(nb + 1, wp))
        y(2*i) = 3.0_wp
    end do
end function y0_bruss

subroutine f_bruss(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    integer                          :: i
    real(wp)                         :: u, v, ul, ur, vl, vr
    do i = 1, nb
        u = y(2*i - 1)
        v = y(2*i)
        if (i > 1) then
            ul = y(2*i - 3)
            vl = y(2*i - 2)
        else
            ul = 1.0_wp
            vl = 3.0_wp
        end if
        if (i < nb) then
            ur = y(2*i + 1)
            vr = y(2*i + 2)
        else
            ur = 1.0_wp
            vr = 3.0_wp
        end if
        ydot(2*i - 1) = 1.0_wp + u*u*v - 4.0_wp*u + cb*(ul - 2.0_wp*u + ur)
        ydot(2*i) = 3.0_wp*u - u*u*v + cb*(vl - 2.0_wp*v + vr)
    end do
end subroutine f_bruss

subroutine jac_bruss(me, t, y, ml, mu, pd)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: ml, mu
    real(wp), intent(inout)          :: pd(:,:)
    integer                          :: i, iu, iv
    real(wp)                         :: u, v
    do i = 1, nb
        iu = 2*i - 1
        iv = 2*i
        u = y(iu)
        v = y(iv)
        call put_bruss(pd, mu, iu, iu, 2.0_wp*u*v - 4.0_wp - 2.0_wp*cb)
        call put_bruss(pd, mu, iu, iv, u*u)
        call put_bruss(pd, mu, iv, iu, 3.0_wp - 2.0_wp*u*v)
        call put_bruss(pd, mu, iv, iv, -u*u - 2.0_wp*cb)
        if (i > 1) then
            call put_bruss(pd, mu, iu, iu - 2, cb)
            call put_bruss(pd, mu, iv, iv - 2, cb)
        end if
        if (i < nb) then
            call put_bruss(pd, mu, iu, iu + 2, cb)
            call put_bruss(pd, mu, iv, iv + 2, cb)
        end if
    end do
end subroutine jac_bruss

subroutine put_bruss(pd, mu, r, c, val)
    !! df_r/dy_c = val, into the banded pd(ml+mu+1,n)
    real(wp), intent(inout) :: pd(:,:)
    integer, intent(in)     :: mu, r, c
    real(wp), intent(in)    :: val
    pd(r - c + mu + 1, c) = val
end subroutine put_bruss

!*****************************************************************************
! diff2d: 2-D reaction-diffusion on the unit square,
!
!     u_t = D (u_xx + u_yy) + u (1 - u),  D = 0.02,
!
! u = 0 on the boundary, u(0) = exp(-50 r^2) (r from the centre), on an
! m x m grid (central differences, h = 1/(m+1)); to t = 10. Unknown k =
! i + (j-1) m is grid point (i, j), so the Jacobian has 5 nonzero diagonals,
! 0, +-1 and +-m.

subroutine run_diff_sparse(y, st)
    real(wp), allocatable, intent(out) :: y(:)
    type(ode_stats), intent(out)       :: st
    type(lsodes_solver)                :: s
    integer, allocatable               :: ia(:), ja(:)
    call structure_diff(ia, ja)
    call s%initialize(m*m, f_diff, method=ODE_BDF, jacobian=ODE_INTERNAL_JACOBIAN, ia=ia, ja=ja)
    call s%set_tolerances(1.0e-6_wp, 1.0e-8_wp)
    call solve(s, 0.0_wp, y0_diff(), 10.0_wp, y, st)
end subroutine run_diff_sparse

subroutine run_diff_band(y, st)
    real(wp), allocatable, intent(out) :: y(:)
    type(ode_stats), intent(out)       :: st
    type(lsode_solver)                 :: s
    call s%initialize(m*m, f_diff, method=ODE_BDF, jacobian=ODE_INTERNAL_JACOBIAN, ml=m, mu=m)
    call s%set_tolerances(1.0e-6_wp, 1.0e-8_wp)
    call solve(s, 0.0_wp, y0_diff(), 10.0_wp, y, st)
end subroutine run_diff_band

subroutine run_diff_krylov(y, st)
    real(wp), allocatable, intent(out) :: y(:)
    type(ode_stats), intent(out)       :: st
    type(lsodpk_solver)                :: s
    call s%initialize(m*m, f_diff, psetup=psetup_diff, psol=psol_diff, method=ODE_BDF, krylov=ODE_SPIGMR, &
                      preconditioning=ODE_LEFT_PRECONDITIONING, lwp=m*m, liwp=1)
    call s%set_tolerances(1.0e-6_wp, 1.0e-8_wp)
    call solve(s, 0.0_wp, y0_diff(), 10.0_wp, y, st)
end subroutine run_diff_krylov

!*****************************************************************************
! lsoda_*: the problems above with lsoda (it chooses between Adams and BDF)

subroutine run_lsoda_robertson(y, st)
    real(wp), allocatable, intent(out) :: y(:)
    type(ode_stats), intent(out)       :: st
    type(lsoda_solver)                 :: s
    call s%initialize(3, f_rober, jac=jac_rober)
    call s%set_tolerances(1.0e-4_wp, [1.0e-6_wp, 1.0e-10_wp, 1.0e-6_wp])
    call solve(s, 0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp], 4.0e10_wp, y, st)
end subroutine run_lsoda_robertson

subroutine run_lsoda_robertson_fd(y, st)
    real(wp), allocatable, intent(out) :: y(:)
    type(ode_stats), intent(out)       :: st
    type(lsoda_solver)                 :: s
    call s%initialize(3, f_rober, jacobian=ODE_INTERNAL_JACOBIAN)
    call s%set_tolerances(1.0e-4_wp, [1.0e-6_wp, 1.0e-10_wp, 1.0e-6_wp])
    call solve(s, 0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp], 4.0e10_wp, y, st)
end subroutine run_lsoda_robertson_fd

subroutine run_lsoda_hires(y, st)
    real(wp), allocatable, intent(out) :: y(:)
    type(ode_stats), intent(out)       :: st
    type(lsoda_solver)                 :: s
    call s%initialize(8, f_hires, jacobian=ODE_INTERNAL_JACOBIAN)
    call s%set_tolerances(1.0e-6_wp, 1.0e-8_wp)
    call solve(s, 0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0057_wp], 321.8122_wp, y, st)
end subroutine run_lsoda_hires

subroutine run_lsoda_dense(y, st)
    real(wp), allocatable, intent(out) :: y(:)
    type(ode_stats), intent(out)       :: st
    type(lsoda_solver)                 :: s
    call s%initialize(nd, f_dense, jac=jac_dense)
    call s%set_tolerances(1.0e-6_wp, 1.0e-6_wp)
    call solve(s, 0.0_wp, spread(0.0_wp, 1, nd), 10.0_wp, y, st)
end subroutine run_lsoda_dense

subroutine run_lsoda_dense_fd(y, st)
    real(wp), allocatable, intent(out) :: y(:)
    type(ode_stats), intent(out)       :: st
    type(lsoda_solver)                 :: s
    call s%initialize(nd, f_dense, jacobian=ODE_INTERNAL_JACOBIAN)
    call s%set_tolerances(1.0e-6_wp, 1.0e-6_wp)
    call solve(s, 0.0_wp, spread(0.0_wp, 1, nd), 10.0_wp, y, st)
end subroutine run_lsoda_dense_fd

subroutine run_lsoda_bruss_band(y, st)
    real(wp), allocatable, intent(out) :: y(:)
    type(ode_stats), intent(out)       :: st
    type(lsoda_solver)                 :: s
    call s%initialize(2*nb, f_bruss, jac=jac_bruss, ml=2, mu=2)
    call s%set_tolerances(1.0e-6_wp, 1.0e-6_wp)
    call solve(s, 0.0_wp, y0_bruss(), 10.0_wp, y, st)
end subroutine run_lsoda_bruss_band

subroutine run_lsoda_diff_band(y, st)
    real(wp), allocatable, intent(out) :: y(:)
    type(ode_stats), intent(out)       :: st
    type(lsoda_solver)                 :: s
    call s%initialize(m*m, f_diff, jacobian=ODE_INTERNAL_JACOBIAN, ml=m, mu=m)
    call s%set_tolerances(1.0e-6_wp, 1.0e-8_wp)
    call solve(s, 0.0_wp, y0_diff(), 10.0_wp, y, st)
end subroutine run_lsoda_diff_band

function y0_diff() result(y)
    real(wp) :: y(m*m)
    integer  :: i, j
    real(wp) :: h, x, z
    h = 1.0_wp/real(m + 1, wp)
    cd = 0.02_wp/h**2
    do j = 1, m
        do i = 1, m
            x = real(i, wp)*h - 0.5_wp
            z = real(j, wp)*h - 0.5_wp
            y(i + (j - 1)*m) = exp(-50.0_wp*(x*x + z*z))
        end do
    end do
end function y0_diff

subroutine structure_diff(ia, ja)
    !! the nonzeros of df/dy, by columns (rows in increasing order)
    integer, allocatable, intent(out) :: ia(:), ja(:)
    integer                           :: i, j, k, nz
    allocate (ia(m*m + 1), ja(5*m*m))
    nz = 0
    do j = 1, m
        do i = 1, m
            k = i + (j - 1)*m
            ia(k) = nz + 1
            ! (the neighbours that exist, then the point itself, in order)
            if (j > 1) call add(ja, nz, k - m)
            if (i > 1) call add(ja, nz, k - 1)
            call add(ja, nz, k)
            if (i < m) call add(ja, nz, k + 1)
            if (j < m) call add(ja, nz, k + m)
        end do
    end do
    ia(m*m + 1) = nz + 1
    ja = ja(1:nz)
end subroutine structure_diff

subroutine add(ja, nz, r)
    !! (structure_diff) append row r
    integer, intent(inout) :: ja(:), nz
    integer, intent(in)    :: r
    nz = nz + 1
    ja(nz) = r
end subroutine add

subroutine f_diff(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    integer                          :: i, j, k
    real(wp)                         :: lap
    do j = 1, m
        do i = 1, m
            k = i + (j - 1)*m
            lap = -4.0_wp*y(k)
            if (i > 1) lap = lap + y(k - 1)
            if (i < m) lap = lap + y(k + 1)
            if (j > 1) lap = lap + y(k - m)
            if (j < m) lap = lap + y(k + m)
            ydot(k) = cd*lap + y(k)*(1.0_wp - y(k))
        end do
    end do
end subroutine f_diff

subroutine psetup_diff(me, t, y, ysv, rewt, fty, v, hl0, jok, wpre, iwp, ier)
    !! the Jacobi preconditioner: 1/(1 - hl0 J(k,k))
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t
    real(wp), intent(inout)          :: y(:)
    real(wp), intent(in)             :: ysv(:), rewt(:), fty(:)
    real(wp), intent(inout)          :: v(:)
    real(wp), intent(in)             :: hl0
    integer, intent(in)              :: jok
    real(wp), intent(inout)          :: wpre(:)
    integer, intent(inout)           :: iwp(:)
    integer, intent(out)             :: ier
    wpre(1:m*m) = 1.0_wp/(1.0_wp - hl0*(-4.0_wp*cd + 1.0_wp - 2.0_wp*ysv(1:m*m)))
    ier = 0
end subroutine psetup_diff

subroutine psol_diff(me, t, y, fty, wk, hl0, wpre, iwp, b, lr, ier)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), fty(:)
    real(wp), intent(inout)          :: wk(:)
    real(wp), intent(in)             :: hl0
    real(wp), intent(inout)          :: wpre(:)
    integer, intent(inout)           :: iwp(:)
    real(wp), intent(inout)          :: b(:)
    integer, intent(in)              :: lr
    integer, intent(out)             :: ier
    b(1:m*m) = b(1:m*m)*wpre(1:m*m)
    ier = 0
end subroutine psol_diff

end program odepack_bench
