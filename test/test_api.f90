!> The odepack module's interface beyond the comparison tests: wrong use of
!! each solver type (a status and a message, nothing printed or stopped), the
!! accessors before and after an integration, the run-time error
!! statuses, res setting ires = 2 or 3 at each of its calls in turn, and a
!! g that becomes exactly zero.
module api_test_problems
use odepack
implicit none
private
public          :: decay, decay_jac, robertson, rob_jac, rob_sparse_jac, gnone, res_bad, res_ok, adda_i, adda_bt, adda_s
public          :: psol_identity, decay_zero, res_fail, adda_band, g_flat
integer, public :: nres = 0
integer, public :: fail_at = 0        !! res_fail: the call at which ires is set (0: never)
integer, public :: fail_ires = 2      !! res_fail: the value set
logical, public :: fail_once = .true. !! res_fail: only at call fail_at (or from then on)
contains

subroutine decay(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot = -y
end subroutine decay
subroutine decay_zero(me, t, y, ydot)
    !! y1' = -y1, y2' = 0 (y2 stays exactly 0)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot(1) = -y(1)
    ydot(2) = 0.0_wp
end subroutine decay_zero
subroutine decay_jac(me, t, y, ml, mu, pd)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: ml, mu
    real(wp), intent(inout)          :: pd(:,:)
    integer                          :: i
    do i = 1, size(y)
        pd(i, i) = -1.0_wp
    end do
end subroutine decay_jac
subroutine robertson(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot(1) = -0.04_wp*y(1) + 1.0e4_wp*y(2)*y(3)
    ydot(3) = 3.0e7_wp*y(2)*y(2)
    ydot(2) = -ydot(1) - ydot(3)
end subroutine robertson
subroutine rob_jac(me, t, y, ml, mu, pd)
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
end subroutine rob_jac
subroutine rob_sparse_jac(me, t, y, j, pdj)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: j
    real(wp), intent(inout)          :: pdj(:)
    select case (j)
    case (1)
        pdj(1) = -0.04_wp
        pdj(2) = 0.04_wp
    case (2)
        pdj(1) = 1.0e4_wp*y(3)
        pdj(3) = 6.0e7_wp*y(2)
        pdj(2) = -pdj(1) - pdj(3)
    case (3)
        pdj(1) = 1.0e4_wp*y(2)
        pdj(2) = -pdj(1)
    end select
end subroutine rob_sparse_jac
subroutine gnone(me, t, y, gout)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: gout(:)
    gout = 1.0_wp
end subroutine gnone
subroutine g_flat(me, t, y, gout)
    !! g = min(0, t - 1/2): exactly zero from t = 1/2 on, without a sign change
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: gout(:)
    gout(1) = min(0.0_wp, t - 0.5_wp)
end subroutine g_flat
subroutine res_ok(me, t, y, s, r, ires)
    !! r = -y - s (dy/dt = -y, A = I)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), s(:)
    real(wp), intent(out)            :: r(:)
    integer, intent(inout)           :: ires
    r = -y - s
end subroutine res_ok
subroutine res_bad(me, t, y, s, r, ires)
    !! as res_ok, but from its 5th call on, an illegal y (ires = 3)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), s(:)
    real(wp), intent(out)            :: r(:)
    integer, intent(inout)           :: ires
    nres = nres + 1
    r = -y - s
    if (nres >= 5) ires = 3
end subroutine res_bad
subroutine res_fail(me, t, y, s, r, ires)
    !! as res_ok, but sets ires = fail_ires at call fail_at (or from then on)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), s(:)
    real(wp), intent(out)            :: r(:)
    integer, intent(inout)           :: ires
    nres = nres + 1
    r = -y - s
    if (nres == fail_at .or. (.not. fail_once .and. fail_at > 0 .and. nres >= fail_at)) ires = fail_ires
end subroutine res_fail
subroutine adda_band(me, t, y, ml, mu, p)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: ml, mu
    real(wp), intent(inout)          :: p(:,:)
    p(mu+1, :) = p(mu+1, :) + 1.0_wp
end subroutine adda_band
subroutine adda_i(me, t, y, ml, mu, p)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: ml, mu
    real(wp), intent(inout)          :: p(:,:)
    integer                          :: i
    do i = 1, size(y)
        p(i, i) = p(i, i) + 1.0_wp
    end do
end subroutine adda_i
subroutine adda_bt(me, t, y, mb, nb, pa, pb, pc)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: mb, nb
    real(wp), intent(inout)          :: pa(:,:,:), pb(:,:,:), pc(:,:,:)
    integer                          :: k, i
    do k = 1, nb
        do i = 1, mb
            pa(i, i, k) = pa(i, i, k) + 1.0_wp
        end do
    end do
end subroutine adda_bt
subroutine adda_s(me, t, y, j, p)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: j
    real(wp), intent(inout)          :: p(:)
    p(j) = p(j) + 1.0_wp
end subroutine adda_s
subroutine psol_identity(me, t, y, fty, wk, hl0, wpre, iwp, b, lr, ier)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), fty(:)
    real(wp), intent(inout)          :: wk(:)
    real(wp), intent(in)             :: hl0
    real(wp), intent(inout)          :: wpre(:)
    integer, intent(inout)           :: iwp(:)
    real(wp), intent(inout)          :: b(:)
    integer, intent(in)              :: lr
    integer, intent(out)             :: ier
    ier = 0
end subroutine psol_identity

end module api_test_problems

program test_api
use odepack
use api_test_problems
implicit none

integer                       :: nfail = 0
character(len=:), allocatable :: last_messages   !! the messages of the last call of go

call before_start()
call initialize_errors()
call structures()
call order_errors()
call accessors()
call runtime_errors()
call lsoda_switches()
call residual_errors()
call flat_root()

if (nfail > 0) error stop 'test_api: FAILED'
write (*, '(A)') 'test_api: all cases passed'

contains

subroutine before_start()
    !! a solver that was never initialized: nothing to give, no crash
    type(lsode_solver)   :: s
    type(lsodar_solver)  :: sr
    type(lsodes_solver)  :: ss
    type(lsodis_solver)  :: sis
    type(ode_stats)      :: st
    integer, allocatable :: ian(:), jan(:)
    integer              :: istat
    real(wp)             :: y(3), dky(3)
    st = s%stats()
    call check('before start: empty results', size(s%y()) == 0 .and. st%steps == 0 .and. &
               s%status() == ODE_SUCCESS .and. len(s%message()) == 0 .and. len(s%messages()) == 0 .and. &
               size(sr%roots()) == 0)
    call ss%sparsity(ian, jan)
    call check('before start: sparsity() empty (lsodes_solver)', size(ian) == 0 .and. size(jan) == 0)
    call sis%sparsity(ian, jan)
    call check('before start: sparsity() empty (lsodis_solver)', size(ian) == 0 .and. size(jan) == 0)
    call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp], istat)
    call check('start before initialize', istat == ODE_ILLEGAL_INPUT .and. index(s%message(), 'initialize') > 0)
    call s%interpolate(0.0_wp, 0, dky, istat)
    call check('interpolate before start', istat == ODE_ILLEGAL_INPUT .and. index(s%message(), 'start') > 0)
    call s%integrate(1.0_wp, y, istat)
    call check('integrate before start', istat == ODE_ILLEGAL_INPUT)
end subroutine before_start

subroutine initialize_errors()
    !! the checks of each initialize
    type(lsode_solver)  :: s1
    type(lsoda_solver)  :: s2
    type(lsodes_solver) :: s3
    type(lsodi_solver)  :: s4
    type(lsoibt_solver) :: s5
    type(lsodis_solver) :: s6
    type(lsodpk_solver) :: s7
    integer             :: istat
    logical             :: ok
    ! n < 1
    call s1%initialize(0, decay, status=istat); ok = istat == ODE_ILLEGAL_INPUT
    call s2%initialize(0, decay, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s3%initialize(0, decay, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s4%initialize(0, res_ok, adda_i, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s6%initialize(0, res_ok, adda_s, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s7%initialize(0, decay, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call check('initialize: n < 1, every type', ok)
    ! the method
    call s1%initialize(2, decay, method=3, status=istat); ok = istat == ODE_ILLEGAL_INPUT
    call s3%initialize(2, decay, method=3, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s4%initialize(2, res_ok, adda_i, method=3, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s5%initialize(1, 4, res_ok, adda_bt, method=3, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s6%initialize(2, res_ok, adda_s, method=3, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s7%initialize(2, decay, method=3, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call check('initialize: an illegal method', ok)
    ! the Jacobian
    call s1%initialize(2, decay, jacobian=7, status=istat); ok = istat == ODE_ILLEGAL_INPUT
    call s1%initialize(2, decay, jacobian=ODE_USER_JACOBIAN, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s1%initialize(2, decay, decay_jac, ml=1, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s1%initialize(2, decay, jacobian=ODE_DIAGONAL_JACOBIAN, ml=1, mu=1, status=istat)
    ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s2%initialize(2, decay, jacobian=ODE_DIAGONAL_JACOBIAN, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s2%initialize(2, decay, jacobian=ODE_USER_JACOBIAN, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s2%initialize(2, decay, decay_jac, mu=1, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s3%initialize(2, decay, jacobian=9, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s3%initialize(2, decay, sparsity=5, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s3%initialize(2, decay, jacobian=ODE_USER_JACOBIAN, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s4%initialize(2, res_ok, adda_i, jacobian=ODE_DIAGONAL_JACOBIAN, status=istat)
    ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s4%initialize(2, res_ok, adda_i, jacobian=ODE_USER_JACOBIAN, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s4%initialize(2, res_ok, adda_i, ml=1, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s5%initialize(1, 4, res_ok, adda_bt, jacobian=ODE_DIAGONAL_JACOBIAN, status=istat)
    ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s5%initialize(1, 4, res_ok, adda_bt, jacobian=ODE_USER_JACOBIAN, status=istat)
    ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s6%initialize(2, res_ok, adda_s, jacobian=ODE_DIAGONAL_JACOBIAN, status=istat)
    ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s6%initialize(2, res_ok, adda_s, sparsity=7, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s6%initialize(2, res_ok, adda_s, sparsity=ODE_SPARSITY_FROM_JAC, status=istat)
    ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s6%initialize(2, res_ok, adda_s, sparsity=ODE_SPARSITY_GIVEN, status=istat)
    ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call check('initialize: illegal or incomplete Jacobian settings', ok)
    ! block sizes, Krylov settings
    call s5%initialize(0, 4, res_ok, adda_bt, status=istat); ok = istat == ODE_ILLEGAL_INPUT
    call s5%initialize(1, 3, res_ok, adda_bt, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s7%initialize(2, decay, krylov=5, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s7%initialize(2, decay, preconditioning=4, status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s7%initialize(2, decay, preconditioning=ODE_LEFT_PRECONDITIONING, status=istat)
    ok = ok .and. istat == ODE_ILLEGAL_INPUT    ! (no psol)
    call check('initialize: block sizes and Krylov settings', ok)
    ! (and a message for each)
    call check('initialize: a message', len(s7%message()) > 0)
end subroutine initialize_errors

subroutine structures()
    !! the checks of the sparsity structures (ia, ja)
    type(lsodes_solver) :: s
    type(lsodis_solver) :: si
    integer             :: istat
    logical             :: ok
    ! valid: the diagonal of a 2 by 2 matrix
    call s%initialize(2, decay, ia=[1, 2, 3], ja=[1, 2], status=istat); ok = istat == ODE_SUCCESS
    ! ia of the wrong size, not starting at 1, decreasing; ja too short, out of range, duplicated
    call s%initialize(2, decay, ia=[1, 2], ja=[1, 2], status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s%initialize(2, decay, ia=[2, 2, 3], ja=[1, 2], status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s%initialize(2, decay, ia=[1, 3, 2], ja=[1, 2], status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s%initialize(2, decay, ia=[1, 2, 4], ja=[1, 2], status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s%initialize(2, decay, ia=[1, 2, 3], ja=[1, 3], status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s%initialize(2, decay, ia=[1, 3, 4], ja=[1, 1, 2], status=istat); ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call check('lsodes_solver: ia and ja checked', ok)
    call si%initialize(2, res_ok, adda_s, ia=[1, 2, 3], ja=[1, 3], status=istat); ok = istat == ODE_ILLEGAL_INPUT
    call si%initialize(2, res_ok, adda_s, ia=[1, 2, 3], ja=[1, 2], ic=[1, 2, 3], jc=[2, 2], status=istat)
    ok = ok .and. istat == ODE_SUCCESS
    call si%initialize(2, res_ok, adda_s, ia=[1, 2, 3], ja=[1, 2], ic=[1, 3, 3], jc=[1, 1], status=istat)
    ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call check('lsodis_solver: ia, ja, ic and jc checked', ok)
end subroutine structures

subroutine order_errors()
    !! calls in the wrong order, or with wrong sizes
    type(lsode_solver) :: s
    type(lsodi_solver) :: si
    real(wp)           :: y(2), dky(3)
    integer            :: istat
    logical            :: ok
    call s%initialize(2, decay)
    call s%start(0.0_wp, [1.0_wp, 1.0_wp], istat)
    ok = istat == ODE_ILLEGAL_INPUT    ! (no tolerances)
    call s%set_tolerances([1.0e-6_wp], 1.0e-8_wp, istat)
    ok = ok .and. istat == ODE_ILLEGAL_INPUT    ! (a vector of the wrong size)
    call s%set_tolerances(1.0e-6_wp, [1.0e-8_wp, 1.0e-8_wp, 1.0e-8_wp], istat)
    ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call s%set_tolerances(1.0e-6_wp, 1.0e-8_wp)
    call s%start(0.0_wp, [1.0_wp, 1.0_wp])
    call s%integrate(1.0_wp, y, istat)
    ok = ok .and. istat == ODE_SUCCESS
    call s%interpolate(1.0_wp, 0, dky, istat)
    ok = ok .and. istat == ODE_ILLEGAL_INPUT    ! (size of dky)
    call check('wrong order and sizes: statuses', ok)
    ! the initial dy/dt: only right after start, and of the right size
    call si%initialize(2, res_ok, adda_i)
    call si%set_tolerances(1.0e-6_wp, 1.0e-8_wp)
    call si%start(0.0_wp, [1.0_wp, 1.0_wp])
    call si%set_initial_derivative([1.0_wp], istat)
    ok = istat == ODE_ILLEGAL_INPUT
    call si%integrate(1.0_wp, y, istat)
    ok = ok .and. istat == ODE_SUCCESS
    call si%set_initial_derivative([1.0_wp, 1.0_wp], istat)
    ok = ok .and. istat == ODE_ILLEGAL_INPUT
    call check('set_initial_derivative: only after start, of size n', ok)
end subroutine order_errors

subroutine accessors()
    !! tcrit, the outputs after an integration, roots without root functions,
    !! sparsity() without a structure
    type(lsode_solver)   :: s
    type(lsodar_solver)  :: sr
    type(lsodes_solver)  :: ss
    real(wp)             :: y(2), y3(3)
    integer              :: istat
    integer, allocatable :: ian(:), jan(:)
    logical              :: ok
    call s%initialize(2, decay)
    call s%set_tolerances(1.0e-6_wp, 1.0e-8_wp)
    call s%set_tcrit(0.5_wp)
    call s%start(0.0_wp, [1.0_wp, 2.0_wp])
    call s%integrate(0.4_wp, y, istat)
    call s%clear_tcrit()
    call s%integrate(2.0_wp, y, istat)
    ok = istat == ODE_SUCCESS .and. s%t() == 2.0_wp .and. all(s%y() == y) .and. s%status() == ODE_SUCCESS
    call check('tcrit set and cleared; t(), y(), status()', ok)
    call sr%initialize(2, decay)
    call sr%set_tolerances(1.0e-6_wp, 1.0e-8_wp)
    call sr%start(0.0_wp, [1.0_wp, 2.0_wp])
    call sr%integrate(1.0_wp, y, istat)
    call check('lsodar_solver without root functions: roots() empty', istat == ODE_SUCCESS .and. size(sr%roots()) == 0)
    call ss%initialize(3, robertson, jacobian=ODE_DIAGONAL_JACOBIAN)
    call ss%set_tolerances(1.0e-4_wp, 1.0e-8_wp)
    call ss%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp])
    call ss%integrate(1.0_wp, y3, istat)
    call ss%sparsity(ian, jan)
    call check('lsodes_solver with a diagonal Jacobian: no structure', size(ian) == 0)
    call ss%initialize(3, robertson, rob_sparse_jac)
    call ss%set_tolerances(1.0e-4_wp, 1.0e-8_wp)
    call ss%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp])
    call ss%integrate(1.0_wp, y3, istat)
    call ss%sparsity(ian, jan)
    call check('lsodes_solver: the structure found', istat == ODE_SUCCESS .and. size(ian) == 4 .and. &
               size(jan) == ian(4) - 1)
end subroutine accessors

subroutine runtime_errors()
    !! the error statuses of the integration, with their messages
    type(lsode_solver) :: s
    type(lsodi_solver) :: si
    real(wp)           :: y(2), y3(3)
    integer            :: istat
    ! too much accuracy, during the integration (the tolerances changed)
    call s%initialize(3, robertson, rob_jac)
    call s%set_tolerances(1.0e-4_wp, 1.0e-8_wp)
    call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp])
    call s%integrate(1.0_wp, y3, istat)
    call s%set_tolerances(1.0e-3_wp*epsilon(1.0_wp), 1.0e-13_wp*epsilon(1.0_wp))   ! (beyond any real kind)
    call s%integrate(2.0_wp, y3, istat)
    call check('too much accuracy', istat == ODE_TOO_MUCH_ACCURACY .and. len(s%message()) > 0 .and. &
               len(s%messages()) > 0)
    ! an error weight becomes zero: a pure relative tolerance, y2 = 0
    call s%initialize(2, decay_zero)
    call s%set_tolerances(1.0e-6_wp, 1.0e-8_wp)
    call s%start(0.0_wp, [1.0_wp, 0.0_wp])
    call s%integrate(1.0_wp, y, istat)
    call s%set_tolerances([1.0e-6_wp, 0.0_wp], [1.0e-8_wp, 0.0_wp])
    call s%integrate(2.0_wp, y, istat)
    call check('an error weight became zero', istat == ODE_ZERO_ERROR_WEIGHT .and. len(s%message()) > 0)
    ! repeated error test failures: the step size held at a large hmin (with
    ! Newton iteration, which converges)
    call s%initialize(2, decay, decay_jac, method=ODE_BDF)
    call s%set_tolerances(1.0e-10_wp, 1.0e-12_wp)
    call s%set_step(h0=0.5_wp, hmin=0.5_wp)
    call s%start(0.0_wp, [1.0_wp, 1.0_wp])
    call s%integrate(10.0_wp, y, istat)
    call check('repeated error test failures', istat == ODE_ERROR_TEST_FAILURES .and. len(s%message()) > 0)
    ! repeated convergence failures: functional iteration on a stiff problem, with a large hmin
    call s%initialize(3, robertson, method=ODE_ADAMS, jacobian=ODE_FUNCTIONAL_ITERATION)
    call s%set_tolerances(1.0e-4_wp, 1.0e-8_wp)
    call s%set_step(h0=1.0_wp, hmin=1.0_wp)
    call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp])
    call s%integrate(100.0_wp, y3, istat)
    call check('repeated convergence failures', istat == ODE_CONVERGENCE_FAILURES .and. len(s%message()) > 0)
    ! res keeps finding y illegal (ires = 3)
    nres = 0
    call si%initialize(2, res_bad, adda_i)
    call si%set_tolerances(1.0e-6_wp, 1.0e-8_wp)
    call si%start(0.0_wp, [1.0_wp, 1.0_wp])
    call si%integrate(1.0_wp, y, istat)
    call check('res keeps setting ires = 3', istat == ODE_RES_ERROR .and. len(si%message()) > 0)
end subroutine runtime_errors

subroutine flat_root()
    !! a g that becomes exactly zero and stays zero: DROOTS finds the zero
    !! at the end of a step (with no sign change), and the next call, which
    !! finds g still zero just after it, reports the root again (DRCHEK)
    type(lsodar_solver) :: s
    real(wp)            :: y(2), t1
    integer             :: istat
    call s%initialize(2, decay)
    call s%set_tolerances(1.0e-6_wp, 1.0e-8_wp)
    call s%set_roots(1, g_flat)
    call s%start(0.0_wp, [1.0_wp, 1.0_wp])
    call s%integrate(1.0_wp, y, istat)
    t1 = s%t()
    call check('a flat zero of g: found at the end of a step', &
               istat == ODE_ROOT .and. all(s%roots() == [1]) .and. t1 >= 0.5_wp .and. t1 < 1.0_wp)
    call s%integrate(1.0_wp, y, istat)
    call check('a flat zero of g: reported again just after it', &
               istat == ODE_ROOT .and. all(s%roots() == [1]) .and. s%t() > t1 .and. &
               s%t() - t1 < 1.0e3_wp*epsilon(1.0_wp))
end subroutine flat_root

subroutine residual_errors()
    !! res setting ires = 2 or 3 at each of its calls in turn (in the
    !! initial dy/dt, the sparsity structure, the Jacobian, the corrector,
    !! the final output), for each implicit solver. An error in the
    !! sparsity structure (lsodis_solver) is ODE_ILLEGAL_INPUT, as in
    !! DLSODIS.
    integer, parameter          :: ncase = 5, kmax = 120
    character(len=*), parameter :: names(ncase) = [character(len=21) :: 'lsodi, full', 'lsodi, banded', &
                                                   'lsodi, user ydot', 'lsoibt', 'lsodis']
    integer                     :: c, k, mode, istat, istat2, istat_final, ncalls
    real(wp)                    :: y(5)
    integer                     :: seen(-9:2, 3) !! the statuses seen, for each mode
    logical                     :: ok(3)
    do c = 1, ncase
        ! the number of res calls without a failure
        fail_at = 0
        call run(c, istat, istat2, y)
        ncalls = nres
        seen = 0
        ok = .true.
        do k = 1, min(ncalls, kmax)
            do mode = 1, 3
                fail_at = k
                fail_ires = merge(2, 3, mode == 1)
                fail_once = mode /= 3
                call run(c, istat, istat2, y)
                seen(istat, mode) = seen(istat, mode) + 1
                select case (mode)
                case (1)   ! ires = 2 once: stops (ODE_RES_STOP), and goes on when called again
                    ! (an error in the initial dy/dt, and with lsodis_solver, in the
                    ! sparsity structure)
                    if (istat == ODE_RES_STOP) then
                        ok(1) = ok(1) .and. istat2 == ODE_SUCCESS .and. accurate(y)
                    else
                        ok(1) = ok(1) .and. any(istat == [ODE_INITIAL_YDOT_FAILED, ODE_ILLEGAL_INPUT])
                        ok(1) = ok(1) .and. (istat /= ODE_ILLEGAL_INPUT .or. c == 5)
                    end if
                case (2)   ! ires = 3 once: recovers (a smaller step)
                    if (istat == ODE_SUCCESS) then
                        ok(2) = ok(2) .and. accurate(y)
                    else
                        ok(2) = ok(2) .and. any(istat == [ODE_INITIAL_YDOT_FAILED, ODE_ILLEGAL_INPUT])
                        ok(2) = ok(2) .and. (istat /= ODE_ILLEGAL_INPUT .or. c == 5)
                    end if
                case (3)   ! ires = 3 from then on: fails
                    ok(3) = ok(3) .and. any(istat == [ODE_RES_ERROR, ODE_INITIAL_YDOT_FAILED, ODE_ILLEGAL_INPUT])
                    ok(3) = ok(3) .and. (istat /= ODE_ILLEGAL_INPUT .or. c == 5)
                end select
            end do
        end do
        fail_at = 0
        call check(trim(names(c))//': ires = 2 at any call stops it, and it goes on ('//str(ncalls)//' calls)', &
                   ok(1) .and. seen(ODE_RES_STOP, 1) > 0)
        call check(trim(names(c))//': ires = 3 once at any call is recovered from', &
                   ok(2) .and. seen(ODE_SUCCESS, 2) > 0)
        call check(trim(names(c))//': ires = 3 from any call on is an error', &
                   ok(3) .and. seen(ODE_RES_ERROR, 3) > 0)
        ! ires set in the call of res for the final output of an error
        ! return (too much work: 3 steps)
        fail_at = 0
        call run(c, istat, istat2, y, max_steps=3)
        ncalls = nres
        fail_at = ncalls
        fail_ires = 3
        fail_once = .true.
        call run(c, istat_final, istat2, y, max_steps=3)
        call check(trim(names(c))//': ires = 3 in the final output of an error return is reported', &
                   istat == ODE_TOO_MUCH_WORK .and. istat_final == ODE_TOO_MUCH_WORK .and. &
                   index(last_messages, 'when called for final output') > 0)
        if (.not. all(ok)) then
            do mode = 1, 3
                write (*, '(A,I0,A,*(1X,I0))') '        mode ', mode, ', statuses -9..2:', seen(:, mode)
            end do
        end if
    end do
end subroutine residual_errors

subroutine run(c, istat, istat2, y, max_steps)
    !! residual_errors: case c, y' = -y, y(0) = 1, to t = 1 (istat2: after a
    !! second call, if the first stopped with ODE_RES_STOP)
    integer, intent(in)           :: c
    integer, intent(out)          :: istat, istat2
    real(wp), intent(out)         :: y(5)
    integer, intent(in), optional :: max_steps   !! (set_limits)
    type(lsodi_solver)            :: si
    type(lsoibt_solver)           :: sb
    type(lsodis_solver)           :: ss
    nres = 0
    y = 0.0_wp
    istat2 = -99
    select case (c)
    case (1, 3)
        call si%initialize(5, res_fail, adda_i, jacobian=ODE_INTERNAL_JACOBIAN)
        call go(si, istat, istat2, y, c == 3, max_steps)
    case (2)
        call si%initialize(5, res_fail, adda_band, jacobian=ODE_INTERNAL_JACOBIAN, ml=1, mu=1)
        call go(si, istat, istat2, y, max_steps=max_steps)
    case (4)
        call sb%initialize(1, 5, res_fail, adda_bt, jacobian=ODE_INTERNAL_JACOBIAN)
        call go(sb, istat, istat2, y, max_steps=max_steps)
    case (5)
        call ss%initialize(5, res_fail, adda_s, jacobian=ODE_INTERNAL_JACOBIAN, sparsity=ODE_SPARSITY_FROM_RES)
        call go(ss, istat, istat2, y, max_steps=max_steps)
    end select
end subroutine run

subroutine go(s, istat, istat2, y, ydot_given, max_steps)
    class(ode_solver), intent(inout) :: s
    integer, intent(out)             :: istat, istat2
    real(wp), intent(out)            :: y(5)
    logical, intent(in), optional    :: ydot_given !! give dy/dt at the start (lsodi_solver)
    integer, intent(in), optional    :: max_steps  !! (set_limits)
    call s%set_tolerances(1.0e-8_wp, 1.0e-10_wp)
    if (present(max_steps)) call s%set_limits(max_steps=max_steps)
    call s%start(0.0_wp, [1.0_wp, 1.0_wp, 1.0_wp, 1.0_wp, 1.0_wp])
    if (present(ydot_given)) then
        if (ydot_given) then
            select type (s)
            class is (lsodi_solver)
                call s%set_initial_derivative([-1.0_wp, -1.0_wp, -1.0_wp, -1.0_wp, -1.0_wp])
            end select
        end if
    end if
    call s%integrate(1.0_wp, y, istat)
    if (istat == ODE_RES_STOP) call s%integrate(1.0_wp, y, istat2)
    last_messages = s%messages()
end subroutine go

logical function accurate(y)
    real(wp), intent(in) :: y(:)
    accurate = all(abs(y - exp(-1.0_wp)) < 1.0e-6_wp)
end function accurate

function str(i) result(s)
    integer, intent(in)           :: i
    character(len=:), allocatable :: s
    character(len=12)             :: buf
    write (buf, '(I0)') i
    s = trim(buf)
end function str

subroutine lsoda_switches()
    !! lsoda_solver: the method switches are reported (IXPR), as messages
    type(lsoda_solver) :: s
    real(wp)           :: y(3)
    integer            :: istat
    call s%initialize(3, robertson)
    call s%set_tolerances(1.0e-4_wp, 1.0e-8_wp)
    call s%set_print_switches(.true.)
    call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp])
    call s%integrate(40.0_wp, y, istat)
    call check('lsoda_solver: a method switch reported', istat == ODE_SUCCESS .and. &
               index(s%messages(), 'switch') > 0)
end subroutine lsoda_switches

subroutine check(what, ok)
    character(len=*), intent(in) :: what
    logical, intent(in)          :: ok
    if (ok) then
        write (*, '(2A)') 'ok      ', what
    else
        write (*, '(2A)') 'FAILED  ', what
        nfail = nfail + 1
    end if
end subroutine check

end program test_api
