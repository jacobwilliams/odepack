!> The object-oriented interface to ODEPACK.
!!
!! One solver type per family of ODEPACK solvers, all extending
!! [[ode_solver]]:
!!
!! * [[lsode_solver]]: dy/dt = f(t,y), stiff (BDF) or nonstiff (Adams), with
!!   a full, banded or diagonal Jacobian, user-supplied or internal (DLSODE).
!!
!! The user routines receive the solver object: to give them problem data,
!! extend the solver type, and use `select type` in the routines.
!!
!!```fortran
!! type(lsode_solver) :: s
!! call s%initialize(3, f, jac=jac, method=ODE_BDF)
!! call s%set_tolerances(1.0e-4_wp, [1.0e-6_wp, 1.0e-10_wp, 1.0e-6_wp])
!! call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp])
!! call s%integrate(0.4_wp, y, status)
!!```
module odepack
use odepack_kinds, only: wp
use odepack_state, only: odepack_class
use odepack_callbacks, only: ode_f, ode_jac
use odepack_core, only: dintdy
use odepack_drivers, only: dlsode
implicit none
private

public :: wp

! status codes (the ISTATE values of the original calling sequence, where
! negative)
integer, parameter, public :: ODE_SUCCESS = 0                !! the requested output was computed
integer, parameter, public :: ODE_TOO_MUCH_WORK = -1         !! MAX_STEPS steps were taken on this call
integer, parameter, public :: ODE_TOO_MUCH_ACCURACY = -2     !! the tolerances are too small for the machine precision
integer, parameter, public :: ODE_ILLEGAL_INPUT = -3         !! illegal input, or the solver was used incorrectly
integer, parameter, public :: ODE_ERROR_TEST_FAILURES = -4   !! repeated error test failures (or with |h| = hmin)
integer, parameter, public :: ODE_CONVERGENCE_FAILURES = -5  !! repeated corrector convergence failures (or with |h| = hmin)
integer, parameter, public :: ODE_ZERO_ERROR_WEIGHT = -6     !! an error weight became zero (a pure relative tolerance, and y_i = 0)

! methods
integer, parameter, public :: ODE_ADAMS = 1  !! implicit Adams (nonstiff problems)
integer, parameter, public :: ODE_BDF = 2    !! backward differentiation formulas (stiff problems)

! the corrector iteration and the Jacobian
integer, parameter, public :: ODE_FUNCTIONAL_ITERATION = 0  !! no Jacobian (functional iteration)
integer, parameter, public :: ODE_USER_JACOBIAN = 1         !! the user's JAC, full (or banded with ml, mu)
integer, parameter, public :: ODE_INTERNAL_JACOBIAN = 2     !! difference quotients, full (or banded with ml, mu)
integer, parameter, public :: ODE_DIAGONAL_JACOBIAN = 3     !! an internal diagonal approximation

!> Statistics and the other optional outputs of an integration.
type, public :: ode_stats
    integer :: steps = 0                 !! number of steps taken
    integer :: f_evaluations = 0         !! number of evaluations of f
    integer :: jacobian_evaluations = 0  !! number of Jacobian evaluations (and LU decompositions)
    integer :: last_order = 0            !! the order of the last successful step
    integer :: next_order = 0            !! the order to be tried on the next step
    real(wp) :: last_step = 0.0_wp       !! the size of the last successful step
    real(wp) :: next_step = 0.0_wp       !! the step size to be tried on the next step
    real(wp) :: tcur = 0.0_wp            !! how far the integration has actually gone
    real(wp) :: tolsf = 0.0_wp           !! tolerance scale factor, if too much accuracy was requested
    integer :: worst_component = 0       !! after an error test or convergence failure: the component
                                         !! with the largest weighted local error
    integer :: real_work = 0             !! the length of the real work space used
    integer :: integer_work = 0          !! the length of the integer work space used
end type ode_stats

!> What all the solvers have in common.
type, abstract, extends(odepack_class), public :: ode_solver
    private
    integer :: n = 0                   !! number of equations
    logical :: initialized = .false.   !! initialize was called
    logical :: started = .false.       !! start was called
    logical :: changed = .false.       !! settings changed since the last call (ISTATE = 3)
    integer :: itol = 1                !! ITOL: scalar or vector tolerances
    real(wp), allocatable :: rtol(:)   !! relative tolerance(s)
    real(wp), allocatable :: atol(:)   !! absolute tolerance(s)
    real(wp) :: h0 = 0.0_wp            !! initial step size (0: computed)
    real(wp) :: hmin = 0.0_wp          !! minimum step size
    real(wp) :: hmax = 0.0_wp          !! maximum step size (0: none)
    integer :: max_order = 0           !! maximum order (0: the method's)
    integer :: max_steps = 0           !! maximum number of steps on one call (0: 500)
    integer :: max_warnings = 0        !! maximum number of "t + h = t" warnings (0: 10)
    logical :: use_tcrit = .false.     !! never step past tcrit
    real(wp) :: tcrit = 0.0_wp         !! (ITASK 4, 5)
    real(wp) :: tv = 0.0_wp            !! the current value of t
    real(wp), allocatable :: yv(:)     !! the current solution
    real(wp), allocatable :: rwork(:)  !! the real work space
    integer, allocatable :: iwork(:)   !! the integer work space
    integer :: istate = 1              !! ISTATE for the next call
    integer :: istat = ODE_SUCCESS     !! the status of the last call
    character(len=:), allocatable :: msg  !! the message of the last call
contains
    private
    procedure, public :: set_tolerances
    procedure, public :: set_step
    procedure, public :: set_limits
    procedure, public :: set_tcrit
    procedure, public :: clear_tcrit
    procedure, public :: start
    procedure, public :: integrate
    procedure, public :: step
    procedure, public :: interpolate
    procedure, public :: t => solver_t
    procedure, public :: y => solver_y
    procedure, public :: stats
    procedure, public :: status => solver_status
    procedure, public :: message
    procedure :: neq
    procedure :: run
    procedure :: set_error
    procedure(call_driver_interface), deferred :: call_driver
    procedure(work_sizes_interface), deferred :: work_sizes
    procedure(set_inputs_interface), deferred :: set_inputs
end type ode_solver

abstract interface
    subroutine call_driver_interface(me, tout, itask, y, t, rwork, iwork, istate)
        !! call the family's driver (with the arrays moved out of the object)
        import :: ode_solver, wp
        implicit none
        class(ode_solver), intent(inout) :: me
        real(wp), intent(in) :: tout
        integer, intent(in) :: itask
        real(wp), intent(inout) :: y(:), t, rwork(:)
        integer, intent(inout) :: iwork(:), istate
    end subroutine call_driver_interface
    subroutine work_sizes_interface(me, lrw, liw)
        !! the lengths of the work arrays the driver needs
        import :: ode_solver
        implicit none
        class(ode_solver), intent(in) :: me
        integer, intent(out) :: lrw, liw
    end subroutine work_sizes_interface
    subroutine set_inputs_interface(me)
        !! the family's conditional inputs in IWORK and RWORK (e.g. the band widths)
        import :: ode_solver
        implicit none
        class(ode_solver), intent(inout) :: me
    end subroutine set_inputs_interface
    subroutine ode_rhs(me, t, y, ydot)
        !! f(t,y): the derivatives dy/dt
        import :: ode_solver, wp
        implicit none
        class(ode_solver), intent(inout) :: me
        real(wp), intent(in) :: t
        real(wp), intent(in) :: y(:)
        real(wp), intent(out) :: ydot(:)
    end subroutine ode_rhs
    subroutine ode_jacobian(me, t, y, ml, mu, pd)
        !! the Jacobian df/dy: full, pd(n,n), with pd(i,j) = df_i/dy_j; or
        !! banded, pd(ml+mu+1,n), with df_i/dy_j in pd(i-j+mu+1,j). The
        !! elements not set are zero.
        import :: ode_solver, wp
        implicit none
        class(ode_solver), intent(inout) :: me
        real(wp), intent(in) :: t
        real(wp), intent(in) :: y(:)
        integer, intent(in) :: ml, mu   !! the band widths (banded Jacobian only)
        real(wp), intent(inout) :: pd(:,:)
    end subroutine ode_jacobian
end interface
public :: ode_rhs, ode_jacobian

!> DLSODE: dy/dt = f(t,y), with the Adams or the BDF method, and a full,
!! banded or diagonal Jacobian, user-supplied or internal.
type, extends(ode_solver), public :: lsode_solver
    private
    procedure(ode_rhs), pointer, nopass :: f => null()        !! the derivatives
    procedure(ode_jacobian), pointer, nopass :: jac => null()  !! the Jacobian (optional)
    integer :: mf = 0                  !! MF = 10*METH + MITER
    integer :: ml = 0, mu = 0          !! band widths (banded Jacobian)
contains
    private
    procedure, public :: initialize => lsode_initialize
    procedure :: call_driver => lsode_call_driver
    procedure :: work_sizes => lsode_work_sizes
    procedure :: set_inputs => lsode_set_inputs
    ! (internal: the calls of the user's routines from the core; public, as
    ! the procedures they override are)
    procedure, public :: call_ode_f => lsode_call_ode_f
    procedure, public :: call_ode_jac => lsode_call_ode_jac
end type lsode_solver

contains

!*****************************************************************************
! ode_solver

!> Set the error tolerances: a scalar or one per equation, each of the
!! relative and the absolute tolerance. The error weight of y_i is
!! rtol*|y_i| + atol.
subroutine set_tolerances(me, rtol, atol, status)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in) :: rtol(..)   !! relative tolerance(s)
    real(wp), intent(in) :: atol(..)   !! absolute tolerance(s)
    integer, intent(out), optional :: status
    real(wp), allocatable :: r(:), a(:)
    me%istat = ODE_SUCCESS
    me%msg = ''
    select rank (rtol)
    rank (0)
        r = [rtol]
    rank (1)
        r = rtol
    rank default
        call me%set_error('set_tolerances: rtol must be a scalar or a vector')
    end select
    select rank (atol)
    rank (0)
        a = [atol]
    rank (1)
        a = atol
    rank default
        call me%set_error('set_tolerances: atol must be a scalar or a vector')
    end select
    if (me%istat == ODE_SUCCESS) then
        if ((rank(rtol) == 1 .and. size(r) /= me%n) .or. (rank(atol) == 1 .and. size(a) /= me%n)) then
            call me%set_error('set_tolerances: a vector tolerance must have one element per equation')
        end if
    end if
    if (me%istat == ODE_SUCCESS) then
        call move_alloc(r, me%rtol)
        call move_alloc(a, me%atol)
        ! ITOL: 1 both scalars, 2 vector atol, 3 vector rtol, 4 both vectors
        me%itol = 1 + merge(1, 0, rank(atol) == 1) + merge(2, 0, rank(rtol) == 1)
        me%changed = .true.
    end if
    if (present(status)) status = me%istat
end subroutine set_tolerances

!> Step size settings (0 for the defaults).
subroutine set_step(me, h0, hmin, hmax)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in), optional :: h0    !! the initial step size (default: computed)
    real(wp), intent(in), optional :: hmin  !! the minimum absolute step size (default 0)
    real(wp), intent(in), optional :: hmax  !! the maximum absolute step size (default: none)
    if (present(h0)) me%h0 = h0
    if (present(hmin)) me%hmin = hmin
    if (present(hmax)) me%hmax = hmax
    me%changed = .true.
end subroutine set_step

!> Limits (0 for the defaults).
subroutine set_limits(me, max_order, max_steps, max_warnings)
    class(ode_solver), intent(inout) :: me
    integer, intent(in), optional :: max_order     !! the maximum order (default: 12 Adams, 5 BDF)
    integer, intent(in), optional :: max_steps     !! the maximum number of steps on one call (default 500)
    integer, intent(in), optional :: max_warnings  !! how many times to warn that t + h = t (default 10)
    if (present(max_order)) me%max_order = max_order
    if (present(max_steps)) me%max_steps = max_steps
    if (present(max_warnings)) me%max_warnings = max_warnings
    me%changed = .true.
end subroutine set_limits

!> A critical point, which the integration does not go past (for example
!! a singularity of f).
subroutine set_tcrit(me, tcrit)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in) :: tcrit
    me%use_tcrit = .true.
    me%tcrit = tcrit
end subroutine set_tcrit

!> No critical point.
subroutine clear_tcrit(me)
    class(ode_solver), intent(inout) :: me
    me%use_tcrit = .false.
end subroutine clear_tcrit

!> Start a new integration at t0, with y(t0) = y0.
subroutine start(me, t0, y0, status)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in) :: t0     !! the initial value of t
    real(wp), intent(in) :: y0(:)  !! the initial value of y
    integer, intent(out), optional :: status
    integer :: lrw, liw
    me%istat = ODE_SUCCESS
    me%msg = ''
    me%started = .false.
    if (.not. me%initialized) then
        call me%set_error('start: initialize has not been called')
    else if (size(y0) /= me%n) then
        call me%set_error('start: size(y0) must be the number of equations')
    else if (.not. allocated(me%rtol)) then
        call me%set_error('start: set_tolerances has not been called')
    end if
    if (present(status)) status = me%istat
    if (me%istat /= ODE_SUCCESS) return
    call me%work_sizes(lrw, liw)
    if (allocated(me%rwork)) deallocate (me%rwork)
    if (allocated(me%iwork)) deallocate (me%iwork)
    allocate (me%rwork(lrw), source=0.0_wp)
    allocate (me%iwork(liw), source=0)
    me%yv = y0
    me%tv = t0
    me%istate = 1
    me%started = .true.
    me%changed = .true.
end subroutine start

!> Integrate to tout (or to the critical point, if it comes first), and
!! return y(tout).
subroutine integrate(me, tout, y, status)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in) :: tout    !! where the solution is wanted
    real(wp), intent(out) :: y(:)   !! the solution there
    integer, intent(out), optional :: status
    call me%run(tout, merge(4, 1, me%use_tcrit))
    if (size(y) == me%n .and. allocated(me%yv)) y = me%yv
    if (present(status)) status = me%istat
end subroutine integrate

!> Take one step (not past the critical point, if any), and return the
!! solution at the end of it.
subroutine step(me, tout, y, status)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in) :: tout    !! the direction of integration, and (on the first
                                    !! step) the scale for the initial step size
    real(wp), intent(out) :: y(:)   !! the solution at the end of the step
    integer, intent(out), optional :: status
    call me%run(tout, merge(5, 2, me%use_tcrit))
    if (size(y) == me%n .and. allocated(me%yv)) y = me%yv
    if (present(status)) status = me%istat
end subroutine step

!> The k-th derivative of y at t, in the last step taken (DINTDY).
subroutine interpolate(me, t, k, dky, status)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in) :: t       !! in [tcur - last_step, tcur]
    integer, intent(in) :: k        !! 0 to the current order
    real(wp), intent(out) :: dky(:) !! the k-th derivative of y at t
    integer, intent(out), optional :: status
    integer :: iflag
    real(wp) :: tt
    real(wp), allocatable :: rw(:)
    me%istat = ODE_SUCCESS
    me%msg = ''
    if (.not. me%started) then
        call me%set_error('interpolate: start has not been called')
    else if (size(dky) /= me%n) then
        call me%set_error('interpolate: size(dky) must be the number of equations')
    end if
    if (me%istat == ODE_SUCCESS) then
        tt = t
        call move_alloc(me%rwork, rw)
        call dintdy(me, tt, k, rw(me%dls1%lyh), me%dls1%nyh, dky, iflag)
        call move_alloc(rw, me%rwork)
        if (iflag /= 0) call me%set_error('interpolate: k or t out of range')
    end if
    if (present(status)) status = me%istat
end subroutine interpolate

!> The current value of t.
pure real(wp) function solver_t(me)
    class(ode_solver), intent(in) :: me
    solver_t = me%tv
end function solver_t

!> The current solution.
pure function solver_y(me) result(y)
    class(ode_solver), intent(in) :: me
    real(wp), allocatable :: y(:)
    if (allocated(me%yv)) then
        y = me%yv
    else
        allocate (y(0))
    end if
end function solver_y

!> The statistics and optional outputs of the integration so far.
function stats(me) result(st)
    class(ode_solver), intent(in) :: me
    type(ode_stats) :: st
    if (.not. allocated(me%iwork)) return
    st%steps = me%iwork(11)
    st%f_evaluations = me%iwork(12)
    st%jacobian_evaluations = me%iwork(13)
    st%last_order = me%iwork(14)
    st%next_order = me%iwork(15)
    st%worst_component = me%iwork(16)
    st%real_work = me%iwork(17)
    st%integer_work = me%iwork(18)
    st%last_step = me%rwork(11)
    st%next_step = me%rwork(12)
    st%tcur = me%rwork(13)
    st%tolsf = me%rwork(14)
end function stats

!> The status of the last call (ODE_SUCCESS or one of the error codes).
pure integer function solver_status(me)
    class(ode_solver), intent(in) :: me
    solver_status = me%istat
end function solver_status

!> The message of the last call: a description of the error, if any.
function message(me) result(msg)
    class(ode_solver), intent(in) :: me
    character(len=:), allocatable :: msg
    if (allocated(me%msg)) then
        msg = me%msg
    else
        msg = ''
    end if
end function message

!> NEQ for the driver.
pure function neq(me)
    class(ode_solver), intent(in) :: me
    integer :: neq(1)
    neq(1) = me%n
end function neq

!> Call the driver with ITASK.
subroutine run(me, tout, itask)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in) :: tout
    integer, intent(in) :: itask
    real(wp), allocatable :: y(:), rw(:)
    integer, allocatable :: iw(:)
    real(wp) :: t
    integer :: istate
    me%istat = ODE_SUCCESS
    me%msg = ''
    if (.not. me%started) then
        call me%set_error('start has not been called')
        return
    end if
    istate = me%istate
    if (me%changed) then
        ! the optional inputs (always given: 0 is the default for each)
        me%rwork(5) = me%h0
        me%rwork(6) = me%hmax
        me%rwork(7) = me%hmin
        me%iwork(5) = me%max_order
        me%iwork(6) = me%max_steps
        me%iwork(7) = me%max_warnings
        call me%set_inputs()
        if (istate == 2) istate = 3
    end if
    if (me%use_tcrit) me%rwork(1) = me%tcrit
    ! (the arrays are moved out of the object for the call, since the
    ! object is an argument too)
    call move_alloc(me%yv, y)
    call move_alloc(me%rwork, rw)
    call move_alloc(me%iwork, iw)
    t = me%tv
    call me%call_driver(tout, itask, y, t, rw, iw, istate)
    call move_alloc(y, me%yv)
    call move_alloc(rw, me%rwork)
    call move_alloc(iw, me%iwork)
    me%tv = t
    if (istate == 2) then
        me%changed = .false.
        me%istate = 2
    else if (istate < 0) then
        me%istat = istate
        select case (istate)
        case (ODE_TOO_MUCH_WORK)
            me%msg = 'too much work: max_steps steps were taken before reaching tout'
        case (ODE_TOO_MUCH_ACCURACY)
            me%msg = 'too much accuracy requested for the machine precision (see stats()%tolsf)'
        case (ODE_ILLEGAL_INPUT)
            me%msg = 'illegal input'
        case (ODE_ERROR_TEST_FAILURES)
            me%msg = 'repeated error test failures, or with |h| = hmin'
        case (ODE_CONVERGENCE_FAILURES)
            me%msg = 'repeated corrector convergence failures, or with |h| = hmin'
        case (ODE_ZERO_ERROR_WEIGHT)
            me%msg = 'an error weight became zero'
        case default
            me%msg = 'error'
        end select
        ! the integration can go on (as far as it went) after a failure
        if (me%dls1%init /= 0) then
            me%changed = .false.
            me%istate = 2
        end if
    end if
end subroutine run

!> Record an error of the use of the solver.
subroutine set_error(me, msg)
    class(ode_solver), intent(inout) :: me
    character(len=*), intent(in) :: msg
    me%istat = ODE_ILLEGAL_INPUT
    me%msg = msg
end subroutine set_error

!*****************************************************************************
! lsode_solver

!> Set up the problem (DLSODE).
subroutine lsode_initialize(me, n, f, jac, method, jacobian, ml, mu, status)
    class(lsode_solver), intent(inout) :: me
    integer, intent(in) :: n                          !! the number of equations
    procedure(ode_rhs) :: f                           !! the derivatives
    procedure(ode_jacobian), optional :: jac          !! the Jacobian
    integer, intent(in), optional :: method           !! ODE_BDF (default) or ODE_ADAMS
    integer, intent(in), optional :: jacobian         !! ODE_USER_JACOBIAN (default if jac is
                                                      !! given), ODE_INTERNAL_JACOBIAN (default
                                                      !! otherwise), ODE_DIAGONAL_JACOBIAN or
                                                      !! ODE_FUNCTIONAL_ITERATION
    integer, intent(in), optional :: ml, mu           !! band widths: a banded Jacobian
    integer, intent(out), optional :: status
    integer :: meth, miter
    me%istat = ODE_SUCCESS
    me%msg = ''
    me%initialized = .false.
    me%started = .false.
    meth = ODE_BDF
    if (present(method)) meth = method
    miter = merge(ODE_USER_JACOBIAN, ODE_INTERNAL_JACOBIAN, present(jac))
    if (present(jacobian)) miter = jacobian
    if (n < 1) then
        call me%set_error('initialize: n must be at least 1')
    else if (meth /= ODE_ADAMS .and. meth /= ODE_BDF) then
        call me%set_error('initialize: method must be ODE_ADAMS or ODE_BDF')
    else if (miter < 0 .or. miter > 3) then
        call me%set_error('initialize: illegal jacobian')
    else if (miter == ODE_USER_JACOBIAN .and. .not. present(jac)) then
        call me%set_error('initialize: jac is needed for ODE_USER_JACOBIAN')
    else if (present(ml) .neqv. present(mu)) then
        call me%set_error('initialize: give both ml and mu for a banded Jacobian')
    else if (present(ml) .and. miter /= ODE_USER_JACOBIAN .and. miter /= ODE_INTERNAL_JACOBIAN) then
        call me%set_error('initialize: ml and mu are only for a user or internal Jacobian')
    end if
    if (present(status)) status = me%istat
    if (me%istat /= ODE_SUCCESS) return
    me%ml = 0
    me%mu = 0
    if (present(ml)) then
        miter = miter + 3   ! (4: user banded, 5: internal banded)
        me%ml = ml
        me%mu = mu
    end if
    me%n = n
    me%mf = 10*meth + miter
    me%f => f
    me%jac => null()
    if (present(jac)) me%jac => jac
    if (allocated(me%rtol)) deallocate (me%rtol)
    if (allocated(me%atol)) deallocate (me%atol)
    me%h0 = 0.0_wp
    me%hmin = 0.0_wp
    me%hmax = 0.0_wp
    me%max_order = 0
    me%max_steps = 0
    me%max_warnings = 0
    me%use_tcrit = .false.
    me%initialized = .true.
end subroutine lsode_initialize

!> The lengths of DLSODE's work arrays (as DLSODE computes them).
subroutine lsode_work_sizes(me, lrw, liw)
    class(lsode_solver), intent(in) :: me
    integer, intent(out) :: lrw, liw
    integer :: meth, miter, maxord, lenwm
    integer, parameter :: mord(2) = [12, 5]
    meth = me%mf/10
    miter = me%mf - 10*meth
    maxord = mord(meth)
    if (me%max_order > 0) maxord = min(me%max_order, maxord)
    select case (miter)
    case (0)
        lenwm = 0
    case (1, 2)
        lenwm = me%n*me%n + 2
    case (3)
        lenwm = me%n + 2
    case default
        lenwm = (2*me%ml + me%mu + 1)*me%n + 2
    end select
    lrw = 20 + me%n*(maxord + 1) + lenwm + 3*me%n
    liw = merge(20, 20 + me%n, miter == 0 .or. miter == 3)
end subroutine lsode_work_sizes

!> DLSODE's conditional inputs: the band widths.
subroutine lsode_set_inputs(me)
    class(lsode_solver), intent(inout) :: me
    if (mod(me%mf, 10) >= 4) then
        me%iwork(1) = me%ml
        me%iwork(2) = me%mu
    end if
end subroutine lsode_set_inputs

!> Call DLSODE.
subroutine lsode_call_driver(me, tout, itask, y, t, rwork, iwork, istate)
    class(lsode_solver), intent(inout) :: me
    real(wp), intent(in) :: tout
    integer, intent(in) :: itask
    real(wp), intent(inout) :: y(:), t, rwork(:)
    integer, intent(inout) :: iwork(:), istate
    call dlsode(me, no_f, me%neq(), y, t, tout, me%itol, me%rtol, me%atol, itask, istate, 1, &
                rwork, size(rwork), iwork, size(iwork), no_jac, me%mf)
end subroutine lsode_call_driver

!> F for DLSODE: the user's f, with the solver.
recursive subroutine lsode_call_ode_f(me, f, neq, t, y, ydot)
    class(lsode_solver), intent(inout) :: me
    procedure(ode_f) :: f
    integer :: neq(*)
    real(wp) :: t, y(*), ydot(*)
    call me%f(me, t, y(1:me%n), ydot(1:me%n))
end subroutine lsode_call_ode_f

!> JAC for DLSODE: the user's jac, with the solver; pd(nrowpd,*) is passed as
!! pd(n,n) (full) or pd(ml+mu+1,n) (banded).
recursive subroutine lsode_call_ode_jac(me, jac, neq, t, y, ml, mu, pd, nrowpd)
    class(lsode_solver), intent(inout) :: me
    procedure(ode_jac) :: jac
    integer :: neq(*), ml, mu, nrowpd
    real(wp) :: t, y(*), pd(nrowpd,*)
    if (mod(me%mf, 10) >= 4) then
        call me%jac(me, t, y(1:me%n), ml, mu, pd(1:ml + mu + 1, 1:me%n))
    else
        call me%jac(me, t, y(1:me%n), ml, mu, pd(1:me%n, 1:me%n))
    end if
end subroutine lsode_call_ode_jac

!*****************************************************************************
! the user routines passed to the drivers: never called (the solver types
! call the user's routines instead)

subroutine no_f(neq, t, y, ydot)
    integer :: neq(*)
    real(wp) :: t, y(*), ydot(*)
    error stop 'odepack: internal error (no_f called)'
end subroutine no_f

subroutine no_jac(neq, t, y, ml, mu, pd, nrowpd)
    integer :: neq(*), ml, mu, nrowpd
    real(wp) :: t, y(*), pd(nrowpd,*)
    error stop 'odepack: internal error (no_jac called)'
end subroutine no_jac

end module odepack
