!> The object-oriented interface to ODEPACK.
!!
!! One solver type per family of ODEPACK solvers, all extending
!! [[ode_solver]]:
!!
!! * [[lsode_solver]]: dy/dt = f(t,y), stiff (BDF) or nonstiff (Adams), with
!!   a full, banded or diagonal Jacobian, user-supplied or internal (DLSODE).
!! * [[lsoda_solver]]: the same, switching automatically between the nonstiff
!!   and the stiff method (DLSODA).
!! * [[lsodar_solver]]: DLSODA with root finding (DLSODAR).
!! * [[lsodes_solver]]: dy/dt = f(t,y) with a sparse Jacobian (DLSODES).
!! * [[lsodi_solver]]: A(t,y) dy/dt = g(t,y), linearly implicit, with full or
!!   banded matrices (DLSODI).
!! * [[lsoibt_solver]]: the same with block tridiagonal matrices (DLSOIBT).
!! * [[lsodis_solver]]: the same with sparse matrices (DLSODIS).
!! * [[lsodpk_solver]]: dy/dt = f(t,y) with preconditioned Krylov methods for
!!   the linear systems (DLSODPK).
!! * [[lsodkr_solver]]: the same with root finding, and switching between
!!   functional and Newton iteration (DLSODKR).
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
use odepack_kinds, only: wp, lenrat
use odepack_state, only: odepack_class
use odepack_callbacks, only: ode_f, ode_jac, lsodes_jac, ode_res, lsodi_adda, lsodi_jac, lsoibt_adda, lsoibt_jac, &
                             lsodis_adda, lsodis_jac, ode_g, lsodpk_jac, lsodkr_jac, krylov_psol
use odepack_core, only: dintdy
use odepack_drivers, only: dlsode, dlsoda, dlsodar, dlsodes, dlsodi, dlsoibt, dlsodis, dlsodpk, dlsodkr
implicit none
private

public :: wp

! status codes (the ISTATE values of the original calling sequence, where
! negative)
integer, parameter, public :: ODE_SUCCESS = 0               !! the requested output was computed
integer, parameter, public :: ODE_RES_STOP = 2              !! the implicit solvers: res set ires = 2 (call again to go on)
integer, parameter, public :: ODE_ROOT = 1                  !! stopped at a root of g (see `roots`)
integer, parameter, public :: ODE_TOO_MUCH_WORK = -1        !! MAX_STEPS steps were taken on this call
integer, parameter, public :: ODE_TOO_MUCH_ACCURACY = -2    !! the tolerances are too small for the machine precision
integer, parameter, public :: ODE_ILLEGAL_INPUT = -3        !! illegal input, or the solver was used incorrectly
integer, parameter, public :: ODE_ERROR_TEST_FAILURES = -4  !! repeated error test failures (or with |h| = hmin)
integer, parameter, public :: ODE_CONVERGENCE_FAILURES = -5 !! repeated corrector convergence failures (or with |h| = hmin)
integer, parameter, public :: ODE_RES_ERROR = -7            !! the implicit solvers: res kept setting ires = 3
integer, parameter, public :: ODE_INITIAL_YDOT_FAILED = -8  !! the implicit solvers: dy/dt could not be computed at
                                                            !! the start (A singular, or an error from res)
integer, parameter, public :: ODE_SPARSE_SOLVER_ERROR = -9 !! `lsodis_solver`: a fatal error of the sparse solver
integer, parameter, public :: ODE_ZERO_ERROR_WEIGHT = -6   !! an error weight became zero (a pure relative tolerance, and y_i = 0)

! methods
integer, parameter, public :: ODE_ADAMS = 1 !! implicit Adams (nonstiff problems)
integer, parameter, public :: ODE_BDF = 2   !! backward differentiation formulas (stiff problems)

! the corrector iteration and the Jacobian
integer, parameter, public :: ODE_FUNCTIONAL_ITERATION = 0 !! no Jacobian (functional iteration)
integer, parameter, public :: ODE_USER_JACOBIAN = 1        !! the user's JAC, full (or banded with ml, mu)
integer, parameter, public :: ODE_INTERNAL_JACOBIAN = 2    !! difference quotients, full (or banded with ml, mu)
integer, parameter, public :: ODE_DIAGONAL_JACOBIAN = 3    !! an internal diagonal approximation

! the sparsity structure of the Jacobian (lsodes_solver)
integer, parameter, public :: ODE_SPARSITY_GIVEN = 0    !! given by the user (ia, ja)
integer, parameter, public :: ODE_SPARSITY_FROM_JAC = 1 !! from calls of jac
integer, parameter, public :: ODE_SPARSITY_FROM_F = 2   !! from calls of f
integer, parameter, public :: ODE_SPARSITY_FROM_RES = 2 !! (lsodis_solver) from calls of res

! the Krylov methods (and ODE_FUNCTIONAL_ITERATION)
integer, parameter, public :: ODE_SPIOM = 1               !! scaled preconditioned incomplete orthogonalization
integer, parameter, public :: ODE_SPIGMR = 2              !! scaled preconditioned GMRES
integer, parameter, public :: ODE_PCG = 3                 !! preconditioned conjugate gradient
integer, parameter, public :: ODE_PCGS = 4                !! scaled preconditioned conjugate gradient
integer, parameter, public :: ODE_PRECONDITIONER_ONLY = 9 !! no Krylov iteration: psol solves the linear systems

! preconditioning
integer, parameter, public :: ODE_NO_PRECONDITIONING = 0
integer, parameter, public :: ODE_LEFT_PRECONDITIONING = 1
integer, parameter, public :: ODE_RIGHT_PRECONDITIONING = 2
integer, parameter, public :: ODE_BOTH_PRECONDITIONING = 3   !! (also: with PCG and PCGS)

!> Statistics and the other optional outputs of an integration.
type, public :: ode_stats
    integer  :: steps = 0                !! number of steps taken
    integer  :: f_evaluations = 0        !! number of evaluations of f
    integer  :: jacobian_evaluations = 0 !! number of Jacobian evaluations (and LU decompositions)
    integer  :: last_order = 0           !! the order of the last successful step
    integer  :: next_order = 0           !! the order to be tried on the next step
    real(wp) :: last_step = 0.0_wp       !! the size of the last successful step
    real(wp) :: next_step = 0.0_wp       !! the step size to be tried on the next step
    real(wp) :: tcur = 0.0_wp            !! how far the integration has actually gone
    real(wp) :: tolsf = 0.0_wp           !! tolerance scale factor, if too much accuracy was requested
    integer  :: worst_component = 0      !! after an error test or convergence failure: the component
                                         !! with the largest weighted local error
    integer  :: real_work = 0                 !! the length of the real work space used
    integer  :: integer_work = 0              !! the length of the integer work space used
    integer  :: g_evaluations = 0             !! number of evaluations of g (root finding)
    integer  :: method_used = 0               !! the method of the last step (DLSODA(R): ODE_ADAMS or ODE_BDF)
    integer  :: next_method = 0               !! the method for the next step (DLSODA(R))
    real(wp) :: t_switch = 0.0_wp             !! where the last method switch was made (DLSODA(R))
    integer  :: nonzeros = 0                  !! `DLSODES`: nonzeros in the Jacobian (with the diagonal)
    integer  :: column_groups = 0             !! `DLSODES`: column groups of the difference quotients
    integer  :: lu_decompositions = 0         !! `DLSODES`: LU decompositions
    integer  :: nonzeros_l = 0                !! `DLSODES`: nonzeros in the L factor
    integer  :: nonzeros_u = 0                !! `DLSODES`: nonzeros in the U factor
    integer  :: nonlinear_iterations = 0      !! Krylov solvers: nonlinear (Newton) iterations
    integer  :: linear_iterations = 0         !! Krylov solvers: linear (Krylov) iterations
    integer  :: psol_calls = 0                !! Krylov solvers: calls of psol
    integer  :: nonlinear_failures = 0        !! Krylov solvers: nonlinear convergence failures
    integer  :: linear_failures = 0           !! Krylov solvers: linear convergence failures
    integer  :: functional_steps = 0          !! `DLSODKR`: steps with functional iteration
    integer  :: jacobian_data_evaluations = 0 !! `DLSODKR`: evaluations of the preconditioner data
                                              !! (jacobian_evaluations: of the preconditioners)
end type ode_stats

!> What all the solvers have in common.
type, abstract, extends(odepack_class), public :: ode_solver
    private
    integer                       :: n = 0                 !! number of equations
    logical                       :: initialized = .false. !! initialize was called
    logical                       :: started = .false.     !! start was called
    logical                       :: changed = .false.     !! settings changed since the last call (ISTATE = 3)
    integer                       :: itol = 1              !! scalar or vector tolerances
    real(wp), allocatable         :: rtol(:)               !! relative tolerance(s)
    real(wp), allocatable         :: atol(:)               !! absolute tolerance(s)
    real(wp)                      :: h0 = 0.0_wp           !! initial step size (0: computed)
    real(wp)                      :: hmin = 0.0_wp         !! minimum step size
    real(wp)                      :: hmax = 0.0_wp         !! maximum step size (0: none)
    integer                       :: max_order = 0         !! maximum order (0: the method's)
    integer                       :: max_steps = 0         !! maximum number of steps on one call (0: 500)
    integer                       :: max_warnings = 0      !! maximum number of "t + h = t" warnings (0: 10)
    logical                       :: use_tcrit = .false.   !! never step past tcrit
    real(wp)                      :: tcrit = 0.0_wp        !! (ITASK 4, 5)
    real(wp)                      :: tv = 0.0_wp           !! the current value of t
    real(wp), allocatable         :: yv(:)                 !! the current solution
    real(wp), allocatable         :: rwork(:)              !! the real work space
    integer, allocatable          :: iwork(:)              !! the integer work space
    integer                       :: istate = 1            !! the state for the next call
    integer                       :: istat = ODE_SUCCESS   !! the status of the last call
    character(len=:), allocatable :: msg                   !! the message of the last call
contains
    private
    generic, public :: set_tolerances => set_tolerances_ss, set_tolerances_sv, set_tolerances_vs, set_tolerances_vv
    procedure :: set_tolerances_ss, set_tolerances_sv, set_tolerances_vs, set_tolerances_vv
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
    procedure, public :: messages => solver_messages
    procedure, public :: set_message_printing
    procedure :: neq
    procedure :: run
    procedure :: set_error
    procedure :: add_stats
    procedure :: setup_check
    procedure :: reset_settings
    procedure :: interrupt_status
    procedure(call_driver_interface), deferred :: call_driver
    procedure(work_sizes_interface), deferred :: work_sizes
    procedure(set_inputs_interface), deferred :: set_inputs
end type ode_solver

abstract interface
    subroutine call_driver_interface(me, tout, itask, y, t, rwork, iwork, istate)
        !! call the family's driver (with the arrays moved out of the object)
        import :: ode_solver, wp
        implicit none
        class(ode_solver), intent(inout) :: me   !! the solver
        real(wp), intent(in)             :: tout !! the next value of t at which a solution is
                                                 !! wanted
        integer, intent(in) :: itask                       !! the task: 1 or 4, integrate to tout; 2
                                                           !! or 5, take one step (4 and 5: not past tcrit)
        real(wp), intent(inout)              :: y(:)     !! the dependent variables
        real(wp), intent(inout)              :: t        !! the independent variable
        real(wp), allocatable, intent(inout) :: rwork(:) !! the real work space (DLSODES and DLSODIS
                                                         !! may enlarge it)
        integer, allocatable, intent(inout) :: iwork(:) !! the integer work space
        integer, intent(inout)              :: istate   !! the state of the integration , as in the
                                                        !! driver
    end subroutine call_driver_interface
    subroutine work_sizes_interface(me, lrw, liw)
        !! the lengths of the work arrays the driver needs
        import :: ode_solver
        implicit none
        class(ode_solver), intent(in) :: me  !! the solver
        integer, intent(out)          :: lrw !! the length of the real work array
        integer, intent(out)          :: liw !! the length of the integer work array
    end subroutine work_sizes_interface
    subroutine set_inputs_interface(me)
        !! the family's conditional inputs in IWORK and RWORK (e.g. the band widths)
        import :: ode_solver
        implicit none
        class(ode_solver), intent(inout) :: me   !! the solver
    end subroutine set_inputs_interface
    subroutine ode_rhs(me, t, y, ydot)
        !! f(t,y): the derivatives dy/dt
        import :: ode_solver, wp
        implicit none
        class(ode_solver), intent(inout) :: me      !! the solver
        real(wp), intent(in)             :: t       !! the independent variable
        real(wp), intent(in)             :: y(:)    !! the dependent variables
        real(wp), intent(out)            :: ydot(:) !! the derivatives dy/dt
    end subroutine ode_rhs
    subroutine ode_jacobian(me, t, y, ml, mu, pd)
        !! the Jacobian df/dy: full, pd(n,n), with pd(i,j) = df_i/dy_j; or
        !! banded, pd(ml+mu+1,n), with df_i/dy_j in pd(i-j+mu+1,j). The
        !! elements not set are zero.
        import :: ode_solver, wp
        implicit none
        class(ode_solver), intent(inout) :: me      !! the solver
        real(wp), intent(in)             :: t       !! the independent variable
        real(wp), intent(in)             :: y(:)    !! the dependent variables
        integer, intent(in)              :: ml, mu  !! the band widths (banded Jacobian only)
        real(wp), intent(inout)          :: pd(:,:) !! the Jacobian, full or banded (zero on entry, except as
                                                    !! set)
    end subroutine ode_jacobian
    subroutine ode_roots(me, t, y, gout)
        !! the functions g(t,y) whose roots are found
        import :: ode_solver, wp
        implicit none
        class(ode_solver), intent(inout) :: me      !! the solver
        real(wp), intent(in)             :: t       !! the independent variable
        real(wp), intent(in)             :: y(:)    !! the dependent variables
        real(wp), intent(out)            :: gout(:) !! the values of the functions g(t,y)
    end subroutine ode_roots
    subroutine ode_sparse_jacobian(me, t, y, j, pdj)
        !! `lsodes_solver`: column j of df/dy (only its nonzeros need be set:
        !! pdj is zero on entry).
        import :: ode_solver, wp
        implicit none
        class(ode_solver), intent(inout) :: me     !! the solver
        real(wp), intent(in)             :: t      !! the independent variable
        real(wp), intent(in)             :: y(:)   !! the dependent variables
        integer, intent(in)              :: j      !! the column of df/dy to compute
        real(wp), intent(inout)          :: pdj(:) !! column j of df/dy (zero on entry)
    end subroutine ode_sparse_jacobian
    subroutine ode_residual(me, t, y, s, r, ires)
        !! The implicit solvers: the residual r = g(t,y) - A(t,y)*s.
        import :: ode_solver, wp
        implicit none
        class(ode_solver), intent(inout) :: me   !! the solver
        real(wp), intent(in)             :: t    !! the independent variable
        real(wp), intent(in)             :: y(:) !! the dependent variables
        real(wp), intent(in)             :: s(:) !! the derivatives dy/dt (the current estimate)
        real(wp), intent(out)            :: r(:) !! the residual r = g(t,y) - A(t,y)*s
        integer, intent(inout)           :: ires !! on input, 1 (the full residual is needed) or -1 (only
                                                 !! for dr/dy: terms that do not depend on y may be
                                                 !! left out); on output, unchanged, or 2 (return now,
                                                 !! with ODE_RES_STOP), or 3 (an error, such as an
                                                 !! illegal y: a smaller step is tried)
    end subroutine ode_residual
    subroutine ode_add_a(me, t, y, ml, mu, p)
        !! `lsodi_solver`: add A(t,y) to p: p(i,j) += a(i,j) (full), or
        !! p(i-j+mu+1,j) += a(i,j) (banded).
        import :: ode_solver, wp
        implicit none
        class(ode_solver), intent(inout) :: me     !! the solver
        real(wp), intent(in)             :: t      !! the independent variable
        real(wp), intent(in)             :: y(:)   !! the dependent variables
        integer, intent(in)              :: ml, mu !! the band widths (banded matrices only)
        real(wp), intent(inout)          :: p(:,:) !! the matrix to which A is added: full, or banded with
                                                   !! a(i,j) in p(i-j+mu+1,j)
    end subroutine ode_add_a
    subroutine ode_residual_jacobian(me, t, y, s, ml, mu, p)
        !! `lsodi_solver`: dr/dy at (t,y,s), in p, full or banded (p is zero on
        !! entry).
        import :: ode_solver, wp
        implicit none
        class(ode_solver), intent(inout) :: me     !! the solver
        real(wp), intent(in)             :: t      !! the independent variable
        real(wp), intent(in)             :: y(:)   !! the dependent variables
        real(wp), intent(in)             :: s(:)   !! the derivatives dy/dt (the current estimate)
        integer, intent(in)              :: ml, mu !! the band widths (banded matrices only)
        real(wp), intent(inout)          :: p(:,:) !! dr/dy, full or banded (zero on entry)
    end subroutine ode_residual_jacobian
    subroutine ode_block_add_a(me, t, y, mb, nb, pa, pb, pc)
        !! `lsoibt_solver`: add the blocks of A(t,y) to pa (the diagonal blocks),
        !! pb (the superdiagonal ones) and pc (the subdiagonal ones), each
        !! (mb,mb,nb): row block k of A is pc(:,:,k), pa(:,:,k), pb(:,:,k) in
        !! the columns of blocks k-1, k, k+1 (pc(:,:,1) is in block 3, and
        !! pb(:,:,nb) in block nb-2).
        import :: ode_solver, wp
        implicit none
        class(ode_solver), intent(inout) :: me        !! the solver
        real(wp), intent(in)             :: t         !! the independent variable
        real(wp), intent(in)             :: y(:)      !! the dependent variables
        integer, intent(in)              :: mb        !! the block size
        integer, intent(in)              :: nb        !! the number of blocks
        real(wp), intent(inout)          :: pa(:,:,:) !! the diagonal blocks (mb by mb by nb)
        real(wp), intent(inout)          :: pb(:,:,:) !! the superdiagonal blocks (mb by mb by nb)
        real(wp), intent(inout)          :: pc(:,:,:) !! the subdiagonal blocks (mb by mb by nb)
    end subroutine ode_block_add_a
    subroutine ode_block_jacobian(me, t, y, s, mb, nb, pa, pb, pc)
        !! `lsoibt_solver`: the blocks of dr/dy at (t,y,s), as in
        !! ode_block_add_a (pa, pb and pc are zero on entry).
        import :: ode_solver, wp
        implicit none
        class(ode_solver), intent(inout) :: me        !! the solver
        real(wp), intent(in)             :: t         !! the independent variable
        real(wp), intent(in)             :: y(:)      !! the dependent variables
        real(wp), intent(in)             :: s(:)      !! the derivatives dy/dt (the current estimate)
        integer, intent(in)              :: mb        !! the block size
        integer, intent(in)              :: nb        !! the number of blocks
        real(wp), intent(inout)          :: pa(:,:,:) !! the diagonal blocks of dr/dy (mb by mb by nb; zero on
                                                      !! entry)
        real(wp), intent(inout) :: pb(:,:,:)     !! the superdiagonal blocks of dr/dy (mb by mb by nb; zero on
                                                 !! entry)
        real(wp), intent(inout) :: pc(:,:,:)     !! the subdiagonal blocks of dr/dy (mb by mb by nb; zero on
                                                 !! entry)
    end subroutine ode_block_jacobian
    subroutine ode_sparse_add_a(me, t, y, j, p)
        !! `lsodis_solver`: add column j of A(t,y) to p.
        import :: ode_solver, wp
        implicit none
        class(ode_solver), intent(inout) :: me   !! the solver
        real(wp), intent(in)             :: t    !! the independent variable
        real(wp), intent(in)             :: y(:) !! the dependent variables
        integer, intent(in)              :: j    !! the column of A to add
        real(wp), intent(inout)          :: p(:) !! the column to which column j of A is added
    end subroutine ode_sparse_add_a
    subroutine ode_sparse_residual_jacobian(me, t, y, s, j, pdj)
        !! `lsodis_solver`: column j of dr/dy at (t,y,s) (pdj is zero on entry).
        import :: ode_solver, wp
        implicit none
        class(ode_solver), intent(inout) :: me     !! the solver
        real(wp), intent(in)             :: t      !! the independent variable
        real(wp), intent(in)             :: y(:)   !! the dependent variables
        real(wp), intent(in)             :: s(:)   !! the derivatives dy/dt (the current estimate)
        integer, intent(in)              :: j      !! the column of dr/dy to compute
        real(wp), intent(inout)          :: pdj(:) !! column j of dr/dy (zero on entry)
    end subroutine ode_sparse_residual_jacobian
    subroutine ode_preconditioner_setup(me, t, y, ysv, rewt, fty, v, hl0, jok, wpre, iwp, ier)
        !! Krylov solvers: compute and preprocess the data for the
        !! preconditioners, approximating I - hl0*df/dy, in wp and iwp.
        import :: ode_solver, wp
        implicit none
        class(ode_solver), intent(inout) :: me      !! the solver
        real(wp), intent(in)             :: t       !! the independent variable
        real(wp), intent(inout)          :: y(:)    !! the dependent variables (may be changed)
        real(wp), intent(in)             :: ysv(:)  !! the dependent variables (not to be changed)
        real(wp), intent(in)             :: rewt(:) !! the reciprocals of the error weights
        real(wp), intent(in)             :: fty(:)  !! f(t,y)
        real(wp), intent(inout)          :: v(:)    !! work space
        real(wp), intent(in)             :: hl0     !! the scalar in I - hl0*df/dy
        integer, intent(in)              :: jok     !! 1, saved Jacobian data may be used
                                                    !! (DLSODKR); -1, it must be evaluated
        real(wp), intent(inout) :: wpre(:) !! the preconditioner data (lwp)
        integer, intent(inout)  :: iwp(:)  !! the preconditioner data (liwp)
        integer, intent(out)    :: ier     !! 0, or not 0 to have a smaller step tried
    end subroutine ode_preconditioner_setup
    subroutine ode_preconditioner_solve(me, t, y, fty, wk, hl0, wpre, iwp, b, lr, ier)
        !! Krylov solvers: solve P x = b, with P the left (lr = 1) or right
        !! (lr = 2) preconditioner, the preconditioner P (lr = 3, PCG and
        !! PCGS), or an approximation of I - hl0*df/dy (lr = 0,
        !! ODE_PRECONDITIONER_ONLY); x is returned in b.
        import :: ode_solver, wp
        implicit none
        class(ode_solver), intent(inout) :: me      !! the solver
        real(wp), intent(in)             :: t       !! the independent variable
        real(wp), intent(in)             :: y(:)    !! the dependent variables
        real(wp), intent(in)             :: fty(:)  !! f(t,y)
        real(wp), intent(inout)          :: wk(:)   !! work space
        real(wp), intent(in)             :: hl0     !! the scalar in I - hl0*df/dy
        real(wp), intent(inout)          :: wpre(:) !! the preconditioner data (lwp)
        integer, intent(inout)           :: iwp(:)  !! the preconditioner data (liwp)
        real(wp), intent(inout)          :: b(:)    !! the right-hand side, then the solution
        integer, intent(in)              :: lr      !! which to solve with: 1 the left preconditioner, 2 the
                                                    !! right one, 3 P (PCG and PCGS), 0 an approximation of I -
                                                    !! hl0*df/dy
        integer, intent(out) :: ier              !! 0, > 0 (a recoverable error: a smaller step
                                                 !! is tried) or < 0 (stop)
    end subroutine ode_preconditioner_solve
end interface
public :: ode_residual, ode_add_a, ode_residual_jacobian, ode_block_add_a, ode_block_jacobian
public :: ode_sparse_add_a, ode_sparse_residual_jacobian
public :: ode_rhs, ode_jacobian, ode_roots, ode_sparse_jacobian, ode_preconditioner_setup, ode_preconditioner_solve

!> The root functions of a solver (DLSODAR, DLSODKR).
type :: root_set
    procedure(ode_roots), pointer, nopass :: g => null() !! the functions
    integer                               :: ng = 0      !! their number
    integer, allocatable                  :: jroot(:)    !! which have a root
end type root_set

!> The solvers for dy/dt = f(t,y): the derivatives f, and a full or banded
!! Jacobian.
type, abstract, extends(ode_solver), public :: explicit_solver
    private
    procedure(ode_rhs), pointer, nopass      :: f => null()      !! the derivatives
    procedure(ode_jacobian), pointer, nopass :: jac => null()    !! the Jacobian (optional)
    logical                                  :: banded = .false. !! the Jacobian is banded
    integer                                  :: ml = 0, mu = 0   !! band widths (banded Jacobian)
contains
    private
    ! (internal: the calls of the user's routines from the core; public, as
    ! the procedures they override are)
    procedure         :: setup
    procedure, public :: call_ode_f => explicit_call_ode_f
    procedure, public :: call_ode_jac => explicit_call_ode_jac
end type explicit_solver

!> Solver for dy/dt = f(t,y), with the Adams or the BDF method, and a full,
!! banded or diagonal Jacobian, user-supplied or internal.
type, extends(explicit_solver), public :: lsode_solver
    private
    integer :: mf = 0                  !! 10*METH + MITER
contains
    private
    procedure, public :: initialize => lsode_initialize
    procedure         :: call_driver => lsode_call_driver
    procedure         :: work_sizes => lsode_work_sizes
    procedure         :: set_inputs => lsode_set_inputs
end type lsode_solver

!> Solver for dy/dt = f(t,y), switching automatically between the nonstiff
!! (Adams) and the stiff (BDF) method; a full or banded Jacobian,
!! user-supplied or internal, for the stiff method.
type, extends(explicit_solver), public :: lsoda_solver
    private
    integer :: jt = 0         !! the kind of Jacobian
    integer :: mxordn = 0     !! maximum order of the nonstiff method (0: 12)
    integer :: mxords = 0     !! maximum order of the stiff method (0: 5)
    logical :: ixpr = .false. !! print a message at each method switch
contains
    private
    procedure, public :: initialize => lsoda_initialize
    procedure, public :: set_max_orders
    procedure, public :: set_print_switches
    procedure         :: call_driver => lsoda_call_driver
    procedure         :: work_sizes => lsoda_work_sizes
    procedure         :: set_inputs => lsoda_set_inputs
    procedure         :: add_stats => lsoda_add_stats
end type lsoda_solver

!> Solver for dy/dt = f(t,y), with the Adams or BDF method, and sparse
!! matrix methods for the linear systems.
type, extends(explicit_solver), public :: lsodes_solver
    private
    procedure(ode_sparse_jacobian), pointer, nopass :: sjac => null() !! (optional)
    integer                                         :: mf = 0         !! 100*MOSS + 10*METH + MITER
    integer, allocatable                            :: ia(:), ja(:)   !! the sparsity structure (ODE_SPARSITY_GIVEN)
    integer                                         :: nnz = 0        !! the estimate of the nonzeros, for the work space
    real(wp)                                        :: seth = 0.0_wp  !! the threshold below which Jacobian elements are left out
contains
    private
    procedure, public :: initialize => lsodes_initialize
    procedure, public :: set_jacobian_threshold
    procedure, public :: sparsity => lsodes_sparsity
    procedure         :: call_driver => lsodes_call_driver
    procedure         :: work_sizes => lsodes_work_sizes
    procedure         :: set_inputs => lsodes_set_inputs
    procedure         :: add_stats => lsodes_add_stats
    procedure, public :: call_lsodes_jac => lsodes_call_lsodes_jac   ! (internal)
end type lsodes_solver

!> What the solvers for the linearly implicit A(t,y) dy/dt = g(t,y) share:
!! the residual routine, and the initial dy/dt.
type, abstract, extends(ode_solver), public :: implicit_solver
    private
    procedure(ode_residual), pointer, nopass :: res => null() !! the residual
    real(wp), allocatable                    :: ydoti(:)      !! the initial dy/dt (if given); the residual
                                                              !! after some failures
    logical :: ydot_given = .false.    !! dy/dt at the start was given (ISTATE = 1, not 0)
contains
    private
    procedure         :: implicit_setup
    procedure         :: begin_call
    procedure         :: interrupt_status => implicit_interrupt_status
    procedure, public :: set_initial_derivative
    procedure, public :: call_ode_res => implicit_call_ode_res   ! (internal)
end type implicit_solver

!> Solver for A(t,y) dy/dt = g(t,y), with the Adams or BDF method, and full
!! or banded matrices; dr/dy user-supplied or internal.
type, extends(implicit_solver), public :: lsodi_solver
    private
    procedure(ode_add_a), pointer, nopass             :: adda => null()
    procedure(ode_residual_jacobian), pointer, nopass :: jac => null() !! (optional)
    integer                                           :: mf = 0        !! 10*METH + MITER
    logical                                           :: banded = .false.
    integer                                           :: ml = 0, mu = 0
contains
    private
    procedure, public :: initialize => lsodi_initialize
    procedure         :: call_driver => lsodi_call_driver
    procedure         :: work_sizes => lsodi_work_sizes
    procedure         :: set_inputs => lsodi_set_inputs
    procedure, public :: call_lsodi_adda => lsodi_call_lsodi_adda ! (internal)
    procedure, public :: call_lsodi_jac => lsodi_call_lsodi_jac   ! (internal)
end type lsodi_solver

!> Solver for A(t,y) dy/dt = g(t,y), with block tridiagonal matrices.
type, extends(implicit_solver), public :: lsoibt_solver
    private
    procedure(ode_block_add_a), pointer, nopass    :: adda => null()
    procedure(ode_block_jacobian), pointer, nopass :: jac => null()  !! (optional)
    integer                                        :: mf = 0         !! 10*METH + MITER
    integer                                        :: mb = 0, nb = 0 !! the block size, and the number of blocks
contains
    private
    procedure, public :: initialize => lsoibt_initialize
    procedure         :: call_driver => lsoibt_call_driver
    procedure         :: work_sizes => lsoibt_work_sizes
    procedure         :: set_inputs => lsoibt_set_inputs
    procedure, public :: call_lsoibt_adda => lsoibt_call_lsoibt_adda ! (internal)
    procedure, public :: call_lsoibt_jac => lsoibt_call_lsoibt_jac   ! (internal)
end type lsoibt_solver

!> Solver for A(t,y) dy/dt = g(t,y), with sparse matrices.
type, extends(implicit_solver), public :: lsodis_solver
    private
    procedure(ode_sparse_add_a), pointer, nopass             :: adda => null()
    procedure(ode_sparse_residual_jacobian), pointer, nopass :: jac => null() !! (optional)
    integer                                                  :: mf = 0        !! 100*MOSS + 10*METH + MITER
    integer, allocatable                                     :: ia(:), ja(:)  !! the structure of A (if given)
    integer, allocatable                                     :: ic(:), jc(:)  !! the structure of dr/dy (if given)
    integer                                                  :: nnz = 0       !! the estimate of the nonzeros, for the work space
contains
    private
    procedure, public :: initialize => lsodis_initialize
    procedure         :: call_driver => lsodis_call_driver
    procedure         :: work_sizes => lsodis_work_sizes
    procedure         :: set_inputs => lsodis_set_inputs
    procedure         :: add_stats => lsodis_add_stats
    procedure, public :: sparsity => lsodis_sparsity
    procedure, public :: call_lsodis_adda => lsodis_call_lsodis_adda ! (internal)
    procedure, public :: call_lsodis_jac => lsodis_call_lsodis_jac   ! (internal)
end type lsodis_solver

!> Solver for dy/dt = f(t,y), with the Adams or BDF method, and Newton
!! iteration with a preconditioned Krylov method for the linear systems
!! (or functional iteration).
type, extends(explicit_solver), public :: lsodpk_solver
    private
    procedure(ode_preconditioner_setup), pointer, nopass :: psetup => null()  !! (optional)
    procedure(ode_preconditioner_solve), pointer, nopass :: psol => null()
    integer                                              :: mf = 0            !! 10*METH + MITER
    integer                                              :: jpre = 0          !! the preconditioning
    integer                                              :: lwp = 0, liwp = 0 !! the lengths of the preconditioner data
    integer                                              :: maxl = 0, kmp = 0 !! the Krylov subspace dimension, and the orthogonalization
    real(wp)                                             :: delt = 0.0_wp     !! the linear convergence test constant
contains
    private
    procedure, public :: initialize => lsodpk_initialize
    procedure, public :: set_krylov_options
    procedure         :: call_driver => lsodpk_call_driver
    procedure         :: work_sizes => lsodpk_work_sizes
    procedure         :: set_inputs => lsodpk_set_inputs
    procedure         :: add_stats => lsodpk_add_stats
    procedure, public :: call_lsodpk_jac => lsodpk_call_lsodpk_jac   ! (internal)
    procedure, public :: call_lsodkr_jac => lsodpk_call_lsodkr_jac   ! (internal)
    procedure, public :: call_krylov_psol => lsodpk_call_krylov_psol ! (internal)
end type lsodpk_solver

!> lsodpk_solver with root finding, which also switches automatically
!! between functional iteration and Newton iteration.
type, extends(lsodpk_solver), public :: lsodkr_solver
    private
    type(root_set) :: r                  !! the root functions
contains
    private
    procedure, public :: set_roots => lsodkr_set_roots
    procedure, public :: roots => lsodkr_roots
    procedure         :: call_driver => lsodkr_call_driver
    procedure         :: work_sizes => lsodkr_work_sizes
    procedure         :: add_stats => lsodkr_add_stats
    procedure, public :: call_ode_g => lsodkr_call_ode_g   ! (internal)
end type lsodkr_solver

!> lsoda_solver, also finding the roots of functions g(t,y).
type, extends(lsoda_solver), public :: lsodar_solver
    private
    type(root_set) :: r                  !! the root functions
contains
    private
    procedure, public :: set_roots
    procedure, public :: roots
    procedure         :: call_driver => lsodar_call_driver
    procedure         :: work_sizes => lsodar_work_sizes
    procedure         :: add_stats => lsodar_add_stats
    procedure, public :: call_ode_g => lsodar_call_ode_g   ! (internal)
end type lsodar_solver

contains

!*****************************************************************************
! ode_solver

!-----------------------------------------------------------------------
!> Set the error tolerances (generic `set_tolerances`): a scalar or one per
!! equation, each of the relative and the absolute tolerance. The error
!! weight of y_i is rtol*|y_i| + atol.
subroutine set_tolerances_ss(me, rtol, atol, status)
    class(ode_solver), intent(inout) :: me     !! the solver
    real(wp), intent(in)             :: rtol   !! relative tolerance
    real(wp), intent(in)             :: atol   !! absolute tolerance
    integer, intent(out), optional   :: status !! ODE_SUCCESS, or the error code (as status())
    call store_tolerances(me, [rtol], [atol], .false., .false., status)
end subroutine set_tolerances_ss

!> The tolerances, with a scalar rtol and one atol per equation.
subroutine set_tolerances_sv(me, rtol, atol, status)
    class(ode_solver), intent(inout) :: me      !! the solver
    real(wp), intent(in)             :: rtol    !! relative tolerance
    real(wp), intent(in)             :: atol(:) !! absolute tolerances
    integer, intent(out), optional   :: status  !! ODE_SUCCESS, or the error code (as status())
    call store_tolerances(me, [rtol], atol, .false., .true., status)
end subroutine set_tolerances_sv

!> The tolerances, with one rtol per equation and a scalar atol.
subroutine set_tolerances_vs(me, rtol, atol, status)
    class(ode_solver), intent(inout) :: me      !! the solver
    real(wp), intent(in)             :: rtol(:) !! relative tolerances
    real(wp), intent(in)             :: atol    !! absolute tolerance
    integer, intent(out), optional   :: status  !! ODE_SUCCESS, or the error code (as status())
    call store_tolerances(me, rtol, [atol], .true., .false., status)
end subroutine set_tolerances_vs

!> The tolerances, with one rtol and one atol per equation.
subroutine set_tolerances_vv(me, rtol, atol, status)
    class(ode_solver), intent(inout) :: me      !! the solver
    real(wp), intent(in)             :: rtol(:) !! relative tolerances
    real(wp), intent(in)             :: atol(:) !! absolute tolerances
    integer, intent(out), optional   :: status  !! ODE_SUCCESS, or the error code (as status())
    call store_tolerances(me, rtol, atol, .true., .true., status)
end subroutine set_tolerances_vv

!> (set_tolerances) check and store the tolerances, and set ITOL
subroutine store_tolerances(me, rtol, atol, rvec, avec, status)
    class(ode_solver), intent(inout) :: me         !! the solver
    real(wp), intent(in)             :: rtol(:)    !! the relative tolerances (one, or one per equation)
    real(wp), intent(in)             :: atol(:)    !! the absolute tolerances (one, or one per equation)
    logical, intent(in)              :: rvec, avec !! rtol, atol: one per equation
    integer, intent(out), optional   :: status     !! ODE_SUCCESS, or the error code (as status())
    me%istat = ODE_SUCCESS
    me%msg = ''
    if ((rvec .and. size(rtol) /= me%n) .or. (avec .and. size(atol) /= me%n)) then
        call me%set_error('set_tolerances: a vector tolerance must have one element per equation')
    else
        me%rtol = rtol
        me%atol = atol
        ! ITOL: 1 both scalars, 2 vector atol, 3 vector rtol, 4 both vectors
        me%itol = 1 + merge(1, 0, avec) + merge(2, 0, rvec)
        me%changed = .true.
    end if
    if (present(status)) status = me%istat
end subroutine store_tolerances

!-----------------------------------------------------------------------
!> Step size settings (0 for the defaults).
subroutine set_step(me, h0, hmin, hmax)
    class(ode_solver), intent(inout) :: me   !! the solver
    real(wp), intent(in), optional   :: h0   !! the initial step size (default: computed)
    real(wp), intent(in), optional   :: hmin !! the minimum absolute step size (default 0)
    real(wp), intent(in), optional   :: hmax !! the maximum absolute step size (default: none)
    if (present(h0)) me%h0 = h0
    if (present(hmin)) me%hmin = hmin
    if (present(hmax)) me%hmax = hmax
    me%changed = .true.
end subroutine set_step

!-----------------------------------------------------------------------
!> Limits (0 for the defaults).
subroutine set_limits(me, max_order, max_steps, max_warnings)
    class(ode_solver), intent(inout) :: me           !! the solver
    integer, intent(in), optional    :: max_order    !! the maximum order (default: 12 Adams, 5 BDF)
    integer, intent(in), optional    :: max_steps    !! the maximum number of steps on one call (default 500)
    integer, intent(in), optional    :: max_warnings !! how many times to warn that t + h = t (default 10)
    if (present(max_order)) me%max_order = max_order
    if (present(max_steps)) me%max_steps = max_steps
    if (present(max_warnings)) me%max_warnings = max_warnings
    me%changed = .true.
end subroutine set_limits

!-----------------------------------------------------------------------
!> A critical point, which the integration does not go past (for example
!! a singularity of f).
subroutine set_tcrit(me, tcrit)
    class(ode_solver), intent(inout) :: me    !! the solver
    real(wp), intent(in)             :: tcrit !! the critical point
    me%use_tcrit = .true.
    me%tcrit = tcrit
end subroutine set_tcrit

!-----------------------------------------------------------------------
!> No critical point.
subroutine clear_tcrit(me)
    class(ode_solver), intent(inout) :: me   !! the solver
    me%use_tcrit = .false.
end subroutine clear_tcrit

!-----------------------------------------------------------------------
!> Start a new integration at t0, with y(t0) = y0.
subroutine start(me, t0, y0, status)
    class(ode_solver), intent(inout) :: me     !! the solver
    real(wp), intent(in)             :: t0     !! the initial value of t
    real(wp), intent(in)             :: y0(:)  !! the initial value of y
    integer, intent(out), optional   :: status !! ODE_SUCCESS, or the error code (as status())
    integer                          :: lrw, liw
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

!-----------------------------------------------------------------------
!> Integrate to tout (or to the critical point, if it comes first), and
!! return y(tout).
recursive subroutine integrate(me, tout, y, status)
    class(ode_solver), intent(inout) :: me     !! the solver
    real(wp), intent(in)             :: tout   !! where the solution is wanted
    real(wp), intent(out)            :: y(:)   !! the solution there
    integer, intent(out), optional   :: status !! ODE_SUCCESS, or the error code (as status())
    call me%run(tout, merge(4, 1, me%use_tcrit))
    if (size(y) == me%n .and. allocated(me%yv)) y = me%yv
    if (present(status)) status = me%istat
end subroutine integrate

!-----------------------------------------------------------------------
!> Take one step (not past the critical point, if any), and return the
!! solution at the end of it.
recursive subroutine step(me, tout, y, status)
    class(ode_solver), intent(inout) :: me   !! the solver
    real(wp), intent(in)             :: tout !! the direction of integration, and (on the first
                                             !! step) the scale for the initial step size
    real(wp), intent(out)          :: y(:)   !! the solution at the end of the step
    integer, intent(out), optional :: status !! ODE_SUCCESS, or the error code (as status())
    call me%run(tout, merge(5, 2, me%use_tcrit))
    if (size(y) == me%n .and. allocated(me%yv)) y = me%yv
    if (present(status)) status = me%istat
end subroutine step

!-----------------------------------------------------------------------
!> The k-th derivative of y at t, in the last step taken (DINTDY).
subroutine interpolate(me, t, k, dky, status)
    class(ode_solver), intent(inout) :: me     !! the solver
    real(wp), intent(in)             :: t      !! in [tcur - last_step, tcur]
    integer, intent(in)              :: k      !! 0 to the current order
    real(wp), intent(out)            :: dky(:) !! the k-th derivative of y at t
    integer, intent(out), optional   :: status !! ODE_SUCCESS, or the error code (as status())
    integer                          :: iflag
    real(wp)                         :: tt
    real(wp), allocatable            :: rw(:)
    me%istat = ODE_SUCCESS
    me%msg = ''
    if (.not. me%started) then
        call me%set_error('interpolate: start has not been called')
    else if (size(dky) /= me%n) then
        call me%set_error('interpolate: size(dky) must be the number of equations')
    end if
    if (me%istat == ODE_SUCCESS) then
        tt = t
        call me%clear_messages()
        call move_alloc(me%rwork, rw)
        call dintdy(me, tt, k, rw(me%dls1%lyh), me%dls1%nyh, dky, iflag)
        call move_alloc(rw, me%rwork)
        if (iflag /= 0) call me%set_error('interpolate: k or t out of range')
    end if
    if (present(status)) status = me%istat
end subroutine interpolate

!-----------------------------------------------------------------------
!> The current value of t.
pure real(wp) function solver_t(me)
    class(ode_solver), intent(in) :: me   !! the solver
    solver_t = me%tv
end function solver_t

!-----------------------------------------------------------------------
!> The current solution.
pure function solver_y(me) result(y)
    class(ode_solver), intent(in) :: me   !! the solver
    real(wp), allocatable         :: y(:)
    if (allocated(me%yv)) then
        y = me%yv
    else
        allocate (y(0))
    end if
end function solver_y

!-----------------------------------------------------------------------
!> The statistics and optional outputs of the integration so far.
function stats(me) result(st)
    class(ode_solver), intent(in) :: me   !! the solver
    type(ode_stats)               :: st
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
    call me%add_stats(st)
end function stats

!-----------------------------------------------------------------------
!> The family's own statistics (none by default).
subroutine add_stats(me, st)
    class(ode_solver), intent(in)  :: me !! the solver
    type(ode_stats), intent(inout) :: st !! the statistics, to which the family's own outputs are added
end subroutine add_stats

!-----------------------------------------------------------------------
!> The status of the last call (ODE_SUCCESS or one of the error codes).
pure integer function solver_status(me)
    class(ode_solver), intent(in) :: me   !! the solver
    solver_status = me%istat
end function solver_status

!-----------------------------------------------------------------------
!> The message of the last call: a description of the error, if any.
function message(me) result(msg)
    class(ode_solver), intent(in) :: me   !! the solver
    character(len=:), allocatable :: msg
    if (allocated(me%msg)) then
        msg = me%msg
    else
        msg = ''
    end if
end function message

!-----------------------------------------------------------------------
!> The messages of the last call (integrate, step, interpolate), as ODEPACK
!! words them (several lines; empty if there were none). They include the
!! warnings of successful calls (for example, that t + h = t).
function solver_messages(me) result(text)
    class(ode_solver), intent(in) :: me   !! the solver
    character(len=:), allocatable :: text
    if (allocated(me%message_log)) then
        text = me%message_log
    else
        text = ''
    end if
end function solver_messages

!-----------------------------------------------------------------------
!> Whether the messages are also printed when they occur (by default they
!! are only recorded: see messages()), and on which unit (default: the
!! standard output). initialize resets this to off.
subroutine set_message_printing(me, on, unit)
    class(ode_solver), intent(inout) :: me   !! the solver
    logical, intent(in)              :: on   !! print the messages
    integer, intent(in), optional    :: unit !! the unit to print them on
    me%mesflg = merge(1, 0, on)
    if (present(unit)) me%lunit = unit
end subroutine set_message_printing

!-----------------------------------------------------------------------
!> NEQ for the driver.
pure function neq(me)
    class(ode_solver), intent(in) :: me   !! the solver
    integer                       :: neq(1)
    neq(1) = me%n
end function neq

!-----------------------------------------------------------------------
!> Call the driver with ITASK.
recursive subroutine run(me, tout, itask)
    class(ode_solver), intent(inout) :: me    !! the solver
    real(wp), intent(in)             :: tout  !! the next value of t at which a solution is wanted
    integer, intent(in)              :: itask !! the task for the driver
    real(wp), allocatable            :: y(:), rw(:)
    integer, allocatable             :: iw(:)
    real(wp)                         :: t
    integer                          :: istate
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
        me%iwork(6) = me%max_steps
        me%iwork(7) = me%max_warnings
        call me%set_inputs()
        if (istate == 2) istate = 3
    end if
    if (me%use_tcrit) me%rwork(1) = me%tcrit
    call me%clear_messages()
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
    if (istate == 2 .or. istate == 3) then
        ! (if no step was taken yet, as when res stops the first step with
        ! ires = 2, the next call starts again)
        if (me%dls1%init /= 0) then
            me%changed = .false.
            me%istate = 2
        end if
        if (istate == 3) me%istat = me%interrupt_status()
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
        case (ODE_RES_ERROR)
            me%msg = 'res kept returning an error (ires = 3)'
        case (ODE_INITIAL_YDOT_FAILED)
            me%msg = 'the initial dy/dt could not be computed (A singular, or an error from res)'
        case (ODE_SPARSE_SOLVER_ERROR)
            me%msg = 'a fatal error of the sparse solver'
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

!-----------------------------------------------------------------------
!> The common start of initialize: reset the status.
subroutine setup_check(me)
    class(ode_solver), intent(inout) :: me   !! the solver
    me%istat = ODE_SUCCESS
    me%msg = ''
    me%initialized = .false.
    me%started = .false.
end subroutine setup_check

!-----------------------------------------------------------------------
!> The common part of the setup: the number of equations, and all the
!! settings back to their defaults.
subroutine reset_settings(me, n)
    class(ode_solver), intent(inout) :: me !! the solver
    integer, intent(in)              :: n  !! the number of equations
    me%n = n
    if (allocated(me%rtol)) deallocate (me%rtol)
    if (allocated(me%atol)) deallocate (me%atol)
    me%h0 = 0.0_wp
    me%hmin = 0.0_wp
    me%hmax = 0.0_wp
    me%max_order = 0
    me%max_steps = 0
    me%max_warnings = 0
    me%use_tcrit = .false.
    me%mesflg = 0   ! (the messages are only recorded: see set_message_printing)
end subroutine reset_settings

!-----------------------------------------------------------------------
!> The status of a return with ISTATE = 3: a root (DLSODAR, DLSODKR).
pure integer function interrupt_status(me)
    class(ode_solver), intent(in) :: me   !! the solver
    interrupt_status = ODE_ROOT
end function interrupt_status

!-----------------------------------------------------------------------
!> Record an error of the use of the solver.
subroutine set_error(me, msg)
    class(ode_solver), intent(inout) :: me  !! the solver
    character(len=*), intent(in)     :: msg !! the description of the error
    me%istat = ODE_ILLEGAL_INPUT
    me%msg = msg
end subroutine set_error

!*****************************************************************************
! explicit_solver

!-----------------------------------------------------------------------
!> Common part of initialize: the problem, and the default settings.
subroutine setup(me, n, f, jac, ml, mu)
    class(explicit_solver), intent(inout) :: me     !! the solver
    integer, intent(in)                   :: n      !! the number of equations
    procedure(ode_rhs)                    :: f      !! the derivatives
    procedure(ode_jacobian), optional     :: jac    !! the Jacobian
    integer, intent(in), optional         :: ml, mu !! the band widths (a banded Jacobian)
    call me%reset_settings(n)
    me%f => f
    me%jac => null()
    if (present(jac)) me%jac => jac
    me%banded = present(ml)
    me%ml = 0
    me%mu = 0
    if (present(ml)) me%ml = ml
    if (present(mu)) me%mu = mu
    me%initialized = .true.
end subroutine setup

!-----------------------------------------------------------------------
!> F for the core: the user's f, with the solver.
recursive subroutine explicit_call_ode_f(me, neq, t, y, ydot)
    class(explicit_solver), intent(inout) :: me      !! the solver
    integer                               :: neq(*)  !! the number of equations (not used: the solver has n)
    real(wp)                              :: t       !! the independent variable
    real(wp)                              :: y(*)    !! the dependent variables (n)
    real(wp)                              :: ydot(*) !! the derivatives dy/dt (n)
    call me%f(me, t, y(1:me%n), ydot(1:me%n))
end subroutine explicit_call_ode_f

!-----------------------------------------------------------------------
!> JAC for the core: the user's jac, with the solver; pd(nrowpd,*) is passed
!! as pd(n,n) (full) or pd(ml+mu+1,n) (banded).
recursive subroutine explicit_call_ode_jac(me, neq, t, y, ml, mu, pd, nrowpd)
    class(explicit_solver), intent(inout) :: me           !! the solver
    integer                               :: neq(*)       !! the number of equations (not used: the solver has n)
    integer                               :: ml, mu       !! the band widths (banded matrices only)
    integer                               :: nrowpd       !! the leading dimension of pd
    real(wp)                              :: t            !! the independent variable
    real(wp)                              :: y(*)         !! the dependent variables (n)
    real(wp)                              :: pd(nrowpd,*) !! the Jacobian (nrowpd by n)
    if (me%banded) then
        call me%jac(me, t, y(1:me%n), ml, mu, pd(1:ml + mu + 1, 1:me%n))
    else
        call me%jac(me, t, y(1:me%n), ml, mu, pd(1:me%n, 1:me%n))
    end if
end subroutine explicit_call_ode_jac

!*****************************************************************************
! lsode_solver

!-----------------------------------------------------------------------
!> Set up the problem (DLSODE).
subroutine lsode_initialize(me, n, f, jac, method, jacobian, ml, mu, status)
    class(lsode_solver), intent(inout) :: me       !! the solver
    integer, intent(in)                :: n        !! the number of equations
    procedure(ode_rhs)                 :: f        !! the derivatives
    procedure(ode_jacobian), optional  :: jac      !! the Jacobian
    integer, intent(in), optional      :: method   !! ODE_BDF (default) or ODE_ADAMS
    integer, intent(in), optional      :: jacobian !! ODE_USER_JACOBIAN (default if jac is
                                                   !! given), ODE_INTERNAL_JACOBIAN (default
                                                   !! otherwise), ODE_DIAGONAL_JACOBIAN or
                                                   !! ODE_FUNCTIONAL_ITERATION
    integer, intent(in), optional  :: ml, mu !! band widths: a banded Jacobian
    integer, intent(out), optional :: status !! ODE_SUCCESS, or the error code (as status())
    integer                        :: meth, miter
    call me%setup_check()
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
    if (present(ml)) miter = miter + 3   ! (4: user banded, 5: internal banded)
    me%mf = 10*meth + miter
    call me%setup(n, f, jac, ml, mu)
end subroutine lsode_initialize

!-----------------------------------------------------------------------
!> The lengths of DLSODE's work arrays (as DLSODE computes them).
subroutine lsode_work_sizes(me, lrw, liw)
    class(lsode_solver), intent(in) :: me  !! the solver
    integer, intent(out)            :: lrw !! the length of the real work array
    integer, intent(out)            :: liw !! the length of the integer work array
    integer                         :: meth, miter, maxord, lenwm
    integer, parameter              :: mord(2) = [12, 5]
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

!-----------------------------------------------------------------------
!> DLSODE's conditional inputs: the maximum order, the band widths.
subroutine lsode_set_inputs(me)
    class(lsode_solver), intent(inout) :: me   !! the solver
    me%iwork(5) = me%max_order
    if (mod(me%mf, 10) >= 4) then
        me%iwork(1) = me%ml
        me%iwork(2) = me%mu
    end if
end subroutine lsode_set_inputs

!-----------------------------------------------------------------------
!> Call DLSODE.
recursive subroutine lsode_call_driver(me, tout, itask, y, t, rwork, iwork, istate)
    class(lsode_solver), intent(inout) :: me   !! the solver
    real(wp), intent(in)               :: tout !! the next value of t at which a solution is wanted
                                               !!
    integer, intent(in) :: itask                       !! the task: 1 or 4, integrate to tout; 2 or 5,
                                                       !! take one step (4 and 5: not past tcrit)
    real(wp), intent(inout)              :: y(:)     !! the dependent variables
    real(wp), intent(inout)              :: t        !! the independent variable
    real(wp), allocatable, intent(inout) :: rwork(:) !! the real work space
    integer, allocatable, intent(inout)  :: iwork(:) !! the integer work space
    integer, intent(inout)               :: istate   !! the state of the integration , as in the
                                                     !! driver
    call dlsode(me, me%neq(), y, t, tout, me%itol, me%rtol, me%atol, itask, istate, 1, &
                rwork, size(rwork), iwork, size(iwork), me%mf)
end subroutine lsode_call_driver

!*****************************************************************************
! lsoda_solver

!-----------------------------------------------------------------------
!> Set up the problem (DLSODA). The Jacobian is used by the stiff method.
subroutine lsoda_initialize(me, n, f, jac, jacobian, ml, mu, status)
    class(lsoda_solver), intent(inout) :: me       !! the solver
    integer, intent(in)                :: n        !! the number of equations
    procedure(ode_rhs)                 :: f        !! the derivatives
    procedure(ode_jacobian), optional  :: jac      !! the Jacobian
    integer, intent(in), optional      :: jacobian !! ODE_USER_JACOBIAN (default if jac is
                                                   !! given) or ODE_INTERNAL_JACOBIAN
    integer, intent(in), optional  :: ml, mu !! band widths: a banded Jacobian
    integer, intent(out), optional :: status !! ODE_SUCCESS, or the error code (as status())
    integer                        :: kind
    call me%setup_check()
    kind = merge(ODE_USER_JACOBIAN, ODE_INTERNAL_JACOBIAN, present(jac))
    if (present(jacobian)) kind = jacobian
    if (n < 1) then
        call me%set_error('initialize: n must be at least 1')
    else if (kind /= ODE_USER_JACOBIAN .and. kind /= ODE_INTERNAL_JACOBIAN) then
        call me%set_error('initialize: jacobian must be ODE_USER_JACOBIAN or ODE_INTERNAL_JACOBIAN')
    else if (kind == ODE_USER_JACOBIAN .and. .not. present(jac)) then
        call me%set_error('initialize: jac is needed for ODE_USER_JACOBIAN')
    else if (present(ml) .neqv. present(mu)) then
        call me%set_error('initialize: give both ml and mu for a banded Jacobian')
    end if
    if (present(status)) status = me%istat
    if (me%istat /= ODE_SUCCESS) return
    ! JT: 1 user full, 2 internal full, 4 user banded, 5 internal banded
    me%jt = kind
    if (present(ml)) me%jt = kind + 3
    me%mxordn = 0
    me%mxords = 0
    me%ixpr = .false.
    call me%setup(n, f, jac, ml, mu)
end subroutine lsoda_initialize

!-----------------------------------------------------------------------
!> The maximum orders of the two methods (0 for the default). Without
!! these, the maximum order of set_limits (if any) is used for both.
subroutine set_max_orders(me, nonstiff, stiff)
    class(lsoda_solver), intent(inout) :: me       !! the solver
    integer, intent(in), optional      :: nonstiff !! of the Adams method (at most 12, the default)
    integer, intent(in), optional      :: stiff    !! of the BDF method (at most 5, the default)
    if (present(nonstiff)) me%mxordn = nonstiff
    if (present(stiff)) me%mxords = stiff
    me%changed = .true.
end subroutine set_max_orders

!-----------------------------------------------------------------------
!> Print a message at each method switch (IXPR).
subroutine set_print_switches(me, on)
    class(lsoda_solver), intent(inout) :: me !! the solver
    logical, intent(in)                :: on !! print a message at each switch
    me%ixpr = on
    me%changed = .true.
end subroutine set_print_switches

!-----------------------------------------------------------------------
!> The maximum orders used (MXORDN, MXORDS).
subroutine lsoda_orders(me, mxordn, mxords)
    class(lsoda_solver), intent(in) :: me     !! the solver
    integer, intent(out)            :: mxordn !! the maximum order of the nonstiff method (0: the default)
    integer, intent(out)            :: mxords !! the maximum order of the stiff method (0: the default)
    mxordn = me%max_order
    mxords = me%max_order
    if (me%mxordn > 0) mxordn = me%mxordn
    if (me%mxords > 0) mxords = me%mxords
end subroutine lsoda_orders

!-----------------------------------------------------------------------
!> The lengths of the work arrays (as DLSODA computes them; ng root functions).
subroutine lsoda_sizes(me, ng, lrw, liw)
    class(lsoda_solver), intent(in) :: me  !! the solver
    integer, intent(in)             :: ng  !! the number of root functions
    integer, intent(out)            :: lrw !! the length of the real work array
    integer, intent(out)            :: liw !! the length of the integer work array
    integer                         :: mxordn, mxords, lenwm
    call lsoda_orders(me, mxordn, mxords)
    if (mxordn <= 0) mxordn = 12
    if (mxords <= 0) mxords = 5
    mxordn = min(mxordn, 12)
    mxords = min(mxords, 5)
    if (me%banded) then
        lenwm = (2*me%ml + me%mu + 1)*me%n + 2
    else
        lenwm = me%n*me%n + 2
    end if
    lrw = 20 + 3*ng + max((mxordn + 1)*me%n, (mxords + 1)*me%n + lenwm) + 3*me%n
    liw = 20 + me%n
end subroutine lsoda_sizes

!-----------------------------------------------------------------------
!> The lengths of the work arrays (DLSODA's formulas).
subroutine lsoda_work_sizes(me, lrw, liw)
    class(lsoda_solver), intent(in) :: me  !! the solver
    integer, intent(out)            :: lrw !! the length of the real work array
    integer, intent(out)            :: liw !! the length of the integer work array
    call lsoda_sizes(me, 0, lrw, liw)
end subroutine lsoda_work_sizes

!-----------------------------------------------------------------------
!> DLSODA's conditional and optional inputs: IXPR, the maximum orders, the
!! band widths.
subroutine lsoda_set_inputs(me)
    class(lsoda_solver), intent(inout) :: me   !! the solver
    integer                            :: mxordn, mxords
    call lsoda_orders(me, mxordn, mxords)
    me%iwork(5) = merge(1, 0, me%ixpr)
    me%iwork(8) = mxordn
    me%iwork(9) = mxords
    if (me%banded) then
        me%iwork(1) = me%ml
        me%iwork(2) = me%mu
    end if
end subroutine lsoda_set_inputs

!-----------------------------------------------------------------------
!> Call DLSODA.
recursive subroutine lsoda_call_driver(me, tout, itask, y, t, rwork, iwork, istate)
    class(lsoda_solver), intent(inout) :: me   !! the solver
    real(wp), intent(in)               :: tout !! the next value of t at which a solution is wanted
                                               !!
    integer, intent(in) :: itask                       !! the task: 1 or 4, integrate to tout; 2 or 5,
                                                       !! take one step (4 and 5: not past tcrit)
    real(wp), intent(inout)              :: y(:)     !! the dependent variables
    real(wp), intent(inout)              :: t        !! the independent variable
    real(wp), allocatable, intent(inout) :: rwork(:) !! the real work space
    integer, allocatable, intent(inout)  :: iwork(:) !! the integer work space
    integer, intent(inout)               :: istate   !! the state of the integration , as in the
                                                     !! driver
    call dlsoda(me, me%neq(), y, t, tout, me%itol, me%rtol, me%atol, itask, istate, 1, &
                rwork, size(rwork), iwork, size(iwork), me%jt)
end subroutine lsoda_call_driver

!-----------------------------------------------------------------------
!> DLSODA's own outputs: the methods, and the last switch.
subroutine lsoda_add_stats(me, st)
    class(lsoda_solver), intent(in) :: me !! the solver
    type(ode_stats), intent(inout)  :: st !! the statistics, to which the family's own outputs are added
    st%method_used = me%iwork(19)
    st%next_method = me%iwork(20)
    st%t_switch = me%rwork(15)
end subroutine lsoda_add_stats

!*****************************************************************************
! lsodar_solver

!-----------------------------------------------------------------------
!> The root functions: g(t,y), with ng components. A change of these after
!! start applies from the next call.
subroutine set_roots(me, ng, g)
    class(lsodar_solver), intent(inout) :: me !! the solver
    integer, intent(in)                 :: ng !! the number of functions
    procedure(ode_roots), optional      :: g  !! the functions (needed if ng > 0)
    call root_set_init(me%r, ng, g)
    me%changed = .true.
end subroutine set_roots

!-----------------------------------------------------------------------
!> After a return with status ODE_ROOT: roots(i) is 1 if g_i has a root
!! there, else 0 (all 0 after any other return).
pure function roots(me) result(jroot)
    class(lsodar_solver), intent(in) :: me   !! the solver
    integer, allocatable             :: jroot(:)
    jroot = root_set_roots(me%r)
end function roots

!-----------------------------------------------------------------------
!> Store the root functions and their number, and clear the roots found.
subroutine root_set_init(r, ng, g)
    type(root_set), intent(inout)  :: r  !! the root functions
    integer, intent(in)            :: ng !! the number of functions
    procedure(ode_roots), optional :: g  !! the functions (needed if ng > 0)
    r%ng = max(ng, 0)
    r%g => null()
    if (present(g)) r%g => g
    if (allocated(r%jroot)) deallocate (r%jroot)
    allocate (r%jroot(r%ng), source=0)
end subroutine root_set_init

!-----------------------------------------------------------------------
!> The roots found on the last call (JROOT: 1 for each function with a root), or an empty array.
pure function root_set_roots(r) result(jroot)
    type(root_set), intent(in) :: r   !! the root functions
    integer, allocatable       :: jroot(:)
    if (allocated(r%jroot)) then
        jroot = r%jroot
    else
        allocate (jroot(0))
    end if
end function root_set_roots

!-----------------------------------------------------------------------
!> The lengths of the work arrays (DLSODAR's formulas, with the root functions).
subroutine lsodar_work_sizes(me, lrw, liw)
    class(lsodar_solver), intent(in) :: me  !! the solver
    integer, intent(out)             :: lrw !! the length of the real work array
    integer, intent(out)             :: liw !! the length of the integer work array
    call lsoda_sizes(me, me%r%ng, lrw, liw)
end subroutine lsodar_work_sizes

!-----------------------------------------------------------------------
!> Call DLSODAR.
recursive subroutine lsodar_call_driver(me, tout, itask, y, t, rwork, iwork, istate)
    class(lsodar_solver), intent(inout) :: me   !! the solver
    real(wp), intent(in)                :: tout !! the next value of t at which a solution is wanted
                                                !!
    integer, intent(in) :: itask                       !! the task: 1 or 4, integrate to tout; 2 or 5,
                                                       !! take one step (4 and 5: not past tcrit)
    real(wp), intent(inout)              :: y(:)     !! the dependent variables
    real(wp), intent(inout)              :: t        !! the independent variable
    real(wp), allocatable, intent(inout) :: rwork(:) !! the real work space
    integer, allocatable, intent(inout)  :: iwork(:) !! the integer work space
    integer, intent(inout)               :: istate   !! the state of the integration , as in the
                                                     !! driver
    integer, allocatable :: jroot(:)
    if (.not. allocated(me%r%jroot)) allocate (me%r%jroot(0))
    call move_alloc(me%r%jroot, jroot)
    jroot = 0   ! (the drivers set JROOT only at a root)
    call dlsodar(me, me%neq(), y, t, tout, me%itol, me%rtol, me%atol, itask, istate, 1, &
                 rwork, size(rwork), iwork, size(iwork), me%jt, me%r%ng, jroot)
    call move_alloc(jroot, me%r%jroot)
end subroutine lsodar_call_driver

!-----------------------------------------------------------------------
!> DLSODAR's own outputs: also the number of evaluations of g.
subroutine lsodar_add_stats(me, st)
    class(lsodar_solver), intent(in) :: me !! the solver
    type(ode_stats), intent(inout)   :: st !! the statistics, to which the family's own outputs are added
    call lsoda_add_stats(me, st)
    st%g_evaluations = me%iwork(10)
end subroutine lsodar_add_stats

!-----------------------------------------------------------------------
!> G for the core: the user's g, with the solver.
recursive subroutine lsodar_call_ode_g(me, neq, t, y, ng, gout)
    class(lsodar_solver), intent(inout) :: me      !! the solver
    integer                             :: neq(*)  !! the number of equations (not used: the solver has n)
    integer                             :: ng      !! the number of root functions
    real(wp)                            :: t       !! the independent variable
    real(wp)                            :: y(*)    !! the dependent variables (n)
    real(wp)                            :: gout(*) !! the values of the root functions (ng)
    call me%r%g(me, t, y(1:me%n), gout(1:ng))
end subroutine lsodar_call_ode_g

!*****************************************************************************
! lsodes_solver

!-----------------------------------------------------------------------
!> Set up the problem (DLSODES).
!!
!! The sparsity structure of df/dy is given by ia and ja (compressed
!! columns: the rows of the nonzeros of column j are ja(ia(j):ia(j+1)-1)),
!! or found from calls of jac or of f.
subroutine lsodes_initialize(me, n, f, jac, method, jacobian, sparsity, ia, ja, nnz, status)
    class(lsodes_solver), intent(inout)      :: me       !! the solver
    integer, intent(in)                      :: n        !! the number of equations
    procedure(ode_rhs)                       :: f        !! the derivatives
    procedure(ode_sparse_jacobian), optional :: jac      !! the columns of the Jacobian
    integer, intent(in), optional            :: method   !! ODE_BDF (default) or ODE_ADAMS
    integer, intent(in), optional            :: jacobian !! ODE_USER_JACOBIAN (default with jac),
                                                         !! ODE_INTERNAL_JACOBIAN (default
                                                         !! without), ODE_DIAGONAL_JACOBIAN, or
                                                         !! ODE_FUNCTIONAL_ITERATION
    integer, intent(in), optional :: sparsity         !! ODE_SPARSITY_GIVEN (default with ia
                                                      !! and ja), ..._FROM_JAC (default with
                                                      !! jac), or ..._FROM_F
    integer, intent(in), optional :: ia(:) !! (n+1) the start of each column in ja
    integer, intent(in), optional :: ja(:) !! the row indices of the nonzeros
    integer, intent(in), optional :: nnz   !! an estimate of the number of nonzeros
                                           !! (for the initial work space; it is
                                           !! enlarged if needed)
    integer, intent(out), optional :: status          !! ODE_SUCCESS, or the error code (as status())
    integer                        :: meth, miter, moss
    call me%setup_check()
    meth = ODE_BDF
    if (present(method)) meth = method
    miter = merge(ODE_USER_JACOBIAN, ODE_INTERNAL_JACOBIAN, present(jac))
    if (present(jacobian)) miter = jacobian
    if (present(ia) .and. present(ja)) then
        moss = ODE_SPARSITY_GIVEN
    else
        moss = merge(ODE_SPARSITY_FROM_JAC, ODE_SPARSITY_FROM_F, present(jac))
    end if
    if (present(sparsity)) moss = sparsity
    if (miter == 0 .or. miter == 3) moss = 0   ! (no structure needed)
    if (n < 1) then
        call me%set_error('initialize: n must be at least 1')
    else if (meth /= ODE_ADAMS .and. meth /= ODE_BDF) then
        call me%set_error('initialize: method must be ODE_ADAMS or ODE_BDF')
    else if (miter < 0 .or. miter > 3) then
        call me%set_error('initialize: illegal jacobian')
    else if (moss < 0 .or. moss > 2) then
        call me%set_error('initialize: illegal sparsity')
    else if ((miter == ODE_USER_JACOBIAN .or. moss == ODE_SPARSITY_FROM_JAC) .and. .not. present(jac)) then
        call me%set_error('initialize: jac is needed')
    else if ((miter == 1 .or. miter == 2) .and. moss == ODE_SPARSITY_GIVEN) then
        if (.not. (present(ia) .and. present(ja))) then
            call me%set_error('initialize: ia and ja are needed')
        else if (.not. valid_structure(n, ia, ja)) then
            call me%set_error('initialize: ia and ja are not a valid sparsity structure')
        end if
    end if
    if (present(status)) status = me%istat
    if (me%istat /= ODE_SUCCESS) return
    me%mf = 100*moss + 10*meth + miter
    me%sjac => null()
    if (present(jac)) me%sjac => jac
    if (allocated(me%ia)) deallocate (me%ia)
    if (allocated(me%ja)) deallocate (me%ja)
    me%nnz = 0
    if (moss == ODE_SPARSITY_GIVEN .and. (miter == 1 .or. miter == 2)) then
        me%ia = ia
        me%ja = ja(1:ia(n + 1) - 1)
        me%nnz = size(me%ja)
    end if
    if (present(nnz)) me%nnz = nnz
    me%seth = 0.0_wp
    call me%setup(n, f)
end subroutine lsodes_initialize

!-----------------------------------------------------------------------
!> Whether ia and ja describe a sparsity structure of an n by n matrix:
!! ia(1) = 1, ia nondecreasing, row indices in 1..n, no duplicates in a
!! column.
pure logical function valid_structure(n, ia, ja) result(ok)
    integer, intent(in) :: n     !! the order of the matrix
    integer, intent(in) :: ia(:) !! the start of each column in ja (n+1)
    integer, intent(in) :: ja(:) !! the row indices of the nonzeros
    integer             :: j, k
    logical             :: seen(n)
    ok = size(ia) == n + 1
    if (.not. ok) return
    ok = ia(1) == 1 .and. all(ia(2:) >= ia(:n)) .and. size(ja) >= ia(n + 1) - 1
    if (.not. ok) return
    do j = 1, n
        seen = .false.
        do k = ia(j), ia(j + 1) - 1
            if (ja(k) < 1 .or. ja(k) > n) then
                ok = .false.
                return
            end if
            if (seen(ja(k))) then
                ok = .false.
                return
            end if
            seen(ja(k)) = .true.
        end do
    end do
end function valid_structure

!-----------------------------------------------------------------------
!> SETH, the threshold for the Jacobian elements kept in the sparsity
!! structure found by DLSODES (ODE_SPARSITY_FROM_JAC or _FROM_F): elements
!! with |df_i/dy_j| <= seth are left out (default 0).
subroutine set_jacobian_threshold(me, seth)
    class(lsodes_solver), intent(inout) :: me   !! the solver
    real(wp), intent(in)                :: seth !! the threshold
    me%seth = seth
    me%changed = .true.
end subroutine set_jacobian_threshold

!-----------------------------------------------------------------------
!> The lengths of the work arrays. For MITER = 1 or 2 the real one is
!! DLSODES's formula with the estimated number of nonzeros, which is only
!! a lower bound: call_driver enlarges it if the driver needs more.
subroutine lsodes_work_sizes(me, lrw, liw)
    class(lsodes_solver), intent(in) :: me  !! the solver
    integer, intent(out)             :: lrw !! the length of the real work array
    integer, intent(out)             :: liw !! the length of the integer work array
    integer                          :: meth, miter, moss
    moss = me%mf/100
    meth = (me%mf - 100*moss)/10
    miter = mod(me%mf, 10)
    lrw = sparse_lrw(me%n, max_order(me, meth), miter, me%nnz)
    liw = 30
    if (moss == 0 .and. (miter == 1 .or. miter == 2)) liw = 31 + me%n + size(me%ja)
end subroutine lsodes_work_sizes

!-----------------------------------------------------------------------
!> DLSODES's conditional and optional inputs.
subroutine lsodes_set_inputs(me)
    class(lsodes_solver), intent(inout) :: me   !! the solver
    integer                             :: n
    n = me%n
    me%iwork(5) = me%max_order
    me%rwork(8) = me%seth
    if (allocated(me%ia)) then
        me%iwork(31:31 + n) = me%ia
        me%iwork(32 + n:31 + n + size(me%ja)) = me%ja
    end if
end subroutine lsodes_set_inputs

!-----------------------------------------------------------------------
!> Call DLSODES. If the real work space is too small for the sparse
!! matrix data (ISTATE = -3, with LENRW > LRW), it is enlarged and the call
!! is repeated (DLSODES has not started integrating then).
recursive subroutine lsodes_call_driver(me, tout, itask, y, t, rwork, iwork, istate)
    class(lsodes_solver), intent(inout) :: me   !! the solver
    real(wp), intent(in)                :: tout !! the next value of t at which a solution is wanted
                                                !!
    integer, intent(in) :: itask                       !! the task: 1 or 4, integrate to tout; 2 or 5,
                                                       !! take one step (4 and 5: not past tcrit)
    real(wp), intent(inout)              :: y(:)     !! the dependent variables
    real(wp), intent(inout)              :: t        !! the independent variable
    real(wp), allocatable, intent(inout) :: rwork(:) !! the real work space
    integer, allocatable, intent(inout)  :: iwork(:) !! the integer work space
    integer, intent(inout)               :: istate   !! the state of the integration , as in the
                                                     !! driver
    integer :: istate0, k
    istate0 = istate
    do k = 1, 30
        call me%clear_messages()   ! (only the messages of the last attempt are kept)
        call dlsodes(me, me%neq(), y, t, tout, me%itol, me%rtol, me%atol, itask, istate, 1, &
                     rwork, size(rwork), iwork, size(iwork), me%mf)
        if (.not. (istate == ODE_ILLEGAL_INPUT .and. iwork(17) > size(rwork))) exit
        call enlarge(rwork, iwork(17))
        istate = istate0
    end do
end subroutine lsodes_call_driver

!-----------------------------------------------------------------------
!> The sparsity structure of the iteration matrix (after the first step,
!! with a user or internal Jacobian): the rows of the nonzeros of column j
!! are jan(ian(j):ian(j+1)-1).
subroutine lsodes_sparsity(me, ian, jan)
    class(lsodes_solver), intent(in)  :: me     !! the solver
    integer, allocatable, intent(out) :: ian(:) !! the start of each column in jan (n+1)
    integer, allocatable, intent(out) :: jan(:) !! the row indices of the nonzeros
    integer                           :: miter
    miter = mod(me%mf, 10)
    if (.not. allocated(me%iwork) .or. miter == 0 .or. miter == 3) then
        allocate (ian(0), jan(0))
        return
    end if
    call sparse_structure(me, ian, jan)
end subroutine lsodes_sparsity

!-----------------------------------------------------------------------
!> DLSODES's own outputs.
subroutine lsodes_add_stats(me, st)
    class(lsodes_solver), intent(in) :: me !! the solver
    type(ode_stats), intent(inout)   :: st !! the statistics, to which the family's own outputs are added
    call sparse_stats(me%iwork, st)
end subroutine lsodes_add_stats

!-----------------------------------------------------------------------
!> The outputs of the sparse solvers (DLSODES, DLSODIS).
pure subroutine sparse_stats(iwork, st)
    integer, intent(in)            :: iwork(:) !! the integer work space of the driver
    type(ode_stats), intent(inout) :: st       !! the statistics, to which the outputs are added
    st%nonzeros = iwork(19)
    st%column_groups = iwork(20)
    st%lu_decompositions = iwork(21)
    st%nonzeros_l = iwork(25)
    st%nonzeros_u = iwork(26)
end subroutine sparse_stats

!-----------------------------------------------------------------------
!> The sparsity structure of the iteration matrix used by a sparse solver
!! (IAN, JAN, in its integer work space): the rows of the nonzeros of
!! column j are jan(ian(j):ian(j+1)-1). Empty before the structure is
!! determined.
subroutine sparse_structure(me, ian, jan)
    class(ode_solver), intent(in)     :: me     !! the solver
    integer, allocatable, intent(out) :: ian(:) !! the start of each column in jan (n+1)
    integer, allocatable, intent(out) :: jan(:) !! the row indices of the nonzeros
    if (.not. allocated(me%dlss%iwk)) then
        allocate (ian(0), jan(0))
        return
    end if
    associate (iwork => me%iwork, iwk => me%dlss%iwk)
        if (iwork(23) < 1 .or. iwork(24) < 1 .or. iwork(19) < 1) then
            allocate (ian(0), jan(0))
        else
            ian = iwk(iwork(23):iwork(23) + me%n)
            jan = iwk(iwork(24):iwork(24) + iwork(19) - 1)
        end if
    end associate
end subroutine sparse_structure

!-----------------------------------------------------------------------
!> The RWORK length estimate of the sparse solvers (DLSODES, DLSODIS):
!! their formula, with the estimated number of nonzeros (doubled, for the
!! fill-in).
pure integer function sparse_lrw(n, maxord, miter, nnz) result(lrw)
    integer, intent(in) :: n      !! the number of equations
    integer, intent(in) :: maxord !! the maximum order
    integer, intent(in) :: miter  !! the iteration method
    integer, intent(in) :: nnz    !! the estimated number of nonzeros (0: a guess)
    integer             :: lwm, nz
    nz = nnz
    if (nz <= 0) nz = min(n, 10)*n   ! (a guess)
    nz = 2*nz
    select case (miter)
    case (1)
        lwm = 2*nz + 2*n + (nz + 9*n)/lenrat
    case (2)
        lwm = 2*nz + 2*n + (nz + 10*n)/lenrat
    case (3)
        lwm = n + 2
    case default
        lwm = 0
    end select
    lrw = 20 + (maxord + 1)*n + 3*n + lwm
end function sparse_lrw

!-----------------------------------------------------------------------
!> Enlarge the real work space of a sparse solver (after it stopped with
!! ISTATE = -3 and LENRW = iwork(17) > LRW).
pure subroutine enlarge(rwork, lenrw)
    real(wp), allocatable, intent(inout) :: rwork(:) !! the real work space
    integer, intent(in)                  :: lenrw    !! the length needed
    real(wp), allocatable                :: rw(:)
    allocate (rw(max(lenrw, size(rwork) + size(rwork)/2)), source=0.0_wp)
    rw(1:size(rwork)) = rwork
    call move_alloc(rw, rwork)
end subroutine enlarge

!-----------------------------------------------------------------------
!> JAC for the core: the user's jac, with the solver.
recursive subroutine lsodes_call_lsodes_jac(me, neq, t, y, j, ian, jan, pdj)
    class(lsodes_solver), intent(inout) :: me     !! the solver
    integer                             :: neq(*) !! the number of equations (not used: the solver has n)
    integer                             :: j      !! the column of the Jacobian to compute
    integer                             :: ian(*) !! the sparsity structure of the iteration matrix: column
                                                  !! starts (not used here)
    integer :: jan(*)                           !! the sparsity structure of the iteration matrix: row indices
                                                !! (not used here)
    real(wp) :: t      !! the independent variable
    real(wp) :: y(*)   !! the dependent variables (n)
    real(wp) :: pdj(*) !! column j of the Jacobian (zero on entry)
    call me%sjac(me, t, y(1:me%n), j, pdj(1:me%n))
end subroutine lsodes_call_lsodes_jac

!*****************************************************************************
! implicit_solver

!-----------------------------------------------------------------------
!> Common part of initialize: the problem, and the default settings.
subroutine implicit_setup(me, n, res)
    class(implicit_solver), intent(inout) :: me  !! the solver
    integer, intent(in)                   :: n   !! the number of equations
    procedure(ode_residual)               :: res !! the residual
    call me%reset_settings(n)
    me%res => res
    if (allocated(me%ydoti)) deallocate (me%ydoti)
    allocate (me%ydoti(n), source=0.0_wp)
    me%ydot_given = .false.
    me%initialized = .true.
end subroutine implicit_setup

!-----------------------------------------------------------------------
!> Give dy/dt at the start (after start, before the first integrate or
!! step). Otherwise it is computed, by solving A s = g(t0,y0), which needs
!! A(t0,y0) to be nonsingular.
subroutine set_initial_derivative(me, ydot0, status)
    class(implicit_solver), intent(inout) :: me       !! the solver
    real(wp), intent(in)                  :: ydot0(:) !! dy/dt at the start
    integer, intent(out), optional        :: status   !! ODE_SUCCESS, or the error code (as status())
    me%istat = ODE_SUCCESS
    me%msg = ''
    if (.not. me%started .or. me%istate /= 1) then
        call me%set_error('set_initial_derivative: only after start, before the integration')
    else if (size(ydot0) /= me%n) then
        call me%set_error('set_initial_derivative: size(ydot0) must be the number of equations')
    else
        me%ydoti = ydot0
        me%ydot_given = .true.
    end if
    if (present(status)) status = me%istat
end subroutine set_initial_derivative

!-----------------------------------------------------------------------
!> Before a call of the driver: the ISTATE of the first call (1 with dy/dt
!! given, else 0), and YDOTI moved out of the object.
subroutine begin_call(me, istate, ydoti)
    class(implicit_solver), intent(inout) :: me       !! the solver
    integer, intent(inout)                :: istate   !! the state of the integration
    real(wp), allocatable, intent(out)    :: ydoti(:) !! the initial dy/dt , moved out of the object
    if (istate == 1 .and. .not. me%ydot_given) istate = 0
    call move_alloc(me%ydoti, ydoti)
end subroutine begin_call

!-----------------------------------------------------------------------
!> A return with ISTATE = 3 means that res set ires = 2.
pure integer function implicit_interrupt_status(me)
    class(implicit_solver), intent(in) :: me   !! the solver
    implicit_interrupt_status = ODE_RES_STOP
end function implicit_interrupt_status

!-----------------------------------------------------------------------
!> RES for the core: the user's res, with the solver.
recursive subroutine implicit_call_ode_res(me, neq, t, y, s, r, ires)
    class(implicit_solver), intent(inout) :: me     !! the solver
    integer                               :: neq(*) !! the number of equations (not used: the solver has n)
    integer                               :: ires   !! the residual flag (see ode_residual)
    real(wp)                              :: t      !! the independent variable
    real(wp)                              :: y(*)   !! the dependent variables (n)
    real(wp)                              :: s(*)   !! the derivatives dy/dt (the current estimate)
    real(wp)                              :: r(*)   !! the residual r = g(t,y) - A(t,y)*s (n)
    call me%res(me, t, y(1:me%n), s(1:me%n), r(1:me%n), ires)
end subroutine implicit_call_ode_res

!-----------------------------------------------------------------------
!> The maximum order (as the drivers set it).
pure integer function max_order(me, meth)
    class(ode_solver), intent(in) :: me   !! the solver
    integer, intent(in)           :: meth !! the method: 1 Adams, 2 BDF
    integer, parameter            :: mord(2) = [12, 5]
    max_order = mord(meth)
    if (me%max_order > 0) max_order = min(me%max_order, max_order)
end function max_order

!*****************************************************************************
! lsodi_solver

!-----------------------------------------------------------------------
!> Set up the problem (DLSODI): A(t,y) dy/dt = g(t,y), given the residual
!! r = g - A*s, A (added by adda), and optionally dr/dy (jac). The matrices
!! are banded if ml and mu are given.
subroutine lsodi_initialize(me, n, res, adda, jac, method, jacobian, ml, mu, status)
    class(lsodi_solver), intent(inout)         :: me       !! the solver
    integer, intent(in)                        :: n        !! the number of equations
    procedure(ode_residual)                    :: res      !! the residual
    procedure(ode_add_a)                       :: adda     !! adds A
    procedure(ode_residual_jacobian), optional :: jac      !! dr/dy
    integer, intent(in), optional              :: method   !! ODE_BDF (default) or ODE_ADAMS
    integer, intent(in), optional              :: jacobian !! ODE_USER_JACOBIAN (default with jac)
                                                           !! or ODE_INTERNAL_JACOBIAN
    integer, intent(in), optional  :: ml, mu !! the band widths (banded matrices)
    integer, intent(out), optional :: status !! ODE_SUCCESS, or the error code (as status())
    integer                        :: meth, miter
    call me%setup_check()
    meth = ODE_BDF
    if (present(method)) meth = method
    miter = merge(ODE_USER_JACOBIAN, ODE_INTERNAL_JACOBIAN, present(jac))
    if (present(jacobian)) miter = jacobian
    if (n < 1) then
        call me%set_error('initialize: n must be at least 1')
    else if (meth /= ODE_ADAMS .and. meth /= ODE_BDF) then
        call me%set_error('initialize: method must be ODE_ADAMS or ODE_BDF')
    else if (miter /= ODE_USER_JACOBIAN .and. miter /= ODE_INTERNAL_JACOBIAN) then
        call me%set_error('initialize: jacobian must be ODE_USER_JACOBIAN or ODE_INTERNAL_JACOBIAN')
    else if (miter == ODE_USER_JACOBIAN .and. .not. present(jac)) then
        call me%set_error('initialize: jac is needed')
    else if (present(ml) .neqv. present(mu)) then
        call me%set_error('initialize: give both ml and mu, or neither')
    end if
    if (present(status)) status = me%istat
    if (me%istat /= ODE_SUCCESS) return
    me%banded = present(ml)
    if (me%banded) miter = miter + 3
    me%mf = 10*meth + miter
    me%adda => adda
    me%jac => null()
    if (present(jac)) me%jac => jac
    me%ml = 0
    me%mu = 0
    if (present(ml)) me%ml = ml
    if (present(mu)) me%mu = mu
    call me%implicit_setup(n, res)
end subroutine lsodi_initialize

!-----------------------------------------------------------------------
!> The lengths of the work arrays (as DLSODI computes them).
subroutine lsodi_work_sizes(me, lrw, liw)
    class(lsodi_solver), intent(in) :: me  !! the solver
    integer, intent(out)            :: lrw !! the length of the real work array
    integer, intent(out)            :: liw !! the length of the integer work array
    integer                         :: lenwm
    if (me%banded) then
        lenwm = (2*me%ml + me%mu + 1)*me%n + 2
    else
        lenwm = me%n*me%n + 2
    end if
    lrw = 20 + (max_order(me, me%mf/10) + 1)*me%n + lenwm + 3*me%n
    liw = 20 + me%n
end subroutine lsodi_work_sizes

!-----------------------------------------------------------------------
!> DLSODI's conditional and optional inputs.
subroutine lsodi_set_inputs(me)
    class(lsodi_solver), intent(inout) :: me   !! the solver
    me%iwork(5) = me%max_order
    if (me%banded) then
        me%iwork(1) = me%ml
        me%iwork(2) = me%mu
    end if
end subroutine lsodi_set_inputs

!-----------------------------------------------------------------------
!> Call DLSODI.
recursive subroutine lsodi_call_driver(me, tout, itask, y, t, rwork, iwork, istate)
    class(lsodi_solver), intent(inout) :: me   !! the solver
    real(wp), intent(in)               :: tout !! the next value of t at which a solution is wanted
                                               !!
    integer, intent(in) :: itask                       !! the task: 1 or 4, integrate to tout; 2 or 5,
                                                       !! take one step (4 and 5: not past tcrit)
    real(wp), intent(inout)              :: y(:)     !! the dependent variables
    real(wp), intent(inout)              :: t        !! the independent variable
    real(wp), allocatable, intent(inout) :: rwork(:) !! the real work space
    integer, allocatable, intent(inout)  :: iwork(:) !! the integer work space
    integer, intent(inout)               :: istate   !! the state of the integration , as in the
                                                     !! driver
    real(wp), allocatable :: ydoti(:)
    call me%begin_call(istate, ydoti)
    call dlsodi(me, me%neq(), y, ydoti, t, tout, me%itol, me%rtol, &
                me%atol, itask, istate, 1, rwork, size(rwork), iwork, size(iwork), me%mf)
    call move_alloc(ydoti, me%ydoti)
end subroutine lsodi_call_driver

!-----------------------------------------------------------------------
!> ADDA for the core: the user's adda, with the solver.
recursive subroutine lsodi_call_lsodi_adda(me, neq, t, y, ml, mu, p, nrowp)
    class(lsodi_solver), intent(inout) :: me          !! the solver
    integer                            :: neq(*)      !! the number of equations (not used: the solver has n)
    integer                            :: ml, mu      !! the band widths (banded matrices only)
    integer                            :: nrowp       !! the leading dimension of p
    real(wp)                           :: t           !! the independent variable
    real(wp)                           :: y(*)        !! the dependent variables (n)
    real(wp)                           :: p(nrowp, *) !! the matrix to which A is added (nrowp by n)
    if (me%banded) then
        call me%adda(me, t, y(1:me%n), ml, mu, p(1:ml + mu + 1, 1:me%n))
    else
        call me%adda(me, t, y(1:me%n), ml, mu, p(1:me%n, 1:me%n))
    end if
end subroutine lsodi_call_lsodi_adda

!-----------------------------------------------------------------------
!> JAC for the core: the user's jac, with the solver.
recursive subroutine lsodi_call_lsodi_jac(me, neq, t, y, s, ml, mu, p, nrowp)
    class(lsodi_solver), intent(inout) :: me          !! the solver
    integer                            :: neq(*)      !! the number of equations (not used: the solver has n)
    integer                            :: ml, mu      !! the band widths (banded matrices only)
    integer                            :: nrowp       !! the leading dimension of p
    real(wp)                           :: t           !! the independent variable
    real(wp)                           :: y(*)        !! the dependent variables (n)
    real(wp)                           :: s(*)        !! the derivatives dy/dt (the current estimate)
    real(wp)                           :: p(nrowp, *) !! dr/dy (nrowp by n)
    if (me%banded) then
        call me%jac(me, t, y(1:me%n), s(1:me%n), ml, mu, p(1:ml + mu + 1, 1:me%n))
    else
        call me%jac(me, t, y(1:me%n), s(1:me%n), ml, mu, p(1:me%n, 1:me%n))
    end if
end subroutine lsodi_call_lsodi_jac

!*****************************************************************************
! lsoibt_solver

!-----------------------------------------------------------------------
!> Set up the problem (DLSOIBT): A(t,y) dy/dt = g(t,y) with nb blocks of
!! mb equations (n = mb*nb), and A and dr/dy block tridiagonal.
subroutine lsoibt_initialize(me, mb, nb, res, adda, jac, method, jacobian, status)
    class(lsoibt_solver), intent(inout)     :: me       !! the solver
    integer, intent(in)                     :: mb       !! the block size (at least 1)
    integer, intent(in)                     :: nb       !! the number of blocks (at least 4)
    procedure(ode_residual)                 :: res      !! the residual
    procedure(ode_block_add_a)              :: adda     !! adds A
    procedure(ode_block_jacobian), optional :: jac      !! dr/dy
    integer, intent(in), optional           :: method   !! ODE_BDF (default) or ODE_ADAMS
    integer, intent(in), optional           :: jacobian !! ODE_USER_JACOBIAN (default with jac)
                                                        !! or ODE_INTERNAL_JACOBIAN
    integer, intent(out), optional :: status         !! ODE_SUCCESS, or the error code (as status())
    integer                        :: meth, miter
    call me%setup_check()
    meth = ODE_BDF
    if (present(method)) meth = method
    miter = merge(ODE_USER_JACOBIAN, ODE_INTERNAL_JACOBIAN, present(jac))
    if (present(jacobian)) miter = jacobian
    if (mb < 1 .or. nb < 4) then
        call me%set_error('initialize: mb must be at least 1, and nb at least 4')
    else if (meth /= ODE_ADAMS .and. meth /= ODE_BDF) then
        call me%set_error('initialize: method must be ODE_ADAMS or ODE_BDF')
    else if (miter /= ODE_USER_JACOBIAN .and. miter /= ODE_INTERNAL_JACOBIAN) then
        call me%set_error('initialize: jacobian must be ODE_USER_JACOBIAN or ODE_INTERNAL_JACOBIAN')
    else if (miter == ODE_USER_JACOBIAN .and. .not. present(jac)) then
        call me%set_error('initialize: jac is needed')
    end if
    if (present(status)) status = me%istat
    if (me%istat /= ODE_SUCCESS) return
    me%mf = 10*meth + miter
    me%adda => adda
    me%jac => null()
    if (present(jac)) me%jac => jac
    me%mb = mb
    me%nb = nb
    call me%implicit_setup(mb*nb, res)
end subroutine lsoibt_initialize

!-----------------------------------------------------------------------
!> The lengths of the work arrays (as DLSOIBT computes them).
subroutine lsoibt_work_sizes(me, lrw, liw)
    class(lsoibt_solver), intent(in) :: me  !! the solver
    integer, intent(out)             :: lrw !! the length of the real work array
    integer, intent(out)             :: liw !! the length of the integer work array
    lrw = 20 + (max_order(me, me%mf/10) + 1)*me%n + 3*me%mb*me%mb*me%nb + 2 + 3*me%n
    liw = 20 + me%n
end subroutine lsoibt_work_sizes

!-----------------------------------------------------------------------
!> DLSOIBT's conditional and optional inputs.
subroutine lsoibt_set_inputs(me)
    class(lsoibt_solver), intent(inout) :: me   !! the solver
    me%iwork(1) = me%mb
    me%iwork(2) = me%nb
    me%iwork(5) = me%max_order
end subroutine lsoibt_set_inputs

!-----------------------------------------------------------------------
!> Call DLSOIBT.
recursive subroutine lsoibt_call_driver(me, tout, itask, y, t, rwork, iwork, istate)
    class(lsoibt_solver), intent(inout) :: me   !! the solver
    real(wp), intent(in)                :: tout !! the next value of t at which a solution is wanted
                                                !!
    integer, intent(in) :: itask                       !! the task: 1 or 4, integrate to tout; 2 or 5,
                                                       !! take one step (4 and 5: not past tcrit)
    real(wp), intent(inout)              :: y(:)     !! the dependent variables
    real(wp), intent(inout)              :: t        !! the independent variable
    real(wp), allocatable, intent(inout) :: rwork(:) !! the real work space
    integer, allocatable, intent(inout)  :: iwork(:) !! the integer work space
    integer, intent(inout)               :: istate   !! the state of the integration , as in the
                                                     !! driver
    real(wp), allocatable :: ydoti(:)
    call me%begin_call(istate, ydoti)
    call dlsoibt(me, me%neq(), y, ydoti, t, tout, me%itol, me%rtol, &
                 me%atol, itask, istate, 1, rwork, size(rwork), iwork, size(iwork), me%mf)
    call move_alloc(ydoti, me%ydoti)
end subroutine lsoibt_call_driver

!-----------------------------------------------------------------------
!> ADDA for the core: the user's adda, with the solver.
recursive subroutine lsoibt_call_lsoibt_adda(me, neq, t, y, mb, nb, pa, pb, pc)
    class(lsoibt_solver), intent(inout) :: me     !! the solver
    integer                             :: neq(*) !! the number of equations (not used: the solver has n)
    integer                             :: mb     !! the block size
    integer                             :: nb     !! the number of blocks
    real(wp)                            :: t      !! the independent variable
    real(wp)                            :: y(*)   !! the dependent variables (n)
    real(wp)                            :: pa(*)  !! the diagonal blocks (mb by mb by nb)
    real(wp)                            :: pb(*)  !! the superdiagonal blocks (mb by mb by nb)
    real(wp)                            :: pc(*)  !! the subdiagonal blocks (mb by mb by nb)
    call blocks(pa, pb, pc)
contains
    subroutine blocks(pa3, pb3, pc3)
        !! Pass P to the user's adda as rank-3 arrays of blocks (mb by mb by nb).
        real(wp) :: pa3(mb, mb, nb) !! the diagonal blocks (mb by mb by nb)
        real(wp) :: pb3(mb, mb, nb) !! the superdiagonal blocks (mb by mb by nb)
        real(wp) :: pc3(mb, mb, nb) !! the subdiagonal blocks (mb by mb by nb)
        call me%adda(me, t, y(1:me%n), mb, nb, pa3, pb3, pc3)
    end subroutine blocks
end subroutine lsoibt_call_lsoibt_adda

!-----------------------------------------------------------------------
!> JAC for the core: the user's jac, with the solver.
recursive subroutine lsoibt_call_lsoibt_jac(me, neq, t, y, s, mb, nb, pa, pb, pc)
    class(lsoibt_solver), intent(inout) :: me     !! the solver
    integer                             :: neq(*) !! the number of equations (not used: the solver has n)
    integer                             :: mb     !! the block size
    integer                             :: nb     !! the number of blocks
    real(wp)                            :: t      !! the independent variable
    real(wp)                            :: y(*)   !! the dependent variables (n)
    real(wp)                            :: s(*)   !! the derivatives dy/dt (the current estimate)
    real(wp)                            :: pa(*)  !! the diagonal blocks of dr/dy (mb by mb by nb)
    real(wp)                            :: pb(*)  !! the superdiagonal blocks of dr/dy (mb by mb by nb)
    real(wp)                            :: pc(*)  !! the subdiagonal blocks of dr/dy (mb by mb by nb)
    call blocks(pa, pb, pc)
contains
    subroutine blocks(pa3, pb3, pc3)
        !! Pass dr/dy to the user's jac as rank-3 arrays of blocks (mb by mb by nb).
        real(wp) :: pa3(mb, mb, nb) !! the diagonal blocks of dr/dy (mb by mb by nb)
        real(wp) :: pb3(mb, mb, nb) !! the superdiagonal blocks of dr/dy (mb by mb by nb)
        real(wp) :: pc3(mb, mb, nb) !! the subdiagonal blocks of dr/dy (mb by mb by nb)
        call me%jac(me, t, y(1:me%n), s(1:me%n), mb, nb, pa3, pb3, pc3)
    end subroutine blocks
end subroutine lsoibt_call_lsoibt_jac

!*****************************************************************************
! lsodis_solver

!-----------------------------------------------------------------------
!> Set up the problem (DLSODIS): A(t,y) dy/dt = g(t,y) with sparse
!! matrices.
!!
!! The structure of A is given by ia and ja, or found from calls of adda;
!! that of dr/dy is given by ic and jc (which needs ia and ja too), or found
!! from calls of jac or of res (sparsity). Both are in compressed columns:
!! the rows of the nonzeros of column j are ja(ia(j):ia(j+1)-1).
subroutine lsodis_initialize(me, n, res, adda, jac, method, jacobian, sparsity, ia, ja, ic, jc, nnz, status)
    class(lsodis_solver), intent(inout)               :: me       !! the solver
    integer, intent(in)                               :: n        !! the number of equations
    procedure(ode_residual)                           :: res      !! the residual
    procedure(ode_sparse_add_a)                       :: adda     !! adds the columns of A
    procedure(ode_sparse_residual_jacobian), optional :: jac      !! the columns of dr/dy
    integer, intent(in), optional                     :: method   !! ODE_BDF (default) or ODE_ADAMS
    integer, intent(in), optional                     :: jacobian !! ODE_USER_JACOBIAN (default with
                                                                  !! jac) or ODE_INTERNAL_JACOBIAN
    integer, intent(in), optional :: sparsity                  !! of dr/dy: ODE_SPARSITY_GIVEN
                                                               !! (default with ic and jc),
                                                               !! ..._FROM_JAC (default with jac),
                                                               !! or ..._FROM_RES
    integer, intent(in), optional :: ia(:), ja(:) !! the structure of A
    integer, intent(in), optional :: ic(:), jc(:) !! the structure of dr/dy
    integer, intent(in), optional :: nnz          !! an estimate of the number of
                                                  !! nonzeros of A - c dr/dy (for the
                                                  !! initial work space; it is
                                                  !! enlarged if needed)
    integer, intent(out), optional :: status                   !! ODE_SUCCESS, or the error code (as status())
    integer                        :: meth, miter, src, moss
    logical                        :: a_given
    call me%setup_check()
    meth = ODE_BDF
    if (present(method)) meth = method
    miter = merge(ODE_USER_JACOBIAN, ODE_INTERNAL_JACOBIAN, present(jac))
    if (present(jacobian)) miter = jacobian
    a_given = present(ia) .and. present(ja)
    if (present(ic) .and. present(jc)) then
        src = ODE_SPARSITY_GIVEN
    else
        src = merge(ODE_SPARSITY_FROM_JAC, ODE_SPARSITY_FROM_RES, present(jac))
    end if
    if (present(sparsity)) src = sparsity
    if (n < 1) then
        call me%set_error('initialize: n must be at least 1')
    else if (meth /= ODE_ADAMS .and. meth /= ODE_BDF) then
        call me%set_error('initialize: method must be ODE_ADAMS or ODE_BDF')
    else if (miter /= ODE_USER_JACOBIAN .and. miter /= ODE_INTERNAL_JACOBIAN) then
        call me%set_error('initialize: jacobian must be ODE_USER_JACOBIAN or ODE_INTERNAL_JACOBIAN')
    else if (src < 0 .or. src > 2) then
        call me%set_error('initialize: illegal sparsity')
    else if ((miter == ODE_USER_JACOBIAN .or. src == ODE_SPARSITY_FROM_JAC) .and. .not. present(jac)) then
        call me%set_error('initialize: jac is needed')
    else if (src == ODE_SPARSITY_GIVEN .and. .not. (a_given .and. present(ic) .and. present(jc))) then
        call me%set_error('initialize: ia, ja, ic and jc are needed')
    else if (a_given) then
        if (.not. valid_structure(n, ia, ja)) &
            call me%set_error('initialize: ia and ja are not a valid sparsity structure')
    end if
    if (me%istat == ODE_SUCCESS .and. src == ODE_SPARSITY_GIVEN) then
        if (.not. valid_structure(n, ic, jc)) &
            call me%set_error('initialize: ic and jc are not a valid sparsity structure')
    end if
    if (present(status)) status = me%istat
    if (me%istat /= ODE_SUCCESS) return
    select case (src)
    case (ODE_SPARSITY_GIVEN)
        moss = 0
    case (ODE_SPARSITY_FROM_JAC)
        moss = merge(3, 1, a_given)
    case default
        moss = merge(4, 2, a_given)
    end select
    me%mf = 100*moss + 10*meth + miter
    me%adda => adda
    me%jac => null()
    if (present(jac)) me%jac => jac
    if (allocated(me%ia)) deallocate (me%ia)
    if (allocated(me%ja)) deallocate (me%ja)
    if (allocated(me%ic)) deallocate (me%ic)
    if (allocated(me%jc)) deallocate (me%jc)
    me%nnz = 0
    if (a_given) then
        me%ia = ia
        me%ja = ja(1:ia(n + 1) - 1)
        me%nnz = size(me%ja)
    end if
    if (src == ODE_SPARSITY_GIVEN) then
        me%ic = ic
        me%jc = jc(1:ic(n + 1) - 1)
        me%nnz = me%nnz + size(me%jc)
    end if
    if (present(nnz)) me%nnz = nnz
    call me%implicit_setup(n, res)
end subroutine lsodis_initialize

!-----------------------------------------------------------------------
!> The lengths of the work arrays. The real one is DLSODIS's formula with
!! the estimated number of nonzeros, which is only a lower bound:
!! call_driver enlarges it if the driver needs more.
subroutine lsodis_work_sizes(me, lrw, liw)
    class(lsodis_solver), intent(in) :: me  !! the solver
    integer, intent(out)             :: lrw !! the length of the real work array
    integer, intent(out)             :: liw !! the length of the integer work array
    integer                          :: moss, meth
    moss = me%mf/100
    meth = (me%mf - 100*moss)/10
    lrw = sparse_lrw(me%n, max_order(me, meth), mod(me%mf, 10), me%nnz)
    liw = 30
    if (allocated(me%ja)) liw = 31 + me%n + size(me%ja)
    if (allocated(me%jc)) liw = liw + 1 + me%n + size(me%jc)
end subroutine lsodis_work_sizes

!-----------------------------------------------------------------------
!> DLSODIS's conditional and optional inputs.
subroutine lsodis_set_inputs(me)
    class(lsodis_solver), intent(inout) :: me   !! the solver
    integer                             :: n, lc
    n = me%n
    me%iwork(5) = me%max_order
    if (allocated(me%ia)) then
        me%iwork(31:31 + n) = me%ia
        me%iwork(32 + n:31 + n + size(me%ja)) = me%ja
        if (allocated(me%ic)) then
            lc = 31 + n + size(me%ja)
            me%iwork(lc + 1:lc + n + 1) = me%ic
            me%iwork(lc + n + 2:lc + n + 1 + size(me%jc)) = me%jc
        end if
    end if
end subroutine lsodis_set_inputs

!-----------------------------------------------------------------------
!> Call DLSODIS. If the real work space is too small for the sparse matrix
!! data (ISTATE = -3, with LENRW > LRW), it is enlarged and the call is
!! repeated (DLSODIS has not started integrating then).
recursive subroutine lsodis_call_driver(me, tout, itask, y, t, rwork, iwork, istate)
    class(lsodis_solver), intent(inout) :: me   !! the solver
    real(wp), intent(in)                :: tout !! the next value of t at which a solution is wanted
                                                !!
    integer, intent(in) :: itask                       !! the task: 1 or 4, integrate to tout; 2 or 5,
                                                       !! take one step (4 and 5: not past tcrit)
    real(wp), intent(inout)              :: y(:)     !! the dependent variables
    real(wp), intent(inout)              :: t        !! the independent variable
    real(wp), allocatable, intent(inout) :: rwork(:) !! the real work space
    integer, allocatable, intent(inout)  :: iwork(:) !! the integer work space
    integer, intent(inout)               :: istate   !! the state of the integration , as in the
                                                     !! driver
    real(wp), allocatable :: ydoti(:)
    integer               :: istate0, k
    call me%begin_call(istate, ydoti)
    istate0 = istate
    do k = 1, 30
        call me%clear_messages()   ! (only the messages of the last attempt are kept)
        call dlsodis(me, me%neq(), y, ydoti, t, tout, me%itol, &
                     me%rtol, me%atol, itask, istate, 1, rwork, size(rwork), iwork, size(iwork), me%mf)
        if (.not. (istate == ODE_ILLEGAL_INPUT .and. iwork(17) > size(rwork))) exit
        call enlarge(rwork, iwork(17))
        istate = istate0
    end do
    call move_alloc(ydoti, me%ydoti)
end subroutine lsodis_call_driver

!-----------------------------------------------------------------------
!> The sparsity structure of the iteration matrix (after the first step):
!! the rows of the nonzeros of column j are jan(ian(j):ian(j+1)-1).
subroutine lsodis_sparsity(me, ian, jan)
    class(lsodis_solver), intent(in)  :: me     !! the solver
    integer, allocatable, intent(out) :: ian(:) !! the start of each column in jan (n+1)
    integer, allocatable, intent(out) :: jan(:) !! the row indices of the nonzeros
    if (.not. allocated(me%iwork)) then
        allocate (ian(0), jan(0))
        return
    end if
    call sparse_structure(me, ian, jan)
end subroutine lsodis_sparsity

!-----------------------------------------------------------------------
!> DLSODIS's own outputs.
subroutine lsodis_add_stats(me, st)
    class(lsodis_solver), intent(in) :: me !! the solver
    type(ode_stats), intent(inout)   :: st !! the statistics, to which the family's own outputs are added
    call sparse_stats(me%iwork, st)
end subroutine lsodis_add_stats

!-----------------------------------------------------------------------
!> ADDA for the core: the user's adda, with the solver.
recursive subroutine lsodis_call_lsodis_adda(me, neq, t, y, j, ia, ja, p)
    class(lsodis_solver), intent(inout) :: me     !! the solver
    integer                             :: neq(*) !! the number of equations (not used: the solver has n)
    integer                             :: j      !! the column of A to add
    integer                             :: ia(*)  !! the sparsity structure of A: column starts (not used here)
    integer                             :: ja(*)  !! the sparsity structure of A: row indices (not used here)
    real(wp)                            :: t      !! the independent variable
    real(wp)                            :: y(*)   !! the dependent variables (n)
    real(wp)                            :: p(*)   !! the column to which column j of A is added
    call me%adda(me, t, y(1:me%n), j, p(1:me%n))
end subroutine lsodis_call_lsodis_adda

!-----------------------------------------------------------------------
!> JAC for the core: the user's jac, with the solver.
recursive subroutine lsodis_call_lsodis_jac(me, neq, t, y, s, j, ia, ja, pdj)
    class(lsodis_solver), intent(inout) :: me     !! the solver
    integer                             :: neq(*) !! the number of equations (not used: the solver has n)
    integer                             :: j      !! the column of dr/dy to compute
    integer                             :: ia(*)  !! the sparsity structure: column starts (not used here)
    integer                             :: ja(*)  !! the sparsity structure: row indices (not used here)
    real(wp)                            :: t      !! the independent variable
    real(wp)                            :: y(*)   !! the dependent variables (n)
    real(wp)                            :: s(*)   !! the derivatives dy/dt (the current estimate)
    real(wp)                            :: pdj(*) !! column j of dr/dy (zero on entry)
    call me%jac(me, t, y(1:me%n), s(1:me%n), j, pdj(1:me%n))
end subroutine lsodis_call_lsodis_jac

!*****************************************************************************
! lsodpk_solver

!-----------------------------------------------------------------------
!> Set up the problem (DLSODPK).
subroutine lsodpk_initialize(me, n, f, psetup, psol, method, krylov, preconditioning, lwp, liwp, status)
    class(lsodpk_solver), intent(inout)           :: me     !! the solver
    integer, intent(in)                           :: n      !! the number of equations
    procedure(ode_rhs)                            :: f      !! the derivatives
    procedure(ode_preconditioner_setup), optional :: psetup !! computes the preconditioner data
                                                            !! (if there is any)
    procedure(ode_preconditioner_solve), optional :: psol   !! solves with the preconditioners
    integer, intent(in), optional                 :: method !! ODE_BDF (default) or ODE_ADAMS
    integer, intent(in), optional                 :: krylov !! ODE_SPIGMR (default), ODE_SPIOM,
                                                            !! ODE_PCG, ODE_PCGS,
                                                            !! ODE_PRECONDITIONER_ONLY, or
                                                            !! ODE_FUNCTIONAL_ITERATION
    integer, intent(in), optional :: preconditioning          !! ODE_LEFT_PRECONDITIONING (default
                                                              !! if psol is given), ..._RIGHT_...,
                                                              !! ..._BOTH_..., or ..._NO_...
    integer, intent(in), optional :: lwp, liwp                !! the lengths of the real and integer
                                                              !! preconditioner data (default 0)
    integer, intent(out), optional :: status                  !! ODE_SUCCESS, or the error code (as status())
    integer                        :: meth, miter, jpre
    call me%setup_check()
    meth = ODE_BDF
    if (present(method)) meth = method
    miter = ODE_SPIGMR
    if (present(krylov)) miter = krylov
    jpre = merge(ODE_LEFT_PRECONDITIONING, ODE_NO_PRECONDITIONING, present(psol))
    if (present(preconditioning)) jpre = preconditioning
    if (n < 1) then
        call me%set_error('initialize: n must be at least 1')
    else if (meth /= ODE_ADAMS .and. meth /= ODE_BDF) then
        call me%set_error('initialize: method must be ODE_ADAMS or ODE_BDF')
    else if (.not. any(miter == [0, 1, 2, 3, 4, 9])) then
        call me%set_error('initialize: illegal krylov')
    else if (jpre < 0 .or. jpre > 3) then
        call me%set_error('initialize: illegal preconditioning')
    else if ((jpre /= 0 .or. miter == 9) .and. miter /= 0 .and. .not. present(psol)) then
        call me%set_error('initialize: psol is needed for preconditioning')
    end if
    if (present(status)) status = me%istat
    if (me%istat /= ODE_SUCCESS) return
    me%mf = 10*meth + miter
    me%jpre = jpre
    me%psetup => null()
    if (present(psetup)) me%psetup => psetup
    me%psol => null()
    if (present(psol)) me%psol => psol
    me%lwp = 0
    if (present(lwp)) me%lwp = lwp
    me%liwp = 0
    if (present(liwp)) me%liwp = liwp
    me%maxl = 0
    me%kmp = 0
    me%delt = 0.0_wp
    call me%setup(n, f)
end subroutine lsodpk_initialize

!-----------------------------------------------------------------------
!> Options of the Krylov methods (0 for the defaults).
subroutine set_krylov_options(me, maxl, kmp, delt)
    class(lsodpk_solver), intent(inout) :: me   !! the solver
    integer, intent(in), optional       :: maxl !! the maximum Krylov subspace dimension (default 5)
    integer, intent(in), optional       :: kmp  !! the number of vectors each is orthogonalized
                                                !! against (SPIOM, SPIGMR; default maxl)
    real(wp), intent(in), optional :: delt      !! the convergence test constant of the linear
                                                !! iteration (default 0.05)
    if (present(maxl)) me%maxl = maxl
    if (present(kmp)) me%kmp = kmp
    if (present(delt)) me%delt = delt
    me%changed = .true.
end subroutine set_krylov_options

!-----------------------------------------------------------------------
!> The lengths of the work arrays (as DLSODPK computes them; ng root functions).
subroutine krylov_sizes(me, ng, lrw, liw)
    class(lsodpk_solver), intent(in) :: me  !! the solver
    integer, intent(in)              :: ng  !! the number of root functions
    integer, intent(out)             :: lrw !! the length of the real work array
    integer, intent(out)             :: liw !! the length of the integer work array
    integer                          :: meth, miter, maxord, maxl, kmp, lenwk
    integer, parameter               :: mord(2) = [12, 5]
    meth = me%mf/10
    miter = me%mf - 10*meth
    maxord = mord(meth)
    if (me%max_order > 0) maxord = min(me%max_order, maxord)
    maxl = 5
    if (me%maxl > 0) maxl = me%maxl
    maxl = min(maxl, me%n)
    kmp = me%kmp
    if (kmp == 0 .or. kmp > maxl) kmp = maxl
    select case (miter)
    case (1)
        lenwk = me%n*(maxl + 2) + maxl*maxl
    case (2)
        lenwk = me%n*(maxl + 2 + min(1, maxl - kmp)) + (maxl + 3)*maxl + 1
    case (3, 4)
        lenwk = 5*me%n
    case (9)
        lenwk = 2*me%n
    case default
        lenwk = 0
    end select
    lrw = 20 + 3*ng + (maxord + 1)*me%n + lenwk + 4*me%n
    if (miter >= 1) lrw = lrw + me%lwp
    if (miter == 0) lrw = lrw - me%n   ! (no SAVX)
    liw = 30
    if (miter == 1) liw = liw + maxl
    if (miter >= 1) liw = liw + me%liwp
    ! (the drivers pass IWORK(31) as IWM even when LENIW = 30)
    liw = max(liw, 31)
end subroutine krylov_sizes

!-----------------------------------------------------------------------
!> The lengths of the work arrays (DLSODPK's formulas).
subroutine lsodpk_work_sizes(me, lrw, liw)
    class(lsodpk_solver), intent(in) :: me  !! the solver
    integer, intent(out)             :: lrw !! the length of the real work array
    integer, intent(out)             :: liw !! the length of the integer work array
    call krylov_sizes(me, 0, lrw, liw)
end subroutine lsodpk_work_sizes

!-----------------------------------------------------------------------
!> DLSODPK's conditional and optional inputs.
subroutine lsodpk_set_inputs(me)
    class(lsodpk_solver), intent(inout) :: me   !! the solver
    me%iwork(5) = me%max_order
    if (mod(me%mf, 10) >= 1) then
        me%iwork(1) = me%lwp
        me%iwork(2) = me%liwp
        me%iwork(3) = me%jpre
        me%iwork(4) = merge(1, 0, associated(me%psetup))   ! JACFLG
    end if
    me%iwork(8) = me%maxl
    me%iwork(9) = me%kmp
    me%rwork(8) = me%delt
end subroutine lsodpk_set_inputs

!-----------------------------------------------------------------------
!> Call DLSODPK.
recursive subroutine lsodpk_call_driver(me, tout, itask, y, t, rwork, iwork, istate)
    class(lsodpk_solver), intent(inout) :: me   !! the solver
    real(wp), intent(in)                :: tout !! the next value of t at which a solution is wanted
                                                !!
    integer, intent(in) :: itask                       !! the task: 1 or 4, integrate to tout; 2 or 5,
                                                       !! take one step (4 and 5: not past tcrit)
    real(wp), intent(inout)              :: y(:)     !! the dependent variables
    real(wp), intent(inout)              :: t        !! the independent variable
    real(wp), allocatable, intent(inout) :: rwork(:) !! the real work space
    integer, allocatable, intent(inout)  :: iwork(:) !! the integer work space
    integer, intent(inout)               :: istate   !! the state of the integration , as in the
                                                     !! driver
    call dlsodpk(me, me%neq(), y, t, tout, me%itol, me%rtol, me%atol, itask, istate, 1, &
                 rwork, size(rwork), iwork, size(iwork), me%mf)
end subroutine lsodpk_call_driver

!-----------------------------------------------------------------------
!> The Krylov solvers' own outputs.
subroutine lsodpk_add_stats(me, st)
    class(lsodpk_solver), intent(in) :: me !! the solver
    type(ode_stats), intent(inout)   :: st !! the statistics, to which the family's own outputs are added
    st%nonlinear_iterations = me%iwork(19)
    st%linear_iterations = me%iwork(20)
    st%psol_calls = me%iwork(21)
    st%nonlinear_failures = me%iwork(22)
    st%linear_failures = me%iwork(23)
end subroutine lsodpk_add_stats

!-----------------------------------------------------------------------
!> JAC for the core (DLSODPK): the user's psetup, with the solver (JOK = -1:
!! evaluate).
recursive subroutine lsodpk_call_lsodpk_jac(me, neq, t, y, ysv, rewt, fty, v, hl0, wpre, iwp, ier)
    class(lsodpk_solver), intent(inout) :: me      !! the solver
    integer                             :: neq(*)  !! the number of equations (not used: the solver has n)
    integer                             :: iwp(*)  !! the integer preconditioner data
    integer                             :: ier     !! the error flag (0, or not 0 to have a smaller step tried)
    real(wp)                            :: t       !! the independent variable
    real(wp)                            :: y(*)    !! the dependent variables (n; may be changed)
    real(wp)                            :: ysv(*)  !! the dependent variables (not to be changed)
    real(wp)                            :: rewt(*) !! the reciprocals of the error weights
    real(wp)                            :: fty(*)  !! f(t,y)
    real(wp)                            :: v(*)    !! work space
    real(wp)                            :: hl0     !! the scalar in I - hl0*df/dy
    real(wp)                            :: wpre(*) !! the real preconditioner data
    integer                             :: n
    n = me%n
    call me%psetup(me, t, y(1:n), ysv(1:n), rewt(1:n), fty(1:n), v(1:n), hl0, -1, wpre(1:me%lwp), &
                   iwp(1:me%liwp), ier)
end subroutine lsodpk_call_lsodpk_jac

!-----------------------------------------------------------------------
!> JAC for the core (DLSODKR): the user's psetup, with the solver.
recursive subroutine lsodpk_call_lsodkr_jac(me, neq, t, y, ysv, rewt, fty, v, hl0, jok, wpre, iwp, ier)
    class(lsodpk_solver), intent(inout) :: me     !! the solver
    integer                             :: neq(*) !! the number of equations (not used: the solver has n)
    integer                             :: jok    !! 1, saved Jacobian data may be used; -1: it must be
                                                  !! evaluated
    integer  :: iwp(*)  !! the integer preconditioner data
    integer  :: ier     !! the error flag (0, or not 0 to have a smaller step tried)
    real(wp) :: t       !! the independent variable
    real(wp) :: y(*)    !! the dependent variables (n; may be changed)
    real(wp) :: ysv(*)  !! the dependent variables (not to be changed)
    real(wp) :: rewt(*) !! the reciprocals of the error weights
    real(wp) :: fty(*)  !! f(t,y)
    real(wp) :: v(*)    !! work space
    real(wp) :: hl0     !! the scalar in I - hl0*df/dy
    real(wp) :: wpre(*) !! the real preconditioner data
    integer  :: n
    n = me%n
    call me%psetup(me, t, y(1:n), ysv(1:n), rewt(1:n), fty(1:n), v(1:n), hl0, jok, wpre(1:me%lwp), &
                   iwp(1:me%liwp), ier)
end subroutine lsodpk_call_lsodkr_jac

!-----------------------------------------------------------------------
!> PSOL for the core: the user's psol, with the solver.
recursive subroutine lsodpk_call_krylov_psol(me, neq, t, y, fty, wk, hl0, wpre, iwp, b, lr, ier)
    class(lsodpk_solver), intent(inout) :: me     !! the solver
    integer                             :: neq(*) !! the number of equations (not used: the solver has n)
    integer                             :: iwp(*) !! the integer preconditioner data
    integer                             :: lr     !! which preconditioner to solve with (see
                                                  !! ode_preconditioner_solve)
    integer  :: ier     !! the error flag (0; > 0 a recoverable error; < 0 stop)
    real(wp) :: t       !! the independent variable
    real(wp) :: y(*)    !! the dependent variables (n)
    real(wp) :: fty(*)  !! f(t,y)
    real(wp) :: wk(*)   !! work space
    real(wp) :: hl0     !! the scalar in I - hl0*df/dy
    real(wp) :: wpre(*) !! the real preconditioner data
    real(wp) :: b(*)    !! the right-hand side, then the solution
    integer  :: n
    n = me%n
    call me%psol(me, t, y(1:n), fty(1:n), wk(1:n), hl0, wpre(1:me%lwp), iwp(1:me%liwp), b(1:n), lr, ier)
end subroutine lsodpk_call_krylov_psol

!*****************************************************************************
! lsodkr_solver

!-----------------------------------------------------------------------
!> The root functions: g(t,y), with ng components. A change of these after
!! start applies from the next call.
subroutine lsodkr_set_roots(me, ng, g)
    class(lsodkr_solver), intent(inout) :: me !! the solver
    integer, intent(in)                 :: ng !! the number of functions
    procedure(ode_roots), optional      :: g  !! the functions (needed if ng > 0)
    call root_set_init(me%r, ng, g)
    me%changed = .true.
end subroutine lsodkr_set_roots

!-----------------------------------------------------------------------
!> After a return with status ODE_ROOT: roots(i) is 1 if g_i has a root
!! there, else 0 (all 0 after any other return).
pure function lsodkr_roots(me) result(jroot)
    class(lsodkr_solver), intent(in) :: me   !! the solver
    integer, allocatable             :: jroot(:)
    jroot = root_set_roots(me%r)
end function lsodkr_roots

!-----------------------------------------------------------------------
!> The lengths of the work arrays (DLSODKR's formulas, with the root functions).
subroutine lsodkr_work_sizes(me, lrw, liw)
    class(lsodkr_solver), intent(in) :: me  !! the solver
    integer, intent(out)             :: lrw !! the length of the real work array
    integer, intent(out)             :: liw !! the length of the integer work array
    call krylov_sizes(me, me%r%ng, lrw, liw)
end subroutine lsodkr_work_sizes

!-----------------------------------------------------------------------
!> Call DLSODKR.
recursive subroutine lsodkr_call_driver(me, tout, itask, y, t, rwork, iwork, istate)
    class(lsodkr_solver), intent(inout) :: me   !! the solver
    real(wp), intent(in)                :: tout !! the next value of t at which a solution is wanted
                                                !!
    integer, intent(in) :: itask                       !! the task: 1 or 4, integrate to tout; 2 or 5,
                                                       !! take one step (4 and 5: not past tcrit)
    real(wp), intent(inout)              :: y(:)     !! the dependent variables
    real(wp), intent(inout)              :: t        !! the independent variable
    real(wp), allocatable, intent(inout) :: rwork(:) !! the real work space
    integer, allocatable, intent(inout)  :: iwork(:) !! the integer work space
    integer, intent(inout)               :: istate   !! the state of the integration , as in the
                                                     !! driver
    integer, allocatable :: jroot(:)
    if (.not. allocated(me%r%jroot)) allocate (me%r%jroot(0))
    call move_alloc(me%r%jroot, jroot)
    jroot = 0   ! (the drivers set JROOT only at a root)
    call dlsodkr(me, me%neq(), y, t, tout, me%itol, me%rtol, me%atol, itask, istate, 1, &
                 rwork, size(rwork), iwork, size(iwork), me%mf, me%r%ng, jroot)
    call move_alloc(jroot, me%r%jroot)
end subroutine lsodkr_call_driver

!-----------------------------------------------------------------------
!> DLSODKR's own outputs: also the evaluations of g, the functional
!! iteration steps, and the evaluations of the preconditioner data.
subroutine lsodkr_add_stats(me, st)
    class(lsodkr_solver), intent(in) :: me !! the solver
    type(ode_stats), intent(inout)   :: st !! the statistics, to which the family's own outputs are added
    call lsodpk_add_stats(me, st)
    st%g_evaluations = me%iwork(10)
    st%functional_steps = me%iwork(24)
    st%jacobian_data_evaluations = me%iwork(25)
end subroutine lsodkr_add_stats

!-----------------------------------------------------------------------
!> G for the core: the user's g, with the solver.
recursive subroutine lsodkr_call_ode_g(me, neq, t, y, ng, gout)
    class(lsodkr_solver), intent(inout) :: me      !! the solver
    integer                             :: neq(*)  !! the number of equations (not used: the solver has n)
    integer                             :: ng      !! the number of root functions
    real(wp)                            :: t       !! the independent variable
    real(wp)                            :: y(*)    !! the dependent variables (n)
    real(wp)                            :: gout(*) !! the values of the root functions (ng)
    call me%r%g(me, t, y(1:me%n), gout(1:ng))
end subroutine lsodkr_call_ode_g

!*****************************************************************************
! the user routines passed to the drivers: never called (the solver types
! call the user's routines instead)

end module odepack
