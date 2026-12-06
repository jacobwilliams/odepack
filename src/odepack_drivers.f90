!> The nine ODEPACK drivers (each in its module, odepack_dlsode, ...), with
!! their original calling sequences, and odepack_solver, which binds them.
module odepack_drivers
use odepack_kinds, only: wp
use odepack_callbacks, only: ode_f, ode_jac, lsodes_jac, ode_res, lsodi_adda, lsodi_jac, lsoibt_adda, &
                             lsoibt_jac, lsodis_adda, lsodis_jac, ode_g, lsodpk_jac, lsodkr_jac, krylov_psol
use odepack_state, only: odepack_class
use odepack_core, only: dintdy
use odepack_dlsode, only: dlsode
use odepack_dlsoda, only: dlsoda
use odepack_dlsodar, only: dlsodar
use odepack_dlsodes, only: dlsodes
use odepack_dlsodi, only: dlsodi
use odepack_dlsodis, only: dlsodis
use odepack_dlsoibt, only: dlsoibt
use odepack_dlsodkr, only: dlsodkr
use odepack_dlsodpk, only: dlsodpk
implicit none
private
public :: dlsode, dlsoda, dlsodar, dlsodes, dlsodi, dlsodis, dlsoibt, dlsodpk, dlsodkr   !! (for the odepack module; with the solver state as the first argument)
!> A solver: its own state, and the nine drivers (with the original calling
!! sequences) and DINTDY as type-bound procedures. Any number of solvers can
!! be used at the same time.
type, extends(odepack_class), public :: odepack_solver
contains
    procedure :: dlsode => solver_dlsode
    procedure :: dlsoda => solver_dlsoda
    procedure :: dlsodar => solver_dlsodar
    procedure :: dlsodes => solver_dlsodes
    procedure :: dlsodi => solver_dlsodi
    procedure :: dlsodis => solver_dlsodis
    procedure :: dlsoibt => solver_dlsoibt
    procedure :: dlsodpk => solver_dlsodpk
    procedure :: dlsodkr => solver_dlsodkr
    procedure :: dintdy => solver_dintdy
end type odepack_solver

contains

!-----------------------------------------------------------------------
!> DINTDY for this solver: derivatives of order K of the solution at T,
!! from the history array YH (see dintdy).
recursive subroutine solver_dintdy(me, t, k, yh, nyh, dky, iflag)
    class(odepack_solver), intent(inout) :: me  !! the solver state
    real(wp), intent(in) :: t                   !! the value of t at which the derivatives are wanted (within
                                                !! the last step)
    integer, intent(in) :: k                    !! the order of the derivative (0 to the current order NQCUR)
    integer, intent(in) :: nyh                  !! the leading dimension of YH (NEQ)
    real(wp), intent(in) :: yh(nyh,*)           !! the Nordsieck history array (at RWORK(21) of the driver)
    real(wp), intent(inout) :: dky(*)           !! the K-th derivative of y at T
    integer, intent(inout) :: iflag             !! 0 on success; -1 if K is illegal, -2 if T is illegal
    call dintdy(me, t, k, yh, nyh, dky, iflag)
end subroutine solver_dintdy

!-----------------------------------------------------------------------
!> DLSODE for this solver (the original calling sequence).
recursive subroutine solver_dlsode(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,mf)
    class(odepack_solver), intent(inout) :: me  !! the solver state
    procedure(ode_f) :: f                       !! the subroutine for the right-hand side: ydot(i) = f_i(t, y)
    procedure(ode_jac) :: jac                   !! the subroutine for the Jacobian df/dy, full or banded
                                                !! (MF = 21 or 24; otherwise a dummy)
    integer, intent(in) :: itol                 !! the kind of tolerances: 1 or 2 according as ATOL is a
                                                !! scalar or an array (RTOL a scalar); 3 or 4 with RTOL an
                                                !! array
    integer, intent(in) :: itask                !! the task: 1 for normal computation of output values of y at
                                                !! t = TOUT; 2 to 5 for the others (see the driver)
    integer, intent(inout) :: istate            !! the state of the calculation: on input, 1 on the first
                                                !! call, 2 or 3 to continue (3 if inputs were changed); on
                                                !! output, 2 on success, or a negative value for an error
    integer, intent(in) :: iopt                 !! whether optional inputs are used: 0 (none) or 1 (in RWORK
                                                !! and IWORK)
    integer, intent(in) :: lrw                  !! the declared length of RWORK
    integer, intent(in) :: liw                  !! the declared length of IWORK
    integer, intent(in) :: mf                   !! the method flag, 10*METH + MITER (10 to 15, 20 to 25)
    integer :: neq(*)                           !! the number of equations, in the first element; it may be an array,
                                                !! passed on to the user routines
    integer :: iwork(liw)                       !! the integer work array (optional inputs; optional outputs
                                                !! on return)
    real(wp) :: y(*)                            !! on input (ISTATE = 1), y at t = T; on output, y at the new
                                                !! t (array of length NEQ)
    real(wp) :: t                               !! the independent variable; on return, the current value of t
                                                !! (normally TOUT)
    real(wp) :: rwork(lrw)                      !! the real work array (optional inputs; optional outputs on
                                                !! return)
    real(wp), intent(in) :: tout                !! the next point where output is desired (.NE. T)
    real(wp), intent(in) :: rtol(*)             !! the relative tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    real(wp), intent(in) :: atol(*)             !! the absolute tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_f => f
    me%user_ode_jac => jac
    call dlsode(me,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine solver_dlsode

!-----------------------------------------------------------------------
!> DLSODA for this solver (the original calling sequence).
recursive subroutine solver_dlsoda(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,jt)
    class(odepack_solver), intent(inout) :: me  !! the solver state
    procedure(ode_f) :: f                       !! the subroutine for the right-hand side: ydot(i) = f_i(t, y)
    procedure(ode_jac) :: jac                   !! the subroutine for the Jacobian df/dy, full or banded
                                                !! (JT = 1 or 4; otherwise a dummy)
    integer, intent(in) :: itol                 !! the kind of tolerances: 1 or 2 according as ATOL is a
                                                !! scalar or an array (RTOL a scalar); 3 or 4 with RTOL an
                                                !! array
    integer, intent(in) :: itask                !! the task: 1 for normal computation of output values of y at
                                                !! t = TOUT; 2 to 5 for the others (see the driver)
    integer, intent(inout) :: istate            !! the state of the calculation: on input, 1 on the first
                                                !! call, 2 or 3 to continue (3 if inputs were changed); on
                                                !! output, 2 on success, or a negative value for an error
    integer, intent(in) :: iopt                 !! whether optional inputs are used: 0 (none) or 1 (in RWORK
                                                !! and IWORK)
    integer, intent(in) :: lrw                  !! the declared length of RWORK
    integer, intent(in) :: liw                  !! the declared length of IWORK
    integer, intent(in) :: jt                   !! the Jacobian type: 1 (user-supplied full), 2 (internal
                                                !! full), 4 (user-supplied banded) or 5 (internal banded)
    integer :: neq(*)                           !! the number of equations, in the first element; it may be an array,
                                                !! passed on to the user routines
    integer :: iwork(liw)                       !! the integer work array (optional inputs; optional outputs
                                                !! on return)
    real(wp) :: y(*)                            !! on input (ISTATE = 1), y at t = T; on output, y at the new
                                                !! t (array of length NEQ)
    real(wp) :: t                               !! the independent variable; on return, the current value of t
                                                !! (normally TOUT)
    real(wp) :: rwork(lrw)                      !! the real work array (optional inputs; optional outputs on
                                                !! return)
    real(wp), intent(in) :: tout                !! the next point where output is desired (.NE. T)
    real(wp), intent(in) :: rtol(*)             !! the relative tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    real(wp), intent(in) :: atol(*)             !! the absolute tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_f => f
    me%user_ode_jac => jac
    call dlsoda(me,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jt)
end subroutine solver_dlsoda

!-----------------------------------------------------------------------
!> DLSODAR for this solver (the original calling sequence).
recursive subroutine solver_dlsodar(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,jt,g,ng,jroot)
    class(odepack_solver), intent(inout) :: me  !! the solver state
    procedure(ode_f) :: f                       !! the subroutine for the right-hand side: ydot(i) = f_i(t, y)
    procedure(ode_jac) :: jac                   !! the subroutine for the Jacobian df/dy, full or banded
                                                !! (JT = 1 or 4; otherwise a dummy)
    procedure(ode_g) :: g                       !! the subroutine for the constraint functions g(t,y), whose
                                                !! roots are found
    integer, intent(in) :: itol                 !! the kind of tolerances: 1 or 2 according as ATOL is a
                                                !! scalar or an array (RTOL a scalar); 3 or 4 with RTOL an
                                                !! array
    integer, intent(in) :: itask                !! the task: 1 for normal computation of output values of y at
                                                !! t = TOUT; 2 to 5 for the others (see the driver)
    integer, intent(inout) :: istate            !! the state of the calculation: on input, 1 on the first
                                                !! call, 2 or 3 to continue (3 if inputs were changed); on
                                                !! output, 2 on success, or a negative value for an error
    integer, intent(in) :: iopt                 !! whether optional inputs are used: 0 (none) or 1 (in RWORK
                                                !! and IWORK)
    integer, intent(in) :: lrw                  !! the declared length of RWORK
    integer, intent(in) :: liw                  !! the declared length of IWORK
    integer, intent(in) :: jt                   !! the Jacobian type: 1 (user-supplied full), 2 (internal
                                                !! full), 4 (user-supplied banded) or 5 (internal banded)
    integer, intent(in) :: ng                   !! the number of constraint functions g(i) (0 for none)
    integer :: neq(*)                           !! the number of equations, in the first element; it may be an array,
                                                !! passed on to the user routines
    integer :: iwork(liw)                       !! the integer work array (optional inputs; optional outputs
                                                !! on return)
    integer, intent(inout) :: jroot(*)          !! on a return with ISTATE = 3, JROOT(i) = 1 if g(i) has a
                                                !! root at T, and 0 otherwise
    real(wp) :: y(*)                            !! on input (ISTATE = 1), y at t = T; on output, y at the new
                                                !! t (array of length NEQ)
    real(wp) :: t                               !! the independent variable; on return, the current value of t
                                                !! (normally TOUT)
    real(wp) :: rwork(lrw)                      !! the real work array (optional inputs; optional outputs on
                                                !! return)
    real(wp), intent(in) :: tout                !! the next point where output is desired (.NE. T)
    real(wp), intent(in) :: rtol(*)             !! the relative tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    real(wp), intent(in) :: atol(*)             !! the absolute tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_f => f
    me%user_ode_jac => jac
    me%user_ode_g => g
    call dlsodar(me,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jt,ng,jroot)
end subroutine solver_dlsodar

!-----------------------------------------------------------------------
!> DLSODES for this solver (the original calling sequence).
recursive subroutine solver_dlsodes(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,mf)
    class(odepack_solver), intent(inout) :: me  !! the solver state
    procedure(ode_f) :: f                       !! the subroutine for the right-hand side: ydot(i) = f_i(t, y)
    procedure(lsodes_jac) :: jac                !! the subroutine for column J of the Jacobian df/dy
                                                !! (MITER = 1; otherwise a dummy)
    integer, intent(in) :: itol                 !! the kind of tolerances: 1 or 2 according as ATOL is a
                                                !! scalar or an array (RTOL a scalar); 3 or 4 with RTOL an
                                                !! array
    integer, intent(in) :: itask                !! the task: 1 for normal computation of output values of y at
                                                !! t = TOUT; 2 to 5 for the others (see the driver)
    integer, intent(inout) :: istate            !! the state of the calculation: on input, 1 on the first
                                                !! call, 2 or 3 to continue (3 if inputs were changed); on
                                                !! output, 2 on success, or a negative value for an error
    integer, intent(in) :: iopt                 !! whether optional inputs are used: 0 (none) or 1 (in RWORK
                                                !! and IWORK)
    integer, intent(in) :: lrw                  !! the declared length of RWORK
    integer, intent(in) :: liw                  !! the declared length of IWORK
    integer, intent(in) :: mf                   !! the method flag, 100*MOSS + 10*METH + MITER
    integer :: neq(*)                           !! the number of equations, in the first element; it may be an array,
                                                !! passed on to the user routines
    integer, intent(inout) :: iwork(liw)        !! the integer work array (optional inputs, and IA and JA if
                                                !! MOSS = 0; optional outputs on return)
    real(wp) :: y(*)                            !! on input (ISTATE = 1), y at t = T; on output, y at the new
                                                !! t (array of length NEQ)
    real(wp) :: t                               !! the independent variable; on return, the current value of t
                                                !! (normally TOUT)
    real(wp) :: rwork(lrw)                      !! the real work array (optional inputs; optional outputs on
                                                !! return)
    real(wp), intent(in) :: tout                !! the next point where output is desired (.NE. T)
    real(wp), intent(in) :: rtol(*)             !! the relative tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    real(wp), intent(in) :: atol(*)             !! the absolute tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_f => f
    me%user_lsodes_jac => jac
    call dlsodes(me,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine solver_dlsodes

!-----------------------------------------------------------------------
!> DLSODI for this solver (the original calling sequence).
recursive subroutine solver_dlsodi(me, res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
    class(odepack_solver), intent(inout) :: me  !! the solver state
    procedure(ode_res) :: res                   !! the subroutine for the residual r = g(t,y) - A(t,y)*s
    procedure(lsodi_adda) :: adda               !! the subroutine that adds the matrix A(t,y) to a full or
                                                !! banded matrix P
    procedure(lsodi_jac) :: jac                 !! the subroutine for dr/dy, full or banded (MITER = 1 or 4;
                                                !! otherwise a dummy)
    integer, intent(in) :: itol                 !! the kind of tolerances: 1 or 2 according as ATOL is a
                                                !! scalar or an array (RTOL a scalar); 3 or 4 with RTOL an
                                                !! array
    integer, intent(in) :: itask                !! the task: 1 for normal computation of output values of y at
                                                !! t = TOUT; 2 to 5 for the others (see the driver)
    integer, intent(inout) :: istate            !! the state of the calculation: on input, 0 or 1 on the first
                                                !! call (0 if YDOTI is given), 2 or 3 to continue (3 if inputs
                                                !! were changed); on output, 2 on success, or a negative value
                                                !! for an error
    integer, intent(in) :: iopt                 !! whether optional inputs are used: 0 (none) or 1 (in RWORK
                                                !! and IWORK)
    integer, intent(in) :: lrw                  !! the declared length of RWORK
    integer, intent(in) :: liw                  !! the declared length of IWORK
    integer, intent(in) :: mf                   !! the method flag, 10*METH + MITER (METH = 1 or 2;
                                                !! MITER = 1, 2, 4 or 5)
    integer :: neq(*)                           !! the number of equations, in the first element; it may be an array,
                                                !! passed on to the user routines
    integer :: iwork(liw)                       !! the integer work array (optional inputs; optional outputs
                                                !! on return)
    real(wp) :: y(*)                            !! on input (ISTATE = 1), y at t = T; on output, y at the new
                                                !! t (array of length NEQ)
    real(wp) :: ydoti(*)                        !! the initial value of dy/dt: an input if ISTATE = 0
                                                !! (otherwise computed by the solver); may be used for other
                                                !! purposes between calls
    real(wp) :: t                               !! the independent variable; on return, the current value of t
                                                !! (normally TOUT)
    real(wp) :: rwork(lrw)                      !! the real work array (optional inputs; optional outputs on
                                                !! return)
    real(wp), intent(in) :: tout                !! the next point where output is desired (.NE. T)
    real(wp), intent(in) :: rtol(*)             !! the relative tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    real(wp), intent(in) :: atol(*)             !! the absolute tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_res => res
    me%user_lsodi_adda => adda
    me%user_lsodi_jac => jac
    call dlsodi(me,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine solver_dlsodi

!-----------------------------------------------------------------------
!> DLSODIS for this solver (the original calling sequence).
recursive subroutine solver_dlsodis(me, res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
    class(odepack_solver), intent(inout) :: me  !! the solver state
    procedure(ode_res) :: res                   !! the subroutine for the residual r = g(t,y) - A(t,y)*s
    procedure(lsodis_adda) :: adda              !! the subroutine that adds column J of the matrix A(t,y) to P
    procedure(lsodis_jac) :: jac                !! the subroutine for column J of dr/dy (MITER = 1; otherwise
                                                !! a dummy)
    integer, intent(in) :: itol                 !! the kind of tolerances: 1 or 2 according as ATOL is a
                                                !! scalar or an array (RTOL a scalar); 3 or 4 with RTOL an
                                                !! array
    integer, intent(in) :: itask                !! the task: 1 for normal computation of output values of y at
                                                !! t = TOUT; 2 to 5 for the others (see the driver)
    integer, intent(inout) :: istate            !! the state of the calculation: on input, 0 or 1 on the first
                                                !! call (0 if YDOTI is given), 2 or 3 to continue (3 if inputs
                                                !! were changed); on output, 2 on success, or a negative value
                                                !! for an error
    integer, intent(in) :: iopt                 !! whether optional inputs are used: 0 (none) or 1 (in RWORK
                                                !! and IWORK)
    integer, intent(in) :: lrw                  !! the declared length of RWORK
    integer, intent(in) :: liw                  !! the declared length of IWORK
    integer, intent(in) :: mf                   !! the method flag, 100*MOSS + 10*METH + MITER
    integer :: neq(*)                           !! the number of equations, in the first element; it may be an array,
                                                !! passed on to the user routines
    integer, intent(inout) :: iwork(liw)        !! the integer work array (optional inputs, and IA and JA if
                                                !! MOSS = 0; optional outputs on return)
    real(wp) :: y(*)                            !! on input (ISTATE = 1), y at t = T; on output, y at the new
                                                !! t (array of length NEQ)
    real(wp) :: ydoti(*)                        !! the initial value of dy/dt: an input if ISTATE = 0
                                                !! (otherwise computed by the solver); may be used for other
                                                !! purposes between calls
    real(wp) :: t                               !! the independent variable; on return, the current value of t
                                                !! (normally TOUT)
    real(wp) :: rwork(lrw)                      !! the real work array (optional inputs; optional outputs on
                                                !! return)
    real(wp), intent(in) :: tout                !! the next point where output is desired (.NE. T)
    real(wp), intent(in) :: rtol(*)             !! the relative tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    real(wp), intent(in) :: atol(*)             !! the absolute tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_res => res
    me%user_lsodis_adda => adda
    me%user_lsodis_jac => jac
    call dlsodis(me,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine solver_dlsodis

!-----------------------------------------------------------------------
!> DLSOIBT for this solver (the original calling sequence).
recursive subroutine solver_dlsoibt(me, res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
    class(odepack_solver), intent(inout) :: me  !! the solver state
    procedure(ode_res) :: res                   !! the subroutine for the residual r = g(t,y) - A(t,y)*s
    procedure(lsoibt_adda) :: adda              !! the subroutine that adds the blocks of A(t,y) to the block
                                                !! tridiagonal matrix P
    procedure(lsoibt_jac) :: jac                !! the subroutine for the blocks of dr/dy (MITER = 1;
                                                !! otherwise a dummy)
    integer, intent(in) :: itol                 !! the kind of tolerances: 1 or 2 according as ATOL is a
                                                !! scalar or an array (RTOL a scalar); 3 or 4 with RTOL an
                                                !! array
    integer, intent(in) :: itask                !! the task: 1 for normal computation of output values of y at
                                                !! t = TOUT; 2 to 5 for the others (see the driver)
    integer, intent(inout) :: istate            !! the state of the calculation: on input, 0 or 1 on the first
                                                !! call (0 if YDOTI is given), 2 or 3 to continue (3 if inputs
                                                !! were changed); on output, 2 on success, or a negative value
                                                !! for an error
    integer, intent(in) :: iopt                 !! whether optional inputs are used: 0 (none) or 1 (in RWORK
                                                !! and IWORK)
    integer, intent(in) :: lrw                  !! the declared length of RWORK
    integer, intent(in) :: liw                  !! the declared length of IWORK
    integer, intent(in) :: mf                   !! the method flag, 10*METH + MITER (METH = 1 or 2;
                                                !! MITER = 1 or 2)
    integer :: neq(*)                           !! the number of equations, in the first element; it may be an array,
                                                !! passed on to the user routines
    integer :: iwork(liw)                       !! the integer work array (optional inputs; optional outputs
                                                !! on return)
    real(wp) :: y(*)                            !! on input (ISTATE = 1), y at t = T; on output, y at the new
                                                !! t (array of length NEQ)
    real(wp) :: ydoti(*)                        !! the initial value of dy/dt: an input if ISTATE = 0
                                                !! (otherwise computed by the solver); may be used for other
                                                !! purposes between calls
    real(wp) :: t                               !! the independent variable; on return, the current value of t
                                                !! (normally TOUT)
    real(wp) :: rwork(lrw)                      !! the real work array (optional inputs; optional outputs on
                                                !! return)
    real(wp), intent(in) :: tout                !! the next point where output is desired (.NE. T)
    real(wp), intent(in) :: rtol(*)             !! the relative tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    real(wp), intent(in) :: atol(*)             !! the absolute tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_res => res
    me%user_lsoibt_adda => adda
    me%user_lsoibt_jac => jac
    call dlsoibt(me,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine solver_dlsoibt

!-----------------------------------------------------------------------
!> DLSODPK for this solver (the original calling sequence).
recursive subroutine solver_dlsodpk(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,psol,mf)
    class(odepack_solver), intent(inout) :: me  !! the solver state
    procedure(ode_f) :: f                       !! the subroutine for the right-hand side: ydot(i) = f_i(t, y)
    procedure(lsodpk_jac) :: jac                !! the subroutine that computes and preprocesses the
                                                !! preconditioner data (used if JPRE > 0; otherwise a dummy)
    procedure(krylov_psol) :: psol              !! the subroutine that solves the linear systems with the
                                                !! preconditioner matrices (used if JPRE > 0; otherwise a
                                                !! dummy)
    integer, intent(in) :: itol                 !! the kind of tolerances: 1 or 2 according as ATOL is a
                                                !! scalar or an array (RTOL a scalar); 3 or 4 with RTOL an
                                                !! array
    integer, intent(in) :: itask                !! the task: 1 for normal computation of output values of y at
                                                !! t = TOUT; 2 to 5 for the others (see the driver)
    integer, intent(inout) :: istate            !! the state of the calculation: on input, 1 on the first
                                                !! call, 2 or 3 to continue (3 if inputs were changed); on
                                                !! output, 2 on success, or a negative value for an error
    integer, intent(in) :: iopt                 !! whether optional inputs are used: 0 (none) or 1 (in RWORK
                                                !! and IWORK)
    integer, intent(in) :: lrw                  !! the declared length of RWORK
    integer, intent(in) :: liw                  !! the declared length of IWORK
    integer, intent(in) :: mf                   !! the method flag, 10*METH + MITER (MITER = 0 to 4, or
                                                !! 9)
    integer :: neq(*)                           !! the number of equations, in the first element; it may be an array,
                                                !! passed on to the user routines
    integer :: iwork(liw)                       !! the integer work array (optional inputs; optional outputs
                                                !! on return)
    real(wp) :: y(*)                            !! on input (ISTATE = 1), y at t = T; on output, y at the new
                                                !! t (array of length NEQ)
    real(wp) :: t                               !! the independent variable; on return, the current value of t
                                                !! (normally TOUT)
    real(wp) :: rwork(lrw)                      !! the real work array (optional inputs; optional outputs on
                                                !! return)
    real(wp), intent(in) :: tout                !! the next point where output is desired (.NE. T)
    real(wp), intent(in) :: rtol(*)             !! the relative tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    real(wp), intent(in) :: atol(*)             !! the absolute tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_f => f
    me%user_lsodpk_jac => jac
    me%user_krylov_psol => psol
    call dlsodpk(me,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine solver_dlsodpk

!-----------------------------------------------------------------------
!> DLSODKR for this solver (the original calling sequence).
recursive subroutine solver_dlsodkr(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,psol,mf,g,ng,jroot)
    class(odepack_solver), intent(inout) :: me  !! the solver state
    procedure(ode_f) :: f                       !! the subroutine for the right-hand side: ydot(i) = f_i(t, y)
    procedure(lsodkr_jac) :: jac                !! the subroutine that computes and preprocesses the
                                                !! preconditioner data, or reuses them (JOK) (used if JPRE >
                                                !! 0; otherwise a dummy)
    procedure(krylov_psol) :: psol              !! the subroutine that solves the linear systems with the
                                                !! preconditioner matrices (used if JPRE > 0; otherwise a
                                                !! dummy)
    procedure(ode_g) :: g                       !! the subroutine for the constraint functions g(t,y), whose
                                                !! roots are found
    integer, intent(in) :: itol                 !! the kind of tolerances: 1 or 2 according as ATOL is a
                                                !! scalar or an array (RTOL a scalar); 3 or 4 with RTOL an
                                                !! array
    integer, intent(in) :: itask                !! the task: 1 for normal computation of output values of y at
                                                !! t = TOUT; 2 to 5 for the others (see the driver)
    integer, intent(inout) :: istate            !! the state of the calculation: on input, 1 on the first
                                                !! call, 2 or 3 to continue (3 if inputs were changed); on
                                                !! output, 2 on success, or a negative value for an error
    integer, intent(in) :: iopt                 !! whether optional inputs are used: 0 (none) or 1 (in RWORK
                                                !! and IWORK)
    integer, intent(in) :: lrw                  !! the declared length of RWORK
    integer, intent(in) :: liw                  !! the declared length of IWORK
    integer, intent(in) :: mf                   !! the method flag, 10*METH + MITER (MITER = 0 to 4, or
                                                !! 9)
    integer, intent(in) :: ng                   !! the number of constraint functions g(i) (0 for none)
    integer :: neq(*)                           !! the number of equations, in the first element; it may be an array,
                                                !! passed on to the user routines
    integer :: iwork(liw)                       !! the integer work array (optional inputs; optional outputs
                                                !! on return)
    integer, intent(inout) :: jroot(*)          !! on a return with ISTATE = 3, JROOT(i) = 1 if g(i) has a
                                                !! root at T, and 0 otherwise
    real(wp) :: y(*)                            !! on input (ISTATE = 1), y at t = T; on output, y at the new
                                                !! t (array of length NEQ)
    real(wp) :: t                               !! the independent variable; on return, the current value of t
                                                !! (normally TOUT)
    real(wp) :: rwork(lrw)                      !! the real work array (optional inputs; optional outputs on
                                                !! return)
    real(wp), intent(in) :: tout                !! the next point where output is desired (.NE. T)
    real(wp), intent(in) :: rtol(*)             !! the relative tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    real(wp), intent(in) :: atol(*)             !! the absolute tolerance (a scalar, or an array of length
                                                !! NEQ: see ITOL)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_f => f
    me%user_lsodkr_jac => jac
    me%user_krylov_psol => psol
    me%user_ode_g => g
    call dlsodkr(me,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf,ng,jroot)
end subroutine solver_dlsodkr

end module odepack_drivers
