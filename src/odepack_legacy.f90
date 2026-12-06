!> The ODEPACK library with its original calling sequences.
!!
!! The drivers (DLSODE, ..., DLSODKR), DINTDY and the DSRC* routines here work
!! on one built-in solver, as the original code did with its COMMON blocks:
!! one integration at a time (use DSRC* to switch between problems).
!! For several independent integrations, use type odepack_solver, which has
!! the same drivers as type-bound procedures (call s%dlsode(...)).
module odepack_legacy
use odepack_kinds, only: wp
use odepack_callbacks, only: ode_f, ode_jac, lsodes_jac, ode_res, lsodi_adda, lsodi_jac, lsoibt_adda, &
                             lsoibt_jac, lsodis_adda, lsodis_jac, ode_g, lsodpk_jac, lsodkr_jac, krylov_psol
use odepack_linalg, only: daxpy, dcopy, dgefa, dgesl, dscal
use odepack_sparse, only: adjlr, cdrv, cntnzu, jgroup, odrv
use odepack_state, only: odepack_class, state_dsrcom => dsrcom, state_dsrcma => dsrcma, state_dsrcar => dsrcar, &
                         state_dsrcms => dsrcms, state_dsrcpk => dsrcpk, state_dsrckr => dsrckr
use odepack_norms, only: dewset, dmnorm, dvnorm
use odepack_core, only: core_dintdy => dintdy, daigbt, dainvg, dcfode, dlhin
use odepack_drivers, only: odepack_solver
implicit none
private

public :: odepack_class, odepack_solver
!> the interfaces of the user routines (F, JAC, RES, ADDA, G, PSOL)
public :: ode_f, ode_jac, lsodes_jac, ode_res, lsodi_adda, lsodi_jac, lsoibt_adda, lsoibt_jac, &
          lsodis_adda, lsodis_jac, ode_g, lsodpk_jac, lsodkr_jac, krylov_psol
public :: dlsode
public :: dlsoda
public :: dlsodar
public :: dlsodes
public :: dlsodi
public :: dlsoibt
public :: dlsodis
public :: dlsodpk
public :: dlsodkr
public :: dintdy
public :: dsrcom
public :: dsrcma
public :: dsrcar
public :: dsrcms
public :: dsrcpk
public :: dsrckr
public :: sparse_iwork
public :: dewset
public :: dvnorm
public :: dmnorm
public :: adjlr
public :: cdrv
public :: cntnzu
public :: daigbt
public :: dainvg
public :: dcfode
public :: dlhin
public :: jgroup
public :: odrv
public :: daxpy
public :: xsetun
public :: xsetf
public :: dscal
public :: dcopy
public :: xerrwd
public :: dgefa
public :: dgesl

!> the solver used by the routines with the original calling sequences
type(odepack_solver), save :: legacy

contains

!-----------------------------------------------------------------------
!> DLSODE with the original calling sequence, on the built-in solver.
subroutine dlsode(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,mf)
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
    call legacy%dlsode(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,mf)
end subroutine dlsode

!-----------------------------------------------------------------------
!> DLSODA with the original calling sequence, on the built-in solver.
subroutine dlsoda(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,jt)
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
    call legacy%dlsoda(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,jt)
end subroutine dlsoda

!-----------------------------------------------------------------------
!> DLSODAR with the original calling sequence, on the built-in solver.
subroutine dlsodar(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,jt,g,ng,jroot)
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
    call legacy%dlsodar(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,jt,g,ng,jroot)
end subroutine dlsodar

!-----------------------------------------------------------------------
!> DLSODES with the original calling sequence, on the built-in solver.
subroutine dlsodes(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,mf)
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
    call legacy%dlsodes(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,mf)
end subroutine dlsodes

!-----------------------------------------------------------------------
!> DLSODI with the original calling sequence, on the built-in solver.
subroutine dlsodi(res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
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
    call legacy%dlsodi(res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine dlsodi

!-----------------------------------------------------------------------
!> DLSOIBT with the original calling sequence, on the built-in solver.
subroutine dlsoibt(res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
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
    call legacy%dlsoibt(res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine dlsoibt

!-----------------------------------------------------------------------
!> DLSODIS with the original calling sequence, on the built-in solver.
subroutine dlsodis(res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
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
    call legacy%dlsodis(res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine dlsodis

!-----------------------------------------------------------------------
!> DLSODPK with the original calling sequence, on the built-in solver.
subroutine dlsodpk(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,psol,mf)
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
    call legacy%dlsodpk(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,psol,mf)
end subroutine dlsodpk

!-----------------------------------------------------------------------
!> DLSODKR with the original calling sequence, on the built-in solver.
subroutine dlsodkr(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,psol,mf,g,ng,jroot)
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
    call legacy%dlsodkr(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,psol,mf,g,ng,jroot)
end subroutine dlsodkr

!-----------------------------------------------------------------------
!> DINTDY on the built-in solver: derivatives of order K at T from YH.
subroutine dintdy(t,k,yh,nyh,dky,iflag)
    real(wp), intent(in) :: t                   !! the value of t at which the derivatives are wanted (within
                                                !! the last step)
    integer, intent(in) :: k                    !! the order of the derivative (0 to the current order NQCUR)
    integer, intent(in) :: nyh                  !! the leading dimension of YH (NEQ)
    real(wp), intent(in) :: yh(nyh,*)           !! the Nordsieck history array (at RWORK(21) of the driver)
    real(wp), intent(inout) :: dky(*)           !! the K-th derivative of y at T
    integer, intent(inout) :: iflag             !! 0 on success; -1 if K is illegal, -2 if T is illegal
    call core_dintdy(legacy,t,k,yh,nyh,dky,iflag)
end subroutine dintdy

!-----------------------------------------------------------------------
!> DSRCOM: save (JOB = 1) or restore (JOB = 2) the state of the built-in solver.
subroutine dsrcom(rsav,isav,job)
    real(wp), intent(inout) :: rsav(*)          !! the real data of the saved state
    integer, intent(inout) :: isav(*)           !! the integer data of the saved state
    integer, intent(in) :: job                  !! 1 to save the state, 2 to restore it
    call state_dsrcom(legacy,rsav,isav,job)
end subroutine dsrcom

!-----------------------------------------------------------------------
!> DSRCMA: save (JOB = 1) or restore (JOB = 2) the state of the built-in solver.
subroutine dsrcma(rsav,isav,job)
    real(wp), intent(inout) :: rsav(*)          !! the real data of the saved state
    integer, intent(inout) :: isav(*)           !! the integer data of the saved state
    integer, intent(in) :: job                  !! 1 to save the state, 2 to restore it
    call state_dsrcma(legacy,rsav,isav,job)
end subroutine dsrcma

!-----------------------------------------------------------------------
!> DSRCAR: save (JOB = 1) or restore (JOB = 2) the state of the built-in solver.
subroutine dsrcar(rsav,isav,job)
    real(wp), intent(inout) :: rsav(*)          !! the real data of the saved state
    integer, intent(inout) :: isav(*)           !! the integer data of the saved state
    integer, intent(in) :: job                  !! 1 to save the state, 2 to restore it
    call state_dsrcar(legacy,rsav,isav,job)
end subroutine dsrcar

!-----------------------------------------------------------------------
!> DSRCMS: save (JOB = 1) or restore (JOB = 2) the state of the built-in solver.
subroutine dsrcms(rsav,isav,job)
    real(wp), intent(inout) :: rsav(*)          !! the real data of the saved state
    integer, intent(inout) :: isav(*)           !! the integer data of the saved state
    integer, intent(in) :: job                  !! 1 to save the state, 2 to restore it
    call state_dsrcms(legacy,rsav,isav,job)
end subroutine dsrcms

!-----------------------------------------------------------------------
!> Whether the built-in solver prints its messages (MFLAG = 1, the default)
!! or not (0). (Each solver object has its own setting, mesflg.)
subroutine xsetf(mflag)
    integer, intent(in) :: mflag                !! print the messages (1, the default) or not (0)
    if (mflag == 0 .or. mflag == 1) legacy%mesflg = mflag
end subroutine xsetf

!-----------------------------------------------------------------------
!> The unit the built-in solver prints its messages on (LUN > 0; default:
!! the standard output).
subroutine xsetun(lun)
    integer, intent(in) :: lun                  !! the unit number (> 0)
    if (lun > 0) legacy%lunit = lun
end subroutine xsetun

!-----------------------------------------------------------------------
!> Write a message, as the built-in solver writes them (it never stops the
!! program).
subroutine xerrwd(msg, nmes, nerr, level, ni, i1, i2, nr, r1, r2)
    character(len=*), intent(in) :: msg         !! the message
    integer, intent(in) :: nmes                 !! (the length of the message: unused)
    integer, intent(in) :: nerr                 !! (the error number: unused)
    integer, intent(in) :: level                !! a warning (0), an error (1) or a fatal error (2)
    integer, intent(in) :: ni                   !! the number of integers (0, 1, 2)
    integer, intent(in) :: i1                   !! the first integer
    integer, intent(in) :: i2                   !! the second integer
    integer, intent(in) :: nr                   !! the number of reals (0, 1, 2)
    real(wp), intent(in) :: r1                  !! the first real
    real(wp), intent(in) :: r2                  !! the second real
    call legacy%xerrwd(msg, nmes, nerr, level, ni, i1, i2, nr, r1, r2)
end subroutine xerrwd

!-----------------------------------------------------------------------
!> The integer work space of the built-in solver's DLSODES or DLSODIS: what
!! the original code kept in RWORK(21:) (LRAT integers per real), where
!! IWORK(23) and IWORK(24) point to the structure descriptors IAN and JAN.
function sparse_iwork() result(iwk)
    integer, allocatable :: iwk(:)
    if (allocated(legacy%dlss%iwk)) then
        iwk = legacy%dlss%iwk
    else
        allocate (iwk(0))
    end if
end function sparse_iwork

!-----------------------------------------------------------------------
!> DSRCPK: save (JOB = 1) or restore (JOB = 2) the state of the built-in solver.
subroutine dsrcpk(rsav,isav,job)
    real(wp), intent(inout) :: rsav(*)          !! the real data of the saved state
    integer, intent(inout) :: isav(*)           !! the integer data of the saved state
    integer, intent(in) :: job                  !! 1 to save the state, 2 to restore it
    call state_dsrcpk(legacy,rsav,isav,job)
end subroutine dsrcpk

!-----------------------------------------------------------------------
!> DSRCKR: save (JOB = 1) or restore (JOB = 2) the state of the built-in solver.
subroutine dsrckr(rsav,isav,job)
    real(wp), intent(inout) :: rsav(*)          !! the real data of the saved state
    integer, intent(inout) :: isav(*)           !! the integer data of the saved state
    integer, intent(in) :: job                  !! 1 to save the state, 2 to restore it
    call state_dsrckr(legacy,rsav,isav,job)
end subroutine dsrckr

end module odepack_legacy
