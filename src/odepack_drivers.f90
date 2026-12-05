!> The nine ODEPACK drivers, with their original calling sequences.
module odepack_drivers
use odepack_kinds, only: wp
use odepack_interfaces
use odepack_linalg
use odepack_sparse
use odepack_state
use odepack_norms
use odepack_core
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

!> DINTDY for this solver: derivatives of order K of the solution at T,
!! from the history array YH (see dintdy).
recursive subroutine solver_dintdy(me, t, k, yh, nyh, dky, iflag)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    real(wp), intent(in) :: t
    integer, intent(in) :: k
    integer, intent(in) :: nyh
    real(wp), intent(in) :: yh(nyh,*)
    real(wp), intent(inout) :: dky(*)
    integer, intent(inout) :: iflag
    call dintdy(me, t, k, yh, nyh, dky, iflag)
end subroutine solver_dintdy

!> DLSODE for this solver (the original calling sequence).
recursive subroutine solver_dlsode(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,mf)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    external :: f, jac
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: mf
    integer :: neq(*), iwork(liw)
    real(wp) :: y(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_f => f
    me%user_ode_jac => jac
    call dlsode(me,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine solver_dlsode

!> DLSODA for this solver (the original calling sequence).
recursive subroutine solver_dlsoda(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,jt)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    external :: f, jac
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: jt
    integer :: neq(*), iwork(liw)
    real(wp) :: y(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_f => f
    me%user_ode_jac => jac
    call dlsoda(me,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jt)
end subroutine solver_dlsoda

!> DLSODAR for this solver (the original calling sequence).
recursive subroutine solver_dlsodar(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,jt,g,ng,jroot)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    external :: f, jac, g
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: jt
    integer, intent(in) :: ng
    integer :: neq(*), iwork(liw)
    integer, intent(inout) :: jroot(*)
    real(wp) :: y(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_f => f
    me%user_ode_jac => jac
    me%user_ode_g => g
    call dlsodar(me,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jt,ng,jroot)
end subroutine solver_dlsodar

!> DLSODES for this solver (the original calling sequence).
recursive subroutine solver_dlsodes(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,mf)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    external :: f, jac
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: mf
    integer :: neq(*)
    integer, intent(inout) :: iwork(liw)
    real(wp) :: y(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_f => f
    me%user_lsodes_jac => jac
    call dlsodes(me,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine solver_dlsodes

!> DLSODI for this solver (the original calling sequence).
recursive subroutine solver_dlsodi(me, res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    external :: res, adda, jac
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: mf
    integer :: neq(*), iwork(liw)
    real(wp) :: y(*), ydoti(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_res => res
    me%user_lsodi_adda => adda
    me%user_lsodi_jac => jac
    call dlsodi(me,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine solver_dlsodi

!> DLSODIS for this solver (the original calling sequence).
recursive subroutine solver_dlsodis(me, res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    external :: res, adda, jac
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: mf
    integer :: neq(*)
    integer, intent(inout) :: iwork(liw)
    real(wp) :: y(*), ydoti(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_res => res
    me%user_lsodis_adda => adda
    me%user_lsodis_jac => jac
    call dlsodis(me,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine solver_dlsodis

!> DLSOIBT for this solver (the original calling sequence).
recursive subroutine solver_dlsoibt(me, res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    external :: res, adda, jac
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: mf
    integer :: neq(*), iwork(liw)
    real(wp) :: y(*), ydoti(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_res => res
    me%user_lsoibt_adda => adda
    me%user_lsoibt_jac => jac
    call dlsoibt(me,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine solver_dlsoibt

!> DLSODPK for this solver (the original calling sequence).
recursive subroutine solver_dlsodpk(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,psol,mf)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    external :: f, jac, psol
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: mf
    integer :: neq(*), iwork(liw)
    real(wp) :: y(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_f => f
    me%user_lsodpk_jac => jac
    me%user_krylov_psol => psol
    call dlsodpk(me,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine solver_dlsodpk

!> DLSODKR for this solver (the original calling sequence).
recursive subroutine solver_dlsodkr(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,psol,mf,g,ng,jroot)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    external :: f, jac, psol, g
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: mf
    integer, intent(in) :: ng
    integer :: neq(*), iwork(liw)
    integer, intent(inout) :: jroot(*)
    real(wp) :: y(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call me%clear_messages()   ! (only the messages of this call are kept)
    me%user_ode_f => f
    me%user_lsodkr_jac => jac
    me%user_krylov_psol => psol
    me%user_ode_g => g
    call dlsodkr(me,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf,ng,jroot)
end subroutine solver_dlsodkr
!----------------------------------------------------------------------------------------------------------------------------------!
!==================================================================================================================================!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!==================================================================================================================================!
!>
!!### Synopsis
!!
!!  _DLSODE_ solves the initial-value problem for stiff or
!!  nonstiff systems of first-order ODE's,
!!```text
!!   dy/dt = f(t,y),   or, in component form,
!!   dy(i)/dt = f(i) = f(i,t,y(1),y(2),...,y(N)),  i=1,...,N.
!!```
!!
!!  **NOTE**: The "Usage" and "Arguments" sections treat only a subset of
!!  available options, in condensed fashion.  The options
!!  covered and the information supplied will support most
!!  standard uses of DLSODE.
!!
!!  For more sophisticated uses, full details on all options are
!!  given in the concluding section, headed "Long Description."
!!  A synopsis of the DLSODE Long Description is provided at the
!!  beginning of that section; general topics covered are:
!!
!!  + Elements of the call sequence; optional input and output
!!  + Optional supplemental routines in the DLSODE package
!!  + internal COMMON block
!!
!!------------------------------------------------------------------------
!!### Usage
!!  Communication between the user and the DLSODE package, for normal
!!  situations, is summarized here.  This summary describes a subset
!!  of the available options.  See "Long Description" for complete
!!  details, including optional communication, nonstandard options,
!!  and instructions for special situations.
!!
!!  A sample program is given in the "Examples" section.
!!
!!  Refer to the argument descriptions for the definitions of the
!!  quantities that appear in the following sample declarations.
!!
!!  For MF = 10,
!!```fortran
!!        PARAMETER  (LRW = 20 + 16*NEQ,           LIW = 20)
!!```
!!  For MF = 21 or 22,
!!```fortran
!!        PARAMETER  (LRW = 22 +  9*NEQ + NEQ**2,  LIW = 20 + NEQ)
!!```
!!  For MF = 24 or 25,
!!```fortran
!!        PARAMETER  (LRW = 22 + 10*NEQ + (2*ML+MU)*NEQ,
!!       &                                         LIW = 20 + NEQ)
!!
!!        EXTERNAL F, JAC
!!        INTEGER  NEQ, ITOL, ITASK, ISTATE, IOPT, LRW, IWORK(LIW),
!!       &         LIW, MF
!!        DOUBLE PRECISION Y(NEQ), T, TOUT, RTOL, ATOL(ntol), RWORK(LRW)
!!
!!        CALL DLSODE (F, NEQ, Y, T, TOUT, ITOL, RTOL, ATOL, ITASK,
!!       &            ISTATE, IOPT, RWORK, LRW, IWORK, LIW, JAC, MF)
!!```
!!### Arguments
!!
!! F (external)
!!
!! ; Name of subroutine for right-hand-side vector f.
!! This name must be declared EXTERNAL in calling
!! program.  The form of F must be:
!!```fortran
!!     SUBROUTINE  F (NEQ, T, Y, YDOT)
!!     INTEGER  NEQ
!!     DOUBLE PRECISION  T, Y(*), YDOT(*)
!!```
!! The inputs are NEQ, T, Y.  F is to set
!!```text
!!      YDOT(i) = f(i,T,Y(1),Y(2),...,Y(NEQ)), i = 1, ..., NEQ .
!!```
!!
!! NEQ (intent IN)
!!
!! : Number of first-order ODE's.
!!
!! Y (intent INOUT)
!!
!! : Array of values of the y(t) vector, of length NEQ.
!!
!! Input:  For the first call, Y should contain the
!!         values of y(t) at t = T. (Y is an input
!!         variable only if ISTATE = 1.)
!!
!! Output: On return, Y will contain the values at the
!!         new t-value.
!!
!! T (intent INOUT)
!!
!! : Value of the independent variable.  On return it
!! will be the current value of t (normally TOUT).
!!
!! TOUT  (intent IN)
!!
!! : Next point where output is desired (.NE. T).
!!
!! ITOL  (intent IN)
!!
!! : 1 or 2 according as ATOL (below) is a scalar or
!! an array.
!!
!! RTOL  (intent IN)
!!
!! : Relative tolerance parameter (scalar).
!!
!! ATOL  (intent IN)
!!
!! : Absolute tolerance parameter (scalar or array).
!!```text
!!    If ITOL = 1, ATOL need not be dimensioned.
!!    If ITOL = 2, ATOL must be dimensioned at least NEQ.
!!```
!!
!! The estimated local error in Y(i) will be controlled
!! so as to be roughly less (in magnitude) than
!!```text
!!    EWT(i) = RTOL*ABS(Y(i)) + ATOL     if ITOL = 1, or
!!    EWT(i) = RTOL*ABS(Y(i)) + ATOL(i)  if ITOL = 2.
!!```
!!
!! Thus the local error test passes if, in each
!! component, either the absolute error is less than
!! ATOL (or ATOL(i)), or the relative error is less
!! than RTOL.
!!
!! Use RTOL = 0.0 for pure absolute error control, and
!! use ATOL = 0.0 (or ATOL(i) = 0.0) for pure relative
!! error control.  Caution:  Actual (global) errors may
!! exceed these local tolerances, so choose them
!! conservatively.
!!
!! ITASK (intent IN)
!!
!! : Flag indicating the task DLSODE is to perform.
!! Use ITASK = 1 for normal computation of output
!! values of y at t = TOUT.
!!
!! ISTATE (intent INOUT)
!!
!! : Index used for input and output to specify the state
!! of the calculation.
!!
!! Input:
!!
!!  value | description
!! ------ | -----------
!!      1 | This is the first call for a problem.
!!      2 | This is a subsequent call.
!!
!! Output:
!!
!!  value | description
!! ------ | -----------
!!      1 | Nothing was done, because TOUT was equal to T.
!!      2 | DLSODE was successful (otherwise, negative).
!!        | Note that ISTATE need not be modified after a
!!        | successful return.
!!     -1 | Excess work done on this call (perhaps wrong
!!        | MF).
!!     -2 | Excess accuracy requested (tolerances too
!!        | small).
!!     -3 | Illegal input detected (see printed message).
!!     -4 | Repeated error test failures (check all
!!        | inputs).
!!     -5 | Repeated convergence failures (perhaps bad
!!        | Jacobian supplied or wrong choice of MF or
!!        | tolerances).
!!     -6 | Error weight became zero during problem
!!        | (solution component i vanished, and ATOL or
!!        | ATOL(i) = 0.).
!!
!! IOPT (intent IN)
!!
!! : Flag indicating whether optional inputs are used:
!!
!!  value | description
!!  ----- | -----------
!!      0 | No.
!!      1 | Yes.  (See "Optional inputs" under "Long
!!        | Description," Part 1.)
!!
!! RWORK (WORK)
!!
!! : Real work array of length at least:
!!```text
!!       20 + 16*NEQ                    for MF = 10,
!!       22 +  9*NEQ + NEQ**2           for MF = 21 or 22,
!!       22 + 10*NEQ + (2*ML + MU)*NEQ  for MF = 24 or 25.
!!```
!!
!! LRW (intent IN)
!!
!! : Declared length of RWORK (in user's DIMENSION
!! statement).
!!
!! IWORK (WORK)
!!
!! : Integer work array of length at least:
!!```text
!!       20        for MF = 10,
!!       20 + NEQ  for MF = 21, 22, 24, or 25.
!!```
!!
!! If MF = 24 or 25, input in IWORK(1),IWORK(2) the
!! lower and upper Jacobian half-bandwidths ML,MU.
!!
!! On return, IWORK contains information that may be
!! of interest to the user:
!!
!!  Name  | Location  | Meaning
!!  ----- | --------- | -----------------------------------------
!!  NST   | IWORK(11) | Number of steps taken for the problem so
!!        |           | far.
!!  NFE   | IWORK(12) | Number of f evaluations for the problem
!!        |           | so far.
!!  NJE   | IWORK(13) | Number of Jacobian evaluations (and of
!!        |           | matrix LU decompositions) for the problem
!!        |           | so far.
!!  NQU   | IWORK(14) | Method order last used (successfully).
!!  LENRW | IWORK(17) | Length of RWORK actually required.  This
!!        |           | is defined on normal returns and on an
!!        |           | illegal input return for insufficient
!!        |           | storage.
!!  LENIW | IWORK(18) | Length of IWORK actually required.  This
!!        |           | is defined on normal returns and on an
!!        |           | illegal input return for insufficient
!!        |           | storage.
!!
!! LIW (intent IN)
!!
!! : Declared length of IWORK (in user's DIMENSION
!! statement).
!!
!! JAC (external)
!!
!! : Name of subroutine for Jacobian matrix (MF =
!! 21 or 24).  If used, this name must be declared
!! EXTERNAL in calling program.  If not used, pass a
!! dummy name.  The form of JAC must be:
!!```fortran
!!    SUBROUTINE JAC (NEQ, T, Y, ML, MU, PD, NROWPD)
!!    INTEGER  NEQ, ML, MU, NROWPD
!!    DOUBLE PRECISION  T, Y(*), PD(NROWPD,*)
!!```
!!
!! See item c, under "Description" below for more
!! information about JAC.
!!
!! MF (intent IN)
!!
!! : Method flag.  Standard values are:
!!
!!   value | definition
!!   ----- | ----------
!!      10 | Nonstiff (Adams) method, no Jacobian used.
!!      21 | Stiff (BDF) method, user-supplied full Jacobian.
!!      22 | Stiff method, internally generated full
!!         | Jacobian.
!!      24 | Stiff method, user-supplied banded Jacobian.
!!      25 | Stiff method, internally generated banded
!!         | Jacobian.
!!
!!### Long Description
!!   DLSODE solves the initial value problem for stiff or nonstiff
!!   systems of first-order ODE's,
!!```text
!!        dy/dt = f(t,y) ,
!!```
!!   or, in component form,
!!```text
!!        dy(i)/dt = f(i) = f(i,t,y(1),y(2),...,y(NEQ))
!!                                                  (i = 1, ..., NEQ) .
!!```
!!   DLSODE is a package based on the GEAR and GEARB packages, and on
!!   the October 23, 1978, version of the tentative ODEPACK user
!!   interface standard, with minor modifications.
!!
!!   The steps in solving such a problem are as follows.
!!
!!   **(a)** First write a subroutine of the form
!!```fortran
!!           SUBROUTINE  F (NEQ, T, Y, YDOT)
!!           INTEGER  NEQ
!!           DOUBLE PRECISION  T, Y(*), YDOT(*)
!!```
!!   which supplies the vector function f by loading YDOT(i) with
!!   f(i).
!!
!!   **(b)** Next determine (or guess) whether or not the problem is stiff.
!!   Stiffness occurs when the Jacobian matrix df/dy has an
!!   eigenvalue whose real part is negative and large in magnitude
!!   compared to the reciprocal of the t span of interest.  If the
!!   problem is nonstiff, use method flag MF = 10.  If it is stiff,
!!   there are four standard choices for MF, and DLSODE requires the
!!   Jacobian matrix in some form.  This matrix is regarded either
!!   as full (MF = 21 or 22), or banded (MF = 24 or 25).  In the
!!   banded case, DLSODE requires two half-bandwidth parameters ML
!!   and MU. These are, respectively, the widths of the lower and
!!   upper parts of the band, excluding the main diagonal.  Thus the
!!   band consists of the locations (i,j) with
!!
!!           i - ML <= j <= i + MU ,
!!
!!   and the full bandwidth is ML + MU + 1 .
!!
!!   **(c)** If the problem is stiff, you are encouraged to supply the
!!   Jacobian directly (MF = 21 or 24), but if this is not feasible,
!!   DLSODE will compute it internally by difference quotients (MF =
!!   22 or 25).  If you are supplying the Jacobian, write a
!!   subroutine of the form
!!```fortran
!!           SUBROUTINE  JAC (NEQ, T, Y, ML, MU, PD, NROWPD)
!!           INTEGER  NEQ, ML, MU, NRWOPD
!!           DOUBLE PRECISION  T, Y(*), PD(NROWPD,*)
!!```
!!   which provides df/dy by loading PD as follows:
!!     - For a full Jacobian (MF = 21), load PD(i,j) with df(i)/dy(j),
!!       the partial derivative of f(i) with respect to y(j).  (Ignore
!!       the ML and MU arguments in this case.)
!!     - For a banded Jacobian (MF = 24), load PD(i-j+MU+1,j) with
!!          df(i)/dy(j); i.e., load the diagonal lines of df/dy into the
!!       rows of PD from the top down.
!!     - In either case, only nonzero elements need be loaded.
!!
!!   **(d)** Write a main program that calls subroutine DLSODE once for each
!!   point at which answers are desired.  This should also provide
!!   for possible use of logical unit 6 for output of error messages
!!   by DLSODE.
!!
!!   Before the first call to DLSODE, set ISTATE = 1, set Y and T to
!!   the initial values, and set TOUT to the first output point.  To
!!   continue the integration after a successful return, simply
!!   reset TOUT and call DLSODE again.  No other parameters need be
!!   reset.
!!
!!### Examples
!!   The following is a simple example problem, with the coding needed
!!   for its solution by DLSODE. The problem is from chemical kinetics,
!!   and consists of the following three rate equations:
!!```text
!!        dy1/dt = -.04*y1 + 1.E4*y2*y3
!!        dy2/dt = .04*y1 - 1.E4*y2*y3 - 3.E7*y2**2
!!        dy3/dt = 3.E7*y2**2
!!```
!!   on the interval from t = 0.0 to t = 4.E10, with initial conditions
!!   y1 = 1.0, y2 = y3 = 0. The problem is stiff.
!!
!!   The following coding solves this problem with DLSODE, using
!!   MF = 21 and printing results at t = .4, 4., ..., 4.E10.  It uses
!!   ITOL = 2 and ATOL much smaller for y2 than for y1 or y3 because y2
!!   has much smaller values.  At the end of the run, statistical
!!   quantities of interest are printed.
!!
!!```fortran
!!program dlsode_ex
!!use m_odepack
!!implicit none
!!external fex
!!external jex
!!
!!integer,parameter            ::  dp=kind(0.0d0)
!!real(kind=dp),dimension(3)   ::  atol,y
!!integer                      ::  iopt,iout,istate,itask,itol,liw,lrw,mf,neq
!!integer,dimension(23)        ::  iwork
!!real(kind=dp)                ::  rtol,t,tout
!!real(kind=dp),dimension(58)  ::  rwork
!!
!!   neq = 3
!!   y(1) = 1.D0
!!   y(2) = 0.D0
!!   y(3) = 0.D0
!!   t = 0.D0
!!   tout = .4D0
!!   itol = 2
!!   rtol = 1.D-4
!!   atol(1) = 1.D-6
!!   atol(2) = 1.D-10
!!   atol(3) = 1.D-6
!!   itask = 1
!!   istate = 1
!!   iopt = 0
!!   lrw = 58
!!   liw = 23
!!   mf = 21
!!   do iout = 1,12
!!      call dlsode(fex,[neq],y,t,tout,itol,[rtol],atol,itask,istate,iopt,   &
!!                & rwork,lrw,iwork,liw,jex,mf)
!!      write (6,99010) t,y(1),y(2),y(3)
!!   99010 format (' At t =',d12.4,'   y =',3D14.6)
!!      if ( istate<0 ) then
!!         write (6,99020) istate
!!   99020 format (///' Error halt.. ISTATE =',i3)
!!         stop 1
!!      else
!!         tout = tout*10.D0
!!      endif
!!   enddo
!!   write (6,99030) iwork(11),iwork(12),iwork(13)
!!   99030 format (/' No. steps =',i4,',  No. f-s =',i4,',  No. J-s =',i4)
!!
!!end program dlsode_ex
!!
!!subroutine fex(Neq,T,Y,Ydot)
!!implicit none
!!integer,parameter                         ::  dp=kind(0.0d0)
!!
!!integer                                   ::  Neq
!!real(kind=dp)                             ::  T
!!real(kind=dp),intent(in),dimension(3)     ::  Y
!!real(kind=dp),intent(inout),dimension(3)  ::  Ydot
!!
!!   Ydot(1) = -.04D0*Y(1) + 1.D4*Y(2)*Y(3)
!!   Ydot(3) = 3.D7*Y(2)*Y(2)
!!   Ydot(2) = -Ydot(1) - Ydot(3)
!!end subroutine fex
!!
!!subroutine jex(Neq,T,Y,Ml,Mu,Pd,Nrpd)
!!implicit none
!!
!!integer,parameter                              ::  dp=kind(0.0d0)
!!integer                                        ::  Neq
!!real(kind=dp)                                  ::  T
!!real(kind=dp),intent(in),dimension(3)          ::  Y
!!integer                                        ::  Ml
!!integer                                        ::  Mu
!!real(kind=dp),intent(inout),dimension(Nrpd,3)  ::  Pd
!!integer,intent(in)                             ::  Nrpd
!!
!!   Pd(1,1) = -.04D0
!!   Pd(1,2) = 1.D4*Y(3)
!!   Pd(1,3) = 1.D4*Y(2)
!!   Pd(2,1) = .04D0
!!   Pd(2,3) = -Pd(1,3)
!!   Pd(3,2) = 6.D7*Y(2)
!!   Pd(2,2) = -Pd(1,2) - Pd(3,2)
!!end subroutine jex
!!```
!!
!!   The output from this program (on a Cray-1 in single precision)
!!   is as follows.
!!```text
!!     At t =  4.0000e-01   y =  9.851726e-01  3.386406e-05  1.479357e-02
!!     At t =  4.0000e+00   y =  9.055142e-01  2.240418e-05  9.446344e-02
!!     At t =  4.0000e+01   y =  7.158050e-01  9.184616e-06  2.841858e-01
!!     At t =  4.0000e+02   y =  4.504846e-01  3.222434e-06  5.495122e-01
!!     At t =  4.0000e+03   y =  1.831701e-01  8.940379e-07  8.168290e-01
!!     At t =  4.0000e+04   y =  3.897016e-02  1.621193e-07  9.610297e-01
!!     At t =  4.0000e+05   y =  4.935213e-03  1.983756e-08  9.950648e-01
!!     At t =  4.0000e+06   y =  5.159269e-04  2.064759e-09  9.994841e-01
!!     At t =  4.0000e+07   y =  5.306413e-05  2.122677e-10  9.999469e-01
!!     At t =  4.0000e+08   y =  5.494530e-06  2.197825e-11  9.999945e-01
!!     At t =  4.0000e+09   y =  5.129458e-07  2.051784e-12  9.999995e-01
!!     At t =  4.0000e+10   y = -7.170603e-08 -2.868241e-13  1.000000e+00
!!
!!     No. steps = 330,  No. f-s = 405,  No. J-s = 69
!!```
!!
!!#### Accuracy:
!!   The accuracy of the solution depends on the choice of tolerances
!!   RTOL and ATOL.  Actual (global) errors may exceed these local
!!   tolerances, so choose them conservatively.
!!
!!#### Cautions:
!!   The work arrays should not be altered between calls to DLSODE for
!!   the same problem, except possibly for the conditional and optional
!!   inputs.
!!
!!#### Portability:
!!   Since NEQ is dimensioned inside DLSODE, some compilers may object
!!   to a call to DLSODE with NEQ a scalar variable.  In this event,
!!   use DIMENSION NEQ(1).  Similar remarks apply to RTOL and ATOL.
!!
!!   Note to Cray users:
!!   For maximum efficiency, use the CFT77 compiler.  Appropriate
!!   compiler optimization directives have been inserted for CFT77.
!!
!!#### Reference:
!!   Alan C. Hindmarsh, "ODEPACK, A Systematized Collection of ODE
!!   Solvers," in Scientific Computing, R. S. Stepleman, et al., Eds.
!!   (North-Holland, Amsterdam, 1983), pp. 55-64.
!!
!!### Long Description:
!!   The following complete description of the user interface to
!!   DLSODE consists of four parts:
!!
!!   1.  The call sequence to subroutine DLSODE, which is a driver
!!       routine for the solver.  This includes descriptions of both
!!       the call sequence arguments and user-supplied routines.
!!       Following these descriptions is a description of optional
!!       inputs available through the call sequence, and then a
!!       description of optional outputs in the work arrays.
!!
!!   2.  Descriptions of other routines in the DLSODE package that may
!!       be (optionally) called by the user.  These provide the ability
!!       to alter error message handling, save and restore the internal
!!       COMMON, and obtain specified derivatives of the solution y(t).
!!
!!   3.  Descriptions of COMMON block to be declared in overlay or
!!       similar environments, or to be saved when doing an interrupt
!!       of the problem and continued solution later.
!!
!!   4.  Description of two routines in the DLSODE package, either of
!!       which the user may replace with his own version, if desired.
!!       These relate to the measurement of errors.
!!
!!
!!### Part 1.  Call Sequence
!!
!!#### Arguments
!!
!!  The call sequence parameters used for input only are
!!
!!     F, NEQ, TOUT, ITOL, RTOL, ATOL, ITASK, IOPT, LRW, LIW, JAC, MF,
!!
!!  and those used for both input and output are
!!
!!     Y, T, ISTATE.
!!
!!  The work arrays RWORK and IWORK are also used for conditional and
!!  optional inputs and optional outputs.  (The term output here
!!  refers to the return from subroutine DLSODE to the user's calling
!!  program.)
!!
!!  The legality of input parameters will be thoroughly checked on the
!!  initial call for the problem, but not checked thereafter unless a
!!  change in input parameters is flagged by ISTATE = 3 on input.
!!
!!  The descriptions of the call arguments are as follows.
!!
!!  F
!!
!!  : name of the user-supplied subroutine defining the ODE
!!  system.  The system must be put in the first-order form
!!  dy/dt = f(t,y), where f is a vector-valued function of
!!  the scalar t and the vector y. Subroutine F is to compute
!!  the function f. It is to have the form
!!```fortran
!!                SUBROUTINE F (NEQ, T, Y, YDOT)
!!                DOUBLE PRECISION  T, Y(*), YDOT(*)
!!```
!!  where NEQ, T, and Y are input, and the array YDOT =
!!  f(T,Y) is output.  Y and YDOT are arrays of length NEQ.
!!  Subroutine F should not alter Y(1),...,Y(NEQ).  F must be
!!  declared EXTERNAL in the calling program.
!!
!!  Subroutine F may access user-defined quantities in
!!  NEQ(2),... and/or in Y(NEQ(1)+1),..., if NEQ is an array
!!  (dimensioned in F) and/or Y has length exceeding NEQ(1).
!!  See the descriptions of NEQ and Y below.
!!
!!  If quantities computed in the F routine are needed
!!  externally to DLSODE, an extra call to F should be made
!!  for this purpose, for consistent and accurate results.
!!  If only the derivative dy/dt is needed, use DINTDY
!!  instead.
!!
!!  NEQ
!!
!!  : size of the ODE system (number of first-order
!!  ordinary differential equations).  Used only for input.
!!  NEQ may be decreased, but not increased, during the
!!  problem.  If NEQ is decreased (with ISTATE = 3 on input),
!!  the remaining components of Y should be left undisturbed,
!!  if these are to be accessed in F and/or JAC.
!!
!!  Normally, NEQ is a scalar, and it is generally referred
!!  to as a scalar in this user interface description.
!!  However, NEQ may be an array, with NEQ(1) set to the
!!  system size.  (The DLSODE package accesses only NEQ(1).)
!!  In either case, this parameter is passed as the NEQ
!!  argument in all calls to F and JAC.  Hence, if it is an
!!  array, locations NEQ(2),... may be used to store other
!!  integer data and pass it to F and/or JAC.  Subroutines
!!  F and/or JAC must include NEQ in a DIMENSION statement
!!  in that case.
!!
!!  Y
!!
!!  : real array for the vector of dependent variables, of
!!  length NEQ or more.  Used for both input and output on
!!  the first call (ISTATE = 1), and only for output on
!!  other calls.  On the first call, Y must contain the
!!  vector of initial values.  On output, Y contains the
!!  computed solution vector, evaluated at T. If desired,
!!  the Y array may be used for other purposes between
!!  calls to the solver.
!!
!!  This array is passed as the Y argument in all calls to F
!!  and JAC.  Hence its length may exceed NEQ, and locations
!!  Y(NEQ+1),... may be used to store other real data and
!!  pass it to F and/or JAC.  (The DLSODE package accesses
!!  only Y(1),...,Y(NEQ).)
!!
!!  T
!!
!!  : independent variable.  On input, T is used only on
!!  the first call, as the initial point of the integration.
!!  On output, after each call, T is the value at which a
!!  computed solution Y is evaluated (usually the same as
!!  TOUT).  On an error return, T is the farthest point
!!  reached.
!!
!!  TOUT
!!
!!  : next value of T at which a computed solution is
!!  desired.  Used only for input.
!!
!!  When starting the problem (ISTATE = 1), TOUT may be equal
!!  to T for one call, then should not equal T for the next
!!  call.  For the initial T, an input value of TOUT .NE. T
!!  is used in order to determine the direction of the
!!  integration (i.e., the algebraic sign of the step sizes)
!!  and the rough scale of the problem.  Integration in
!!  either direction (forward or backward in T) is permitted.
!!
!!  If ITASK = 2 or 5 (one-step modes), TOUT is ignored
!!  after the first call (i.e., the first call with
!!  TOUT .NE. T).  Otherwise, TOUT is required on every call.
!!
!!  If ITASK = 1, 3, or 4, the values of TOUT need not be
!!  monotone, but a value of TOUT which backs up is limited
!!  to the current internal T interval, whose endpoints are
!!  TCUR - HU and TCUR.  (See "Optional Outputs" below for
!!  TCUR and HU.)
!!
!!
!!  ITOL
!!
!!  : indicator for the type of error control.  See
!!  description below under ATOL.  Used only for input.
!!
!!  RTOL
!!
!!  : relative error tolerance parameter, either a scalar or
!!  an array of length NEQ.  See description below under
!!  ATOL.  Input only.
!!
!!  ATOL
!!
!!  : absolute error tolerance parameter, either a scalar or
!!  an array of length NEQ.  Input only.
!!
!!  The input parameters ITOL, RTOL, and ATOL determine the
!!  error control performed by the solver.  The solver will
!!  control the vector e = (e(i)) of estimated local errors
!!  in Y, according to an inequality of the form
!!
!!         rms-norm of ( e(i)/EWT(i) ) <= 1,
!!
!!  where
!!
!!         EWT(i) = RTOL(i)\*ABS(Y(i)) + ATOL(i),
!!
!!  and the rms-norm (root-mean-square norm) here is
!!
!!         rms-norm(v) = SQRT(sum v(i)\*\*2 / NEQ).
!!
!!  Here EWT = (EWT(i)) is a vector of weights which must
!!  always be positive, and the values of RTOL and ATOL
!!  should all be nonnegative.  The following table gives the
!!  types (scalar/array) of RTOL and ATOL, and the
!!  corresponding form of EWT(i).
!!
!!   ITOL  | RTOL   |  ATOL   |  EWT(i)
!!   ----  | ------ |  ------ |  -----------------------------
!!   1     | scalar |  scalar |  RTOL\*ABS(Y(i)) + ATOL
!!   2     | scalar |  array  |  RTOL\*ABS(Y(i)) + ATOL(i)
!!   3     | array  |  scalar |  RTOL(i)\*ABS(Y(i)) + ATOL
!!   4     | array  |  array  |  RTOL(i)\*ABS(Y(i)) + ATOL(i)
!!
!!  When either of these parameters is a scalar, it need not
!!  be dimensioned in the user's calling program.
!!
!!  If none of the above choices (with ITOL, RTOL, and ATOL
!!  fixed throughout the problem) is suitable, more general
!!  error controls can be obtained by substituting
!!  user-supplied routines for the setting of EWT and/or for
!!  the norm calculation.  See Part 4 below.
!!
!!  If global errors are to be estimated by making a repeated
!!  run on the same problem with smaller tolerances, then all
!!  components of RTOL and ATOL (i.e., of EWT) should be
!!  scaled down uniformly.
!!
!!  ITASK
!!
!!  : index specifying the task to be performed.  Input
!!  only.  ITASK has the following values and meanings:
!!
!!   value  | description
!!   ------ | -----------
!!        1 | Normal computation of output values of y(t) at
!!          | t = TOUT (by overshooting and interpolating).
!!        2 | Take one step only and return.
!!        3 | Stop at the first internal mesh point at or beyond
!!          | t = TOUT and return.
!!        4 | Normal computation of output values of y(t) at
!!          | t = TOUT but without overshooting t = TCRIT.  TCRIT
!!          | must be input as RWORK(1).  TCRIT may be equal to or
!!          | beyond TOUT, but not behind it in the direction of
!!          | integration.  This option is useful if the problem
!!          | has a singularity at or beyond t = TCRIT.
!!        5 | Take one step, without passing TCRIT, and return.
!!          | TCRIT must be input as RWORK(1).
!!
!!  Note:  If ITASK = 4 or 5 and the solver reaches TCRIT
!!  (within roundoff), it will return T = TCRIT (exactly) to
!!  indicate this (unless ITASK = 4 and TOUT comes before
!!  TCRIT, in which case answers at T = TOUT are returned
!!  first).
!!
!!  ISTATE
!!
!!  : index used for input and output to specify the state
!!  of the calculation.
!!
!!  On input, the values of ISTATE are as follows:
!!
!!   value  | description
!!   ------ | -----------
!!        1 | This is the first call for the problem
!!          | (initializations will be done).  See "Note" below.
!!        2 | This is not the first call, and the calculation is to
!!          | continue normally, with no change in any input
!!          | parameters except possibly TOUT and ITASK.  (If ITOL,
!!          | RTOL, and/or ATOL are changed between calls with
!!          | ISTATE = 2, the new values will be used but not
!!          | tested for legality.)
!!        3 | This is not the first call, and the calculation is to
!!          | continue normally, but with a change in input
!!          | parameters other than TOUT and ITASK.  Changes are
!!          | allowed in NEQ, ITOL, RTOL, ATOL, IOPT, LRW, LIW, MF,
!!          | ML, MU, and any of the optional inputs except H0.
!!          | (See IWORK description for ML and MU.)
!!
!!  Note:  A preliminary call with TOUT = T is not counted as
!!  a first call here, as no initialization or checking of
!!  input is done.  (Such a call is sometimes useful for the
!!  purpose of outputting the initial conditions.)  Thus the
!!  first call for which TOUT .NE. T requires ISTATE = 1 on
!!  input.
!!
!!  On output, ISTATE has the following values and meanings:
!!
!!   value  | description
!!   ------ | -----------
!!        1 | Nothing was done, as TOUT was equal to T with
!!          | ISTATE = 1 on input.
!!        2 | The integration was performed successfully.
!!       -1 | An excessive amount of work (more than MXSTEP steps)
!!          | was done on this call, before completing the
!!          | requested task, but the integration was otherwise
!!          | successful as far as T. (MXSTEP is an optional input
!!          | and is normally 500.)  To continue, the user may
!!          | simply reset ISTATE to a value >1 and call again (the
!!          | excess work step counter will be reset to 0).  In
!!          | addition, the user may increase MXSTEP to avoid this
!!          | error return; see "Optional Inputs" below.
!!       -2 | Too much accuracy was requested for the precision of
!!          | the machine being used.  This was detected before
!!          | completing the requested task, but the integration
!!          | was successful as far as T. To continue, the
!!          | tolerance parameters must be reset, and ISTATE must
!!          | be set to 3. The optional output TOLSF may be used
!!          | for this purpose.  (Note:  If this condition is
!!          | detected before taking any steps, then an illegal
!!          | input return (ISTATE = -3) occurs instead.)
!!       -3 | Illegal input was detected, before taking any
!!          | integration steps.  See written message for details.
!!          | (Note:  If the solver detects an infinite loop of
!!          | calls to the solver with illegal input, it will cause
!!          | the run to stop.)
!!       -4 | There were repeated error-test failures on one
!!          | attempted step, before completing the requested task,
!!          | but the integration was successful as far as T.  The
!!          | problem may have a singularity, or the input may be
!!          | inappropriate.
!!       -5 | There were repeated convergence-test failures on one
!!          | attempted step, before completing the requested task,
!!          | but the integration was successful as far as T. This
!!          | may be caused by an inaccurate Jacobian matrix, if
!!          | one is being used.
!!       -6 | EWT(i) became zero for some i during the integration.
!!          | Pure relative error control (ATOL(i)=0.0) was
!!          | requested on a variable which has now vanished.  The
!!          | integration was successful as far as T.
!!
!!  Note:  Since the normal output value of ISTATE is 2, it
!!  does not need to be reset for normal continuation.  Also,
!!  since a negative input value of ISTATE will be regarded
!!  as illegal, a negative output value requires the user to
!!  change it, and possibly other inputs, before calling the
!!  solver again.
!!
!!  IOPT
!!
!!  : integer flag to specify whether any optional inputs
!!  are being used on this call.  Input only.  The optional
!!  inputs are listed under a separate heading below.
!!              0   No optional inputs are being used.  Default values
!!                  will be used in all cases.
!!              1   One or more optional inputs are being used.
!!
!!  RWORK
!!
!!  : real working array (double precision).  The length of
!!  RWORK must be at least
!!```text
!!        20 + NYH*(MAXORD + 1) + 3*NEQ + LWM
!!```
!!  where
!!```text
!!          NYH = the initial value of NEQ,
!!       MAXORD = 12 (if METH = 1) or 5 (if METH = 2) (unless a
!!                smaller value is given as an optional input),
!!          LWM = 0           if MITER = 0,
!!          LWM = NEQ**2 + 2  if MITER = 1 or 2,
!!          LWM = NEQ + 2     if MITER = 3, and
!!          LWM = (2*ML + MU + 1)*NEQ + 2
!!                                   if MITER = 4 or 5.
!!          (See the MF description below for METH and MITER.)
!!```
!!
!!  Thus if MAXORD has its default value and NEQ is constant,
!!  this length is:
!!```text
!!              20 + 16*NEQ                    for MF = 10,
!!              22 + 16*NEQ + NEQ**2           for MF = 11 or 12,
!!              22 + 17*NEQ                    for MF = 13,
!!              22 + 17*NEQ + (2*ML + MU)*NEQ  for MF = 14 or 15,
!!              20 +  9*NEQ                    for MF = 20,
!!              22 +  9*NEQ + NEQ**2           for MF = 21 or 22,
!!              22 + 10*NEQ                    for MF = 23,
!!              22 + 10*NEQ + (2*ML + MU)*NEQ  for MF = 24 or 25.
!!```
!!
!!  The first 20 words of RWORK are reserved for conditional
!!  and optional inputs and optional outputs.
!!
!!  The following word in RWORK is a conditional input:
!!
!!  RWORK(1) = TCRIT, the critical value of t which the
!!  solver is not to overshoot.  Required if ITASK
!!  is 4 or 5, and ignored otherwise.  See ITASK.
!!
!!  LRW
!!
!!  : length of the array RWORK, as declared by the user.
!!  (This will be checked by the solver.)
!!
!!  IWORK
!!
!!  : integer work array.  Its length must be at least
!!  20       if MITER = 0 or 3 (MF = 10, 13, 20, 23), or
!!  20 + NEQ otherwise (MF = 11, 12, 14, 15, 21, 22, 24, 25).
!!  (See the MF description below for MITER.)  The first few
!!  words of IWORK are used for conditional and optional
!!  inputs and optional outputs.
!!
!!  The following two words in IWORK are conditional inputs:

!!          IWORK(1) = ML   These are the lower and upper half-
!!          IWORK(2) = MU   bandwidths, respectively, of the banded
!!                          Jacobian, excluding the main diagonal.
!!
!!  The band is defined by the matrix locations
!!  (i,j) with i - ML <= j <= i + MU. ML and MU
!!  must satisfy 0 <= ML,MU <= NEQ - 1. These are
!!  required if MITER is 4 or 5, and ignored
!!  otherwise.  ML and MU may in fact be the band
!!  parameters for a matrix to which df/dy is only
!!  approximately equal.
!!
!!  LIW
!!
!!  : The length of the array IWORK, as declared by the user.
!!  (This will be checked by the solver.)
!!
!!  Note:  The work arrays must not be altered between calls to DLSODE
!!  for the same problem, except possibly for the conditional and
!!  optional inputs, and except for the last 3\*NEQ words of RWORK.
!!  The latter space is used for internal scratch space, and so is
!!  available for use by the user outside DLSODE between calls, if
!!  desired (but not for use by F or JAC).
!!
!!  JAC
!!
!!  : The name of the user-supplied routine (MITER = 1 or 4) to
!!  compute the Jacobian matrix, df/dy, as a function of the
!!  scalar t and the vector y.  (See the MF description below
!!  for MITER.)  It is to have the form
!!```fortran
!!                 SUBROUTINE JAC (NEQ, T, Y, ML, MU, PD, NROWPD)
!!                 DOUBLE PRECISION T, Y(*), PD(NROWPD,*)
!!```
!!  where NEQ, T, Y, ML, MU, and NROWPD are input and the
!!  array PD is to be loaded with partial derivatives
!!  (elements of the Jacobian matrix) on output.  PD must be
!!  given a first dimension of NROWPD.  T and Y have the same
!!  meaning as in subroutine F.
!!
!!  In the full matrix case (MITER = 1), ML and MU are
!!  ignored, and the Jacobian is to be loaded into PD in
!!  columnwise manner, with df(i)/dy(j) loaded into PD(i,j).
!!
!!  In the band matrix case (MITER = 4), the elements within
!!  the band are to be loaded into PD in columnwise manner,
!!  with diagonal lines of df/dy loaded into the rows of PD.
!!  Thus df(i)/dy(j) is to be loaded into PD(i-j+MU+1,j).  ML
!!  and MU are the half-bandwidth parameters (see IWORK).
!!  The locations in PD in the two triangular areas which
!!  correspond to nonexistent matrix elements can be ignored
!!  or loaded arbitrarily, as they are overwritten by DLSODE.
!!
!!  JAC need not provide df/dy exactly. A crude approximation
!!  (possibly with a smaller bandwidth) will do.
!!
!!  In either case, PD is preset to zero by the solver, so
!!  that only the nonzero elements need be loaded by JAC.
!!  Each call to JAC is preceded by a call to F with the same
!!  arguments NEQ, T, and Y. Thus to gain some efficiency,
!!  intermediate quantities shared by both calculations may
!!  be saved in a user COMMON block by F and not recomputed
!!  by JAC, if desired.  Also, JAC may alter the Y array, if
!!  desired.  JAC must be declared EXTERNAL in the calling
!!  program.
!!
!!  Subroutine JAC may access user-defined quantities in
!!  NEQ(2),... and/or in Y(NEQ(1)+1),... if NEQ is an array
!!  (dimensioned in JAC) and/or Y has length exceeding
!!  NEQ(1).  See the descriptions of NEQ and Y above.
!!
!!  MF
!!
!!  : The method flag.  Used only for input.  The legal values
!!  of MF are 10, 11, 12, 13, 14, 15, 20, 21, 22, 23, 24,
!!  and 25.  MF has decimal digits METH and MITER:
!!```text
!!         MF = 10*METH + MITER .
!!```
!!  METH indicates the basic linear multistep method:
!!
!!   value  | description
!!   ------ | -----------
!!        1 | Implicit Adams method.
!!        2 | Method based on backward differentiation formulas
!!          | (BDF's).
!!
!!  MITER indicates the corrector iteration method:
!!
!!   value  | description
!!   ------ | -----------
!!        0 | Functional iteration (no Jacobian matrix is
!!          | involved).
!!        1 | Chord iteration with a user-supplied full (NEQ by
!!          | NEQ) Jacobian.
!!        2 | Chord iteration with an internally generated
!!          | (difference quotient) full Jacobian (using NEQ
!!          | extra calls to F per df/dy value).
!!        3 | Chord iteration with an internally generated
!!          | diagonal Jacobian approximation (using one extra call
!!          | to F per df/dy evaluation).
!!        4 | Chord iteration with a user-supplied banded Jacobian.
!!        5 | Chord iteration with an internally generated banded
!!          | Jacobian (using ML + MU + 1 extra calls to F per
!!          | df/dy evaluation).
!!
!!  If MITER = 1 or 4, the user must supply a subroutine JAC
!!  (the name is arbitrary) as described above under JAC.
!!  For other values of MITER, a dummy argument can be used.
!!
!!#### Optional Inputs
!!
!!  The following is a list of the optional inputs provided for in the
!!  call sequence.  (See also Part 2.)  For each such input variable,
!!  this table lists its name as used in this documentation, its
!!  location in the call sequence, its meaning, and the default value.
!!  The use of any of these inputs requires IOPT = 1, and in that case
!!  all of these inputs are examined.  A value of zero for any of
!!  these optional inputs will cause the default value to be used.
!!  Thus to use a subset of the optional inputs, simply preload
!!  locations 5 to 10 in RWORK and IWORK to 0.0 and 0 respectively,
!!  and then set those of interest to nonzero values.
!!
!!   Name  | Location | Meaning and default value
!!   ------| ---------| -----------------------------------------------
!!   H0    | RWORK(5) | Step size to be attempted on the first step.
!!         |          | The default value is determined by the solver.
!!   HMAX  | RWORK(6) | Maximum absolute step size allowed.  The
!!         |          | default value is infinite.
!!   HMIN  | RWORK(7) | Minimum absolute step size allowed.  The
!!         |          | default value is 0.  (This lower bound is not
!!         |          | enforced on the final step before reaching
!!         |          | TCRIT when ITASK = 4 or 5.)
!!   MAXORD| IWORK(5) | Maximum order to be allowed.  The default value
!!         |          | is 12 if METH = 1, and 5 if METH = 2. (See the
!!         |          | MF description above for METH.)  If MAXORD
!!         |          | exceeds the default value, it will be reduced
!!         |          | to the default value.  If MAXORD is changed
!!         |          | during the problem, it may cause the current
!!         |          | order to be reduced.
!!   MXSTEP| IWORK(6) | Maximum number of (internally defined) steps
!!         |          | allowed during one call to the solver.  The
!!         |          | default value is 500.
!!   MXHNIL| IWORK(7) | Maximum number of messages printed (per
!!         |          | problem) warning that T + H = T on a step
!!         |          | (H = step size).  This must be positive to
!!         |          | result in a nondefault value.  The default
!!         |          | value is 10.
!!
!!#### Optional Outputs
!!
!! As optional additional output from DLSODE, the variables listed
!! below are quantities related to the performance of DLSODE which
!! are available to the user.  These are communicated by way of the
!! work arrays, but also have internal mnemonic names as shown.
!! Except where stated otherwise, all of these outputs are defined on
!! any successful return from DLSODE, and on any return with ISTATE =
!! -1, -2, -4, -5, or -6.  On an illegal input return (ISTATE = -3),
!! they will be unchanged from their existing values (if any), except
!! possibly for TOLSF, LENRW, and LENIW.  On any error return,
!! outputs relevant to the error will be defined, as noted below.
!!
!!  Name  | Location  | Meaning
!!  ----- | --------- | ------------------------------------------------
!!  HU    | RWORK(11) | Step size in t last used (successfully).
!!  HCUR  | RWORK(12) | Step size to be attempted on the next step.
!!  TCUR  | RWORK(13) | Current value of the independent variable which
!!        |           | the solver has actually reached, i.e., the
!!        |           | current internal mesh point in t. On output,
!!        |           | TCUR will always be at least as far as the
!!        |           | argument T, but may be farther (if interpolation
!!        |           | was done).
!!  TOLSF | RWORK(14) | Tolerance scale factor, greater than 1.0,
!!        |           | computed when a request for too much accuracy
!!        |           | was detected (ISTATE = -3 if detected at the
!!        |           | start of the problem, ISTATE = -2 otherwise).
!!        |           | If ITOL is left unaltered but RTOL and ATOL are
!!        |           | uniformly scaled up by a factor of TOLSF for the
!!        |           | next call, then the solver is deemed likely to
!!        |           | succeed.  (The user may also ignore TOLSF and
!!        |           | alter the tolerance parameters in any other way
!!        |           | appropriate.)
!!  NST   | IWORK(11) | Number of steps taken for the problem so far.
!!  NFE   | IWORK(12) | Number of F evaluations for the problem so far.
!!  NJE   | IWORK(13) | Number of Jacobian evaluations (and of matrix LU
!!        |           | decompositions) for the problem so far.
!!  NQU   | IWORK(14) | Method order last used (successfully).
!!  NQCUR | IWORK(15) | Order to be attempted on the next step.
!!  IMXER | IWORK(16) | Index of the component of largest magnitude in
!!        |           | the weighted local error vector ( e(i)/EWT(i) ),
!!        |           | on an error return with ISTATE = -4 or -5.
!!  LENRW | IWORK(17) | Length of RWORK actually required.  This is
!!        |           | defined on normal returns and on an illegal
!!        |           | input return for insufficient storage.
!!  LENIW | IWORK(18) | Length of IWORK actually required.  This is
!!        |           | defined on normal returns and on an illegal
!!        |           | input return for insufficient storage.
!!
!!  The following two arrays are segments of the RWORK array which may
!!  also be of interest to the user as optional outputs.  For each
!!  array, the table below gives its internal name, its base address
!!  in RWORK, and its description.
!!
!!   Name| Base address| Description
!!   ----| ------------| ----------------------------------------------
!!   YH  | 21          | The Nordsieck history array, of size NYH by
!!       |             | (NQCUR + 1), where NYH is the initial value of
!!       |             | NEQ.  For j = 0,1,...,NQCUR, column j + 1 of
!!       |             | YH contains HCUR\*\*j/factorial(j) times the jth
!!       |             | derivative of the interpolating polynomial
!!       |             | currently representing the solution, evaluated
!!       |             | at t = TCUR.
!!   ACOR| LENRW-NEQ+1 | Array of size NEQ used for the accumulated
!!       |             | corrections on each step, scaled on output to
!!       |             | represent the estimated local error in Y on
!!       |             | the last step.  This is the vector e in the
!!       |             | description of the error control.  It is
!!       |             | defined only on successful return from DLSODE.
!!
!!#### Part 2.  Other Callable Routines
!!
!!  The following are optional calls which the user may make to gain
!!  additional capabilities in conjunction with DLSODE.
!!
!!   Form of call              | Function
!!   ------------------------- | ---------------------------------------
!!   CALL XSETUN(LUN)          | Set the logical unit number, LUN, for
!!                             | output of messages from DLSODE, if the
!!                             | default is not desired.  The default
!!                             | value of LUN is 6. This call may be made
!!                             | at any time and will take effect
!!                             | immediately.
!!   CALL XSETF(MFLAG)         | Set a flag to control the printing of
!!                             | messages by DLSODE.  MFLAG = 0 means do
!!                             | not print.  (Danger:  this risks losing
!!                             | valuable information.)  MFLAG = 1 means
!!                             | print (the default).  This call may be
!!                             | made at any time and will take effect
!!                             | immediately.
!!   CALL DSRCOM(RSAV,ISAV,JOB)|  Saves and restores the contents of the
!!                             | internal COMMON blocks used by DLSODE
!!                             | (see Part 3 below).  RSAV must be a
!!                             | real array of length 218 or more, and
!!                             | ISAV must be an integer array of length
!!                             | 37 or more.  JOB = 1 means save COMMON
!!                             | into RSAV/ISAV.  JOB = 2 means restore
!!                             | COMMON from same.  DSRCOM is useful if
!!                             | one is interrupting a run and restarting
!!                             | later, or alternating between two or
!!                             | more problems solved with DLSODE.
!!   CALL DINTDY(,,,,,)        | Provide derivatives of y, of various
!!   (see below)               | orders, at a specified point t, if
!!                             | desired.  It may be called only after a
!!                             | successful return from DLSODE.  Detailed
!!                             | instructions follow.
!!
!!#### Detailed instructions for using DINTDY
!!
!!  The form of the CALL is:
!!
!!        CALL DINTDY (T, K, RWORK(21), NYH, DKY, IFLAG)
!!
!!  The input parameters are:
!!
!!   value    | description
!!   -------- | --------------------------------------------------------
!!   T        | Value of independent variable where answers are
!!            | desired (normally the same as the T last returned by
!!            | DLSODE).  For valid results, T must lie between
!!            | TCUR - HU and TCUR.  (See "Optional Outputs" above
!!            | for TCUR and HU.)
!!   K        | Integer order of the derivative desired.  K must
!!            | satisfy 0 <= K <= NQCUR, where NQCUR is the current
!!            | order (see "Optional Outputs").  The capability
!!            | corresponding to K = 0, i.e., computing y(t), is
!!            | already provided by DLSODE directly.  Since
!!            | NQCUR >= 1, the first derivative dy/dt is always
!!            | available with DINTDY.
!!   RWORK(21)| The base address of the history array YH.
!!   NYH      | Column length of YH, equal to the initial value of NEQ.
!!
!! The output parameters are:
!!
!!   value    | description
!!   -------- | --------------------------------------------------------
!!   DKY      | Real array of length NEQ containing the computed value
!!            | of the Kth derivative of y(t).
!!   IFLAG    | Integer flag, returned as 0 if K and T were legal,
!!            | -1 if K was illegal, and -2 if T was illegal.
!!            | On an error return, a message is also written.
!!
!!#### Part 3.  Save and Restore Current State
!!
!!  If the solution of a given problem by DLSODE is to be interrupted
!!  and then later continued, as when restarting an interrupted run or
!!  alternating between two or more problems, the user should save,
!!  following the return from the last DLSODE call prior to the
!!  interruption, the contents of the call sequence variables and the
!!  internal state values, and later restore these values before the
!!  next DLSODE call for that problem.   In addition, if XSETUN and/or
!!  XSETF was called for non-default handling of error messages, then
!!  these calls must be repeated.  To save and restore the current state
!!  use subroutine DSRCOM (see Part 2 above).
!!
!!
!!#### Part 4.  Optionally Replaceable Solver Routines
!!
!!  Below are descriptions of two routines in the DLSODE package which
!!  relate to the measurement of errors.  Either routine can be
!!  replaced by a user-supplied version, if desired.  However, since
!!  such a replacement may have a major impact on performance, it
!!  should be done only when absolutely necessary, and only with great
!!  caution.  (Note:  The means by which the package version of a
!!  routine is superseded by the user's version may be system-
!!  dependent.)
!!
!!#### DEWSET()
!!
!!  The following subroutine is called just before each internal
!!  integration step, and sets the array of error weights, EWT, as
!!  described under ITOL/RTOL/ATOL above:
!!
!!           SUBROUTINE DEWSET (NEQ, ITOL, RTOL, ATOL, YCUR, EWT)
!!
!!  where NEQ, ITOL, RTOL, and ATOL are as in the DLSODE call
!!  sequence, YCUR contains the current dependent variable vector,
!!  and EWT is the array of weights set by DEWSET.
!!
!!  If the user supplies this subroutine, it must return in EWT(i)
!!  (i = 1,...,NEQ) a positive quantity suitable for comparing errors
!!  in Y(i) to.  The EWT array returned by DEWSET is passed to the
!!  DVNORM routine (see below), and also used by DLSODE in the
!!  computation of the optional output IMXER, the diagonal Jacobian
!!  approximation, and the increments for difference quotient
!!  Jacobians.
!!
!!  In the user-supplied version of DEWSET, it may be desirable to use
!!  the current values of derivatives of y. Derivatives up to order NQ
!!  are available from the history array YH, described above under
!!  optional outputs.  In DEWSET, YH is identical to the YCUR array,
!!  extended to NQ + 1 columns with a column length of NYH and scale
!!  factors of H\*\*j/factorial(j).  On the first call for the problem,
!!  given by NST = 0, NQ is 1 and H is temporarily set to 1.0.
!!  NYH is the initial value of NEQ.  The quantities NQ, H, and NST
!!  can be obtained by including in SEWSET the statements:
!!
!!           DOUBLE PRECISION RLS
!!           COMMON /DLS001/ RLS(218),ILS(37)
!!           NQ = ILS(33)
!!           NST = ILS(34)
!!           H = RLS(212)
!!  Thus, for example, the current value of dy/dt can be obtained as
!!  YCUR(NYH+i)/H (i=1,...,NEQ) (and the division by H is unnecessary
!!  when NST = 0).
!!
!!#### DVNORM()
!!
!!  DVNORM is a real function routine which computes the weighted
!!  root-mean-square norm of a vector v:
!!```text
!!        d = DVNORM (n, v, w)
!!
!!     where:
!!     n = the length of the vector,
!!     v = real array of length n containing the vector,
!!     w = real array of length n containing weights,
!!     d = SQRT( (1/n) * sum(v(i)*w(i))**2 ).
!!```
!!  DVNORM is called with n = NEQ and with w(i) = 1.0/EWT(i), where
!!  EWT is as set by subroutine DEWSET.
!!
!!  If the user supplies this function, it should return a nonnegative
!!  value of DVNORM suitable for use in the error control in DLSODE.
!!  None of the arguments should be altered by DVNORM.  For example, a
!!  user-supplied DVNORM routine might:
!!
!!   - Substitute a max-norm of (v(i)\*w(i)) for the rms-norm, or
!!   - Ignore some components of v in the norm, with the effect of
!!     suppressing the error control on those components of Y.
!!
!!  ---------------------------------------------------------------------
!!### Pedigree:
!!
!!  DLSODE is derived from the Livermore Solver for Ordinary
!!  Differential Equations package ODEPACK,
!!
!!#### AUTHOR
!!          Hindmarsh, Alan C., (LLNL)
!!          Center for Applied Scientific Computing, L-561
!!          Lawrence Livermore National Laboratory
!!          Livermore, CA 94551.
!!  ---------------------------------------------------------------------
! ### BEGIN PROLOGUE  DLSODE
! ### CATEGORY  I1A
! ### TYPE      DOUBLE PRECISION (SLSODE-S, DLSODE-D)
! ### KEYWORDS  ORDINARY DIFFERENTIAL EQUATIONS, INITIAL VALUE PROBLEM,
!              STIFF, NONSTIFF
! ### ROUTINES CALLED  DEWSET, DINTDY, DSTODE, DVNORM, XERRWD
! ### COMMON BLOCKS    DLS001
! ### REVISION HISTORY  (YYYYMMDD)
!  19791129  DATE WRITTEN
!  19791213  Minor changes to declarations; DELP init. in STODE.
!  19800118  Treat NEQ as array; integer declarations added throughout;
!            minor changes to prologue.
!  19800306  Corrected TESCO(1,NQP1) setting in CFODE.
!  19800519  Corrected access of YH on forced order reduction;
!            numerous corrections to prologues and other comments.
!  19800617  In main driver, added loading of SQRT(UROUND) in RWORK;
!            minor corrections to main prologue.
!  19800923  Added zero initialization of HU and NQU.
!  19801218  Revised XERRWD routine; minor corrections to main prologue.
!  19810401  Minor changes to comments and an error message.
!  19810814  Numerous revisions: replaced EWT by 1/EWT; used flags
!            JCUR, ICF, IERPJ, IERSL between STODE and subordinates;
!            added tuning parameters CCMAX, MAXCOR, MSBP, MXNCF;
!            reorganized returns from STODE; reorganized type decls.;
!            fixed message length in XERRWD; changed default LUNIT to 6;
!            changed Common lengths; changed comments throughout.
!  19870330  Major update by ACH: corrected comments throughout;
!            removed TRET from Common; rewrote EWSET with 4 loops;
!            fixed t test in INTDY; added Cray directives in STODE;
!            in STODE, fixed DELP init. and logic around PJAC call;
!            combined routines to save/restore Common;
!            passed LEVEL = 0 in error message calls (except run abort).
!  19890426  Modified prologue to SLATEC/LDOC format.  (FNF)
!  19890501  Many improvements to prologue.  (FNF)
!  19890503  A few final corrections to prologue.  (FNF)
!  19890504  Minor cosmetic changes.  (FNF)
!  19890510  Corrected description of Y in Arguments section.  (FNF)
!  19890517  Minor corrections to prologue.  (FNF)
!  19920514  Updated with prologue edited 891025 by G. Shaw for manual.
!  19920515  Converted source lines to upper case.  (FNF)
!  19920603  Revised XERRWD calls using mixed upper-lower case.  (ACH)
!  19920616  Revised prologue comment regarding CFT.  (ACH)
!  19921116  Revised prologue comments regarding Common.  (ACH).
!  19930326  Added comment about non-reentrancy.  (FNF)
!  19930723  Changed D1MACH to DUMACH. (FNF)
!  19930801  Removed ILLIN and NTREP from Common (affects driver logic);
!            minor changes to prologue and internal comments;
!            changed Hollerith strings to quoted strings;
!            changed internal comments to mixed case;
!            replaced XERRWD with new version using character type;
!            changed dummy dimensions from 1 to *. (ACH)
!  19930809  Changed to generic intrinsic names; changed names of
!            subprograms and Common blocks to DLSODE etc. (ACH)
!  19930929  Eliminated use of REAL intrinsic; other minor changes. (ACH)
!  20010412  Removed all 'own' variables from Common block /DLS001/
!            (affects declarations in 6 routines). (ACH)
!  20010509  Minor corrections to prologue. (ACH)
!  20031105  Restored 'own' variables to Common block /DLS001/, to
!            enable interrupt/restart feature. (ACH)
!  20031112  Added SAVE statements for data-loaded constants.
!
! ### END PROLOGUE  DLSODE
!
! *Internal Notes:
!
!  Other Routines in the DLSODE Package.
!
!  In addition to Subroutine DLSODE, the DLSODE package includes the
!  following subroutines and function routines:
!   DINTDY   computes an interpolated value of the y vector at t = TOUT.
!   DSTODE   is the core integrator, which does one step of the
!            integration and the associated error control.
!   DCFODE   sets all method coefficients and test constants.
!   DPREPJ   computes and preprocesses the Jacobian matrix J = df/dy
!            and the Newton iteration matrix P = I - h*l0*J.
!   DSOLSY   manages solution of linear system in chord iteration.
!   DEWSET   sets the error weight vector EWT before each step.
!   DVNORM   computes the weighted R.M.S. norm of a vector.
!   DSRCOM   is a user-callable routine to save and restore
!            the contents of the internal Common block.
!   DGEFA and DGESL   are routines from LINPACK for solving full
!            systems of linear algebraic equations.
!   DGBFA and DGBSL   are routines from LINPACK for solving banded
!            linear systems.
!   XERRWD, XSETUN, XSETF, IXSAV handle the printing of all
!            error messages and warnings.  XERRWD is machine-dependent.
!  Note: DVNORM, and IXSAV are function routines.
!  All the others are subroutines.
!
! **End
!
recursive subroutine dlsode(me,Neq,Y,T,Tout,Itol,Rtol,Atol,Itask,Istate,Iopt,Rwork,Lrw,Iwork,Liw,Mf)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    real(wp), dimension(*) :: Y
    real(wp), dimension(*), intent(in) :: Atol
    real(wp), dimension(*), intent(in) :: Rtol
    real(wp) :: atoli, ayi, ewti, h0, hmax, hmx, rh, rtoli, sum, tcrit, tdist, tnext, tol, tolsf, tp, w0
    integer :: i, i1, i2, iflag, imxer, kgo, leniw, lenrw, lenwm, lf0, ml, mu
    logical :: ihit
    logical :: first_step   !! the first step of the problem (ISTATE = 1)
    integer, intent(in) :: Iopt
    integer, intent(inout) :: Istate
    integer, intent(in) :: Itask
    integer, intent(in) :: Itol
    integer, intent(in) :: Liw
    integer, intent(in) :: Lrw
    integer, intent(in) :: Mf
    integer, intent(inout), dimension(Liw) :: Iwork
    integer, parameter :: mord(2) = [12, 5]   !! default maximum orders (Adams, BDF)
    character(80) :: msg
    integer, parameter :: mxhnl0 = 10, mxstp0 = 500   !! default MXHNIL, MXSTEP
    integer, dimension(*) :: Neq
    real(wp), intent(inout), dimension(Lrw) :: Rwork
    real(wp), intent(inout) :: T
    real(wp), intent(in) :: Tout
    !
    !   Declare all other variables.
    ! -----------------------------------------------------------------------
    !  The following internal Common block contains
    !  (a) variables which are local to any subroutine but whose values must
    !      be preserved between calls to the routine ("own" variables), and
    !  (b) variables which are communicated between subroutines.
    !  The block DLS001 is declared in subroutines DLSODE, DINTDY, DSTODE,
    !  DPREPJ, and DSOLSY.
    !  Groups of variables are replaced by dummy arrays in the Common
    !  declarations in routines where those variables are not used.
    ! -----------------------------------------------------------------------
    !
    ihit = .false.
    first_step = .false.
    ! -----------------------------------------------------------------------
    !  Block A.
    !  This code block is executed on every call.
    !  It tests ISTATE and ITASK for legality and branches appropriately.
    !  If ISTATE .GT. 1 but the flag INIT shows that initialization has
    !  not yet been done, an error return occurs.
    !  If ISTATE = 1 and TOUT = T, return immediately.
    ! -----------------------------------------------------------------------
    !
    ! ### FIRST EXECUTABLE STATEMENT  DLSODE
    if ( Istate<1 .or. Istate>3 ) then
        ! -----------------------------------------------------------------------
        !  Block I.
        !  The following block handles all error returns due to illegal input
        !  (ISTATE = -3), as detected before calling the core integrator.
        !  First the error message routine is called.  If the illegal input
        !  is a negative ISTATE, the run is aborted (apparent infinite loop).
        ! -----------------------------------------------------------------------
        msg = 'DLSODE-  ISTATE (=I1) illegal '
        call me%xerrwd(msg,30,1,0,1,Istate,0,0,0.0_wp,0.0_wp)
        if ( Istate>=0 ) then
            Istate = -3
            return
        endif

        msg = 'DLSODE-  Run aborted.. apparent infinite loop     '
        call me%xerrwd(msg,50,303,2,0,0,0,0,0.0_wp,0.0_wp)
        return
    else
        if ( Itask<1 .or. Itask>5 ) then
            msg = 'DLSODE-  ITASK (=I1) illegal  '
            call me%xerrwd(msg,30,2,0,1,Itask,0,0,0.0_wp,0.0_wp)
            Istate = -3
            return
        else
            if ( Istate==1 ) then
                me%dls1%init = 0
                if ( Tout==T ) return
            elseif ( me%dls1%init==0 ) then
                msg = 'DLSODE-  ISTATE .GT. 1 but DLSODE not initialized '
                call me%xerrwd(msg,50,3,0,0,0,0,0,0.0_wp,0.0_wp)
                Istate = -3
                return
            endif
            if ( Istate/=2 ) then   ! (ISTATE = 2: skip to the stop conditions, Block D)
                ! -----------------------------------------------------------------------
                !  Block B.
                !  The next code block is executed for the initial call (ISTATE = 1),
                !  or for a continuation call with parameter changes (ISTATE = 3).
                !  It contains checking of all inputs and various initializations.
                !
                !  First check legality of the non-optional inputs NEQ, ITOL, IOPT,
                !  MF, ML, and MU.
                ! -----------------------------------------------------------------------
                if ( Neq(1)<=0 ) then
                    msg = 'DLSODE-  NEQ (=I1) .LT. 1     '
                    call me%xerrwd(msg,30,4,0,1,Neq(1),0,0,0.0_wp,0.0_wp)
                    Istate = -3
                    return
                else
                    if ( Istate/=1 ) then
                        if ( Neq(1)>me%dls1%n ) then
                            msg = 'DLSODE-  ISTATE = 3 and NEQ increased (I1 to I2)  '
                            call me%xerrwd(msg,50,5,0,2,me%dls1%n,Neq(1),0,0.0_wp,0.0_wp)
                            Istate = -3
                            return
                        endif
                    endif
                    me%dls1%n = Neq(1)
                    if ( Itol<1 .or. Itol>4 ) then
                        msg = 'DLSODE-  ITOL (=I1) illegal   '
                        call me%xerrwd(msg,30,6,0,1,Itol,0,0,0.0_wp,0.0_wp)
                        Istate = -3
                        return
                    elseif ( Iopt<0 .or. Iopt>1 ) then
                        msg = 'DLSODE-  IOPT (=I1) illegal   '
                        call me%xerrwd(msg,30,7,0,1,Iopt,0,0,0.0_wp,0.0_wp)
                        Istate = -3
                        return
                    else
                        me%dls1%meth = Mf/10
                        me%dls1%miter = Mf - 10*me%dls1%meth
                        if ( me%dls1%meth<1 .or. me%dls1%meth>2 ) then
                            call mf_illegal()
                            return
                        endif
                        if ( me%dls1%miter<0 .or. me%dls1%miter>5 ) then
                            call mf_illegal()
                            return
                        endif
                        if ( me%dls1%miter>3 ) then
                            ml = Iwork(1)
                            mu = Iwork(2)
                            if ( ml<0 .or. ml>=me%dls1%n ) then
                                msg = 'DLSODE-  ML (=I1) illegal.. .LT.0 or .GE.NEQ (=I2)'
                                call me%xerrwd(msg,50,9,0,2,ml,Neq(1),0,0.0_wp,0.0_wp)
                                Istate = -3
                                return
                            elseif ( mu<0 .or. mu>=me%dls1%n ) then
                                msg = 'DLSODE-  MU (=I1) illegal.. .LT.0 or .GE.NEQ (=I2)'
                                call me%xerrwd(msg,50,10,0,2,mu,Neq(1),0,0.0_wp,0.0_wp)
                                Istate = -3
                                return
                            endif
                        endif
                        !  Next process and check the optional inputs. --------------------------
                        if ( Iopt==1 ) then
                            me%dls1%maxord = Iwork(5)
                            if ( me%dls1%maxord<0 ) then
                                msg = 'DLSODE-  MAXORD (=I1) .LT. 0  '
                                call me%xerrwd(msg,30,11,0,1,me%dls1%maxord,0,0,0.0_wp,0.0_wp)
                                Istate = -3
                                return
                            else
                                if ( me%dls1%maxord==0 ) me%dls1%maxord = 100
                                me%dls1%maxord = min(me%dls1%maxord,mord(me%dls1%meth))
                                me%dls1%mxstep = Iwork(6)
                                if ( me%dls1%mxstep<0 ) then
                                    msg = 'DLSODE-  MXSTEP (=I1) .LT. 0  '
                                    call me%xerrwd(msg,30,12,0,1,me%dls1%mxstep,0,0,0.0_wp,0.0_wp)
                                    Istate = -3
                                    return
                                else
                                    if ( me%dls1%mxstep==0 ) me%dls1%mxstep = mxstp0
                                    me%dls1%mxhnil = Iwork(7)
                                    if ( me%dls1%mxhnil<0 ) then
                                        msg = 'DLSODE-  MXHNIL (=I1) .LT. 0  '
                                        call me%xerrwd(msg,30,13,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                                        Istate = -3
                                        return
                                    else
                                        if ( me%dls1%mxhnil==0 ) me%dls1%mxhnil = mxhnl0
                                        if ( Istate==1 ) then
                                            h0 = Rwork(5)
                                            if ( (Tout-T)*h0<0.0_wp ) then
                                                msg = 'DLSODE-  TOUT (=R1) behind T (=R2)      '
                                                call me%xerrwd(msg,40,14,0,0,0,0,2,Tout,T)
                                                msg = '      Integration direction is given by H0 (=R1)  '
                                                call me%xerrwd(msg,50,14,0,0,0,0,1,h0,0.0_wp)
                                                Istate = -3
                                                return
                                            endif
                                        endif
                                        hmax = Rwork(6)
                                        if ( hmax<0.0_wp ) then
                                            msg = 'DLSODE-  HMAX (=R1) .LT. 0.0  '
                                            call me%xerrwd(msg,30,15,0,0,0,0,1,hmax,0.0_wp)
                                            Istate = -3
                                            return
                                        else
                                            me%dls1%hmxi = 0.0_wp
                                            if ( hmax>0.0_wp ) me%dls1%hmxi = 1.0_wp/hmax
                                            me%dls1%hmin = Rwork(7)
                                            if ( me%dls1%hmin<0.0_wp ) then
                                                msg = 'DLSODE-  HMIN (=R1) .LT. 0.0  '
                                                call me%xerrwd(msg,30,16,0,0,0,0,1,me%dls1%hmin,0.0_wp)
                                                Istate = -3
                                                return
                                            endif
                                        endif
                                    endif
                                endif
                            endif
                        else
                            me%dls1%maxord = mord(me%dls1%meth)
                            me%dls1%mxstep = mxstp0
                            me%dls1%mxhnil = mxhnl0
                            if ( Istate==1 ) h0 = 0.0_wp
                            me%dls1%hmxi = 0.0_wp
                            me%dls1%hmin = 0.0_wp
                        endif
                        ! -----------------------------------------------------------------------
                        !  Set work array pointers and check lengths LRW and LIW.
                        !  Pointers to segments of RWORK and IWORK are named by prefixing L to
                        !  the name of the segment.  E.g., the segment YH starts at RWORK(LYH).
                        !  Segments of RWORK (in order) are denoted  YH, WM, EWT, SAVF, ACOR.
                        ! -----------------------------------------------------------------------
                        me%dls1%lyh = 21
                        if ( Istate==1 ) me%dls1%nyh = me%dls1%n
                        me%dls1%lwm = me%dls1%lyh + (me%dls1%maxord+1)*me%dls1%nyh
                        if ( me%dls1%miter==0 ) lenwm = 0
                        if ( me%dls1%miter==1 .or. me%dls1%miter==2 ) lenwm = me%dls1%n*me%dls1%n + 2
                        if ( me%dls1%miter==3 ) lenwm = me%dls1%n + 2
                        if ( me%dls1%miter>=4 ) lenwm = (2*ml+mu+1)*me%dls1%n + 2
                        me%dls1%lewt = me%dls1%lwm + lenwm
                        me%dls1%lsavf = me%dls1%lewt + me%dls1%n
                        me%dls1%lacor = me%dls1%lsavf + me%dls1%n
                        lenrw = me%dls1%lacor + me%dls1%n - 1
                        Iwork(17) = lenrw
                        me%dls1%liwm = 1
                        leniw = 20 + me%dls1%n
                        if ( me%dls1%miter==0 .or. me%dls1%miter==3 ) leniw = 20
                        Iwork(18) = leniw
                        if ( lenrw>Lrw ) then
                            msg = 'DLSODE-  RWORK length needed, LENRW (=I1), exceeds LRW (=I2)'
                            call me%xerrwd(msg,60,17,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
                            Istate = -3
                            return
                        elseif ( leniw>Liw ) then
                            msg = 'DLSODE-  IWORK length needed, LENIW (=I1), exceeds LIW (=I2)'
                            call me%xerrwd(msg,60,18,0,2,leniw,Liw,0,0.0_wp,0.0_wp)
                            Istate = -3
                            return
                        else
                            !  Check RTOL and ATOL for legality. ------------------------------------
                            rtoli = Rtol(1)
                            atoli = Atol(1)
                            do i = 1, me%dls1%n
                                if ( Itol>=3 ) rtoli = Rtol(i)
                                if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
                                if ( rtoli<0.0_wp ) then
                                    msg = 'DLSODE-  RTOL(I1) is R1 .LT. 0.0        '
                                    call me%xerrwd(msg,40,19,0,1,i,0,1,rtoli,0.0_wp)
                                    Istate = -3
                                    return
                                elseif ( atoli<0.0_wp ) then
                                    msg = 'DLSODE-  ATOL(I1) is R1 .LT. 0.0        '
                                    call me%xerrwd(msg,40,20,0,1,i,0,1,atoli,0.0_wp)
                                    Istate = -3
                                    return
                                endif
                            enddo
                            if ( Istate==1 ) then
                                ! -----------------------------------------------------------------------
                                !  Block C.
                                !  The next block is for the initial call only (ISTATE = 1).
                                !  It contains all remaining initializations, the initial call to F,
                                !  and the calculation of the initial step size.
                                !  The error weights in EWT are inverted after being loaded.
                                ! -----------------------------------------------------------------------
                                me%dls1%uround = epsilon(0.0_wp)
                                me%dls1%tn = T
                                if ( Itask==4 .or. Itask==5 ) then
                                    tcrit = Rwork(1)
                                    if ( (tcrit-Tout)*(Tout-T)<0.0_wp ) then
                                        call tcrit_behind_tout()
                                        return
                                    endif
                                    if ( h0/=0.0_wp .and. (T+h0-tcrit)*h0>0.0_wp ) h0 = tcrit - T
                                endif
                                me%dls1%jstart = 0
                                if ( me%dls1%miter>0 ) Rwork(me%dls1%lwm) = sqrt(me%dls1%uround)
                                me%dls1%nhnil = 0
                                me%dls1%nst = 0
                                me%dls1%nje = 0
                                me%dls1%nslast = 0
                                me%dls1%hu = 0.0_wp
                                me%dls1%nqu = 0
                                me%dls1%ccmax = 0.3_wp
                                me%dls1%maxcor = 3
                                me%dls1%msbp = 20
                                me%dls1%mxncf = 10
                                !  Initial call to F.  (LF0 points to YH(*,2).) -------------------------
                                lf0 = me%dls1%lyh + me%dls1%nyh
                                call me%call_ode_f(Neq,T,Y,Rwork(lf0))
                                me%dls1%nfe = 1
                                !  Load the initial value vector in YH. ---------------------------------
                                do i = 1, me%dls1%n
                                    Rwork(i+me%dls1%lyh-1) = Y(i)
                                enddo
                                !  Load and invert the EWT array.  (H is temporarily set to 1.0.) -------
                                me%dls1%nq = 1
                                me%dls1%h = 1.0_wp
                                call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                                do i = 1, me%dls1%n
                                    if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                                        ewti = Rwork(me%dls1%lewt+i-1)
                                        msg = 'DLSODE-  EWT(I1) is R1 .LE. 0.0         '
                                        call me%xerrwd(msg,40,21,0,1,i,0,1,ewti,0.0_wp)
                                        Istate = -3
                                        return
                                    else
                                        Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                                    endif
                                enddo
                                ! -----------------------------------------------------------------------
                                !  The coding below computes the step size, H0, to be attempted on the
                                !  first step, unless the user has supplied a value for this.
                                !  First check that TOUT - T differs significantly from zero.
                                !  A scalar tolerance quantity TOL is computed, as MAX(RTOL(I))
                                !  if this is positive, or MAX(ATOL(I)/ABS(Y(I))) otherwise, adjusted
                                !  so as to be between 100*UROUND and 1.0E-3.
                                !  Then the computed value H0 is given by..
                                !                                       NEQ
                                !    H0**2 = TOL / ( w0**-2 + (1/NEQ) * SUM ( f(i)/ywt(i) )**2  )
                                !                                        1
                                !  where   w0     = MAX ( ABS(T), ABS(TOUT) ),
                                !          f(i)   = i-th component of initial value of f,
                                !          ywt(i) = EWT(i)/TOL  (a weight for y(i)).
                                !  The sign of H0 is inferred from the initial values of TOUT and T.
                                ! -----------------------------------------------------------------------
                                if ( h0==0.0_wp ) then
                                    tdist = abs(Tout-T)
                                    w0 = max(abs(T),abs(Tout))
                                    if ( tdist<2.0_wp*me%dls1%uround*w0 ) then
                                        msg = 'DLSODE-  TOUT (=R1) too close to T(=R2) to start integration'
                                        call me%xerrwd(msg,60,22,0,0,0,0,2,Tout,T)
                                        Istate = -3
                                        return
                                    else
                                        tol = Rtol(1)
                                        if ( Itol>2 ) then
                                            do i = 1, me%dls1%n
                                                tol = max(tol,Rtol(i))
                                            enddo
                                        endif
                                        if ( tol<=0.0_wp ) then
                                            atoli = Atol(1)
                                            do i = 1, me%dls1%n
                                                if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
                                                ayi = abs(Y(i))
                                                if ( ayi/=0.0_wp ) tol = max(tol,atoli/ayi)
                                            enddo
                                        endif
                                        tol = max(tol,100.0_wp*me%dls1%uround)
                                        tol = min(tol,0.001_wp)
                                        sum = dvnorm(me%dls1%n,Rwork(lf0),Rwork(me%dls1%lewt))
                                        sum = 1.0_wp/(tol*w0*w0) + tol*sum**2
                                        h0 = 1.0_wp/sqrt(sum)
                                        h0 = min(h0,tdist)
                                        h0 = sign(h0,Tout-T)
                                    endif
                                endif
                                !  Adjust H0 if necessary to meet HMAX bound. ---------------------------
                                rh = abs(h0)*me%dls1%hmxi
                                if ( rh>1.0_wp ) h0 = h0/rh
                                !  Load H with H0 and scale YH(*,2) by H0. ------------------------------
                                me%dls1%h = h0
                                do i = 1, me%dls1%n
                                    Rwork(i+lf0-1) = h0*Rwork(i+lf0-1)
                                enddo
                                first_step = .true.   ! (skip Block D, and the EWT update before the first step)
                            else
                                !  If ISTATE = 3, set flag to signal parameter changes to DSTODE. -------
                                me%dls1%jstart = -1
                                if ( me%dls1%nq>me%dls1%maxord ) then
                                    !  MAXORD was reduced below NQ.  Copy YH(*,MAXORD+2) into SAVF. ---------
                                    do i = 1, me%dls1%n
                                        Rwork(i+me%dls1%lsavf-1) = Rwork(i+me%dls1%lwm-1)
                                    enddo
                                endif
                                !  Reload WM(1) = RWORK(LWM), since LWM may have changed. ---------------
                                if ( me%dls1%miter>0 ) Rwork(me%dls1%lwm) = sqrt(me%dls1%uround)
                                if ( me%dls1%n/=me%dls1%nyh ) then
                                    !  NEQ was reduced.  Zero part of YH to avoid undefined references. -----
                                    i1 = me%dls1%lyh + me%dls1%l*me%dls1%nyh
                                    i2 = me%dls1%lyh + (me%dls1%maxord+1)*me%dls1%nyh - 1
                                    if ( i1<=i2 ) then
                                        do i = i1, i2
                                            Rwork(i) = 0.0_wp
                                        enddo
                                    endif
                                endif
                            endif
                        endif
                    endif
                endif
            endif   ! (ISTATE /= 2)
        endif
        ! -----------------------------------------------------------------------
        !  Block D.
        !  The next code block is for continuation calls only (ISTATE = 2 or 3)
        !  and is to check stop conditions before taking a step.
        ! -----------------------------------------------------------------------
        if ( .not.first_step ) then
            me%dls1%nslast = me%dls1%nst
            select case (Itask)
            case (2)
            case (3)
                tp = me%dls1%tn - me%dls1%hu*(1.0_wp+100.0_wp*me%dls1%uround)
                if ( (tp-Tout)*me%dls1%h>0.0_wp ) then
                    msg = 'DLSODE-  ITASK = I1 and TOUT (=R1) behind TCUR - HU (= R2)  '
                    call me%xerrwd(msg,60,23,0,1,Itask,0,2,Tout,tp)
                    Istate = -3
                    return
                else
                    if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
                        call return_at_tn()
                        return
                    endif
                endif
            case (4)
                tcrit = Rwork(1)
                if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                    call tcrit_behind_tcur()
                    return
                endif
                if ( (tcrit-Tout)*me%dls1%h<0.0_wp ) then
                    call tcrit_behind_tout()
                    return
                endif
                if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    if ( iflag/=0 ) then
                        call trouble_in_dintdy()
                        return
                    endif
                    T = Tout
                    call return_ok()
                    return
                endif
            case (5)
                tcrit = Rwork(1)
                if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                    call tcrit_behind_tcur()
                    return
                endif
            case default
                if ( .not.((me%dls1%tn-Tout)*me%dls1%h<0.0_wp) ) then
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    if ( iflag/=0 ) then
                        call trouble_in_dintdy()
                        return
                    endif
                    T = Tout
                    call return_ok()
                    return
                endif
            endselect
            if ( Itask==4 .or. Itask==5 ) then
                hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                if ( ihit ) then
                    call return_at_tn()
                    return
                endif
                tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                    me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                    if ( Istate==2 ) me%dls1%jstart = -2
                endif
            endif   ! (ITASK = 4 or 5)
        endif   ! (.not.first_step)
    endif
    ! -----------------------------------------------------------------------
    !  Block E.
    !  The next block is normally executed for all calls and contains
    !  the call to the one-step core integrator DSTODE.
    !
    !  This is a looping point for the integration steps.
    !
    !  First check for too many steps being taken, update EWT (if not at
    !  start of problem), check for too much accuracy being requested, and
    !  check for H below the roundoff level in T.
    ! -----------------------------------------------------------------------
    STEP: do
        if ( .not.first_step ) then
            if ( (me%dls1%nst-me%dls1%nslast)>=me%dls1%mxstep ) then
                ! -----------------------------------------------------------------------
                !  Block H.
                !  The following block handles all unsuccessful returns other than
                !  those for illegal input.  First the error message routine is called.
                !  If there was an error test or convergence test failure, IMXER is set.
                !  Then Y is loaded from YH and T is set to TN.  The optional outputs
                !  are loaded into the work arrays before returning.
                ! -----------------------------------------------------------------------
                !  The maximum number of steps was taken before reaching TOUT. ----------
                msg = 'DLSODE-  At current T (=R1), MXSTEP (=I1) steps   '
                call me%xerrwd(msg,50,201,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      taken on this call before reaching TOUT     '
                call me%xerrwd(msg,50,201,0,1,me%dls1%mxstep,0,1,me%dls1%tn,0.0_wp)
                Istate = -1
                call error_return(.false.)
                return
            else
                call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                do i = 1, me%dls1%n
                    if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                        !  EWT(I) .LE. 0.0 for some I (not at start of problem). ----------------
                        ewti = Rwork(me%dls1%lewt+i-1)
                        msg = 'DLSODE-  At T (=R1), EWT(I1) has become R2 .LE. 0.'
                        call me%xerrwd(msg,50,202,0,1,i,0,2,me%dls1%tn,ewti)
                        Istate = -6
                        call error_return(.false.)
                        return
                    else
                        Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                    endif
                enddo
            endif
        endif
        first_step = .false.
        tolsf = me%dls1%uround*dvnorm(me%dls1%n,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
        if ( tolsf<=1.0_wp ) then
            if ( (me%dls1%tn+me%dls1%h)==me%dls1%tn ) then
                me%dls1%nhnil = me%dls1%nhnil + 1
                if ( me%dls1%nhnil<=me%dls1%mxhnil ) then
                    msg = 'DLSODE-  Warning..internal T (=R1) and H (=R2) are'
                    call me%xerrwd(msg,50,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '      such that in the machine, T + H = T on the next step  '
                    call me%xerrwd(msg,60,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '      (H = step size). Solver will continue anyway'
                    call me%xerrwd(msg,50,101,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                    if ( me%dls1%nhnil>=me%dls1%mxhnil ) then
                        msg = 'DLSODE-  Above warning has been issued I1 times.  '
                        call me%xerrwd(msg,50,102,0,0,0,0,0,0.0_wp,0.0_wp)
                        msg = '      It will not be issued again for this problem'
                        call me%xerrwd(msg,50,102,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                    endif
                endif
            endif
            ! -----------------------------------------------------------------------
            !   CALL DSTODE(NEQ,Y,YH,NYH,YH,EWT,SAVF,ACOR,WM,IWM,f,JAC,DPREPJ,DSOLSY)
            ! -----------------------------------------------------------------------
            call dstode(me,Neq,Y,Rwork(me%dls1%lyh),me%dls1%nyh,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt), &
                      & Rwork(me%dls1%lsavf),Rwork(me%dls1%lacor),Rwork(me%dls1%lwm), &
                      & Iwork(me%dls1%liwm),dprepj,dsolsy)
            kgo = 1 - me%dls1%kflag
            select case (kgo)
            case (2)
                !  KFLAG = -1.  Error test failed repeatedly or with ABS(H) = HMIN. -----
                msg = 'DLSODE-  At T(=R1) and step size H(=R2), the error'
                call me%xerrwd(msg,50,204,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      test failed repeatedly or with ABS(H) = HMIN'
                call me%xerrwd(msg,50,204,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -4
                call error_return(.true.)
                return
            case (3)
                !  KFLAG = -2.  Convergence failed repeatedly or with ABS(H) = HMIN. ----
                msg = 'DLSODE-  At T (=R1) and step size H (=R2), the    '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      corrector convergence failed repeatedly     '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      or with ABS(H) = HMIN   '
                call me%xerrwd(msg,30,205,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -5
                call error_return(.true.)
                return
            case default
                ! -----------------------------------------------------------------------
                !  Block F.
                !  The following block handles the case of a successful return from the
                !  core integrator (KFLAG = 0).  Test for stop conditions.
                ! -----------------------------------------------------------------------
                me%dls1%init = 1
                select case (Itask)
                case (2)
                case (3)
                    !  ITASK = 3.  Jump to exit if TOUT was reached. ------------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                case (4)
                    !  ITASK = 4.  See if TOUT or TCRIT was reached.  Adjust H if necessary.
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) then
                        hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                        ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                        if ( .not.(ihit) ) then
                            tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                            if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                                me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                                me%dls1%jstart = -2
                            endif
                            cycle STEP
                        endif
                    else
                        call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                        T = Tout
                        call return_ok()
                        return
                    endif
                case (5)
                    !  ITASK = 5.  See if TCRIT was reached and jump to exit. ---------------
                    hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                    ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                case default
                    !  ITASK = 1.  If TOUT has been reached, interpolate. -------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    T = Tout
                    call return_ok()
                    return
                endselect
            endselect
        else
            tolsf = tolsf*2.0_wp
            if ( me%dls1%nst==0 ) then
                msg = 'DLSODE-  At start of problem, too much accuracy   '
                call me%xerrwd(msg,50,26,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      requested for precision of machine..  See TOLSF (=R1) '
                call me%xerrwd(msg,60,26,0,0,0,0,1,tolsf,0.0_wp)
                Rwork(14) = tolsf
                Istate = -3
                return
            else
                !  Too much accuracy requested for machine precision. -------------------
                msg = 'DLSODE-  At T (=R1), too much accuracy requested  '
                call me%xerrwd(msg,50,203,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      for precision of machine..  see TOLSF (=R2) '
                call me%xerrwd(msg,50,203,0,0,0,0,2,me%dls1%tn,tolsf)
                Rwork(14) = tolsf
                Istate = -2
                call error_return(.false.)
                return
            endif
        endif
        ! -----------------------------------------------------------------------
        !  Block G.
        !  The following block handles all successful returns from DLSODE.
        !  If ITASK .NE. 1, Y is loaded from YH and T is set accordingly.
        !  ISTATE is set to 2, and the optional outputs are loaded into the
        !  work arrays before returning.
        ! -----------------------------------------------------------------------
        call return_at_tn()
        return
    enddo STEP
contains

    subroutine return_at_tn()
        !! successful return at TN: Y is loaded from YH, and T is set
        !! (to TCRIT if it was hit)
        integer :: i
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        T = me%dls1%tn
        if ( Itask==4 .or. Itask==5 ) then
            if ( ihit ) T = tcrit
        endif
        call return_ok()
    end subroutine return_at_tn

    subroutine return_ok()
        !! successful return: ISTATE = 2, and the optional outputs
        Istate = 2
        call optional_outputs()
    end subroutine return_ok

    subroutine error_return(with_imxer)
        !! error return after a failed step (ISTATE < 0 is set): Y and T as of
        !! the last successful step; IMXER (with_imxer) is the index of the
        !! component with the largest weighted local error
        logical, intent(in) :: with_imxer
        integer :: i
        real(wp) :: big, size
        if ( with_imxer ) then
            big = 0.0_wp
            imxer = 1
            do i = 1, me%dls1%n
                size = abs(Rwork(i+me%dls1%lacor-1)*Rwork(i+me%dls1%lewt-1))
                if ( big<size ) then
                    big = size
                    imxer = i
                endif
            enddo
            Iwork(16) = imxer
        endif
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        T = me%dls1%tn
        call optional_outputs()
    end subroutine error_return

    subroutine optional_outputs()
        Rwork(11) = me%dls1%hu
        Rwork(12) = me%dls1%h
        Rwork(13) = me%dls1%tn
        Iwork(11) = me%dls1%nst
        Iwork(12) = me%dls1%nfe
        Iwork(13) = me%dls1%nje
        Iwork(14) = me%dls1%nqu
        Iwork(15) = me%dls1%nq
    end subroutine optional_outputs

    subroutine mf_illegal()
        msg = 'DLSODE-  MF (=I1) illegal     '
        call me%xerrwd(msg,30,8,0,1,Mf,0,0,0.0_wp,0.0_wp)
        Istate = -3
    end subroutine mf_illegal

    subroutine tcrit_behind_tcur()
        msg = 'DLSODE-  ITASK = 4 OR 5 and TCRIT (=R1) behind TCUR (=R2)   '
        call me%xerrwd(msg,60,24,0,0,0,0,2,tcrit,me%dls1%tn)
        Istate = -3
    end subroutine tcrit_behind_tcur

    subroutine tcrit_behind_tout()
        msg = 'DLSODE-  ITASK = 4 or 5 and TCRIT (=R1) behind TOUT (=R2)   '
        call me%xerrwd(msg,60,25,0,0,0,0,2,tcrit,Tout)
        Istate = -3
    end subroutine tcrit_behind_tout

    subroutine trouble_in_dintdy()
        msg = 'DLSODE-  Trouble in DINTDY.  ITASK = I1, TOUT = R1'
        call me%xerrwd(msg,50,27,0,1,Itask,0,1,Tout,0.0_wp)
        Istate = -3
    end subroutine trouble_in_dintdy

end subroutine dlsode

!----------------------------------------------------------------------------------------------------------------------------------!
!==================================================================================================================================!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!==================================================================================================================================!
!>
!!### Synopsis
!!
!! _DLSODA_ solves the initial value problem for stiff or nonstiff
!! systems of first order ODEs of the form
!!```text
!!     dy/dt = f(t,y),  or, in component form,
!!     dy(i)/dt = f(i) = f(i,t,y(1),y(2),...,y(NEQ)) (i = 1,...,NEQ).
!!```
!! with automatic method switching for stiff and nonstiff problems.
!!
!! This a variant version of the _DLSODE_ package.
!! It switches automatically between stiff and nonstiff methods.
!! This means that the user does not have to determine whether the
!! problem is stiff or not, and the solver will automatically choose the
!! appropriate method.  It always starts with the nonstiff method.
!!
!!-----------------------------------------------------------------------
!!### Summary of Usage
!!
!! Communication between the user and the _DLSODA_ package, for normal
!! situations, is summarized here.  This summary describes only a subset
!! of the full set of options available.  See the full description for
!! details, including alternative treatment of the Jacobian matrix,
!! optional inputs and outputs, nonstandard options, and
!! instructions for special situations.  See also the example
!! problem (with program and output) following this summary.
!!
!!#### Section A.
!! First provide a subroutine of the form:
!!```fortran
!!               SUBROUTINE F (NEQ, T, Y, YDOT)
!!               DOUBLE PRECISION T, Y(*), YDOT(*)
!!```
!! which supplies the vector function _f_ by loading YDOT(i) with f(i).
!!
!!#### Section B.
!! Write a main program which calls Subroutine _DLSODA_ once for
!! each point at which answers are desired.  This should also provide
!! for possible use of logical unit 6 for output of error messages
!! by _DLSODA_.  On the first call to _DLSODA_, supply arguments as follows:
!!
!! F
!!
!! : name of subroutine for right-hand side vector f.
!!   This name must be declared External in calling program.
!!
!! NEQ
!!
!! : number of first order ODEs.
!!
!! Y
!!
!! : array of initial values, of length NEQ.
!!
!! T
!!
!! : the initial value of the independent variable.
!!
!! TOUT
!!
!! : first point where output is desired (.ne. T).
!!
!! ITOL
!!
!! : 1 or 2 according as ATOL (below) is a single or multi-value array.
!!
!! RTOL
!!
!! : relative tolerance parameter (scalar).
!!
!! ATOL
!!
!! : absolute tolerance parameter (array).
!!   the estimated local error in y(i) will be controlled so as
!!   to be less than
!!```text
!!        EWT(i) = RTOL*ABS(Y(i)) + ATOL     if ITOL = 1, or
!!        EWT(i) = RTOL*ABS(Y(i)) + ATOL(i)  if ITOL = 2.
!!```
!!   Thus the local error test passes if, in each component,
!!   either the absolute error is less than ATOL (or ATOL(i)),
!!   or the relative error is less than RTOL.
!!
!!   Use RTOL = 0.0 for pure absolute error control, and
!!   use ATOL = 0.0 (or ATOL(i) = 0.0) for pure relative error
!!   control.  Caution: actual (global) errors may exceed these
!!   local tolerances, so choose them conservatively.
!!
!! ITASK
!!
!! : 1 for normal computation of output values of y at t = TOUT.
!!
!! ISTATE
!!
!! : integer flag (input and output).  Set ISTATE = 1.
!!
!! IOPT
!!
!! : 0 to indicate no optional inputs used.
!!
!! RWORK
!!
!! : real work array of length at least:
!!```text
!!         22 + NEQ * MAX(16, NEQ + 9).
!!```
!!   See also _Section E_ below.
!!
!! LRW
!!
!! : declared length of RWORK (in user's dimension).
!!
!! IWORK
!!
!! : integer work array of length at least  20 + NEQ.
!!
!! LIW
!!
!! : declared length of IWORK (in user's dimension).
!!
!! JAC
!!
!! : name of subroutine for Jacobian matrix.
!!   Use a dummy name.  See also _Section E_ below.
!!
!! JT
!!
!! : Jacobian type indicator.  Set JT = 2.
!!   See also _Section E_ below.
!!   Note that the main program must declare arrays Y, RWORK, IWORK,
!!   and possibly ATOL.
!!
!!-----------------------------------------------------------------------
!!#### Section C.
!! The output from the first call (or any call) is:
!!
!! Y
!!
!! : array of computed values of y(t) vector.
!!
!! T
!!
!! : corresponding value of independent variable (normally TOUT).
!!
!! ISTATE
!! : Status values are returned in ISTATE:
!!
!!  values  | descriptions
!!  ------- | ------------------------------------------------------------
!!     2    | if _DLSODA_ was successful, negative otherwise.
!!    -1    | means excess work done on this call (perhaps wrong JT).
!!    -2    | means excess accuracy requested (tolerances too small).
!!    -3    | means illegal input detected (see printed message).
!!    -4    | means repeated error test failures (check all inputs).
!!    -5    | means repeated convergence failures (perhaps bad Jacobian
!!          |       supplied or wrong choice of JT or tolerances).
!!    -6    | means error weight became zero during problem. (Solution
!!          |       component i vanished, and ATOL or ATOL(i) = 0.)
!!    -7    | means work space insufficient to finish (see messages).
!!
!!
!!#### Section D.
!! To continue the integration after a successful return, simply
!! reset TOUT and call _DLSODA_ again.  No other parameters need be reset.
!!
!!#### Section E.
!! *Note*: If and when _DLSODA_ regards the problem as stiff, and
!! switches methods accordingly, it must make use of the NEQ by NEQ
!! Jacobian matrix, J = df/dy.  For the sake of simplicity, the
!! inputs to _DLSODA_ recommended in _Section B_ above cause _DLSODA_ to
!! treat J as a full matrix, and to approximate it internally by
!! difference quotients.  Alternatively, J can be treated as a band
!! matrix (with great potential reduction in the size of the RWORK
!! array).  Also, in either the full or banded case, the user can supply
!! J in closed form, with a routine whose name is passed as the JAC
!! argument.  These alternatives are described in the paragraphs on
!! RWORK, JAC, and JT in the full description of the call sequence below.
!!
!!-----------------------------------------------------------------------
!! Example Problem.
!!
!! The following is a simple example problem, with the coding
!! needed for its solution by _DLSODA_.  The problem is from chemical
!! kinetics, and consists of the following three rate equations:
!!```text
!!     dy1/dt = -.04*y1 + 1.e4*y2*y3
!!     dy2/dt = .04*y1 - 1.e4*y2*y3 - 3.e7*y2**2
!!     dy3/dt = 3.e7*y2**2
!!```
!! on the interval from t = 0.0 to t = 4.e10, with initial conditions
!!```text
!!     y1 = 1.0, y2 = y3 = 0.  The problem is stiff.
!!```
!!
!! The following coding solves this problem with _DLSODA_,
!! printing results at t = .4, 4., ..., 4.e10.  It uses
!! ITOL = 2, and ATOL much smaller for y2 than y1 or y3 because
!! y2 has much smaller values.
!! At the end of the run, statistical quantities of interest are
!! printed (see optional outputs in the full description below).
!!
!!```fortran
!! program dlsoda_ex
!! use m_odepack
!! implicit none
!! external fex
!! external jdum
!! integer,parameter            ::  dp=kind(0.0d0)
!! real(kind=dp),dimension(3)   ::  atol,y
!! integer                      ::  iopt,iout,istate,itask
!! integer                      ::  itol,jt,liw,lrw,neq
!! integer,dimension(23)        ::  iwork
!! real(kind=dp)                ::  rtol,t,tout
!! real(kind=dp),dimension(70)  ::  rwork
!!
!!    neq = 3
!!    y(1) = 1.
!!    y(2) = 0.
!!    y(3) = 0.
!!    t = 0.
!!    tout = .4
!!    itol = 2
!!    rtol = 1.D-4
!!    atol(1) = 1.D-6
!!    atol(2) = 1.D-10
!!    atol(3) = 1.D-6
!!    itask = 1
!!    istate = 1
!!    iopt = 0
!!    lrw = 70
!!    liw = 23
!!    jt = 2
!!    do iout = 1,12
!!       call dlsoda(fex,[neq],y,t,tout,itol,[rtol],atol,itask,istate,iopt,&
!!                 & rwork,lrw,iwork,liw,jdum,jt)
!!       write (6,99010) t,y(1),y(2),y(3)
!!       99010 format (' At t =',d12.4,'   Y =',3D14.6)
!!       if ( istate<0 ) then
!!          write (6,99020) istate
!!          99020 format (///' Error halt.. ISTATE =',i3)
!!          stop 1
!!       else
!!          tout = tout*10.
!!       endif
!!    enddo
!!    write (6,99030) iwork(11),iwork(12),iwork(13),iwork(19),        &
!!                  & rwork(15)
!!    99030 format (/' No. steps =',i4,'  No. f-s =',i4,'  No. J-s =',      &
!!                 &i4/' Method last used =',i2,'   Last switch was at t =',&
!!                & d12.4)
!!
!! end program dlsoda_ex
!!
!! subroutine jdum()
!! implicit none
!! end subroutine jdum
!!
!! subroutine fex(Neq,T,Y,Ydot)
!! implicit none
!! integer,parameter :: dp=kind(0.0d0)
!!
!! integer                                   ::  Neq
!! real(kind=dp)                             ::  T
!! real(kind=dp),intent(in),dimension(3)     ::  Y
!! real(kind=dp),intent(inout),dimension(3)  ::  Ydot
!!
!!    Ydot(1) = -.04*Y(1) + 1.D4*Y(2)*Y(3)
!!    Ydot(3) = 3.D7*Y(2)*Y(2)
!!    Ydot(2) = -Ydot(1) - Ydot(3)
!! end subroutine fex
!!```
!!
!! The output of this program (on a CDC-7600 in single precision)
!! is as follows:
!!```text
!!   At t =  4.0000e-01   y =  9.851712e-01  3.386380e-05  1.479493e-02
!!   At t =  4.0000e+00   Y =  9.055333e-01  2.240655e-05  9.444430e-02
!!   At t =  4.0000e+01   Y =  7.158403e-01  9.186334e-06  2.841505e-01
!!   At t =  4.0000e+02   Y =  4.505250e-01  3.222964e-06  5.494717e-01
!!   At t =  4.0000e+03   Y =  1.831975e-01  8.941774e-07  8.168016e-01
!!   At t =  4.0000e+04   Y =  3.898730e-02  1.621940e-07  9.610125e-01
!!   At t =  4.0000e+05   Y =  4.936363e-03  1.984221e-08  9.950636e-01
!!   At t =  4.0000e+06   Y =  5.161831e-04  2.065786e-09  9.994838e-01
!!   At t =  4.0000e+07   Y =  5.179817e-05  2.072032e-10  9.999482e-01
!!   At t =  4.0000e+08   Y =  5.283401e-06  2.113371e-11  9.999947e-01
!!   At t =  4.0000e+09   Y =  4.659031e-07  1.863613e-12  9.999995e-01
!!   At t =  4.0000e+10   Y =  1.404280e-08  5.617126e-14  1.000000e+00
!!
!!   No. steps = 361  No. f-s = 693  No. J-s =  64
!!   Method last used = 2   Last switch was at t =  6.0092e-03
!!```
!!-----------------------------------------------------------------------
!!#### Full description of user interface to _DLSODA_.
!!
!! The user interface to _DLSODA_ consists of the following parts.
!!
!! 1.   The call sequence to Subroutine _DLSODA_, which is a driver
!!      routine for the solver.  This includes descriptions of both
!!      the call sequence arguments and of user-supplied routines.
!!      following these descriptions is a description of
!!      optional inputs available through the call sequence, and then
!!      a description of optional outputs (in the work arrays).
!!
!! 2.   Descriptions of other routines in the _DLSODA_ package that may be
!!      (optionally) called by the user.  These provide the ability to
!!      alter error message handling, save and restore the internal
!!      Common, and obtain specified derivatives of the solution y(t).
!!
!! 3.   Descriptions of Common blocks to be declared in overlay
!!      or similar environments, or to be saved when doing an interrupt
!!      of the problem and continued solution later.
!!
!! 4.   Description of a subroutine in the _DLSODA_ package,
!!      which the user may replace with his/her own version, if desired.
!!      this relates to the measurement of errors.
!!
!!-----------------------------------------------------------------------
!!##### Part 1.  Call Sequence.
!!
!! The call sequence parameters used for input only are
!!
!!     F, NEQ, TOUT, ITOL, RTOL, ATOL, ITASK, IOPT, LRW, LIW, JAC, JT,
!!
!! and those used for both input and output are
!!
!!     Y, T, ISTATE.
!!
!! The work arrays RWORK and IWORK are also used for conditional and
!! optional inputs and optional outputs.  (The term output here refers
!! to the return from Subroutine _DLSODA_ to the user's calling program.)
!!
!! The legality of input parameters will be thoroughly checked on the
!! initial call for the problem, but not checked thereafter unless a
!! change in input parameters is flagged by ISTATE = 3 on input.
!!
!! The descriptions of the call arguments are as follows:
!!
!! F
!!
!! : the name of the user-supplied subroutine defining the
!! ODE system.  The system must be put in the first-order
!! form dy/dt = f(t,y), where f is a vector-valued function
!! of the scalar t and the vector y.  Subroutine F is to
!! compute the function f.  It is to have the form
!!```fortran
!!      SUBROUTINE F (NEQ, T, Y, YDOT)
!!      DOUBLE PRECISION T, Y(*), YDOT(*)
!!```
!! where NEQ, T, and Y are input, and the array YDOT = f(t,y)
!! is output.  Y and YDOT are arrays of length NEQ.
!! Subroutine F should not alter Y(1),...,Y(NEQ).
!! F must be declared External in the calling program.
!!
!! Subroutine F may access user-defined quantities in
!! NEQ(2),... and/or in Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in F) and/or Y has length exceeding NEQ(1).
!! See the descriptions of NEQ and Y below.
!!
!! If quantities computed in the F routine are needed
!! externally to _DLSODA_, an extra call to F should be made
!! for this purpose, for consistent and accurate results.
!! If only the derivative dy/dt is needed, use DINTDY instead.
!!
!! NEQ
!!
!! : the size of the ODE system (number of first order
!! ordinary differential equations).  Used only for input.
!! NEQ may be decreased, but not increased, during the problem.
!! If NEQ is decreased (with ISTATE = 3 on input), the
!! remaining components of Y should be left undisturbed, if
!! these are to be accessed in F and/or JAC.
!!
!! Normally, NEQ is a single value, and it is generally referred to
!! as a scalar in this user interface description.  However,
!! NEQ must be an array, with NEQ(1) set to the system size.
!! (The _DLSODA_ package accesses only NEQ(1).)  In either case,
!! this parameter is passed as the NEQ argument in all calls
!! to F and JAC.  Hence, if it is an multi-value array, locations
!! NEQ(2),... may be used to store other integer data and pass
!! it to F and/or JAC.  Subroutines F and/or JAC must include
!! NEQ in a Dimension statement in that case.
!!
!! Y
!!
!! : a real array for the vector of dependent variables, of
!! length NEQ or more.  Used for both input and output on the
!! first call (ISTATE = 1), and only for output on other calls.
!! On the first call, Y must contain the vector of initial
!! values.  On output, Y contains the computed solution vector,
!! evaluated at T.  If desired, the Y array may be used
!! for other purposes between calls to the solver.
!!
!! This array is passed as the Y argument in all calls to
!! F and JAC.  Hence its length may exceed NEQ, and locations
!! Y(NEQ+1),... may be used to store other real data and
!! pass it to F and/or JAC.  (The _DLSODA_ package accesses only
!! Y(1),...,Y(NEQ).)
!!
!! T
!!
!! : the independent variable.  On input, T is used only on the
!! first call, as the initial point of the integration.
!! on output, after each call, T is the value at which a
!! computed solution Y is evaluated (usually the same as TOUT).
!! on an error return, T is the farthest point reached.
!!
!! TOUT
!!
!! : the next value of t at which a computed solution is desired.
!! Used only for input.
!!
!! When starting the problem (ISTATE = 1), TOUT may be equal
!! to T for one call, then should .ne. T for the next call.
!! For the initial t, an input value of TOUT .ne. T is used
!! in order to determine the direction of the integration
!! (i.e. the algebraic sign of the step sizes) and the rough
!! scale of the problem.  Integration in either direction
!! (forward or backward in t) is permitted.
!!
!! If ITASK = 2 or 5 (one-step modes), TOUT is ignored after
!! the first call (i.e. the first call with TOUT .ne. T).
!! Otherwise, TOUT is required on every call.
!!
!! If ITASK = 1, 3, or 4, the values of TOUT need not be
!! monotone, but a value of TOUT which backs up is limited
!! to the current internal T interval, whose endpoints are
!! TCUR - HU and TCUR (see optional outputs, below, for
!! TCUR and HU).
!!
!! ITOL
!!
!! : an indicator for the type of error control.  See
!! description below under ATOL.  Used only for input.
!!
!! RTOL
!!
!! : a relative error tolerance parameter,
!! an array of length NEQ.  See description below under ATOL.
!! Input only.
!!
!! ATOL
!!
!! : an absolute error tolerance parameter,
!! an array of length NEQ.  Input only.
!!
!! The input parameters ITOL, RTOL, and ATOL determine
!! the error control performed by the solver.  The solver will
!! control the vector E = (E(i)) of estimated local errors
!! in y, according to an inequality of the form
!!
!!      max-norm of ( E(i)/EWT(i) )   .le.   1,
!!
!! where EWT = (EWT(i)) is a vector of positive error weights.
!! The values of RTOL and ATOL should all be non-negative.
!! The following table gives the types (single/mult-value array) of
!! RTOL and ATOL, and the corresponding form of EWT(i).
!!
!!  ITOL |  RTOL    |   ATOL   |           EWT(i)
!!  ---- | -------- | -------- | -------------------------------
!!   1   | single   |  single  |  RTOL\*ABS(Y(i)) + ATOL
!!   2   | single   |  array   |  RTOL\*ABS(Y(i)) + ATOL(i)
!!   3   | array    |  single  |  RTOL(i)\*ABS(Y(i)) + ATOL
!!   4   | array    |  array   |  RTOL(i)\*ABS(Y(i)) + ATOL(i)
!!
!! Even when these parameters are a single value, it needs to be an array
!! in the user's calling program, or passed as a temporary array (ie. use
!! "[NEQ]" on the call if NEQ is a scalar).
!!
!! If none of the above choices (with ITOL, RTOL, and ATOL
!! fixed throughout the problem) is suitable, more general
!! error controls can be obtained by substituting a
!! user-supplied routine for the setting of EWT.
!! See Part 4 below.
!!
!! If global errors are to be estimated by making a repeated
!! run on the same problem with smaller tolerances, then all
!! components of RTOL and ATOL (i.e. of EWT) should be scaled
!! down uniformly.
!!
!! ITASK
!!
!! : an index specifying the task to be performed.
!! Input only.  ITASK has the following values and meanings.
!!
!!  value  | descriptions
!! ------- | -----------------------------------------------------------
!!       1 | means normal computation of output values of y(t) at
!!         | t = TOUT (by overshooting and interpolating).
!!       2 | means take one step only and return.
!!       3 | means stop at the first internal mesh point at or
!!         | beyond t = TOUT and return.
!!       4 | means normal computation of output values of y(t) at
!!         | t = TOUT but without overshooting t = TCRIT.
!!         | TCRIT must be input as RWORK(1).  TCRIT may be equal to
!!         | or beyond TOUT, but not behind it in the direction of
!!         | integration.  This option is useful if the problem
!!         | has a singularity at or beyond t = TCRIT.
!!       5 | means take one step, without passing TCRIT, and return.
!!         | TCRIT must be input as RWORK(1).
!!
!! Note:  If ITASK = 4 or 5 and the solver reaches TCRIT
!! (within roundoff), it will return T = TCRIT (exactly) to
!! indicate this (unless ITASK = 4 and TOUT comes before TCRIT,
!! in which case answers at t = TOUT are returned first).
!!
!! ISTATE
!!
!! : an index used for input and output to specify the
!! the state of the calculation.
!!
!! On input, the values of ISTATE are as follows:
!!
!!  value  | descriptions
!!  ------ | -----------------------------------------------------------
!!       1 | means this is the first call for the problem
!!         | (initializations will be done).  See note below.
!!       2 | means this is not the first call, and the calculation
!!         | is to continue normally, with no change in any input
!!         | parameters except possibly TOUT and ITASK.
!!         | (If ITOL, RTOL, and/or ATOL are changed between calls
!!         | with ISTATE = 2, the new values will be used but not
!!         | tested for legality.)
!!       3 | means this is not the first call, and the
!!         | calculation is to continue normally, but with
!!         | a change in input parameters other than
!!         | TOUT and ITASK.  Changes are allowed in
!!         | NEQ, ITOL, RTOL, ATOL, IOPT, LRW, LIW, JT, ML, MU,
!!         | and any optional inputs except H0, MXORDN, and MXORDS.
!!         | (See IWORK description for ML and MU.)
!!
!!
!! Note:  A preliminary call with TOUT = T is not counted
!! as a first call here, as no initialization or checking of
!! input is done.  (Such a call is sometimes useful for the
!! purpose of outputting the initial conditions.)
!! Thus the first call for which TOUT .ne. T requires
!! ISTATE = 1 on input.
!!
!! On output, ISTATE has the following values and meanings.
!!
!!  value.   |            descriptions
!!  -------- | -----------------------------------------------------------
!!       1   | means nothing was done; TOUT = T and ISTATE = 1 on input.
!!       2   | means the integration was performed successfully.
!!      -1   | means an excessive amount of work (more than MXSTEP
!!           | steps) was done on this call, before completing the
!!           | requested task, but the integration was otherwise
!!           | successful as far as T.  (MXSTEP is an optional input
!!           | and is normally 500.)  To continue, the user may
!!           | simply reset ISTATE to a value .gt. 1 and call again
!!           | (the excess work step counter will be reset to 0).
!!           | In addition, the user may increase MXSTEP to avoid
!!           | this error return (see below on optional inputs).
!!      -2   | means too much accuracy was requested for the precision
!!           | of the machine being used.  This was detected before
!!           | completing the requested task, but the integration
!!           | was successful as far as T.  To continue, the tolerance
!!           | parameters must be reset, and ISTATE must be set
!!           | to 3.  The optional output TOLSF may be used for this
!!           | purpose.  (Note: If this condition is detected before
!!           | taking any steps, then an illegal input return
!!           | (ISTATE = -3) occurs instead.)
!!      -3   | means illegal input was detected, before taking any
!!           | integration steps.  See written message for details.
!!           | Note:  If the solver detects an infinite loop of calls
!!           | to the solver with illegal input, it will cause
!!           | the run to stop.
!!      -4   | means there were repeated error test failures on
!!           | one attempted step, before completing the requested
!!           | task, but the integration was successful as far as T.
!!           | The problem may have a singularity, or the input
!!           | may be inappropriate.
!!      -5   | means there were repeated convergence test failures on
!!           | one attempted step, before completing the requested
!!           | task, but the integration was successful as far as T.
!!           | This may be caused by an inaccurate Jacobian matrix,
!!           | if one is being used.
!!      -6   | means EWT(i) became zero for some i during the
!!           | integration.  Pure relative error control (ATOL(i)=0.0)
!!           | was requested on a variable which has now vanished.
!!           | The integration was successful as far as T.
!!      -7   | means the length of RWORK and/or IWORK was too small to
!!           | proceed, but the integration was successful as far as T.
!!           | This happens when _DLSODA_ chooses to switch methods
!!           | but LRW and/or LIW is too small for the new method.
!!
!!
!! Note:  Since the normal output value of ISTATE is 2,
!! it does not need to be reset for normal continuation.
!! Also, since a negative input value of ISTATE will be
!! regarded as illegal, a negative output value requires the
!! user to change it, and possibly other inputs, before
!! calling the solver again.
!!
!! IOPT
!!
!! : an integer flag to specify whether or not any optional
!! inputs are being used on this call.  Input only.
!! The optional inputs are listed separately below.
!!          IOPT = 0 means no optional inputs are being used.
!!                   default values will be used in all cases.
!!          IOPT = 1 means one or more optional inputs are being used.
!!
!! RWORK
!!
!! : a real array (double precision) for work space, and (in the
!! first 20 words) for conditional and optional inputs and
!! optional outputs.
!!
!! As _DLSODA_ switches automatically between stiff and nonstiff
!! methods, the required length of RWORK can change during the
!! problem.  Thus the RWORK array passed to _DLSODA_ can either
!! have a static (fixed) length large enough for both methods,
!! or have a dynamic (changing) length altered by the calling
!! program in response to output from _DLSODA_.
!!
!!#### Fixed Length Case
!!```text
!!   If the RWORK length is to be fixed, it should be at least
!!        MAX (LRN, LRS),
!!   where LRN and LRS are the RWORK lengths required when the
!!   current method is nonstiff or stiff, respectively.
!!
!!   The separate RWORK length requirements LRN and LRS are
!!   as follows:
!!   IF NEQ is constant and the maximum method orders have
!!   their default values, then
!!      LRN = 20 + 16*NEQ,
!!      LRS = 22 + 9*NEQ + NEQ**2           if JT = 1 or 2,
!!      LRS = 22 + 10*NEQ + (2*ML+MU)*NEQ   if JT = 4 or 5.
!!   Under any other conditions, LRN and LRS are given by:
!!      LRN = 20 + NYH*(MXORDN+1) + 3*NEQ,
!!      LRS = 20 + NYH*(MXORDS+1) + 3*NEQ + LMAT,
!!   where
!!      NYH    = the initial value of NEQ,
!!      MXORDN = 12, unless a smaller value is given as an
!!               optional input,
!!      MXORDS = 5, unless a smaller value is given as an
!!               optional input,
!!      LMAT   = length of matrix work space:
!!      LMAT   = NEQ**2 + 2              if JT = 1 or 2,
!!      LMAT   = (2*ML + MU + 1)*NEQ + 2 if JT = 4 or 5.
!!```
!!
!!#### Dynamic Length Case
!!
!! If the length of RWORK is to be dynamic, then it should
!! be at least LRN or LRS, as defined above, depending on the
!! current method.
!!
!! Initially, it must be at least LRN (since
!! _DLSODA_ starts with the nonstiff method).
!!
!! On any return from _DLSODA_, the optional output MCUR indicates the
!! current method.  If MCUR differs from the value it had on the previous
!! return, or if there has only been one call to _DLSODA_ and MCUR is now 2,
!! then _DLSODA_ has switched methods during the last call, and the length
!! of RWORK should be reset (to LRN if MCUR = 1, or to LRS if MCUR = 2).
!! (An increase in the RWORK length is required if _DLSODA_ returned
!! ISTATE = -7, but not otherwise.)
!!
!! After resetting the length, call _DLSODA_ with ISTATE = 3
!! to signal that change.
!!
!! LRW
!!
!! : the length of the array RWORK, as declared by the user.
!! (This will be checked by the solver.)
!!
!! IWORK
!!
!! : an integer array for work space.
!! As _DLSODA_ switches automatically between stiff and nonstiff
!! methods, the required length of IWORK can change during
!! problem, between
!!             LIS = 20 + NEQ   and   LIN = 20,
!! respectively.  Thus the IWORK array passed to _DLSODA_ can
!! either have a fixed length of at least 20 + NEQ, or have a
!! dynamic length of at least LIN or LIS, depending on the
!! current method.  The comments on dynamic length under
!! RWORK above apply here.  Initially, this length need
!! only be at least LIN = 20 .
!!
!! The first few words of IWORK are used for conditional and
!! optional inputs and optional outputs.
!!
!! The following 2 words in IWORK are conditional inputs:
!!```text
!!   IWORK(1) = ML
!!   IWORK(2) = MU
!!```
!! These are the lower and upper half-bandwidths, respectively, of the
!! banded Jacobian, excluding the main diagonal.  The band is defined by
!! the matrix locations (i,j) with i-ML .le. j .le. i+MU.  ML and MU must
!! satisfy  0 .le.  ML,MU  .le. NEQ-1.  These are required if JT is 4 or 5,
!! and ignored otherwise.  ML and MU may in fact be the band parameters
!! for a matrix to which df/dy is only approximately equal.
!!
!! LIW
!!
!! : the length of the array IWORK, as declared by the user.
!! (This will be checked by the solver.)
!!
!! Note: The base addresses of the work arrays must not be
!! altered between calls to _DLSODA_ for the same problem.
!! The contents of the work arrays must not be altered
!! between calls, except possibly for the conditional and
!! optional inputs, and except for the last 3\*NEQ words of RWORK.
!! The latter space is used for internal scratch space, and so is
!! available for use by the user outside _DLSODA_ between calls, if
!! desired (but not for use by F or JAC).
!!
!! JAC
!!
!! : the name of the user-supplied routine to compute the
!! Jacobian matrix, df/dy, if JT = 1 or 4.  The JAC routine
!! is optional, but if the problem is expected to be stiff much
!! of the time, you are encouraged to supply JAC, for the sake
!! of efficiency.  (Alternatively, set JT = 2 or 5 to have
!! _DLSODA_ compute df/dy internally by difference quotients.)
!! If and when _DLSODA_ uses df/dy, it treats this NEQ by NEQ
!! matrix either as full (JT = 1 or 2), or as banded (JT =
!! 4 or 5) with half-bandwidths ML and MU (discussed under
!! IWORK above).  In either case, if JT = 1 or 4, the JAC
!! routine must compute df/dy as a function of the scalar t
!! and the vector y.  It is to have the form
!!```fortran
!!     SUBROUTINE JAC (NEQ, T, Y, ML, MU, PD, NROWPD)
!!     DOUBLE PRECISION T, Y(*), PD(NROWPD,*)
!!```
!! where NEQ, T, Y, ML, MU, and NROWPD are input and the array
!! PD is to be loaded with partial derivatives (elements of
!! the Jacobian matrix) on output.  PD must be given a first
!! dimension of NROWPD.  T and Y have the same meaning as in
!! Subroutine F.
!!
!! In the full matrix case (JT = 1), ML and MU are
!! ignored, and the Jacobian is to be loaded into PD in
!! columnwise manner, with df(i)/dy(j) loaded into PD(i,j).
!!
!! In the band matrix case (JT = 4), the elements
!! within the band are to be loaded into PD in columnwise
!! manner, with diagonal lines of df/dy loaded into the rows
!! of PD.  Thus df(i)/dy(j) is to be loaded into PD(i-j+MU+1,j).
!! ML and MU are the half-bandwidth parameters (see IWORK).
!! The locations in PD in the two triangular areas which
!! correspond to nonexistent matrix elements can be ignored
!! or loaded arbitrarily, as they are overwritten by _DLSODA_.
!!
!! JAC need not provide df/dy exactly.  A crude
!! approximation (possibly with a smaller bandwidth) will do.
!!
!! In either case, PD is preset to zero by the solver,
!! so that only the nonzero elements need be loaded by JAC.
!! Each call to JAC is preceded by a call to F with the same
!! arguments NEQ, T, and Y.  Thus to gain some efficiency,
!! intermediate quantities shared by both calculations may be
!! saved in a user Common block by F and not recomputed by JAC,
!! if desired.  Also, JAC may alter the Y array, if desired.
!! JAC must be declared External in the calling program.
!!
!! Subroutine JAC may access user-defined quantities in
!! NEQ(2),... and/or in Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in JAC) and/or Y has length exceeding NEQ(1).
!! See the descriptions of NEQ and Y above.
!!
!! JT
!!
!! : Jacobian type indicator.  Used only for input.
!! JT specifies how the Jacobian matrix df/dy will be
!! treated, if and when _DLSODA_ requires this matrix.
!! JT has the following values and meanings:
!!
!! value | description
!! ----- | ---------------------------------------------------------------
!!     1 | means a user-supplied full (NEQ by NEQ) Jacobian.
!!     2 | means an internally generated (difference quotient) full
!!       | Jacobian (using NEQ extra calls to F per df/dy value).
!!     4 | means a user-supplied banded Jacobian.
!!     5 | means an internally generated banded Jacobian (using
!!       | ML+MU+1 extra calls to F per df/dy evaluation).
!!
!!
!! If JT = 1 or 4, the user must supply a Subroutine JAC
!! (the name is arbitrary) as described above under JAC.
!! If JT = 2 or 5, a dummy argument can be used.
!!-----------------------------------------------------------------------
!!##### Optional Inputs.
!!
!! The following is a list of the optional inputs provided for in the
!! call sequence.  (See also Part 2.)  For each such input variable,
!! this table lists its name as used in this documentation, its
!! location in the call sequence, its meaning, and the default value.
!! The use of any of these inputs requires IOPT = 1, and in that
!! case all of these inputs are examined.  A value of zero for any
!! of these optional inputs will cause the default value to be used.
!! Thus to use a subset of the optional inputs, simply preload
!! locations 5 to 10 in RWORK and IWORK to 0.0 and 0 respectively, and
!! then set those of interest to nonzero values.
!!
!! Name   | Location  |   Meaning and Default Value
!! ------ | --------- | -------------------------------------------------
!! H0     | RWORK(5)  | the step size to be attempted on the first step.
!!        |           | The default value is determined by the solver.
!!        |           |
!! HMAX   | RWORK(6)  | the maximum absolute step size allowed.
!!        |           | The default value is infinite.
!!        |           |
!! HMIN   | RWORK(7)  | the minimum absolute step size allowed.
!!        |           | The default value is 0.  (This lower bound is not
!!        |           | enforced on the final step before reaching TCRIT
!!        |           | when ITASK = 4 or 5.)
!!        |           |
!! IXPR   | IWORK(5)  | flag to generate extra printing at method switches.
!!        |           | IXPR = 0 means no extra printing (the default).
!!        |           | IXPR = 1 means print data on each switch.
!!        |           | T, H, and NST will be printed on the same logical
!!        |           | unit as used for error messages.
!!        |           |
!! MXSTEP |IWORK(6)   | maximum number of (internally defined) steps
!!        |           | allowed during one call to the solver.
!!        |           | The default value is 500.
!!        |           |
!! MXHNIL |IWORK(7)   | maximum number of messages printed (per problem)
!!        |           | warning that T + H = T on a step (H = step size).
!!        |           | This must be positive to result in a non-default
!!        |           | value.  The default value is 10.
!!        |           |
!! MXORDN |IWORK(8)   | the maximum order to be allowed for the nonstiff
!!        |           | (Adams) method.  the default value is 12.
!!        |           | if MXORDN exceeds the default value, it will
!!        |           | be reduced to the default value.
!!        |           | MXORDN is held constant during the problem.
!!        |           |
!! MXORDS |IWORK(9)   | the maximum order to be allowed for the stiff
!!        |           | (BDF) method.  The default value is 5.
!!        |           | If MXORDS exceeds the default value, it will
!!        |           | be reduced to the default value.
!!        |           | MXORDS is held constant during the problem.
!!
!!
!! -----------------------------------------------------------------------
!!##### Optional Outputs.
!!
!! As optional additional output from _DLSODA_, the variables listed
!! below are quantities related to the performance of _DLSODA_
!! which are available to the user.  These are communicated by way of
!! the work arrays, but also have internal mnemonic names as shown.
!! except where stated otherwise, all of these outputs are defined
!! on any successful return from _DLSODA_, and on any return with
!! ISTATE = -1, -2, -4, -5, or -6.  On an illegal input return
!! (ISTATE = -3), they will be unchanged from their existing values
!! (if any), except possibly for TOLSF, LENRW, and LENIW.
!! On any error return, outputs relevant to the error will be defined,
!! as noted below.
!!
!! Name   |  Location |    Meaning
!! ------ | --------- | -------------------------------------------------
!! HU     | RWORK(11) | the step size in t last used (successfully).
!!        |           |
!! HCUR   | RWORK(12) | the step size to be attempted on the next step.
!!        |           |
!! TCUR   | RWORK(13) | the current value of the independent variable
!!        |           | which the solver has actually reached, i.e. the
!!        |           | current internal mesh point in t.  On output, TCUR
!!        |           | will always be at least as far as the argument
!!        |           | T, but may be farther (if interpolation was done).
!!        |           |
!! TOLSF  | RWORK(14) | a tolerance scale factor, greater than 1.0,
!!        |           | computed when a request for too much accuracy was
!!        |           | detected (ISTATE = -3 if detected at the start of
!!        |           | the problem, ISTATE = -2 otherwise).  If ITOL is
!!        |           | left unaltered but RTOL and ATOL are uniformly
!!        |           | scaled up by a factor of TOLSF for the next call,
!!        |           | then the solver is deemed likely to succeed.
!!        |           | (The user may also ignore TOLSF and alter the
!!        |           | tolerance parameters in any other way appropriate.)
!!        |           |
!! TSW    | RWORK(15) | the value of t at the time of the last method
!!        |           | switch, if any.
!!        |           |
!! NST    | IWORK(11) | the number of steps taken for the problem so far.
!!        |           |
!! NFE    | IWORK(12) | the number of f evaluations for the problem so far.
!!        |           |
!! NJE    | IWORK(13) | the number of Jacobian evaluations (and of matrix
!!        |           | LU decompositions) for the problem so far.
!!        |           |
!! NQU    | IWORK(14) | the method order last used (successfully).
!!        |           |
!! NQCUR  | IWORK(15) | the order to be attempted on the next step.
!!        |           |
!! IMXER  | IWORK(16) | the index of the component of largest magnitude in
!!        |           | the weighted local error vector ( E(i)/EWT(i) ),
!!        |           | on an error return with ISTATE = -4 or -5.
!!        |           |
!! LENRW  | IWORK(17) | the length of RWORK actually required, assuming
!!        |           | that the length of RWORK is to be fixed for the
!!        |           | rest of the problem, and that switching may occur.
!!        |           | This is defined on normal returns and on an illegal
!!        |           | input return for insufficient storage.
!!        |           |
!! LENIW  | IWORK(18) | the length of IWORK actually required, assuming
!!        |           | that the length of IWORK is to be fixed for the
!!        |           | rest of the problem, and that switching may occur.
!!        |           | This is defined on normal returns and on an illegal
!!        |           | input return for insufficient storage.
!!        |           |
!! MUSED  | IWORK(19) | the method indicator for the last successful step:
!!        |           | 1 means Adams (nonstiff), 2 means BDF (stiff).
!!        |           |
!! MCUR   | IWORK(20) | the current method indicator:
!!        |           | 1 means Adams (nonstiff), 2 means BDF (stiff).
!!        |           | This is the method to be attempted
!!        |           | on the next step.  Thus it differs from MUSED
!!        |           | only if a method switch has just been made.
!!
!!
!! The following two arrays are segments of the RWORK array which
!! may also be of interest to the user as optional outputs.
!! For each array, the table below gives its internal name,
!! its base address in RWORK, and its description.
!!
!! Name   | Base Address  |   Description
!! ------ | ------------- | ---------------------------------------------
!! YH     | 21            |the Nordsieck history array, of size NYH by
!!        |               |(NQCUR + 1), where NYH is the initial value
!!        |               |of NEQ.  For j = 0,1,...,NQCUR, column j+1
!!        |               |of YH contains HCUR\*\*j/factorial(j) times
!!        |               |the j-th derivative of the interpolating
!!        |               |polynomial currently representing the solution,
!!        |               |evaluated at T = TCUR.
!!        |               |
!! ACOR   |  LACOR        |array of size NEQ used for the accumulated
!!        | (from Common  |corrections on each step, scaled on output
!!        |   as noted)   |to represent the estimated local error in y
!!        |               |on the last step.  This is the vector E in
!!        |               |the description of the error control.  It is
!!        |               |defined only on a successful return from
!!        |               |_DLSODA_.  The base address LACOR is obtained by
!!        |               |including in the user's program the
!!        |               |following 2 lines:
!!        |               |    COMMON /DLS001/ RLS(218), ILS(37)
!!        |               |    LACOR = ILS(22)
!!
!!-----------------------------------------------------------------------
!!#### Part 2.  Other Routines Callable.
!!
!! The following are optional calls which the user may make to
!! gain additional capabilities in conjunction with _DLSODA_.
!! (The routines XSETUN and XSETF are designed to conform to the
!! SLATEC error handling package.)
!!
!!  Form of Call                | Function
!!  --------------------------- | ---------------------------------------
!!  CALL XSETUN(LUN)            | set the logical unit number, LUN, for
!!                              | output of messages from _DLSODA_, if
!!                              | the default is not desired.
!!                              | The default value of LUN is 6.
!!                              |
!!  CALL XSETF(MFLAG)           | set a flag to control the printing of
!!                              | messages by _DLSODA_.
!!                              | MFLAG = 0 means do not print. (Danger:
!!                              | This risks losing valuable information.)
!!                              | MFLAG = 1 means print (the default).
!!                              |
!!                              | Either of the above calls may be made at
!!                              | any time and will take effect immediately.
!!                              |
!!  CALL DSRCMA(RSAV,ISAV,JOB)  | saves and restores the contents of
!!                              | the internal Common blocks used by
!!                              | _DLSODA_ (see Part 3 below).
!!                              | RSAV must be a real array of length 240
!!                              | or more, and ISAV must be an integer
!!                              | array of length 46 or more.
!!                              | JOB=1 means save Common into RSAV/ISAV.
!!                              | JOB=2 means restore Common from RSAV/ISAV.
!!                              |    DSRCMA is useful if one is
!!                              | interrupting a run and restarting
!!                              | later, or alternating between two or
!!                              | more problems solved with _DLSODA_.
!!                              |
!!  CALL DINTDY(,,,,,)          | provide derivatives of y, of various
!!       (see below)            | orders, at a specified point t, if
!!                              | desired.  It may be called only after
!!                              | a successful return from _DLSODA_.
!!
!!
!! The detailed instructions for using DINTDY are as follows:
!!
!! The form of the call is:
!!```fortran
!!   CALL DINTDY (T, K, RWORK(21), NYH, DKY, IFLAG)
!!```
!! The input parameters are:
!!
!! T
!!
!! : value of independent variable where answers are desired
!! (normally the same as the T last returned by _DLSODA_).
!! For valid results, T must lie between TCUR - HU and TCUR.
!! (See optional outputs for TCUR and HU.)
!!
!! K
!!
!! : integer order of the derivative desired.  K must satisfy
!! 0 .le. K .le. NQCUR, where NQCUR is the current order
!! (see optional outputs).  The capability corresponding
!! to K = 0, i.e. computing y(T), is already provided
!! by _DLSODA_ directly.  Since NQCUR .ge. 1, the first
!! derivative dy/dt is always available with DINTDY.
!!
!! RWORK(21)
!!
!! : the base address of the history array YH.
!!
!! NYH
!! : column length of YH, equal to the initial value of NEQ.
!!
!! The output parameters are:
!!
!! DKY
!! : a real array of length NEQ containing the computed value
!! of the K-th derivative of y(t).
!!
!! IFLAG
!! : integer flag, returned as 0 if K and T were legal,
!! -1 if K was illegal, and -2 if T was illegal.
!! On an error return, a message is also written.
!!-----------------------------------------------------------------------
!!#### Part 3.  Interrupting and Continuing
!!
!! If the solution of a given problem by _DLSODA_ is to be interrupted
!! and then later continued, such as when restarting an interrupted run
!! or alternating between two or more problems, the user should save,
!! following the return from the last _DLSODA_ call prior to the
!! interruption, the contents of the call sequence variables and state
!! and later restore these values before the
!! next _DLSODA_ call for that problem.  To save and restore the current
!! state, use Subroutine DSRCMA (see Part 2 above).
!!
!!-----------------------------------------------------------------------
!!#### Part 4.  Optionally Replaceable Solver Routines.
!!
!! Below is a description of a routine in the _DLSODA_ package which
!! relates to the measurement of errors, and can be
!! replaced by a user-supplied version, if desired.  However, since such
!! a replacement may have a major impact on performance, it should be
!! done only when absolutely necessary, and only with great caution.
!! (Note: The means by which the package version of a routine is
!! superseded by the user's version may be system-dependent.)
!!
!!##### DEWSET
!! The following subroutine is called just before each internal
!! integration step, and sets the array of error weights, EWT, as
!! described under ITOL/RTOL/ATOL above:
!!```fortran
!!     Subroutine DEWSET (NEQ, ITOL, RTOL, ATOL, YCUR, EWT)
!!```
!! where NEQ, ITOL, RTOL, and ATOL are as in the _DLSODA_ call sequence,
!! YCUR contains the current dependent variable vector, and
!! EWT is the array of weights set by DEWSET.
!!
!! If the user supplies this subroutine, it must return in EWT(i)
!! (i = 1,...,NEQ) a positive quantity suitable for comparing errors
!! in y(i) to.  The EWT array returned by DEWSET is passed to the
!! DMNORM routine, and also used by _DLSODA_ in the computation
!! of the optional output IMXER, and the increments for difference
!! quotient Jacobians.
!!
!! In the user-supplied version of DEWSET, it may be desirable to use
!! the current values of derivatives of y.  Derivatives up to order NQ
!! are available from the history array YH, described above under
!! optional outputs.  In DEWSET, YH is identical to the YCUR array,
!! extended to NQ + 1 columns with a column length of NYH and scale
!! factors of H\*\*j/factorial(j).  On the first call for the problem,
!! given by NST = 0, NQ is 1 and H is temporarily set to 1.0.
!! NYH is the initial value of NEQ.  The quantities NQ, H, and NST
!! can be obtained by including in DEWSET the statements:
!!```fortran
!!     DOUBLE PRECISION RLS
!!     COMMON /DLS001/ RLS(218),ILS(37)
!!     NQ = ILS(33)
!!     NST = ILS(34)
!!     H = RLS(212)
!!```
!! Thus, for example, the current value of dy/dt can be obtained as
!! YCUR(NYH+i)/H  (i=1,...,NEQ)  (and the division by H is
!! unnecessary when NST = 0).
!!
!!-----------------------------------------------------------------------
!!### Pedigree:
!! _DLSODA_ is derived from the Livermore Solver for Ordinary
!! Differential Equations package ODEPACK, and is
!! based on the 12 November 2003 version in double precision.
!!
!!### Authors:
!!```text
!!    Alan C. Hindmarsh
!!    Center for Applied Scientific Computing, L-561
!!    Lawrence Livermore National Laboratory
!!    Livermore, CA 94551
!!```
!! and
!!```text
!!    Linda R. Petzold
!!    Univ. of California at Santa Barbara
!!    Dept. of Computer Science
!!    Santa Barbara, CA 93106
!!```
!!
!!### References:
!! 1.  Alan C. Hindmarsh,  ODEPACK, A Systematized Collection of ODE
!!     Solvers, in Scientific Computing, R. S. Stepleman et al. (Eds.),
!!     North-Holland, Amsterdam, 1983, pp. 55-64.
!! 2.  Linda R. Petzold, Automatic Selection of Methods for Solving
!!     Stiff and Nonstiff Systems of Ordinary Differential Equations,
!!     Siam J. Sci. Stat. Comput. 4 (1983), pp. 136-148.
!!
!!-----------------------------------------------------------------------
!!#### Other routines in the _DLSODA_ package.
!!
!! In addition to Subroutine _DLSODA_, the _DLSODA_ package includes the
!! following subroutines and function routines:
!!
!!  DINTDY
!!
!!  : computes an interpolated value of the y vector at t = TOUT.
!!
!!  DSTODA
!!
!!  : is the core integrator, which does one step of the
!!  integration and the associated error control.
!!
!!  DCFODE
!!
!!  : sets all method coefficients and test constants.
!!
!!  DPRJA
!!
!!  : computes and preprocesses the Jacobian matrix J = df/dy
!!  and the Newton iteration matrix P = I - h\*l0\*J.
!!
!!  DSOLSY
!!
!!  : manages solution of linear system in chord iteration.
!!
!!  DEWSET
!!
!!  : sets the error weight vector EWT before each step.
!!
!!  DMNORM
!!
!!  : computes the weighted max-norm of a vector.
!!
!!  DFNORM
!!
!!  : computes the norm of a full matrix consistent with the
!!  weighted max-norm on vectors.
!!
!!  DBNORM
!!
!!  : computes the norm of a band matrix consistent with the
!!  weighted max-norm on vectors.
!!
!!  DSRCMA
!!
!!  : is a user-callable routine to save and restore
!!  the contents of the internal Common blocks.
!!
!!  DGEFA and DGESL
!!
!!  : are routines from LINPACK for solving full
!!  systems of linear algebraic equations.
!!
!!  DGBFA and DGBSL
!!
!!  : are routines from LINPACK for solving banded
!!  linear systems.
!!
!!  XERRWD, XSETUN, XSETF, and IXSAV
!!
!!  : handle the printing of all
!!   error messages and warnings.  XERRWD is machine-dependent.
!!
!! *Note*:  _DMNORM_, _DFNORM_, _DBNORM_, and _IXSAV_ are
!! function routines.  All the others are subroutines.
!!
!!-----------------------------------------------------------------------
! ### REVISION HISTORY  (YYYYMMDD)
!  19811102  DATE WRITTEN
!  19820126  Fixed bug in tests of work space lengths;
!            minor corrections in main prologue and comments.
!  19870330  Major update: corrected comments throughout;
!            removed TRET from Common; rewrote EWSET with 4 loops;
!            fixed t test in INTDY; added Cray directives in STODA;
!            in STODA, fixed DELP init. and logic around PJAC call;
!            combined routines to save/restore Common;
!            passed LEVEL = 0 in error message calls (except run abort).
!  19970225  Fixed lines setting JSTART = -2 in Subroutine LSODA.
!  20010425  Major update: convert source lines to upper case;
!            added *DECK lines; changed from 1 to * in dummy dimensions;
!            changed names R1MACH/D1MACH to RUMACH/DUMACH;
!            renamed routines for uniqueness across single/double prec.;
!            converted intrinsic names to generic form;
!            removed ILLIN and NTREP (data loaded) from Common;
!            removed all 'own' variables from Common;
!            changed error messages to quoted strings;
!            replaced XERRWV/XERRWD with 1993 revised version;
!            converted prologues, comments, error messages to mixed case;
!            numerous corrections to prologues and internal comments.
!  20010507  Converted single precision source to double precision.
!  20010613  Revised excess accuracy test (to match rest of ODEPACK).
!  20010808  Fixed bug in DPRJA (matrix in DBNORM call).
!  20020502  Corrected declarations in descriptions of user routines.
!  20031105  Restored 'own' variables to Common blocks, to enable
!            interrupt/restart feature.
!  20031112  Added SAVE statements for data-loaded constants.
! -----------------------------------------------------------------------
recursive subroutine dlsoda(me,Neq,Y,T,Tout,Itol,Rtol,Atol,Itask,Istate,Iopt,Rwork,Lrw,Iwork,Liw,Jt)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    logical :: first_step   !! the first step of the problem (ISTATE = 1)
    integer                     :: Neq(*)
    real(wp)               :: Y(*)
    real(wp),intent(inout) :: T
    real(wp),intent(in) :: Tout
    integer, intent(in) :: Itol
    real(wp), intent(in) :: Rtol(*)
    real(wp), intent(in) :: Atol(*)
    integer, intent(in) :: Itask
    integer, intent(inout) :: Istate
    integer, intent(in) :: Iopt
    integer, intent(in) :: Lrw
    real(wp),intent(inout) :: Rwork(Lrw)
    integer, intent(in) :: Liw
    integer,intent(inout)       :: Iwork(Liw)
    integer, intent(in) :: Jt

    real(wp) :: atoli, ayi, big, ewti, h0, hmax, hmx, rh, rtoli, &
              & size, sum, tcrit, tdist, tnext, tol, tolsf, tp, w0
    integer :: i, i1, i2, iflag, imxer, kgo, len1, len1c, len1n, len1s, &
             & len2, leniw, leniwc, lenrw, lenrwc, lenwm, lf0 , ml, mu
    logical :: ihit
    integer, parameter :: mord(2) = [12, 5]   !! default maximum orders (Adams, BDF)
    character(60) :: msg
    integer, parameter :: mxhnl0 = 10, mxstp0 = 500   !! default MXHNIL, MXSTEP
    !
    ! -----------------------------------------------------------------------
    !  The following two internal Common blocks contain
    !  (a) variables which are local to any subroutine but whose values must
    !      be preserved between calls to the routine ("own" variables), and
    !  (b) variables which are communicated between subroutines.
    !  The block DLS001 is declared in subroutines DLSODA, DINTDY, DSTODA,
    !  DPRJA, and DSOLSY.
    !  The type(DLSA01)::DLSA is declared in subroutines DLSODA, DSTODA, and DPRJA.
    !  Groups of variables are replaced by dummy arrays in the Common
    !  declarations in routines where those variables are not used.
    ! -----------------------------------------------------------------------
    !
    ihit = .false.
    ! -----------------------------------------------------------------------
    !  Block A.
    !  This code block is executed on every call.
    !  It tests ISTATE and ITASK for legality and branches appropriately.
    !  If ISTATE .gt. 1 but the flag INIT shows that initialization has
    !  not yet been done, an error return occurs.
    !  If ISTATE = 1 and TOUT = T, return immediately.
    ! -----------------------------------------------------------------------
    first_step = .false.
    if ( Istate<1 .or. Istate>3 ) then
        msg = 'DLSODA-  ISTATE (=I1) illegal.'
        call me%xerrwd(msg,30,1,0,1,Istate,0,0,0.0_wp,0.0_wp)
        if ( Istate<0 ) then
            msg = 'DLSODA-  Run aborted.. apparent infinite loop.    '
            call me%xerrwd(msg,50,303,2,0,0,0,0,0.0_wp,0.0_wp)
            return
        endif
        Istate = -3
        return
    endif
    if ( Itask<1 .or. Itask>5 ) then
        msg = 'DLSODA-  ITASK (=I1) illegal. '
        call me%xerrwd(msg,30,2,0,1,Itask,0,0,0.0_wp,0.0_wp)
        Istate = -3
        return
    endif
    if ( Istate==1 ) then
        me%dls1%init = 0
        if ( Tout==T ) return
    else
        if ( me%dls1%init==0 ) then
            msg = 'DLSODA-  ISTATE .gt. 1 but DLSODA not initialized.'
            call me%xerrwd(msg,50,3,0,0,0,0,0,0.0_wp,0.0_wp)
            Istate = -3
            return
        endif
    endif
    if ( Istate/=2 ) then   ! (ISTATE = 2: skip to the stop conditions, Block D)
        ! -----------------------------------------------------------------------
        !  Block B.
        !  The next code block is executed for the initial call (ISTATE = 1),
        !  or for a continuation call with parameter changes (ISTATE = 3).
        !  It contains checking of all inputs and various initializations.
        !
        !  First check legality of the non-optional inputs NEQ, ITOL, IOPT,
        !  JT, ML, and MU.
        ! -----------------------------------------------------------------------
        if ( Neq(1)<=0 ) then
            msg = 'DLSODA-  NEQ (=I1) .lt. 1     '
            call me%xerrwd(msg,30,4,0,1,Neq(1),0,0,0.0_wp,0.0_wp)
            Istate = -3
            return
        endif
        if ( Istate/=1 ) then
            if ( Neq(1)>me%dls1%n ) then
                msg = 'DLSODA-  ISTATE = 3 and NEQ increased (I1 to I2). '
                call me%xerrwd(msg,50,5,0,2,me%dls1%n,Neq(1),0,0.0_wp,0.0_wp)
                Istate = -3
                return
            endif
        endif
        me%dls1%n = Neq(1)
        if ( Itol<1 .or. Itol>4 ) then
            msg = 'DLSODA-  ITOL (=I1) illegal.  '
            call me%xerrwd(msg,30,6,0,1,Itol,0,0,0.0_wp,0.0_wp)
            Istate = -3
            return
        endif
        if ( Iopt<0 .or. Iopt>1 ) then
            msg = 'DLSODA-  IOPT (=I1) illegal.  '
            call me%xerrwd(msg,30,7,0,1,Iopt,0,0,0.0_wp,0.0_wp)
            Istate = -3
            return
        endif
        if ( Jt==3 .or. Jt<1 .or. Jt>5 ) then
            msg = 'DLSODA-  JT (=I1) illegal.    '
            call me%xerrwd(msg,30,8,0,1,Jt,0,0,0.0_wp,0.0_wp)
            Istate = -3
            return
        endif
        me%dlsa%jtyp = Jt
        if ( Jt>2 ) then
            ml = Iwork(1)
            mu = Iwork(2)
            if ( ml<0 .or. ml>=me%dls1%n ) then
                msg = 'DLSODA-  ML (=I1) illegal: .lt.0 or .ge.NEQ (=I2) '
                call me%xerrwd(msg,50,9,0,2,ml,Neq(1),0,0.0_wp,0.0_wp)
                Istate = -3
                return
            endif
            if ( mu<0 .or. mu>=me%dls1%n ) then
                msg = 'DLSODA-  MU (=I1) illegal: .lt.0 or .ge.NEQ (=I2) '
                call me%xerrwd(msg,50,10,0,2,mu,Neq(1),0,0.0_wp,0.0_wp)
                Istate = -3
                return
            endif
        endif
        !  Next process and check the optional inputs. --------------------------
        if ( Iopt==1 ) then
            me%dlsa%ixpr = Iwork(5)
            if ( me%dlsa%ixpr<0 .or. me%dlsa%ixpr>1 ) then
                msg = 'DLSODA-  IXPR (=I1) illegal.  '
                call me%xerrwd(msg,30,11,0,1,me%dlsa%ixpr,0,0,0.0_wp,0.0_wp)
                Istate = -3
                return
            endif
            me%dls1%mxstep = Iwork(6)
            if ( me%dls1%mxstep<0 ) then
                msg = 'DLSODA-  MXSTEP (=I1) .lt. 0  '
                call me%xerrwd(msg,30,12,0,1,me%dls1%mxstep,0,0,0.0_wp,0.0_wp)
                Istate = -3
                return
            endif
            if ( me%dls1%mxstep==0 ) me%dls1%mxstep = mxstp0
            me%dls1%mxhnil = Iwork(7)
            if ( me%dls1%mxhnil<0 ) then
                msg = 'DLSODA-  MXHNIL (=I1) .lt. 0  '
                call me%xerrwd(msg,30,13,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                Istate = -3
                return
            endif
            if ( me%dls1%mxhnil==0 ) me%dls1%mxhnil = mxhnl0
            if ( Istate==1 ) then
                h0 = Rwork(5)
                me%dlsa%mxordn = Iwork(8)
                if ( me%dlsa%mxordn<0 ) then
                    msg = 'DLSODA-  MXORDN (=I1) .lt. 0  '
                    call me%xerrwd(msg,30,28,0,1,me%dlsa%mxordn,0,0,0.0_wp,0.0_wp)
                    Istate = -3
                    return
                endif
                if ( me%dlsa%mxordn==0 ) me%dlsa%mxordn = 100
                me%dlsa%mxordn = min(me%dlsa%mxordn,mord(1))
                me%dlsa%mxords = Iwork(9)
                if ( me%dlsa%mxords<0 ) then
                    msg = 'DLSODA-  MXORDS (=I1) .lt. 0  '
                    call me%xerrwd(msg,30,29,0,1,me%dlsa%mxords,0,0,0.0_wp,0.0_wp)
                    Istate = -3
                    return
                endif
                if ( me%dlsa%mxords==0 ) me%dlsa%mxords = 100
                me%dlsa%mxords = min(me%dlsa%mxords,mord(2))
                if ( (Tout-T)*h0<0.0_wp ) then
                    msg = 'DLSODA-  TOUT (=R1) behind T (=R2)      '
                    call me%xerrwd(msg,40,14,0,0,0,0,2,Tout,T)
                    msg = '      Integration direction is given by H0 (=R1)  '
                    call me%xerrwd(msg,50,14,0,0,0,0,1,h0,0.0_wp)
                    Istate = -3
                    return
                endif
            endif
            hmax = Rwork(6)
            if ( hmax<0.0_wp ) then
                msg = 'DLSODA-  HMAX (=R1) .lt. 0.0  '
                call me%xerrwd(msg,30,15,0,0,0,0,1,hmax,0.0_wp)
                Istate = -3
                return
            endif
            me%dls1%hmxi = 0.0_wp
            if ( hmax>0.0_wp ) me%dls1%hmxi = 1.0_wp/hmax
            me%dls1%hmin = Rwork(7)
            if ( me%dls1%hmin<0.0_wp ) then
                msg = 'DLSODA-  HMIN (=R1) .lt. 0.0  '
                call me%xerrwd(msg,30,16,0,0,0,0,1,me%dls1%hmin,0.0_wp)
                Istate = -3
                return
            endif
        else
            me%dlsa%ixpr = 0
            me%dls1%mxstep = mxstp0
            me%dls1%mxhnil = mxhnl0
            me%dls1%hmxi = 0.0_wp
            me%dls1%hmin = 0.0_wp
            if ( Istate==1 ) then
                h0 = 0.0_wp
                me%dlsa%mxordn = mord(1)
                me%dlsa%mxords = mord(2)
            endif
        endif
        ! -----------------------------------------------------------------------
        !  Set work array pointers and check lengths LRW and LIW.
        !  If ISTATE = 1, METH is initialized to 1 here to facilitate the
        !  checking of work space lengths.
        !  Pointers to segments of RWORK and IWORK are named by prefixing L to
        !  the name of the segment.  E.g., the segment YH starts at RWORK(LYH).
        !  Segments of RWORK (in order) are denoted  YH, WM, EWT, SAVF, ACOR.
        !  If the lengths provided are insufficient for the current method,
        !  an error return occurs.  This is treated as illegal input on the
        !  first call, but as a problem interruption with ISTATE = -7 on a
        !  continuation call.  If the lengths are sufficient for the current
        !  method but not for both methods, a warning message is sent.
        ! -----------------------------------------------------------------------
        if ( Istate==1 ) me%dls1%meth = 1
        if ( Istate==1 ) me%dls1%nyh = me%dls1%n
        me%dls1%lyh = 21
        len1n = 20 + (me%dlsa%mxordn+1)*me%dls1%nyh
        len1s = 20 + (me%dlsa%mxords+1)*me%dls1%nyh
        me%dls1%lwm = len1s + 1

        lenwm = 0
        if ( Jt<=2 ) lenwm = me%dls1%n*me%dls1%n + 2
        if ( Jt>=4 ) lenwm = (2*ml+mu+1)*me%dls1%n + 2

        len1s = len1s + lenwm
        len1c = len1n
        if ( me%dls1%meth==2 ) len1c = len1s
        len1 = max(len1n,len1s)
        len2 = 3*me%dls1%n
        lenrw = len1 + len2
        lenrwc = len1c + len2
        Iwork(17) = lenrw
        me%dls1%liwm = 1
        leniw = 20 + me%dls1%n
        leniwc = 20
        if ( me%dls1%meth==2 ) leniwc = leniw
        Iwork(18) = leniw
        if ( Istate==1 .and. Lrw<lenrwc ) then
            msg = 'DLSODA-  RWORK length needed, LENRW (=I1), exceeds LRW (=I2)'
            call me%xerrwd(msg,60,17,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
            Istate = -3
            return
        endif
        if ( Istate==1 .and. Liw<leniwc ) then
            msg = 'DLSODA-  IWORK length needed, LENIW (=I1), exceeds LIW (=I2)'
            call me%xerrwd(msg,60,18,0,2,leniw,Liw,0,0.0_wp,0.0_wp)
            Istate = -3
            return
        endif
        if ( Istate==3 .and. Lrw<lenrwc ) then
            call rwork_too_small()
            return
        endif
        if ( Istate==3 .and. Liw<leniwc ) then
            call iwork_too_small()
            return
        endif
        me%dls1%lewt = len1 + 1
        me%dlsa%insufr = 0
        if ( Lrw<lenrw ) then
            me%dlsa%insufr = 2
            me%dls1%lewt = len1c + 1
            msg = 'DLSODA-  Warning.. RWORK length is sufficient for now, but  '
            call me%xerrwd(msg,60,103,0,0,0,0,0,0.0_wp,0.0_wp)
            msg = '      may not be later.  Integration will proceed anyway.   '
            call me%xerrwd(msg,60,103,0,0,0,0,0,0.0_wp,0.0_wp)
            msg = '      Length needed is LENRW = I1, while LRW = I2.'
            call me%xerrwd(msg,50,103,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
        endif
        me%dls1%lsavf = me%dls1%lewt + me%dls1%n
        me%dls1%lacor = me%dls1%lsavf + me%dls1%n
        me%dlsa%insufi = 0
        if ( Liw<leniw ) then
            me%dlsa%insufi = 2
            msg = 'DLSODA-  Warning.. IWORK length is sufficient for now, but  '
            call me%xerrwd(msg,60,104,0,0,0,0,0,0.0_wp,0.0_wp)
            msg = '      may not be later.  Integration will proceed anyway.   '
            call me%xerrwd(msg,60,104,0,0,0,0,0,0.0_wp,0.0_wp)
            msg = '      Length needed is LENIW = I1, while LIW = I2.'
            call me%xerrwd(msg,50,104,0,2,leniw,Liw,0,0.0_wp,0.0_wp)
        endif
        !  Check RTOL and ATOL for legality. ------------------------------------
        rtoli = Rtol(1)
        atoli = Atol(1)
        do i = 1, me%dls1%n
            if ( Itol>=3 ) rtoli = Rtol(i)
            if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
            if ( rtoli<0.0_wp ) then
                msg = 'DLSODA-  RTOL(I1) is R1 .lt. 0.0        '
                call me%xerrwd(msg,40,19,0,1,i,0,1,rtoli,0.0_wp)
                Istate = -3
                return
            endif
            if ( atoli<0.0_wp ) then
                msg = 'DLSODA-  ATOL(I1) is R1 .lt. 0.0        '
                call me%xerrwd(msg,40,20,0,1,i,0,1,atoli,0.0_wp)
                Istate = -3
                return
            endif
        enddo
        if ( Istate==1 ) then
            ! -----------------------------------------------------------------------
            !  Block C.
            !  The next block is for the initial call only (ISTATE = 1).
            !  It contains all remaining initializations, the initial call to F,
            !  and the calculation of the initial step size.
            !  The error weights in EWT are inverted after being loaded.
            ! -----------------------------------------------------------------------
            me%dls1%uround = epsilon(0.0_wp)
            me%dls1%tn = T
            me%dlsa%tsw = T
            me%dls1%maxord = me%dlsa%mxordn
            if ( Itask==4 .or. Itask==5 ) then
                tcrit = Rwork(1)
                if ( (tcrit-Tout)*(Tout-T)<0.0_wp ) then
                    msg = 'DLSODA-  ITASK = 4 or 5 and TCRIT (=R1) behind TOUT (=R2)   '
                    call me%xerrwd(msg,60,25,0,0,0,0,2,tcrit,Tout)
                    Istate = -3
                    return
                endif
                if ( h0/=0.0_wp .and. (T+h0-tcrit)*h0>0.0_wp ) h0 = tcrit - T
            endif
            me%dls1%jstart = 0
            me%dls1%nhnil = 0
            me%dls1%nst = 0
            me%dls1%nje = 0
            me%dls1%nslast = 0
            me%dls1%hu = 0.0_wp
            me%dls1%nqu = 0
            me%dlsa%mused = 0
            me%dls1%miter = 0
            me%dls1%ccmax = 0.3_wp
            me%dls1%maxcor = 3
            me%dls1%msbp = 20
            me%dls1%mxncf = 10
            !  Initial call to F.  (LF0 points to YH(*,2).) -------------------------
            lf0 = me%dls1%lyh + me%dls1%nyh
            call me%call_ode_f(Neq,T,Y,Rwork(lf0))
            me%dls1%nfe = 1
            !  Load the initial value vector in YH. ---------------------------------
            do i = 1, me%dls1%n
                Rwork(i+me%dls1%lyh-1) = Y(i)
            enddo
            !  Load and invert the EWT array.  (H is temporarily set to 1.0.) -------
            me%dls1%nq = 1
            me%dls1%h = 1.0_wp
            call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
            do i = 1, me%dls1%n
                if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                    ewti = Rwork(me%dls1%lewt+i-1)
                    msg = 'DLSODA-  EWT(I1) is R1 .le. 0.0         '
                    call me%xerrwd(msg,40,21,0,1,i,0,1,ewti,0.0_wp)
                    Istate = -3
                    return
                endif
                Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
            enddo
            ! -----------------------------------------------------------------------
            !  The coding below computes the step size, H0, to be attempted on the
            !  first step, unless the user has supplied a value for this.
            !  First check that TOUT - T differs significantly from zero.
            !  A scalar tolerance quantity TOL is computed, as MAX(RTOL(i))
            !  if this is positive, or MAX(ATOL(i)/ABS(Y(i))) otherwise, adjusted
            !  so as to be between 100*UROUND and 1.0E-3.
            !  Then the computed value H0 is given by:
            !
            !    H0**(-2)  =  1./(TOL * w0**2)  +  TOL * (norm(F))**2
            !
            !  where   w0     = MAX ( ABS(T), ABS(TOUT) ),
            !          F      = the initial value of the vector f(t,y), and
            !          norm() = the weighted vector norm used throughout, given by
            !                   the DMNORM function routine, and weighted by the
            !                   tolerances initially loaded into the EWT array.
            !  The sign of H0 is inferred from the initial values of TOUT and T.
            !  ABS(H0) is made .le. ABS(TOUT-T) in any case.
            ! -----------------------------------------------------------------------
            if ( h0==0.0_wp ) then
                tdist = abs(Tout-T)
                w0 = max(abs(T),abs(Tout))
                if ( tdist<2.0_wp*me%dls1%uround*w0 ) then
                    msg = 'DLSODA-  TOUT(=R1) too close to T(=R2) to start integration.'
                    call me%xerrwd(msg,60,22,0,0,0,0,2,Tout,T)
                    Istate = -3
                    return
                endif
                tol = Rtol(1)
                if ( Itol>2 ) then
                    do i = 1, me%dls1%n
                        tol = max(tol,Rtol(i))
                    enddo
                endif
                if ( tol<=0.0_wp ) then
                    atoli = Atol(1)
                    do i = 1, me%dls1%n
                        if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
                        ayi = abs(Y(i))
                        if ( ayi/=0.0_wp ) tol = max(tol,atoli/ayi)
                    enddo
                endif
                tol = max(tol,100.0_wp*me%dls1%uround)
                tol = min(tol,0.001_wp)
                sum = dmnorm(me%dls1%n,Rwork(lf0),Rwork(me%dls1%lewt))
                sum = 1.0_wp/(tol*w0*w0) + tol*sum**2
                h0 = 1.0_wp/sqrt(sum)
                h0 = min(h0,tdist)
                h0 = sign(h0,Tout-T)
            endif
            !  Adjust H0 if necessary to meet HMAX bound. ---------------------------
            rh = abs(h0)*me%dls1%hmxi
            if ( rh>1.0_wp ) h0 = h0/rh
            !  Load H with H0 and scale YH(*,2) by H0. ------------------------------
            me%dls1%h = h0
            do i = 1, me%dls1%n
                Rwork(i+lf0-1) = h0*Rwork(i+lf0-1)
            enddo
            first_step = .true.   ! (skip Block D, and the EWT update before the first step)
        else
            !  If ISTATE = 3, set flag to signal parameter changes to DSTODA. -------
            me%dls1%jstart = -1
            if ( me%dls1%n/=me%dls1%nyh ) then
                !  NEQ was reduced.  Zero part of YH to avoid undefined references. -----
                i1 = me%dls1%lyh + me%dls1%l*me%dls1%nyh
                i2 = me%dls1%lyh + (me%dls1%maxord+1)*me%dls1%nyh - 1
                if ( i1<=i2 ) then
                    do i = i1, i2
                        Rwork(i) = 0.0_wp
                    enddo
                endif
            endif
        endif
        ! -----------------------------------------------------------------------
    endif   ! (ISTATE /= 2)
    !  Block D.
    !  The next code block is for continuation calls only (ISTATE = 2 or 3)
    !  and is to check stop conditions before taking a step.
    ! -----------------------------------------------------------------------
    if ( .not.first_step ) then
        BLOCKD: block
            me%dls1%nslast = me%dls1%nst
            select case (Itask)
            case (2)
                exit BLOCKD
            case (3)
                tp = me%dls1%tn - me%dls1%hu*(1.0_wp+100.0_wp*me%dls1%uround)
                if ( (tp-Tout)*me%dls1%h>0.0_wp ) then
                    msg = 'DLSODA-  ITASK = I1 and TOUT (=R1) behind TCUR - HU (= R2)  '
                    call me%xerrwd(msg,60,23,0,1,Itask,0,2,Tout,tp)
                    Istate = -3
                    return
                endif
                if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) exit BLOCKD
                T = me%dls1%tn
                call return_at_tn()
                return
            case (4)
                tcrit = Rwork(1)
                if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                    msg = 'DLSODA-  ITASK = 4 or 5 and TCRIT (=R1) behind TCUR (=R2)   '
                    call me%xerrwd(msg,60,24,0,0,0,0,2,tcrit,me%dls1%tn)
                    Istate = -3
                    return
                endif
                if ( (tcrit-Tout)*me%dls1%h<0.0_wp ) then
                    msg = 'DLSODA-  ITASK = 4 or 5 and TCRIT (=R1) behind TOUT (=R2)   '
                    call me%xerrwd(msg,60,25,0,0,0,0,2,tcrit,Tout)
                    Istate = -3
                    return
                endif
                if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    if ( iflag/=0 ) then
                        msg = 'DLSODA-  Trouble in DINTDY.  ITASK = I1, TOUT = R1'
                        call me%xerrwd(msg,50,27,0,1,Itask,0,1,Tout,0.0_wp)
                        Istate = -3
                        return
                    endif
                    T = Tout
                    call return_ok()
                    return
                endif
            case (5)
                tcrit = Rwork(1)
                if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                    msg = 'DLSODA-  ITASK = 4 or 5 and TCRIT (=R1) behind TCUR (=R2)   '
                    call me%xerrwd(msg,60,24,0,0,0,0,2,tcrit,me%dls1%tn)
                    Istate = -3
                    return
                endif
            case default
                if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) exit BLOCKD
                call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                if ( iflag/=0 ) then
                    msg = 'DLSODA-  Trouble in DINTDY.  ITASK = I1, TOUT = R1'
                    call me%xerrwd(msg,50,27,0,1,Itask,0,1,Tout,0.0_wp)
                    Istate = -3
                    return
                endif
                T = Tout
                call return_ok()
                return
            endselect
            hmx = abs(me%dls1%tn) + abs(me%dls1%h)
            ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
            if ( ihit ) T = tcrit
            if ( ihit ) then
                call return_at_tn()
                return
            endif
            tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
            if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                if ( Istate==2 .and. me%dls1%jstart>=0 ) me%dls1%jstart = -2
            endif
            ! -----------------------------------------------------------------------
        end block BLOCKD
    endif   ! (.not.first_step)
    !  Block E.
    !  The next block is normally executed for all calls and contains
    !  the call to the one-step core integrator DSTODA.
    !
    !  This is a looping point for the integration steps.
    !
    !  First check for too many steps being taken, update EWT (if not at
    !  start of problem), check for too much accuracy being requested, and
    !  check for H below the roundoff level in T.
    ! -----------------------------------------------------------------------
    STEP: do
        if ( .not.first_step ) then
            if ( me%dls1%meth/=me%dlsa%mused ) then
                if ( me%dlsa%insufr==1 ) then
                    call rwork_too_small()
                    return
                endif
                if ( me%dlsa%insufi==1 ) then
                    call iwork_too_small()
                    return
                endif
            endif
            if ( (me%dls1%nst-me%dls1%nslast)>=me%dls1%mxstep ) then
                ! -----------------------------------------------------------------------
                !  Block H.
                !  The following block handles all unsuccessful returns other than
                !  those for illegal input.  First the error message routine is called.
                !  If there was an error test or convergence test failure, IMXER is set.
                !  Then Y is loaded from YH and T is set to TN.
                !  The optional outputs are loaded into the work arrays before returning.
                ! -----------------------------------------------------------------------
                !  The maximum number of steps was taken before reaching TOUT. ----------
                !  Block H.
                msg = 'DLSODA-  At current T (=R1), MXSTEP (=I1) steps   '
                call me%xerrwd(msg,50,201,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      taken on this call before reaching TOUT     '
                call me%xerrwd(msg,50,201,0,1,me%dls1%mxstep,0,1,me%dls1%tn,0.0_wp)
                Istate = -1
                call error_return()
                return
            else
                call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                do i = 1, me%dls1%n
                    if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                        !  EWT(i) .le. 0.0 for some i (not at start of problem). ----------------
                        !  Block H.
                        ewti = Rwork(me%dls1%lewt+i-1)
                        msg = 'DLSODA-  At T (=R1), EWT(I1) has become R2 .le. 0.'
                        call me%xerrwd(msg,50,202,0,1,i,0,2,me%dls1%tn,ewti)
                        Istate = -6
                        call error_return()
                        return
                    else
                        Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                    endif
                enddo
            endif
        endif
        first_step = .false.
        tolsf = me%dls1%uround*dmnorm(me%dls1%n,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
        if ( tolsf<=1.0_wp ) then
            if ( (me%dls1%tn+me%dls1%h)==me%dls1%tn ) then
                me%dls1%nhnil = me%dls1%nhnil + 1
                if ( me%dls1%nhnil<=me%dls1%mxhnil ) then
                    msg = 'DLSODA-  Warning..Internal T (=R1) and H (=R2) are'
                    call me%xerrwd(msg,50,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '      such that in the machine, T + H = T on the next step  '
                    call me%xerrwd(msg,60,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '     (H = step size). Solver will continue anyway.'
                    call me%xerrwd(msg,50,101,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                    if ( me%dls1%nhnil>=me%dls1%mxhnil ) then
                        msg = 'DLSODA-  Above warning has been issued I1 times.  '
                        call me%xerrwd(msg,50,102,0,0,0,0,0,0.0_wp,0.0_wp)
                        msg = '     It will not be issued again for this problem.'
                        call me%xerrwd(msg,50,102,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                    endif
                endif
            endif
            ! -----------------------------------------------------------------------
            !    CALL DSTODA(NEQ,Y,YH,NYH,YH,EWT,SAVF,ACOR,WM,IWM,f,JAC,DPRJA,DSOLSY)
            ! -----------------------------------------------------------------------
            call dstoda(me,Neq,Y,Rwork(me%dls1%lyh),me%dls1%nyh,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt), &
                      & Rwork(me%dls1%lsavf),Rwork(me%dls1%lacor),Rwork(me%dls1%lwm), &
                      & Iwork(me%dls1%liwm),dprja,dsolsy)
            kgo = 1 - me%dls1%kflag
            select case (kgo)
            case (2)
                !  KFLAG = -1.  Error test failed repeatedly or with ABS(H) = HMIN. -----
                !  Block H.
                msg = 'DLSODA-  At T(=R1) and step size H(=R2), the error'
                call me%xerrwd(msg,50,204,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      test failed repeatedly or with ABS(H) = HMIN'
                call me%xerrwd(msg,50,204,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -4
                call compute_imxer()
                return
            case (3)
                !  KFLAG = -2.  Convergence failed repeatedly or with ABS(H) = HMIN. ----
                !  Block H.
                msg = 'DLSODA-  At T (=R1) and step size H (=R2), the    '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      corrector convergence failed repeatedly     '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      or with ABS(H) = HMIN   '
                call me%xerrwd(msg,30,205,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -5
                call compute_imxer()
                return
            case default
                ! -----------------------------------------------------------------------
                !  Block F.
                !  The following block handles the case of a successful return from the
                !  core integrator (KFLAG = 0).
                !  If a method switch was just made, record TSW, reset MAXORD,
                !  set JSTART to -1 to signal DSTODA to complete the switch,
                !  and do extra printing of data if IXPR = 1.
                !  Then, in any case, check for stop conditions.
                ! -----------------------------------------------------------------------
                me%dls1%init = 1
                if ( me%dls1%meth/=me%dlsa%mused ) then
                    me%dlsa%tsw = me%dls1%tn
                    me%dls1%maxord = me%dlsa%mxordn
                    if ( me%dls1%meth==2 ) me%dls1%maxord = me%dlsa%mxords
                    if ( me%dls1%meth==2 ) Rwork(me%dls1%lwm) = sqrt(me%dls1%uround)
                    me%dlsa%insufr = min(me%dlsa%insufr,1)
                    me%dlsa%insufi = min(me%dlsa%insufi,1)
                    me%dls1%jstart = -1
                    if ( me%dlsa%ixpr/=0 ) then
                        if ( me%dls1%meth==2 ) then
                            msg = 'DLSODA- A switch to the BDF (stiff) method has occurred     '
                            call me%xerrwd(msg,60,105,0,0,0,0,0,0.0_wp,0.0_wp)
                        endif
                        if ( me%dls1%meth==1 ) then
                            msg = 'DLSODA- A switch to the Adams (nonstiff) method has occurred'
                            call me%xerrwd(msg,60,106,0,0,0,0,0,0.0_wp,0.0_wp)
                        endif
                        msg = '     at T = R1,  tentative step size H = R2,  step NST = I1 '
                        call me%xerrwd(msg,60,107,0,1,me%dls1%nst,0,2,me%dls1%tn,me%dls1%h)
                    endif
                endif
                select case (Itask)
                case (2)
                case (3)
                    !  ITASK = 3.  Jump to exit if TOUT was reached. ------------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                case (4)
                    !  ITASK = 4.  See if TOUT or TCRIT was reached.  Adjust H if necessary.
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) then
                        hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                        ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                        if ( .not.(ihit) ) then
                            tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                            if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                                me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                                if ( me%dls1%jstart>=0 ) me%dls1%jstart = -2
                            endif
                            cycle STEP
                        endif
                    else
                        call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                        T = Tout
                        call return_ok()
                        return
                    endif
                case (5)
                    !  ITASK = 5.  See if TCRIT was reached and jump to exit. ---------------
                    hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                    ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                case default
                    !  ITASK = 1.  If TOUT has been reached, interpolate. -------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    T = Tout
                    call return_ok()
                    return
                endselect
            endselect
        else
            tolsf = tolsf*2.0_wp
            if ( me%dls1%nst==0 ) then
                msg = 'DLSODA-  At start of problem, too much accuracy   '
                call me%xerrwd(msg,50,26,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      requested for precision of machine..  See TOLSF (=R1) '
                call me%xerrwd(msg,60,26,0,0,0,0,1,tolsf,0.0_wp)
                Rwork(14) = tolsf
                Istate = -3
                return
            endif
            !  Too much accuracy requested for machine precision. -------------------
            !  Block H.
            msg = 'DLSODA-  At T (=R1), too much accuracy requested  '
            call me%xerrwd(msg,50,203,0,0,0,0,0,0.0_wp,0.0_wp)
            msg = '      for precision of machine..  See TOLSF (=R2) '
            call me%xerrwd(msg,50,203,0,0,0,0,2,me%dls1%tn,tolsf)
            Rwork(14) = tolsf
            Istate = -2
            call error_return()
            return
        endif
        ! -----------------------------------------------------------------------
        !  Block G.
        !  The following block handles all successful returns from DLSODA.
        !  If ITASK .ne. 1, Y is loaded from YH and T is set accordingly.
        !  ISTATE is set to 2, and the optional outputs are loaded into the
        !  work arrays before returning.
        ! -----------------------------------------------------------------------
        call return_at_tn()
        return
    enddo STEP

contains

    subroutine return_at_tn()   ! (label 400)
        integer :: i
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        T = me%dls1%tn
        if ( Itask==4 .or. Itask==5 ) then
            if ( ihit ) T = tcrit
        endif
        call return_ok()
    end subroutine return_at_tn

    subroutine return_ok()   ! (label 500)
        Istate = 2
        Rwork(11) = me%dls1%hu
        Rwork(12) = me%dls1%h
        Rwork(13) = me%dls1%tn
        Rwork(15) = me%dlsa%tsw
        Iwork(11) = me%dls1%nst
        Iwork(12) = me%dls1%nfe
        Iwork(13) = me%dls1%nje
        Iwork(14) = me%dls1%nqu
        Iwork(15) = me%dls1%nq
        Iwork(19) = me%dlsa%mused
        Iwork(20) = me%dls1%meth
    end subroutine return_ok

    subroutine rwork_too_small()   ! (label 600)
        msg = 'DLSODA-  At current T(=R1), RWORK length too small'
        call me%xerrwd(msg,50,206,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '      to proceed.  The integration was otherwise successful.'
        call me%xerrwd(msg,60,206,0,0,0,0,1,me%dls1%tn,0.0_wp)
        Istate = -7
        call error_return()
    end subroutine rwork_too_small

    subroutine iwork_too_small()   ! (label 700)
        msg = 'DLSODA-  At current T(=R1), IWORK length too small'
        call me%xerrwd(msg,50,207,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '      to proceed.  The integration was otherwise successful.'
        call me%xerrwd(msg,60,207,0,0,0,0,1,me%dls1%tn,0.0_wp)
        Istate = -7
        call error_return()
    end subroutine iwork_too_small

    subroutine compute_imxer()   ! (label 800)
        integer :: i
        big = 0.0_wp
        imxer = 1
        do i = 1, me%dls1%n
            size = abs(Rwork(i+me%dls1%lacor-1)*Rwork(i+me%dls1%lewt-1))
            if ( big<size ) then
                big = size
                imxer = i
            endif
        enddo
        Iwork(16) = imxer
        !  Set Y vector, T, and optional outputs. -------------------------------
        call error_return()
    end subroutine compute_imxer

    subroutine error_return()   ! (label 900)
        integer :: i
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        T = me%dls1%tn
        Rwork(11) = me%dls1%hu
        Rwork(12) = me%dls1%h
        Rwork(13) = me%dls1%tn
        Rwork(15) = me%dlsa%tsw
        Iwork(11) = me%dls1%nst
        Iwork(12) = me%dls1%nfe
        Iwork(13) = me%dls1%nje
        Iwork(14) = me%dls1%nqu
        Iwork(15) = me%dls1%nq
        Iwork(19) = me%dlsa%mused
        Iwork(20) = me%dls1%meth
    end subroutine error_return

end subroutine dlsoda

!----------------------------------------------------------------------------------------------------------------------------------!
!==================================================================================================================================!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!==================================================================================================================================!
!>
!!### Synopsis
!!
!! _DLSODAR_ solves the initial value problem for stiff or nonstiff
!! systems of first order ODEs of the form
!!```text
!!     dy/dt = f(t,y),  or, in component form,
!!     dy(i)/dt = f(i) = f(i,t,y(1),y(2),...,y(NEQ)) (i = 1,...,NEQ).
!!```
!! with Automatic method switching for stiff and nonstiff problems,
!! and with Root-finding.
!!
!! At the same time, it locates the roots of any of a set of functions
!!```text
!!     g(i) = g(i,t,y(1),...,y(NEQ))  (i = 1,...,ng).
!!```
!! This a variant version of the _DLSODE_ package.  It differs from it
!! in two ways:
!!
!! (a) It switches automatically between stiff and nonstiff methods.
!! This means that the user does not have to determine whether the
!! problem is stiff or not, and the solver will automatically choose the
!! appropriate method.  It always starts with the nonstiff method.
!!
!! (b) It finds the root of at least one of a set of constraint
!! functions g(i) of the independent and dependent variables.
!! It finds only those roots for which some g(i), as a function
!! of t, changes sign in the interval of integration.
!! It then returns the solution at the root, if that occurs
!! sooner than the specified stop condition, and otherwise returns
!! the solution according the specified stop condition.
!!
!!-----------------------------------------------------------------------
!!#### Summary of Usage.
!!
!! Communication between the user and the DLSODAR package, for normal
!! situations, is summarized here.  This summary describes only a subset
!! of the full set of options available.  See the full description for
!! details, including alternative treatment of the Jacobian matrix,
!! optional inputs and outputs, nonstandard options, and
!! instructions for special situations.  See also the example
!! problem (with program and output) following this summary.
!!
!!#### Step A.
!!
!! First provide a subroutine of the form:
!!```fortran
!!      SUBROUTINE F (NEQ, T, Y, YDOT)
!!      INTEGER NEQ
!!      DOUBLE PRECISION T, Y(*), YDOT(*)
!!```
!! which supplies the vector function f by loading YDOT(i) with f(i).
!!
!!#### Step B.
!!
!! Provide a subroutine of the form:
!!```fortran
!!      SUBROUTINE G (NEQ, T, Y, NG, GOUT)
!!      INTEGER NEQ
!!      DOUBLE PRECISION T, Y(*), GOUT(NG)
!!```
!! which supplies the vector function g by loading GOUT(i) with
!! g(i), the i-th constraint function whose root is sought.
!!
!!#### Step C.
!!
!! Write a main program which calls Subroutine DLSODAR once for
!! each point at which answers are desired.  This should also provide
!! for possible use of logical unit 6 for output of error messages by
!! DLSODAR.
!!
!!#### On the first call to DLSODAR, supply arguments as follows:
!!
!! F
!!
!! : name of subroutine for right-hand side vector f.
!! This name must be declared External in calling program.
!! NEQ
!!
!! : number of first order ODEs.
!! Y
!!
!! : array of initial values, of length NEQ.
!! T
!!
!! : the initial value of the independent variable.
!! TOUT
!!
!! : first point where output is desired (.ne. T).
!! ITOL
!!
!! : 1 or 2 according as ATOL (below) is a scalar or array.
!! RTOL
!!
!! : relative tolerance parameter (scalar).
!! ATOL
!!
!! : absolute tolerance parameter (scalar or array).
!! the estimated local error in y(i) will be controlled so as
!! to be less than
!!```text
!!       EWT(i) = RTOL*ABS(Y(i)) + ATOL     if ITOL = 1, or
!!       EWT(i) = RTOL*ABS(Y(i)) + ATOL(i)  if ITOL = 2.
!!```
!! Thus the local error test passes if, in each component,
!! either the absolute error is less than ATOL (or ATOL(i)),
!! or the relative error is less than RTOL.
!! Use RTOL = 0.0 for pure absolute error control, and
!! use ATOL = 0.0 (or ATOL(i) = 0.0) for pure relative error
!! control.  _Caution_: actual (global) errors may exceed these
!! local tolerances, so choose them conservatively.
!!
!! ITASK
!!
!! : 1 for normal computation of output values of y at t = TOUT.
!!
!! ISTATE
!!
!! : integer flag (input and output).  Set ISTATE = 1.
!!
!! IOPT
!!
!! : 0 to indicate no optional inputs used.
!!
!! RWORK
!!
!! : real work array of length at least:
!!```text
!!      22 + NEQ * MAX(16, NEQ + 9) + 3*NG.
!!```
!! See also Paragraph F below.
!!
!! LRW
!!
!! : declared length of RWORK (in user's dimension).
!!
!! IWORK
!!
!! : integer work array of length at least  20 + NEQ.
!!
!! LIW
!!
!! : declared length of IWORK (in user's dimension).
!!
!! JAC
!!
!! : name of subroutine for Jacobian matrix.
!! Use a dummy name to a noop function.  See also Paragraph F below.
!!
!! JT
!!
!! : Jacobian type indicator.  Set JT = 2.
!! See also Paragraph F below.
!!
!! G
!!
!! : name of subroutine for constraint functions, whose
!! roots are desired during the integration.
!! This name must be declared External in calling program.
!!
!! NG
!!
!! : number of constraint functions g(i).  If there are none,
!! set NG = 0, and pass a dummy name for G.
!!
!! JROOT
!!
!! : integer array of length NG for output of root information.
!! See next paragraph.
!! Note that the main program must declare arrays Y, RWORK, IWORK,
!! JROOT, and possibly ATOL.
!!
!!#### Step D.
!!
!! The output from the first call (or any call) is:
!!
!! Y
!!
!! : array of computed values of y(t) vector.
!!
!! T
!!
!! : corresponding value of independent variable.  This is
!! TOUT if ISTATE = 2, or the root location if ISTATE = 3,
!! or the farthest point reached if DLSODAR was unsuccessful.
!! ISTATE = 2 or 3  if DLSODAR was successful, negative otherwise.
!!
!! ISTATE | Description
!! ------ | --------------------------------------------------------------
!!      2 | means no root was found, and TOUT was reached as desired.
!!      3 | means a root was found prior to reaching TOUT.
!!     -1 | means excess work done on this call (perhaps wrong JT).
!!     -2 | means excess accuracy requested (tolerances too small).
!!     -3 | means illegal input detected (see printed message).
!!     -4 | means repeated error test failures (check all inputs).
!!     -5 | means repeated convergence failures (perhaps bad Jacobian
!!        | supplied or wrong choice of JT or tolerances).
!!     -6 | means error weight became zero during problem. (Solution
!!        | component i vanished, and ATOL or ATOL(i) = 0.)
!!     -7 | means work space insufficient to finish (see messages).
!!        |
!!
!! JROOT
!!
!! : array showing roots found if ISTATE = 3 on return.
!! JROOT(i) = 1 if g(i) has a root at t, or 0 otherwise.
!!
!!#### Step E.
!!
!! To continue the integration after a successful return, proceed as follows:
!!
!! (a)  If ISTATE = 2 on return, reset TOUT and call DLSODAR again.

!! (b)  If ISTATE = 3 on return, reset ISTATE to 2, call DLSODAR again.
!!
!! In either case, no other parameters need be reset.
!!
!!#### Step F.
!!
!! **Notes:**
!!
!! If and when DLSODAR regards the problem as stiff, and
!! switches methods accordingly, it must make use of the NEQ by NEQ
!! Jacobian matrix, J = df/dy.  For the sake of simplicity, the
!! inputs to DLSODAR recommended in Paragraph C above cause DLSODAR to
!! treat J as a full matrix, and to approximate it internally by
!! difference quotients.
!!
!! Alternatively, J can be treated as a band
!! matrix (with great potential reduction in the size of the RWORK
!! array).
!!
!! Also, in either the full or banded case, the user can supply
!! J in closed form, with a routine whose name is passed as the JAC
!! argument.  These alternatives are described in the paragraphs on
!! RWORK, JAC, and JT in the full description of the call sequence below.
!!
!!-----------------------------------------------------------------------
!!### Example Problem.
!!
!! The following is a simple example problem, with the coding
!! needed for its solution by DLSODAR.  The problem is from chemical
!! kinetics, and consists of the following three rate equations:
!!```text
!!     dy1/dt = -.04*y1 + 1.e4*y2*y3
!!     dy2/dt = .04*y1 - 1.e4*y2*y3 - 3.e7*y2**2
!!     dy3/dt = 3.e7*y2**2
!!```
!! on the interval from t = 0.0 to t = 4.e10, with initial conditions
!! y1 = 1.0, y2 = y3 = 0.  The problem is stiff.
!!
!! In addition, we want to find the values of t, y1, y2, and y3 at which
!!
!!   1.  y1 reaches the value 1.e-4, and
!!   2.  y3 reaches the value 1.e-2.
!!
!! The following coding solves this problem with DLSODAR,
!! printing results at t = .4, 4., ..., 4.e10, and at the computed
!! roots.  It uses ITOL = 2 and ATOL much smaller for y2 than y1 or y3
!! because y2 has much smaller values.
!!
!! At the end of the run, statistical quantities of interest are
!! printed (see optional outputs in the full description below).
!!
!!```fortran
!!program dlsodar_ex
!!use m_odepack
!!implicit none
!!external fex
!!external gex
!!external jdum
!!integer,parameter :: dp=kind(0.0d0)
!!
!!real(kind=dp),dimension(3)   ::  atol,y
!!integer                      ::  iopt,iout,istate,itask,itol,jt,liw,lrw,neq,ng
!!integer,dimension(23)        ::  iwork
!!integer,dimension(2)         ::  jroot
!!real(kind=dp)                ::  rtol,t,tout
!!real(kind=dp),dimension(76)  ::  rwork
!!
!!   neq = 3
!!   y(1) = 1.
!!   y(2) = 0.
!!   y(3) = 0.
!!   t = 0.
!!   tout = .4
!!   itol = 2
!!   rtol = 1.D-4
!!   atol(1) = 1.D-6
!!   atol(2) = 1.D-10
!!   atol(3) = 1.D-6
!!   itask = 1
!!   istate = 1
!!   iopt = 0
!!   lrw = 76
!!   liw = 23
!!   jt = 2
!!   ng = 2
!!   do iout = 1,12
!!      do
!!         call dlsodar(fex,[neq],y,t,tout,itol,[rtol],atol,itask,istate,    &
!!                    & iopt,rwork,lrw,iwork,liw,jdum,jt,gex,ng,jroot)
!!         write (6,99010) t,y(1),y(2),y(3)
!!   99010 format (' At t =',d12.4,'   Y =',3D14.6)
!!         if ( istate<0 ) then
!!            write (6,99020) istate
!!   99020    format (///' Error halt.. ISTATE =',i3)
!!            stop 1
!!         elseif ( istate==2 ) then
!!            tout = tout*10.
!!            exit
!!         else
!!            write (6,99030) jroot(1),jroot(2)
!!   99030    format (5x,' The above line is a root,  JROOT =',2I5)
!!            istate = 2
!!         endif
!!      enddo
!!   enddo
!!   write (6,99040) iwork(11),iwork(12),iwork(13),iwork(10),        &
!!                 & iwork(19),rwork(15)
!!   99040 format (/' No. steps =',i4,'  No. f-s =',i4,'  No. J-s =',i4,     &
!!                &'  No. g-s =',i4/' Method last used =',i2,                &
!!                &'   Last switch was at t =',d12.4)
!!
!!end program dlsodar_ex
!!
!!subroutine jdum()
!!implicit none
!!end subroutine jdum
!!
!!subroutine fex(Neq,T,Y,Ydot)
!!implicit none
!!integer,parameter                         ::  dp=kind(0.0d0)
!!integer                                   ::  Neq
!!real(kind=dp)                             ::  T
!!real(kind=dp),intent(in),dimension(3)     ::  Y
!!real(kind=dp),intent(inout),dimension(3)  ::  Ydot
!!
!!   Ydot(1) = -.04*Y(1) + 1.D4*Y(2)*Y(3)
!!   Ydot(3) = 3.D7*Y(2)*Y(2)
!!   Ydot(2) = -Ydot(1) - Ydot(3)
!!end subroutine fex
!!
!!subroutine gex(Neq,T,Y,Ng,Gout)
!!implicit none
!!
!!integer                                 ::  Neq
!!integer,parameter                       ::  dp=kind(0.0d0)
!!real(kind=dp)                           ::  T
!!real(kind=dp),intent(in),dimension(3)   ::  Y
!!integer                                 ::  Ng
!!real(kind=dp),intent(out),dimension(2)  ::  Gout
!!   Gout(1) = Y(1) - 1.D-4
!!   Gout(2) = Y(3) - 1.D-2
!!end subroutine gex
!!```
!!
!! The output of this program (on a CDC-7600 in single precision)
!! is as follows:
!!```text
!!   At t =  2.6400e-01   y =  9.899653e-01  3.470563e-05  1.000000e-02
!!        The above line is a root,  JROOT =    0    1
!!   At t =  4.0000e-01   Y =  9.851712e-01  3.386380e-05  1.479493e-02
!!   At t =  4.0000e+00   Y =  9.055333e-01  2.240655e-05  9.444430e-02
!!   At t =  4.0000e+01   Y =  7.158403e-01  9.186334e-06  2.841505e-01
!!   At t =  4.0000e+02   Y =  4.505250e-01  3.222964e-06  5.494717e-01
!!   At t =  4.0000e+03   Y =  1.831975e-01  8.941774e-07  8.168016e-01
!!   At t =  4.0000e+04   Y =  3.898730e-02  1.621940e-07  9.610125e-01
!!   At t =  4.0000e+05   Y =  4.936363e-03  1.984221e-08  9.950636e-01
!!   At t =  4.0000e+06   Y =  5.161831e-04  2.065786e-09  9.994838e-01
!!   At t =  2.0745e+07   Y =  1.000000e-04  4.000395e-10  9.999000e-01
!!        The above line is a root,  JROOT =    1    0
!!   At t =  4.0000e+07   Y =  5.179817e-05  2.072032e-10  9.999482e-01
!!   At t =  4.0000e+08   Y =  5.283401e-06  2.113371e-11  9.999947e-01
!!   At t =  4.0000e+09   Y =  4.659031e-07  1.863613e-12  9.999995e-01
!!   At t =  4.0000e+10   Y =  1.404280e-08  5.617126e-14  1.000000e+00
!!
!!   No. steps = 361  No. f-s = 693  No. J-s =  64  No. g-s = 390
!!   Method last used = 2   Last switch was at t =  6.0092e-03
!!```
!!-----------------------------------------------------------------------
!!### Full Description of User Interface to DLSODAR.
!!
!! The user interface to DLSODAR consists of the following parts.
!!
!! 1.   The call sequence to Subroutine DLSODAR, which is a driver
!!      routine for the solver.  This includes descriptions of both
!!      the call sequence arguments and of user-supplied routines.
!!      Following these descriptions is a description of
!!      optional inputs available through the call sequence, and then
!!      a description of optional outputs (in the work arrays).
!!
!! 2.   Descriptions of other routines in the DLSODAR package that may be
!!      (optionally) called by the user.  These provide the ability to
!!      alter error message handling, save and restore the internal
!!      Common, and obtain specified derivatives of the solution y(t).
!!
!! 3.   Descriptions of Common blocks to be declared in overlay
!!      or similar environments, or to be saved when doing an interrupt
!!      of the problem and continued solution later.
!!
!! 4.   Description of a subroutine in the DLSODAR package,
!!      which the user may replace with his/her own version, if desired.
!!      this relates to the measurement of errors.
!!
!!-----------------------------------------------------------------------
!!### Part 1.  Call Sequence.
!!
!! The call sequence parameters used for input only are
!! F, NEQ, TOUT, ITOL, RTOL, ATOL, ITASK, IOPT, LRW, LIW, JAC,
!! JT, G, and NG.
!!
!! Used only for output is JROOT,
!!
!! Those used for both input and output are Y, T, ISTATE.
!!
!! The work arrays RWORK and IWORK are also used for conditional and
!! optional inputs and optional outputs.  (The term output here refers
!! to the return from Subroutine DLSODAR to the user's calling program.)
!!
!! The legality of input parameters will be thoroughly checked on the
!! initial call for the problem, but not checked thereafter unless a
!! change in input parameters is flagged by ISTATE = 3 on input.
!!
!!## Arguments
!! The descriptions of the call arguments are as follows.
!!
!! F
!!
!! : the name of the user-supplied subroutine defining the
!! ODE system.  The system must be put in the first-order
!! form dy/dt = f(t,y), where f is a vector-valued function
!! of the scalar t and the vector y.  Subroutine F is to
!! compute the function f.  It is to have the form
!!```fortran
!!       SUBROUTINE F (NEQ, T, Y, YDOT)
!!       DOUBLE PRECISION T, Y(*), YDOT(*)
!!```
!! where NEQ, T, and Y are input, and the array YDOT = f(t,y)
!! is output.  Y and YDOT are arrays of length NEQ.
!! Subroutine F should not alter Y(1),...,Y(NEQ).
!! F must be declared External in the calling program.
!!
!! Subroutine F may access user-defined quantities in
!! NEQ(2),... and/or in Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in F) and/or Y has length exceeding NEQ(1).
!! See the descriptions of NEQ and Y below.
!!
!! If quantities computed in the F routine are needed
!! externally to DLSODAR, an extra call to F should be made
!! for this purpose, for consistent and accurate results.
!! If only the derivative dy/dt is needed, use DINTDY instead.
!!
!! NEQ
!!
!! : the size of the ODE system (number of first order
!! ordinary differential equations).  Used only for input.
!! NEQ may be decreased, but not increased, during the problem.
!! If NEQ is decreased (with ISTATE = 3 on input), the
!! remaining components of Y should be left undisturbed, if
!! these are to be accessed in F and/or JAC.
!!
!! Normally, NEQ is a scalar, and it is generally referred to
!! as a scalar in this user interface description.  However,
!! NEQ may be an array, with NEQ(1) set to the system size.
!! (The DLSODAR package accesses only NEQ(1).)  In either case,
!! this parameter is passed as the NEQ argument in all calls
!! to F, JAC, and G.  Hence, if it is an array, locations
!! NEQ(2),... may be used to store other integer data and pass
!! it to F, JAC, and G.  Each such subroutine must include
!! NEQ in a Dimension statement in that case.
!!
!! Y
!!
!! : = a real array for the vector of dependent variables, of
!! NEQ or more.  Used for both input and output on the
!! first call (ISTATE = 1), and only for output on other calls.
!! On the first call, Y must contain the vector of initial
!! values.  On output, Y contains the computed solution vector,
!! evaluated at T.  If desired, the Y array may be used
!! for other purposes between calls to the solver.
!!
!! This array is passed as the Y argument in all calls to F,
!! JAC, and G.  Hence its length may exceed NEQ, and locations
!! Y(NEQ+1),... may be used to store other real data and
!! pass it to F, JAC, and G.  (The DLSODAR package accesses only
!! Y(1),...,Y(NEQ).)
!!
!! T
!!
!! : = the independent variable.  On input, T is used only on the
!! first call, as the initial point of the integration.
!! On output, after each call, T is the value at which a
!! computed solution y is evaluated (usually the same as TOUT).
!! If a root was found, T is the computed location of the
!! root reached first, on output.
!!
!! On an error return, T is the farthest point reached.
!!
!! TOUT
!!
!! : = the next value of t at which a computed solution is desired.
!! Used only for input.
!!
!! When starting the problem (ISTATE = 1), TOUT may be equal
!! to T for one call, then should .ne. T for the next call.
!! For the initial T, an input value of TOUT .ne. T is used
!! in order to determine the direction of the integration
!! (i.e. the algebraic sign of the step sizes) and the rough
!! scale of the problem.  Integration in either direction
!! (forward or backward in t) is permitted.
!!
!! If ITASK = 2 or 5 (one-step modes), TOUT is ignored after
!! the first call (i.e. the first call with TOUT .ne. T).
!! Otherwise, TOUT is required on every call.
!!
!! If ITASK = 1, 3, or 4, the values of TOUT need not be
!! monotone, but a value of TOUT which backs up is limited
!! to the current internal T interval, whose endpoints are
!! TCUR - HU and TCUR (see optional outputs, below, for
!! TCUR and HU).
!!
!! ITOL
!!
!! : an indicator for the type of error control.  See
!! description below under ATOL.  Used only for input.
!!
!! RTOL
!!
!! : a relative error tolerance parameter, either a scalar or
!! an array of length NEQ.  See description below under ATOL.
!! Input only.
!!
!! ATOL
!!
!! : an absolute error tolerance parameter, either a scalar or
!! an array of length NEQ.  Input only.
!!
!! The input parameters ITOL, RTOL, and ATOL determine
!! the error control performed by the solver.  The solver will
!! control the vector E = (E(i)) of estimated local errors
!! in y, according to an inequality of the form
!!      max-norm of ( E(i)/EWT(i) )   .le.   1,
!! where EWT = (EWT(i)) is a vector of positive error weights.
!! The values of RTOL and ATOL should all be non-negative.
!! The following table gives the types (scalar/array) of
!! RTOL and ATOL, and the corresponding form of EWT(i).
!!
!!  ITOL |  RTOL   |   ATOL   |      EWT(i)
!!  ---- |-------- | -------- | -----------------------------
!!   1   | scalar  |  scalar  |  RTOL\*ABS(Y(i)) + ATOL
!!   2   | scalar  |  array   |  RTOL\*ABS(Y(i)) + ATOL(i)
!!   3   | array   |  scalar  |  RTOL(i)\*ABS(Y(i)) + ATOL
!!   4   | array   |  array   |  RTOL(i)\*ABS(Y(i)) + ATOL(i)
!!
!! When either of these parameters is a scalar, it need not
!! be dimensioned in the user's calling program.
!!
!! If none of the above choices (with ITOL, RTOL, and ATOL
!! fixed throughout the problem) is suitable, more general
!! error controls can be obtained by substituting a
!! user-supplied routine for the setting of EWT.
!! See Part 4 below.
!!
!! If global errors are to be estimated by making a repeated
!! run on the same problem with smaller tolerances, then all
!! components of RTOL and ATOL (i.e. of EWT) should be scaled
!! down uniformly.
!!
!! ITASK
!!
!! : an index specifying the task to be performed.
!! input only.  ITASK has the following values and meanings.
!!
!! value |description
!! ----- |---------------------------------------------------------------
!!     1 |means normal computation of output values of y(t) at
!!       |t = TOUT (by overshooting and interpolating).
!!       |
!!     2 |means take one step only and return.
!!       |
!!     3 |means stop at the first internal mesh point at or
!!       |beyond t = TOUT and return.
!!       |
!!     4 |means normal computation of output values of y(t) at
!!       |t = TOUT but without overshooting t = TCRIT.
!!       |TCRIT must be input as RWORK(1).  TCRIT may be equal to
!!       |or beyond TOUT, but not behind it in the direction of
!!       |integration.  This option is useful if the problem
!!       |has a singularity at or beyond t = TCRIT.
!!       |
!!     5 |means take one step, without passing TCRIT, and return.
!!       |TCRIT must be input as RWORK(1).
!!       |
!!       |  Note:  If ITASK = 4 or 5 and the solver reaches TCRIT
!!       |  (within roundoff), it will return T = TCRIT (exactly) to
!!       |  indicate this (unless ITASK = 4 and TOUT comes before TCRIT,
!!       |  in which case answers at t = TOUT are returned first).
!!
!! ISTATE
!!
!! : an index used for input and output to specify the
!! the state of the calculation.
!!
!!#### On input, the values of ISTATE are as follows.
!!
!! value | description
!! ----- |---------------------------------------------------------------
!!     1 | means this is the first call for the problem
!!       | (initializations will be done).  See note below.
!!       |
!!     2 | means this is not the first call, and the calculation
!!       | is to continue normally, with no change in any input
!!       | parameters except possibly TOUT and ITASK.
!!       | (If ITOL, RTOL, and/or ATOL are changed between calls
!!       | with ISTATE = 2, the new values will be used but not
!!       | tested for legality.)
!!       |
!!     3 | means this is not the first call, and the
!!       | calculation is to continue normally, but with
!!       | a change in input parameters other than
!!       | TOUT and ITASK.  Changes are allowed in
!!       | NEQ, ITOL, RTOL, ATOL, IOPT, LRW, LIW, JT, ML, MU,
!!       | and any optional inputs except H0, MXORDN, and MXORDS.
!!       | (See IWORK description for ML and MU.)
!!       | In addition, immediately following a return with
!!       | ISTATE = 3 (root found), NG and G may be changed.
!!       | (But changing NG from 0 to .gt. 0 is not allowed.)
!!
!! Note:  A preliminary call with TOUT = T is not counted
!! as a first call here, as no initialization or checking of
!! input is done.  (Such a call is sometimes useful for the
!! purpose of outputting the initial conditions.)
!! Thus the first call for which TOUT .ne. T requires
!! ISTATE = 1 on input.
!!
!! On output, ISTATE has the following values and meanings.
!!
!!  value    | description
!!  -------- | --------------------------------------------------------
!!         1 | means nothing was done; TOUT = t and ISTATE = 1 on input.
!!           |
!!         2 | means the integration was performed successfully, and
!!           | no roots were found.
!!           |
!!         3 | means the integration was successful, and one or more
!!           | roots were found before satisfying the stop condition
!!           | specified by ITASK.  See JROOT.
!!           |
!!        -1 | means an excessive amount of work (more than MXSTEP
!!           | steps) was done on this call, before completing the
!!           | requested task, but the integration was otherwise
!!           | successful as far as T.  (MXSTEP is an optional input
!!           | and is normally 500.)  To continue, the user may
!!           | simply reset ISTATE to a value .gt. 1 and call again
!!           | (the excess work step counter will be reset to 0).
!!           | In addition, the user may increase MXSTEP to avoid
!!           | this error return (see below on optional inputs).
!!           |
!!        -2 | means too much accuracy was requested for the precision
!!           | of the machine being used.  This was detected before
!!           | completing the requested task, but the integration
!!           | was successful as far as T.  To continue, the tolerance
!!           | parameters must be reset, and ISTATE must be set
!!           | to 3.  The optional output TOLSF may be used for this
!!           | purpose.  (Note: If this condition is detected before
!!           | taking any steps, then an illegal input return
!!           | (ISTATE = -3) occurs instead.)
!!           |
!!        -3 | means illegal input was detected, before taking any
!!           | integration steps.  See written message for details.
!!           | Note:  If the solver detects an infinite loop of calls
!!           | to the solver with illegal input, it will cause
!!           | the run to stop.
!!           |
!!        -4 | means there were repeated error test failures on
!!           | one attempted step, before completing the requested
!!           | task, but the integration was successful as far as T.
!!           | The problem may have a singularity, or the input
!!           | may be inappropriate.
!!           |
!!        -5 | means there were repeated convergence test failures on
!!           | one attempted step, before completing the requested
!!           | task, but the integration was successful as far as T.
!!           | This may be caused by an inaccurate Jacobian matrix,
!!           | if one is being used.
!!           |
!!        -6 | means EWT(i) became zero for some i during the
!!           | integration.  Pure relative error control (ATOL(i)=0.0)
!!           | was requested on a variable which has now vanished.
!!           | The integration was successful as far as T.
!!           |
!!        -7 | means the length of RWORK and/or IWORK was too small to
!!           | proceed, but the integration was successful as far as T.
!!           | This happens when DLSODAR chooses to switch methods
!!           | but LRW and/or LIW is too small for the new method.
!!           |
!!
!!   Note:  Since the normal output value of ISTATE is 2,
!!   it does not need to be reset for normal continuation.
!!   Also, since a negative input value of ISTATE will be
!!   regarded as illegal, a negative output value requires the
!!   user to change it, and possibly other inputs, before
!!   calling the solver again.
!!
!! IOPT
!!
!! : an integer flag to specify whether or not any optional
!! inputs are being used on this call.  Input only.
!! The optional inputs are listed separately below.
!!
!!          IOPT = 0 means no optional inputs are being used.
!!                   Default values will be used in all cases.
!!          IOPT = 1 means one or more optional inputs are being used.
!!
!! RWORK
!!
!! : a real array (double precision) for work space, and (in the
!! first 20 words) for conditional and optional inputs and
!! optional outputs.
!!
!! As DLSODAR switches automatically between stiff and nonstiff
!! methods, the required length of RWORK can change during the
!! problem.  Thus the RWORK array passed to DLSODAR can either
!! have a static (fixed) length large enough for both methods,
!! or have a dynamic (changing) length altered by the calling
!! program in response to output from DLSODAR.
!!
!!#### Fixed Length Case
!!
!!   If the RWORK length is to be fixed, it should be at least
!!   max (LRN, LRS),
!!   where LRN and LRS are the RWORK lengths required when the
!!   current method is nonstiff or stiff, respectively.
!!
!!   The separate RWORK length requirements LRN and LRS are
!!   as follows:
!!
!!   If NEQ is constant and the maximum method orders have
!!   their default values, then
!!```text
!!             LRN = 20 + 16*NEQ + 3*NG,
!!             LRS = 22 + 9*NEQ + NEQ**2 + 3*NG           (JT = 1 or 2),
!!             LRS = 22 + 10*NEQ + (2*ML+MU)*NEQ + 3*NG   (JT = 4 or 5).
!!          Under any other conditions, LRN and LRS are given by:
!!             LRN = 20 + NYH*(MXORDN+1) + 3*NEQ + 3*NG,
!!             LRS = 20 + NYH*(MXORDS+1) + 3*NEQ + LMAT + 3*NG,
!!          where
!!             NYH    = the initial value of NEQ,
!!             MXORDN = 12, unless a smaller value is given as an
!!                      optional input,
!!             MXORDS = 5, unless a smaller value is given as an
!!                      optional input,
!!             LMAT   = length of matrix work space:
!!             LMAT   = NEQ**2 + 2              if JT = 1 or 2,
!!             LMAT   = (2*ML + MU + 1)*NEQ + 2 if JT = 4 or 5.
!!```
!!#### Dynamic Length Case
!! If the length of RWORK is to be dynamic, then it should
!! be at least LRN or LRS, as defined above, depending on the
!! current method.  Initially, it must be at least LRN (since
!! DLSODAR starts with the nonstiff method).  On any return
!! from DLSODAR, the optional output MCUR indicates the current
!! method.  If MCUR differs from the value it had on the
!! previous return, or if there has only been one call to
!! DLSODAR and MCUR is now 2, then DLSODAR has switched
!! methods during the last call, and the length of RWORK
!! should be reset (to LRN if MCUR = 1, or to LRS if
!! MCUR = 2).  (An increase in the RWORK length is required
!! if DLSODAR returned ISTATE = -7, but not otherwise.)
!! After resetting the length, call DLSODAR with ISTATE = 3
!! to signal that change.
!!
!! LRW
!!
!! : the length of the array RWORK, as declared by the user.
!!          (This will be checked by the solver.)
!!
!! IWORK
!!
!! : an integer array for work space.
!! As DLSODAR switches automatically between stiff and nonstiff
!! methods, the required length of IWORK can change during
!! problem, between
!!             LIS = 20 + NEQ   and   LIN = 20,
!! respectively.  Thus the IWORK array passed to DLSODAR can
!! either have a fixed length of at least 20 + NEQ, or have a
!! dynamic length of at least LIN or LIS, depending on the
!! current method.  The comments on dynamic length under
!! RWORK above apply here.  Initially, this length need
!! only be at least LIN = 20.
!!
!! The first few words of IWORK are used for conditional and
!! optional inputs and optional outputs.
!!
!! The following 2 words in IWORK are conditional inputs:
!!```text
!!            IWORK(1) = ML
!!            IWORK(2) = MU
!!```
!! These are the lower and upper half-bandwidths, respectively, of the
!! banded Jacobian, excluding the main diagonal.  The band is defined by
!! the matrix locations (i,j) with i-ML .le. j .le. i+MU.  ML and MU must
!! satisfy  0 .le.  ML,MU  .le. NEQ-1.  These are required if JT is 4 or 5,
!! and ignored otherwise.  ML and MU may in fact be the band parameters
!! for a matrix to which df/dy is only approximately equal.
!!
!! LIW
!!
!! : the length of the array IWORK, as declared by the user.
!! (This will be checked by the solver.)
!!
!! **Note**: The base addresses of the work arrays must not be
!! altered between calls to DLSODAR for the same problem.
!! The contents of the work arrays must not be altered
!! between calls, except possibly for the conditional and
!! optional inputs, and except for the last 3\*NEQ words of RWORK.
!! The latter space is used for internal scratch space, and so is
!! available for use by the user outside DLSODAR between calls, if
!! desired (but not for use by F, JAC, or G).
!!
!! JAC
!!
!! : the name of the user-supplied routine to compute the
!! Jacobian matrix, df/dy, if JT = 1 or 4.  The JAC routine
!! is optional, but if the problem is expected to be stiff much
!! of the time, you are encouraged to supply JAC, for the sake
!! of efficiency.  (Alternatively, set JT = 2 or 5 to have
!! DLSODAR compute df/dy internally by difference quotients.)
!! If and when DLSODAR uses df/dy, it treats this NEQ by NEQ
!! matrix either as full (JT = 1 or 2), or as banded (JT =
!! 4 or 5) with half-bandwidths ML and MU (discussed under
!! IWORK above).  In either case, if JT = 1 or 4, the JAC
!! routine must compute df/dy as a function of the scalar t
!! and the vector y.  It is to have the form
!!```fortran
!!       SUBROUTINE JAC (NEQ, T, Y, ML, MU, PD, NROWPD)
!!       DOUBLE PRECISION T, Y(*), PD(NROWPD,*)
!!```
!! where NEQ, T, Y, ML, MU, and NROWPD are input and the array
!! PD is to be loaded with partial derivatives (elements of
!! the Jacobian matrix) on output.  PD must be given a first
!! dimension of NROWPD.  T and Y have the same meaning as in
!! Subroutine F.
!!
!! In the full matrix case (JT = 1), ML and MU are
!! ignored, and the Jacobian is to be loaded into PD in
!! columnwise manner, with df(i)/dy(j) loaded into pd(i,j).
!!
!! In the band matrix case (JT = 4), the elements
!! within the band are to be loaded into PD in columnwise
!! manner, with diagonal lines of df/dy loaded into the rows
!! of PD.  Thus df(i)/dy(j) is to be loaded into PD(i-j+MU+1,j).
!! ML and MU are the half-bandwidth parameters (see IWORK).
!! The locations in PD in the two triangular areas which
!! correspond to nonexistent matrix elements can be ignored
!! or loaded arbitrarily, as they are overwritten by DLSODAR.
!!
!! JAC need not provide df/dy exactly.  A crude
!! approximation (possibly with a smaller bandwidth) will do.
!!
!! In either case, PD is preset to zero by the solver,
!! so that only the nonzero elements need be loaded by JAC.
!! Each call to JAC is preceded by a call to F with the same
!! arguments NEQ, T, and Y.  Thus to gain some efficiency,
!! intermediate quantities shared by both calculations may be
!! saved in a user Common block by F and not recomputed by JAC,
!! if desired.  Also, JAC may alter the Y array, if desired.
!! JAC must be declared External in the calling program.
!!
!! Subroutine JAC may access user-defined quantities in
!! NEQ(2),... and/or in Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in JAC) and/or Y has length exceeding NEQ(1).
!! See the descriptions of NEQ and Y above.
!!
!! JT
!!
!! : Jacobian type indicator.  Used only for input.
!!
!! JT specifies how the Jacobian matrix df/dy will be
!! treated, if and when DLSODAR requires this matrix.
!! JT has the following values and meanings:
!!
!! value | description
!! ----- | --------------------------------------------------------------
!!    1  | means a user-supplied full (NEQ by NEQ) Jacobian.
!!    2  | means an internally generated (difference quotient) full
!!       | Jacobian (using NEQ extra calls to F per df/dy value).
!!    4  | means a user-supplied banded Jacobian.
!!    5  | means an internally generated banded Jacobian (using
!!       | ML+MU+1 extra calls to F per df/dy evaluation).
!!
!! If JT = 1 or 4, the user must supply a Subroutine JAC
!! (the name is arbitrary) as described above under JAC.
!! If JT = 2 or 5, a dummy argument can be used.
!!
!! G
!!
!! : the name of subroutine for constraint functions, whose
!! roots are desired during the integration.  It is to have
!! the form
!!```fortran
!!       SUBROUTINE G (NEQ, T, Y, NG, GOUT)
!!       DOUBLE PRECISION T, Y(*), GOUT(NG)
!!```
!! where NEQ, T, Y, and NG are input, and the array GOUT
!! is output.  NEQ, T, and Y have the same meaning as in
!! the F routine, and GOUT is an array of length NG.
!! For i = 1,...,NG, this routine is to load into GOUT(i)
!! the value at (T,Y) of the i-th constraint function g(i).
!! DLSODAR will find roots of the g(i) of odd multiplicity
!! (i.e. sign changes) as they occur during the integration.
!! G must be declared External in the calling program.
!!
!! Caution:  Because of numerical errors in the functions
!! g(i) due to roundoff and integration error, DLSODAR may
!! return false roots, or return the same root at two or more
!! nearly equal values of t.  If such false roots are
!! suspected, the user should consider smaller error tolerances
!! and/or higher precision in the evaluation of the g(i).
!!
!! If a root of some g(i) defines the end of the problem,
!! the input to DLSODAR should nevertheless allow integration
!! to a point slightly past that root, so that DLSODAR can
!! locate the root by interpolation.
!!
!! Subroutine G may access user-defined quantities in
!! NEQ(2),... and Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in G) and/or Y has length exceeding NEQ(1).
!! See the descriptions of NEQ and Y above.
!!
!! NG
!!
!! : number of constraint functions g(i).  If there are none,
!! set NG = 0, and pass a dummy name for G.
!!
!! JROOT
!!
!! : integer array of length NG.  Used only for output.
!! On a return with ISTATE = 3 (one or more roots found),
!! JROOT(i) = 1 if g(i) has a root at T, or JROOT(i) = 0 if not.
!!
!!-----------------------------------------------------------------------
!!
!!### Optional Inputs.
!!
!! The following is a list of the optional inputs provided for in the
!! call sequence.  (See also Part 2.)  For each such input variable,
!! this table lists its name as used in this documentation, its
!! location in the call sequence, its meaning, and the default value.
!! The use of any of these inputs requires IOPT = 1, and in that
!! case all of these inputs are examined.  A value of zero for any
!! of these optional inputs will cause the default value to be used.
!! Thus to use a subset of the optional inputs, simply preload
!! locations 5 to 10 in RWORK and IWORK to 0.0 and 0 respectively, and
!! then set those of interest to nonzero values.
!!
!! Name  | Location |     Meaning and Default Value
!! ----- | -------- | ---------------------------------------------------
!! H0    | RWORK(5) | the step size to be attempted on the first step.
!!       |          | The default value is determined by the solver.
!!       |          |
!! HMAX  | RWORK(6) | the maximum absolute step size allowed.
!!       |          | The default value is infinite.
!!       |          |
!! HMIN  | RWORK(7) | the minimum absolute step size allowed.
!!       |          | The default value is 0.  (This lower bound is not
!!       |          | enforced on the final step before reaching TCRIT
!!       |          | when ITASK = 4 or 5.)
!!       |          |
!! IXPR  | IWORK(5) | flag to generate extra printing at method switches.
!!       |          | IXPR = 0 means no extra printing (the default).
!!       |          | IXPR = 1 means print data on each switch.
!!       |          | T, H, and NST will be printed on the same logical
!!       |          | unit as used for error messages.
!!       |          |
!! MXSTEP| IWORK(6) | maximum number of (internally defined) steps
!!       |          | allowed during one call to the solver.
!!       |          | The default value is 500.
!!       |          |
!! MXHNIL| IWORK(7) | maximum number of messages printed (per problem)
!!       |          | warning that T + H = T on a step (H = step size).
!!       |          | This must be positive to result in a non-default
!!       |          | value.  The default value is 10.
!!       |          |
!! MXORDN| IWORK(8) | the maximum order to be allowed for the nonstiff
!!       |          | (Adams) method.  The default value is 12.
!!       |          | If MXORDN exceeds the default value, it will
!!       |          | be reduced to the default value.
!!       |          | MXORDN is held constant during the problem.
!!       |          |
!! MXORDS| IWORK(9) | the maximum order to be allowed for the stiff
!!       |          | (BDF) method.  The default value is 5.
!!       |          | If MXORDS exceeds the default value, it will
!!       |          | be reduced to the default value.
!!       |          | MXORDS is held constant during the problem.
!!
!!-----------------------------------------------------------------------
!!
!!### Optional Outputs.
!!
!! As optional additional output from DLSODAR, the variables listed
!! below are quantities related to the performance of DLSODAR
!! which are available to the user.  These are communicated by way of
!! the work arrays, but also have internal mnemonic names as shown.
!!
!! Except where stated otherwise, all of these outputs are defined
!! on any successful return from DLSODAR, and on any return with
!! ISTATE = -1, -2, -4, -5, or -6.
!!
!! On an illegal input return
!! (ISTATE = -3), they will be unchanged from their existing values
!! (if any), except possibly for TOLSF, LENRW, and LENIW.
!!
!! On any error return, outputs relevant to the error will be defined,
!! as noted below.
!!
!! Name  | Location |     Meaning
!! ----- |--------- | ---------------------------------------------------
!! HU    | RWORK(11)| the step size in t last used (successfully).
!!       |          |
!! HCUR  | RWORK(12)| the step size to be attempted on the next step.
!!       |          |
!! TCUR  | RWORK(13)| the current value of the independent variable
!!       |          | which the solver has actually reached, i.e. the
!!       |          | current internal mesh point in t.  On output, TCUR
!!       |          | will always be at least as far as the argument
!!       |          | T, but may be farther (if interpolation was done).
!!       |          |
!! TOLSF | RWORK(14)| a tolerance scale factor, greater than 1.0,
!!       |          | computed when a request for too much accuracy was
!!       |          | detected (ISTATE = -3 if detected at the start of
!!       |          | the problem, ISTATE = -2 otherwise).  If ITOL is
!!       |          | left unaltered but RTOL and ATOL are uniformly
!!       |          | scaled up by a factor of TOLSF for the next call,
!!       |          | then the solver is deemed likely to succeed.
!!       |          | (The user may also ignore TOLSF and alter the
!!       |          | tolerance parameters in any other way appropriate.)
!!       |          |
!! TSW   | RWORK(15)| the value of t at the time of the last method
!!       |          | switch, if any.
!!       |          |
!! NGE   | IWORK(10)| the number of g evaluations for the problem so far.
!!       |          |
!! NST   | IWORK(11)| the number of steps taken for the problem so far.
!!       |          |
!! NFE   | IWORK(12)| the number of f evaluations for the problem so far.
!!       |          |
!! NJE   | IWORK(13)| the number of Jacobian evaluations (and of matrix
!!       |          | LU decompositions) for the problem so far.
!!       |          |
!! NQU   | IWORK(14)| the method order last used (successfully).
!!       |          |
!! NQCUR | IWORK(15)| the order to be attempted on the next step.
!!       |          |
!! IMXER | IWORK(16)| the index of the component of largest magnitude in
!!       |          | the weighted local error vector ( E(i)/EWT(i) ),
!!       |          | on an error return with ISTATE = -4 or -5.
!!       |          |
!! LENRW | IWORK(17)| the length of RWORK actually required, assuming
!!       |          | that the length of RWORK is to be fixed for the
!!       |          | rest of the problem, and that switching may occur.
!!       |          | This is defined on normal returns and on an illegal
!!       |          | input return for insufficient storage.
!!       |          |
!! LENIW | IWORK(18)| the length of IWORK actually required, assuming
!!       |          | that the length of IWORK is to be fixed for the
!!       |          | rest of the problem, and that switching may occur.
!!       |          | This is defined on normal returns and on an illegal
!!       |          | input return for insufficient storage.
!!       |          |
!! MUSED | IWORK(19)| the method indicator for the last successful step:
!!       |          | 1 means Adams (nonstiff), 2 means BDF (stiff).
!!       |          |
!! MCUR  | IWORK(20)| the current method indicator:
!!       |          | 1 means Adams (nonstiff), 2 means BDF (stiff).
!!       |          | This is the method to be attempted
!!       |          | on the next step.  Thus it differs from MUSED
!!       |          | only if a method switch has just been made.
!!
!! The following two arrays are segments of the RWORK array which
!! may also be of interest to the user as optional outputs.
!! For each array, the table below gives its internal name,
!! its base address in RWORK, and its description.
!!
!! Name  | Base Address |    Description
!! ----- | ------------ | ---------------------------------------------------
!!       |              |
!! YH    | 21 + 3\*NG   |  the Nordsieck history array, of size NYH by
!!       |              | (NQCUR + 1), where NYH is the initial value
!!       |              | of NEQ.  For j = 0,1,...,NQCUR, column j+1
!!       |              | of YH contains HCUR\*\*j/factorial(j) times
!!       |              | the j-th derivative of the interpolating
!!       |              | polynomial currently representing the solution,
!!       |              | evaluated at t = TCUR.
!!       |              |
!! ACOR  |  LACOR       | array of size NEQ used for the accumulated
!!       | (from Common | corrections on each step, scaled on output
!!       |   as noted)  | to represent the estimated local error in y
!!       |              | on the last step.  This is the vector E in
!!       |              | the description of the error control.  It is
!!       |              | defined only on a successful return from
!!       |              | DLSODAR.  The base address LACOR is obtained by
!!       |              | including in the user's program the
!!       |              | following 2 lines:
!!       |              |    COMMON /DLS001/ RLS(218), ILS(37)
!!       |              |    LACOR = ILS(22)
!!
!!### Part 2.  Other Routines Callable.
!!
!! The following are optional calls which the user may make to
!! gain additional capabilities in conjunction with DLSODAR.
!! (The routines XSETUN and XSETF are designed to conform to the
!! SLATEC error handling package.)
!!
!! Form of Call                | Function
!! --------------------------- | -----------------------------------------
!!  CALL XSETUN(LUN)           | Set the logical unit number, LUN, for
!!                             | output of messages from DLSODAR, if
!!                             | the default is not desired.
!!                             | The default value of LUN is 6.
!!                             |
!!  CALL XSETF(MFLAG)          | Set a flag to control the printing of
!!                             | messages by DLSODAR.
!!                             | MFLAG = 0 means do not print. (Danger:
!!                             | This risks losing valuable information.)
!!                             | MFLAG = 1 means print (the default).
!!                             |
!!                             | Either of the above calls may be made at
!!                             | any time and will take effect immediately.
!!                             |
!!  CALL DSRCAR(RSAV,ISAV,JOB) | saves and restores the contents of
!!                             | the internal Common blocks used by
!!                             | DLSODAR (see Part 3 below).
!!                             | RSAV must be a real array of length 245
!!                             | or more, and ISAV must be an integer
!!                             | array of length 55 or more.
!!                             | JOB=1 means save Common into RSAV/ISAV.
!!                             | JOB=2 means restore Common from RSAV/ISAV.
!!                             |
!!                             |    DSRCAR is useful if one is
!!                             | interrupting a run and restarting
!!                             | later, or alternating between two or
!!                             | more problems solved with DLSODAR.
!!                             |
!!  CALL DINTDY(,,,,,)         | Provide derivatives of y, of various
!!       (see below)           | orders, at a specified point t, if
!!                             | desired.  It may be called only after
!!                             | a successful return from DLSODAR.
!!
!! The detailed instructions for using DINTDY are as follows.
!! The form of the call is:
!!```fortran
!!   LYH = 21 + 3*NG
!!   CALL DINTDY (T, K, RWORK(LYH), NYH, DKY, IFLAG)
!!```
!! The input parameters are:
!!
!! T
!!
!! : value of independent variable where answers are desired
!! (normally the same as the T last returned by DLSODAR).
!! For valid results, T must lie between TCUR - HU and TCUR.
!! (See optional outputs for TCUR and HU.)
!!
!! K
!!
!! : integer order of the derivative desired.  K must satisfy
!! 0 .le. K .le. NQCUR, where NQCUR is the current order
!! (see optional outputs).  The capability corresponding
!! to K = 0, i.e. computing y(t), is already provided
!! by DLSODAR directly.  Since NQCUR .ge. 1, the first
!! derivative dy/dt is always available with DINTDY.
!!
!! LYH
!!
!! : 21 + 3\*NG = base address in RWORK of the history array YH.
!!
!! NYH
!!
!! : column length of YH, equal to the initial value of NEQ.
!!
!! The output parameters are:
!!
!! DKY
!!
!! : a real array of length NEQ containing the computed value
!! of the K-th derivative of y(t).
!!
!! IFLAG
!!
!! : integer flag, returned as 0 if K and T were legal,
!! -1 if K was illegal, and -2 if T was illegal.
!! On an error return, a message is also written.
!!-----------------------------------------------------------------------
!!### Part 3.  Save and Restore Program State
!!
!! If the solution of a given problem by DLSODAR is to be interrupted
!! and then later continued, such as when restarting an interrupted run
!! or alternating between two or more problems, the user should save,
!! following the return from the last DLSODAR call prior to the
!! interruption, the contents of the call sequence variables and the
!! internal state variables, and later restore these values before the
!! next DLSODAR call for that problem.  To save and restore,
!! use Subroutine DSRCAR (see Part 2 above).
!!
!!-----------------------------------------------------------------------
!!### Part 4.  Optionally Replaceable Solver Routines.
!!
!! Below is a description of a routine in the DLSODAR package which
!! relates to the measurement of errors, and can be
!! replaced by a user-supplied version, if desired.  However, since such
!! a replacement may have a major impact on performance, it should be
!! done only when absolutely necessary, and only with great caution.
!! (Note: The means by which the package version of a routine is
!! superseded by the user's version may be system-dependent.)
!!
!! (a) DEWSET.
!! The following subroutine is called just before each internal
!! integration step, and sets the array of error weights, EWT, as
!! described under ITOL/RTOL/ATOL above:
!!     Subroutine DEWSET (NEQ, ITOL, RTOL, ATOL, YCUR, EWT)
!! where NEQ, ITOL, RTOL, and ATOL are as in the DLSODAR call sequence,
!! YCUR contains the current dependent variable vector, and
!! EWT is the array of weights set by DEWSET.
!!
!! If the user supplies this subroutine, it must return in EWT(i)
!! (i = 1,...,NEQ) a positive quantity suitable for comparing errors
!! in y(i) to.  The EWT array returned by DEWSET is passed to the
!! DMNORM routine, and also used by DLSODAR in the computation
!! of the optional output IMXER, and the increments for difference
!! quotient Jacobians.
!!
!! In the user-supplied version of DEWSET, it may be desirable to use
!! the current values of derivatives of y.  Derivatives up to order NQ
!! are available from the history array YH, described above under
!! optional outputs.  In DEWSET, YH is identical to the YCUR array,
!! extended to NQ + 1 columns with a column length of NYH and scale
!! factors of H\*\*j/factorial(j).  On the first call for the problem,
!! given by NST = 0, NQ is 1 and H is temporarily set to 1.0.
!! NYH is the initial value of NEQ.  The quantities NQ, H, and NST
!! can be obtained by including in DEWSET the statements:
!!     DOUBLE PRECISION RLS
!!     COMMON /DLS001/ RLS(218),ILS(37)
!!     NQ = ILS(33)
!!     NST = ILS(34)
!!     H = RLS(212)
!! Thus, for example, the current value of dy/dt can be obtained as
!! YCUR(NYH+i)/H  (i=1,...,NEQ)  (and the division by H is
!! unnecessary when NST = 0).
!!-----------------------------------------------------------------------
!!### Pedigree:
!!
!! _DLSODAR_ is derived from the Livermore Solver for Ordinary
!! Differential Equations package ODEPACK, and is in double precision.
!!
!!### Authors
!!                Alan C. Hindmarsh,
!!                Center for Applied Scientific Computing, L-561
!!                Lawrence Livermore National Laboratory
!!                Livermore, CA 94551
!! and
!!                Linda R. Petzold
!!                Univ. of California at Santa Barbara
!!                Dept. of Computer Science
!!                Santa Barbara, CA 93106
!!
!!### References
!! 1.  Alan C. Hindmarsh,  ODEPACK, A Systematized Collection of ODE
!!     Solvers, in Scientific Computing, R. S. Stepleman et al. (Eds.),
!!     North-Holland, Amsterdam, 1983, pp. 55-64.
!! 2.  Linda R. Petzold, Automatic Selection of Methods for Solving
!!     Stiff and Nonstiff Systems of Ordinary Differential Equations,
!!     Siam J. Sci. Stat. Comput. 4 (1983), pp. 136-148.
!! 3.  Kathie L. Hiebert and Lawrence F. Shampine, Implicitly Defined
!!     Output Points for Solutions of ODEs, Sandia Report SAND80-0180,
!!     February 1980.
!!-----------------------------------------------------------------------
!! Other routines in the DLSODAR package.
!!
!! In addition to Subroutine DLSODAR, the DLSODAR package includes the
!! following subroutines and function routines:
!!
!!  DRCHEK
!!
!!  : does preliminary checking for roots, and serves as an
!!  interface between Subroutine DLSODAR and Subroutine DROOTS.
!!
!!  DROOTS
!!
!!  : finds the leftmost root of a set of functions.
!!
!!  DINTDY
!!
!!  : computes an interpolated value of the y vector at t = TOUT.
!!
!!  DSTODA
!!
!!  : is the core integrator, which does one step of the
!!  integration and the associated error control.
!!
!!  DCFODE
!!
!!  : sets all method coefficients and test constants.
!!
!!  DPRJA
!!
!!  : computes and preprocesses the Jacobian matrix J = df/dy
!!  and the Newton iteration matrix P = I - h\*l0\*J.
!!
!!  DSOLSY
!!
!!  : manages solution of linear system in chord iteration.
!!
!!  DEWSET
!!
!!  : sets the error weight vector EWT before each step.
!!
!!  DMNORM
!!
!!  : computes the weighted max-norm of a vector.
!!
!!  DFNORM
!!
!!  : computes the norm of a full matrix consistent with the
!!  weighted max-norm on vectors.
!!
!!  DBNORM
!!
!!  : computes the norm of a band matrix consistent with the
!!  weighted max-norm on vectors.
!!
!!  DSRCAR
!!
!!  : is a user-callable routine to save and restore
!!  the contents of the internal Common blocks.
!!
!!  DGEFA and DGESL
!!
!!  : are routines from LINPACK for solving full
!!  systems of linear algebraic equations.
!!
!!  DGBFA and DGBSL
!!
!!  : are routines from LINPACK for solving banded
!!  linear systems.
!!  DCOPY
!!
!!  : is one of the basic linear algebra modules (BLAS).
!!
!!  XERRWD, XSETUN, XSETF, and IXSAV
!!
!!  : handle the printing of all
!!  error messages and warnings.  XERRWD is machine-dependent.
!!
!! Note:  DMNORM, DFNORM, DBNORM, and IXSAV are
!! function routines.  All the others are subroutines.
!!
!!-----------------------------------------------------------------------
!
! ### REVISION HISTORY  (YYYYMMDD)
!  19811102  DATE WRITTEN
!  19820126  Fixed bug in tests of work space lengths;
!            minor corrections in main prologue and comments.
!  19820507  Fixed bug in RCHEK in setting HMING.
!  19870330  Major update: corrected comments throughout;
!            removed TRET from Common; rewrote EWSET with 4 loops;
!            fixed t test in INTDY; added Cray directives in STODA;
!            in STODA, fixed DELP init. and logic around PJAC call;
!            combined routines to save/restore Common;
!            passed LEVEL = 0 in error message calls (except run abort).
!  19970225  Fixed lines setting JSTART = -2 in Subroutine LSODAR.
!  20010425  Major update: convert source lines to upper case;
!            added *DECK lines; changed from 1 to * in dummy dimensions;
!            changed names R1MACH/D1MACH to RUMACH/DUMACH;
!            renamed routines for uniqueness across single/double prec.;
!            converted intrinsic names to generic form;
!            removed ILLIN and NTREP (data loaded) from Common;
!            removed all 'own' variables from Common;
!            changed error messages to quoted strings;
!            replaced XERRWV/XERRWD with 1993 revised version;
!            converted prologues, comments, error messages to mixed case;
!            numerous corrections to prologues and internal comments.
!  20010507  Converted single precision source to double precision.
!  20010613  Revised excess accuracy test (to match rest of ODEPACK).
!  20010808  Fixed bug in DPRJA (matrix in DBNORM call).
!  20020502  Corrected declarations in descriptions of user routines.
!  20031105  Restored 'own' variables to Common blocks, to enable
!            interrupt/restart feature.
!  20031112  Added SAVE statements for data-loaded constants.
!
!!-----------------------------------------------------------------------
recursive subroutine dlsodar(me,Neq,Y,T,Tout,Itol,Rtol,Atol,Itask,Istate,Iopt,Rwork,Lrw,Iwork,Liw,Jt,Ng,Jroot)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    logical :: first_step   !! the first step of the problem (ISTATE = 1)
    real(wp), dimension(*) :: Y
    real(wp), dimension(*), intent(in) :: Atol
    real(wp), dimension(*), intent(in) :: Rtol
    real(wp) :: atoli, ayi, big, ewti, h0, hmax, hmx, rh, rtoli, size, sum, tcrit, tdist, tnext, tol, tolsf, tp, w0
    integer :: i, i1, i2, iflag, imxer, irfp, irt, kgo, len1, len1c, len1n, len1s, len2, leniw, leniwc, lenrw, lenrwc, &
             & lenwm, lenyh, lf0, lyhnew, ml, mu
    logical :: ihit
    integer, intent(in) :: Iopt
    integer, intent(inout) :: Istate
    integer, intent(in) :: Itask
    integer, intent(in) :: Itol
    integer, intent(in) :: Jt
    integer, intent(in) :: Liw
    integer, intent(in) :: Lrw
    integer, intent(in) :: Ng
    integer, intent(inout), dimension(Liw) :: Iwork
    integer, dimension(Ng), intent(inout) :: Jroot
    integer, parameter :: mord(2) = [12, 5]   !! default maximum orders (Adams, BDF)
    character(60) :: msg
    integer, parameter :: mxhnl0 = 10, mxstp0 = 500   !! default MXHNIL, MXSTEP
    integer, dimension(*) :: Neq
    real(wp), intent(inout), dimension(Lrw) :: Rwork
    real(wp), intent(inout) :: T
    real(wp), intent(in) :: Tout
    !
    ! -----------------------------------------------------------------------
    !  The following three internal Common blocks contain
    !  (a) variables which are local to any subroutine but whose values must
    !      be preserved between calls to the routine ("own" variables), and
    !  (b) variables which are communicated between subroutines.
    !  The block DLS001 is declared in subroutines DLSODAR, DINTDY, DSTODA,
    !  DPRJA, and DSOLSY.
    !  The type(DLSA01)::DLSA is declared in subroutines DLSODAR, DSTODA, DPRJA.
    !  The block DLSR01 is declared in subroutines DLSODAR, DRCHEK, DROOTS.
    !  Groups of variables are replaced by dummy arrays in the Common
    !  declarations in routines where those variables are not used.
    ! -----------------------------------------------------------------------
    !
    ihit = .false.
    ! -----------------------------------------------------------------------
    !  Block A.
    !  This code block is executed on every call.
    !  It tests ISTATE and ITASK for legality and branches appropriately.
    !  If ISTATE .gt. 1 but the flag INIT shows that initialization has
    !  not yet been done, an error return occurs.
    !  If ISTATE = 1 and TOUT = T, return immediately.
    ! -----------------------------------------------------------------------
    if (Ng.gt.0) Jroot(ng) = 0

    first_step = .false.
    if ( Istate<1 .or. Istate>3 ) then
        ! -----------------------------------------------------------------------
        !  Block I.
        !  The following block handles all error returns due to illegal input
        !  (ISTATE = -3), as detected before calling the core integrator.
        !  First the error message routine is called.  If the illegal input
        !  is a negative ISTATE, the run is aborted (apparent infinite loop).
        ! -----------------------------------------------------------------------
        msg = 'DLSODAR-  ISTATE(=I1) illegal.'
        call me%xerrwd(msg,30,1,0,1,Istate,0,0,0.0_wp,0.0_wp)
        if ( Istate>=0 ) then
            call illegal_input()
            return
        endif
        !
        msg = 'DLSODAR-  Run aborted.. apparent infinite loop.   '
        call me%xerrwd(msg,50,303,2,0,0,0,0,0.0_wp,0.0_wp)
        return
    else
        if ( Itask<1 .or. Itask>5 ) then
            msg = 'DLSODAR-  ITASK (=I1) illegal.'
            call me%xerrwd(msg,30,2,0,1,Itask,0,0,0.0_wp,0.0_wp)
            call illegal_input()
            return
        else
            me%dlsr%itaskc = Itask
            if ( Istate==1 ) then
                me%dls1%init = 0
                if ( Tout==T ) return
            elseif ( me%dls1%init==0 ) then
                msg = 'DLSODAR-  ISTATE.gt.1 but DLSODAR not initialized.'
                call me%xerrwd(msg,50,3,0,0,0,0,0,0.0_wp,0.0_wp)
                call illegal_input()
                return
            endif
            if ( Istate/=2 ) then   ! (ISTATE = 2: skip to the stop conditions, Block D)
                ! -----------------------------------------------------------------------
                !  Block B.
                !  The next code block is executed for the initial call (ISTATE = 1),
                !  or for a continuation call with parameter changes (ISTATE = 3).
                !  It contains checking of all inputs and various initializations.
                !
                !  First check legality of the non-optional inputs NEQ, ITOL, IOPT,
                !  JT, ML, MU, and NG.
                ! -----------------------------------------------------------------------
                if ( Neq(1)<=0 ) then
                    msg = 'DLSODAR-  NEQ (=I1) .lt. 1    '
                    call me%xerrwd(msg,30,4,0,1,Neq(1),0,0,0.0_wp,0.0_wp)
                    call illegal_input()
                    return
                else
                    if ( Istate/=1 ) then
                        if ( Neq(1)>me%dls1%n ) then
                            msg = 'DLSODAR-  ISTATE = 3 and NEQ increased (I1 to I2).'
                            call me%xerrwd(msg,50,5,0,2,me%dls1%n,Neq(1),0,0.0_wp,0.0_wp)
                            call illegal_input()
                            return
                        endif
                    endif
                    me%dls1%n = Neq(1)
                    if ( Itol<1 .or. Itol>4 ) then
                        msg = 'DLSODAR-  ITOL (=I1) illegal. '
                        call me%xerrwd(msg,30,6,0,1,Itol,0,0,0.0_wp,0.0_wp)
                        call illegal_input()
                        return
                    elseif ( Iopt<0 .or. Iopt>1 ) then
                        msg = 'DLSODAR-  IOPT (=I1) illegal. '
                        call me%xerrwd(msg,30,7,0,1,Iopt,0,0,0.0_wp,0.0_wp)
                        call illegal_input()
                        return
                    elseif ( Jt==3 .or. Jt<1 .or. Jt>5 ) then
                        msg = 'DLSODAR-  JT (=I1) illegal.   '
                        call me%xerrwd(msg,30,8,0,1,Jt,0,0,0.0_wp,0.0_wp)
                        call illegal_input()
                        return
                    else
                        me%dlsa%jtyp = Jt
                        if ( Jt>2 ) then
                            ml = Iwork(1)
                            mu = Iwork(2)
                            if ( ml<0 .or. ml>=me%dls1%n ) then
                                msg = 'DLSODAR-  ML (=I1) illegal: .lt.0 or .ge.NEQ (=I2)'
                                call me%xerrwd(msg,50,9,0,2,ml,Neq(1),0,0.0_wp,0.0_wp)
                                call illegal_input()
                                return
                            elseif ( mu<0 .or. mu>=me%dls1%n ) then
                                msg = 'DLSODAR-  MU (=I1) illegal: .lt.0 or .ge.NEQ (=I2)'
                                call me%xerrwd(msg,50,10,0,2,mu,Neq(1),0,0.0_wp,0.0_wp)
                                call illegal_input()
                                return
                            endif
                        endif
                        if ( Ng<0 ) then
                            msg = 'DLSODAR-  NG (=I1) .lt. 0     '
                            call me%xerrwd(msg,30,30,0,1,Ng,0,0,0.0_wp,0.0_wp)
                            call illegal_input()
                            return
                        else
                            if ( Istate/=1 ) then
                                if ( me%dlsr%irfnd==0 .and. Ng/=me%dlsr%ngc ) then
                                    msg = 'DLSODAR-  NG changed (from I1 to I2) illegally,   '
                                    call me%xerrwd(msg,50,31,0,0,0,0,0,0.0_wp,0.0_wp)
                                    msg = '      i.e. not immediately after a root was found.'
                                    call me%xerrwd(msg,50,31,0,2,me%dlsr%ngc,Ng,0,0.0_wp,0.0_wp)
                                    call illegal_input()
                                    return
                                endif
                            endif
                            me%dlsr%ngc = Ng
                            !  Next process and check the optional inputs. --------------------------
                            if ( Iopt==1 ) then
                                me%dlsa%ixpr = Iwork(5)
                                if ( me%dlsa%ixpr<0 .or. me%dlsa%ixpr>1 ) then
                                    msg = 'DLSODAR-  IXPR (=I1) illegal. '
                                    call me%xerrwd(msg,30,11,0,1,me%dlsa%ixpr,0,0,0.0_wp,0.0_wp)
                                    call illegal_input()
                                    return
                                else
                                    me%dls1%mxstep = Iwork(6)
                                    if ( me%dls1%mxstep<0 ) then
                                        msg = 'DLSODAR-  MXSTEP (=I1) .lt. 0 '
                                        call me%xerrwd(msg,30,12,0,1,me%dls1%mxstep,0,0,0.0_wp,0.0_wp)
                                        call illegal_input()
                                        return
                                    else
                                        if ( me%dls1%mxstep==0 ) me%dls1%mxstep = mxstp0
                                        me%dls1%mxhnil = Iwork(7)
                                        if ( me%dls1%mxhnil<0 ) then
                                            msg = 'DLSODAR-  MXHNIL (=I1) .lt. 0 '
                                            call me%xerrwd(msg,30,13,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                                            call illegal_input()
                                            return
                                        else
                                            if ( me%dls1%mxhnil==0 ) me%dls1%mxhnil = mxhnl0
                                            if ( Istate==1 ) then
                                                h0 = Rwork(5)
                                                me%dlsa%mxordn = Iwork(8)
                                                if ( me%dlsa%mxordn<0 ) then
                                                    msg = 'DLSODAR-  MXORDN (=I1) .lt. 0 '
                                                    call me%xerrwd(msg,30,28,0,1,me%dlsa%mxordn,0,0,0.0_wp,0.0_wp)
                                                    call illegal_input()
                                                    return
                                                else
                                                    if ( me%dlsa%mxordn==0 ) me%dlsa%mxordn = 100
                                                    me%dlsa%mxordn = min(me%dlsa%mxordn,mord(1))
                                                    me%dlsa%mxords = Iwork(9)
                                                    if ( me%dlsa%mxords<0 ) then
                                                        msg = 'DLSODAR-  MXORDS (=I1) .lt. 0 '
                                                        call me%xerrwd(msg,30,29,0,1,me%dlsa%mxords,0,0,0.0_wp,0.0_wp)
                                                        call illegal_input()
                                                        return
                                                    else
                                                        if ( me%dlsa%mxords==0 ) me%dlsa%mxords = 100
                                                        me%dlsa%mxords = min(me%dlsa%mxords,mord(2))
                                                        if ( (Tout-T)*h0<0.0_wp ) then
                                                            msg = 'DLSODAR-  TOUT (=R1) behind T (=R2)     '
                                                            call me%xerrwd(msg,40,14,0,0,0,0,2,Tout,T)
                                                            msg = '      Integration direction is given by H0 (=R1)  '
                                                            call me%xerrwd(msg,50,14,0,0,0,0,1,h0,0.0_wp)
                                                            call illegal_input()
                                                            return
                                                        endif
                                                    endif
                                                endif
                                            endif
                                            hmax = Rwork(6)
                                            if ( hmax<0.0_wp ) then
                                                msg = 'DLSODAR-  HMAX (=R1) .lt. 0.0 '
                                                call me%xerrwd(msg,30,15,0,0,0,0,1,hmax,0.0_wp)
                                                call illegal_input()
                                                return
                                            else
                                                me%dls1%hmxi = 0.0_wp
                                                if ( hmax>0.0_wp ) me%dls1%hmxi = 1.0_wp/hmax
                                                me%dls1%hmin = Rwork(7)
                                                if ( me%dls1%hmin<0.0_wp ) then
                                                    msg = 'DLSODAR-  HMIN (=R1) .lt. 0.0 '
                                                    call me%xerrwd(msg,30,16,0,0,0,0,1,me%dls1%hmin,0.0_wp)
                                                    call illegal_input()
                                                    return
                                                endif
                                            endif
                                        endif
                                    endif
                                endif
                            else
                                me%dlsa%ixpr = 0
                                me%dls1%mxstep = mxstp0
                                me%dls1%mxhnil = mxhnl0
                                me%dls1%hmxi = 0.0_wp
                                me%dls1%hmin = 0.0_wp
                                if ( Istate==1 ) then
                                    h0 = 0.0_wp
                                    me%dlsa%mxordn = mord(1)
                                    me%dlsa%mxords = mord(2)
                                endif
                            endif
                            ! -----------------------------------------------------------------------
                            !  Set work array pointers and check lengths LRW and LIW.
                            !  If ISTATE = 1, METH is initialized to 1 here to facilitate the
                            !  checking of work space lengths.
                            !  Pointers to segments of RWORK and IWORK are named by prefixing L to
                            !  the name of the segment.  E.g., the segment YH starts at RWORK(LYH).
                            !  Segments of RWORK (in order) are denoted  G0, G1, GX, YH, WM,
                            !  EWT, SAVF, ACOR.
                            !  If the lengths provided are insufficient for the current method,
                            !  an error return occurs.  This is treated as illegal input on the
                            !  first call, but as a problem interruption with ISTATE = -7 on a
                            !  continuation call.  If the lengths are sufficient for the current
                            !  method but not for both methods, a warning message is sent.
                            ! -----------------------------------------------------------------------
                            if ( Istate==1 ) me%dls1%meth = 1
                            if ( Istate==1 ) me%dls1%nyh = me%dls1%n
                            me%dlsr%lg0 = 21
                            me%dlsr%lg1 = me%dlsr%lg0 + Ng
                            me%dlsr%lgx = me%dlsr%lg1 + Ng
                            lyhnew = me%dlsr%lgx + Ng
                            if ( Istate==1 ) me%dls1%lyh = lyhnew
                            if ( lyhnew/=me%dls1%lyh ) then
                                !  If ISTATE = 3 and NG was changed, shift YH to its new location. ------
                                lenyh = me%dls1%l*me%dls1%nyh
                                if ( Lrw>=lyhnew-1+lenyh ) then
                                    i1 = 1
                                    if ( lyhnew>me%dls1%lyh ) i1 = -1
                                    !X!call dcopy(lenyh,Rwork(dls1%lyh),i1,Rwork(lyhnew),i1)
                                    Rwork(lyhnew:lyhnew+lenyh-1:i1) = Rwork(me%dls1%lyh:me%dls1%lyh+lenyh-1:i1) !X!
                                    me%dls1%lyh = lyhnew
                                endif
                            endif
                            len1n = lyhnew - 1 + (me%dlsa%mxordn+1)*me%dls1%nyh
                            len1s = lyhnew - 1 + (me%dlsa%mxords+1)*me%dls1%nyh
                            me%dls1%lwm = len1s + 1

                            lenwm = 0
                            if ( Jt<=2 ) lenwm = me%dls1%n*me%dls1%n + 2
                            if ( Jt>=4 ) lenwm = (2*ml+mu+1)*me%dls1%n + 2

                            len1s = len1s + lenwm
                            len1c = len1n
                            if ( me%dls1%meth==2 ) len1c = len1s
                            len1 = max(len1n,len1s)
                            len2 = 3*me%dls1%n
                            lenrw = len1 + len2
                            lenrwc = len1c + len2
                            Iwork(17) = lenrw
                            me%dls1%liwm = 1
                            leniw = 20 + me%dls1%n
                            leniwc = 20
                            if ( me%dls1%meth==2 ) leniwc = leniw
                            Iwork(18) = leniw
                            if ( Istate==1 .and. Lrw<lenrwc ) then
                                msg = 'DLSODAR-  RWORK length needed, LENRW(=I1), exceeds LRW(=I2) '
                                call me%xerrwd(msg,60,17,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
                                call illegal_input()
                                return
                            elseif ( Istate==1 .and. Liw<leniwc ) then
                                msg = 'DLSODAR-  IWORK length needed, LENIW(=I1), exceeds LIW(=I2) '
                                call me%xerrwd(msg,60,18,0,2,leniw,Liw,0,0.0_wp,0.0_wp)
                                call illegal_input()
                                return
                            else
                                if ( Istate==3 .and. Lrw<lenrwc ) then
                                    call rwork_too_small()
                                    return
                                endif
                                if ( Istate==3 .and. Liw<leniwc ) then
                                    call iwork_too_small()
                                    return
                                endif
                                me%dls1%lewt = len1 + 1
                                me%dlsa%insufr = 0
                                if ( Lrw<lenrw ) then
                                    me%dlsa%insufr = 2
                                    me%dls1%lewt = len1c + 1
                                    msg = 'DLSODAR-  Warning.. RWORK length is sufficient for now, but '
                                    call me%xerrwd(msg,60,103,0,0,0,0,0,0.0_wp,0.0_wp)
                                    msg = '      may not be later.  Integration will proceed anyway.   '
                                    call me%xerrwd(msg,60,103,0,0,0,0,0,0.0_wp,0.0_wp)
                                    msg = '      Length needed is LENRW = I1, while LRW = I2.'
                                    call me%xerrwd(msg,50,103,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
                                endif
                                me%dls1%lsavf = me%dls1%lewt + me%dls1%n
                                me%dls1%lacor = me%dls1%lsavf + me%dls1%n
                                me%dlsa%insufi = 0
                                if ( Liw<leniw ) then
                                    me%dlsa%insufi = 2
                                    msg = 'DLSODAR-  Warning.. IWORK length is sufficient for now, but '
                                    call me%xerrwd(msg,60,104,0,0,0,0,0,0.0_wp,0.0_wp)
                                    msg = '      may not be later.  Integration will proceed anyway.   '
                                    call me%xerrwd(msg,60,104,0,0,0,0,0,0.0_wp,0.0_wp)
                                    msg = '      Length needed is LENIW = I1, while LIW = I2.'
                                    call me%xerrwd(msg,50,104,0,2,leniw,Liw,0,0.0_wp,0.0_wp)
                                endif
                                !  Check RTOL and ATOL for legality. ------------------------------------
                                rtoli = Rtol(1)
                                atoli = Atol(1)
                                do i = 1, me%dls1%n
                                    if ( Itol>=3 ) rtoli = Rtol(i)
                                    if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
                                    if ( rtoli<0.0_wp ) then
                                        msg = 'DLSODAR-  RTOL(I1) is R1 .lt. 0.0       '
                                        call me%xerrwd(msg,40,19,0,1,i,0,1,rtoli,0.0_wp)
                                        call illegal_input()
                                        return
                                    elseif ( atoli<0.0_wp ) then
                                        msg = 'DLSODAR-  ATOL(I1) is R1 .lt. 0.0       '
                                        call me%xerrwd(msg,40,20,0,1,i,0,1,atoli,0.0_wp)
                                        call illegal_input()
                                        return
                                    endif
                                enddo
                                if ( Istate==1 ) then
                                    ! -----------------------------------------------------------------------
                                    !  Block C.
                                    !  The next block is for the initial call only (ISTATE = 1).
                                    !  It contains all remaining initializations, the initial call to F,
                                    !  and the calculation of the initial step size.
                                    !  The error weights in EWT are inverted after being loaded.
                                    ! -----------------------------------------------------------------------
                                    me%dls1%uround = epsilon(0.0_wp)
                                    me%dls1%tn = T
                                    me%dlsa%tsw = T
                                    me%dls1%maxord = me%dlsa%mxordn
                                    if ( Itask==4 .or. Itask==5 ) then
                                        tcrit = Rwork(1)
                                        if ( (tcrit-Tout)*(Tout-T)<0.0_wp ) then
                                            call tcrit_behind_tout()
                                            return
                                        endif
                                        if ( h0/=0.0_wp .and. (T+h0-tcrit)*h0>0.0_wp ) h0 = tcrit - T
                                    endif
                                    me%dls1%jstart = 0
                                    me%dls1%nhnil = 0
                                    me%dls1%nst = 0
                                    me%dls1%nje = 0
                                    me%dls1%nslast = 0
                                    me%dls1%hu = 0.0_wp
                                    me%dls1%nqu = 0
                                    me%dlsa%mused = 0
                                    me%dls1%miter = 0
                                    me%dls1%ccmax = 0.3_wp
                                    me%dls1%maxcor = 3
                                    me%dls1%msbp = 20
                                    me%dls1%mxncf = 10
                                    !  Initial call to F.  (LF0 points to YH(*,2).) -------------------------
                                    lf0 = me%dls1%lyh + me%dls1%nyh
                                    call me%call_ode_f(Neq,T,Y,Rwork(lf0))
                                    me%dls1%nfe = 1
                                    !  Load the initial value vector in YH. ---------------------------------
                                    do i = 1, me%dls1%n
                                        Rwork(i+me%dls1%lyh-1) = Y(i)
                                    enddo
                                    !  Load and invert the EWT array.  (H is temporarily set to 1.0.) -------
                                    me%dls1%nq = 1
                                    me%dls1%h = 1.0_wp
                                    call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                                    do i = 1, me%dls1%n
                                        if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                                            ewti = Rwork(me%dls1%lewt+i-1)
                                            msg = 'DLSODAR-  EWT(I1) is R1 .le. 0.0        '
                                            call me%xerrwd(msg,40,21,0,1,i,0,1,ewti,0.0_wp)
                                            call illegal_input()
                                            return
                                        else
                                            Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                                        endif
                                    enddo
                                    ! -----------------------------------------------------------------------
                                    !  The coding below computes the step size, H0, to be attempted on the
                                    !  first step, unless the user has supplied a value for this.
                                    !  First check that TOUT - T differs significantly from zero.
                                    !  A scalar tolerance quantity TOL is computed, as MAX(RTOL(i))
                                    !  if this is positive, or MAX(ATOL(i)/ABS(Y(i))) otherwise, adjusted
                                    !  so as to be between 100*UROUND and 1.0E-3.
                                    !  Then the computed value H0 is given by:
                                    !
                                    !    H0**(-2)  =  1./(TOL * w0**2)  +  TOL * (norm(F))**2
                                    !
                                    !  where   w0     = MAX ( ABS(T), ABS(TOUT) ),
                                    !          F      = the initial value of the vector f(t,y), and
                                    !          norm() = the weighted vector norm used throughout, given by
                                    !                   the DMNORM function routine, and weighted by the
                                    !                   tolerances initially loaded into the EWT array.
                                    !  The sign of H0 is inferred from the initial values of TOUT and T.
                                    !  ABS(H0) is made .le. ABS(TOUT-T) in any case.
                                    ! -----------------------------------------------------------------------
                                    if ( h0==0.0_wp ) then
                                        tdist = abs(Tout-T)
                                        w0 = max(abs(T),abs(Tout))
                                        if ( tdist<2.0_wp*me%dls1%uround*w0 ) then
                                            msg = 'DLSODAR- TOUT(=R1) too close to T(=R2) to start integration.'
                                            call me%xerrwd(msg,60,22,0,0,0,0,2,Tout,T)
                                            call illegal_input()
                                            return
                                        else
                                            tol = Rtol(1)
                                            if ( Itol>2 ) then
                                                do i = 1, me%dls1%n
                                                    tol = max(tol,Rtol(i))
                                                enddo
                                            endif
                                            if ( tol<=0.0_wp ) then
                                                atoli = Atol(1)
                                                do i = 1, me%dls1%n
                                                    if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
                                                    ayi = abs(Y(i))
                                                    if ( ayi/=0.0_wp ) tol = max(tol,atoli/ayi)
                                                enddo
                                            endif
                                            tol = max(tol,100.0_wp*me%dls1%uround)
                                            tol = min(tol,0.001_wp)
                                            sum = dmnorm(me%dls1%n,Rwork(lf0),Rwork(me%dls1%lewt))
                                            sum = 1.0_wp/(tol*w0*w0) + tol*sum**2
                                            h0 = 1.0_wp/sqrt(sum)
                                            h0 = min(h0,tdist)
                                            h0 = sign(h0,Tout-T)
                                        endif
                                    endif
                                    !  Adjust H0 if necessary to meet HMAX bound. ---------------------------
                                    rh = abs(h0)*me%dls1%hmxi
                                    if ( rh>1.0_wp ) h0 = h0/rh
                                    !  Load H with H0 and scale YH(*,2) by H0. ------------------------------
                                    me%dls1%h = h0
                                    do i = 1, me%dls1%n
                                        Rwork(i+lf0-1) = h0*Rwork(i+lf0-1)
                                    enddo
                                    !
                                    !  Check for a zero of g at T. ------------------------------------------
                                    me%dlsr%irfnd = 0
                                    me%dlsr%toutc = Tout
                                    first_step = .true.   ! (skip Block D, and the EWT update before the first step)
                                    if ( me%dlsr%ngc/=0 ) then
                                        call drchek(me,1,Neq,Y,Rwork(me%dls1%lyh),me%dls1%nyh,Rwork(me%dlsr%lg0), &
                                                    Rwork(me%dlsr%lg1),Rwork(me%dlsr%lgx),Jroot,irt)
                                        if ( irt/=0 ) then   ! (a root at the initial point)
                                            msg = 'DLSODAR-  One or more components of g has a root  '
                                            call me%xerrwd(msg,50,32,0,0,0,0,0,0.0_wp,0.0_wp)
                                            msg = '      too near to the initial point.    '
                                            call me%xerrwd(msg,40,32,0,0,0,0,0,0.0_wp,0.0_wp)
                                            call illegal_input()
                                            return
                                        endif
                                    endif
                                else
                                    !  if ISTATE = 3, set flag to signal parameter changes to DSTODA. -------
                                    me%dls1%jstart = -1
                                    if ( me%dls1%n/=me%dls1%nyh ) then
                                        !  NEQ was reduced.  zero part of yh to avoid undefined references. -----
                                        i1 = me%dls1%lyh + me%dls1%l*me%dls1%nyh
                                        i2 = me%dls1%lyh + (me%dls1%maxord+1)*me%dls1%nyh - 1
                                        if ( i1<=i2 ) then
                                            do i = i1, i2
                                                Rwork(i) = 0.0_wp
                                            enddo
                                        endif
                                    endif
                                endif
                            endif
                        endif
                    endif
                endif
            endif   ! (ISTATE /= 2)
        endif
        ! -----------------------------------------------------------------------
        !  Block D.
        !  The next code block is for continuation calls only (ISTATE = 2 or 3)
        !  and is to check stop conditions before taking a step.
        !  First, DRCHEK is called to check for a root within the dlsr%last step
        !  taken, other than the dlsr%last root found there, if any.
        !  If ITASK = 2 or 5, and y(TN) has not yet been returned to the user
        !  because of an intervening root, return through Block G.
        ! -----------------------------------------------------------------------
        if ( .not.first_step ) then
            BLOCKD: block
                me%dls1%nslast = me%dls1%nst
                !
                irfp = me%dlsr%irfnd
                if ( me%dlsr%ngc/=0 ) then
                    if ( Itask==1 .or. Itask==4 ) me%dlsr%toutc = Tout
                    call drchek(me,2,Neq,Y,Rwork(me%dls1%lyh),me%dls1%nyh,Rwork(me%dlsr%lg0),Rwork(me%dlsr%lg1), &
                                Rwork(me%dlsr%lgx),Jroot,irt)
                    if ( irt==1 ) then
                        me%dlsr%irfnd = 1
                        Istate = 3
                        T = me%dlsr%t0
                        call return_outputs()
                        return
                    endif
                endif
                me%dlsr%irfnd = 0
                if ( irfp==1 .and. me%dlsr%tlast/=me%dls1%tn .and. Itask==2 ) then
                    call return_at_tn()
                    return
                endif
                !
                select case (Itask)
                case (2)
                    exit BLOCKD
                case (3)
                    tp = me%dls1%tn - me%dls1%hu*(1.0_wp+100.0_wp*me%dls1%uround)
                    if ( (tp-Tout)*me%dls1%h>0.0_wp ) then
                        msg = 'DLSODAR-  ITASK = I1 and TOUT (=R1) behind TCUR - HU (= R2) '
                        call me%xerrwd(msg,60,23,0,1,Itask,0,2,Tout,tp)
                        call illegal_input()
                        return
                    else
                        if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) exit BLOCKD
                        T = me%dls1%tn
                        call return_at_tn()
                        return
                    endif
                case (4)
                    tcrit = Rwork(1)
                    if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                        call tcrit_behind_tcur()
                        return
                    endif
                    if ( (tcrit-Tout)*me%dls1%h<0.0_wp ) then
                        call tcrit_behind_tout()
                        return
                    endif
                    if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
                        call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                        if ( iflag/=0 ) then
                            call trouble_in_dintdy()
                            return
                        endif
                        T = Tout
                        Istate = 2
                        call return_outputs()
                        return
                    endif
                case (5)
                    tcrit = Rwork(1)
                    if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                        call tcrit_behind_tcur()
                        return
                    endif
                case default
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) exit BLOCKD
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    if ( iflag/=0 ) then
                        call trouble_in_dintdy()
                        return
                    endif
                    T = Tout
                    Istate = 2
                    call return_outputs()
                    return
                endselect
                hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                if ( ihit ) T = tcrit
                if ( irfp==1 .and. me%dlsr%tlast/=me%dls1%tn .and. Itask==5 ) then
                    call return_at_tn()
                    return
                endif
                if ( ihit ) then
                    call return_at_tn()
                    return
                endif
                tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                    me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                    if ( Istate==2 .and. me%dls1%jstart>=0 ) me%dls1%jstart = -2
                endif
            end block BLOCKD
        endif   ! (.not.first_step)
    endif
    ! -----------------------------------------------------------------------
    !  Block E.
    !  The next block is normally executed for all calls and contains
    !  the call to the one-step core integrator DSTODA.
    !
    !  This is a looping point for the integration steps.
    !
    !  First check for too many steps being taken, update EWT (if not at
    !  start of problem), check for too much accuracy being requested, and
    !  check for H below the roundoff level in T.
    ! -----------------------------------------------------------------------
    STEP: do
        if ( .not.first_step ) then
            if ( me%dls1%meth/=me%dlsa%mused ) then
                if ( me%dlsa%insufr==1 ) then
                    call rwork_too_small()
                    return
                endif
                if ( me%dlsa%insufi==1 ) then
                    call iwork_too_small()
                    return
                endif
            endif
            if ( (me%dls1%nst-me%dls1%nslast)>=me%dls1%mxstep ) then
                ! -----------------------------------------------------------------------
                !  Block H.
                !  The following block handles all unsuccessful returns other than
                !  those for illegal input.  First the error message routine is called.
                !  If there was an error test or convergence test failure, IMXER is set.
                !  Then Y is loaded from YH and T is set to TN.
                !  The optional outputs are loaded into the work arrays before returning.
                ! -----------------------------------------------------------------------
                !  The maximum number of steps was taken before reaching TOUT. ----------
                msg = 'DLSODAR-  At current T (=R1), MXSTEP (=I1) steps  '
                call me%xerrwd(msg,50,201,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      taken on this call before reaching TOUT     '
                call me%xerrwd(msg,50,201,0,1,me%dls1%mxstep,0,1,me%dls1%tn,0.0_wp)
                Istate = -1
                call error_return()
                return
            else
                call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                do i = 1, me%dls1%n
                    if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                        !  EWT(i) .le. 0.0 for some i (not at start of problem). ----------------
                        ewti = Rwork(me%dls1%lewt+i-1)
                        msg = 'DLSODAR-  At T(=R1), EWT(I1) has become R2 .le. 0.'
                        call me%xerrwd(msg,50,202,0,1,i,0,2,me%dls1%tn,ewti)
                        Istate = -6
                        call error_return()
                        return
                    else
                        Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                    endif
                enddo
            endif
        endif
        first_step = .false.
        tolsf = me%dls1%uround*dmnorm(me%dls1%n,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
        if ( tolsf<=1.0_wp ) then
            if ( (me%dls1%tn+me%dls1%h)==me%dls1%tn ) then
                me%dls1%nhnil = me%dls1%nhnil + 1
                if ( me%dls1%nhnil<=me%dls1%mxhnil ) then
                    msg = 'DLSODAR-  Warning..Internal T(=R1) and H(=R2) are '
                    call me%xerrwd(msg,50,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '      such that in the machine, T + H = T on the next step  '
                    call me%xerrwd(msg,60,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '     (H = step size). Solver will continue anyway.'
                    call me%xerrwd(msg,50,101,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                    if ( me%dls1%nhnil>=me%dls1%mxhnil ) then
                        msg = 'DLSODAR-  Above warning has been issued I1 times. '
                        call me%xerrwd(msg,50,102,0,0,0,0,0,0.0_wp,0.0_wp)
                        msg = '     It will not be issued again for this problem.'
                        call me%xerrwd(msg,50,102,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                    endif
                endif
            endif
            ! -----------------------------------------------------------------------
            !    CALL DSTODA(NEQ,Y,YH,NYH,YH,EWT,SAVF,ACOR,WM,IWM,f,JAC,DPRJA,DSOLSY)
            ! -----------------------------------------------------------------------
            call dstoda(me,Neq,Y,Rwork(me%dls1%lyh),me%dls1%nyh,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt), &
                      & Rwork(me%dls1%lsavf),Rwork(me%dls1%lacor),Rwork(me%dls1%lwm), &
                      & Iwork(me%dls1%liwm),dprja,dsolsy)
            kgo = 1 - me%dls1%kflag
            select case (kgo)
            case (2)
                !  KFLAG = -1.  Error test failed repeatedly or with ABS(H) = HMIN. -----
                msg = 'DLSODAR-  At T(=R1), step size H(=R2), the error  '
                call me%xerrwd(msg,50,204,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      test failed repeatedly or with ABS(H) = HMIN'
                call me%xerrwd(msg,50,204,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -4
                call compute_imxer()
                return
            case (3)
                !  KFLAG = -2.  Convergence failed repeatedly or with ABS(H) = HMIN. ----
                msg = 'DLSODAR-  At T (=R1) and step size H (=R2), the   '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      corrector convergence failed repeatedly     '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      or with ABS(H) = HMIN   '
                call me%xerrwd(msg,30,205,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -5
                call compute_imxer()
                return
            case default
                ! -----------------------------------------------------------------------
                !  Block F.
                !  The following block handles the case of a successful return from the
                !  core integrator (KFLAG = 0).
                !  If a method switch was just made, record TSW, reset MAXORD,
                !  set JSTART to -1 to signal DSTODA to complete the switch,
                !  and do extra printing of data if IXPR = 1.
                !  Then call DRCHEK to check for a root within the dlsr%last step.
                !  Then, if no root was found, check for stop conditions.
                ! -----------------------------------------------------------------------
                me%dls1%init = 1
                if ( me%dls1%meth/=me%dlsa%mused ) then
                    me%dlsa%tsw = me%dls1%tn
                    me%dls1%maxord = me%dlsa%mxordn
                    if ( me%dls1%meth==2 ) me%dls1%maxord = me%dlsa%mxords
                    if ( me%dls1%meth==2 ) Rwork(me%dls1%lwm) = sqrt(me%dls1%uround)
                    me%dlsa%insufr = min(me%dlsa%insufr,1)
                    me%dlsa%insufi = min(me%dlsa%insufi,1)
                    me%dls1%jstart = -1
                    if ( me%dlsa%ixpr/=0 ) then
                        if ( me%dls1%meth==2 ) then
                            msg = 'DLSODAR- A switch to the BDF (stiff) method has occurred    '
                            call me%xerrwd(msg,60,105,0,0,0,0,0,0.0_wp,0.0_wp)
                        endif
                        if ( me%dls1%meth==1 ) then
                            msg = 'DLSODAR- A switch to the Adams (nonstiff) method occurred   '
                            call me%xerrwd(msg,60,106,0,0,0,0,0,0.0_wp,0.0_wp)
                        endif
                        msg = '     at T = R1,  tentative step size H = R2,  step NST = I1 '
                        call me%xerrwd(msg,60,107,0,1,me%dls1%nst,0,2,me%dls1%tn,me%dls1%h)
                    endif
                endif
                !
                if ( me%dlsr%ngc/=0 ) then
                    call drchek(me,3,Neq,Y,Rwork(me%dls1%lyh),me%dls1%nyh,Rwork(me%dlsr%lg0),Rwork(me%dlsr%lg1), &
                                Rwork(me%dlsr%lgx),Jroot,irt)
                    if ( irt==1 ) then
                        me%dlsr%irfnd = 1
                        Istate = 3
                        T = me%dlsr%t0
                        call return_outputs()
                        return
                    endif
                endif
                !
                select case (Itask)
                case (2)
                case (3)
                    !  ITASK = 3.  Jump to exit if TOUT was reached. ------------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                case (4)
                    !  ITASK = 4.  See if TOUT or TCRIT was reached.  Adjust H if necessary.
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) then
                        hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                        ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                        if ( .not.(ihit) ) then
                            tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                            if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                                me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                                if ( me%dls1%jstart>=0 ) me%dls1%jstart = -2
                            endif
                            cycle STEP
                        endif
                    else
                        call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                        T = Tout
                        Istate = 2
                        call return_outputs()
                        return
                    endif
                case (5)
                    !  ITASK = 5.  See if TCRIT was reached and jump to exit. ---------------
                    hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                    ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                case default
                    !  ITASK = 1.  If TOUT has been reached, interpolate. -------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    T = Tout
                    Istate = 2
                    call return_outputs()
                    return
                endselect
            endselect
        else
            tolsf = tolsf*2.0_wp
            if ( me%dls1%nst==0 ) then
                msg = 'DLSODAR-  At start of problem, too much accuracy  '
                call me%xerrwd(msg,50,26,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      requested for precision of machine..  See TOLSF (=R1) '
                call me%xerrwd(msg,60,26,0,0,0,0,1,tolsf,0.0_wp)
                Rwork(14) = tolsf
                call illegal_input()
                return
            else
                !  Too much accuracy requested for machine precision. -------------------
                msg = 'DLSODAR-  At T (=R1), too much accuracy requested '
                call me%xerrwd(msg,50,203,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      for precision of machine..  See TOLSF (=R2) '
                call me%xerrwd(msg,50,203,0,0,0,0,2,me%dls1%tn,tolsf)
                Rwork(14) = tolsf
                Istate = -2
                call error_return()
                return
            endif
        endif
        ! -----------------------------------------------------------------------
        !  Block G.
        !  The following block handles all successful returns from DLSODAR.
        !  If ITASK .ne. 1, Y is loaded from YH and T is set accordingly.
        !  ISTATE is set to 2, and the optional outputs are loaded into the
        !  work arrays before returning.
        ! -----------------------------------------------------------------------
        call return_at_tn()
        return
    enddo STEP

contains

    subroutine return_at_tn()   ! (label 300)
        integer :: i
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        T = me%dls1%tn
        if ( Itask==4 .or. Itask==5 ) then
            if ( ihit ) T = tcrit
        endif
        Istate = 2
        call return_outputs()
    end subroutine return_at_tn

    subroutine return_outputs()   ! (label 400)
        Rwork(11) = me%dls1%hu
        Rwork(12) = me%dls1%h
        Rwork(13) = me%dls1%tn
        Rwork(15) = me%dlsa%tsw
        Iwork(11) = me%dls1%nst
        Iwork(12) = me%dls1%nfe
        Iwork(13) = me%dls1%nje
        Iwork(14) = me%dls1%nqu
        Iwork(15) = me%dls1%nq
        Iwork(19) = me%dlsa%mused
        Iwork(20) = me%dls1%meth
        Iwork(10) = me%dlsr%nge
        me%dlsr%tlast = T
    end subroutine return_outputs

    subroutine rwork_too_small()   ! (label 500)
        msg = 'DLSODAR- At current T(=R1), RWORK length too small'
        call me%xerrwd(msg,50,206,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '      to proceed.  The integration was otherwise successful.'
        call me%xerrwd(msg,60,206,0,0,0,0,1,me%dls1%tn,0.0_wp)
        Istate = -7
        call error_return()
    end subroutine rwork_too_small

    subroutine iwork_too_small()   ! (label 600)
        msg = 'DLSODAR- At current T(=R1), IWORK length too small'
        call me%xerrwd(msg,50,207,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '      to proceed.  The integration was otherwise successful.'
        call me%xerrwd(msg,60,207,0,0,0,0,1,me%dls1%tn,0.0_wp)
        Istate = -7
        call error_return()
    end subroutine iwork_too_small

    subroutine compute_imxer()   ! (label 700)
        integer :: i
        big = 0.0_wp
        imxer = 1
        do i = 1, me%dls1%n
            size = abs(Rwork(i+me%dls1%lacor-1)*Rwork(i+me%dls1%lewt-1))
            if ( big<size ) then
                big = size
                imxer = i
            endif
        enddo
        Iwork(16) = imxer
        !  Set Y vector, T, and optional outputs. -------------------------------
        call error_return()
    end subroutine compute_imxer

    subroutine error_return()   ! (label 800)
        integer :: i
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        T = me%dls1%tn
        Rwork(11) = me%dls1%hu
        Rwork(12) = me%dls1%h
        Rwork(13) = me%dls1%tn
        Rwork(15) = me%dlsa%tsw
        Iwork(11) = me%dls1%nst
        Iwork(12) = me%dls1%nfe
        Iwork(13) = me%dls1%nje
        Iwork(14) = me%dls1%nqu
        Iwork(15) = me%dls1%nq
        Iwork(19) = me%dlsa%mused
        Iwork(20) = me%dls1%meth
        Iwork(10) = me%dlsr%nge
        me%dlsr%tlast = T
    end subroutine error_return

    subroutine tcrit_behind_tcur()   ! (label 900)
        msg = 'DLSODAR-  ITASK = 4 or 5 and TCRIT (=R1) behind TCUR (=R2)  '
        call me%xerrwd(msg,60,24,0,0,0,0,2,tcrit,me%dls1%tn)
        call illegal_input()
    end subroutine tcrit_behind_tcur

    subroutine tcrit_behind_tout()   ! (label 1000)
        msg = 'DLSODAR-  ITASK = 4 or 5 and TCRIT (=R1) behind TOUT (=R2)  '
        call me%xerrwd(msg,60,25,0,0,0,0,2,tcrit,Tout)
        call illegal_input()
    end subroutine tcrit_behind_tout

    subroutine trouble_in_dintdy()   ! (label 1100)
        msg = 'DLSODAR-  Trouble in DINTDY. ITASK = I1, TOUT = R1'
        call me%xerrwd(msg,50,27,0,1,Itask,0,1,Tout,0.0_wp)
        !
        call illegal_input()
    end subroutine trouble_in_dintdy

    subroutine illegal_input()   ! (label 1200)
        Istate = -3
    end subroutine illegal_input

end subroutine dlsodar

!----------------------------------------------------------------------------------------------------------------------------------!
!==================================================================================================================================!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!==================================================================================================================================!
!>
!!### Synopsis
!!
!! DLSODES solves the initial value problem for stiff or nonstiff
!! systems of first order ODEs,
!!```text
!!     dy/dt = f(t,y),  or, in component form,
!!     dy(i)/dt = f(i) = f(i,t,y(1),y(2),...,y(NEQ)) (i = 1,...,NEQ).
!!```
!! DLSODES is a variant of the DLSODE package, and is intended for
!! problems in which the Jacobian matrix df/dy has an arbitrary
!! sparse structure (when the problem is stiff).
!!
!!-----------------------------------------------------------------------
!! Summary of Usage.
!!
!! Communication between the user and the DLSODES package, for normal
!! situations, is summarized here.  This summary describes only a subset
!! of the full set of options available.  See the full description for
!! details, including optional communication, nonstandard options,
!! and instructions for special situations.  See also the example
!! problem (with program and output) following this summary.
!!
!! A. First provide a subroutine of the form:
!!```fortran
!!               SUBROUTINE F (NEQ, T, Y, YDOT)
!!               DOUBLE PRECISION T, Y(*), YDOT(*)
!!```
!! which supplies the vector function f by loading YDOT(i) with f(i).
!!
!! B. Next determine (or guess) whether or not the problem is stiff.
!! Stiffness occurs when the Jacobian matrix df/dy has an eigenvalue
!! whose real part is negative and large in magnitude, compared to the
!! reciprocal of the t span of interest.  If the problem is nonstiff,
!! use a method flag MF = 10.  If it is stiff, there are two standard
!! choices for the method flag, MF = 121 and MF = 222.  In both cases,
!! DLSODES requires the Jacobian matrix in some form, and it treats this
!! matrix in general sparse form, with sparsity structure determined
!! internally.  (For options where the user supplies the sparsity
!! structure, see the full description of MF below.)
!!
!! C. If the problem is stiff, you are encouraged to supply the Jacobian
!! directly (MF = 121), but if this is not feasible, DLSODES will
!! compute it internally by difference quotients (MF = 222).
!! If you are supplying the Jacobian, provide a subroutine of the form:
!!```fortran
!!      SUBROUTINE JAC (NEQ, T, Y, J, IAN, JAN, PDJ)
!!      DOUBLE PRECISION T, Y(*), IAN(*), JAN(*), PDJ(*)
!!```
!! Here NEQ, T, Y, and J are input arguments, and the JAC routine is to
!! load the array PDJ (of length NEQ) with the J-th column of df/dy.
!! I.e., load PDJ(i) with df(i)/dy(J) for all relevant values of i.
!! The arguments IAN and JAN should be ignored for normal situations.
!! DLSODES will call the JAC routine with J = 1,2,...,NEQ.
!! Only nonzero elements need be loaded.  Usually, a crude approximation
!! to df/dy, possibly with fewer nonzero elements, will suffice.
!!
!! D. Write a main program which calls Subroutine DLSODES once for
!! each point at which answers are desired.  This should also provide
!! for possible use of logical unit 6 for output of error messages by
!! DLSODES.  On the first call to DLSODES, supply arguments as follows:
!!
!! F
!!
!! : name of subroutine for right-hand side vector f.
!! This name must be declared External in calling program.
!!
!! NEQ
!!
!! : number of first order ODEs.
!!
!! Y
!!
!! : array of initial values, of length NEQ.
!!
!! T
!!
!! : the initial value of the independent variable t.
!!
!! TOUT
!!
!! : first point where output is desired (.ne. T).
!!
!! ITOL
!!
!! : 1 or 2 according as ATOL (below) is a scalar or array.
!!
!! RTOL
!!
!! : relative tolerance parameter (scalar).
!!
!! ATOL
!!
!! : absolute tolerance parameter (scalar or array).
!! The estimated local error in Y(i) will be controlled so as
!! to be roughly less (in magnitude) than
!!```text
!!       EWT(i) = RTOL*ABS(Y(i)) + ATOL     if ITOL = 1, or
!!       EWT(i) = RTOL*ABS(Y(i)) + ATOL(i)  if ITOL = 2.
!!```
!! Thus the local error test passes if, in each component,
!! either the absolute error is less than ATOL (or ATOL(i)),
!! or the relative error is less than RTOL.
!! Use RTOL = 0.0 for pure absolute error control, and
!! use ATOL = 0.0 (or ATOL(i) = 0.0) for pure relative error
!! control.  Caution: actual (global) errors may exceed these
!! local tolerances, so choose them conservatively.
!!
!! ITASK
!!
!! : 1 for normal computation of output values of Y at t = TOUT.
!!
!! ISTATE
!!
!! : integer flag (input and output).  Set ISTATE = 1.
!!
!! IOPT
!!
!! : 0 to indicate no optional inputs used.
!!
!! RWORK
!!
!! : real work array of length at least:
!!```text
!!     20 + 16*NEQ            for MF = 10,
!!     20 + (2 + 1./LENRAT)*NNZ + (11 + 9./LENRAT)*NEQ
!!                            for MF = 121 or 222,
!!```
!!  where:
!!
!!   argument | description
!!   -------- | ----------------------------------------------------
!!    NNZ     | the number of nonzero elements in the sparse
!!            | Jacobian (if this is unknown, use an estimate), and
!!    LENRAT  | the real to integer wordlength ratio (usually 1 in
!!            | single precision and 2 in double precision).
!!            |
!!
!!  In any case, the required size of RWORK cannot generally
!!  be predicted in advance if MF = 121 or 222, and the value
!!  above is a rough estimate of a crude lower bound.  Some
!!  experimentation with this size may be necessary.
!!  (When known, the correct required length is an optional
!!  output, available in IWORK(17).)
!!
!! LRW
!!
!! : declared length of RWORK (in user dimension).
!!
!! IWORK
!!
!! : integer work array of length at least 30.
!!
!! LIW
!!
!! : declared length of IWORK (in user dimension).
!!
!! JAC
!!
!! : name of subroutine for Jacobian matrix (MF = 121).
!! If used, this name must be declared External in calling
!! program.  If not used, pass a dummy name.
!!
!! MF
!!
!! : method flag.  Standard values are:
!!
!!       value  | description
!!       ------ | -------------------------------------------------------
!!          10  | for nonstiff (Adams) method, no Jacobian used
!!          121 | for stiff (BDF) method, user-supplied sparse Jacobian
!!          222 | for stiff method, internally generated sparse Jacobian
!!
!! Note that the main program must declare arrays Y, RWORK, IWORK,
!! and possibly ATOL.
!!
!! E. The output from the first call (or any call) is:
!!
!! Y
!!
!! : array of computed values of y(t) vector.
!!
!! T
!!
!! : corresponding value of independent variable (normally TOUT).
!!
!! ISTATE
!!
!! : the meaning of ISTATE values are as follows:
!!
!!   value  | description
!!   ------ | -------------------------------------------------------
!!        2 | if DLSODES was successful, negative otherwise.
!!       -1 | means excess work done on this call (perhaps wrong MF).
!!       -2 | means excess accuracy requested (tolerances too small).
!!       -3 | means illegal input detected (see printed message).
!!       -4 | means repeated error test failures (check all inputs).
!!       -5 | means repeated convergence failures (perhaps bad Jacobian
!!          | supplied or wrong choice of MF or tolerances).
!!       -6 | means error weight became zero during problem. (Solution
!!          | component i vanished, and ATOL or ATOL(i) = 0.)
!!       -7 | means a fatal error return flag came from sparse solver
!!          | CDRV by way of DPRJS or DSOLSS.  Should never happen.
!!
!! A return with ISTATE = -1, -4, or -5 may result from using
!! an inappropriate sparsity structure, one that is quite
!! different from the initial structure.  Consider calling
!! DLSODES again with ISTATE = 3 to force the structure to be
!! reevaluated.  See the full description of ISTATE below.
!!
!! F. To continue the integration after a successful return, simply
!! reset TOUT and call DLSODES again.  No other parameters need be reset.
!!
!!-----------------------------------------------------------------------
!! Example Problem.
!!
!! The following is a simple example problem, with the coding
!! needed for its solution by DLSODES.  The problem is from chemical
!! kinetics, and consists of the following 12 rate equations:
!!```text
!!    dy1/dt  = -rk1*y1
!!    dy2/dt  = rk1*y1 + rk11*rk14*y4 + rk19*rk14*y5
!!                - rk3*y2*y3 - rk15*y2*y12 - rk2*y2
!!    dy3/dt  = rk2*y2 - rk5*y3 - rk3*y2*y3 - rk7*y10*y3
!!                + rk11*rk14*y4 + rk12*rk14*y6
!!    dy4/dt  = rk3*y2*y3 - rk11*rk14*y4 - rk4*y4
!!    dy5/dt  = rk15*y2*y12 - rk19*rk14*y5 - rk16*y5
!!    dy6/dt  = rk7*y10*y3 - rk12*rk14*y6 - rk8*y6
!!    dy7/dt  = rk17*y10*y12 - rk20*rk14*y7 - rk18*y7
!!    dy8/dt  = rk9*y10 - rk13*rk14*y8 - rk10*y8
!!    dy9/dt  = rk4*y4 + rk16*y5 + rk8*y6 + rk18*y7
!!    dy10/dt = rk5*y3 + rk12*rk14*y6 + rk20*rk14*y7
!!                + rk13*rk14*y8 - rk7*y10*y3 - rk17*y10*y12
!!                - rk6*y10 - rk9*y10
!!    dy11/dt = rk10*y8
!!    dy12/dt = rk6*y10 + rk19*rk14*y5 + rk20*rk14*y7
!!                - rk15*y2*y12 - rk17*y10*y12
!!
!! with rk1 = rk5 = 0.1,  rk4 = rk8 = rk16 = rk18 = 2.5,
!!      rk10 = 5.0,  rk2 = rk6 = 10.0,  rk14 = 30.0,
!!      rk3 = rk7 = rk9 = rk11 = rk12 = rk13 = rk19 = rk20 = 50.0,
!!      rk15 = rk17 = 100.0.
!!```
!!
!! The t interval is from 0 to 1000, and the initial conditions
!! are y1 = 1, y2 = y3 = ... = y12 = 0.  The problem is stiff.
!!
!! The following coding solves this problem with DLSODES, using MF = 121
!! and printing results at t = .1, 1., 10., 100., 1000.  It uses
!! ITOL = 1 and mixed relative/absolute tolerance controls.
!! During the run and at the end, statistical quantities of interest
!! are printed (see optional outputs in the full description below).
!!
!!```fortran
!!program dlsodes_ex
!!use m_odepack
!!implicit none
!!external fex
!!external jex
!!
!!integer,parameter  ::  dp=kind(0.0d0)
!!real(kind=dp)      ::  atol,rtol,t,tout
!!integer            ::  i,iopt,iout,istate,itask,itol,leniw,lenrw,  &
!!                       & mf,neq,nfe,nje,nlu,nnz,nnzlu,nst
!!integer,dimension(30)         ::  iwork
!!integer,save                  ::  liw,lrw
!!real(kind=dp),dimension(500)  ::  rwork
!!real(kind=dp),dimension(12)   ::  y
!!
!!data lrw/500/,liw/30/
!!
!!   neq = 12
!!   do i = 1,neq
!!      y(i) = 0.0D0
!!   enddo
!!   y(1) = 1.0D0
!!   t = 0.0D0
!!   tout = 0.1D0
!!   itol = 1
!!   rtol = 1.0D-4
!!   atol = 1.0D-6
!!   itask = 1
!!   istate = 1
!!   iopt = 0
!!   mf = 121
!!   do iout = 1,5
!!      call dlsodes(fex,[neq],y,t,tout,itol,[rtol],[atol],itask,istate,iopt,&
!!                 & rwork,lrw,iwork,liw,jex,mf)
!!      write (6,99010) t,iwork(11),rwork(11),(y(i),i=1,neq)
!!   99010 format (//' At t =',d11.3,4x,' No. steps =',i5,4x,' Last step =', &
!!               & d11.3/'  Y array =  ',4D14.5/13x,4D14.5/13x,4D14.5)
!!      if ( istate<0 ) then
!!         write (6,99020) istate
!!   99020 format (///' Error halt.. ISTATE =',i3)
!!         stop 1
!!      else
!!         tout = tout*10.0D0
!!      endif
!!   enddo
!!   lenrw = iwork(17)
!!   leniw = iwork(18)
!!   nst = iwork(11)
!!   nfe = iwork(12)
!!   nje = iwork(13)
!!   nlu = iwork(21)
!!   nnz = iwork(19)
!!   nnzlu = iwork(25) + iwork(26) + neq
!!   write (6,99030) lenrw,leniw,nst,nfe,nje,nlu,nnz,nnzlu
!!   99030 format (//' Required RWORK size =',i4,'   IWORK size =',          &
!!                &i4/' No. steps =',i4,'   No. f-s =',i4,'   No. J-s =',i4, &
!!                &'   No. LU-s =',i4/' No. of nonzeros in J =',i5,          &
!!                &'   No. of nonzeros in LU =',i5)
!!
!!end program dlsodes_ex
!!
!!subroutine fex(Neq,T,Y,Ydot)
!!implicit none
!!
!!integer,parameter :: dp=kind(0.0d0)
!!integer                                  ::  Neq
!!real(kind=dp)                            ::  T
!!real(kind=dp),intent(in),dimension(12)   ::  Y
!!real(kind=dp),intent(out),dimension(12)  ::  Ydot
!!
!!real(kind=dp),save :: rk1,rk10,rk11,rk12,rk13,rk14,rk15, &
!!                     & rk16,rk17,rk2,rk3,rk4,rk5,rk6,rk7 ,&
!!                     & rk8,rk9
!!real,save          :: rk18,rk19,rk20
!!
!!data rk1/0.1D0/,rk2/10.0D0/,rk3/50.0D0/,rk4/2.5D0/,rk5/0.1D0/,&
!!   & rk6/10.0D0/,rk7/50.0D0/,rk8/2.5D0/,rk9/50.0D0/,            &
!!   & rk10/5.0D0/,rk11/50.0D0/,rk12/50.0D0/,rk13/50.0D0/,        &
!!   & rk14/30.0D0/,rk15/100.0D0/,rk16/2.5D0/,rk17/100.0D0/,      &
!!   & rk18/2.5D0/,rk19/50.0D0/,rk20/50.0D0/
!!   Ydot(1) = -rk1*Y(1)
!!   Ydot(2) = rk1*Y(1) + rk11*rk14*Y(4) + rk19*rk14*Y(5) - rk3*Y(2)*Y(3)    &
!!           & - rk15*Y(2)*Y(12) - rk2*Y(2)
!!   Ydot(3) = rk2*Y(2) - rk5*Y(3) - rk3*Y(2)*Y(3) - rk7*Y(10)*Y(3)          &
!!           & + rk11*rk14*Y(4) + rk12*rk14*Y(6)
!!   Ydot(4) = rk3*Y(2)*Y(3) - rk11*rk14*Y(4) - rk4*Y(4)
!!   Ydot(5) = rk15*Y(2)*Y(12) - rk19*rk14*Y(5) - rk16*Y(5)
!!   Ydot(6) = rk7*Y(10)*Y(3) - rk12*rk14*Y(6) - rk8*Y(6)
!!   Ydot(7) = rk17*Y(10)*Y(12) - rk20*rk14*Y(7) - rk18*Y(7)
!!   Ydot(8) = rk9*Y(10) - rk13*rk14*Y(8) - rk10*Y(8)
!!   Ydot(9) = rk4*Y(4) + rk16*Y(5) + rk8*Y(6) + rk18*Y(7)
!!   Ydot(10) = rk5*Y(3) + rk12*rk14*Y(6) + rk20*rk14*Y(7) + rk13*rk14*Y(8)  &
!!            & - rk7*Y(10)*Y(3) - rk17*Y(10)*Y(12) - rk6*Y(10) - rk9*Y(10)
!!   Ydot(11) = rk10*Y(8)
!!   Ydot(12) = rk6*Y(10) + rk19*rk14*Y(5) + rk20*rk14*Y(7) - rk15*Y(2)*Y(12)&
!!            & - rk17*Y(10)*Y(12)
!!end subroutine fex
!!
!!subroutine jex(Neq,T,Y,J,Ia,Ja,Pdj)
!!implicit none
!!!
!!integer,parameter                        ::  dp=kind(0.0d0)
!!integer                                  ::  Neq
!!real(kind=dp)                            ::  T
!!real(kind=dp),intent(in),dimension(12)   ::  Y
!!integer,intent(in)                       ::  J
!!integer,dimension(*)                     ::  Ia
!!integer,dimension(*)                     ::  Ja
!!real(kind=dp),intent(out),dimension(12)  ::  Pdj
!!!
!!real(kind=dp),save :: rk1,rk10,rk11,rk12,rk13,rk14,rk15, &
!!                     & rk16,rk17,rk2,rk3,rk4,rk5,rk6,rk7 ,&
!!                     & rk8,rk9
!!real,save :: rk18,rk19,rk20
!!!
!!data rk1/0.1D0/,rk2/10.0D0/,rk3/50.0D0/,rk4/2.5D0/,rk5/0.1D0/,&
!!   & rk6/10.0D0/,rk7/50.0D0/,rk8/2.5D0/,rk9/50.0D0/,            &
!!   & rk10/5.0D0/,rk11/50.0D0/,rk12/50.0D0/,rk13/50.0D0/,        &
!!   & rk14/30.0D0/,rk15/100.0D0/,rk16/2.5D0/,rk17/100.0D0/,      &
!!   & rk18/2.5D0/,rk19/50.0D0/,rk20/50.0D0/
!!   select case (J)
!!   case (2)
!!      Pdj(2) = -rk3*Y(3) - rk15*Y(12) - rk2
!!      Pdj(3) = rk2 - rk3*Y(3)
!!      Pdj(4) = rk3*Y(3)
!!      Pdj(5) = rk15*Y(12)
!!      Pdj(12) = -rk15*Y(12)
!!   case (3)
!!      Pdj(2) = -rk3*Y(2)
!!      Pdj(3) = -rk5 - rk3*Y(2) - rk7*Y(10)
!!      Pdj(4) = rk3*Y(2)
!!      Pdj(6) = rk7*Y(10)
!!      Pdj(10) = rk5 - rk7*Y(10)
!!   case (4)
!!      Pdj(2) = rk11*rk14
!!      Pdj(3) = rk11*rk14
!!      Pdj(4) = -rk11*rk14 - rk4
!!      Pdj(9) = rk4
!!   case (5)
!!      Pdj(2) = rk19*rk14
!!      Pdj(5) = -rk19*rk14 - rk16
!!      Pdj(9) = rk16
!!      Pdj(12) = rk19*rk14
!!   case (6)
!!      Pdj(3) = rk12*rk14
!!      Pdj(6) = -rk12*rk14 - rk8
!!      Pdj(9) = rk8
!!      Pdj(10) = rk12*rk14
!!   case (7)
!!      Pdj(7) = -rk20*rk14 - rk18
!!      Pdj(9) = rk18
!!      Pdj(10) = rk20*rk14
!!      Pdj(12) = rk20*rk14
!!   case (8)
!!      Pdj(8) = -rk13*rk14 - rk10
!!      Pdj(10) = rk13*rk14
!!      Pdj(11) = rk10
!!   case (9)
!!   case (10)
!!      Pdj(3) = -rk7*Y(3)
!!      Pdj(6) = rk7*Y(3)
!!      Pdj(7) = rk17*Y(12)
!!      Pdj(8) = rk9
!!      Pdj(10) = -rk7*Y(3) - rk17*Y(12) - rk6 - rk9
!!      Pdj(12) = rk6 - rk17*Y(12)
!!   case (11)
!!   case (12)
!!      Pdj(2) = -rk15*Y(2)
!!      Pdj(5) = rk15*Y(2)
!!      Pdj(7) = rk17*Y(10)
!!      Pdj(10) = -rk17*Y(10)
!!      Pdj(12) = -rk15*Y(2) - rk17*Y(10)
!!   case default
!!      Pdj(1) = -rk1
!!      Pdj(2) = rk1
!!   endselect
!!
!!end subroutine jex
!!```
!!
!! The output of this program (on a Cray-1 in single precision)
!! is as follows:
!!```text
!! At t =  1.000e-01     No. steps =   12     Last step =  1.515e-02
!!  Y array =     9.90050e-01   6.28228e-03   3.65313e-03   7.51934e-07
!!                1.12167e-09   1.18458e-09   1.77291e-12   3.26476e-07
!!                5.46720e-08   9.99500e-06   4.48483e-08   2.76398e-06
!!
!!
!! At t =  1.000e+00     No. steps =   33     Last step =  7.880e-02
!!  Y array =     9.04837e-01   9.13105e-03   8.20622e-02   2.49177e-05
!!                1.85055e-06   1.96797e-06   1.46157e-07   2.39557e-05
!!                3.26306e-05   7.21621e-04   5.06433e-05   3.05010e-03
!!
!!
!! At t =  1.000e+01     No. steps =   48     Last step =  1.239e+00
!!  Y array =     3.67876e-01   3.68958e-03   3.65133e-01   4.48325e-05
!!                6.10798e-05   4.33148e-05   5.90211e-05   1.18449e-04
!!                3.15235e-03   3.56531e-03   4.15520e-03   2.48741e-01
!!
!!
!! At t =  1.000e+02     No. steps =   91     Last step =  3.764e+00
!!  Y array =     4.44981e-05   4.42666e-07   4.47273e-04  -3.53257e-11
!!                2.81577e-08  -9.67741e-11   2.77615e-07   1.45322e-07
!!                1.56230e-02   4.37394e-06   1.60104e-02   9.52246e-01
!!
!!
!! At t =  1.000e+03     No. steps =  111     Last step =  4.156e+02
!!  Y array =    -2.65492e-13   2.60539e-14  -8.59563e-12   6.29355e-14
!!               -1.78066e-13   5.71471e-13  -1.47561e-12   4.58078e-15
!!                1.56314e-02   1.37878e-13   1.60184e-02   9.52719e-01
!!
!!
!! Required RWORK size = 442   IWORK size =  30
!! No. steps = 111   No. f-s = 142   No. J-s =   2   No. LU-s =  20
!! No. of nonzeros in J =   44   No. of nonzeros in LU =   50
!!```
!!-----------------------------------------------------------------------
!!### Full Description of User Interface to DLSODES.
!!
!! The user interface to DLSODES consists of the following parts.
!!
!! 1.   The call sequence to Subroutine DLSODES, which is a driver
!!      routine for the solver.  This includes descriptions of both
!!      the call sequence arguments and of user-supplied routines.
!!      Following these descriptions is a description of
!!      optional inputs available through the call sequence, and then
!!      a description of optional outputs (in the work arrays).
!!
!! 2.   Descriptions of other routines in the DLSODES package that may be
!!      (optionally) called by the user.  These provide the ability to
!!      alter error message handling, save and restore the internal
!!      Common, and obtain specified derivatives of the solution y(t).
!!
!! 3.   Descriptions of Common blocks to be declared in overlay
!!      or similar environments, or to be saved when doing an interrupt
!!      of the problem and continued solution later.
!!
!! 4.   Description of two routines in the DLSODES package, either of
!!      which the user may replace with his/her own version, if desired.
!!      These relate to the measurement of errors.
!!
!!-----------------------------------------------------------------------
!!#### Part 1.  Call Sequence.
!!
!! The call sequence parameters used for input only are
!!      F, NEQ, TOUT, ITOL, RTOL, ATOL, ITASK, IOPT, LRW, LIW, JAC, MF,
!! and those used for both input and output are
!!      Y, T, ISTATE.
!!
!! The work arrays RWORK and IWORK are also used for conditional and
!! optional inputs and optional outputs.  (The term output here refers
!! to the return from Subroutine DLSODES to the user's calling program.)
!!
!! The legality of input parameters will be thoroughly checked on the
!! initial call for the problem, but not checked thereafter unless a
!! change in input parameters is flagged by ISTATE = 3 on input.
!!
!! The descriptions of the call arguments are as follows.
!!
!! F
!!
!! : the name of the user-supplied subroutine defining the
!! ODE system.  The system must be put in the first-order
!! form dy/dt = f(t,y), where f is a vector-valued function
!! of the scalar t and the vector y.  Subroutine F is to
!! compute the function f.  It is to have the form
!!```fortran
!!        SUBROUTINE F (NEQ, T, Y, YDOT)
!!        DOUBLE PRECISION T, Y(*), YDOT(*)
!!```
!! where NEQ, T, and Y are input, and the array YDOT = f(t,y)
!! is output.  Y and YDOT are arrays of length NEQ.
!! Subroutine F should not alter y(1),...,y(NEQ).
!! F must be declared External in the calling program.
!!
!! Subroutine F may access user-defined quantities in
!! NEQ(2),... and/or in Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in F) and/or Y has length exceeding NEQ(1).
!! See the descriptions of NEQ and Y below.
!!
!! If quantities computed in the F routine are needed
!! externally to DLSODES, an extra call to F should be made
!! for this purpose, for consistent and accurate results.
!! If only the derivative dy/dt is needed, use DINTDY instead.
!!
!! NEQ
!!
!! : the size of the ODE system (number of first order
!! ordinary differential equations).  Used only for input.
!! NEQ may be decreased, but not increased, during the problem.
!! If NEQ is decreased (with ISTATE = 3 on input), the
!! remaining components of Y should be left undisturbed, if
!! these are to be accessed in F and/or JAC.
!!
!! Normally, NEQ is a scalar, and it is generally referred to
!! as a scalar in this user interface description.  However,
!! NEQ may be an array, with NEQ(1) set to the system size.
!! (The DLSODES package accesses only NEQ(1).)  In either case,
!! this parameter is passed as the NEQ argument in all calls
!! to F and JAC.  Hence, if it is an array, locations
!! NEQ(2),... may be used to store other integer data and pass
!! it to F and/or JAC.  Subroutines F and/or JAC must include
!! NEQ in a Dimension statement in that case.
!!
!! Y
!!
!! : a real array for the vector of dependent variables, of
!! length NEQ or more.  Used for both input and output on the
!! first call (ISTATE = 1), and only for output on other calls.
!! on the first call, Y must contain the vector of initial
!! values.  On output, Y contains the computed solution vector,
!! evaluated at T.  If desired, the Y array may be used
!! for other purposes between calls to the solver.
!!
!! This array is passed as the Y argument in all calls to
!! F and JAC.  Hence its length may exceed NEQ, and locations
!! Y(NEQ+1),... may be used to store other real data and
!! pass it to F and/or JAC.  (The DLSODES package accesses only
!! Y(1),...,Y(NEQ).)
!!
!! T
!!
!! : the independent variable.  On input, T is used only on the
!! first call, as the initial point of the integration.
!! on output, after each call, T is the value at which a
!! computed solution Y is evaluated (usually the same as TOUT).
!! On an error return, T is the farthest point reached.
!!
!! TOUT
!!
!! : the next value of t at which a computed solution is desired.
!! Used only for input.
!!
!! When starting the problem (ISTATE = 1), TOUT may be equal
!! to T for one call, then should .ne. T for the next call.
!! For the initial T, an input value of TOUT .ne. T is used
!! in order to determine the direction of the integration
!! (i.e. the algebraic sign of the step sizes) and the rough
!! scale of the problem.  Integration in either direction
!! (forward or backward in t) is permitted.
!!
!! If ITASK = 2 or 5 (one-step modes), TOUT is ignored after
!! the first call (i.e. the first call with TOUT .ne. T).
!! Otherwise, TOUT is required on every call.
!!
!! If ITASK = 1, 3, or 4, the values of TOUT need not be
!! monotone, but a value of TOUT which backs up is limited
!! to the current internal T interval, whose endpoints are
!! TCUR - HU and TCUR (see optional outputs, below, for
!! TCUR and HU).
!!
!! ITOL
!!
!! : an indicator for the type of error control.  See
!! description below under ATOL.  Used only for input.
!!
!! RTOL
!!
!! : a relative error tolerance parameter, either a scalar or
!! an array of length NEQ.  See description below under ATOL.
!! Input only.
!!
!! ATOL
!!
!! : an absolute error tolerance parameter, either a scalar or
!! an array of length NEQ.  Input only.
!!
!! The input parameters ITOL, RTOL, and ATOL determine
!! the error control performed by the solver.  The solver will
!! control the vector E = (E(i)) of estimated local errors
!! in y, according to an inequality of the form
!!```text
!!                      RMS-norm of ( E(i)/EWT(i) )   .le.   1,
!!          where       EWT(i) = RTOL(i)*ABS(Y(i)) + ATOL(i),
!!```
!! and the RMS-norm (root-mean-square norm) here is
!! RMS-norm(v) = SQRT(sum v(i)\*\*2 / NEQ).  Here EWT = (EWT(i))
!! is a vector of weights which must always be positive, and
!! the values of RTOL and ATOL should all be non-negative.
!! The following table gives the types (scalar/array) of
!! RTOL and ATOL, and the corresponding form of EWT(i).
!!
!!  ITOL |  RTOL  |    ATOL   |      EWT(i)
!!  ---- |------- |---------- |------------------------------
!!   1   | scalar |   scalar  |  RTOL\*ABS(Y(i)) + ATOL
!!   2   | scalar |   array   |  RTOL\*ABS(Y(i)) + ATOL(i)
!!   3   | array  |   scalar  |  RTOL(i)\*ABS(Y(i)) + ATOL
!!   4   | array  |   array   |  RTOL(i)\*ABS(Y(i)) + ATOL(i)
!!
!! When either of these parameters is a scalar, it need not
!! be dimensioned in the user's calling program.
!!
!! If none of the above choices (with ITOL, RTOL, and ATOL
!! fixed throughout the problem) is suitable, more general
!! error controls can be obtained by substituting
!! user-supplied routines for the setting of EWT and/or for
!! the norm calculation.  See Part 4 below.
!!
!! If global errors are to be estimated by making a repeated
!! run on the same problem with smaller tolerances, then all
!! components of RTOL and ATOL (i.e. of EWT) should be scaled
!! down uniformly.
!!
!! ITASK
!!
!! : an index specifying the task to be performed.
!! Input only.  ITASK has the following values and meanings.
!!
!!  value | description
!!  ----- | -------------------------------------------------------
!!     1  | means normal computation of output values of y(t) at
!!        | t = TOUT (by overshooting and interpolating).
!!     2  | means take one step only and return.
!!     3  | means stop at the first internal mesh point at or
!!        | beyond t = TOUT and return.
!!     4  | means normal computation of output values of y(t) at
!!        | t = TOUT but without overshooting t = TCRIT.
!!        | TCRIT must be input as RWORK(1).  TCRIT may be equal to
!!        | or beyond TOUT, but not behind it in the direction of
!!        | integration.  This option is useful if the problem
!!        | has a singularity at or beyond t = TCRIT.
!!     5  | means take one step, without passing TCRIT, and return.
!!        | TCRIT must be input as RWORK(1).
!!
!! Note:  If ITASK = 4 or 5 and the solver reaches TCRIT
!! (within roundoff), it will return T = TCRIT (exactly) to
!! indicate this (unless ITASK = 4 and TOUT comes before TCRIT,
!! in which case answers at t = TOUT are returned first).
!!
!! ISTATE
!!
!! : an index used for input and output to specify the
!! the state of the calculation.
!!
!! On input, the values of ISTATE are as follows.
!!
!!  value | description
!!  ----- | -------------------------------------------------------
!!      1 | means this is the first call for the problem
!!        | (initializations will be done).  See note below.
!!      2 | means this is not the first call, and the calculation
!!        | is to continue normally, with no change in any input
!!        | parameters except possibly TOUT and ITASK.
!!        | (If ITOL, RTOL, and/or ATOL are changed between calls
!!        | with ISTATE = 2, the new values will be used but not
!!        | tested for legality.)
!!      3 | means this is not the first call, and the
!!        | calculation is to continue normally, but with
!!        | a change in input parameters other than
!!        | TOUT and ITASK.  Changes are allowed in
!!        | NEQ, ITOL, RTOL, ATOL, IOPT, LRW, LIW, MF,
!!        | the conditional inputs IA and JA,
!!        | and any of the optional inputs except H0.
!!        | In particular, if MITER = 1 or 2, a call with ISTATE = 3
!!        | will cause the sparsity structure of the problem to be
!!        | recomputed (or reread from IA and JA if MOSS = 0).
!!
!! Note:  a preliminary call with TOUT = T is not counted
!! as a first call here, as no initialization or checking of
!! input is done.  (Such a call is sometimes useful for the
!! purpose of outputting the initial conditions.)
!! Thus the first call for which TOUT .ne. T requires
!! ISTATE = 1 on input.
!!
!! On output, ISTATE has the following values and meanings.
!!
!!  value | description
!!  ----- | -------------------------------------------------------
!!      1 | means nothing was done; TOUT = T and ISTATE = 1 on input.
!!      2 | means the integration was performed successfully.
!!     -1 | means an excessive amount of work (more than MXSTEP
!!        | steps) was done on this call, before completing the
!!        | requested task, but the integration was otherwise
!!        | successful as far as T.  (MXSTEP is an optional input
!!        | and is normally 500.)  To continue, the user may
!!        | simply reset ISTATE to a value .gt. 1 and call again
!!        | (the excess work step counter will be reset to 0).
!!        | In addition, the user may increase MXSTEP to avoid
!!        | this error return (see below on optional inputs).
!!     -2 | means too much accuracy was requested for the precision
!!        | of the machine being used.  This was detected before
!!        | completing the requested task, but the integration
!!        | was successful as far as T.  To continue, the tolerance
!!        | parameters must be reset, and ISTATE must be set
!!        | to 3.  The optional output TOLSF may be used for this
!!        | purpose.  (Note: If this condition is detected before
!!        | taking any steps, then an illegal input return
!!        | (ISTATE = -3) occurs instead.)
!!     -3 | means illegal input was detected, before taking any
!!        | integration steps.  See written message for details.
!!        | Note:  If the solver detects an infinite loop of calls
!!        | to the solver with illegal input, it will cause
!!        | the run to stop.
!!     -4 | means there were repeated error test failures on
!!        | one attempted step, before completing the requested
!!        | task, but the integration was successful as far as T.
!!        | The problem may have a singularity, or the input
!!        | may be inappropriate.
!!     -5 | means there were repeated convergence test failures on
!!        | one attempted step, before completing the requested
!!        | task, but the integration was successful as far as T.
!!        | This may be caused by an inaccurate Jacobian matrix,
!!        | if one is being used.
!!     -6 | means EWT(i) became zero for some i during the
!!        | integration.  Pure relative error control (ATOL(i)=0.0)
!!        | was requested on a variable which has now vanished.
!!        | The integration was successful as far as T.
!!     -7 | means a fatal error return flag came from the sparse
!!        | solver CDRV by way of DPRJS or DSOLSS (numerical
!!        | factorization or backsolve).  This should never happen.
!!        | The integration was successful as far as T.
!!
!! Note: an error return with ISTATE = -1, -4, or -5 and with
!! MITER = 1 or 2 may mean that the sparsity structure of the
!! problem has changed significantly since it was last
!! determined (or input).  In that case, one can attempt to
!! complete the integration by setting ISTATE = 3 on the next
!! call, so that a new structure determination is done.
!!
!! Note:  since the normal output value of ISTATE is 2,
!! it does not need to be reset for normal continuation.
!! Also, since a negative input value of ISTATE will be
!! regarded as illegal, a negative output value requires the
!! user to change it, and possibly other inputs, before
!! calling the solver again.
!!
!! IOPT
!!
!! : an integer flag to specify whether or not any optional
!! inputs are being used on this call.  Input only.
!! The optional inputs are listed separately below.
!!```text
!!          IOPT = 0 means no optional inputs are being used.
!!                   Default values will be used in all cases.
!!          IOPT = 1 means one or more optional inputs are being used.
!!```
!! RWORK
!!
!! : a work array used for a mixture of real (double precision)
!! and integer work space.
!! The length of RWORK (in real words) must be at least
!!```text
!!             20 + NYH*(MAXORD + 1) + 3*NEQ + LWM    where
!!          NYH    = the initial value of NEQ,
!!          MAXORD = 12 (if METH = 1) or 5 (if METH = 2) (unless a
!!                   smaller value is given as an optional input),
!!          LWM = 0                                    if MITER = 0,
!!          LWM = 2*NNZ + 2*NEQ + (NNZ+9*NEQ)/LENRAT   if MITER = 1,
!!          LWM = 2*NNZ + 2*NEQ + (NNZ+10*NEQ)/LENRAT  if MITER = 2,
!!          LWM = NEQ + 2                              if MITER = 3.
!!```
!! In the above formulas,
!!```text
!!          NNZ    = number of nonzero elements in the Jacobian matrix.
!!          LENRAT = the real to integer wordlength ratio (usually 1 in
!!                   single precision and 2 in double precision).
!!          (See the MF description for METH and MITER.)
!!```
!! Thus if MAXORD has its default value and NEQ is constant,
!! the minimum length of RWORK is:
!!```text
!!             20 + 16*NEQ        for MF = 10,
!!             20 + 16*NEQ + LWM  for MF = 11, 111, 211, 12, 112, 212,
!!             22 + 17*NEQ        for MF = 13,
!!             20 +  9*NEQ        for MF = 20,
!!             20 +  9*NEQ + LWM  for MF = 21, 121, 221, 22, 122, 222,
!!             22 + 10*NEQ        for MF = 23.
!!```
!! If MITER = 1 or 2, the above formula for LWM is only a
!! crude lower bound.  The required length of RWORK cannot
!! be readily predicted in general, as it depends on the
!! sparsity structure of the problem.  Some experimentation
!! may be necessary.
!!
!! The first 20 words of RWORK are reserved for conditional
!! and optional inputs and optional outputs.
!!
!! The following word in RWORK is a conditional input:
!!```text
!!            RWORK(1) = TCRIT = critical value of t which the solver
!!                       is not to overshoot.  Required if ITASK is
!!                       4 or 5, and ignored otherwise.  (See ITASK.)
!!```
!! LRW
!!
!! : the length of the array RWORK, as declared by the user.
!!          (This will be checked by the solver.)
!!
!! IWORK  =
!!
!! : integer work array.  The length of IWORK must be at least
!!
!!       31 + NEQ + NNZ   if MOSS = 0 and MITER = 1 or 2, or
!!       30               otherwise.
!!
!! (NNZ is the number of nonzero elements in df/dy.)
!!
!! In DLSODES, IWORK is used only for conditional and
!! optional inputs and optional outputs.
!!
!! The following two blocks of words in IWORK are conditional
!! inputs, required if MOSS = 0 and MITER = 1 or 2, but not
!! otherwise (see the description of MF for MOSS).
!!
!!       IWORK(30+j) = IA(j)     (j=1,...,NEQ+1)
!!       IWORK(31+NEQ+k) = JA(k) (k=1,...,NNZ)
!!
!! The two arrays IA and JA describe the sparsity structure
!! to be assumed for the Jacobian matrix.  JA contains the row
!! indices where nonzero elements occur, reading in columnwise
!! order, and IA contains the starting locations in JA of the
!! descriptions of columns 1,...,NEQ, in that order, with
!! IA(1) = 1.  Thus, for each column index j = 1,...,NEQ, the
!! values of the row index i in column j where a nonzero
!! element may occur are given by
!!
!!       i = JA(k),  where   IA(j) .le. k .lt. IA(j+1).
!!
!! If NNZ is the total number of nonzero locations assumed,
!! then the length of the JA array is NNZ, and IA(NEQ+1) must
!! be NNZ + 1.  Duplicate entries are not allowed.
!!
!! LIW
!!
!! : the length of the array IWORK, as declared by the user.
!!   (This will be checked by the solver.)
!!
!! Note:  The work arrays must not be altered between calls to DLSODES
!! for the same problem, except possibly for the conditional and
!! optional inputs, and except for the last 3\*NEQ words of RWORK.
!! The latter space is used for internal scratch space, and so is
!! available for use by the user outside DLSODES between calls, if
!! desired (but not for use by F or JAC).
!!
!! JAC
!!
!! : name of user-supplied routine (MITER = 1 or MOSS = 1) to
!! compute the Jacobian matrix, df/dy, as a function of
!! the scalar t and the vector y.  It is to have the form
!!```fortran
!!       SUBROUTINE JAC (NEQ, T, Y, J, IAN, JAN, PDJ)
!!       DOUBLE PRECISION T, Y(*), IAN(*), JAN(*), PDJ(*)
!!```
!! where NEQ, T, Y, J, IAN, and JAN are input, and the array
!! PDJ, of length NEQ, is to be loaded with column J
!! of the Jacobian on output.  Thus df(i)/dy(J) is to be
!! loaded into PDJ(i) for all relevant values of i.
!! Here T and Y have the same meaning as in Subroutine F,
!! and J is a column index (1 to NEQ).  IAN and JAN are
!! undefined in calls to JAC for structure determination
!! (MOSS = 1).  otherwise, IAN and JAN are structure
!! descriptors, as defined under optional outputs below, and
!! so can be used to determine the relevant row indices i, if
!! desired.
!!
!! JAC need not provide df/dy exactly.  A crude
!! approximation (possibly with greater sparsity) will do.
!!
!! In any case, PDJ is preset to zero by the solver,
!! so that only the nonzero elements need be loaded by JAC.
!! Calls to JAC are made with J = 1,...,NEQ, in that order, and
!! each such set of calls is preceded by a call to F with the
!! same arguments NEQ, T, and Y.  Thus to gain some efficiency,
!! intermediate quantities shared by both calculations may be
!! saved in a user Common block by F and not recomputed by JAC,
!! if desired.  JAC must not alter its input arguments.
!! JAC must be declared External in the calling program.
!!
!! Subroutine JAC may access user-defined quantities in
!! NEQ(2),... and/or in Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in JAC) and/or Y has length exceeding NEQ(1).
!! See the descriptions of NEQ and Y above.
!!
!! MF
!!
!! : the method flag.  Used only for input.
!! MF has three decimal digits-- MOSS, METH, MITER--
!!```text
!!       MF = 100*MOSS + 10*METH + MITER.
!!```
!! MOSS indicates the method to be used to obtain the sparsity
!! structure of the Jacobian matrix if MITER = 1 or 2:

!!            MOSS = 0 | means the user has supplied IA and JA
!!                     | (see descriptions under IWORK above).
!!            MOSS = 1 | means the user has supplied JAC (see below)
!!                     | and the structure will be obtained from NEQ
!!                     | initial calls to JAC.
!!            MOSS = 2 | means the structure will be obtained from NEQ+1
!!                     | initial calls to F.
!! METH indicates the basic linear multistep method:
!!            METH = 1 | means the implicit Adams method.
!!            METH = 2 | means the method based on Backward
!!                     | Differentiation Formulas (BDFs).
!! MITER indicates the corrector iteration method:
!!
!!   value     | description
!!   --------- | --------------------------------------------
!!   MITER = 0 | means functional iteration (no Jacobian matrix
!!             | is involved).
!!   MITER = 1 | means chord iteration with a user-supplied
!!             | sparse Jacobian, given by Subroutine JAC.
!!   MITER = 2 | means chord iteration with an internally
!!             | generated (difference quotient) sparse Jacobian
!!             | (using NGP extra calls to F per df/dy value,
!!             | where NGP is an optional output described below.)
!!   MITER = 3 | means chord iteration with an internally
!!             | generated diagonal Jacobian approximation
!!             | (using 1 extra call to F per df/dy evaluation).
!!
!! If MITER = 1 or MOSS = 1, the user must supply a Subroutine
!! JAC (the name is arbitrary) as described above under JAC.
!! Otherwise, a dummy argument can be used.
!!
!! The standard choices for MF are:
!!
!!   value        | description
!!   ------------ | --------------------------------------------
!!   MF = 10      | for a nonstiff problem,
!!   MF = 21 or 22| for a stiff problem with IA/JA supplied
!!                | (21 if JAC is supplied, 22 if not),
!!   MF = 121     | for a stiff problem with JAC supplied,
!!                | but not IA/JA,
!!   MF = 222     | for a stiff problem with neither IA/JA nor
!!                | JAC supplied.
!!
!! The sparseness structure can be changed during the
!! problem by making a call to DLSODES with ISTATE = 3.
!!-----------------------------------------------------------------------
!!#### Optional Inputs.
!!
!! The following is a list of the optional inputs provided for in the
!! call sequence.  (See also Part 2.)  For each such input variable,
!! this table lists its name as used in this documentation, its
!! location in the call sequence, its meaning, and the default value.
!! The use of any of these inputs requires IOPT = 1, and in that
!! case all of these inputs are examined.  A value of zero for any
!! of these optional inputs will cause the default value to be used.
!! Thus to use a subset of the optional inputs, simply preload
!! locations 5 to 10 in RWORK and IWORK to 0.0 and 0 respectively, and
!! then set those of interest to nonzero values.
!!
!!  Name  | Location |    Meaning and Default Value
!!  ----- | -------- | ----------------------------------------------------
!!  H0    | RWORK(5) | the step size to be attempted on the first step.
!!        |          | The default value is determined by the solver.
!!        |          |
!!  HMAX  | RWORK(6) | the maximum absolute step size allowed.
!!        |          | The default value is infinite.
!!        |          |
!!  HMIN  | RWORK(7) | the minimum absolute step size allowed.
!!        |          | The default value is 0.  (This lower bound is not
!!        |          | enforced on the final step before reaching TCRIT
!!        |          | when ITASK = 4 or 5.)
!!        |          |
!!  SETH  | RWORK(8) | the element threshhold for sparsity determination
!!        |          | when MOSS = 1 or 2.  If the absolute value of
!!        |          | an estimated Jacobian element is .le. SETH, it
!!        |          | will be assumed to be absent in the structure.
!!        |          | The default value of SETH is 0.
!!        |          |
!!  MAXORD| IWORK(5) | the maximum order to be allowed.  The default
!!        |          | value is 12 if METH = 1, and 5 if METH = 2.
!!        |          | If MAXORD exceeds the default value, it will
!!        |          | be reduced to the default value.
!!        |          | If MAXORD is changed during the problem, it may
!!        |          | cause the current order to be reduced.
!!        |          |
!!  MXSTEP| IWORK(6) | maximum number of (internally defined) steps
!!        |          | allowed during one call to the solver.
!!        |          | The default value is 500.
!!        |          |
!!  MXHNIL| IWORK(7) | maximum number of messages printed (per problem)
!!        |          | warning that T + H = T on a step (H = step size).
!!        |          | This must be positive to result in a non-default
!!        |          | value.  The default value is 10.
!!
!!#### Optional Outputs.
!!
!! As optional additional output from DLSODES, the variables listed
!! below are quantities related to the performance of DLSODES
!! which are available to the user.  These are communicated by way of
!! the work arrays, but also have internal mnemonic names as shown.
!! Except where stated otherwise, all of these outputs are defined
!! on any successful return from DLSODES, and on any return with
!! ISTATE = -1, -2, -4, -5, or -6.  On an illegal input return
!! (ISTATE = -3), they will be unchanged from their existing values
!! (if any), except possibly for TOLSF, LENRW, and LENIW.
!! On any error return, outputs relevant to the error will be defined,
!! as noted below.
!!
!!  Name  | Location |     Meaning
!! ------ | -------- | --------------------------------------------------
!!  HU    | RWORK(11)| the step size in t last used (successfully).
!!        |          |
!!  HCUR  | RWORK(12)| the step size to be attempted on the next step.
!!        |          |
!!  TCUR  | RWORK(13)| the current value of the independent variable
!!        |          | which the solver has actually reached, i.e. the
!!        |          | current internal mesh point in t.  On output, TCUR
!!        |          | will always be at least as far as the argument
!!        |          | T, but may be farther (if interpolation was done).
!!        |          |
!!  TOLSF | RWORK(14)| a tolerance scale factor, greater than 1.0,
!!        |          | computed when a request for too much accuracy was
!!        |          | detected (ISTATE = -3 if detected at the start of
!!        |          | the problem, ISTATE = -2 otherwise).  If ITOL is
!!        |          | left unaltered but RTOL and ATOL are uniformly
!!        |          | scaled up by a factor of TOLSF for the next call,
!!        |          | then the solver is deemed likely to succeed.
!!        |          | (The user may also ignore TOLSF and alter the
!!        |          | tolerance parameters in any other way appropriate.)
!!        |          |
!!  NST   | IWORK(11)| the number of steps taken for the problem so far.
!!        |          |
!!  NFE   | IWORK(12)| the number of f evaluations for the problem so far,
!!        |          | excluding those for structure determination
!!        |          | (MOSS = 2).
!!        |          |
!!  NJE   | IWORK(13)| the number of Jacobian evaluations for the problem
!!        |          | so far, excluding those for structure determination
!!        |          | (MOSS = 1).
!!        |          |
!!  NQU   | IWORK(14)| the method order last used (successfully).
!!        |          |
!!  NQCUR | IWORK(15)| the order to be attempted on the next step.
!!        |          |
!!  IMXER | IWORK(16)| the index of the component of largest magnitude in
!!        |          | the weighted local error vector ( E(i)/EWT(i) ),
!!        |          | on an error return with ISTATE = -4 or -5.
!!        |          |
!!  LENRW | IWORK(17)| the length of RWORK actually required.
!!        |          | This is defined on normal returns and on an illegal
!!        |          | input return for insufficient storage.
!!        |          |
!!  LENIW | IWORK(18)| the length of IWORK actually required.
!!        |          | This is defined on normal returns and on an illegal
!!        |          | input return for insufficient storage.
!!        |          |
!!  NNZ   | IWORK(19)| the number of nonzero elements in the Jacobian
!!        |          | matrix, including the diagonal (MITER = 1 or 2).
!!        |          | (This may differ from that given by IA(NEQ+1)-1
!!        |          | if MOSS = 0, because of added diagonal entries.)
!!        |          |
!!  NGP   | IWORK(20)| the number of groups of column indices, used in
!!        |          | difference quotient Jacobian aproximations if
!!        |          | MITER = 2.  This is also the number of extra f
!!        |          | evaluations needed for each Jacobian evaluation.
!!        |          |
!!  NLU   | IWORK(21)| the number of sparse LU decompositions for the
!!        |          | problem so far.
!!        |          |
!!  LYH   | IWORK(22)| the base address in RWORK of the history array YH,
!!        |          | described below in this list.
!!        |          |
!!  IPIAN | IWORK(23)| the base address of the structure descriptor array
!!        |          | IAN, described below in this list.
!!        |          |
!!  IPJAN | IWORK(24)| the base address of the structure descriptor array
!!        |          | JAN, described below in this list.
!!        |          |
!!  NZL   | IWORK(25)| the number of nonzero elements in the strict lower
!!        |          | triangle of the LU factorization used in the chord
!!        |          | iteration (MITER = 1 or 2).
!!        |          |
!!  NZU   | IWORK(26)| the number of nonzero elements in the strict upper
!!        |          | triangle of the LU factorization used in the chord
!!        |          | iteration (MITER = 1 or 2).
!!        |          | The total number of nonzeros in the factorization
!!        |          | is therefore NZL + NZU + NEQ.
!!        |          |
!!
!! The following four arrays are segments of the RWORK array which
!! may also be of interest to the user as optional outputs.
!! For each array, the table below gives its internal name,
!! its base address, and its description.
!! For YH and ACOR, the base addresses are in RWORK (a real array).
!! The integer arrays IAN and JAN are to be obtained by declaring an
!! integer array IWK and identifying IWK(1) with RWORK(21), using either
!! an equivalence statement or a subroutine call.  Then the base
!! addresses IPIAN (of IAN) and IPJAN (of JAN) in IWK are to be obtained
!! as optional outputs IWORK(23) and IWORK(24), respectively.
!! Thus IAN(1) is IWK(IPIAN), etc.
!!
!! Name  | Base Address  |   Description
!! ----- | ------------- | ----------------------------------------------
!! IAN   |IPIAN (in IWK) | structure descriptor array of size NEQ + 1.
!!       |               |
!! JAN   |IPJAN (in IWK) | structure descriptor array of size NNZ.
!!       | (see above)   | IAN and JAN together describe the sparsity
!!       |               | structure of the Jacobian matrix, as used by
!!       |               | DLSODES when MITER = 1 or 2.
!!       |               | JAN contains the row indices of the nonzero
!!       |               | locations, reading in columnwise order, and
!!       |               | IAN contains the starting locations in JAN of
!!       |               | the descriptions of columns 1,...,NEQ, in
!!       |               | that order, with IAN(1) = 1.  Thus for each
!!       |               | j = 1,...,NEQ, the row indices i of the
!!       |               | nonzero locations in column j are
!!       |               | i = JAN(k),  IAN(j) .le. k .lt. IAN(j+1).
!!       |               | Note that IAN(NEQ+1) = NNZ + 1.
!!       |               | (If MOSS = 0, IAN/JAN may differ from the
!!       |               | input IA/JA because of a different ordering
!!       |               | in each column, and added diagonal entries.)
!!       |               |
!! YH    | LYH           | the Nordsieck history array, of size NYH by
!!       |  (optional    | (NQCUR + 1), where NYH is the initial value
!!       |   output)     | of NEQ.  For j = 0,1,...,NQCUR, column j+1
!!       |               | of YH contains HCUR\*\*j/factorial(j) times
!!       |               | the j-th derivative of the interpolating
!!       |               | polynomial currently representing the solution,
!!       |               | evaluated at t = TCUR.  The base address LYH
!!       |               | is another optional output, listed above.
!!       |               |
!! ACOR  |  LENRW-NEQ+1  | array of size NEQ used for the accumulated
!!       |               | corrections on each step, scaled on output
!!       |               | to represent the estimated local error in y
!!       |               | on the last step.  This is the vector E  in
!!       |               | the description of the error control.  It is
!!       |               | defined only on a successful return from
!!       |               | DLSODES.
!!
!!-----------------------------------------------------------------------
!!#### Part 2.  Other Routines Callable.
!!
!! The following are optional calls which the user may make to
!! gain additional capabilities in conjunction with DLSODES.
!! (The routines XSETUN and XSETF are designed to conform to the
!! SLATEC error handling package.)
!!
!!  Form of Call               |       Function
!!  -------------------------- | -----------------------------------------
!!   CALL XSETUN(LUN)          | Set the logical unit number, LUN, for
!!                             | output of messages from DLSODES, if
!!                             | the default is not desired.
!!                             | The default value of LUN is 6.
!!                             |
!!   CALL XSETF(MFLAG)         | Set a flag to control the printing of
!!                             | messages by DLSODES.
!!                             | MFLAG = 0 means do not print. (Danger:
!!                             | This risks losing valuable information.)
!!                             | MFLAG = 1 means print (the default).
!!                             |
!!                             | Either of the above calls may be made at
!!                             | any time and will take effect immediately.
!!                             |
!!   CALL DSRCMS(RSAV,ISAV,JOB)| saves and restores the contents of
!!                             | the internal Common blocks used by
!!                             | DLSODES (see Part 3 below).
!!                             | RSAV must be a real array of length 224
!!                             | or more, and ISAV must be an integer
!!                             | array of length 71 or more.
!!                             | JOB=1 means save Common into RSAV/ISAV.
!!                             | JOB=2 means restore Common from RSAV/ISAV.
!!                             |
!!                             | DSRCMS is useful if one is
!!                             | interrupting a run and restarting
!!                             | later, or alternating between two or
!!                             | more problems solved with DLSODES.
!!                             |
!!   CALL DINTDY(,,,,,)        | Provide derivatives of y, of various
!!        (see below)          | orders, at a specified point t, if
!!                             | desired.  It may be called only after
!!                             | a successful return from DLSODES.
!!
!! The detailed instructions for using DINTDY are as follows.
!! The form of the call is:
!!```fortran
!!      LYH = IWORK(22)
!!      CALL DINTDY (T, K, RWORK(LYH), NYH, DKY, IFLAG)
!!```
!! The input parameters are:
!!
!! T
!!
!! : value of independent variable where answers are desired
!! (normally the same as the T last returned by DLSODES).
!! For valid results, T must lie between TCUR - HU and TCUR.
!! (See optional outputs for TCUR and HU.)
!!
!! K
!!
!! : integer order of the derivative desired.  K must satisfy
!! 0 .le. K .le. NQCUR, where NQCUR is the current order
!! (See optional outputs).  The capability corresponding
!! to K = 0, i.e. computing y(T), is already provided
!! by DLSODES directly.  Since NQCUR .ge. 1, the first
!! derivative dy/dt is always available with DINTDY.
!!
!! LYH
!!
!! : the base address of the history array YH, obtained
!! as an optional output as shown above.
!! NYH
!!
!! : column length of YH, equal to the initial value of NEQ.
!!
!! The output parameters are:
!!
!! DKY
!!
!! : a real array of length NEQ containing the computed value
!! of the K-th derivative of y(t).
!!
!! IFLAG
!!
!! : integer flag, returned as 0 if K and T were legal,
!! -1 if K was illegal, and -2 if T was illegal.
!! On an error return, a message is also written.
!!
!!-----------------------------------------------------------------------
!!#### Part 3.  Save and Restore Problem State
!!
!! If the solution of a given problem by DLSODES is to be interrupted
!! and then later continued, such as when restarting an interrupted run
!! or alternating between two or more problems, the user should save,
!! following the return from the last DLSODES call prior to the
!! interruption, the contents of the call sequence variables and the
!! internal state variables, and later restore these values before the
!! next DLSODES call for that problem.  To save and restore the Common
!! blocks, use Subroutine DSRCMS (see Part 2 above).
!!
!!-----------------------------------------------------------------------
!!#### Part 4.  Optionally Replaceable Solver Routines.
!!
!! Below are descriptions of two routines in the DLSODES package which
!! relate to the measurement of errors.  Either routine can be
!! replaced by a user-supplied version, if desired.  However, since such
!! a replacement may have a major impact on performance, it should be
!! done only when absolutely necessary, and only with great caution.
!! (Note: The means by which the package version of a routine is
!! superseded by the user's version may be system-dependent.)
!!
!!#### (a) DEWSET.
!! The following subroutine is called just before each internal
!! integration step, and sets the array of error weights, EWT, as
!! described under ITOL/RTOL/ATOL above:
!!```fortran
!!     Subroutine DEWSET (NEQ, ITOL, RTOL, ATOL, YCUR, EWT)
!!```
!! where NEQ, ITOL, RTOL, and ATOL are as in the DLSODES call sequence,
!! YCUR contains the current dependent variable vector, and
!! EWT is the array of weights set by DEWSET.
!!
!! If the user supplies this subroutine, it must return in EWT(i)
!! (i = 1,...,NEQ) a positive quantity suitable for comparing errors
!! in y(i) to.  The EWT array returned by DEWSET is passed to the DVNORM
!! routine (see below), and also used by DLSODES in the computation
!! of the optional output IMXER, the diagonal Jacobian approximation,
!! and the increments for difference quotient Jacobians.
!!
!! In the user-supplied version of DEWSET, it may be desirable to use
!! the current values of derivatives of y.  Derivatives up to order NQ
!! are available from the history array YH, described above under
!! optional outputs.  In DEWSET, YH is identical to the YCUR array,
!! extended to NQ + 1 columns with a column length of NYH and scale
!! factors of H\*\*j/factorial(j).  On the first call for the problem,
!! given by NST = 0, NQ is 1 and H is temporarily set to 1.0.
!! NYH is the initial value of NEQ.  The quantities NQ, H, and NST
!! can be obtained by including in DEWSET the statements:
!!```fortran
!!     DOUBLE PRECISION RLS
!!     COMMON /DLS001/ RLS(218),ILS(37)
!!     NQ = ILS(33)
!!     NST = ILS(34)
!!     H = RLS(212)
!!```
!! Thus, for example, the current value of dy/dt can be obtained as
!! YCUR(NYH+i)/H  (i=1,...,NEQ)  (and the division by H is
!! unnecessary when NST = 0).
!!
!!#### (b) DVNORM.
!! The following is a real function routine which computes the weighted
!! root-mean-square norm of a vector v:
!!```text
!!     D = DVNORM (N, V, W)
!! where
!!   N = the length of the vector,
!!   V = real array of length N containing the vector,
!!   W = real array of length N containing weights,
!!   D = SQRT( (1/N) * sum(V(i)*W(i))**2 ).
!!```
!! DVNORM is called with N = NEQ and with W(i) = 1.0/EWT(i), where
!! EWT is as set by Subroutine DEWSET.
!!
!! If the user supplies this function, it should return a non-negative
!! value of DVNORM suitable for use in the error control in DLSODES.
!! None of the arguments should be altered by DVNORM.
!! For example, a user-supplied DVNORM routine might:
!!
!!  - substitute a max-norm of (V(i)\*W(i)) for the RMS-norm, or
!!  - ignore some components of V in the norm, with the effect of
!!    suppressing the error control on those components of y.
!!
!!-----------------------------------------------------------------------
!!
!! References:
!!
!! 1.  Alan C. Hindmarsh,  ODEPACK, A Systematized Collection of ODE
!!     Solvers, in Scientific Computing, R. S. Stepleman et al. (Eds.),
!!     North-Holland, Amsterdam, 1983, pp. 55-64.
!!
!! 2.  S. C. Eisenstat, M. C. Gursky, M. H. Schultz, and A. H. Sherman,
!!     Yale Sparse Matrix Package: I. The Symmetric Codes,
!!     Int. J. Num. Meth. Eng., 18 (1982), pp. 1145-1151.
!!
!! 3.  S. C. Eisenstat, M. C. Gursky, M. H. Schultz, and A. H. Sherman,
!!     Yale Sparse Matrix Package: II. The Nonsymmetric Codes,
!!     Research Report No. 114, Dept. of Computer Sciences, Yale
!!     University, 1977.
!!
!!-----------------------------------------------------------------------
!!```text
!! Authors:    Alan C. Hindmarsh
!!             Center for Applied Scientific Computing, L-561
!!             Lawrence Livermore National Laboratory
!!             Livermore, CA 94551
!!
!!             Andrew H. Sherman
!!             J. S. Nolen and Associates
!!             Houston, TX 77084
!!```
!!### Pedigree:
!! This version of DLSODES is derived from the the 12 November 2003 version of
!! "DLSODES: Livermore Solver for Ordinary Differential Equations
!!          with general Sparse Jacobian matrix."
!!
!! This version is in double precision.
!!
!
! ### REVISION HISTORY  (YYYYMMDD)
!  19810120  DATE WRITTEN
!  19820315  Upgraded MDI in ODRV package: operates on M + M-transpose.
!  19820426  Numerous revisions in use of work arrays;
!            use wordlength ratio LENRAT; added IPISP & LRAT to Common;
!            added optional outputs IPIAN/IPJAN;
!            numerous corrections to comments.
!  19830503  Added routine CNTNZU; added NZL and NZU to /LSS001/;
!            changed ADJLR call logic; added optional outputs NZL & NZU;
!            revised counter initializations; revised PREP stmt. numbers;
!            corrections to comments throughout.
!  19870320  Corrected jump on test of umax in CDRV routine;
!            added ISTATE = -7 return.
!  19870330  Major update: corrected comments throughout;
!            removed TRET from Common; rewrote EWSET with 4 loops;
!            fixed t test in INTDY; added Cray directives in STODE;
!            in STODE, fixed DELP init. and logic around PJAC call;
!            combined routines to save/restore Common;
!            passed LEVEL = 0 in error message calls (except run abort).
!  20010425  Major update: convert source lines to upper case;
!            added *DECK lines; changed from 1 to * in dummy dimensions;
!            changed names R1MACH/D1MACH to RUMACH/DUMACH;
!            renamed routines for uniqueness across single/double prec.;
!            converted intrinsic names to generic form;
!            removed ILLIN and NTREP (data loaded) from Common;
!            removed all 'own' variables from Common;
!            changed error messages to quoted strings;
!            replaced XERRWV/XERRWD with 1993 revised version;
!            converted prologues, comments, error messages to mixed case;
!            converted arithmetic IF statements to logical IF statements;
!            numerous corrections to prologues and internal comments.
!  20010507  Converted single precision source to double precision.
!  20020502  Corrected declarations in descriptions of user routines.
!  20031105  Restored 'own' variables to Common blocks, to enable
!            interrupt/restart feature.
!  20031112  Added SAVE statements for data-loaded constants.
!
! ------------------------------------------------------------------------
!  Other routines in the DLSODES package.
!
!  In addition to Subroutine DLSODES, the DLSODES package includes the
!  following subroutines and function routines:
!   DIPREP   acts as an interface between DLSODES and DPREP, and also does
!            adjusting of work space pointers and work arrays.
!   DPREP    is called by DIPREP to compute sparsity and do sparse matrix
!            preprocessing if MITER = 1 or 2.
!   JGROUP   is called by DPREP to compute groups of Jacobian column
!            indices for use when MITER = 2.
!   ADJLR    adjusts the length of required sparse matrix work space.
!            It is called by DPREP.
!   CNTNZU   is called by DPREP and counts the nonzero elements in the
!            strict upper triangle of J + J-transpose, where J = df/dy.
!   DINTDY   computes an interpolated value of the y vector at t = TOUT.
!   DSTODE   is the core integrator, which does one step of the
!            integration and the associated error control.
!   DCFODE   sets all method coefficients and test constants.
!   DPRJS    computes and preprocesses the Jacobian matrix J = df/dy
!            and the Newton iteration matrix P = I - h*l0*J.
!   DSOLSS   manages solution of linear system in chord iteration.
!   DEWSET   sets the error weight vector EWT before each step.
!   DVNORM   computes the weighted RMS-norm of a vector.
!   DSRCMS   is a user-callable routine to save and restore
!            the contents of the internal Common blocks.
!   ODRV     constructs a reordering of the rows and columns of
!            a matrix by the minimum degree algorithm.  ODRV is a
!            driver routine which calls Subroutines MD, MDI, MDM,
!            MDP, MDU, and SRO.  See Ref. 2 for details.  (The ODRV
!            module has been modified since Ref. 2, however.)
!   CDRV     performs reordering, symbolic factorization, numerical
!            factorization, or linear system solution operations,
!            depending on a path argument ipath.  CDRV is a
!            driver routine which calls Subroutines NROC, NSFC,
!            NNFC, NNSC, and NNTC.  See Ref. 3 for details.
!            DLSODES uses CDRV to solve linear systems in which the
!            coefficient matrix is  P = I - con*J, where I is the
!            identity, con is a scalar, and J is an approximation to
!            the Jacobian df/dy.  Because CDRV deals with rowwise
!            sparsity descriptions, CDRV works with P-transpose, not P.
!   XERRWD, XSETUN, XSETF, and IXSAV handle the printing of all
!            error messages and warnings.  XERRWD is machine-dependent.
!  Note:  DVNORM, and IXSAV are function routines.
!  All the others are subroutines.
!
!!-----------------------------------------------------------------------
recursive subroutine dlsodes(me,Neq,Y,T,Tout,Itol,Rtol,Atol,Itask,Istate,Iopt,Rwork,Lrw,Iwork,Liw,Mf)
    class(odepack_class), intent(inout) :: me   !! the solver state
    logical :: first_step   !! the first step of the problem (ISTATE = 1)
    !
    real(wp), dimension(*) :: Y
    real(wp), dimension(*), intent(in) :: Atol
    real(wp), dimension(*), intent(in) :: Rtol
    real(wp) :: atoli, ayi, big, ewti, h0, hmax, hmx, rh, rtoli, size, sum, tcrit, tdist, tnext, tol, tolsf, tp, w0
    integer :: i, i1, i2, iflag, imax, imul, imxer, ipflag, ipgo, irem, j, kgo, leniw, lenrw, lenyht, lf0, lia, lja,  &
             & lrtem, lwtem, lyhd, lyhn, mf1, ncolm
    logical :: ihit
    integer, intent(in) :: Iopt
    integer, intent(inout) :: Istate
    integer, intent(in) :: Itask
    integer, intent(in) :: Itol
    integer, intent(in) :: Liw
    integer, intent(in) :: Lrw
    integer, intent(in) :: Mf
    integer, intent(inout), dimension(Liw) :: Iwork
    integer, parameter :: lenrat = 2   !! number of integers per real (storage units)
    integer, parameter :: mxhnl0 = 10, mxstp0 = 500   !! default MXHNIL, MXSTEP
    integer, parameter :: mord(2) = [12, 5]   !! default maximum orders (Adams, BDF)
    character(60) :: msg
    integer, dimension(*) :: Neq
    real(wp), intent(inout), dimension(Lrw) :: Rwork
    integer, allocatable :: iwm(:)   !! the integer work space of the sparse solvers
    real(wp), intent(inout) :: T
    real(wp), intent(in) :: Tout
    !
    ! -----------------------------------------------------------------------
    !  The following two internal Common blocks contain
    !  (a) variables which are local to any subroutine but whose values must
    !      be preserved between calls to the routine ("own" variables), and
    !  (b) variables which are communicated between subroutines.
    !  The block DLS001 is declared in subroutines DLSODES, DIPREP, DPREP,
    !  DINTDY, DSTODE, DPRJS, and DSOLSS.
    !  The block DLSS01 is declared in subroutines DLSODES, DIPREP, DPREP,
    !  DPRJS, and DSOLSS.
    !  Groups of variables are replaced by dummy arrays in the Common
    !  declarations in routines where those variables are not used.
    ! -----------------------------------------------------------------------

    ! -----------------------------------------------------------------------
    !  In the Data statement below, set LENRAT equal to the ratio of
    !  the wordlength for a real number to that for an integer.  Usually,
    !  LENRAT = 1 for single precision and 2 for double precision.  If the
    !  true ratio is not an integer, use the next smaller integer (.ge. 1).
    ! -----------------------------------------------------------------------
    ! -----------------------------------------------------------------------
    !  Block A.
    !  This code block is executed on every call.
    !  It tests ISTATE and ITASK for legality and branches appropriately.
    !  If ISTATE .gt. 1 but the flag INIT shows that initialization has
    !  not yet been done, an error return occurs.
    !  If ISTATE = 1 and TOUT = T, return immediately.
    ! -----------------------------------------------------------------------
    ihit = .false.
    first_step = .false.
    if ( Istate<1 .or. Istate>3 ) then
        ! -----------------------------------------------------------------------
        !  Block I.
        !  The following block handles all error returns due to illegal input
        !  (ISTATE = -3), as detected before calling the core integrator.
        !  First the error message routine is called.  If the illegal input
        !  is a negative ISTATE, the run is aborted (apparent infinite loop).
        ! -----------------------------------------------------------------------
        msg = 'DLSODES- ISTATE (=I1) illegal.'
        call me%xerrwd(msg,30,1,0,1,Istate,0,0,0.0_wp,0.0_wp)
        if ( Istate>=0 ) then
            call illegal_input()
            return
        endif
        !
        msg = 'DLSODES- Run aborted.. apparent infinite loop.    '
        call me%xerrwd(msg,50,303,2,0,0,0,0,0.0_wp,0.0_wp)
        return
    else
        if ( Itask<1 .or. Itask>5 ) then
            msg = 'DLSODES- ITASK (=I1) illegal. '
            call me%xerrwd(msg,30,2,0,1,Itask,0,0,0.0_wp,0.0_wp)
            call illegal_input()
            return
        else
            if ( Istate==1 ) then
                me%dls1%init = 0
                if ( Tout==T ) return
            elseif ( me%dls1%init==0 ) then
                msg = 'DLSODES- ISTATE.gt.1 but DLSODES not initialized. '
                call me%xerrwd(msg,50,3,0,0,0,0,0,0.0_wp,0.0_wp)
                call illegal_input()
                return
            endif
            if ( Istate/=2 ) then   ! (ISTATE = 2: skip to the stop conditions, Block D)
                ! -----------------------------------------------------------------------
                !  Block B.
                !  The next code block is executed for the initial call (ISTATE = 1),
                !  or for a continuation call with parameter changes (ISTATE = 3).
                !  It contains checking of all inputs and various initializations.
                !  If ISTATE = 1, the final setting of work space pointers, the matrix
                !  preprocessing, and other initializations are done in Block C.
                !
                !  First check legality of the non-optional inputs NEQ, ITOL, IOPT,
                !  MF, ML, and MU.
                ! -----------------------------------------------------------------------
                if ( Neq(1)<=0 ) then
                    msg = 'DLSODES- NEQ (=I1) .lt. 1     '
                    call me%xerrwd(msg,30,4,0,1,Neq(1),0,0,0.0_wp,0.0_wp)
                    call illegal_input()
                    return
                else
                    if ( Istate/=1 ) then
                        if ( Neq(1)>me%dls1%n ) then
                            msg = 'DLSODES- ISTATE = 3 and NEQ increased (I1 to I2). '
                            call me%xerrwd(msg,50,5,0,2,me%dls1%n,Neq(1),0,0.0_wp,0.0_wp)
                            call illegal_input()
                            return
                        endif
                    endif
                    me%dls1%n = Neq(1)
                    if ( Itol<1 .or. Itol>4 ) then
                        msg = 'DLSODES- ITOL (=I1) illegal.  '
                        call me%xerrwd(msg,30,6,0,1,Itol,0,0,0.0_wp,0.0_wp)
                        call illegal_input()
                        return
                    elseif ( Iopt<0 .or. Iopt>1 ) then
                        msg = 'DLSODES- IOPT (=I1) illegal.  '
                        call me%xerrwd(msg,30,7,0,1,Iopt,0,0,0.0_wp,0.0_wp)
                        call illegal_input()
                        return
                    else
                        me%dlss%moss = Mf/100
                        mf1 = Mf - 100*me%dlss%moss
                        me%dls1%meth = mf1/10
                        me%dls1%miter = mf1 - 10*me%dls1%meth
                        if ( me%dlss%moss<0 .or. me%dlss%moss>2 ) then
                            call mf_illegal()
                            return
                        endif
                        if ( me%dls1%meth<1 .or. me%dls1%meth>2 ) then
                            call mf_illegal()
                            return
                        endif
                        if ( me%dls1%miter<0 .or. me%dls1%miter>3 ) then
                            call mf_illegal()
                            return
                        endif
                        if ( me%dls1%miter==0 .or. me%dls1%miter==3 ) me%dlss%moss = 0
                        !  Next process and check the optional inputs. --------------------------
                        if ( Iopt==1 ) then
                            me%dls1%maxord = Iwork(5)
                            if ( me%dls1%maxord<0 ) then
                                msg = 'DLSODES- MAXORD (=I1) .lt. 0  '
                                call me%xerrwd(msg,30,11,0,1,me%dls1%maxord,0,0,0.0_wp,0.0_wp)
                                call illegal_input()
                                return
                            else
                                if ( me%dls1%maxord==0 ) me%dls1%maxord = 100
                                me%dls1%maxord = min(me%dls1%maxord,mord(me%dls1%meth))
                                me%dls1%mxstep = Iwork(6)
                                if ( me%dls1%mxstep<0 ) then
                                    msg = 'DLSODES- MXSTEP (=I1) .lt. 0  '
                                    call me%xerrwd(msg,30,12,0,1,me%dls1%mxstep,0,0,0.0_wp,0.0_wp)
                                    call illegal_input()
                                    return
                                else
                                    if ( me%dls1%mxstep==0 ) me%dls1%mxstep = mxstp0
                                    me%dls1%mxhnil = Iwork(7)
                                    if ( me%dls1%mxhnil<0 ) then
                                        msg = 'DLSODES- MXHNIL (=I1) .lt. 0  '
                                        call me%xerrwd(msg,30,13,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                                        call illegal_input()
                                        return
                                    else
                                        if ( me%dls1%mxhnil==0 ) me%dls1%mxhnil = mxhnl0
                                        if ( Istate==1 ) then
                                            h0 = Rwork(5)
                                            if ( (Tout-T)*h0<0.0_wp ) then
                                                msg = 'DLSODES- TOUT (=R1) behind T (=R2)      '
                                                call me%xerrwd(msg,40,14,0,0,0,0,2,Tout,T)
                                                msg = '      Integration direction is given by H0 (=R1)  '
                                                call me%xerrwd(msg,50,14,0,0,0,0,1,h0,0.0_wp)
                                                call illegal_input()
                                                return
                                            endif
                                        endif
                                        hmax = Rwork(6)
                                        if ( hmax<0.0_wp ) then
                                            msg = 'DLSODES- HMAX (=R1) .lt. 0.0  '
                                            call me%xerrwd(msg,30,15,0,0,0,0,1,hmax,0.0_wp)
                                            call illegal_input()
                                            return
                                        else
                                            me%dls1%hmxi = 0.0_wp
                                            if ( hmax>0.0_wp ) me%dls1%hmxi = 1.0_wp/hmax
                                            me%dls1%hmin = Rwork(7)
                                            if ( me%dls1%hmin<0.0_wp ) then
                                                msg = 'DLSODES- HMIN (=R1) .lt. 0.0  '
                                                call me%xerrwd(msg,30,16,0,0,0,0,1,me%dls1%hmin,0.0_wp)
                                                call illegal_input()
                                                return
                                            else
                                                me%dlss%seth = Rwork(8)
                                                if ( me%dlss%seth<0.0_wp ) then
                                                    msg = 'DLSODES- SETH (=R1) .lt. 0.0  '
                                                    call me%xerrwd(msg,30,9,0,0,0,0,1,me%dlss%seth,0.0_wp)
                                                    call illegal_input()
                                                    return
                                                endif
                                            endif
                                        endif
                                    endif
                                endif
                            endif
                        else
                            me%dls1%maxord = mord(me%dls1%meth)
                            me%dls1%mxstep = mxstp0
                            me%dls1%mxhnil = mxhnl0
                            if ( Istate==1 ) h0 = 0.0_wp
                            me%dls1%hmxi = 0.0_wp
                            me%dls1%hmin = 0.0_wp
                            me%dlss%seth = 0.0_wp
                        endif
                        !  Check RTOL and ATOL for legality. ------------------------------------
                        rtoli = Rtol(1)
                        atoli = Atol(1)
                        do i = 1, me%dls1%n
                            if ( Itol>=3 ) rtoli = Rtol(i)
                            if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
                            if ( rtoli<0.0_wp ) then
                                msg = 'DLSODES- RTOL(I1) is R1 .lt. 0.0        '
                                call me%xerrwd(msg,40,19,0,1,i,0,1,rtoli,0.0_wp)
                                call illegal_input()
                                return
                            elseif ( atoli<0.0_wp ) then
                                msg = 'DLSODES- ATOL(I1) is R1 .lt. 0.0        '
                                call me%xerrwd(msg,40,20,0,1,i,0,1,atoli,0.0_wp)
                                call illegal_input()
                                return
                            endif
                        enddo
                        ! -----------------------------------------------------------------------
                        !  Compute required work array lengths, as far as possible, and test
                        !  these against LRW and LIW.  Then set tentative pointers for work
                        !  arrays.  Pointers to RWORK/IWORK segments are named by prefixing L to
                        !  the name of the segment.  E.g., the segment YH starts at RWORK(LYH).
                        !  Segments of RWORK (in order) are denoted  WM, YH, SAVF, EWT, ACOR.
                        !  If MITER = 1 or 2, the required length of the matrix work space WM
                        !  is not yet known, and so a crude minimum value is used for the
                        !  initial tests of LRW and LIW, and YH is temporarily stored as far
                        !  to the right in RWORK as possible, to leave the maximum amount
                        !  of space for WM for matrix preprocessing.  Thus if MITER = 1 or 2
                        !  and MOSS .ne. 2, some of the segments of RWORK are temporarily
                        !  omitted, as they are not needed in the preprocessing.  These
                        !  omitted segments are: ACOR if ISTATE = 1, EWT and ACOR if ISTATE = 3
                        !  and MOSS = 1, and SAVF, EWT, and ACOR if ISTATE = 3 and MOSS = 0.
                        ! -----------------------------------------------------------------------
                        me%dlss%lrat = lenrat
                        if ( Istate==1 ) me%dls1%nyh = me%dls1%n
                        me%dlss%lwmin = 0
                        if ( me%dls1%miter==1 ) me%dlss%lwmin = 4*me%dls1%n + 10*me%dls1%n/me%dlss%lrat
                        if ( me%dls1%miter==2 ) me%dlss%lwmin = 4*me%dls1%n + 11*me%dls1%n/me%dlss%lrat
                        if ( me%dls1%miter==3 ) me%dlss%lwmin = me%dls1%n + 2
                        me%dlss%lenyh = (me%dls1%maxord+1)*me%dls1%nyh
                        me%dlss%lrest = me%dlss%lenyh + 3*me%dls1%n
                        lenrw = 20 + me%dlss%lwmin + me%dlss%lrest
                        Iwork(17) = lenrw
                        leniw = 30
                        if ( me%dlss%moss==0 .and. me%dls1%miter/=0 .and. me%dls1%miter/=3 ) leniw = leniw + me%dls1%n + 1
                        Iwork(18) = leniw
                        if ( lenrw>Lrw ) then
                            call rwork_insufficient()
                            return
                        endif
                        if ( leniw>Liw ) then
                            call iwork_insufficient()
                            return
                        endif
                        lia = 31
                        if ( me%dlss%moss==0 .and. me%dls1%miter/=0 .and. me%dls1%miter/=3 ) leniw = leniw + Iwork(lia+ &
                                                                                                                   me%dls1%n) - 1
                        Iwork(18) = leniw
                        if ( leniw>Liw ) then
                            call iwork_insufficient()
                            return
                        endif
                        lja = lia + me%dls1%n + 1
                        lia = min(lia,Liw)
                        lja = min(lja,Liw)
                        me%dls1%lwm = 21
                        if ( Istate==1 ) me%dls1%nq = 1
                        ncolm = min(me%dls1%nq+1,me%dls1%maxord+2)
                        me%dlss%lenyhm = ncolm*me%dls1%nyh
                        lenyht = me%dlss%lenyh
                        if ( me%dls1%miter==1 .or. me%dls1%miter==2 ) lenyht = me%dlss%lenyhm
                        imul = 2
                        if ( Istate==3 ) imul = me%dlss%moss
                        if ( me%dlss%moss==2 ) imul = 3
                        lrtem = lenyht + imul*me%dls1%n
                        lwtem = me%dlss%lwmin
                        if ( me%dls1%miter==1 .or. me%dls1%miter==2 ) lwtem = Lrw - 20 - lrtem
                        me%dlss%lenwk = lwtem
                        lyhn = me%dls1%lwm + lwtem
                        me%dls1%lsavf = lyhn + lenyht
                        me%dls1%lewt = me%dls1%lsavf + me%dls1%n
                        me%dls1%lacor = me%dls1%lewt + me%dls1%n
                        me%dlss%istatc = Istate
                        if ( Istate==1 ) then
                            ! -----------------------------------------------------------------------
                            !  Block C.
                            !  The next block is for the initial call only (ISTATE = 1).
                            !  It contains all remaining initializations, the initial call to F,
                            !  the sparse matrix preprocessing (MITER = 1 or 2), and the
                            !  calculation of the initial step size.
                            !  The error weights in EWT are inverted after being loaded.
                            ! -----------------------------------------------------------------------
                            me%dls1%lyh = lyhn
                            Iwork(22) = me%dls1%lyh
                            me%dls1%tn = T
                            me%dls1%nst = 0
                            me%dls1%h = 1.0_wp
                            me%dlss%nnz = 0
                            me%dlss%ngp = 0
                            me%dlss%nzl = 0
                            me%dlss%nzu = 0
                            !  Load the initial value vector in YH. ---------------------------------
                            do i = 1, me%dls1%n
                                Rwork(i+me%dls1%lyh-1) = Y(i)
                            enddo
                            !  Initial call to F.  (LF0 points to YH(*,2).) -------------------------
                            lf0 = me%dls1%lyh + me%dls1%nyh
                            call me%call_ode_f(Neq,T,Y,Rwork(lf0))
                            me%dls1%nfe = 1
                            !  Load and invert the EWT array.  (H is temporarily set to 1.0.) -------
                            call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                            do i = 1, me%dls1%n
                                if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                                    call ewt_not_positive()
                                    return
                                endif
                                Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                            enddo
                            if ( me%dls1%miter/=0 .and. me%dls1%miter/=3 ) then
                                !  DIPREP and DPREP do sparse matrix preprocessing if MITER = 1 or 2. ---
                                me%dls1%lacor = min(me%dls1%lacor,Lrw)
                                call diprep(me,Neq,Y,Rwork,Lrw,Iwork(lia),Iwork(lja),ipflag)
                                lenrw = me%dls1%lwm - 1 + me%dlss%lenwk + me%dlss%lrest
                                Iwork(17) = lenrw
                                if ( ipflag/=-1 ) Iwork(23) = me%dlss%ipian
                                if ( ipflag/=-1 ) Iwork(24) = me%dlss%ipjan
                                ipgo = -ipflag + 1
                                select case (ipgo)
                                case (2)
                                    call rwork_insufficient_for_dprep()
                                    return
                                case (3)
                                    call rwork_insufficient_for_jgroup()
                                    return
                                case (4)
                                    call rwork_insufficient_for_odrv()
                                    return
                                case (5)
                                    call odrv_error()
                                    return
                                case (6)
                                    call rwork_insufficient_for_cdrv()
                                    return
                                case (7)
                                    call cdrv_error()
                                    return
                                case default
                                    Iwork(22) = me%dls1%lyh
                                    if ( lenrw>Lrw ) then
                                        call rwork_insufficient()
                                        return
                                    endif
                                endselect
                            endif
                            !  Check TCRIT for legality (ITASK = 4 or 5). ---------------------------
                            if ( Itask==4 .or. Itask==5 ) then
                                tcrit = Rwork(1)
                                if ( (tcrit-Tout)*(Tout-T)<0.0_wp ) then
                                    call tcrit_behind_tout()
                                    return
                                endif
                                if ( h0/=0.0_wp .and. (T+h0-tcrit)*h0>0.0_wp ) h0 = tcrit - T
                            endif
                            !  Initialize all remaining parameters. ---------------------------------
                            me%dls1%uround = epsilon(0.0_wp)
                            me%dls1%jstart = 0
                            if ( me%dls1%miter/=0 ) Rwork(me%dls1%lwm) = sqrt(me%dls1%uround)
                            me%dlss%msbj = 50
                            me%dlss%nslj = 0
                            me%dlss%ccmxj = 0.2_wp
                            me%dlss%psmall = 1000.0_wp*me%dls1%uround
                            me%dlss%rbig = 0.01_wp/me%dlss%psmall
                            me%dls1%nhnil = 0
                            me%dls1%nje = 0
                            me%dlss%nlu = 0
                            me%dls1%nslast = 0
                            me%dls1%hu = 0.0_wp
                            me%dls1%nqu = 0
                            me%dls1%ccmax = 0.3_wp
                            me%dls1%maxcor = 3
                            me%dls1%msbp = 20
                            me%dls1%mxncf = 10
                            ! -----------------------------------------------------------------------
                            !  The coding below computes the step size, H0, to be attempted on the
                            !  first step, unless the user has supplied a value for this.
                            !  First check that TOUT - T differs significantly from zero.
                            !  A scalar tolerance quantity TOL is computed, as MAX(RTOL(i))
                            !  if this is positive, or MAX(ATOL(i)/ABS(Y(i))) otherwise, adjusted
                            !  so as to be between 100*UROUND and 1.0E-3.
                            !  Then the computed value H0 is given by..
                            !                                       NEQ
                            !    H0**2 = TOL / ( w0**-2 + (1/NEQ) * Sum ( f(i)/ywt(i) )**2  )
                            !                                        1
                            !  where   w0     = MAX ( ABS(T), ABS(TOUT) ),
                            !          f(i)   = i-th component of initial value of f,
                            !          ywt(i) = EWT(i)/TOL  (a weight for y(i)).
                            !  The sign of H0 is inferred from the initial values of TOUT and T.
                            !  ABS(H0) is made .le. ABS(TOUT-T) in any case.
                            ! -----------------------------------------------------------------------
                            lf0 = me%dls1%lyh + me%dls1%nyh
                            if ( h0==0.0_wp ) then
                                tdist = abs(Tout-T)
                                w0 = max(abs(T),abs(Tout))
                                if ( tdist<2.0_wp*me%dls1%uround*w0 ) then
                                    msg = 'DLSODES- TOUT(=R1) too close to T(=R2) to start integration.'
                                    call me%xerrwd(msg,60,22,0,0,0,0,2,Tout,T)
                                    call illegal_input()
                                    return
                                else
                                    tol = Rtol(1)
                                    if ( Itol>2 ) then
                                        do i = 1, me%dls1%n
                                            tol = max(tol,Rtol(i))
                                        enddo
                                    endif
                                    if ( tol<=0.0_wp ) then
                                        atoli = Atol(1)
                                        do i = 1, me%dls1%n
                                            if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
                                            ayi = abs(Y(i))
                                            if ( ayi/=0.0_wp ) tol = max(tol,atoli/ayi)
                                        enddo
                                    endif
                                    tol = max(tol,100.0_wp*me%dls1%uround)
                                    tol = min(tol,0.001_wp)
                                    sum = dvnorm(me%dls1%n,Rwork(lf0),Rwork(me%dls1%lewt))
                                    sum = 1.0_wp/(tol*w0*w0) + tol*sum**2
                                    h0 = 1.0_wp/sqrt(sum)
                                    h0 = min(h0,tdist)
                                    h0 = sign(h0,Tout-T)
                                endif
                            endif
                            !  Adjust H0 if necessary to meet HMAX bound. ---------------------------
                            rh = abs(h0)*me%dls1%hmxi
                            if ( rh>1.0_wp ) h0 = h0/rh
                            !  Load H with H0 and scale YH(*,2) by H0. ------------------------------
                            me%dls1%h = h0
                            do i = 1, me%dls1%n
                                Rwork(i+lf0-1) = h0*Rwork(i+lf0-1)
                            enddo
                            first_step = .true.   ! (skip Block D, and the EWT update before the first step)
                        else
                            ! -----------------------------------------------------------------------
                            !  ISTATE = 3.  Move YH to its new location.
                            !  Note that only the part of YH needed for the next step, namely
                            !  MIN(NQ+1,MAXORD+2) columns, is actually moved.
                            !  A temporary error weight array EWT is loaded if MOSS = 2.
                            !  Sparse matrix processing is done in DIPREP/DPREP if MITER = 1 or 2.
                            !  If MAXORD was reduced below NQ, then the pointers are finally set
                            !  so that SAVF is identical to YH(*,MAXORD+2).
                            ! -----------------------------------------------------------------------
                            lyhd = me%dls1%lyh - lyhn
                            imax = lyhn - 1 + me%dlss%lenyhm
                            !  Move YH.  Move right if LYHD < 0; move left if LYHD > 0. -------------
                            if ( lyhd<0 ) then
                                do i = lyhn, imax
                                    j = imax + lyhn - i
                                    Rwork(j) = Rwork(j+lyhd)
                                enddo
                            endif
                            if ( lyhd>0 ) then
                                do i = lyhn, imax
                                    Rwork(i) = Rwork(i+lyhd)
                                enddo
                            endif
                            me%dls1%lyh = lyhn
                            Iwork(22) = me%dls1%lyh
                            if ( me%dls1%miter/=0 .and. me%dls1%miter/=3 ) then
                                if ( me%dlss%moss==2 ) then
                                    !  Temporarily load EWT if MITER = 1 or 2 and MOSS = 2. -----------------
                                    call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                                    do i = 1, me%dls1%n
                                        if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                                            call ewt_not_positive()
                                            return
                                        endif
                                        Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                                    enddo
                                endif
                                !  DIPREP and DPREP do sparse matrix preprocessing if MITER = 1 or 2. ---
                                me%dls1%lsavf = min(me%dls1%lsavf,Lrw)
                                me%dls1%lewt = min(me%dls1%lewt,Lrw)
                                me%dls1%lacor = min(me%dls1%lacor,Lrw)
                                call diprep(me,Neq,Y,Rwork,Lrw,Iwork(lia),Iwork(lja),ipflag)
                                lenrw = me%dls1%lwm - 1 + me%dlss%lenwk + me%dlss%lrest
                                Iwork(17) = lenrw
                                if ( ipflag/=-1 ) Iwork(23) = me%dlss%ipian
                                if ( ipflag/=-1 ) Iwork(24) = me%dlss%ipjan
                                ipgo = -ipflag + 1
                                select case (ipgo)
                                case (2)
                                    call rwork_insufficient_for_dprep()
                                    return
                                case (3)
                                    call rwork_insufficient_for_jgroup()
                                    return
                                case (4)
                                    call rwork_insufficient_for_odrv()
                                    return
                                case (5)
                                    call odrv_error()
                                    return
                                case (6)
                                    call rwork_insufficient_for_cdrv()
                                    return
                                case (7)
                                    call cdrv_error()
                                    return
                                case default
                                    Iwork(22) = me%dls1%lyh
                                    if ( lenrw>Lrw ) then
                                        call rwork_insufficient()
                                        return
                                    endif
                                    ! The preprocessing overwrote the saved matrix P: have DPRJS
                                    ! evaluate the Jacobian on the next step, instead of reusing P.
                                    me%dlss%nslj = me%dls1%nst - me%dlss%msbj
                                endselect
                            endif
                            !  Set flag to signal parameter changes to DSTODE. ----------------------
                            me%dls1%jstart = -1
                            if ( me%dls1%n/=me%dls1%nyh ) then
                                !  NEQ was reduced.  Zero part of YH to avoid undefined references. -----
                                i1 = me%dls1%lyh + me%dls1%l*me%dls1%nyh
                                i2 = me%dls1%lyh + (me%dls1%maxord+1)*me%dls1%nyh - 1
                                if ( i1<=i2 ) then
                                    do i = i1, i2
                                        Rwork(i) = 0.0_wp
                                    enddo
                                endif
                            endif
                        endif
                    endif
                endif
            endif   ! (ISTATE /= 2)
        endif
        ! -----------------------------------------------------------------------
        !  Block D.
        !  The next code block is for continuation calls only (ISTATE = 2 or 3)
        !  and is to check stop conditions before taking a step.
        ! -----------------------------------------------------------------------
        if ( .not.first_step ) then
            BLOCKD: block
                me%dls1%nslast = me%dls1%nst
                select case (Itask)
                case (2)
                    exit BLOCKD
                case (3)
                    tp = me%dls1%tn - me%dls1%hu*(1.0_wp+100.0_wp*me%dls1%uround)
                    if ( (tp-Tout)*me%dls1%h>0.0_wp ) then
                        msg = 'DLSODES- ITASK = I1 and TOUT (=R1) behind TCUR - HU (= R2)  '
                        call me%xerrwd(msg,60,23,0,1,Itask,0,2,Tout,tp)
                        call illegal_input()
                        return
                    else
                        if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
                            call return_at_tn()
                            return
                        endif
                        exit BLOCKD
                    endif
                case (4)
                    tcrit = Rwork(1)
                    if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                        call tcrit_behind_tcur()
                        return
                    endif
                    if ( (tcrit-Tout)*me%dls1%h<0.0_wp ) then
                        call tcrit_behind_tout()
                        return
                    endif
                    if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
                        call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                        if ( iflag/=0 ) then
                            call trouble_in_dintdy()
                            return
                        endif
                        T = Tout
                        call return_ok()
                        return
                    endif
                case (5)
                    tcrit = Rwork(1)
                    if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                        call tcrit_behind_tcur()
                        return
                    endif
                case default
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) exit BLOCKD
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    if ( iflag/=0 ) then
                        call trouble_in_dintdy()
                        return
                    endif
                    T = Tout
                    call return_ok()
                    return
                endselect
                hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                if ( ihit ) then
                    call return_at_tn()
                    return
                endif
                tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                    me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                    if ( Istate==2 ) me%dls1%jstart = -2
                endif
            end block BLOCKD
        endif   ! (.not.first_step)
    endif
    ! -----------------------------------------------------------------------
    !  Block E.
    !  The next block is normally executed for all calls and contains
    !  the call to the one-step core integrator DSTODE.
    !
    !  This is a looping point for the integration steps.
    !
    !  First check for too many steps being taken, update EWT (if not at
    !  start of problem), check for too much accuracy being requested, and
    !  check for H below the roundoff level in T.
    ! -----------------------------------------------------------------------
    STEP: do
        if ( .not.first_step ) then
            if ( (me%dls1%nst-me%dls1%nslast)>=me%dls1%mxstep ) then
                ! -----------------------------------------------------------------------
                !  Block H.
                !  The following block handles all unsuccessful returns other than
                !  those for illegal input.  First the error message routine is called.
                !  If there was an error test or convergence test failure, IMXER is set.
                !  Then Y is loaded from YH and T is set to TN.
                !  The optional outputs are loaded into the work arrays before returning.
                ! -----------------------------------------------------------------------
                !  The maximum number of steps was taken before reaching TOUT. ----------
                msg = 'DLSODES- At current T (=R1), MXSTEP (=I1) steps   '
                call me%xerrwd(msg,50,201,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      taken on this call before reaching TOUT     '
                call me%xerrwd(msg,50,201,0,1,me%dls1%mxstep,0,1,me%dls1%tn,0.0_wp)
                Istate = -1
                call error_return()
                return
            else
                call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                do i = 1, me%dls1%n
                    if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                        !  EWT(i) .le. 0.0 for some i (not at start of problem). ----------------
                        ewti = Rwork(me%dls1%lewt+i-1)
                        msg = 'DLSODES- At T (=R1), EWT(I1) has become R2 .le. 0.'
                        call me%xerrwd(msg,50,202,0,1,i,0,2,me%dls1%tn,ewti)
                        Istate = -6
                        call error_return()
                        return
                    else
                        Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                    endif
                enddo
            endif
        endif
        first_step = .false.
        tolsf = me%dls1%uround*dvnorm(me%dls1%n,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
        if ( tolsf<=1.0_wp ) then
            if ( (me%dls1%tn+me%dls1%h)==me%dls1%tn ) then
                me%dls1%nhnil = me%dls1%nhnil + 1
                if ( me%dls1%nhnil<=me%dls1%mxhnil ) then
                    msg = 'DLSODES- Warning..Internal T (=R1) and H (=R2) are'
                    call me%xerrwd(msg,50,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '      such that in the machine, T + H = T on the next step  '
                    call me%xerrwd(msg,60,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '     (H = step size). Solver will continue anyway.'
                    call me%xerrwd(msg,50,101,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                    if ( me%dls1%nhnil>=me%dls1%mxhnil ) then
                        msg = 'DLSODES- Above warning has been issued I1 times.  '
                        call me%xerrwd(msg,50,102,0,0,0,0,0,0.0_wp,0.0_wp)
                        msg = '     It will not be issued again for this problem.'
                        call me%xerrwd(msg,50,102,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                    endif
                endif
            endif
            ! -----------------------------------------------------------------------
            !     CALL DSTODE(NEQ,Y,YH,NYH,YH,EWT,SAVF,ACOR,WM,WM,f,JAC,DPRJS,DSOLSS)
            ! -----------------------------------------------------------------------
            call take_iwk(me, me%dlss%lrat*me%dlss%lenwk, iwm)
            call dstode(me,Neq,Y, &
                      & Rwork(me%dls1%lyh), &
                      & me%dls1%nyh, &
                      & Rwork(me%dls1%lyh),Rwork(me%dls1%lewt), Rwork(me%dls1%lsavf),Rwork(me%dls1%lacor), &
                      & Rwork(me%dls1%lwm), iwm,dprjs,dsolss)
            call give_iwk(me, iwm)
            kgo = 1 - me%dls1%kflag
            select case (kgo)
            case (2)
                !  KFLAG = -1.  Error test failed repeatedly or with ABS(H) = HMIN. -----
                msg = 'DLSODES- At T(=R1) and step size H(=R2), the error'
                call me%xerrwd(msg,50,204,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      test failed repeatedly or with ABS(H) = HMIN'
                call me%xerrwd(msg,50,204,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -4
                call compute_imxer()
                return
            case (3)
                !  KFLAG = -2.  Convergence failed repeatedly or with ABS(H) = HMIN. ----
                msg = 'DLSODES- At T (=R1) and step size H (=R2), the    '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      corrector convergence failed repeatedly     '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      or with ABS(H) = HMIN   '
                call me%xerrwd(msg,30,205,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -5
                call compute_imxer()
                return
            case (4)
                !  KFLAG = -3.  Fatal error flag returned by DPRJS or DSOLSS (CDRV). ----
                msg = 'DLSODES- At T (=R1) and step size H (=R2), a fatal'
                call me%xerrwd(msg,50,207,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      error flag was returned by CDRV (by way of  '
                call me%xerrwd(msg,50,207,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      Subroutine DPRJS or DSOLSS)       '
                call me%xerrwd(msg,40,207,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -7
                call error_return()
                return
            case default
                ! -----------------------------------------------------------------------
                !  Block F.
                !  The following block handles the case of a successful return from the
                !  core integrator (KFLAG = 0).  Test for stop conditions.
                ! -----------------------------------------------------------------------
                me%dls1%init = 1
                select case (Itask)
                case (2)
                case (3)
                    !  ITASK = 3.  Jump to exit if TOUT was reached. ------------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                case (4)
                    !  ITASK = 4.  See if TOUT or TCRIT was reached.  Adjust H if necessary.
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) then
                        hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                        ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                        if ( .not.(ihit) ) then
                            tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                            if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                                me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                                me%dls1%jstart = -2
                            endif
                            cycle STEP
                        endif
                    else
                        call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                        T = Tout
                        call return_ok()
                        return
                    endif
                case (5)
                    !  ITASK = 5.  See if TCRIT was reached and jump to exit. ---------------
                    hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                    ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                case default
                    !  ITASK = 1.  if TOUT has been reached, interpolate. -------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    T = Tout
                    call return_ok()
                    return
                endselect
            endselect
        else
            tolsf = tolsf*2.0_wp
            if ( me%dls1%nst==0 ) then
                msg = 'DLSODES- At start of problem, too much accuracy   '
                call me%xerrwd(msg,50,26,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      requested for precision of machine..  See TOLSF (=R1) '
                call me%xerrwd(msg,60,26,0,0,0,0,1,tolsf,0.0_wp)
                Rwork(14) = tolsf
                call illegal_input()
                return
            else
                !  Too much accuracy requested for machine precision. -------------------
                msg = 'DLSODES- At T (=R1), too much accuracy requested  '
                call me%xerrwd(msg,50,203,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      for precision of machine..  See TOLSF (=R2) '
                call me%xerrwd(msg,50,203,0,0,0,0,2,me%dls1%tn,tolsf)
                Rwork(14) = tolsf
                Istate = -2
                call error_return()
                return
            endif
        endif
        ! -----------------------------------------------------------------------
        !  Block G.
        !  The following block handles all successful returns from DLSODES.
        !  If ITASK .ne. 1, Y is loaded from YH and T is set accordingly.
        !  ISTATE is set to 2, and the optional outputs are loaded into the
        !  work arrays before returning.
        ! -----------------------------------------------------------------------
        call return_at_tn()
        return
    enddo STEP

contains

    subroutine return_at_tn()   ! (label 300)
        integer :: i
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        T = me%dls1%tn
        if ( Itask==4 .or. Itask==5 ) then
            if ( ihit ) T = tcrit
        endif
        call return_ok()
    end subroutine return_at_tn

    subroutine return_ok()   ! (label 400)
        Istate = 2
        Rwork(11) = me%dls1%hu
        Rwork(12) = me%dls1%h
        Rwork(13) = me%dls1%tn
        Iwork(11) = me%dls1%nst
        Iwork(12) = me%dls1%nfe
        Iwork(13) = me%dls1%nje
        Iwork(14) = me%dls1%nqu
        Iwork(15) = me%dls1%nq
        Iwork(19) = me%dlss%nnz
        Iwork(20) = me%dlss%ngp
        Iwork(21) = me%dlss%nlu
        Iwork(25) = me%dlss%nzl
        Iwork(26) = me%dlss%nzu
    end subroutine return_ok

    subroutine compute_imxer()   ! (label 500)
        integer :: i
        big = 0.0_wp
        imxer = 1
        do i = 1, me%dls1%n
            size = abs(Rwork(i+me%dls1%lacor-1)*Rwork(i+me%dls1%lewt-1))
            if ( big<size ) then
                big = size
                imxer = i
            endif
        enddo
        Iwork(16) = imxer
        !  Set Y vector, T, and optional outputs. -------------------------------
        call error_return()
    end subroutine compute_imxer

    subroutine error_return()   ! (label 600)
        integer :: i
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        T = me%dls1%tn
        Rwork(11) = me%dls1%hu
        Rwork(12) = me%dls1%h
        Rwork(13) = me%dls1%tn
        Iwork(11) = me%dls1%nst
        Iwork(12) = me%dls1%nfe
        Iwork(13) = me%dls1%nje
        Iwork(14) = me%dls1%nqu
        Iwork(15) = me%dls1%nq
        Iwork(19) = me%dlss%nnz
        Iwork(20) = me%dlss%ngp
        Iwork(21) = me%dlss%nlu
        Iwork(25) = me%dlss%nzl
        Iwork(26) = me%dlss%nzu
    end subroutine error_return

    subroutine mf_illegal()   ! (label 700)
        msg = 'DLSODES- MF (=I1) illegal.    '
        call me%xerrwd(msg,30,8,0,1,Mf,0,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine mf_illegal

    subroutine rwork_insufficient()   ! (label 800)
        msg = 'DLSODES- RWORK length is insufficient to proceed. '
        call me%xerrwd(msg,50,17,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENRW (=I1), exceeds LRW (=I2)'
        call me%xerrwd(msg,60,17,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine rwork_insufficient

    subroutine iwork_insufficient()   ! (label 900)
        msg = 'DLSODES- IWORK length is insufficient to proceed. '
        call me%xerrwd(msg,50,18,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENIW (=I1), exceeds LIW (=I2)'
        call me%xerrwd(msg,60,18,0,2,leniw,Liw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine iwork_insufficient

    subroutine ewt_not_positive()   ! (label 1000)
        ewti = Rwork(me%dls1%lewt+i-1)
        msg = 'DLSODES- EWT(I1) is R1 .le. 0.0         '
        call me%xerrwd(msg,40,21,0,1,i,0,1,ewti,0.0_wp)
        call illegal_input()
    end subroutine ewt_not_positive

    subroutine tcrit_behind_tcur()   ! (label 1100)
        msg = 'DLSODES- ITASK = 4 or 5 and TCRIT (=R1) behind TCUR (=R2)   '
        call me%xerrwd(msg,60,24,0,0,0,0,2,tcrit,me%dls1%tn)
        call illegal_input()
    end subroutine tcrit_behind_tcur

    subroutine tcrit_behind_tout()   ! (label 1200)
        msg = 'DLSODES- ITASK = 4 or 5 and TCRIT (=R1) behind TOUT (=R2)   '
        call me%xerrwd(msg,60,25,0,0,0,0,2,tcrit,Tout)
        call illegal_input()
    end subroutine tcrit_behind_tout

    subroutine trouble_in_dintdy()   ! (label 1300)
        msg = 'DLSODES- Trouble in DINTDY.  ITASK = I1, TOUT = R1'
        call me%xerrwd(msg,50,27,0,1,Itask,0,1,Tout,0.0_wp)
        call illegal_input()
    end subroutine trouble_in_dintdy

    subroutine rwork_insufficient_for_dprep()   ! (label 1400)
        msg = 'DLSODES- RWORK length insufficient (for Subroutine DPREP).  '
        call me%xerrwd(msg,60,28,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENRW (=I1), exceeds LRW (=I2)'
        call me%xerrwd(msg,60,28,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine rwork_insufficient_for_dprep

    subroutine rwork_insufficient_for_jgroup()   ! (label 1500)
        msg = 'DLSODES- RWORK length insufficient (for Subroutine JGROUP). '
        call me%xerrwd(msg,60,29,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENRW (=I1), exceeds LRW (=I2)'
        call me%xerrwd(msg,60,29,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine rwork_insufficient_for_jgroup

    subroutine rwork_insufficient_for_odrv()   ! (label 1600)
        msg = 'DLSODES- RWORK length insufficient (for Subroutine ODRV).   '
        call me%xerrwd(msg,60,30,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENRW (=I1), exceeds LRW (=I2)'
        call me%xerrwd(msg,60,30,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine rwork_insufficient_for_odrv

    subroutine odrv_error()   ! (label 1700)
        msg = 'DLSODES- Error from ODRV in Yale Sparse Matrix Package.     '
        call me%xerrwd(msg,60,31,0,0,0,0,0,0.0_wp,0.0_wp)
        imul = (me%dlss%iys-1)/me%dls1%n
        irem = me%dlss%iys - imul*me%dls1%n
        msg = '      At T (=R1), ODRV returned error flag = I1*NEQ + I2.   '
        call me%xerrwd(msg,60,31,0,2,imul,irem,1,me%dls1%tn,0.0_wp)
        call illegal_input()
    end subroutine odrv_error

    subroutine rwork_insufficient_for_cdrv()   ! (label 1800)
        msg = 'DLSODES- RWORK length insufficient (for Subroutine CDRV).   '
        call me%xerrwd(msg,60,32,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENRW (=I1), exceeds LRW (=I2)'
        call me%xerrwd(msg,60,32,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine rwork_insufficient_for_cdrv

    subroutine cdrv_error()   ! (label 1900)
        msg = 'DLSODES- Error from CDRV in Yale Sparse Matrix Package.     '
        call me%xerrwd(msg,60,33,0,0,0,0,0,0.0_wp,0.0_wp)
        imul = (me%dlss%iys-1)/me%dls1%n
        irem = me%dlss%iys - imul*me%dls1%n
        msg = '      At T (=R1), CDRV returned error flag = I1*NEQ + I2.   '
        call me%xerrwd(msg,60,33,0,2,imul,irem,1,me%dls1%tn,0.0_wp)
        if ( imul==2 ) then
            msg = '        Duplicate entry in sparsity structure descriptors.  '
            call me%xerrwd(msg,60,33,0,0,0,0,0,0.0_wp,0.0_wp)
        endif
        if ( imul==3 .or. imul==6 ) then
            msg = '        Insufficient storage for NSFC (called by CDRV).     '
            call me%xerrwd(msg,60,33,0,0,0,0,0,0.0_wp,0.0_wp)
        endif
        !
        call illegal_input()
    end subroutine cdrv_error

    subroutine illegal_input()   ! (label 2000)
        Istate = -3
    end subroutine illegal_input

end subroutine dlsodes

!----------------------------------------------------------------------------------------------------------------------------------!
!==================================================================================================================================!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!==================================================================================================================================!
!>
!!### Synopsis
!!
!! DLSODI solves the initial value problem for linearly implicit
!! systems of first order ODEs,
!!```text
!!     A(t,y) * dy/dt = g(t,y),  where A(t,y) is a square matrix,
!!```
!! or, in component form,
!!```text
!!     ( a   * ( dy / dt ))  + ... +  ( a     * ( dy   / dt ))  =
!!        i,1      1                     i,NEQ      NEQ
!!
!!      =   g ( t, y, y ,..., y    )   ( i = 1,...,NEQ )
!!           i      1   2       NEQ
!!```
!!
!! If A is singular, this is a differential-algebraic system.
!! This version is in double precision.
!!
!!-----------------------------------------------------------------------
!!### Summary of Usage
!!
!! Communication between the user and the DLSODI package, for normal
!! situations, is summarized here.  This summary describes only a subset
!! of the full set of options available.  See the full description for
!! details, including optional communication, nonstandard options,
!! and instructions for special situations.  See also the example
!! problem (with program and output) following this summary.
!!
!! **A.** First, provide a subroutine of the form:
!!```fortran
!!               SUBROUTINE RES (NEQ, T, Y, S, R, IRES)
!!               DOUBLE PRECISION T, Y(*), S(*), R(*)
!!```
!! which computes the residual function
!!```text
!!     r = g(t,y)  -  A(t,y) * s ,
!!```
!! as a function of t and the vectors y and s.  (s is an internally
!! generated approximation to dy/dt.)  The arrays Y and S are inputs
!! to the RES routine and should not be altered.  The residual
!! vector is to be stored in the array R.  The argument IRES should be
!! ignored for casual use of DLSODI.  (For uses of IRES, see the
!! paragraph on RES in the full description below.)
!!
!! **B.** Next, decide whether full or banded form is more economical
!! for the storage of matrices.  DLSODI must deal internally with the
!! matrices A and dr/dy, where r is the residual function defined above.
!! DLSODI generates a linear combination of these two matrices, and
!! this is treated in either full or banded form.
!!
!! The matrix structure is communicated by a method flag MF,
!! which is 21 or 22 for the full case, and 24 or 25 in the band case.
!!
!! In the banded case, DLSODI requires two half-bandwidth
!! parameters ML and MU.  These are, respectively, the widths of the
!! lower and upper parts of the band, excluding the main diagonal.
!! Thus the band consists of the locations (i,j) with
!! i-ML .le. j .le. i+MU, and the full bandwidth is ML+MU+1.
!! Note that the band must accommodate the nonzero elements of
!! A(t,y), dg/dy, and d(A\*s)/dy (s fixed).  Alternatively, one
!! can define a band that encloses only the elements that are relatively
!! large in magnitude, and gain some economy in storage and possibly
!! also efficiency, although the appropriate threshhold for
!! retaining matrix elements is highly problem-dependent.
!!
!! **C.** You must also provide a subroutine of the form:
!!```fortran
!!       SUBROUTINE ADDA (NEQ, T, Y, ML, MU, P, NROWP)
!!       DOUBLE PRECISION T, Y(*), P(NROWP,*)
!!```
!! which adds the matrix A = A(t,y) to the contents of the array P.
!! T and the Y array are input and should not be altered.
!!
!! In the full matrix case, this routine should add elements of
!! to P in the usual order.  I.e., add A(i,j) to P(i,j).  (Ignore the
!! ML and MU arguments in this case.)
!!
!! In the band matrix case, this routine should add element A(i,j)
!! to P(i-j+MU+1,j).  I.e., add the diagonal lines of A to the rows of
!! P from the top down (the top line of A added to the first row of P).
!!
!! **D.** For the sake of efficiency, you are encouraged to supply the
!! Jacobian matrix dr/dy in closed form, where r = g(t,y) - A(t,y)\*s
!! (s = a fixed vector) as above.  If dr/dy is being supplied,
!! use MF = 21 or 24, and provide a subroutine of the form:
!!```fortran
!!       SUBROUTINE JAC (NEQ, T, Y, S, ML, MU, P, NROWP)
!!       DOUBLE PRECISION T, Y(*), S(*), P(NROWP,*)
!!```
!! which computes dr/dy as a function of t, y, and s.  Here T, Y, and
!! S are inputs, and the routine is to load dr/dy into P as follows:
!!
!! In the full matrix case (MF = 21), load P(i,j) with dr(i)/dy(j),
!! the partial derivative of r(i) with respect to y(j).  (Ignore the
!! ML and MU arguments in this case.)
!!
!! In the band matrix case (MF = 24), load P(i-j+mu+1,j) with
!! dr(i)/dy(j), i.e. load the diagonal lines of dr/dy into the rows of
!! P from the top down.
!!
!! In either case, only nonzero elements need be loaded, and the
!! indexing of P is the same as in the ADDA routine.
!!
!! Note that if A is independent of y (or this dependence
!! is weak enough to be ignored) then JAC is to compute dg/dy.
!!
!! If it is not feasible to provide a JAC routine, use
!! MF = 22 or 25, and DLSODI will compute an approximate Jacobian
!! internally by difference quotients.
!!
!! **E.** Next decide whether or not to provide the initial value of the
!! derivative vector dy/dt.  If the initial value of A(t,y) is
!! nonsingular (and not too ill-conditioned), you may let DLSODI compute
!! this vector (ISTATE = 0).  (DLSODI will solve the system A \* s = g for
!! s, with initial values of A and g.)  If A(t,y) is initially
!! singular, then the system is a differential-algebraic system, and
!! you must make use of the particular form of the system to compute the
!! initial values of y and dy/dt.  In that case, use ISTATE = 1 and
!! load the initial value of dy/dt into the array YDOTI.
!!
!! The input array YDOTI and the initial Y array must be consistent with
!! the equations A \* dy/dt = g.  This implies that the initial residual
!! r = g(t,y) - A(t,y) \* YDOTI  must be approximately zero.
!!
!! **F.** Write a main program which calls Subroutine DLSODI once for
!! each point at which answers are desired.  This should also provide
!! for possible use of logical unit 6 for output of error messages
!! by DLSODI.  On the first call to DLSODI, supply arguments as follows:
!!
!! RES
!!
!! : name of user subroutine for residual function r.
!!
!! ADDA
!!
!! : name of user subroutine for computing and adding A(t,y).
!!
!! JAC
!!
!! : name of user subroutine for Jacobian matrix dr/dy
!! (MF = 21 or 24).  If not used, pass a dummy name.
!!
!! Note: the names for the RES and ADDA routines and (if used) the
!! JAC routine must be declared External in the calling program.
!!
!! NEQ
!!
!! : number of scalar equations in the system.
!!
!! Y
!!
!! : array of initial values, of length NEQ.
!!
!! YDOTI
!!
!! : array of length NEQ (containing initial dy/dt if ISTATE = 1).
!!
!! T
!!
!! : the initial value of the independent variable.
!!
!! TOUT
!!
!! : first point where output is desired (.ne. T).
!!
!! ITOL
!!
!! : 1 or 2 according as ATOL (below) is a scalar or array.
!!
!! RTOL
!!
!! : relative tolerance parameter (scalar).
!!
!! ATOL
!!
!! : absolute tolerance parameter (scalar or array).
!! the estimated local error in y(i) will be controlled so as
!! to be roughly less (in magnitude) than
!!```text
!!       EWT(i) = RTOL*ABS(Y(i)) + ATOL     if ITOL = 1, or
!!       EWT(i) = RTOL*ABS(Y(i)) + ATOL(i)  if ITOL = 2.
!!```
!! Thus the local error test passes if, in each component,
!! either the absolute error is less than ATOL (or ATOL(i)),
!! or the relative error is less than RTOL.
!!
!! Use RTOL = 0.0 for pure absolute error control, and
!! use ATOL = 0.0 (or ATOL(i) = 0.0) for pure relative error
!! control.
!!
!! _Caution_: Actual (global) errors may exceed these
!! local tolerances, so choose them conservatively.
!!
!! ITASK
!!
!! : 1 for normal computation of output values of y at t = TOUT.
!!
!! ISTATE
!!
!! : integer flag (input and output).  Set ISTATE = 1 if the
!! initial dy/dt is supplied, and 0 otherwise.
!!
!! IOPT
!!
!! : 0 to indicate no optional inputs used.
!!
!! RWORK
!!
!! : real work array of length at least:
!!```text
!!       22 +  9*NEQ + NEQ**2           for MF = 21 or 22,
!!       22 + 10*NEQ + (2*ML + MU)*NEQ  for MF = 24 or 25.
!!```
!! LRW
!!
!! : declared length of RWORK (in user's dimension).
!!
!! IWORK
!!
!! : integer work array of length at least 20 + NEQ.
!! If MF = 24 or 25, input in IWORK(1),IWORK(2) the lower
!! and upper half-bandwidths ML,MU.
!!
!! LIW
!!
!! : declared length of IWORK (in user's dimension).
!!
!! MF
!!
!! : method flag.  Standard values are:
!!
!!  value | description
!!  ----- | ---------------------------------------------
!!     21 | for a user-supplied full Jacobian.
!!     22 | for an internally generated full Jacobian.
!!     24 | for a user-supplied banded Jacobian.
!!     25 | for an internally generated banded Jacobian.
!!
!! for other choices of MF, see the paragraph on MF in
!! the full description below.
!!
!! Note that the main program must declare arrays Y, YDOTI, RWORK, IWORK,
!! and possibly ATOL.
!!
!! **G.** The output from the first call (or any call) is:
!!
!! Y
!!
!! : array of computed values of y(t) vector.
!!
!! T
!!
!! : corresponding value of independent variable (normally TOUT).
!!
!! ISTATE
!!
!! : allowed values and their descripitions:
!!
!!  values | description
!!  ------ | -------------------------------------------------------------
!!       2 | if DLSODI was successful, negative otherwise.
!!      -1 | means excess work done on this call (check all inputs).
!!      -2 | means excess accuracy requested (tolerances too small).
!!      -3 | means illegal input detected (see printed message).
!!      -4 | means repeated error test failures (check all inputs).
!!      -5 | means repeated convergence failures (perhaps bad Jacobian
!!         | supplied or wrong choice of tolerances).
!!      -6 | means error weight became zero during problem. (Solution
!!         | component i vanished, and ATOL or ATOL(i) = 0.)
!!      -7 | cannot occur in casual use.
!!      -8 | means DLSODI was unable to compute the initial dy/dt.
!!         | In casual use, this means A(t,y) is initially singular.
!!         | Supply YDOTI and use ISTATE = 1 on the first call.
!!
!!  If DLSODI returns ISTATE = -1, -4, or -5, then the output of
!!  DLSODI also includes YDOTI = array containing residual vector
!!  r = g - A \* dy/dt  evaluated at the current t, y, and dy/dt.
!!
!! **H.** To continue the integration after a successful return, simply
!! reset TOUT and call DLSODI again.  No other parameters need be reset.
!!
!!-----------------------------------------------------------------------
!!### Example Problem.
!!
!! The following is a simple example problem, with the coding
!! needed for its solution by DLSODI.  The problem is from chemical
!! kinetics, and consists of the following three equations:
!!```text
!!     dy1/dt = -.04*y1 + 1.e4*y2*y3
!!     dy2/dt = .04*y1 - 1.e4*y2*y3 - 3.e7*y2**2
!!       0.   = y1 + y2 + y3 - 1.
!!```
!! on the interval from t = 0.0 to t = 4.e10, with initial conditions
!!```text
!! y1 = 1.0, y2 = y3 = 0.
!!```
!!
!! The following coding solves this problem with DLSODI, using MF = 21
!! and printing results at t = .4, 4., ..., 4.e10.  It uses
!! ITOL = 2 and ATOL much smaller for y2 than y1 or y3 because
!! y2 has much smaller values.  dy/dt is supplied in YDOTI. We had
!! obtained the initial value of dy3/dt by differentiating the
!! third equation and evaluating the first two at t = 0.
!! At the end of the run, statistical quantities of interest are
!! printed (see optional outputs in the full description below).
!!
!!```fortran
!!program dlsodi_ex
!!use m_odepack
!!implicit none
!!external aplusp
!!external dgbydy
!!external resid
!!
!!integer,parameter            ::  dp=kind(0.0d0)
!!real(kind=dp),dimension(3)   ::  atol,y,ydoti
!!integer                      ::  iopt,iout,istate,itask,itol,liw,lrw,mf,neq
!!integer,dimension(23)        ::  iwork
!!real(kind=dp)                ::  rtol,t,tout
!!real(kind=dp),dimension(58)  ::  rwork
!!
!!   call reference()
!!
!!   neq = 3
!!   y(1) = 1.
!!   y(2) = 0.
!!   y(3) = 0.
!!   ydoti(1) = -.04
!!   ydoti(2) = .04
!!   ydoti(3) = 0.
!!   t = 0.
!!   tout = .4
!!   itol = 2
!!   rtol = 1.D-4
!!   atol(1) = 1.D-6
!!   atol(2) = 1.D-10
!!   atol(3) = 1.D-6
!!   itask = 1
!!   istate = 1
!!   iopt = 0
!!   lrw = 58
!!   liw = 23
!!   mf = 21
!!   do iout = 1,12
!!      call dlsodi(resid,aplusp,dgbydy,[neq],y,ydoti,t,tout,itol,[rtol],    &
!!                & atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
!!      write (6,99010) t,y(1),y(2),y(3)
!!   99010 format (' At t =',d12.4,'   Y =',3D14.6)
!!      if ( istate<0 ) then
!!         write (6,99020) istate
!!   99020 format (///' Error halt.. ISTATE =',i3)
!!         stop 1
!!      else
!!         tout = tout*10.
!!      endif
!!   enddo
!!   write (6,99030) iwork(11),iwork(12),iwork(13)
!!   99030 format (/' No. steps =',i4,'  No. r-s =',i4,'  No. J-s =',i4)
!!
!!end program dlsodi_ex
!!
!!subroutine resid(Neq,T,Y,S,R,Ires)
!!implicit none
!!integer,parameter :: dp=kind(0.0d0)
!!
!!integer                                 ::  Neq
!!real(kind=dp)                           ::  T
!!real(kind=dp),intent(in),dimension(3)   ::  Y
!!real(kind=dp),intent(in),dimension(3)   ::  S
!!real(kind=dp),intent(out),dimension(3)  ::  R
!!integer                                 ::  Ires
!!
!!   R(1) = -.04*Y(1) + 1.D4*Y(2)*Y(3) - S(1)
!!   R(2) = .04*Y(1) - 1.D4*Y(2)*Y(3) - 3.D7*Y(2)*Y(2) - S(2)
!!   R(3) = Y(1) + Y(2) + Y(3) - 1.
!!end subroutine resid
!!
!!subroutine aplusp(Neq,T,Y,Ml,Mu,P,Nrowp)
!!implicit none
!!integer,parameter :: dp=kind(0.0d0)
!!
!!integer                                         ::  Neq
!!real(kind=dp)                                   ::  T
!!real(kind=dp),dimension(3)                      ::  Y
!!integer                                         ::  Ml
!!integer                                         ::  Mu
!!real(kind=dp),intent(inout),dimension(Nrowp,3)  ::  P
!!integer,intent(in)                              ::  Nrowp
!!
!!   P(1,1) = P(1,1) + 1.
!!   P(2,2) = P(2,2) + 1.
!!end subroutine aplusp
!!
!!subroutine dgbydy(Neq,T,Y,S,Ml,Mu,P,Nrowp)
!!implicit none
!!integer,parameter                             ::  dp=kind(0.0d0)
!!integer                                       ::  Neq
!!real(kind=dp)                                 ::  T
!!real(kind=dp),intent(in),dimension(3)         ::  Y
!!real(kind=dp),dimension(3)                    ::  S
!!integer                                       ::  Ml
!!integer                                       ::  Mu
!!real(kind=dp),intent(out),dimension(Nrowp,3)  ::  P
!!integer,intent(in)                            ::  Nrowp
!!
!!   P(1,1) = -.04
!!   P(1,2) = 1.D4*Y(3)
!!   P(1,3) = 1.D4*Y(2)
!!   P(2,1) = .04
!!   P(2,2) = -1.D4*Y(3) - 6.D7*Y(2)
!!   P(2,3) = -1.D4*Y(2)
!!   P(3,1) = 1.
!!   P(3,2) = 1.
!!   P(3,3) = 1.
!!end subroutine dgbydy
!!```
!!
!!```text
!! The output of this program (on a CDC-7600 in single precision)
!! is as follows:
!!
!!   At t =  4.0000e-01   Y =  9.851726e-01  3.386406e-05  1.479357e-02
!!   At t =  4.0000e+00   Y =  9.055142e-01  2.240418e-05  9.446344e-02
!!   At t =  4.0000e+01   Y =  7.158050e-01  9.184616e-06  2.841858e-01
!!   At t =  4.0000e+02   Y =  4.504846e-01  3.222434e-06  5.495122e-01
!!   At t =  4.0000e+03   Y =  1.831701e-01  8.940379e-07  8.168290e-01
!!   At t =  4.0000e+04   Y =  3.897016e-02  1.621193e-07  9.610297e-01
!!   At t =  4.0000e+05   Y =  4.935213e-03  1.983756e-08  9.950648e-01
!!   At t =  4.0000e+06   Y =  5.159269e-04  2.064759e-09  9.994841e-01
!!   At t =  4.0000e+07   Y =  5.306413e-05  2.122677e-10  9.999469e-01
!!   At t =  4.0000e+08   Y =  5.494532e-06  2.197826e-11  9.999945e-01
!!   At t =  4.0000e+09   Y =  5.129457e-07  2.051784e-12  9.999995e-01
!!   At t =  4.0000e+10   Y = -7.170472e-08 -2.868188e-13  1.000000e+00
!!
!!   No. steps = 330  No. r-s = 404  No. J-s =  69
!!```
!!
!!-----------------------------------------------------------------------
!!### Full Description of User Interface to DLSODI.
!!
!! The user interface to DLSODI consists of the following parts.
!!
!! 1.   The call sequence to Subroutine DLSODI, which is a driver
!!      routine for the solver.  This includes descriptions of both
!!      the call sequence arguments and of user-supplied routines.
!!      Following these descriptions is a description of
!!      optional inputs available through the call sequence, and then
!!      a description of optional outputs (in the work arrays).
!!
!! 2.   Descriptions of other routines in the DLSODI package that may be
!!      (optionally) called by the user.  These provide the ability to
!!      alter error message handling, save and restore the internal
!!      Common, and obtain specified derivatives of the solution y(t).
!!
!! 3.   Descriptions of Common blocks to be declared in overlay
!!      or similar environments, or to be saved when doing an interrupt
!!      of the problem and continued solution later.
!!
!! 4.   Description of two routines in the DLSODI package, either of
!!      which the user may replace with his/her own version, if desired.
!!      These relate to the measurement of errors.
!!
!!-----------------------------------------------------------------------
!!### Part 1.  Call Sequence.
!!
!! The call sequence parameters used for input only are
!!     RES, ADDA, JAC, NEQ, TOUT, ITOL, RTOL, ATOL, ITASK,
!!     IOPT, LRW, LIW, MF,
!!
!! and those used for both input and output are
!!     Y, T, ISTATE, YDOTI.
!!
!! The work arrays RWORK and IWORK are also used for conditional and
!! optional inputs and optional outputs.  (The term output here refers
!! to the return from Subroutine DLSODI to the user's calling program.)
!!
!! The legality of input parameters will be thoroughly checked on the
!! initial call for the problem, but not checked thereafter unless a
!! change in input parameters is flagged by ISTATE = 3 on input.
!!
!! The descriptions of the call arguments are as follows.
!!
!! RES
!!
!! : the name of the user-supplied subroutine which supplies
!! the residual vector for the ODE system, defined by
!!```text
!!                r = g(t,y) - A(t,y) * s
!!```
!! as a function of the scalar t and the vectors
!! s and y (s approximates dy/dt).  This subroutine
!! is to have the form
!!```fortran
!!               SUBROUTINE RES (NEQ, T, Y, S, R, IRES)
!!               DOUBLE PRECISION T, Y(*), S(*), R(*)
!!```
!! where NEQ, T, Y, S, and IRES are input, and R and
!! IRES are output.  Y, S, and R are arrays of length NEQ.
!!
!! On input, IRES indicates how DLSODI will use the
!! returned array R, as follows:
!!
!!  IRES  | description
!!  ----- | ------------------------------------------------
!!   1    | means that DLSODI needs the full residual,
!!        | r = g - A\*s, exactly.
!!   -1   | means that DLSODI is using R only to compute
!!        | the Jacobian dr/dy by difference quotients.
!!
!! The RES routine can ignore IRES, or it can omit some terms
!! if IRES = -1.  If A does not depend on y, then RES can
!! just return R = g when IRES = -1.  If g - A\*s contains other
!! additive terms that are independent of y, these can also be
!! dropped, if done consistently, when IRES = -1.
!!
!! The subroutine should set the flag IRES if it
!! encounters a halt condition or illegal input.
!! Otherwise, it should not reset IRES.  On output,
!!
!! IRES = 1 or -1 represents a normal return, and
!! DLSODI continues integrating the ODE.  Leave IRES
!! unchanged from its input value.
!!
!! IRES = 2 tells DLSODI to immediately return control
!! to the calling program, with ISTATE = 3.  This lets
!! the calling program change parameters of the problem,
!! if necessary.
!!
!! IRES = 3 represents an error condition (for example, an
!! illegal value of y).  DLSODI tries to integrate the system
!! without getting IRES = 3 from RES.  If it cannot, DLSODI
!! returns with ISTATE = -7 or -1.
!!
!! On an DLSODI return with ISTATE = 3, -1, or -7, the values
!! of T and Y returned correspond to the last point reached
!! successfully without getting the flag IRES = 2 or 3.
!!
!! The flag values IRES = 2 and 3 should not be used to
!! handle switches or root-stop conditions.  This is better
!! done by calling DLSODI in a one-step mode and checking the
!! stopping function for a sign change at each step.
!!
!! If quantities computed in the RES routine are needed
!! externally to DLSODI, an extra call to RES should be made
!! for this purpose, for consistent and accurate results.
!! To get the current dy/dt for the S argument, use DINTDY.
!!
!! RES must be declared External in the calling
!! program.  See note below for more about RES.
!!
!! ADDA
!!
!! : the name of the user-supplied subroutine which adds the
!! matrix A = A(t,y) to another matrix stored in the same form
!! as A.  The storage form is determined by MITER (see MF).
!! This subroutine is to have the form
!!```subroutine
!!               SUBROUTINE ADDA (NEQ, T, Y, ML, MU, P, NROWP)
!!               DOUBLE PRECISION T, Y(*), P(NROWP,*)
!!```
!! where NEQ, T, Y, ML, MU, and NROWP are input and P is
!! output.  Y is an array of length NEQ, and the matrix P is
!! stored in an NROWP by NEQ array.
!!```text
!! In the full matrix case ( MITER = 1 or 2) ADDA should
!! add  A    to P(i,j).  ML and MU are ignored.
!!       i,j
!!
!! In the band matrix case ( MITER = 4 or 5) ADDA should
!! add  A    to  P(i-j+MU+1,j).
!!       i,j
!!```
!! See JAC for details on this band storage form.
!!
!! ADDA must be declared External in the calling program.
!! See note below for more information about ADDA.
!!
!! JAC
!!
!! : the name of the user-supplied subroutine which supplies the
!! Jacobian matrix, dr/dy, where r = g - A\*s.  The form of the
!! Jacobian matrix is determined by MITER.  JAC is required
!! if MITER = 1 or 4 -- otherwise a dummy name can be
!! passed.  This subroutine is to have the form
!!```fortran
!!        SUBROUTINE JAC ( NEQ, T, Y, S, ML, MU, P, NROWP )
!!        DOUBLE PRECISION T, Y(*), S(*), P(NROWP,*)
!!```
!! where NEQ, T, Y, S, ML, MU, and NROWP are input and P
!! is output.  Y and S are arrays of length NEQ, and the
!! matrix P is stored in an NROWP by NEQ array.
!! P is to be loaded with partial derivatives (elements
!! of the Jacobian matrix) on output.
!!
!! In the full matrix case (MITER = 1), ML and MU
!! are ignored and the Jacobian is to be loaded into P
!! by columns-- i.e., dr(i)/dy(j) is loaded into P(i,j).
!!
!! In the band matrix case (MITER = 4), the elements
!! within the band are to be loaded into P by columns,
!! with diagonal lines of dr/dy loaded into the
!! rows of P.  Thus dr(i)/dy(j) is to be loaded
!! into P(i-j+MU+1,j).  The locations in P in the two
!! triangular areas which correspond to nonexistent matrix
!! elements can be ignored or loaded arbitrarily, as they
!! they are overwritten by DLSODI.  ML and MU are the
!! half-bandwidth parameters (see IWORK).
!!
!! In either case, P is preset to zero by the solver,
!! so that only the nonzero elements need be loaded by JAC.
!! Each call to JAC is preceded by a call to RES with the same
!! arguments NEQ, T, Y, and S.  Thus to gain some efficiency,
!! intermediate quantities shared by both calculations may be
!! saved in a user Common block by RES and not recomputed by JAC
!! if desired.  Also, JAC may alter the Y array, if desired.
!!
!! JAC need not provide dr/dy exactly.  A crude
!! approximation (possibly with a smaller bandwidth) will do.
!!
!! JAC must be declared External in the calling program.
!! See note below for more about JAC.
!!
!! Notes on RES, ADDA, and JAC:
!!
!! These subroutines may access user-defined quantities in
!! NEQ(2),... and/or in Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in the subroutines) and/or Y has length
!! exceeding NEQ(1).  However, these routines should not alter
!! NEQ(1), Y(1),...,Y(NEQ) or any other input variables.
!! See the descriptions of NEQ and Y below.
!!
!! NEQ
!!
!! : the size of the system (number of first order ordinary
!! differential equations or scalar algebraic equations).
!! Used only for input.
!!
!! NEQ may be decreased, but not increased, during the problem.
!! If NEQ is decreased (with ISTATE = 3 on input), the
!! remaining components of Y should be left undisturbed, if
!! these are to be accessed in RES, ADDA, or JAC.
!!
!! Normally, NEQ is a scalar, and it is generally referred to
!! as a scalar in this user interface description.  However,
!! NEQ may be an array, with NEQ(1) set to the system size.
!! (The DLSODI package accesses only NEQ(1).)  In either case,
!! this parameter is passed as the NEQ argument in all calls
!! to RES, ADDA, and JAC.  Hence, if it is an array,
!! locations NEQ(2),... may be used to store other integer data
!! and pass it to RES, ADDA, or JAC.  Each such subroutine
!! must include NEQ in a Dimension statement in that case.
!!
!! Y
!!
!! : a real array for the vector of dependent variables, of
!! length NEQ or more.  Used for both input and output on the
!! first call (ISTATE = 0 or 1), and only for output on other
!! calls.  On the first call, Y must contain the vector of
!! initial values.  On output, Y contains the computed solution
!! vector, evaluated at T.  If desired, the Y array may be used
!! for other purposes between calls to the solver.
!!
!! This array is passed as the Y argument in all calls to RES,
!! ADDA, and JAC.  Hence its length may exceed NEQ,
!! and locations Y(NEQ+1),... may be used to store other real
!! data and pass it to RES, ADDA, or JAC.  (The DLSODI
!! package accesses only Y(1),...,Y(NEQ). )
!!
!! YDOTI
!!
!! : a real array for the initial value of the vector
!! dy/dt and for work space, of dimension at least NEQ.
!!
!! On input:
!!
!! If ISTATE = 0, then DLSODI will compute the initial value
!! of dy/dt, if A is nonsingular.  Thus YDOTI will
!! serve only as work space and may have any value.
!!
!! If ISTATE = 1, then YDOTI must contain the initial value
!! of dy/dt.
!!
!! If ISTATE = 2 or 3 (continuation calls), then YDOTI
!! may have any value.
!!
!! Note: If the initial value of A is singular, then
!! DLSODI cannot compute the initial value of dy/dt, so
!! it must be provided in YDOTI, with ISTATE = 1.
!!
!! On output, when DLSODI terminates abnormally with ISTATE =
!! -1, -4, or -5, YDOTI will contain the residual
!! r = g(t,y) - A(t,y)\*(dy/dt).  If r is large, t is near
!! its initial value, and YDOTI is supplied with ISTATE = 1,
!! then there may have been an incorrect input value of
!! YDOTI = dy/dt, or the problem (as given to DLSODI)
!! may not have a solution.
!!
!! If desired, the YDOTI array may be used for other
!! purposes between calls to the solver.
!!
!! T
!!
!! : the independent variable.  On input, T is used only on the
!! first call, as the initial point of the integration.
!! On output, after each call, T is the value at which a
!! computed solution Y is evaluated (usually the same as TOUT).
!! on an error return, T is the farthest point reached.
!!
!! TOUT
!!
!! : the next value of t at which a computed solution is desired.
!! Used only for input.
!!
!! When starting the problem (ISTATE = 0 or 1), TOUT may be
!! equal to T for one call, then should .ne. T for the next
!! call.  For the initial T, an input value of TOUT .ne. T is
!! used in order to determine the direction of the integration
!! (i.e. the algebraic sign of the step sizes) and the rough
!! scale of the problem.  Integration in either direction
!! (forward or backward in t) is permitted.
!!
!! If ITASK = 2 or 5 (one-step modes), TOUT is ignored after
!! the first call (i.e. the first call with TOUT .ne. T).
!! Otherwise, TOUT is required on every call.
!!
!! If ITASK = 1, 3, or 4, the values of TOUT need not be
!! monotone, but a value of TOUT which backs up is limited
!! to the current internal T interval, whose endpoints are
!! TCUR - HU and TCUR (see optional outputs, below, for
!! TCUR and HU).
!!
!! ITOL
!!
!! : an indicator for the type of error control.  See
!! description below under ATOL.  Used only for input.
!!
!! RTOL
!!
!! : a relative error tolerance parameter, either a scalar or
!! an array of length NEQ.  See description below under ATOL.
!! Input only.
!!
!! ATOL
!!
!! : an absolute error tolerance parameter, either a scalar or
!! an array of length NEQ.  Input only.
!!
!! The input parameters ITOL, RTOL, and ATOL determine
!! the error control performed by the solver.  The solver will
!! control the vector E = (E(i)) of estimated local errors
!! in y, according to an inequality of the form
!!```text
!!                      RMS-norm of ( E(i)/EWT(i) )   .le.   1,
!!          where       EWT(i) = RTOL(i)*ABS(Y(i)) + ATOL(i),
!!```
!! and the RMS-norm (root-mean-square norm) here is
!!```text
!! RMS-norm(v) = SQRT(sum v(i)**2 / NEQ)
!!```
!! Here EWT = (EWT(i))
!! is a vector of weights which must always be positive, and
!! the values of RTOL and ATOL should all be non-negative.
!! The following table gives the types (scalar/array) of
!! RTOL and ATOL, and the corresponding form of EWT(i).
!!
!!  ITOL |  RTOL   |   ATOL   |      EWT(i)
!!  ---- |-------- |--------- |-------------------------------
!!   1   | scalar  |  scalar  |  RTOL\*ABS(Y(i)) + ATOL
!!   2   | scalar  |  array   |  RTOL\*ABS(Y(i)) + ATOL(i)
!!   3   | array   |  scalar  |  RTOL(i)\*ABS(Y(i)) + ATOL
!!   4   | array   |  scalar  |  RTOL(i)\*ABS(Y(i)) + ATOL(i)
!!
!! When either of these parameters is a scalar, it need not
!! be dimensioned in the user's calling program.
!!
!! If none of the above choices (with ITOL, RTOL, and ATOL
!! fixed throughout the problem) is suitable, more general
!! error controls can be obtained by substituting
!! user-supplied routines for the setting of EWT and/or for
!! the norm calculation.  See Part 4 below.
!!
!! If global errors are to be estimated by making a repeated
!! run on the same problem with smaller tolerances, then all
!! components of RTOL and ATOL (i.e. of EWT) should be scaled
!! down uniformly.
!!
!! ITASK
!!
!! : an index specifying the task to be performed.
!! Input only.  ITASK has the following values and meanings.
!!
!!  value | description
!!  ----- | ---------------------------------------------------------
!!      1 | means normal computation of output values of y(t) at
!!        | t = TOUT (by overshooting and interpolating).
!!      2 | means take one step only and return.
!!      3 | means stop at the first internal mesh point at or
!!        | beyond t = TOUT and return.
!!      4 | means normal computation of output values of y(t) at
!!        | t = TOUT but without overshooting t = TCRIT.
!!        | TCRIT must be input as RWORK(1).  TCRIT may be equal to
!!        | or beyond TOUT, but not behind it in the direction of
!!        | integration.  This option is useful if the problem
!!        | has a singularity at or beyond t = TCRIT.
!!      5 | means take one step, without passing TCRIT, and return.
!!        | TCRIT must be input as RWORK(1).
!!
!! Note:  If ITASK = 4 or 5 and the solver reaches TCRIT
!! (within roundoff), it will return T = TCRIT (exactly) to
!! indicate this (unless ITASK = 4 and TOUT comes before TCRIT,
!! in which case answers at t = TOUT are returned first).
!!
!! ISTATE
!!
!! : an index used for input and output to specify the
!! state of the calculation.
!!
!! On input, the values of ISTATE are as follows.
!!
!!  value | description
!!  ----- | ---------------------------------------------------------
!!      0 | means this is the first call for the problem, and
!!        | DLSODI is to compute the initial value of dy/dt
!!        | (while doing other initializations).  See note below.
!!      1 | means this is the first call for the problem, and
!!        | the initial value of dy/dt has been supplied in
!!        | YDOTI (DLSODI will do other initializations).  See note
!!        | below.
!!      2 | means this is not the first call, and the calculation
!!        | is to continue normally, with no change in any input
!!        | parameters except possibly TOUT and ITASK.
!!        | (If ITOL, RTOL, and/or ATOL are changed between calls
!!        | with ISTATE = 2, the new values will be used but not
!!        | tested for legality.)
!!      3 | means this is not the first call, and the
!!        | calculation is to continue normally, but with
!!        || a change in input parameters other than
!!        | TOUT and ITASK.  Changes are allowed in
!!        | NEQ, ITOL, RTOL, ATOL, IOPT, LRW, LIW, MF, ML, MU,
!!        | and any of the optional inputs except H0.
!!        | (See IWORK description for ML and MU.)
!!
!! Note:  A preliminary call with TOUT = T is not counted
!! as a first call here, as no initialization or checking of
!! input is done.  (Such a call is sometimes useful for the
!! purpose of outputting the initial conditions.)
!! Thus the first call for which TOUT .ne. T requires
!! ISTATE = 0 or 1 on input.
!!
!! On output, ISTATE has the following values and meanings.
!!
!!  value | description
!!  ----- | ---------------------------------------------------------
!!      0 | or 1  means nothing was done; TOUT = t and
!!        | ISTATE = 0 or 1 on input.
!!      2 | means that the integration was performed successfully.
!!      3 | means that the user-supplied Subroutine RES signalled
!!        | DLSODI to halt the integration and return (IRES = 2).
!!        | Integration as far as T was achieved with no occurrence
!!        | of IRES = 2, but this flag was set on attempting the
!!        | next step.
!!     -1 | means an excessive amount of work (more than MXSTEP
!!        | steps) was done on this call, before completing the
!!        | requested task, but the integration was otherwise
!!        | successful as far as T.  (MXSTEP is an optional input
!!        | and is normally 500.)  To continue, the user may
!!        | simply reset ISTATE to a value .gt. 1 and call again
!!        | (the excess work step counter will be reset to 0).
!!        | In addition, the user may increase MXSTEP to avoid
!!        | this error return (see below on optional inputs).
!!     -2 | means too much accuracy was requested for the precision
!!        | of the machine being used.  This was detected before
!!        | completing the requested task, but the integration
!!        | was successful as far as T.  To continue, the tolerance
!!        | parameters must be reset, and ISTATE must be set
!!        | to 3.  The optional output TOLSF may be used for this
!!        | purpose.  (Note: If this condition is detected before
!!        | taking any steps, then an illegal input return
!!        | (ISTATE = -3) occurs instead.)
!!     -3 | means illegal input was detected, before taking any
!!        | integration steps.  See written message for details.
!!        | Note:  If the solver detects an infinite loop of calls
!!        | to the solver with illegal input, it will cause
!!        | the run to stop.
!!     -4 | means there were repeated error test failures on
!!        | one attempted step, before completing the requested
!!        | task, but the integration was successful as far as T.
!!        | The problem may have a singularity, or the input
!!        | may be inappropriate.
!!     -5 | means there were repeated convergence test failures on
!!        | one attempted step, before completing the requested
!!        | task, but the integration was successful as far as T.
!!        | This may be caused by an inaccurate Jacobian matrix.
!!     -6 | means EWT(i) became zero for some i during the
!!        | integration.  pure relative error control (ATOL(i)=0.0)
!!        | was requested on a variable which has now vanished.
!!        | the integration was successful as far as T.
!!     -7 | means that the user-supplied Subroutine RES set
!!        | its error flag (IRES = 3) despite repeated tries by
!!        | DLSODI to avoid that condition.
!!     -8 | means that ISTATE was 0 on input but DLSODI was unable
!!        | to compute the initial value of dy/dt.  See the
!!        | printed message for details.
!!
!! Note:  Since the normal output value of ISTATE is 2,
!! it does not need to be reset for normal continuation.
!! Similarly, ISTATE (= 3) need not be reset if RES told
!! DLSODI to return because the calling program must change
!! the parameters of the problem.
!! Also, since a negative input value of ISTATE will be
!! regarded as illegal, a negative output value requires the
!! user to change it, and possibly other inputs, before
!! calling the solver again.
!!
!! IOPT
!!
!! : an integer flag to specify whether or not any optional
!! inputs are being used on this call.  Input only.
!! The optional inputs are listed separately below.
!!
!!  IOPT  | description
!!  ----- | ---------------------------------------------------
!!    0   | means no optional inputs are being used.
!!        | Default values will be used in all cases.
!!    1   | means one or more optional inputs are being used.
!!
!! RWORK
!!
!! : a real working array (double precision).
!! The length of RWORK must be at least
!!```text
!!             20 + NYH*(MAXORD + 1) + 3*NEQ + LENWM    where
!!          NYH    = the initial value of NEQ,
!!          MAXORD = 12 (if METH = 1) or 5 (if METH = 2) (unless a
!!                   smaller value is given as an optional input),
!!          LENWM   = NEQ**2 + 2    if MITER is 1 or 2, and
!!          LENWM   = (2*ML+MU+1)*NEQ + 2 if MITER is 4 or 5.
!!```
!!
!! (See MF description for the definition of METH and MITER.)
!! Thus if MAXORD has its default value and NEQ is constant,
!! this length is
!!```text
!!             22 + 16*NEQ + NEQ**2         for MF = 11 or 12,
!!             22 + 17*NEQ + (2*ML+MU)*NEQ  for MF = 14 or 15,
!!             22 +  9*NEQ + NEQ**2         for MF = 21 or 22,
!!             22 + 10*NEQ + (2*ML+MU)*NEQ  for MF = 24 or 25.
!!```
!! The first 20 words of RWORK are reserved for conditional
!! and optional inputs and optional outputs.
!!
!! The following word in RWORK is a conditional input:
!!
!!      RWORK(1) = TCRIT = critical value of t which the solver
!!                 is not to overshoot.  Required if ITASK is
!!                 4 or 5, and ignored otherwise.  (See ITASK.)
!!
!! LRW
!!
!! : the length of the array RWORK, as declared by the user.
!! (This will be checked by the solver.)
!!
!! IWORK
!!
!! : an integer work array.  The length of IWORK must be at least
!! 20 + NEQ .  The first few words of IWORK are used for
!! conditional and optional inputs and optional outputs.
!!
!! The following 2 words in IWORK are conditional inputs:
!!```text
!!      IWORK(1) = ML
!!      IWORK(2) = MU
!!```
!! These are the lower and upper half-bandwidths, respectively, of the
!! matrices in the problem-- the Jacobian dr/dy and the left-hand side
!! matrix A. These half-bandwidths exclude the main diagonal, so the total
!! bandwidth is ML + MU + 1 .
!!
!! The band is defined by the matrix locations (i,j) with i-ML .le. j
!! .le. i+MU.  ML and MU must satisfy  0 .le.  ML,MU  .le. NEQ-1.  These are
!! required if MITER is 4 or 5, and ignored otherwise.
!!
!! ML and MU may in fact be the band parameters for matrices to which
!! dr/dy and A are only approximately equal.
!!
!! LIW
!!
!! : the length of the array IWORK, as declared by the user.
!! (This will be checked by the solver.)
!!
!! Note:  The work arrays must not be altered between calls to DLSODI
!! for the same problem, except possibly for the conditional and
!! optional inputs, and except for the last 3\*NEQ words of RWORK.
!! The latter space is used for internal scratch space, and so is
!! available for use by the user outside DLSODI between calls, if
!! desired (but not for use by RES, ADDA, or JAC).
!!
!! MF
!!
!! : the method flag.  Used only for input.  The legal values of
!! MF are 11, 12, 14, 15, 21, 22, 24, and 25.
!!
!! MF has decimal digits METH and MITER: MF = 10\*METH + MITER.
!!
!! METH indicates the basic linear multistep method:
!!
!!  METH  | description
!!  ----- | ---------------------------------------------------
!!    1   | means the implicit Adams method.
!!    2   | means the method based on Backward
!!        | Differentiation Formulas (BDFs).
!!
!! The BDF method is strongly preferred for stiff
!! problems, while the Adams method is preferred when
!! the problem is not stiff.  If the matrix A(t,y) is
!! nonsingular, stiffness here can be taken to mean that of
!! the explicit ODE system dy/dt = A-inverse \* g.  If A is
!! singular, the concept of stiffness is not well defined.
!!
!! If you do not know whether the problem is stiff, we
!! recommend using METH = 2.  If it is stiff, the advantage
!! of METH = 2 over METH = 1 will be great, while if it is
!! not stiff, the advantage of METH = 1 will be slight.
!! If maximum efficiency is important, some experimentation
!! with METH may be necessary.
!!
!! MITER indicates the corrector iteration method:
!!
!!  MITER | description
!!  ----- | ---------------------------------------------------
!!   1    | means chord iteration with a user-supplied
!!        | full (NEQ by NEQ) Jacobian.
!!   2    | means chord iteration with an internally
!!        | generated (difference quotient) full Jacobian.
!!        | This uses NEQ+1 extra calls to RES per dr/dy
!!        | evaluation.
!!   4    | means chord iteration with a user-supplied
!!        | banded Jacobian.
!!   5    | means chord iteration with an internally
!!        | generated banded Jacobian (using ML+MU+2
!!        | extra calls to RES per dr/dy evaluation).
!!
!! If MITER = 1 or 4, the user must supply a Subroutine JAC
!! (the name is arbitrary) as described above under JAC.
!! For other values of MITER, a dummy argument can be used.
!!-----------------------------------------------------------------------
!!#### Optional Inputs.
!!
!! The following is a list of the optional inputs provided for in the
!! call sequence.  (See also Part 2.)  For each such input variable,
!! this table lists its name as used in this documentation, its
!! location in the call sequence, its meaning, and the default value.
!! the use of any of these inputs requires IOPT = 1, and in that
!! case all of these inputs are examined.  A value of zero for any
!! of these optional inputs will cause the default value to be used.
!! Thus to use a subset of the optional inputs, simply preload
!! locations 5 to 10 in RWORK and IWORK to 0.0 and 0 respectively, and
!! then set those of interest to nonzero values.
!!
!! Name  |  Location |     Meaning and Default Value
!! ----- | --------- | --------------------------------------------------
!! H0    |  RWORK(5) | the step size to be attempted on the first step.
!!       |           | The default value is determined by the solver.
!!       |           |
!! HMAX  |  RWORK(6) | the maximum absolute step size allowed.
!!       |           | The default value is infinite.
!!       |           |
!! HMIN  |  RWORK(7) | the minimum absolute step size allowed.
!!       |           | The default value is 0.  (This lower bound is not
!!       |           | enforced on the final step before reaching TCRIT
!!       |           | when ITASK = 4 or 5.)
!!       |           |
!! MAXORD|  IWORK(5) | the maximum order to be allowed.  The default
!!       |           | value is 12 if METH = 1, and 5 if METH = 2.
!!       |           | If MAXORD exceeds the default value, it will
!!       |           | be reduced to the default value.
!!       |           | If MAXORD is changed during the problem, it may
!!       |           | cause the current order to be reduced.
!!       |           |
!! MXSTEP|  IWORK(6) | maximum number of (internally defined) steps
!!       |           | allowed during one call to the solver.
!!       |           | The default value is 500.
!!       |           |
!! MXHNIL|  IWORK(7) | maximum number of messages printed (per problem)
!!       |           | warning that T + H = T on a step (H = step size).
!!       |           | This must be positive to result in a non-default
!!       |           | value.  The default value is 10.
!!
!!-----------------------------------------------------------------------
!!#### Optional Outputs.
!!
!! As optional additional output from DLSODI, the variables listed
!! below are quantities related to the performance of DLSODI
!! which are available to the user.  These are communicated by way of
!! the work arrays, but also have internal mnemonic names as shown.
!! Except where stated otherwise, all of these outputs are defined
!! on any successful return from DLSODI, and on any return with
!! ISTATE = -1, -2, -4, -5, -6, or -7.  On a return with -3 (illegal
!! input) or -8, they will be unchanged from their existing values
!! (if any), except possibly for TOLSF, LENRW, and LENIW.
!! On any error return, outputs relevant to the error will be defined,
!! as noted below.
!!
!!  Name  | Location  |   Meaning
!!  ----- | --------- | --------------------------------------------------
!!        |           |
!!  HU    |  RWORK(11)| the step size in t last used (successfully).
!!        |           |
!!  HCUR  |  RWORK(12)| the step size to be attempted on the next step.
!!        |           |
!!  TCUR  |  RWORK(13)| the current value of the independent variable
!!        |           | which the solver has actually reached, i.e. the
!!        |           | current internal mesh point in t.  On output, TCUR
!!        |           | will always be at least as far as the argument
!!        |           | T, but may be farther (if interpolation was done).
!!        |           |
!!  TOLSF |  RWORK(14)| a tolerance scale factor, greater than 1.0,
!!        |           | computed when a request for too much accuracy was
!!        |           | detected (ISTATE = -3 if detected at the start of
!!        |           | the problem, ISTATE = -2 otherwise).  If ITOL is
!!        |           | left unaltered but RTOL and ATOL are uniformly
!!        |           | scaled up by a factor of TOLSF for the next call,
!!        |           | then the solver is deemed likely to succeed.
!!        |           | (The user may also ignore TOLSF and alter the
!!        |           | tolerance parameters in any other way appropriate.)
!!        |           |
!!  NST   |  IWORK(11)| the number of steps taken for the problem so far.
!!        |           |
!!  NRE   |  IWORK(12)| the number of residual evaluations (RES calls)
!!        |           | for the problem so far.
!!        |           |
!!  NJE   |  IWORK(13)| the number of Jacobian evaluations (each involving
!!        |           | an evaluation of A and dr/dy) for the problem so
!!        |           | far.  This equals the number of calls to ADDA and
!!        |           | (if MITER = 1 or 4) JAC, and the number of matrix
!!        |           | LU decompositions.
!!        |           |
!!  NQU   |  IWORK(14)| the method order last used (successfully).
!!        |           |
!!  NQCUR |  IWORK(15)| the order to be attempted on the next step.
!!        |           |
!!  IMXER |  IWORK(16)| the index of the component of largest magnitude in
!!        |           | the weighted local error vector ( E(i)/EWT(i) ),
!!        |           | on an error return with ISTATE = -4 or -5.
!!        |           |
!!  LENRW |  IWORK(17)| the length of RWORK actually required.
!!        |           | This is defined on normal returns and on an illegal
!!        |           | input return for insufficient storage.
!!        |           |
!!  LENIW |  IWORK(18)| the length of IWORK actually required.
!!        |           | This is defined on normal returns and on an illegal
!!        |           | input return for insufficient storage.
!!
!! The following two arrays are segments of the RWORK array which
!! may also be of interest to the user as optional outputs.
!! For each array, the table below gives its internal name,
!! its base address in RWORK, and its description.
!!
!!  Name  | Base Address  | Description
!!  ----- | ------------- | -----------------------------------------------
!!  YH    |  21           |  the Nordsieck history array, of size NYH by
!!        |               |  (NQCUR + 1), where NYH is the initial value
!!        |               |  of NEQ.  For j = 0,1,...,NQCUR, column j+1
!!        |               |  of YH contains HCUR\*\*j/factorial(j) times
!!        |               |  the j-th derivative of the interpolating
!!        |               |  polynomial currently representing the solution,
!!        |               |  evaluated at t = TCUR.
!!        |               |
!!  ACOR  |   LENRW-NEQ+1 |  array of size NEQ used for the accumulated
!!        |               |  corrections on each step, scaled on output to
!!        |               |  represent the estimated local error in y on the
!!        |               |  last step. This is the vector E in the descrip-
!!        |               |  tion of the error control.  It is defined only
!!        |               |  on a return from DLSODI with ISTATE = 2.
!!
!!-----------------------------------------------------------------------
!!### Part 2.  Other Routines Callable.
!!
!! The following are optional calls which the user may make to
!! gain additional capabilities in conjunction with DLSODI.
!! (The routines XSETUN and XSETF are designed to conform to the
!! SLATEC error handling package.)
!!
!!  Form of Call               | Function
!!  -------------------------- | -------------------------------------------
!!   CALL XSETUN(LUN)          | Set the logical unit number, LUN, for
!!                             | output of messages from DLSODI, if
!!                             | the default is not desired.
!!                             | The default value of LUN is 6.
!!                             |
!!   CALL XSETF(MFLAG)         | Set a flag to control the printing of
!!                             | messages by DLSODI.
!!                             | MFLAG = 0 means do not print. (Danger:
!!                             | This risks losing valuable information.)
!!                             | MFLAG = 1 means print (the default).
!!                             |
!!                             | Either of the above calls may be made at
!!                             | any time and will take effect immediately.
!!                             |
!!   CALL DSRCOM(RSAV,ISAV,JOB)| saves and restores the contents of
!!                             | the internal Common blocks used by
!!                             | DLSODI (see Part 3 below).
!!                             | RSAV must be a real array of length 218
!!                             | or more, and ISAV must be an integer
!!                             | array of length 37 or more.
!!                             |     JOB=1 means save Common into RSAV/ISAV.
!!                             |     JOB=2 means restore Common from RSAV/ISAV.
!!                             |
!!                             | DSRCOM is useful if one is
!!                             | interrupting a run and restarting
!!                             | later, or alternating between two or
!!                             | more problems solved with DLSODI.
!!                             |
!!   CALL DINTDY(,,,,,)        | Provide derivatives of y, of various
!!        (see below)          | orders, at a specified point t, if
!!                             | desired.  It may be called only after
!!                             | a successful return from DLSODI.
!!
!! The detailed instructions for using DINTDY are as follows.
!!
!!#### The form of the call is:
!!```fortran
!!   CALL DINTDY (T, K, RWORK(21), NYH, DKY, IFLAG)
!!```
!!#### The input parameters are:
!!
!! T
!!
!! : value of independent variable where answers are desired
!! (normally the same as the T last returned by DLSODI).
!! For valid results, T must lie between TCUR - HU and TCUR.
!! (See optional outputs for TCUR and HU.)
!!
!! K
!!
!! : integer order of the derivative desired.  K must satisfy
!! 0 .le. K .le. NQCUR, where NQCUR is the current order
!! (see optional outputs).  The capability corresponding
!! to K = 0, i.e. computing y(T), is already provided
!! by DLSODI directly.  Since NQCUR .ge. 1, the first
!! derivative dy/dt is always available with DINTDY.
!!
!! RWORK(21)
!!
!! : the base address of the history array YH.
!!
!! NYH
!!
!! : column length of YH, equal to the initial value of NEQ.
!!
!!#### The output parameters are:
!!
!! DKY
!!
!! : a real array of length NEQ containing the computed value
!! of the K-th derivative of y(t).
!!
!! IFLAG
!!
!! : integer flag, returned as 0 if K and T were legal,
!! -1 if K was illegal, and -2 if T was illegal.
!! On an error return, a message is also written.
!!-----------------------------------------------------------------------
!!### Part 3.  Save and Restore Program State
!!
!! If the solution of a given problem by DLSODI is to be interrupted
!! and then later continued, such as when restarting an interrupted run
!! or alternating between two or more problems, the user should save,
!! following the return from the last DLSODI call prior to the
!! interruption, the contents of the call sequence variables and the
!! internal state values, and later restore these values before the
!! next DLSODI call for that problem.  To save and restore the values
!! use Subroutine DSRCOM (see Part 2 above).
!!
!!-----------------------------------------------------------------------
!!### Part 4.  Optionally Replaceable Solver Routines.
!!
!! Below are descriptions of two routines in the DLSODI package which
!! relate to the measurement of errors.  Either routine can be
!! replaced by a user-supplied version, if desired.  However, since such
!! a replacement may have a major impact on performance, it should be
!! done only when absolutely necessary, and only with great caution.
!! (Note: The means by which the package version of a routine is
!! superseded by the user's version may be system-dependent.)
!!
!!#### (a) DEWSET()
!! The following subroutine is called just before each internal
!! integration step, and sets the array of error weights, EWT, as
!! described under ITOL/RTOL/ATOL above:
!!     SUBROUTINE DEWSET (NEQ, ITOL, RTOL, ATOL, YCUR, EWT)
!! where NEQ, ITOL, RTOL, and ATOL are as in the DLSODI call sequence,
!! YCUR contains the current dependent variable vector, and
!! EWT is the array of weights set by DEWSET.
!!
!! If the user supplies this subroutine, it must return in EWT(i)
!! (i = 1,...,NEQ) a positive quantity suitable for comparing errors
!! in y(i) to.  The EWT array returned by DEWSET is passed to the DVNORM
!! routine (see below), and also used by DLSODI in the computation
!! of the optional output IMXER, the diagonal Jacobian approximation,
!! and the increments for difference quotient Jacobians.
!!
!! In the user-supplied version of DEWSET, it may be desirable to use
!! the current values of derivatives of y.  Derivatives up to order NQ
!! are available from the history array YH, described above under
!! optional outputs.  In DEWSET, YH is identical to the YCUR array,
!! extended to NQ + 1 columns with a column length of NYH and scale
!! factors of H\*\*j/factorial(j).  On the first call for the problem,
!! given by NST = 0, NQ is 1 and H is temporarily set to 1.0.
!! NYH is the initial value of NEQ.  The quantities NQ, H, and NST
!! can be obtained by including in DEWSET the statements:
!!```fortran
!!     DOUBLE PRECISION RLS
!!     COMMON /DLS001/ RLS(218),ILS(37)
!!     NQ = ILS(33)
!!     NST = ILS(34)
!!     H = RLS(212)
!!```
!! Thus, for example, the current value of dy/dt can be obtained as
!! YCUR(NYH+i)/H  (i=1,...,NEQ)  (and the division by H is
!! unnecessary when NST = 0).
!!
!!#### (b) DVNORM()
!! The following is a real function routine which computes the weighted
!! root-mean-square norm of a vector v:
!!```text
!!     D = DVNORM (N, V, W)
!! where:
!!   N = the length of the vector,
!!   V = real array of length N containing the vector,
!!   W = real array of length N containing weights,
!!   D = SQRT( (1/N) * sum(V(i)*W(i))**2 ).
!!```
!! DVNORM is called with N = NEQ and with W(i) = 1.0/EWT(i), where
!! EWT is as set by Subroutine DEWSET.
!!
!! If the user supplies this function, it should return a non-negative
!! value of DVNORM suitable for use in the error control in DLSODI.
!! None of the arguments should be altered by DVNORM.
!! For example, a user-supplied DVNORM routine might:
!!
!!  - substitute a max-norm of (V(i)\*W(i)) for the RMS-norm, or
!!  - ignore some components of V in the norm, with the effect of
!!    suppressing the error control on those components of y.
!!
!!-----------------------------------------------------------------------
!!### Pedigree:
!!
!! DLSODI is a derived from the 18 November 2003 version of
!! "DLSODI: Livermore Solver for Ordinary Differential Equations
!! (implicit form)".
!!
!!-----------------------------------------------------------------------
!!
!! Reference:
!!
!!     Alan C. Hindmarsh,  ODEPACK, A Systematized Collection of ODE
!!     Solvers, in Scientific Computing, R. S. Stepleman et al. (Eds.),
!!     North-Holland, Amsterdam, 1983, pp. 55-64.
!!-----------------------------------------------------------------------
!! Authors:
!!```text
!!      Alan C. Hindmarsh and Jeffrey F. Painter
!!      Center for Applied Scientific Computing, L-561
!!      Lawrence Livermore National Laboratory
!!      Livermore, CA 94551
!!```
! -----------------------------------------------------------------------
! ### REVISION HISTORY  (YYYYMMDD)
!  19800424  DATE WRITTEN
!  19800519  Corrected access of YH on forced order reduction;
!            numerous corrections to prologues and other comments.
!  19800617  In main driver, added loading of SQRT(UROUND) in RWORK;
!            minor corrections to main prologue.
!  19800903  Corrected ISTATE logic; minor changes in prologue.
!  19800923  Added zero initialization of HU and NQU.
!  19801028  Reorganized RES calls in AINVG, STODI, and PREPJI;
!            in LSODI, corrected NRE increment and reset LDY0 at 580;
!            numerous corrections to main prologue.
!  19801218  Revised XERRWD routine; minor corrections to main prologue.
!  19810330  Added Common block /LSI001/; use LSODE's INTDY and SOLSY;
!            minor corrections to XERRWD and error message at 604;
!            minor corrections to declarations; corrections to prologues.
!  19810818  Numerous revisions: replaced EWT by 1/EWT; used flags
!            JCUR, ICF, IERPJ, IERSL between STODI and subordinates;
!            added tuning parameters CCMAX, MAXCOR, MSBP, MXNCF;
!            reorganized returns from STODI; reorganized type decls.;
!            fixed message length in XERRWD; changed default LUNIT to 6;
!            changed Common lengths; changed comments throughout.
!  19820906  Corrected use of ABS(H) in STODI; minor comment fixes.
!  19830510  Numerous revisions: revised diff. quotient increment;
!            eliminated block /LSI001/, using IERPJ flag;
!            revised STODI logic after PJAC return;
!            revised tuning of H change and step attempts in STODI;
!            corrections to main prologue and internal comments.
!  19870330  Major update: corrected comments throughout;
!            removed TRET from Common; rewrote EWSET with 4 loops;
!            fixed t test in INTDY; added Cray directives in STODI;
!            in STODI, fixed DELP init. and logic around PJAC call;
!            combined routines to save/restore Common;
!            passed LEVEL = 0 in error message calls (except run abort).
!  20010425  Major update: convert source lines to upper case;
!            added *DECK lines; changed from 1 to * in dummy dimensions;
!            changed names R1MACH/D1MACH to RUMACH/DUMACH;
!            renamed routines for uniqueness across single/double prec.;
!            converted intrinsic names to generic form;
!            removed ILLIN and NTREP (data loaded) from Common;
!            removed all 'own' variables from Common;
!            changed error messages to quoted strings;
!            replaced XERRWV/XERRWD with 1993 revised version;
!            converted prologues, comments, error messages to mixed case;
!            converted arithmetic IF statements to logical IF statements;
!            numerous corrections to prologues and internal comments.
!  20010507  Converted single precision source to double precision.
!  20020502  Corrected declarations in descriptions of user routines.
!  20031105  Restored 'own' variables to Common block, to enable
!            interrupt/restart feature.
!  20031112  Added SAVE statements for data-loaded constants.
!  20031117  Changed internal names NRE, LSAVR to NFE, LSAVF resp.
!
!-------------------------------------------------------------------------
!  Other routines in the DLSODI package.
!
!  In addition to Subroutine DLSODI, the DLSODI package includes the
!  following subroutines and function routines:
!   DAINVG   computes the initial value of the vector
!              dy/dt = A-inverse * g
!   DINTDY   computes an interpolated value of the y vector at t = TOUT.
!   DSTODI   is the core integrator, which does one step of the
!            integration and the associated error control.
!   DCFODE   sets all method coefficients and test constants.
!   DPREPJI  computes and preprocesses the Jacobian matrix
!            and the Newton iteration matrix P.
!   DSOLSY   manages solution of linear system in chord iteration.
!   DEWSET   sets the error weight vector EWT before each step.
!   DVNORM   computes the weighted RMS-norm of a vector.
!   DSRCOM   is a user-callable routine to save and restore
!            the contents of the internal Common blocks.
!   DGEFA and DGESL   are routines from LINPACK for solving full
!            systems of linear algebraic equations.
!   DGBFA and DGBSL   are routines from LINPACK for solving banded
!            linear systems.
!   XERRWD, XSETUN, XSETF, and IXSAV handle the printing of all
!            error messages and warnings.  XERRWD is machine-dependent.
!  Note:  DVNORM, and IXSAV are function routines.
!  All the others are subroutines.
!
!!-----------------------------------------------------------------------
recursive subroutine dlsodi(me,Neq,Y,Ydoti,T,Tout,Itol,Rtol,Atol,Itask,Istate,Iopt,Rwork,Lrw,Iwork,Liw,Mf)
    class(odepack_class), intent(inout) :: me   !! the solver state
    logical :: first_step   !! the first step of the problem (ISTATE = 1)
    real(wp), intent(in) :: Atol(*)
    real(wp), intent(in) :: Rtol(*)
    real(wp) :: Y(*)
    real(wp) :: Ydoti(*)
    real(wp) :: atoli, ayi, big, ewti, h0, hmax, hmx, rh, rtoli, size, sum, tcrit, tdist, tnext, tol, tolsf, tp, w0
    integer :: i, i1, i2, ier, iflag, imxer, ires, kgo, leniw, lenrw, lenwm, lp, lyd0, ml, mu
    logical :: ihit
    integer, intent(in) :: Iopt
    integer, intent(inout) :: Istate
    integer, intent(in) :: Itask
    integer, intent(in) :: Itol
    integer, intent(in) :: Liw
    integer, intent(in) :: Lrw
    integer, intent(in) :: Mf
    integer,intent(inout) :: Iwork(Liw)
    integer, parameter :: mord(2) = [12, 5]   !! default maximum orders (Adams, BDF)
    character(60) :: msg
    integer, parameter :: mxhnl0 = 10, mxstp0 = 500   !! default MXHNIL, MXSTEP
    integer :: Neq(*)
    real(wp), intent(inout) :: Rwork(Lrw)
    real(wp), intent(inout) :: T
    real(wp), intent(in) :: Tout
    !
    ! -----------------------------------------------------------------------
    !  The following internal Common block contains
    !  (a) variables which are local to any subroutine but whose values must
    !      be preserved between calls to the routine ("own" variables), and
    !  (b) variables which are communicated between subroutines.
    !  The block DLS001 is declared in subroutines DLSODI, DINTDY, DSTODI,
    !  DPREPJI, and DSOLSY.
    !  Groups of variables are replaced by dummy arrays in the Common
    !  declarations in routines where those variables are not used.
    ! -----------------------------------------------------------------------
    !
    ihit = .false.
    ! -----------------------------------------------------------------------
    !  Block A.
    !  This code block is executed on every call.
    !  It tests ISTATE and ITASK for legality and branches appropriately.
    !  If ISTATE .gt. 1 but the flag INIT shows that initialization has
    !  not yet been done, an error return occurs.
    !  If ISTATE = 0 or 1 and TOUT = T, return immediately.
    ! -----------------------------------------------------------------------
    first_step = .false.
    if ( Istate<0 .or. Istate>3 ) then
        ! -----------------------------------------------------------------------
        !  Block I.
        !  The following block handles all error returns due to illegal input
        !  (ISTATE = -3), as detected before calling the core integrator.
        !  First the error message routine is called.  If the illegal input
        !  is a negative ISTATE, the run is aborted (apparent infinite loop).
        ! -----------------------------------------------------------------------
        msg = 'DLSODI-  ISTATE (=I1) illegal.'
        call me%xerrwd(msg,30,1,0,1,Istate,0,0,0.0_wp,0.0_wp)
        if ( Istate>=0 ) then
            call illegal_input()
            return
        endif
        !
        msg = 'DLSODI-  Run aborted.. apparent infinite loop.    '
        call me%xerrwd(msg,50,303,2,0,0,0,0,0.0_wp,0.0_wp)
        return
    else
        if ( Itask<1 .or. Itask>5 ) then
            msg = 'DLSODI-  ITASK (=I1) illegal. '
            call me%xerrwd(msg,30,2,0,1,Itask,0,0,0.0_wp,0.0_wp)
            call illegal_input()
            return
        else
            if ( Istate<=1 ) then
                me%dls1%init = 0
                if ( Tout==T ) return
            elseif ( me%dls1%init==0 ) then
                msg = 'DLSODI-  ISTATE .gt. 1 but DLSODI not initialized.'
                call me%xerrwd(msg,50,3,0,0,0,0,0,0.0_wp,0.0_wp)
                call illegal_input()
                return
            endif
            if ( Istate/=2 ) then   ! (ISTATE = 2: skip to the stop conditions, Block D)
                ! -----------------------------------------------------------------------
                !  Block B.
                !  The next code block is executed for the initial call (ISTATE = 0 or 1)
                !  or for a continuation call with parameter changes (ISTATE = 3).
                !  It contains checking of all inputs and various initializations.
                !
                !  First check legality of the non-optional inputs NEQ, ITOL, IOPT,
                !  MF, ML, and MU.
                ! -----------------------------------------------------------------------
                if ( Neq(1)<=0 ) then
                    msg = 'DLSODI-  NEQ (=I1) .lt. 1     '
                    call me%xerrwd(msg,30,4,0,1,Neq(1),0,0,0.0_wp,0.0_wp)
                    call illegal_input()
                    return
                else
                    if ( Istate>1 ) then
                        if ( Neq(1)>me%dls1%n ) then
                            msg = 'DLSODI-  ISTATE = 3 and NEQ increased (I1 to I2). '
                            call me%xerrwd(msg,50,5,0,2,me%dls1%n,Neq(1),0,0.0_wp,0.0_wp)
                            call illegal_input()
                            return
                        endif
                    endif
                    me%dls1%n = Neq(1)
                    if ( Itol<1 .or. Itol>4 ) then
                        msg = 'DLSODI-  ITOL (=I1) illegal.  '
                        call me%xerrwd(msg,30,6,0,1,Itol,0,0,0.0_wp,0.0_wp)
                        call illegal_input()
                        return
                    elseif ( Iopt<0 .or. Iopt>1 ) then
                        msg = 'DLSODI-  IOPT (=I1) illegal.  '
                        call me%xerrwd(msg,30,7,0,1,Iopt,0,0,0.0_wp,0.0_wp)
                        call illegal_input()
                        return
                    else
                        me%dls1%meth = Mf/10
                        me%dls1%miter = Mf - 10*me%dls1%meth
                        if ( me%dls1%meth<1 .or. me%dls1%meth>2 ) then
                            call mf_illegal()
                            return
                        endif
                        if ( me%dls1%miter<=0 .or. me%dls1%miter>5 ) then
                            call mf_illegal()
                            return
                        endif
                        if ( me%dls1%miter==3 ) then
                            call mf_illegal()
                            return
                        endif
                        if ( me%dls1%miter>=3 ) then
                            ml = Iwork(1)
                            mu = Iwork(2)
                            if ( ml<0 .or. ml>=me%dls1%n ) then
                                msg = 'DLSODI-  ML(=I1) illegal: .lt. 0 or .ge. NEQ(=I2) '
                                call me%xerrwd(msg,50,9,0,2,ml,Neq(1),0,0.0_wp,0.0_wp)
                                call illegal_input()
                                return
                            elseif ( mu<0 .or. mu>=me%dls1%n ) then
                                msg = 'DLSODI-  MU(=I1) illegal: .lt. 0 or .ge. NEQ(=I2) '
                                call me%xerrwd(msg,50,10,0,2,mu,Neq(1),0,0.0_wp,0.0_wp)
                                call illegal_input()
                                return
                            endif
                        endif
                        !  Next process and check the optional inputs. --------------------------
                        if ( Iopt==1 ) then
                            me%dls1%maxord = Iwork(5)
                            if ( me%dls1%maxord<0 ) then
                                msg = 'DLSODI-  MAXORD (=I1) .lt. 0  '
                                call me%xerrwd(msg,30,11,0,1,me%dls1%maxord,0,0,0.0_wp,0.0_wp)
                                call illegal_input()
                                return
                            else
                                if ( me%dls1%maxord==0 ) me%dls1%maxord = 100
                                me%dls1%maxord = min(me%dls1%maxord,mord(me%dls1%meth))
                                me%dls1%mxstep = Iwork(6)
                                if ( me%dls1%mxstep<0 ) then
                                    msg = 'DLSODI-  MXSTEP (=I1) .lt. 0  '
                                    call me%xerrwd(msg,30,12,0,1,me%dls1%mxstep,0,0,0.0_wp,0.0_wp)
                                    call illegal_input()
                                    return
                                else
                                    if ( me%dls1%mxstep==0 ) me%dls1%mxstep = mxstp0
                                    me%dls1%mxhnil = Iwork(7)
                                    if ( me%dls1%mxhnil<0 ) then
                                        msg = 'DLSODI-  MXHNIL (=I1) .lt. 0  '
                                        call me%xerrwd(msg,30,13,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                                        call illegal_input()
                                        return
                                    else
                                        if ( me%dls1%mxhnil==0 ) me%dls1%mxhnil = mxhnl0
                                        if ( Istate<=1 ) then
                                            h0 = Rwork(5)
                                            if ( (Tout-T)*h0<0.0_wp ) then
                                                msg = 'DLSODI-  TOUT (=R1) behind T (=R2)      '
                                                call me%xerrwd(msg,40,14,0,0,0,0,2,Tout,T)
                                                msg = '      Integration direction is given by H0 (=R1)  '
                                                call me%xerrwd(msg,50,14,0,0,0,0,1,h0,0.0_wp)
                                                call illegal_input()
                                                return
                                            endif
                                        endif
                                        hmax = Rwork(6)
                                        if ( hmax<0.0_wp ) then
                                            msg = 'DLSODI-  HMAX (=R1) .lt. 0.0  '
                                            call me%xerrwd(msg,30,15,0,0,0,0,1,hmax,0.0_wp)
                                            call illegal_input()
                                            return
                                        else
                                            me%dls1%hmxi = 0.0_wp
                                            if ( hmax>0.0_wp ) me%dls1%hmxi = 1.0_wp/hmax
                                            me%dls1%hmin = Rwork(7)
                                            if ( me%dls1%hmin<0.0_wp ) then
                                                msg = 'DLSODI-  HMIN (=R1) .lt. 0.0  '
                                                call me%xerrwd(msg,30,16,0,0,0,0,1,me%dls1%hmin,0.0_wp)
                                                call illegal_input()
                                                return
                                            endif
                                        endif
                                    endif
                                endif
                            endif
                        else
                            me%dls1%maxord = mord(me%dls1%meth)
                            me%dls1%mxstep = mxstp0
                            me%dls1%mxhnil = mxhnl0
                            if ( Istate<=1 ) h0 = 0.0_wp
                            me%dls1%hmxi = 0.0_wp
                            me%dls1%hmin = 0.0_wp
                        endif
                        ! -----------------------------------------------------------------------
                        !  Set work array pointers and check lengths LRW and LIW.
                        !  Pointers to segments of RWORK and IWORK are named by prefixing L to
                        !  the name of the segment.  E.g., the segment YH starts at RWORK(LYH).
                        !  Segments of RWORK (in order) are denoted YH, WM, EWT, SAVR, ACOR.
                        ! -----------------------------------------------------------------------
                        me%dls1%lyh = 21
                        if ( Istate<=1 ) me%dls1%nyh = me%dls1%n
                        me%dls1%lwm = me%dls1%lyh + (me%dls1%maxord+1)*me%dls1%nyh

                        lenwm = 0
                        if ( me%dls1%miter<=2 ) lenwm = me%dls1%n*me%dls1%n + 2
                        if ( me%dls1%miter>=4 ) lenwm = (2*ml+mu+1)*me%dls1%n + 2

                        me%dls1%lewt = me%dls1%lwm + lenwm
                        me%dls1%lsavf = me%dls1%lewt + me%dls1%n
                        me%dls1%lacor = me%dls1%lsavf + me%dls1%n
                        lenrw = me%dls1%lacor + me%dls1%n - 1
                        Iwork(17) = lenrw
                        me%dls1%liwm = 1
                        leniw = 20 + me%dls1%n
                        Iwork(18) = leniw
                        if ( lenrw>Lrw ) then
                            msg = 'DLSODI-  RWORK length needed, LENRW (=I1), exceeds LRW (=I2)'
                            call me%xerrwd(msg,60,17,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
                            call illegal_input()
                            return
                        elseif ( leniw>Liw ) then
                            msg = 'DLSODI-  IWORK length needed, LENIW (=I1), exceeds LIW (=I2)'
                            call me%xerrwd(msg,60,18,0,2,leniw,Liw,0,0.0_wp,0.0_wp)
                            call illegal_input()
                            return
                        else
                            !  Check RTOL and ATOL for legality. ------------------------------------
                            rtoli = Rtol(1)
                            atoli = Atol(1)
                            do i = 1, me%dls1%n
                                if ( Itol>=3 ) rtoli = Rtol(i)
                                if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
                                if ( rtoli<0.0_wp ) then
                                    msg = 'DLSODI-  RTOL(=I1) is R1 .lt. 0.0       '
                                    call me%xerrwd(msg,40,19,0,1,i,0,1,rtoli,0.0_wp)
                                    call illegal_input()
                                    return
                                elseif ( atoli<0.0_wp ) then
                                    msg = 'DLSODI-  ATOL(=I1) is R1 .lt. 0.0       '
                                    call me%xerrwd(msg,40,20,0,1,i,0,1,atoli,0.0_wp)
                                    call illegal_input()
                                    return
                                endif
                            enddo
                            if ( Istate<=1 ) then
                                ! -----------------------------------------------------------------------
                                !  Block C.
                                !  The next block is for the initial call only (ISTATE = 0 or 1).
                                !  It contains all remaining initializations, the call to DAINVG
                                !  (if ISTATE = 1), and the calculation of the initial step size.
                                !  The error weights in EWT are inverted after being loaded.
                                ! -----------------------------------------------------------------------
                                me%dls1%uround = epsilon(0.0_wp)
                                me%dls1%tn = T
                                if ( Itask==4 .or. Itask==5 ) then
                                    tcrit = Rwork(1)
                                    if ( (tcrit-Tout)*(Tout-T)<0.0_wp ) then
                                        call tcrit_behind_tout()
                                        return
                                    endif
                                    if ( h0/=0.0_wp .and. (T+h0-tcrit)*h0>0.0_wp ) h0 = tcrit - T
                                endif
                                me%dls1%jstart = 0
                                Rwork(me%dls1%lwm) = sqrt(me%dls1%uround)
                                me%dls1%nhnil = 0
                                me%dls1%nst = 0
                                me%dls1%nfe = 0
                                me%dls1%nje = 0
                                me%dls1%nslast = 0
                                me%dls1%hu = 0.0_wp
                                me%dls1%nqu = 0
                                me%dls1%ccmax = 0.3_wp
                                me%dls1%maxcor = 3
                                me%dls1%msbp = 20
                                me%dls1%mxncf = 10
                                !  Compute initial dy/dt, if necessary, and load it and initial Y into YH
                                lyd0 = me%dls1%lyh + me%dls1%nyh
                                lp = me%dls1%lwm + 1
                                if ( Istate==1 ) then
                                    !  Initial dy/dt was supplied.  Load into YH (LYD0 points to YH(*,2).). -
                                    do i = 1, me%dls1%n
                                        Rwork(i+me%dls1%lyh-1) = Y(i)
                                        Rwork(i+lyd0-1) = Ydoti(i)
                                    enddo
                                else
                                    !  DLSODI must compute initial dy/dt (LYD0 points to YH(*,2)). ----------

                                    call dainvg(me,Neq,T,Y,Rwork(lyd0),me%dls1%miter,ml,mu,Rwork(lp),Iwork(21),ier)
                                    me%dls1%nfe = me%dls1%nfe + 1
                                    if ( ier<0 ) then
                                        !  DAINVG failed because matrix A was singular. -------------------------
                                        ier = -ier
                                        msg = 'DLSODI- Attempt to initialize dy/dt failed:  Matrix A is    '
                                        call me%xerrwd(msg,60,207,0,0,0,0,0,0.0_wp,0.0_wp)
                                        msg = '      singular.  DGEFA or DGBFA returned INFO = I1'
                                        call me%xerrwd(msg,50,207,0,1,ier,0,0,0.0_wp,0.0_wp)
                                        Istate = -8
                                        return
                                    elseif ( ier>0 ) then
                                        !  DAINVG failed because RES set IRES to 2 or 3. ------------------------
                                        msg = 'DLSODI-  Attempt to initialize dy/dt failed       '
                                        call me%xerrwd(msg,50,208,0,0,0,0,0,0.0_wp,0.0_wp)
                                        msg = '      because residual routine set its error flag '
                                        call me%xerrwd(msg,50,208,0,0,0,0,0,0.0_wp,0.0_wp)
                                        msg = '      to IRES = (I1)'
                                        call me%xerrwd(msg,20,208,0,1,ier,0,0,0.0_wp,0.0_wp)
                                        Istate = -8
                                        return
                                    else
                                        do i = 1, me%dls1%n
                                            Rwork(i+me%dls1%lyh-1) = Y(i)
                                        enddo
                                    endif
                                endif
                                !  Load and invert the EWT array.  (H is temporarily set to 1.0.) -------
                                me%dls1%nq = 1
                                me%dls1%h = 1.0_wp
                                call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                                do i = 1, me%dls1%n
                                    if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                                        ewti = Rwork(me%dls1%lewt+i-1)
                                        msg = 'DLSODI-  EWT(I1) is R1 .le. 0.0         '
                                        call me%xerrwd(msg,40,21,0,1,i,0,1,ewti,0.0_wp)
                                        call illegal_input()
                                        return
                                    else
                                        Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                                    endif
                                enddo
                                ! -----------------------------------------------------------------------
                                !  The coding below computes the step size, H0, to be attempted on the
                                !  first step, unless the user has supplied a value for this.
                                !  First check that TOUT - T differs significantly from zero.
                                !  A scalar tolerance quantity TOL is computed, as MAX(RTOL(i))
                                !  if this is positive, or MAX(ATOL(i)/ABS(Y(i))) otherwise, adjusted
                                !  so as to be between 100*UROUND and 1.0E-3.
                                !  Then the computed value H0 is given by..
                                !                                       NEQ
                                !    H0**2 = TOL / ( w0**-2 + (1/NEQ) * Sum ( YDOT(i)/ywt(i) )**2  )
                                !                                        1
                                !  where   w0      = MAX ( ABS(T), ABS(TOUT) ),
                                !          YDOT(i) = i-th component of initial value of dy/dt,
                                !          ywt(i)  = EWT(i)/TOL  (a weight for y(i)).
                                !  The sign of H0 is inferred from the initial values of TOUT and T.
                                ! -----------------------------------------------------------------------
                                if ( h0==0.0_wp ) then
                                    tdist = abs(Tout-T)
                                    w0 = max(abs(T),abs(Tout))
                                    if ( tdist<2.0_wp*me%dls1%uround*w0 ) then
                                        msg = 'DLSODI-  TOUT(=R1) too close to T(=R2) to start integration.'
                                        call me%xerrwd(msg,60,22,0,0,0,0,2,Tout,T)
                                        call illegal_input()
                                        return
                                    else
                                        tol = Rtol(1)
                                        if ( Itol>2 ) then
                                            do i = 1, me%dls1%n
                                                tol = max(tol,Rtol(i))
                                            enddo
                                        endif
                                        if ( tol<=0.0_wp ) then
                                            atoli = Atol(1)
                                            do i = 1, me%dls1%n
                                                if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
                                                ayi = abs(Y(i))
                                                if ( ayi/=0.0_wp ) tol = max(tol,atoli/ayi)
                                            enddo
                                        endif
                                        tol = max(tol,100.0_wp*me%dls1%uround)
                                        tol = min(tol,0.001_wp)
                                        sum = dvnorm(me%dls1%n,Rwork(lyd0),Rwork(me%dls1%lewt))
                                        sum = 1.0_wp/(tol*w0*w0) + tol*sum**2
                                        h0 = 1.0_wp/sqrt(sum)
                                        h0 = min(h0,tdist)
                                        h0 = sign(h0,Tout-T)
                                    endif
                                endif
                                !  Adjust H0 if necessary to meet HMAX bound. ---------------------------
                                rh = abs(h0)*me%dls1%hmxi
                                if ( rh>1.0_wp ) h0 = h0/rh
                                !  Load H with H0 and scale YH(*,2) by H0. ------------------------------
                                me%dls1%h = h0
                                do i = 1, me%dls1%n
                                    Rwork(i+lyd0-1) = h0*Rwork(i+lyd0-1)
                                enddo
                                first_step = .true.   ! (skip Block D, and the EWT update before the first step)
                            else
                                !  If ISTATE = 3, set flag to signal parameter changes to DSTODI. -------
                                me%dls1%jstart = -1
                                if ( me%dls1%nq>me%dls1%maxord ) then
                                    !  MAXORD was reduced below NQ.  Copy YH(*,MAXORD+2) into YDOTI.---------
                                    do i = 1, me%dls1%n
                                        Ydoti(i) = Rwork(i+me%dls1%lwm-1)
                                    enddo
                                endif
                                !  Reload WM(1) = RWORK(lWM), since lWM may have changed. ---------------
                                Rwork(me%dls1%lwm) = sqrt(me%dls1%uround)
                                if ( me%dls1%n/=me%dls1%nyh ) then
                                    !  NEQ was reduced.  Zero part of YH to avoid undefined references. -----
                                    i1 = me%dls1%lyh + me%dls1%l*me%dls1%nyh
                                    i2 = me%dls1%lyh + (me%dls1%maxord+1)*me%dls1%nyh - 1
                                    if ( i1<=i2 ) then
                                        do i = i1, i2
                                            Rwork(i) = 0.0_wp
                                        enddo
                                    endif
                                endif
                            endif
                        endif
                    endif
                endif
            endif   ! (ISTATE /= 2)
        endif
        ! -----------------------------------------------------------------------
        !  Block D.
        !  The next code block is for continuation calls only (ISTATE = 2 or 3)
        !  and is to check stop conditions before taking a step.
        ! -----------------------------------------------------------------------
        if ( .not.first_step ) then
            BLOCKD: block
                me%dls1%nslast = me%dls1%nst
                select case (Itask)
                case (2)
                    exit BLOCKD
                case (3)
                    tp = me%dls1%tn - me%dls1%hu*(1.0_wp+100.0_wp*me%dls1%uround)
                    if ( (tp-Tout)*me%dls1%h>0.0_wp ) then
                        msg = 'DLSODI-  ITASK = I1 and TOUT (=R1) behind TCUR - HU (= R2)  '
                        call me%xerrwd(msg,60,23,0,1,Itask,0,2,Tout,tp)
                        call illegal_input()
                        return
                    else
                        if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
                            call return_at_tn()
                            return
                        endif
                        exit BLOCKD
                    endif
                case (4)
                    tcrit = Rwork(1)
                    if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                        call tcrit_behind_tcur()
                        return
                    endif
                    if ( (tcrit-Tout)*me%dls1%h<0.0_wp ) then
                        call tcrit_behind_tout()
                        return
                    endif
                    if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
                        call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                        if ( iflag/=0 ) then
                            call trouble_in_dintdy()
                            return
                        endif
                        T = Tout
                        call return_ok()
                        return
                    endif
                case (5)
                    tcrit = Rwork(1)
                    if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                        call tcrit_behind_tcur()
                        return
                    endif
                case default
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) exit BLOCKD
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    if ( iflag/=0 ) then
                        call trouble_in_dintdy()
                        return
                    endif
                    T = Tout
                    call return_ok()
                    return
                endselect
                hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                if ( ihit ) then
                    call return_at_tn()
                    return
                endif
                tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                    me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                    if ( Istate==2 ) me%dls1%jstart = -2
                endif
            end block BLOCKD
        endif   ! (.not.first_step)
    endif
    ! -----------------------------------------------------------------------
    !  Block E.
    !  The next block is normally executed for all calls and contains
    !  the call to the one-step core integrator DSTODI.
    !
    !  This is a looping point for the integration steps.
    !
    !  First check for too many steps being taken, update EWT (if not at
    !  start of problem), check for too much accuracy being requested, and
    !  check for H below the roundoff level in T.
    ! -----------------------------------------------------------------------
    STEP: do
        if ( .not.first_step ) then
            if ( (me%dls1%nst-me%dls1%nslast)>=me%dls1%mxstep ) then
                ! -----------------------------------------------------------------------
                !  Block H.
                !  The following block handles all unsuccessful returns other than
                !  those for illegal input.  First the error message routine is called.
                !  If there was an error test or convergence test failure, IMXER is set.
                !  Then Y is loaded from YH and T is set to TN.
                !  The optional outputs are loaded into the work arrays before returning.
                ! -----------------------------------------------------------------------
                !  The maximum number of steps was taken before reaching TOUT. ----------
                msg = 'DLSODI-  At current T (=R1), MXSTEP (=I1) steps   '
                call me%xerrwd(msg,50,201,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      taken on this call before reaching TOUT     '
                call me%xerrwd(msg,50,201,0,1,me%dls1%mxstep,0,1,me%dls1%tn,0.0_wp)
                Istate = -1
                call error_return_with_ydoti()
                return
            else
                call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                do i = 1, me%dls1%n
                    if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                        !  EWT(i) .le. 0.0 for some i (not at start of problem). ----------------
                        ewti = Rwork(me%dls1%lewt+i-1)
                        msg = 'DLSODI-  At T (=R1), EWT(I1) has become R2 .le. 0.'
                        call me%xerrwd(msg,50,202,0,1,i,0,2,me%dls1%tn,ewti)
                        Istate = -6
                        call error_return()
                        return
                    else
                        Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                    endif
                enddo
            endif
        endif
        first_step = .false.
        tolsf = me%dls1%uround*dvnorm(me%dls1%n,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
        if ( tolsf<=1.0_wp ) then
            if ( (me%dls1%tn+me%dls1%h)==me%dls1%tn ) then
                me%dls1%nhnil = me%dls1%nhnil + 1
                if ( me%dls1%nhnil<=me%dls1%mxhnil ) then
                    msg = 'DLSODI-  Warning..Internal T (=R1) and H (=R2) are'
                    call me%xerrwd(msg,50,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '      such that in the machine, T + H = T on the next step  '
                    call me%xerrwd(msg,60,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '     (H = step size). Solver will continue anyway.'
                    call me%xerrwd(msg,50,101,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                    if ( me%dls1%nhnil>=me%dls1%mxhnil ) then
                        msg = 'DLSODI-  Above warning has been issued I1 times.  '
                        call me%xerrwd(msg,50,102,0,0,0,0,0,0.0_wp,0.0_wp)
                        msg = '     It will not be issued again for this problem.'
                        call me%xerrwd(msg,50,102,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                    endif
                endif
            endif
            ! -----------------------------------------------------------------------
            !      CALL DSTODI(NEQ,Y,YH,NYH,YH1,EWT,SAVF,SAVR,ACOR,WM,IWM,RES,
            !                  ADDA,JAC,DPREPJI,DSOLSY)
            !  Note: SAVF in DSTODI occupies the same space as YDOTI in DLSODI.
            ! -----------------------------------------------------------------------
            call dstodi(me,Neq,Y,Rwork(me%dls1%lyh),me%dls1%nyh,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt), &
                      & Ydoti,Rwork(me%dls1%lsavf),Rwork(me%dls1%lacor),           &
                      & Rwork(me%dls1%lwm),Iwork(me%dls1%liwm),dprepji,dsolsy)
            kgo = 1 - me%dls1%kflag
            select case (kgo)
            case (2)
                !  KFLAG = -1.  Error test failed repeatedly or with ABS(H) = HMIN. -----
                msg = 'DLSODI-  At T(=R1) and step size H(=R2), the error'
                call me%xerrwd(msg,50,204,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      test failed repeatedly or with ABS(H) = HMIN'
                call me%xerrwd(msg,50,204,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -4
                call compute_imxer()
                return
            case (3)
                !  KFLAG = -2.  Convergence failed repeatedly or with ABS(H) = HMIN. ----
                msg = 'DLSODI-  At T (=R1) and step size H (=R2), the    '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      corrector convergence failed repeatedly     '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      or with ABS(H) = HMIN   '
                call me%xerrwd(msg,30,205,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -5
                call compute_imxer()
                return
            case (4)
            case (5)
                !  IRES = 3 returned by RES, despite retries by DSTODI. -----------------
                msg = 'DLSODI-  At T (=R1) residual routine returned     '
                call me%xerrwd(msg,50,206,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      error IRES = 3 repeatedly.        '
                call me%xerrwd(msg,40,206,0,0,0,0,1,me%dls1%tn,0.0_wp)
                Istate = -7
                call error_return()
                return
            case default
                !
                !  KGO = 1:success; 2:error test failure; 3:convergence failure;
                !        4:RES ordered return. 5:RES returned error.
                ! -----------------------------------------------------------------------
                !  Block F.
                !  The following block handles the case of a successful return from the
                !  core integrator (KFLAG = 0).  Test for stop conditions.
                ! -----------------------------------------------------------------------
                me%dls1%init = 1
                select case (Itask)
                case (2)
                case (3)
                    !  ITASK = 3.  Jump to exit if TOUT was reached. ------------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                case (4)
                    !  ITASK = 4.  see if TOUT or TCRIT was reached.  adjust dls1%h if necessary.
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) then
                        hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                        ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                        if ( .not.(ihit) ) then
                            tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                            if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                                me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                                me%dls1%jstart = -2
                            endif
                            cycle STEP
                        endif
                    else
                        call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                        T = Tout
                        call return_ok()
                        return
                    endif
                case (5)
                    !  ITASK = 5.  See if TCRIT was reached and jump to exit. ---------------
                    hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                    ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                case default
                    !  ITASK = 1.  If TOUT has been reached, interpolate. -------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    T = Tout
                    call return_ok()
                    return
                endselect
            endselect
        else
            tolsf = tolsf*2.0_wp
            if ( me%dls1%nst==0 ) then
                msg = 'DLSODI-  At start of problem, too much accuracy   '
                call me%xerrwd(msg,50,26,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      requested for precision of machine..  See TOLSF (=R1) '
                call me%xerrwd(msg,60,26,0,0,0,0,1,tolsf,0.0_wp)
                Rwork(14) = tolsf
                call illegal_input()
                return
            else
                !  Too much accuracy requested for machine precision. -------------------
                msg = 'DLSODI-  At T (=R1), too much accuracy requested  '
                call me%xerrwd(msg,50,203,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      for precision of machine..  See TOLSF (=R2) '
                call me%xerrwd(msg,50,203,0,0,0,0,2,me%dls1%tn,tolsf)
                Rwork(14) = tolsf
                Istate = -2
                call error_return()
                return
            endif
        endif
        ! -----------------------------------------------------------------------
        !  Block G.
        !  The following block handles all successful returns from DLSODI.
        !  if ITASK .ne. 1, Y is loaded from YH and T is set accordingly.
        !  ISTATE is set to 2, and the optional outputs are loaded into the
        !  work arrays before returning.
        ! -----------------------------------------------------------------------
        call return_at_tn()
        return
    enddo STEP

contains

    subroutine return_at_tn()   ! (label 300)
        integer :: i
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        T = me%dls1%tn
        if ( Itask==4 .or. Itask==5 ) then
            if ( ihit ) T = tcrit
        endif
        call return_ok()
    end subroutine return_at_tn

    subroutine return_ok()   ! (label 400)
        Istate = 2
        if ( me%dls1%kflag==-3 ) Istate = 3
        Rwork(11) = me%dls1%hu
        Rwork(12) = me%dls1%h
        Rwork(13) = me%dls1%tn
        Iwork(11) = me%dls1%nst
        Iwork(12) = me%dls1%nfe
        Iwork(13) = me%dls1%nje
        Iwork(14) = me%dls1%nqu
        Iwork(15) = me%dls1%nq
    end subroutine return_ok

    subroutine compute_imxer()   ! (label 500)
        integer :: i
        big = 0.0_wp
        imxer = 1
        do i = 1, me%dls1%n
            size = abs(Rwork(i+me%dls1%lacor-1)*Rwork(i+me%dls1%lewt-1))
            if ( big<size ) then
                big = size
                imxer = i
            endif
        enddo
        Iwork(16) = imxer
        ! Compute residual if relevant. ----------------------------------------
        call error_return_with_ydoti()
    end subroutine compute_imxer

    subroutine error_return_with_ydoti()   ! (label 600)
        integer :: i
        lyd0 = me%dls1%lyh + me%dls1%nyh
        do i = 1, me%dls1%n
            Rwork(i+me%dls1%lsavf-1) = Rwork(i+lyd0-1)/me%dls1%h
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        ires = 1
        call me%call_ode_res(Neq,me%dls1%tn,Y,Rwork(me%dls1%lsavf),Ydoti,ires)
        me%dls1%nfe = me%dls1%nfe + 1
        if ( ires>1 ) then
            msg = 'DLSODI-  Residual routine set its flag IRES       '
            call me%xerrwd(msg,50,210,0,0,0,0,0,0.0_wp,0.0_wp)
            msg = '      to (I1) when called for final output.       '
            call me%xerrwd(msg,50,210,0,1,ires,0,0,0.0_wp,0.0_wp)
        endif
        call error_outputs()
    end subroutine error_return_with_ydoti

    subroutine error_return()   ! (label 700)
        integer :: i
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        call error_outputs()
    end subroutine error_return

    subroutine error_outputs()   ! (label 800)
        T = me%dls1%tn
        Rwork(11) = me%dls1%hu
        Rwork(12) = me%dls1%h
        Rwork(13) = me%dls1%tn
        Iwork(11) = me%dls1%nst
        Iwork(12) = me%dls1%nfe
        Iwork(13) = me%dls1%nje
        Iwork(14) = me%dls1%nqu
        Iwork(15) = me%dls1%nq
    end subroutine error_outputs

    subroutine mf_illegal()   ! (label 900)
        msg = 'DLSODI-  MF (=I1) illegal.    '
        call me%xerrwd(msg,30,8,0,1,Mf,0,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine mf_illegal

    subroutine tcrit_behind_tcur()   ! (label 1000)
        msg = 'DLSODI-  ITASK = 4 or 5 and TCRIT (=R1) behind TCUR (=R2)   '
        call me%xerrwd(msg,60,24,0,0,0,0,2,tcrit,me%dls1%tn)
        call illegal_input()
    end subroutine tcrit_behind_tcur

    subroutine tcrit_behind_tout()   ! (label 1100)
        msg = 'DLSODI-  ITASK = 4 or 5 and TCRIT (=R1) behind TOUT (=R2)   '
        call me%xerrwd(msg,60,25,0,0,0,0,2,tcrit,Tout)
        call illegal_input()
    end subroutine tcrit_behind_tout

    subroutine trouble_in_dintdy()   ! (label 1200)
        msg = 'DLSODI-  Trouble in DINTDY.  ITASK = I1, TOUT = R1'
        call me%xerrwd(msg,50,27,0,1,Itask,0,1,Tout,0.0_wp)
        !
        call illegal_input()
    end subroutine trouble_in_dintdy

    subroutine illegal_input()   ! (label 1300)
        Istate = -3
    end subroutine illegal_input

end subroutine dlsodi

!----------------------------------------------------------------------------------------------------------------------------------!
!==================================================================================================================================!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!==================================================================================================================================!
!>
!!##Synopsis
!!
!! _DLSODIS_ solves the initial value problem for linearly implicit
!! systems of first order ODEs,
!!
!!```text
!!     A(t,y) * dy/dt = g(t,y),  where A(t,y) is a square matrix,
!!```
!! or, in component form,
!!
!!```text
!!     ( a   * ( dy / dt ))  + ... +  ( a     * ( dy   / dt ))  =
!!        i,1      1                     i,NEQ      NEQ
!!
!!      =   g ( t, y, y ,..., y    )   ( i = 1,...,NEQ )
!!           i      1   2       NEQ
!!```
!!
!! If A is singular, this is a differential-algebraic system.
!!
!! DLSODIS is a variant version of the DLSODI package, and is intended
!! for stiff problems in which the matrix A and the Jacobian matrix
!! d(g - A*s)/dy have arbitrary sparse structures.
!!
!! This version is in double precision.
!!
!!-----------------------------------------------------------------------
!!### Summary of Usage.
!!
!! Communication between the user and the DLSODIS package, for normal
!! situations, is summarized here.  This summary describes only a subset
!! of the full set of options available.  See the full description for
!! details, including optional communication, nonstandard options,
!! and instructions for special situations.  See also the example
!! problem (with program and output) following this summary.
!!
!! **A.** First, provide a subroutine of the form:
!!```fortran
!!                SUBROUTINE RES (NEQ, T, Y, S, R, IRES)
!!                DOUBLE PRECISION T, Y(*), S(*), R(*)
!!```
!! which computes the residual function
!!```text
!!      r = g(t,y)  -  A(t,y) * s ,
!!```
!! as a function of t and the vectors y and s.  (s is an internally
!! generated approximation to dy/dt.)  The arrays Y and S are inputs
!! to the RES routine and should not be altered.  The residual
!! vector is to be stored in the array R.  The argument IRES should be
!! ignored for casual use of DLSODIS.  (For uses of IRES, see the
!! paragraph on RES in the full description below.)
!!
!! **B.** DLSODIS must deal internally with the matrices A and dr/dy, where
!! r is the residual function defined above.  DLSODIS generates a linear
!! combination of these two matrices in sparse form.
!!      The matrix structure is communicated by a method flag, MF:
!!         MF =  21 or  22     when the user provides the structures of
!!                             matrix A and dr/dy,
!!         MF = 121 or 222     when the user does not provide structure
!!                             information, and
!!         MF = 321 or 422     when the user provides the structure
!!                             of matrix A.
!!
!! **C.** You must also provide a subroutine of the form:
!!```fortran
!!       SUBROUTINE ADDA (NEQ, T, Y, J, IAN, JAN, P)
!!       DOUBLE PRECISION T, Y(*), P(*)
!!       INTEGER IAN(*), JAN(*)
!!```
!! which adds the matrix A = A(t,y) to the contents of the array P.
!! NEQ, T, Y, and J are input arguments and should not be altered.
!! This routine should add the J-th column of matrix A to the array
!! P (of length NEQ).  I.e. add A(i,J) to P(i) for all relevant
!! values of i.  The arguments IAN and JAN should be ignored for normal
!! situations.  DLSODIS will call the ADDA routine with J = 1,2,...,NEQ.
!!
!! **D.** For the sake of efficiency, you are encouraged to supply the
!! Jacobian matrix dr/dy in closed form, where r = g(t,y) - A(t,y)\*s
!! (s = a fixed vector) as above.  If dr/dy is being supplied,
!! use MF = 21, 121, or 321, and provide a subroutine of the form:
!!```fortran
!!       SUBROUTINE JAC (NEQ, T, Y, S, J, IAN, JAN, PDJ)
!!       DOUBLE PRECISION T, Y(*), S(*), PDJ(*)
!!       INTEGER IAN(*), JAN(*)
!!```
!! which computes dr/dy as a function of t, y, and s.  Here NEQ, T, Y, S,
!! and J are input arguments, and the JAC routine is to load the array
!! PDJ (of length NEQ) with the J-th column of dr/dy.  I.e. load PDJ(i)
!! with dr(i)/dy(J) for all relevant values of i.  The arguments IAN and
!! JAN should be ignored for normal situations.  DLSODIS will call the
!! JAC routine with J = 1,2,...,NEQ.
!!
!! Only nonzero elements need be loaded.  A crude approximation
!! to dr/dy, possibly with fewer nonzero elememts, will suffice.
!! Note that if A is independent of y (or this dependence
!! is weak enough to be ignored) then JAC is to compute dg/dy.
!!
!! If it is not feasible to provide a JAC routine, use
!! MF = 22, 222, or 422 and DLSODIS will compute an approximate
!! Jacobian internally by difference quotients.
!!
!! **E**. Next decide whether or not to provide the initial value of the
!! derivative vector dy/dt.  If the initial value of A(t,y) is
!! nonsingular (and not too ill-conditioned), you may let DLSODIS compute
!! this vector (ISTATE = 0).  (DLSODIS will solve the system A\*s = g for
!! s, with initial values of A and g.)  If A(t,y) is initially
!! singular, then the system is a differential-algebraic system, and
!! you must make use of the particular form of the system to compute the
!! initial values of y and dy/dt.  In that case, use ISTATE = 1 and
!! load the initial value of dy/dt into the array YDOTI.
!!
!! The input array YDOTI and the initial Y array must be consistent with
!! the equations A\*dy/dt = g.  This implies that the initial residual
!! r = g(t,y) - A(t,y)\*YDOTI   must be approximately zero.
!!
!! **F.** Write a main program which calls Subroutine DLSODIS once for
!! each point at which answers are desired.  This should also provide
!! for possible use of logical unit 6 for output of error messages by
!! DLSODIS.  On the first call to DLSODIS, supply arguments as follows:
!!
!! RES
!!
!! : name of user subroutine for residual function r.
!!
!! ADDA
!!
!! : name of user subroutine for computing and adding A(t,y).
!!
!! JAC
!!
!! : name of user subroutine for Jacobian matrix dr/dy
!! (MF = 121).  If not used, pass a dummy name.
!! Note: The names for the RES and ADDA routines and (if used) the
!!
!! JAC routine must be declared External in the calling program.
!!
!! NEQ
!!
!! : number of scalar equations in the system.
!!
!! Y
!!
!! : array of initial values, of length NEQ.
!!
!! YDOTI
!!
!! : array of length NEQ (containing initial dy/dt if ISTATE = 1).
!!
!! T
!!
!! : the initial value of the independent variable.
!!
!! TOUT
!!
!! : first point where output is desired (.ne. T).
!!
!! ITOL
!!
!! : 1 or 2 according as ATOL (below) is a scalar or array.
!!
!! RTOL
!!
!! : relative tolerance parameter (scalar).
!!
!! ATOL
!!
!! : absolute tolerance parameter (scalar or array).
!! The estimated local error in y(i) will be controlled so as
!! to be roughly less (in magnitude) than
!!```text
!!        EWT(i) = RTOL*ABS(Y(i)) + ATOL     if ITOL = 1, or
!!        EWT(i) = RTOL*ABS(Y(i)) + ATOL(i)  if ITOL = 2.
!!```
!! Thus the local error test passes if, in each component,
!! either the absolute error is less than ATOL (or ATOL(i)),
!! or the relative error is less than RTOL.
!! Use RTOL = 0.0 for pure absolute error control, and
!! use ATOL = 0.0 (or ATOL(i) = 0.0) for pure relative error
!! control.  Caution: Actual (global) errors may exceed these
!! local tolerances, so choose them conservatively.
!!
!! ITASK
!!
!! : 1 for normal computation of output values of y at t = TOUT.
!!
!! ISTATE
!!
!! : integer flag (input and output).  Set ISTATE = 1 if the
!! initial dy/dt is supplied, and 0 otherwise.
!!
!! IOPT
!!
!! : 0 to indicate no optional inputs used.
!!
!! RWORK
!!
!! : real work array of length at least:
!!```text
!!             20 + (2 + 1./LENRAT)*NNZ + (11 + 9./LENRAT)*NEQ
!!```
!! where:
!!```text
!!          NNZ    = the number of nonzero elements in the sparse
!!                   iteration matrix  P = A - con\*dr/dy (con = scalar)
!!                   (If NNZ is unknown, use an estimate of it.)
!!          LENRAT = the real to integer wordlength ratio (usually 1 in
!!                   single precision and 2 in double precision).
!!```
!! In any case, the required size of RWORK cannot generally
!! be predicted in advance for any value of MF, and the
!! value above is a rough estimate of a crude lower bound.
!! Some experimentation with this size may be necessary.
!! (When known, the correct required length is an optional
!! output, available in IWORK(17).)
!!
!! LRW
!!
!! : declared length of RWORK (in user's dimension).
!!
!! IWORK
!!
!! : integer work array of length at least 30.
!!
!! LIW
!!
!! : declared length of IWORK (in user's dimension).
!!
!! MF
!!
!! : method flag.  Standard values are:
!!```text
!!      121 for a user-supplied sparse Jacobian.
!!      222 for an internally generated sparse Jacobian.
!!```
!! For other choices of MF, see the paragraph on MF in
!! the full description below.
!!
!! Note that the main program must declare arrays Y, YDOTI, RWORK, IWORK,
!! and possibly ATOL.
!!
!! **G.** The output from the first call, or any call, is:
!!
!! Y
!!
!! : array of computed values of y(t) vector.
!!
!! T
!!
!! : corresponding value of independent variable (normally TOUT).
!!
!! ISTATE
!!
!! : value and their meanings:
!!
!!  value | descriptions
!!  ----- | --------------------------------------------------------
!!      2 | if DLSODIS was successful, negative otherwise.
!!     -1 | means excess work done on this call (check all inputs).
!!     -2 | means excess accuracy requested (tolerances too small).
!!     -3 | means illegal input detected (see printed message).
!!     -4 | means repeated error test failures (check all inputs).
!!     -5 | means repeated convergence failures (perhaps bad Jacobian
!!        | supplied or wrong choice of tolerances).
!!     -6 | means error weight became zero during problem. (Solution
!!        | component i vanished, and ATOL or ATOL(i) = 0.)
!!     -7 | cannot occur in casual use.
!!     -8 | means DLSODIS was unable to compute the initial dy/dt.
!!        | in casual use, this means A(t,y) is initially singular.
!!        | Supply YDOTI and use ISTATE = 1 on the first call.
!!     -9 | means a fatal error return flag came from sparse solver
!!        | CDRV by way of DPRJIS or DSOLSS.  Should never happen.
!!
!! A return with ISTATE = -1, -4, or -5, may result from using
!! an inappropriate sparsity structure, one that is quite
!! different from the initial structure.  Consider calling
!! DLSODIS again with ISTATE = 3 to force the structure to be
!! reevaluated.  See the full description of ISTATE below.
!!
!! If DLSODIS returns ISTATE = -1, -4  or -5, then the output of
!! DLSODIS also includes YDOTI = array containing residual vector
!! r = g - A \* dy/dt  evaluated at the current t, y, and dy/dt.
!!
!! **H.** To continue the integration after a successful return, simply
!! reset TOUT and call DLSODIS again.  No other parameters need be reset.
!!
!!-----------------------------------------------------------------------
!! Example Problem.
!!
!! The following is an example problem, with the coding needed
!! for its solution by DLSODIS.  The problem comes from the partial
!! differential equation (the Burgers equation)
!!```text
!!   du/dt  =  - u * du/dx  +  eta * d**2 u/dx**2,   eta = .05,
!! on -1 .le. x .le. 1.  The boundary conditions are periodic:
!!   u(-1,t) = u(1,t)  and  du/dx(-1,t) = du/dx(1,t)
!! The initial profile is a square wave,
!!   u = 1 in ABS(x) .lt. .5,  u = .5 at ABS(x) = .5,  u = 0 elsewhere.
!! The PDE is discretized in x by a simplified Galerkin method,
!! using piecewise linear basis functions, on a grid of 40 intervals.
!! The result is a system A * dy/dt = g(y), of size NEQ = 40,
!! where y(i) is the approximation to u at x = x(i), with
!! x(i) = -1 + (i-1)*delx, delx = 2/NEQ = .05.
!! The individual equations in the system are (in order):
!!  (1/6)dy(NEQ)/dt+(4/6)dy(1)/dt+(1/6)dy(2)/dt
!!       = r4d*(y(NEQ)**2-y(2)**2)+eodsq*(y(2)-2*y(1)+y(NEQ))
!! for i = 2,3,...,nm1,
!!  (1/6)dy(i-1)/dt+(4/6)dy(i)/dt+(1/6)dy(i+1)/dt
!!       = r4d*(y(i-1)**2-y(i+1)**2)+eodsq*(y(i+1)-2*y(i)+y(i-1))
!! and finally
!!  (1/6)dy(nm1)/dt+(4/6)dy(NEQ)/dt+(1/6)dy(1)/dt
!!       = r4d*(y(nm1)**2-y(1)**2)+eodsq*(y(1)-2*y(NEQ)+y(nm1))
!! where r4d = 1/(4*delx), eodsq = eta/delx**2 and nm1 = NEQ-1.
!!```
!! The following coding solves the problem with MF = 121, with output
!! of solution statistics at t = .1, .2, .3, and .4, and of the
!! solution vector at t = .4.  Optional outputs (run statistics) are
!! also printed.
!!
!!```fortran
!!module c_test1
!!implicit none
!!integer,parameter,private :: dp=kind(0.0d0)
!!real(kind=dp),public      :: EODsq, R4D
!!integer,public            :: NM1
!!end module c_test1
!!
!!program dlsodis_ex
!!use m_odepack
!!use c_test1
!!implicit none
!!integer,parameter              ::  dp=kind(0.0d0)
!!external                       ::  addasp
!!external                       ::  jacsp
!!external                       ::  resid
!!real(kind=dp),save             ::  atol,rtol
!!real(kind=dp)                  ::  delx,t,tout
!!integer                        ::  i,io,istate,nnzlu
!!integer,save                   ::  iopt,itask,itol,liw,lrw,mf,neq
!!integer,dimension(30)          ::  iw
!!real(kind=dp),dimension(1409)  ::  rw
!!real(kind=dp),dimension(40)    ::  y,ydoti
!!
!!data itol/1/,rtol/1.0D-3/,atol/1.0D-3/,itask/1/,iopt/0/
!!data neq/40/,lrw/1409/,liw/30/,mf/121/
!!
!!   delx = 2.0/neq
!!   R4D = 0.25/delx
!!   EODsq = 0.05/delx**2
!!   NM1 = neq - 1
!!   do i = 1,neq
!!      y(i) = 0.0
!!   enddo
!!   y(11) = 0.5
!!   do i = 12,30
!!      y(i) = 1.0
!!   enddo
!!   y(31) = 0.5
!!   t = 0.0
!!   tout = 0.1
!!   istate = 0
!!   do io = 1,4
!!      call dlsodis(resid,addasp,jacsp,[neq],y,ydoti,t,tout,itol,[rtol],    &
!!                 & [atol],itask,istate,iopt,rw,lrw,iw,liw,mf)
!!      write (6,99010) t,iw(11),rw(11)
!!   99010 format (' At t =',f5.2,'   No. steps =',i4,'    Last step =',     &
!!               & d12.4)
!!      if ( istate/=2 ) then
!!         write (6,99020) istate
!!   99020 format (///' Error halt.. ISTATE =',i3)
!!         stop 1
!!      else
!!         tout = tout + 0.1
!!      endif
!!   enddo
!!   write (6,99030) (y(i),i=1,neq)
!!   99030 format (/' Final solution values..'/8(5D12.4/))
!!   write (6,99040) iw(17),iw(18),iw(11),iw(12),iw(13)
!!   99040 format (/' Required RW size =',i5,'   IW size =',                 &
!!               & i4/' No. steps =',i4,'   No. r-s =',i4,'   No. J-s =',i4)
!!   nnzlu = iw(25) + iw(26) + neq
!!   write (6,99050) iw(19),nnzlu
!!   99050 format (' No. of nonzeros in P matrix =',i4,                      &
!!                &'   No. of nonzeros in LU =',i4)
!!
!!end program dlsodis_ex
!!
!!subroutine gfun(N,T,Y,G)
!!use c_test1
!!implicit none
!!integer,parameter                       ::  dp=kind(0.0d0)
!!integer,intent(in)                      ::  N
!!real(kind=dp)                           ::  T
!!real(kind=dp),intent(in),dimension(N)   ::  Y
!!real(kind=dp),intent(out),dimension(N)  ::  G
!!integer                                 ::  i
!!
!!   G(1) = R4D*(Y(N)**2-Y(2)**2) + EODsq*(Y(2)-2.0*Y(1)+Y(N))
!!   do i = 2,NM1
!!      G(i) = R4D*(Y(i-1)**2-Y(i+1)**2) + EODsq*(Y(i+1)-2.0*Y(i)+Y(i-1))
!!   enddo
!!   G(N) = R4D*(Y(NM1)**2-Y(1)**2) + EODsq*(Y(1)-2.0*Y(N)+Y(NM1))
!!end subroutine gfun
!!
!!subroutine resid(N,T,Y,S,R,Ires)
!!use c_test1
!!implicit none
!!integer,parameter                         :: dp=kind(0.0d0)
!!external                                  :: gfun
!!
!!integer                                   :: N
!!real(kind=dp)                             :: T
!!real(kind=dp),dimension(N)                :: Y
!!real(kind=dp),intent(in),dimension(N)     :: S
!!real(kind=dp),intent(inout),dimension(N)  :: R
!!integer                                   :: Ires
!!
!!integer                                   :: i
!!
!!   call gfun(N,T,Y,R)
!!   R(1) = R(1) - (S(N)+4.0*S(1)+S(2))/6.0
!!   do i = 2,NM1
!!      R(i) = R(i) - (S(i-1)+4.0*S(i)+S(i+1))/6.0
!!   enddo
!!   R(N) = R(N) - (S(NM1)+4.0*S(N)+S(1))/6.0
!!end subroutine resid
!!
!!subroutine addasp(N,T,Y,J,Ip,Jp,P)
!!implicit none
!!integer,parameter                         ::  dp=kind(0.0d0)
!!integer,intent(in)                        ::  N
!!real(kind=dp)                             ::  T
!!real(kind=dp),dimension(N)                ::  Y
!!integer,intent(in)                        ::  J
!!integer,dimension(*)                      ::  Ip
!!integer,dimension(*)                      ::  Jp
!!real(kind=dp),intent(inout),dimension(N)  ::  P
!!integer                                   ::  jm1,jp1
!!
!!   jm1 = J - 1
!!   jp1 = J + 1
!!   if ( J==N ) jp1 = 1
!!   if ( J==1 ) jm1 = N
!!   P(J) = P(J) + (2.0/3.0)
!!   P(jp1) = P(jp1) + (1.0/6.0)
!!   P(jm1) = P(jm1) + (1.0/6.0)
!!end subroutine addasp
!!
!!subroutine jacsp(N,T,Y,S,J,Ip,Jp,Pdj)
!!use c_test1
!!implicit none
!!integer,parameter                       ::  dp=kind(0.0d0)
!!
!!integer,intent(in)                      ::  N
!!real(kind=dp)                           ::  T
!!real(kind=dp),intent(in),dimension(N)   ::  Y
!!real(kind=dp),dimension(N)              ::  S
!!integer,intent(in)                      ::  J
!!integer,dimension(*)                    ::  Ip
!!integer,dimension(*)                    ::  Jp
!!real(kind=dp),intent(out),dimension(N)  ::  Pdj
!!
!!integer                                 ::  jm1,jp1
!!
!!   jm1 = J - 1
!!   jp1 = J + 1
!!   if ( J==1 ) jm1 = N
!!   if ( J==N ) jp1 = 1
!!   Pdj(jm1) = -2.0*R4D*Y(J) + EODsq
!!   Pdj(J) = -2.0*EODsq
!!   Pdj(jp1) = 2.0*R4D*Y(J) + EODsq
!!end subroutine jacsp
!!```
!!
!! The output of this program (on a CDC-7600 in single precision)
!! is as follows:
!!
!!```text
!! At t = 0.10   No. steps =  15    Last step =  1.6863e-02
!! At t = 0.20   No. steps =  19    Last step =  2.4101e-02
!! At t = 0.30   No. steps =  22    Last step =  4.3143e-02
!! At t = 0.40   No. steps =  24    Last step =  5.7819e-02
!!
!! Final solution values..
!!  1.8371e-02  1.3578e-02  1.5864e-02  2.3805e-02  3.7245e-02
!!  5.6630e-02  8.2538e-02  1.1538e-01  1.5522e-01  2.0172e-01
!!  2.5414e-01  3.1150e-01  3.7259e-01  4.3608e-01  5.0060e-01
!!  5.6482e-01  6.2751e-01  6.8758e-01  7.4415e-01  7.9646e-01
!!  8.4363e-01  8.8462e-01  9.1853e-01  9.4500e-01  9.6433e-01
!!  9.7730e-01  9.8464e-01  9.8645e-01  9.8138e-01  9.6584e-01
!!  9.3336e-01  8.7497e-01  7.8213e-01  6.5315e-01  4.9997e-01
!!  3.4672e-01  2.1758e-01  1.2461e-01  6.6208e-02  3.3784e-02
!!
!! Required RW size = 1409   IW size =  30
!! No. steps =  24   No. r-s =  33   No. J-s =   8
!! No. of nonzeros in P matrix = 120   No. of nonzeros in LU = 194
!!```
!!-----------------------------------------------------------------------
!!#### Full Description of User Interface to DLSODIS.
!!
!! The user interface to DLSODIS consists of the following parts.
!!
!! 1.   The call sequence to Subroutine DLSODIS, which is a driver
!!      routine for the solver.  This includes descriptions of both
!!      the call sequence arguments and of user-supplied routines.
!!      Following these descriptions is a description of
!!      optional inputs available through the call sequence, and then
!!      a description of optional outputs (in the work arrays).
!!
!! 2.   Descriptions of other routines in the DLSODIS package that may be
!!      (optionally) called by the user.  These provide the ability to
!!      alter error message handling, save and restore the internal
!!      Common, and obtain specified derivatives of the solution y(t).
!!
!! 3.   Descriptions of Common blocks to be declared in overlay
!!      or similar environments, or to be saved when doing an interrupt
!!      of the problem and continued solution later.
!!
!! 4.   Description of two routines in the DLSODIS package, either of
!!      which the user may replace with his/her own version, if desired.
!!      These relate to the measurement of errors.
!!
!!-----------------------------------------------------------------------
!!### Part 1.  Call Sequence.
!!
!! The call sequence parameters used for input only are
!!     RES, ADDA, JAC, NEQ, TOUT, ITOL, RTOL, ATOL, ITASK,
!!     IOPT, LRW, LIW, MF,
!!
!! and those used for both input and output are
!!     Y, T, ISTATE, YDOTI.
!!
!! The work arrays RWORK and IWORK are also used for conditional and
!! optional inputs and optional outputs.  (The term output here refers
!! to the return from Subroutine DLSODIS to the user's calling program.)
!!
!! The legality of input parameters will be thoroughly checked on the
!! initial call for the problem, but not checked thereafter unless a
!! change in input parameters is flagged by ISTATE = 3 on input.
!!
!! The descriptions of the call arguments are as follows.
!!
!! RES
!!
!! : the name of the user-supplied subroutine which supplies
!! the residual vector for the ODE system, defined by
!!```text
!!            r = g(t,y) - A(t,y) * s
!!```
!! as a function of the scalar t and the vectors
!! s and y (s approximates dy/dt).  This subroutine
!! is to have the form
!!```fortran
!!               SUBROUTINE RES (NEQ, T, Y, S, R, IRES)
!!               DOUBLE PRECISION T, Y(*), S(*), R(*)
!!```
!! where NEQ, T, Y, S, and IRES are input, and R and
!! IRES are output.  Y, S, and R are arrays of length NEQ.
!!
!! On input, IRES indicates how DLSODIS will use the
!! returned array R, as follows:
!!```text
!!             IRES = 1  means that DLSODIS needs the full residual,
!!                       r = g - A\*s, exactly.
!!             IRES = -1 means that DLSODIS is using R only to compute
!!                       the Jacobian dr/dy by difference quotients.
!!```
!! The RES routine can ignore IRES, or it can omit some terms
!! if IRES = -1.  If A does not depend on y, then RES can
!! just return R = g when IRES = -1.  If g - A\*s contains other
!! additive terms that are independent of y, these can also be
!! dropped, if done consistently, when IRES = -1.
!!
!! The subroutine should set the flag IRES if it
!! encounters a halt condition or illegal input.
!! Otherwise, it should not reset IRES.  On output,
!!
!! IRES = 1 or -1 represents a normal return, and
!! DLSODIS continues integrating the ODE.  Leave IRES
!! unchanged from its input value.
!!
!! IRES = 2 tells DLSODIS to immediately return control
!! to the calling program, with ISTATE = 3.  This lets
!! the calling program change parameters of the problem
!! if necessary.
!!
!! IRES = 3 represents an error condition (for example, an
!! illegal value of y).  DLSODIS tries to integrate the system
!! without getting IRES = 3 from RES.  If it cannot, DLSODIS
!! returns with ISTATE = -7 or -1.
!!
!! On a return with ISTATE = 3, -1, or -7, the values
!! of T and Y returned correspond to the last point reached
!! successfully without getting the flag IRES = 2 or 3.
!!
!! The flag values IRES = 2 and 3 should not be used to
!! handle switches or root-stop conditions.  This is better
!! done by calling DLSODIS in a one-step mode and checking the
!! stopping function for a sign change at each step.
!!
!! If quantities computed in the RES routine are needed
!! externally to DLSODIS, an extra call to RES should be made
!! for this purpose, for consistent and accurate results.
!! To get the current dy/dt for the S argument, use DINTDY.
!!
!! RES must be declared External in the calling
!! program.  See note below for more about RES.
!!
!! ADDA
!!
!! : the name of the user-supplied subroutine which adds the
!! matrix A = A(t,y) to another matrix stored in sparse form.
!! This subroutine is to have the form
!!```fortran
!!       SUBROUTINE ADDA (NEQ, T, Y, J, IAN, JAN, P)
!!       DOUBLE PRECISION T, Y(*), P(*)
!!       INTEGER IAN(*), JAN(*)
!!```
!! where NEQ, T, Y, J, IAN, JAN, and P  are input.  This routine
!! should add the J-th column of matrix A to the array P, of
!! length NEQ.  Thus a(i,J) is to be added to P(i) for all
!! relevant values of i.  Here T and Y have the same meaning as
!! in Subroutine RES, and J is a column index (1 to NEQ).
!! IAN and JAN are undefined in calls to ADDA for structure
!! determination (MOSS .ne. 0).  Otherwise, IAN and JAN are
!! structure descriptors, as defined under optional outputs
!! below, and so can be used to determine the relevant row
!! indices i, if desired.
!!
!! Calls to ADDA are made with J = 1,...,NEQ, in that
!! order.  ADDA must not alter its input arguments.
!!
!! ADDA must be declared External in the calling program.
!! See note below for more information about ADDA.
!!
!! JAC
!!
!! : the name of the user-supplied subroutine which supplies
!! the Jacobian matrix, dr/dy, where r = g - A\*s.  JAC is
!! required if MITER = 1, or MOSS = 1 or 3.  Otherwise a dummy
!! name can be passed.  This subroutine is to have the form
!!```fortran
!!               SUBROUTINE JAC (NEQ, T, Y, S, J, IAN, JAN, PDJ)
!!               DOUBLE PRECISION T, Y(*), S(*), PDJ(*)
!!               INTEGER IAN(*), JAN(*)
!!```
!! where NEQ, T, Y, S, J, IAN, and JAN are input.  The
!! array PDJ, of length NEQ, is to be loaded with column J
!! of the Jacobian on output.  Thus dr(i)/dy(J) is to be
!! loaded into PDJ(i) for all relevant values of i.
!!
!! Here T, Y, and S have the same meaning as in Subroutine RES,
!! and J is a column index (1 to NEQ).  IAN and JAN
!! are undefined in calls to JAC for structure determination
!! (MOSS .ne. 0).  Otherwise, IAN and JAN are structure
!! descriptors, as defined under optional outputs below, and
!! so can be used to determine the relevant row indices i, if
!! desired.
!!
!! JAC need not provide dr/dy exactly.  A crude
!! approximation (possibly with greater sparsity) will do.
!!
!! In any case, PDJ is preset to zero by the solver,
!! so that only the nonzero elements need be loaded by JAC.
!! Calls to JAC are made with J = 1,...,NEQ, in that order, and
!! each such set of calls is preceded by a call to RES with the
!! same arguments NEQ, T, Y, S, and IRES.  Thus to gain some
!! efficiency intermediate quantities shared by both calculations
!! may be saved in a user Common block by RES and not recomputed
!! by JAC, if desired.  JAC must not alter its input arguments.
!!
!! JAC must be declared External in the calling program.
!!
!! See note below for more about JAC.
!!
!! Note on RES, ADDA, and JAC:
!!
!! These subroutines may access user-defined quantities in
!! NEQ(2),... and/or in Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in the subroutines) and/or Y has length
!! exceeding NEQ(1).  However, these subroutines should not
!! alter NEQ(1), Y(1),...,Y(NEQ) or any other input variables.
!! See the descriptions of NEQ and Y below.
!!
!! NEQ
!!
!! : the size of the system (number of first order ordinary
!! differential equations or scalar algebraic equations).
!! Used only for input.
!! NEQ may be decreased, but not increased, during the problem.
!! If NEQ is decreased (with ISTATE = 3 on input), the
!! remaining components of Y should be left undisturbed, if
!! these are to be accessed in RES, ADDA, or JAC.
!!
!! Normally, NEQ is a scalar, and it is generally referred to
!! as a scalar in this user interface description.  However,
!! NEQ may be an array, with NEQ(1) set to the system size.
!! (The DLSODIS package accesses only NEQ(1).)  In either case,
!! this parameter is passed as the NEQ argument in all calls
!! to RES, ADDA, and JAC.  Hence, if it is an array,
!! locations NEQ(2),... may be used to store other integer data
!! and pass it to RES, ADDA, or JAC.  Each such subroutine
!! must include NEQ in a Dimension statement in that case.
!!
!! Y
!!
!! : a real array for the vector of dependent variables, of
!! length NEQ or more.  Used for both input and output on the
!! first call (ISTATE = 0 or 1), and only for output on other
!! calls.  On the first call, Y must contain the vector of
!! initial values.  On output, Y contains the computed solution
!! vector, evaluated at T.  If desired, the Y array may be used
!! for other purposes between calls to the solver.
!!
!! This array is passed as the Y argument in all calls to RES,
!! ADDA, and JAC.  Hence its length may exceed NEQ,
!! and locations Y(NEQ+1),... may be used to store other real
!! data and pass it to RES, ADDA, or JAC.  (The DLSODIS
!! package accesses only Y(1),...,Y(NEQ). )
!!
!! YDOTI
!!
!! : a real array for the initial value of the vector
!! dy/dt and for work space, of dimension at least NEQ.
!!
!! On input:
!!
!! If ISTATE = 0 then DLSODIS will compute the initial value
!! of dy/dt, if A is nonsingular.  Thus YDOTI will
!! serve only as work space and may have any value.
!!
!! If ISTATE = 1 then YDOTI must contain the initial value
!! of dy/dt.
!!
!! If ISTATE = 2 or 3 (continuation calls) then YDOTI
!! may have any value.
!!
!! Note: If the initial value of A is singular, then
!! DLSODIS cannot compute the initial value of dy/dt, so
!! it must be provided in YDOTI, with ISTATE = 1.
!!
!! On output, when DLSODIS terminates abnormally with ISTATE =
!! -1, -4, or -5, YDOTI will contain the residual
!! r = g(t,y) - A(t,y)\*(dy/dt).  If r is large, t is near
!! its initial value, and YDOTI is supplied with ISTATE = 1,
!! there may have been an incorrect input value of
!! YDOTI = dy/dt, or the problem (as given to DLSODIS)
!! may not have a solution.
!!
!! If desired, the YDOTI array may be used for other
!! purposes between calls to the solver.
!!
!! T
!!
!! : the independent variable.  On input, T is used only on the
!! first call, as the initial point of the integration.
!! On output, after each call, T is the value at which a
!! computed solution y is evaluated (usually the same as TOUT).
!! On an error return, T is the farthest point reached.
!!
!! TOUT
!!
!! : the next value of t at which a computed solution is desired.
!! Used only for input.
!!
!! When starting the problem (ISTATE = 0 or 1), TOUT may be
!! equal to T for one call, then should .ne. T for the next
!! call.  For the initial T, an input value of TOUT .ne. T is
!! used in order to determine the direction of the integration
!! (i.e. the algebraic sign of the step sizes) and the rough
!! scale of the problem.  Integration in either direction
!! (forward or backward in t) is permitted.
!!
!! If ITASK = 2 or 5 (one-step modes), TOUT is ignored after
!! the first call (i.e. the first call with TOUT .ne. T).
!! Otherwise, TOUT is required on every call.
!!
!! If ITASK = 1, 3, or 4, the values of TOUT need not be
!! monotone, but a value of TOUT which backs up is limited
!! to the current internal T interval, whose endpoints are
!! TCUR - HU and TCUR (see optional outputs, below, for
!! TCUR and HU).
!!
!! ITOL
!!
!! : an indicator for the type of error control.  See
!! description below under ATOL.  Used only for input.
!!
!! RTOL
!!
!! : a relative error tolerance parameter, either a scalar or
!! an array of length NEQ.  See description below under ATOL.
!! Input only.
!!
!! ATOL
!!
!! : an absolute error tolerance parameter, either a scalar or
!! an array of length NEQ.  Input only.
!!
!! The input parameters ITOL, RTOL, and ATOL determine
!! the error control performed by the solver.  The solver will
!! control the vector E = (E(i)) of estimated local errors
!! in y, according to an inequality of the form
!!```text
!!                      RMS-norm of ( E(i)/EWT(i) )   .le.   1,
!!          where       EWT(i) = RTOL(i)*ABS(Y(i)) + ATOL(i),
!!```
!! and the RMS-norm (root-mean-square norm) here is
!! RMS-norm(v) = SQRT(sum v(i)\*\*2 / NEQ).  Here EWT = (EWT(i))
!! is a vector of weights which must always be positive, and
!! the values of RTOL and ATOL should all be non-negative.
!! The following table gives the types (scalar/array) of
!! RTOL and ATOL, and the corresponding form of EWT(i).
!!
!!  ITOL |  RTOL    |  ATOL   |      EWT(i)
!!  ---- | -------- | ------- | ------------------------------
!!   1   | scalar   | scalar  |  RTOL\*ABS(Y(i)) + ATOL
!!   2   | scalar   | array   |  RTOL\*ABS(Y(i)) + ATOL(i)
!!   3   | array    | scalar  |  RTOL(i)\*ABS(Y(i)) + ATOL
!!   4   | array    | scalar  |  RTOL(i)\*ABS(Y(i)) + ATOL(i)
!!
!! When either of these parameters is a scalar, it need not
!! be dimensioned in the user's calling program.
!!
!! If none of the above choices (with ITOL, RTOL, and ATOL
!! fixed throughout the problem) is suitable, more general
!! error controls can be obtained by substituting
!! user-supplied routines for the setting of EWT and/or for
!! the norm calculation.  See Part 4 below.
!!
!! If global errors are to be estimated by making a repeated
!! run on the same problem with smaller tolerances, then all
!! components of RTOL and ATOL (i.e. of EWT) should be scaled
!! down uniformly.
!!
!! ITASK
!!
!! : an index specifying the task to be performed.
!! Input only.  ITASK has the following values and meanings.
!!
!!
!!  value  | description
!!  ------ | ----------------------------------------------------
!!      1  | means normal computation of output values of y(t) at
!!         | t = TOUT (by overshooting and interpolating).
!!      2  | means take one step only and return.
!!      3  | means stop at the first internal mesh point at or
!!         | beyond t = TOUT and return.
!!      4  | means normal computation of output values of y(t) at
!!         | t = TOUT but without overshooting t = TCRIT.
!!         | TCRIT must be input as RWORK(1).  TCRIT may be equal to
!!         | or beyond TOUT, but not behind it in the direction of
!!         | integration.  This option is useful if the problem
!!         | has a singularity at or beyond t = TCRIT.
!!      5  | means take one step, without passing TCRIT, and return.
!!         | TCRIT must be input as RWORK(1).
!!
!! Note:  If ITASK = 4 or 5 and the solver reaches TCRIT
!! (within roundoff), it will return T = TCRIT (exactly) to
!! indicate this (unless ITASK = 4 and TOUT comes before TCRIT,
!! in which case answers at t = TOUT are returned first).
!!
!! ISTATE
!!
!! : an index used for input and output to specify the
!! state of the calculation.
!!
!! On input, the values of ISTATE are as follows.
!!
!!  value  | description
!!  ------ | ----------------------------------------------------
!!       0 | means this is the first call for the problem, and
!!         | DLSODIS is to compute the initial value of dy/dt
!!         | (while doing other initializations).  See note below.
!!         |
!!       1 | means this is the first call for the problem, and
!!         | the initial value of dy/dt has been supplied in
!!         | YDOTI (DLSODIS will do other initializations).
!!         | See note below.
!!         |
!!       2 | means this is not the first call, and the calculation
!!         | is to continue normally, with no change in any input
!!         | parameters except possibly TOUT and ITASK.
!!         | (If ITOL, RTOL, and/or ATOL are changed between calls
!!         | with ISTATE = 2, the new values will be used but not
!!         | tested for legality.)
!!         |
!!       3 | means this is not the first call, and the
!!         | calculation is to continue normally, but with
!!         | a change in input parameters other than
!!         | TOUT and ITASK.  Changes are allowed in
!!         | NEQ, ITOL, RTOL, ATOL, IOPT, LRW, LIW, MF,
!!         | the conditional inputs IA, JA, IC, and JC,
!!         | and any of the optional inputs except H0.
!!         | A call with ISTATE = 3 will cause the sparsity
!!         | structure of the problem to be recomputed.
!!         | (Structure information is reread from IA and JA if
!!         | MOSS = 0, 3, or 4 and from IC and JC if MOSS = 0).
!!
!! Note:  A preliminary call with TOUT = T is not counted
!! as a first call here, as no initialization or checking of
!! input is done.  (Such a call is sometimes useful for the
!! purpose of outputting the initial conditions.)
!! Thus the first call for which TOUT .ne. T requires
!! ISTATE = 0 or 1 on input.
!!
!! On output, ISTATE has the following values and meanings.
!!
!!  value  | description
!!  ------ | ----------------------------------------------------
!!  0 or 1 | means nothing was done; TOUT = T and
!!         | ISTATE = 0 or 1 on input.
!!         |
!!  2      | means that the integration was performed successfully.
!!         |
!!  3      | means that the user-supplied Subroutine RES signalled
!!         |
!!         | DLSODIS to halt the integration and return (IRES = 2).
!!         | Integration as far as T was achieved with no occurrence
!!         | of IRES = 2, but this flag was set on attempting the
!!         | next step.
!!         |
!! -1      | means an excessive amount of work (more than MXSTEP
!!         | steps) was done on this call, before completing the
!!         | requested task, but the integration was otherwise
!!         | successful as far as T.  (MXSTEP is an optional input
!!         | and is normally 500.)  To continue, the user may
!!         | simply reset ISTATE to a value .gt. 1 and call again
!!         | (the excess work step counter will be reset to 0).
!!         | In addition, the user may increase MXSTEP to avoid
!!         | this error return (see below on optional inputs).
!!         |
!! -2      | means too much accuracy was requested for the precision
!!         | of the machine being used.  This was detected before
!!         | completing the requested task, but the integration
!!         | was successful as far as T.  To continue, the tolerance
!!         | parameters must be reset, and ISTATE must be set
!!         | to 3.  The optional output TOLSF may be used for this
!!         | purpose.  (Note: If this condition is detected before
!!         | taking any steps, then an illegal input return
!!         | (ISTATE = -3) occurs instead.)
!!         |
!! -3      | means illegal input was detected, before taking any
!!         | integration steps.  See written message for details.
!!         | Note:  If the solver detects an infinite loop of calls
!!         | to the solver with illegal input, it will cause
!!         | the run to stop.
!!         |
!! -4      | means there were repeated error test failures on
!!         | one attempted step, before completing the requested
!!         | task, but the integration was successful as far as T.
!!         | The problem may have a singularity, or the input
!!         | may be inappropriate.
!!         |
!! -5      | means there were repeated convergence test failures on
!!         | one attempted step, before completing the requested
!!         | task, but the integration was successful as far as T.
!!         | This may be caused by an inaccurate Jacobian matrix.
!!         |
!! -6      | means EWT(i) became zero for some i during the
!!         | integration.  Pure relative error control (ATOL(i) = 0.0)
!!         | was requested on a variable which has now vanished.
!!         | the integration was successful as far as T.
!!         |
!! -7      | means that the user-supplied Subroutine RES set
!!         | its error flag (IRES = 3) despite repeated tries by
!!         | DLSODIS to avoid that condition.
!!         |
!! -8      | means that ISTATE was 0 on input but DLSODIS was unable
!!         | to compute the initial value of dy/dt.  See the
!!         | printed message for details.
!!         |
!! -9      | means a fatal error return flag came from the sparse
!!         | solver CDRV by way of DPRJIS or DSOLSS (numerical
!!         | factorization or backsolve).  This should never happen.
!!         | The integration was successful as far as T.
!!
!! Note: An error return with ISTATE = -1, -4, or -5
!! may mean that the sparsity structure of the
!! problem has changed significantly since it was last
!! determined (or input).  In that case, one can attempt to
!! complete the integration by setting ISTATE = 3 on the next
!! call, so that a new structure determination is done.
!!
!! Note:  Since the normal output value of ISTATE is 2,
!! it does not need to be reset for normal continuation.
!! similarly, ISTATE (= 3) need not be reset if RES told
!! DLSODIS to return because the calling program must change
!! the parameters of the problem.
!! Also, since a negative input value of ISTATE will be
!! regarded as illegal, a negative output value requires the
!! user to change it, and possibly other inputs, before
!! calling the solver again.
!!
!! IOPT
!!
!! : an integer flag to specify whether or not any optional
!! inputs are being used on this call.  Input only.
!! The optional inputs are listed separately below.
!!
!!          IOPT = 0 means no optional inputs are being used.
!!                   Default values will be used in all cases.
!!          IOPT = 1 means one or more optional inputs are being used.
!!
!! RWORK
!!
!! : a work array used for a mixture of real (double precision)
!! and integer work space.
!!
!! The length of RWORK (in real words) must be at least
!!```text
!!             20 + NYH*(MAXORD + 1) + 3*NEQ + LWM
!!```
!! where
!!```text
!!          NYH    = the initial value of NEQ,
!!          MAXORD = 12 (if METH = 1) or 5 (if METH = 2) (unless a
!!                   smaller value is given as an optional input),
!!          LWM = 2*NNZ + 2*NEQ + (NNZ+9*NEQ)/LENRAT   if MITER = 1,
!!          LWM = 2*NNZ + 2*NEQ + (NNZ+10*NEQ)/LENRAT  if MITER = 2.
!!```
!! in the above formulas,
!!```text
!!          NNZ    = number of nonzero elements in the iteration matrix
!!                   P = A - con*J  (con is a constant and J is the
!!                   Jacobian matrix dr/dy).
!!          LENRAT = the real to integer wordlength ratio (usually 1 in
!!                   single precision and 2 in double precision).
!!          (See the MF description for METH and MITER.)
!!```
!! Thus if MAXORD has its default value and NEQ is constant,
!! the minimum length of RWORK is:
!!```text
!!             20 + 16*NEQ + LWM  for MF = 11, 111, 311, 12, 212, 412,
!!             20 +  9*NEQ + LWM  for MF = 21, 121, 321, 22, 222, 422.
!!```
!! The above formula for LWM is only a crude lower bound.
!! The required length of RWORK cannot be readily predicted
!! in general, as it depends on the sparsity structure
!! of the problem.  Some experimentation may be necessary.
!!
!! The first 20 words of RWORK are reserved for conditional
!! and optional inputs and optional outputs.
!!
!! The following word in RWORK is a conditional input:
!!
!!        RWORK(1) = TCRIT = critical value of t which the solver
!!                 is not to overshoot.  Required if ITASK is
!!                 4 or 5, and ignored otherwise.  (See ITASK.)
!!
!! LRW
!!
!! : the length of the array RWORK, as declared by the user.
!! (This will be checked by the solver.)
!!
!! IWORK
!!
!! : an integer work array.  The length of IWORK must be at least
!!```text
!!      32 + 2*NEQ + NZA + NZC   for MOSS = 0,
!!      30                       for MOSS = 1 or 2,
!!      31 + NEQ + NZA           for MOSS = 3 or 4.
!!```
!! (NZA is the number of nonzero elements in matrix A, and
!! NZC is the number of nonzero elements in dr/dy.)
!!
!! In DLSODIS, IWORK is used for conditional and
!! optional inputs and optional outputs.
!!
!! The following two blocks of words in IWORK are conditional
!! inputs, required if MOSS = 0, 3, or 4, but not otherwise
!! (see the description of MF for MOSS).
!!
!!      IWORK(30+j) = IA(j)     (j=1,...,NEQ+1)
!!      IWORK(31+NEQ+k) = JA(k) (k=1,...,NZA)
!!
!! The two arrays IA and JA describe the sparsity structure
!! to be assumed for the matrix A.  JA contains the row
!! indices where nonzero elements occur, reading in columnwise
!! order, and IA contains the starting locations in JA of the
!! descriptions of columns 1,...,NEQ, in that order, with
!! IA(1) = 1.  Thus, for each column index j = 1,...,NEQ, the
!! values of the row index i in column j where a nonzero
!! element may occur are given by
!!
!!      i = JA(k),  where   IA(j) .le. k .lt. IA(j+1).
!!
!! If NZA is the total number of nonzero locations assumed,
!! then the length of the JA array is NZA, and IA(NEQ+1) must
!! be NZA + 1.  Duplicate entries are not allowed.
!! The following additional blocks of words are required
!! if MOSS = 0, but not otherwise.  If LC = 31 + NEQ + NZA, then
!!```text
!!      IWORK(LC+j) = IC(j)       (j=1,...,NEQ+1), and
!!      IWORK(LC+NEQ+1+k) = JC(k) (k=1,...,NZC)
!!```
!! The two arrays IC and JC describe the sparsity
!! structure to be assumed for the Jacobian matrix dr/dy.
!! They are used in the same manner as the above IA and JA
!! arrays.  If NZC is the number of nonzero locations
!! assumed, then the length of the JC array is NZC, and
!! IC(NEQ+1) must be NZC + 1.  Duplicate entries are not
!! allowed.
!!
!! LIW
!!
!! : the length of the array IWORK, as declared by the user.
!! (This will be checked by the solver.)
!!
!! Note:  The work arrays must not be altered between calls to DLSODIS
!! for the same problem, except possibly for the conditional and
!! optional inputs, and except for the last 3\*NEQ words of RWORK.
!! The latter space is used for internal scratch space, and so is
!! available for use by the user outside DLSODIS between calls, if
!! desired (but not for use by RES, ADDA, or JAC).
!!
!! MF
!!
!! : the method flag.  Used only for input.
!! MF has three decimal digits-- MOSS, METH, and MITER.
!! For standard options:
!!```text
!!       MF = 100*MOSS + 10*METH + MITER.
!!```
!! MOSS indicates the method to be used to obtain the sparsity
!! structure of the Jacobian matrix:
!!
!!  MOSS | Description
!!  ---- | -----------------------------------------------------
!!     0 | means the user has supplied IA, JA, IC, and JC
!!       | (see descriptions under IWORK above).
!!     1 | means the user has supplied JAC (see below) and
!!       | the structure will be obtained from NEQ initial
!!       | calls to JAC and NEQ initial calls to ADDA.
!!     2 | means the structure will be obtained from NEQ+1
!!       | initial calls to RES and NEQ initial calls to ADDA
!!     3 | like MOSS = 1, except user has supplied IA and JA.
!!     4 | like MOSS = 2, except user has supplied IA and JA.
!!
!! METH indicates the basic linear multistep method:
!!
!!  METH | Description
!!  ---- | -----------------------------------------------------
!!     1 | means the implicit Adams method.
!!     2 | means the method based on Backward
!!       | Differentiation Formulas (BDFs).
!!
!!  The BDF method is strongly preferred for stiff problems,
!!  while the Adams method is preferred when the problem is
!!  not stiff.  If the matrix A(t,y) is nonsingular,
!!  stiffness here can be taken to mean that of the explicit
!!  ODE system dy/dt = A-inverse \* g.  If A is singular,
!!  the concept of stiffness is not well defined.
!!
!!  If you do not know whether the problem is stiff, we
!!  recommend using METH = 2.  If it is stiff, the advantage
!!  of METH = 2 over METH = 1 will be great, while if it is
!!  not stiff, the advantage of METH = 1 will be slight.
!!  If maximum efficiency is important, some experimentation
!!  with METH may be necessary.
!!
!!  MITER indicates the corrector iteration method:
!!
!!  METH | Description
!!  ---- | -----------------------------------------------------
!!     1 | means chord iteration with a user-supplied
!!       | sparse Jacobian, given by Subroutine JAC.
!!       |
!!     2 | means chord iteration with an internally
!!       | generated (difference quotient) sparse
!!       | Jacobian (using NGP extra calls to RES per
!!       | dr/dy value, where NGP is an optional
!!       | output described below.)
!!
!! If MITER = 1 or MOSS = 1 or 3 the user must supply a
!! Subroutine JAC (the name is arbitrary) as described above
!! under JAC.  Otherwise, a dummy argument can be used.
!!
!! The standard choices for MF are:
!!
!!  MF        | Description
!!  --------- | -----------------------------------------------------
!!   21 or 22 | for a stiff problem with IA/JA and IC/JC
!!            |  supplied,
!!            |
!!   121      | for a stiff problem with JAC supplied, but not
!!            | IA/JA or IC/JC,
!!            |
!!   222      | for a stiff problem with neither IA/JA, IC/JC/,
!!            | nor JAC supplied,
!!            |
!!   321      | for a stiff problem with IA/JA and JAC supplied,
!!            | but not IC/JC,
!!            |
!!   422      | for a stiff problem with IA/JA supplied, but not
!!            | IC/JC or JAC.
!!
!!  The sparseness structure can be changed during the problem
!!  by making a call to DLSODIS with ISTATE = 3.
!!-----------------------------------------------------------------------
!! Optional Inputs.
!!
!! The following is a list of the optional inputs provided for in the
!! call sequence.  (See also Part 2.)  For each such input variable,
!! this table lists its name as used in this documentation, its
!! location in the call sequence, its meaning, and the default value.
!! The use of any of these inputs requires IOPT = 1, and in that
!! case all of these inputs are examined.  A value of zero for any
!! of these optional inputs will cause the default value to be used.
!! Thus to use a subset of the optional inputs, simply preload
!! locations 5 to 10 in RWORK and IWORK to 0.0 and 0 respectively, and
!! then set those of interest to nonzero values.
!!
!!  Name   | Location |     Meaning and Default Value
!!  ------ | -------- | --------------------------------------------------
!!  H0     | RWORK(5) | the step size to be attempted on the first step.
!!         |          | The default value is determined by the solver.
!!         |          |
!!  HMAX   | RWORK(6) | the maximum absolute step size allowed.
!!         |          | The default value is infinite.
!!         |          |
!!  HMIN   | RWORK(7) | the minimum absolute step size allowed.
!!         |          | The default value is 0.  (This lower bound is not
!!         |          | enforced on the final step before reaching TCRIT
!!         |          | when ITASK = 4 or 5.)
!!         |          |
!!  MAXORD | IWORK(5) | the maximum order to be allowed.  The default
!!         |          | value is 12 if METH = 1, and 5 if METH = 2.
!!         |          | If MAXORD exceeds the default value, it will
!!         |          | be reduced to the default value.
!!         |          | If MAXORD is changed during the problem, it may
!!         |          | cause the current order to be reduced.
!!         |          |
!!  MXSTEP | IWORK(6) | maximum number of (internally defined) steps
!!         |          | allowed during one call to the solver.
!!         |          | The default value is 500.
!!         |          |
!!  MXHNIL | IWORK(7) | maximum number of messages printed (per problem)
!!         |          | warning that T + H = T on a step (H = step size).
!!         |          | This must be positive to result in a non-default
!!         |          | value.  The default value is 10.
!!
!!#### Optional Outputs.
!!
!! As optional additional output from DLSODIS, the variables listed
!! below are quantities related to the performance of DLSODIS
!! which are available to the user.  These are communicated by way of
!! the work arrays, but also have internal mnemonic names as shown.
!!
!! Except where stated otherwise, all of these outputs are defined
!! on any successful return from DLSODIS, and on any return with
!! ISTATE = -1, -2, -4, -5, -6, or -7.  On a return with -3 (illegal
!! input) or -8, they will be unchanged from their existing values
!! (if any), except possibly for TOLSF, LENRW, and LENIW.
!!
!! On any error return, outputs relevant to the error will be defined,
!! as noted below.
!!
!! Name  | Location |     Meaning
!! ----- | -------- | ---------------------------------------------------
!! HU    | RWORK(11)| the step size in t last used (successfully).
!!       |          |
!! HCUR  | RWORK(12)| the step size to be attempted on the next step.
!!       |          |
!! TCUR  | RWORK(13)| the current value of the independent variable
!!       |          | which the solver has actually reached, i.e. the
!!       |          | current internal mesh point in t.  On output, TCUR
!!       |          | will always be at least as far as the argument
!!       |          | T, but may be farther (if interpolation was done).
!!       |          |
!! TOLSF | RWORK(14)| a tolerance scale factor, greater than 1.0,
!!       |          | computed when a request for too much accuracy was
!!       |          | detected (ISTATE = -3 if detected at the start of
!!       |          | the problem, ISTATE = -2 otherwise).  If ITOL is
!!       |          | left unaltered but RTOL and ATOL are uniformly
!!       |          | scaled up by a factor of TOLSF for the next call,
!!       |          | then the solver is deemed likely to succeed.
!!       |          | (The user may also ignore TOLSF and alter the
!!       |          | tolerance parameters in any other way appropriate.)
!!       |          |
!! NST   | IWORK(11)| the number of steps taken for the problem so far.
!!       |          |
!! NRE   | IWORK(12)| the number of residual evaluations (RES calls)
!!       |          | for the problem so far, excluding those for
!!       |          | structure determination (MOSS = 2 or 4).
!!       |          |
!! NJE   | IWORK(13)| the number of Jacobian evaluations (each involving
!!       |          | an evaluation of A and dr/dy) for the problem so
!!       |          | far, excluding those for structure determination
!!       |          | (MOSS = 1 or 3).  This equals the number of calls
!!       |          | to ADDA and (if MITER = 1) JAC.
!!       |          |
!! NQU   | IWORK(14)| the method order last used (successfully).
!!       |          |
!! NQCUR | IWORK(15)| the order to be attempted on the next step.
!!       |          |
!! IMXER | IWORK(16)| the index of the component of largest magnitude in
!!       |          | the weighted local error vector ( E(i)/EWT(i) ),
!!       |          | on an error return with ISTATE = -4 or -5.
!!       |          |
!! LENRW | IWORK(17)| the length of RWORK actually required.
!!       |          | This is defined on normal returns and on an illegal
!!       |          | input return for insufficient storage.
!!       |          |
!! LENIW | IWORK(18)| the length of IWORK actually required.
!!       |          | This is defined on normal returns and on an illegal
!!       |          | input return for insufficient storage.
!!       |          |
!! NNZ   | IWORK(19)| the number of nonzero elements in the iteration
!!       |          | matrix  P = A - con\*J  (con is a constant and
!!       |          | J is the Jacobian matrix dr/dy).
!!       |          |
!! NGP   | IWORK(20)| the number of groups of column indices, used in
!!       |          | difference quotient Jacobian aproximations if
!!       |          | MITER = 2.  This is also the number of extra RES
!!       |          | evaluations needed for each Jacobian evaluation.
!!       |          |
!! NLU   | IWORK(21)| the number of sparse LU decompositions for the
!!       |          | problem so far. (Excludes the LU decomposition
!!       |          | necessary when ISTATE = 0.)
!!       |          |
!! LYH   | IWORK(22)| the base address in RWORK of the history array YH,
!!       |          | described below in this list.
!!       |          |
!! IPIAN | IWORK(23)| the base address of the structure descriptor array
!!       |          | IAN, described below in this list.
!!       |          |
!! IPJAN | IWORK(24)| the base address of the structure descriptor array
!!       |          | JAN, described below in this list.
!!       |          |
!! NZL   | IWORK(25)| the number of nonzero elements in the strict lower
!!       |          | triangle of the LU factorization used in the chord
!!       |          | iteration.
!!       |          |
!! NZU   | IWORK(26)| the number of nonzero elements in the strict upper
!!       |          | triangle of the LU factorization used in the chord
!!       |          | iteration.  The total number of nonzeros in the
!!       |          | factorization is therefore NZL + NZU + NEQ.
!!
!! The following four arrays are segments of the RWORK array which
!! may also be of interest to the user as optional outputs.
!! For each array, the table below gives its internal name,
!! its base address, and its description.
!!
!! For YH and ACOR, the base addresses are in RWORK (a real array).
!! The integer arrays IAN and JAN are to be obtained by declaring an
!! integer array IWK and identifying IWK(1) with RWORK(21), using either
!! an equivalence statement or a subroutine call.  Then the base
!! addresses IPIAN (of IAN) and IPJAN (of JAN) in IWK are to be obtained
!! as optional outputs IWORK(23) and IWORK(24), respectively.
!!
!! Thus IAN(1) is IWK(ipian), etc.
!!
!! Name |  Base Address  |    Description
!! ---- | -------------- | ----------------------------------------------
!! IAN  | IPIAN (in IWK) | structure descriptor array of size NEQ + 1.
!! JAN  | IPJAN (in IWK) | structure descriptor array of size NNZ.
!!      |  (see above)   | IAN and JAN together describe the sparsity
!!      |                | structure of the iteration matrix
!!      |                |   P = A - con\*J,  as used by DLSODIS.
!!      |                | JAN contains the row indices of the nonzero
!!      |                | locations, reading in columnwise order, and
!!      |                | IAN contains the starting locations in JAN of
!!      |                | the descriptions of columns 1,...,NEQ, in
!!      |                | that order, with IAN(1) = 1.  Thus for each
!!      |                | j = 1,...,NEQ, the row indices i of the
!!      |                | nonzero locations in column j are
!!      |                | i = JAN(k),  IAN(j) .le. k .lt. IAN(j+1).
!!      |                | Note that IAN(NEQ+1) = NNZ + 1.
!! YH   |  LYH           | the Nordsieck history array, of size NYH by
!!      |   (optional    | (NQCUR + 1), where NYH is the initial value
!!      |    output)     | of NEQ.  For j = 0,1,...,NQCUR, column j+1
!!      |                | of YH contains HCUR\*\*j/factorial(j) times
!!      |                | the j-th derivative of the interpolating
!!      |                | polynomial currently representing the solution,
!!      |                | evaluated at t = TCUR.  The base address LYH
!!      |                | is another optional output, listed above.
!!      |                |
!! ACOR |   LENRW-NEQ+1  | array of size NEQ used for the accumulated
!!      |                | corrections on each step, scaled on output to
!!      |                | represent the estimated local error in y on the
!!      |                | last step.  This is the vector E in the
!!      |                | description of the error control. It is defined
!!      |                | only on a return from DLSODIS with ISTATE = 2.
!!
!!-----------------------------------------------------------------------
!!### Part 2.  Other Routines Callable.
!!
!! The following are optional calls which the user may make to
!! gain additional capabilities in conjunction with DLSODIS.
!! (The routines XSETUN and XSETF are designed to conform to the
!! SLATEC error handling package.)
!!
!! Form of Call                | Function
!! --------------------------- | ----------------------------------------
!!   CALL XSETUN(LUN)          | Set the logical unit number, LUN, for
!!                             | output of messages from DLSODIS, if
!!                             | The default is not desired.
!!                             | The default value of LUN is 6.
!!                             |
!!   CALL XSETF(MFLAG)         | Set a flag to control the printing of
!!                             | messages by DLSODIS.
!!                             |
!!                             |   MFLAG = 0 means do not print. (Danger:
!!                             |   This risks losing valuable information.)
!!                             |   MFLAG = 1 means print (the default).
!!                             |
!!                             | Either of the above calls may be made at
!!                             | any time and will take effect immediately.
!!                             |
!!   CALL DSRCMS(RSAV,ISAV,JOB)| saves and restores the contents of
!!                             | the internal Common blocks used by
!!                             | DLSODIS (see Part 3 below).
!!                             | RSAV must be a real array of length 224
!!                             | or more, and ISAV must be an integer
!!                             | array of length 71 or more.
!!                             |
!!                             |   JOB=1 means save into RSAV/ISAV.
!!                             |   JOB=2 means restore from RSAV/ISAV.
!!                             |
!!                             | DSRCMS is useful if one is
!!                             | interrupting a run and restarting
!!                             | later, or alternating between two or
!!                             | more problems solved with DLSODIS.
!!                             |
!!   CALL DINTDY(,,,,,)        | Provide derivatives of y, of various
!!        (see below)          | orders, at a specified point t, if
!!                             | desired.  It may be called only after
!!                             | a successful return from DLSODIS.
!!
!! The detailed instructions for using DINTDY are as follows.
!! The form of the call is:
!!```fortran
!!   LYH = IWORK(22)
!!   CALL DINTDY (T, K, RWORK(LYH), NYH, DKY, IFLAG)
!!```
!! The input parameters are:
!!
!! T
!!
!! : value of independent variable where answers are desired
!! (normally the same as the T last returned by DLSODIS).
!! For valid results, T must lie between TCUR - HU and TCUR.
!! (See optional outputs for TCUR and HU.)
!!
!! K
!!
!! : integer order of the derivative desired.  K must satisfy
!! 0 .le. K .le. NQCUR, where NQCUR is the current order
!! (see optional outputs).  The capability corresponding
!! to K = 0, i.e. computing y(t), is already provided
!! by DLSODIS directly.  Since NQCUR .ge. 1, the first
!! derivative dy/dt is always available with DINTDY.
!!
!! LYH
!!
!! : the base address of the history array YH, obtained
!! as an optional output as shown above.
!!
!! NYH
!!
!! : column length of YH, equal to the initial value of NEQ.
!!
!! The output parameters are:
!!
!! DKY
!!
!! : a real array of length NEQ containing the computed value
!! of the K-th derivative of y(t).
!!
!! IFLAG
!!
!! : integer flag, returned as 0 if K and T were legal,
!! -1 if K was illegal, and -2 if T was illegal.
!! On an error return, a message is also written.
!!-----------------------------------------------------------------------
!!### Part 3.  Save and Restore Program State
!!
!! If the solution of a given problem by DLSODIS is to be interrupted
!! and then later continued, such as when restarting an interrupted run
!! or alternating between two or more problems, the user should save,
!! following the return from the last DLSODIS call prior to the
!! interruption, the contents of the call sequence variables and the
!! internal state variables, and later restore these values before the
!! next DLSODIS call for that problem.  To save and restore the program
!! state, use Subroutines DSRCMS (see Part 2 above).
!!
!!-----------------------------------------------------------------------
!!### Part 4.  Optionally Replaceable Solver Routines.
!!
!! Below are descriptions of two routines in the DLSODIS package which
!! relate to the measurement of errors.  Either routine can be
!! replaced by a user-supplied version, if desired.  However, since such
!! a replacement may have a major impact on performance, it should be
!! done only when absolutely necessary, and only with great caution.
!! (Note: The means by which the package version of a routine is
!! superseded by the user's version may be system-dependent.)
!!
!!##### (a) DEWSET()
!! The following subroutine is called just before each internal
!! integration step, and sets the array of error weights, EWT, as
!! described under ITOL/RTOL/ATOL above:
!!```fortran
!!     SUBROUTINE DEWSET (NEQ, ITOL, RTOL, ATOL, YCUR, EWT)
!!```
!! where NEQ, ITOL, RTOL, and ATOL are as in the DLSODIS call sequence,
!! YCUR contains the current dependent variable vector, and
!! EWT is the array of weights set by DEWSET.
!!
!! If the user supplies this subroutine, it must return in EWT(i)
!! (i = 1,...,NEQ) a positive quantity suitable for comparing errors
!! in y(i) to.  The EWT array returned by DEWSET is passed to the DVNORM
!! routine (see below), and also used by DLSODIS in the computation
!! of the optional output IMXER, and the increments for difference
!! quotient Jacobians.
!!
!! In the user-supplied version of DEWSET, it may be desirable to use
!! the current values of derivatives of y.  Derivatives up to order NQ
!! are available from the history array YH, described above under
!! optional outputs.  In DEWSET, YH is identical to the YCUR array,
!! extended to NQ + 1 columns with a column length of NYH and scale
!! factors of H\*\*j/factorial(j).  On the first call for the problem,
!! given by NST = 0, NQ is 1 and H is temporarily set to 1.0.
!! NYH is the initial value of NEQ.  The quantities NQ, H, and NST
!! can be obtained by including in DEWSET the statements:
!!```fortran
!!     DOUBLE PRECISION RLS
!!     COMMON /DLS001/ RLS(218),ILS(37)
!!     NQ = ILS(33)
!!     NST = ILS(34)
!!     H = RLS(212)
!!```
!! Thus, for example, the current value of dy/dt can be obtained as
!! YCUR(NYH+i)/H  (i=1,...,NEQ)  (and the division by H is
!! unnecessary when NST = 0).
!!
!!#### (b) DVNORM()
!! The following is a real function routine which computes the weighted
!! root-mean-square norm of a vector v:
!!```text
!!     D = DVNORM (N, V, W)
!!```
!! where:
!!```text
!!   N = the length of the vector,
!!   V = real array of length N containing the vector,
!!   W = real array of length N containing weights,
!!   D = SQRT( (1/N) * sum(V(i)*W(i))**2 ).
!!```
!! DVNORM is called with N = NEQ and with W(i) = 1.0/EWT(i), where
!! EWT is as set by Subroutine DEWSET.
!!
!! If the user supplies this function, it should return a non-negative
!! value of DVNORM suitable for use in the error control in DLSODIS.
!! None of the arguments should be altered by DVNORM.
!! For example, a user-supplied DVNORM routine might:

!!  - substitute a max-norm of (V(i)\*w(I)) for the RMS-norm, or
!!  - ignore some components of V in the norm, with the effect of
!!    suppressing the error control on those components of y.
!!
!!-----------------------------------------------------------------------
!! References:
!! 1.  M. K. Seager and S. Balsdon,  LSODIS, A Sparse Implicit
!!     ODE Solver, in Proceedings of the IMACS 10th World Congress,
!!     Montreal, August 8-13, 1982.
!!
!! 2.  Alan C. Hindmarsh,  LSODE and LSODI, Two New Initial Value
!!     Ordinary Differential Equation Solvers,
!!     ACM-SIGNUM Newsletter, vol. 15, no. 4 (1980), pp. 10-11.
!!
!! 3.  S. C. Eisenstat, M. C. Gursky, M. H. Schultz, and A. H. Sherman,
!!     Yale Sparse Matrix Package: I. The Symmetric Codes,
!!     Int. J. Num. Meth. Eng., vol. 18 (1982), pp. 1145-1151.
!!
!! 4.  S. C. Eisenstat, M. C. Gursky, M. H. Schultz, and A. H. Sherman,
!!     Yale Sparse Matrix Package: II. The Nonsymmetric Codes,
!!     Research Report No. 114, Dept. of Computer Sciences, Yale
!!     University, 1977.
!!
!!-----------------------------------------------------------------------
!!### Pedigree:
!!
!! DLSODIS is derived from the 18 November 2003 version of
!! Livermore Solver for Ordinary Differential Equations package ODEPACK,
!! (Implicit form) with general Sparse Jacobian matrices.
!!
!! Authors:       Alan C. Hindmarsh
!!                Center for Applied Scientific Computing, L-561
!!                Lawrence Livermore National Laboratory
!!                Livermore, CA 94551
!! and
!!                Sheila Balsdon
!!                Zycor, Inc.
!!                Austin, TX 78741
!!
!!
!!-----------------------------------------------------------------------
!
! ### REVISION HISTORY  (YYYYMMDD)
!  19820714  DATE WRITTEN
!  19830812  Major update, based on recent LSODI and LSODES revisions:
!            Upgraded MDI in ODRV package: operates on M + M-transpose.
!            Numerous revisions in use of work arrays;
!            use wordlength ratio LENRAT; added IPISP & LRAT to Common;
!            added optional outputs IPIAN/IPJAN;
!            Added routine CNTNZU; added NZL and NZU to /LSS001/;
!            changed ADJLR call logic; added optional outputs NZL & NZU;
!            revised counter initializations; revised PREPI stmt. nos.;
!            revised difference quotient increment;
!            eliminated block /LSI001/, using IERPJ flag;
!            revised STODI logic after PJAC return;
!            revised tuning of H change and step attempts in STODI;
!            corrections to main prologue and comments throughout.
!  19870320  Corrected jump on test of umax in CDRV routine.
!  20010125  Numerous revisions: corrected comments throughout;
!            removed TRET from Common; rewrote EWSET with 4 loops;
!            fixed t test in INTDY; added Cray directives in STODI;
!            in STODI, fixed DELP init. and logic around PJAC call;
!            combined routines to save/restore Common;
!            passed LEVEL = 0 in error message calls (except run abort).
!  20010425  Major update: convert source lines to upper case;
!            added *DECK lines; changed from 1 to * in dummy dimensions;
!            changed names R1MACH/D1MACH to RUMACH/DUMACH;
!            renamed routines for uniqueness across single/double prec.;
!            converted intrinsic names to generic form;
!            removed ILLIN and NTREP (data loaded) from Common;
!            removed all 'own' variables from Common;
!            changed error messages to quoted strings;
!            replaced XERRWV/XERRWD with 1993 revised version;
!            converted prologues, comments, error messages to mixed case;
!            converted arithmetic IF statements to logical IF statements;
!            numerous corrections to prologues and internal comments.
!  20010507  Converted single precision source to double precision.
!  20020502  Corrected declarations in descriptions of user routines.
!  20031021  Fixed address offset bugs in Subroutine DPREPI.
!  20031027  Changed 0. to 0.0D0 in Subroutine DPREPI.
!  20031105  Restored 'own' variables to Common blocks, to enable
!            interrupt/restart feature.
!  20031112  Added SAVE statements for data-loaded constants.
!  20031117  Changed internal names NRE, LSAVR to NFE, LSAVF resp.
!
! -----------------------------------------------------------------------
!  Other routines in the DLSODIS package.
!
!  In addition to Subroutine DLSODIS, the DLSODIS package includes the
!  following subroutines and function routines:
!   DIPREPI  acts as an interface between DLSODIS and DPREPI, and also
!            does adjusting of work space pointers and work arrays.
!   DPREPI   is called by DIPREPI to compute sparsity and do sparse
!            matrix preprocessing.
!   DAINVGS  computes the initial value of the vector
!              dy/dt = A-inverse * g
!   ADJLR    adjusts the length of required sparse matrix work space.
!            It is called by DPREPI.
!   CNTNZU   is called by DPREPI and counts the nonzero elements in the
!            strict upper triangle of P + P-transpose.
!   JGROUP   is called by DPREPI to compute groups of Jacobian column
!            indices for use when MITER = 2.
!   DINTDY   computes an interpolated value of the y vector at t = TOUT.
!   DSTODI   is the core integrator, which does one step of the
!            integration and the associated error control.
!   DCFODE   sets all method coefficients and test constants.
!   DPRJIS   computes and preprocesses the Jacobian matrix J = dr/dy
!            and the Newton iteration matrix P = A - h*l0*J.
!   DSOLSS   manages solution of linear system in chord iteration.
!   DEWSET   sets the error weight vector EWT before each step.
!   DVNORM   computes the weighted RMS-norm of a vector.
!   DSRCMS   is a user-callable routine to save and restore
!            the contents of the internal Common blocks.
!   ODRV     constructs a reordering of the rows and columns of
!            a matrix by the minimum degree algorithm.  ODRV is a
!            driver routine which calls Subroutines MD, MDI, MDM,
!            MDP, MDU, and SRO.  See Ref. 2 for details.  (The ODRV
!            module has been modified since Ref. 2, however.)
!   CDRV     performs reordering, symbolic factorization, numerical
!            factorization, or linear system solution operations,
!            depending on a path argument IPATH.  CDRV is a
!            driver routine which calls Subroutines NROC, NSFC,
!            NNFC, NNSC, and NNTC.  See Ref. 3 for details.
!            DLSODIS uses CDRV to solve linear systems in which the
!            coefficient matrix is  P = A - con*J, where A is the
!            matrix for the linear system A(t,y)*dy/dt = g(t,y),
!            con is a scalar, and J is an approximation to
!            the Jacobian dr/dy.  Because CDRV deals with rowwise
!            sparsity descriptions, CDRV works with P-transpose, not P.
!            DLSODIS also uses CDRV to solve the linear system
!              A(t,y)*dy/dt = g(t,y)  for dy/dt when ISTATE = 0.
!            (For this, CDRV works with A-transpose, not A.)
!   XERRWD, XSETUN, XSETF, IXSAV, and handle the printing of all
!            error messages and warnings.  XERRWD is machine-dependent.
!  Note:  DVNORM, IXSAV, and are function routines.
!  All the others are subroutines.
!
!==================================================================================================================================!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!==================================================================================================================================!
recursive subroutine dlsodis(me,Neq,Y,Ydoti,T,Tout,Itol,Rtol,Atol,Itask,Istate,Iopt,Rwork,Lrw,Iwork,Liw,Mf)

    class(odepack_class), intent(inout) :: me   !! the solver state
    logical :: first_step   !! the first step of the problem (ISTATE = 1)
    integer                      :: Neq(*)
    real(wp)                :: Y(*)
    real(wp)                :: Ydoti(*)
    real(wp), intent(inout) :: T
    real(wp), intent(in) :: Tout
    integer, intent(in) :: Itol
    real(wp), intent(in) :: Rtol(*)
    real(wp), intent(in) :: Atol(*)
    integer, intent(in) :: Itask
    integer, intent(inout) :: Istate
    integer, intent(in) :: Iopt
    integer, intent(in) :: Lrw
    real(wp),intent(inout) :: Rwork(Lrw)
    integer, allocatable :: iwm(:)   !! the integer work space of the sparse solvers
    integer, intent(in) :: Liw
    integer,intent(inout)        :: Iwork(Liw)
    integer, intent(in) :: Mf

    real(wp) :: atoli, ayi, big, ewti, h0, hmax, hmx, rh, rtoli, size, sum, tcrit, tdist, tnext, tol, tolsf, tp, w0
    integer :: i, i1, i2, ier, iflag, igo, imax, imul, imxer, ipflag, ipgo, irem, ires, j, kgo, leniw, lenrw, lenyht, &
             & lia, lic, lja, ljc, lrtem, lwtem, lyd0, lyhd, lyhn, mf1, ncolm
    logical       :: ihit
    integer, parameter :: lenrat = 2   !! number of integers per real (storage units)
    integer, parameter :: mxhnl0 = 10, mxstp0 = 500   !! default MXHNIL, MXSTEP
    integer, parameter :: mord(2) = [12, 5]   !! default maximum orders (Adams, BDF)
    character(60) :: msg
    !


    ! -----------------------------------------------------------------------
    !  The following two internal Common blocks contain
    !  (a) variables which are local to any subroutine but whose values must
    !      be preserved between calls to the routine ("own" variables), and
    !  (b) variables which are communicated between subroutines.
    !  The block DLS001 is declared in subroutines DLSODIS, DIPREPI, DPREPI,
    !  DINTDY, DSTODI, DPRJIS, and DSOLSS.
    !  The block DLSS01 is declared in subroutines DLSODIS, DAINVGS,
    !  DIPREPI, DPREPI, DPRJIS, and DSOLSS.
    !  Groups of variables are replaced by dummy arrays in the Common
    !  declarations in routines where those variables are not used.
    ! -----------------------------------------------------------------------
    ! -----------------------------------------------------------------------
    !  In the Data statement below, set LENRAT equal to the ratio of
    !  the wordlength for a real number to that for an integer.  Usually,
    !  LENRAT = 1 for single precision and 2 for double precision.  If the
    !  true ratio is not an integer, use the next smaller integer (.ge. 1),
    ! -----------------------------------------------------------------------
    ! -----------------------------------------------------------------------
    !  Block A.
    !  This code block is executed on every call.
    !  It tests ISTATE and ITASK for legality and branches appropirately.
    !  If ISTATE .gt. 1 but the flag INIT shows that initialization has
    !  not yet been done, an error return occurs.
    !  If ISTATE = 0 or 1 and TOUT = T, return immediately.
    ! -----------------------------------------------------------------------
    ihit = .false.
    first_step = .false.
    if ( Istate<0 .or. Istate>3 ) then
        ! -----------------------------------------------------------------------
        !  Block I.
        !  The following block handles all error returns due to illegal input
        !  (ISTATE = -3), as detected before calling the core integrator.
        !  First the error message routine is called.  If the illegal input
        !  is a negative ISTATE, the run is aborted (apparent infinite loop).
        ! -----------------------------------------------------------------------
        msg = 'DLSODIS- ISTATE (=I1) illegal.'
        call me%xerrwd(msg,30,1,0,1,Istate,0,0,0.0_wp,0.0_wp)
        if ( Istate>=0 ) then
            call illegal_input()
            return
        endif
        !
        msg = 'DLSODIS- Run aborted.. apparent infinite loop.    '
        call me%xerrwd(msg,50,303,2,0,0,0,0,0.0_wp,0.0_wp)
        return
    else
        if ( Itask<1 .or. Itask>5 ) then
            msg = 'DLSODIS- ITASK (=I1) illegal. '
            call me%xerrwd(msg,30,2,0,1,Itask,0,0,0.0_wp,0.0_wp)
            call illegal_input()
            return
        else
            if ( Istate<=1 ) then
                me%dls1%init = 0
                if ( Tout==T ) return
            elseif ( me%dls1%init==0 ) then
                msg = 'DLSODIS-ISTATE .gt. 1 but DLSODIS not initialized.'
                call me%xerrwd(msg,50,3,0,0,0,0,0,0.0_wp,0.0_wp)
                call illegal_input()
                return
            endif
            if ( Istate/=2 ) then   ! (ISTATE = 2: skip to the stop conditions, Block D)
                ! -----------------------------------------------------------------------
                !  Block B.
                !  The next code block is executed for the initial call (ISTATE = 0 or 1)
                !  or for a continuation call with parameter changes (ISTATE = 3).
                !  It contains checking of all inputs and various initializations.
                !  If ISTATE = 0 or 1, the final setting of work space pointers, the
                !  matrix preprocessing, and other initializations are done in Block C.
                !
                !  First check legality of the non-optional inputs NEQ, ITOL, IOPT, and
                !  MF.
                ! -----------------------------------------------------------------------
                if ( Neq(1)<=0 ) then
                    msg = 'DLSODIS- NEQ (=I1) .lt. 1     '
                    call me%xerrwd(msg,30,4,0,1,Neq(1),0,0,0.0_wp,0.0_wp)
                    call illegal_input()
                    return
                else
                    if ( Istate>1 ) then
                        if ( Neq(1)>me%dls1%n ) then
                            msg = 'DLSODIS- ISTATE = 3 and NEQ increased (I1 to I2). '
                            call me%xerrwd(msg,50,5,0,2,me%dls1%n,Neq(1),0,0.0_wp,0.0_wp)
                            call illegal_input()
                            return
                        endif
                    endif
                    me%dls1%n = Neq(1)
                    if ( Itol<1 .or. Itol>4 ) then
                        msg = 'DLSODIS- ITOL (=I1) illegal.  '
                        call me%xerrwd(msg,30,6,0,1,Itol,0,0,0.0_wp,0.0_wp)
                        call illegal_input()
                        return
                    elseif ( Iopt<0 .or. Iopt>1 ) then
                        msg = 'DLSODIS- IOPT (=I1) illegal.  '
                        call me%xerrwd(msg,30,7,0,1,Iopt,0,0,0.0_wp,0.0_wp)
                        call illegal_input()
                        return
                    else
                        me%dlss%moss = Mf/100
                        mf1 = Mf - 100*me%dlss%moss
                        me%dls1%meth = mf1/10
                        me%dls1%miter = mf1 - 10*me%dls1%meth
                        if ( me%dlss%moss<0 .or. me%dlss%moss>4 ) then
                            call mf_illegal()
                            return
                        endif
                        if ( me%dls1%miter==2 .and. me%dlss%moss==1 ) me%dlss%moss = me%dlss%moss + 1
                        if ( me%dls1%miter==2 .and. me%dlss%moss==3 ) me%dlss%moss = me%dlss%moss + 1
                        if ( me%dls1%miter==1 .and. me%dlss%moss==2 ) me%dlss%moss = me%dlss%moss - 1
                        if ( me%dls1%miter==1 .and. me%dlss%moss==4 ) me%dlss%moss = me%dlss%moss - 1
                        if ( me%dls1%meth<1 .or. me%dls1%meth>2 ) then
                            call mf_illegal()
                            return
                        endif
                        if ( me%dls1%miter<1 .or. me%dls1%miter>2 ) then
                            call mf_illegal()
                            return
                        endif
                        !  Next process and check the optional inputs. --------------------------
                        if ( Iopt==1 ) then
                            me%dls1%maxord = Iwork(5)
                            if ( me%dls1%maxord<0 ) then
                                msg = 'DLSODIS- MAXORD (=I1) .lt. 0  '
                                call me%xerrwd(msg,30,11,0,1,me%dls1%maxord,0,0,0.0_wp,0.0_wp)
                                call illegal_input()
                                return
                            else
                                if ( me%dls1%maxord==0 ) me%dls1%maxord = 100
                                me%dls1%maxord = min(me%dls1%maxord,mord(me%dls1%meth))
                                me%dls1%mxstep = Iwork(6)
                                if ( me%dls1%mxstep<0 ) then
                                    msg = 'DLSODIS- MXSTEP (=I1) .lt. 0  '
                                    call me%xerrwd(msg,30,12,0,1,me%dls1%mxstep,0,0,0.0_wp,0.0_wp)
                                    call illegal_input()
                                    return
                                else
                                    if ( me%dls1%mxstep==0 ) me%dls1%mxstep = mxstp0
                                    me%dls1%mxhnil = Iwork(7)
                                    if ( me%dls1%mxhnil<0 ) then
                                        msg = 'DLSODIS- MXHNIL (=I1) .lt. 0  '
                                        call me%xerrwd(msg,30,13,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                                        call illegal_input()
                                        return
                                    else
                                        if ( me%dls1%mxhnil==0 ) me%dls1%mxhnil = mxhnl0
                                        if ( Istate<=1 ) then
                                            h0 = Rwork(5)
                                            if ( (Tout-T)*h0<0.0_wp ) then
                                                msg = 'DLSODIS- TOUT (=R1) behind T (=R2)      '
                                                call me%xerrwd(msg,40,14,0,0,0,0,2,Tout,T)
                                                msg = '      Integration direction is given by H0 (=R1)  '
                                                call me%xerrwd(msg,50,14,0,0,0,0,1,h0,0.0_wp)
                                                call illegal_input()
                                                return
                                            endif
                                        endif
                                        hmax = Rwork(6)
                                        if ( hmax<0.0_wp ) then
                                            msg = 'DLSODIS- HMAX (=R1) .lt. 0.0  '
                                            call me%xerrwd(msg,30,15,0,0,0,0,1,hmax,0.0_wp)
                                            call illegal_input()
                                            return
                                        else
                                            me%dls1%hmxi = 0.0_wp
                                            if ( hmax>0.0_wp ) me%dls1%hmxi = 1.0_wp/hmax
                                            me%dls1%hmin = Rwork(7)
                                            if ( me%dls1%hmin<0.0_wp ) then
                                                msg = 'DLSODIS- HMIN (=R1) .lt. 0.0  '
                                                call me%xerrwd(msg,30,16,0,0,0,0,1,me%dls1%hmin,0.0_wp)
                                                call illegal_input()
                                                return
                                            endif
                                        endif
                                    endif
                                endif
                            endif
                        else
                            me%dls1%maxord = mord(me%dls1%meth)
                            me%dls1%mxstep = mxstp0
                            me%dls1%mxhnil = mxhnl0
                            if ( Istate<=1 ) h0 = 0.0_wp
                            me%dls1%hmxi = 0.0_wp
                            me%dls1%hmin = 0.0_wp
                        endif
                        !  Check RTOL and ATOL for legality. ------------------------------------
                        rtoli = Rtol(1)
                        atoli = Atol(1)
                        do i = 1, me%dls1%n
                            if ( Itol>=3 ) rtoli = Rtol(i)
                            if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
                            if ( rtoli<0.0_wp ) then
                                msg = 'DLSODIS- RTOL(=I1) is R1 .lt. 0.0       '
                                call me%xerrwd(msg,40,19,0,1,i,0,1,rtoli,0.0_wp)
                                call illegal_input()
                                return
                            elseif ( atoli<0.0_wp ) then
                                msg = 'DLSODIS- ATOL(=I1) is R1 .lt. 0.0       '
                                call me%xerrwd(msg,40,20,0,1,i,0,1,atoli,0.0_wp)
                                call illegal_input()
                                return
                            endif
                        enddo
                        ! -----------------------------------------------------------------------
                        !  Compute required work array lengths, as far as possible, and test
                        !  these against LRW and LIW.  Then set tentative pointers for work
                        !  arrays.  Pointers to RWORK/IWORK segments are named by prefixing L to
                        !  the name of the segment.  E.g., the segment YH starts at RWORK(LYH).
                        !  Segments of RWORK (in order) are denoted  WM, YH, SAVR, EWT, ACOR.
                        !  The required length of the matrix work space WM is not yet known,
                        !  and so a crude minimum value is used for the initial tests of LRW
                        !  and LIW, and YH is temporarily stored as far to the right in RWORK
                        !  as possible, to leave the maximum amount of space for WM for matrix
                        !  preprocessing.  Thus if MOSS .ne. 2 or 4, some of the segments of
                        !  RWORK are temporarily omitted, as they are not needed in the
                        !  preprocessing.  These omitted segments are: ACOR if ISTATE = 1,
                        !  EWT and ACOR if ISTATE = 3 and MOSS = 1, and SAVR, EWT, and ACOR if
                        !  ISTATE = 3 and MOSS = 0.
                        ! -----------------------------------------------------------------------
                        me%dlss%lrat = lenrat
                        if ( Istate<=1 ) me%dls1%nyh = me%dls1%n
                        if ( me%dls1%miter==1 ) me%dlss%lwmin = 4*me%dls1%n + 10*me%dls1%n/me%dlss%lrat
                        if ( me%dls1%miter==2 ) me%dlss%lwmin = 4*me%dls1%n + 11*me%dls1%n/me%dlss%lrat
                        me%dlss%lenyh = (me%dls1%maxord+1)*me%dls1%nyh
                        me%dlss%lrest = me%dlss%lenyh + 3*me%dls1%n
                        lenrw = 20 + me%dlss%lwmin + me%dlss%lrest
                        Iwork(17) = lenrw
                        leniw = 30
                        if ( me%dlss%moss/=1 .and. me%dlss%moss/=2 ) leniw = leniw + me%dls1%n + 1
                        Iwork(18) = leniw
                        if ( lenrw>Lrw ) then
                            call rwork_insufficient()
                            return
                        endif
                        if ( leniw>Liw ) then
                            call iwork_insufficient()
                            return
                        endif
                        lia = 31
                        if ( me%dlss%moss/=1 .and. me%dlss%moss/=2 ) leniw = leniw + Iwork(lia+me%dls1%n) - 1
                        Iwork(18) = leniw
                        if ( leniw>Liw ) then
                            call iwork_insufficient()
                            return
                        endif
                        lja = lia + me%dls1%n + 1
                        lia = min(lia,Liw)
                        lja = min(lja,Liw)
                        lic = leniw + 1
                        if ( me%dlss%moss==0 ) leniw = leniw + me%dls1%n + 1
                        Iwork(18) = leniw
                        if ( leniw>Liw ) then
                            call iwork_insufficient()
                            return
                        endif
                        if ( me%dlss%moss==0 ) leniw = leniw + Iwork(lic+me%dls1%n) - 1
                        Iwork(18) = leniw
                        if ( leniw>Liw ) then
                            call iwork_insufficient()
                            return
                        endif
                        ljc = lic + me%dls1%n + 1
                        lic = min(lic,Liw)
                        ljc = min(ljc,Liw)
                        me%dls1%lwm = 21
                        if ( Istate<=1 ) me%dls1%nq = Istate
                        ncolm = min(me%dls1%nq+1,me%dls1%maxord+2)
                        me%dlss%lenyhm = ncolm*me%dls1%nyh
                        lenyht = me%dlss%lenyhm
                        imul = 2
                        if ( Istate==3 ) imul = me%dlss%moss
                        if ( Istate==3 .and. me%dlss%moss==3 ) imul = 1
                        if ( me%dlss%moss==2 .or. me%dlss%moss==4 ) imul = 3
                        lrtem = lenyht + imul*me%dls1%n
                        lwtem = Lrw - 20 - lrtem
                        me%dlss%lenwk = lwtem
                        lyhn = me%dls1%lwm + lwtem
                        me%dls1%lsavf = lyhn + lenyht
                        me%dls1%lewt = me%dls1%lsavf + me%dls1%n
                        me%dls1%lacor = me%dls1%lewt + me%dls1%n
                        me%dlss%istatc = Istate
                        if ( Istate<=1 ) then
                            ! -----------------------------------------------------------------------
                            !  Block C.
                            !  The next block is for the initial call only (ISTATE = 0 or 1).
                            !  It contains all remaining initializations, the call to DAINVGS
                            !  (if ISTATE = 0), the sparse matrix preprocessing, and the
                            !  calculation if the initial step size.
                            !  The error weights in EWT are inverted after being loaded.
                            ! -----------------------------------------------------------------------
                            me%dls1%lyh = lyhn
                            Iwork(22) = me%dls1%lyh
                            me%dls1%tn = T
                            me%dls1%nst = 0
                            me%dls1%nfe = 0
                            me%dls1%h = 1.0_wp
                            me%dlss%nnz = 0
                            me%dlss%ngp = 0
                            me%dlss%nzl = 0
                            me%dlss%nzu = 0
                            !  Load the initial value vector in YH.----------------------------------
                            do i = 1, me%dls1%n
                                Rwork(i+me%dls1%lyh-1) = Y(i)
                            enddo
                            if ( Istate==1 ) then
                                !  Initial dy/dt was supplied.  Load it into YH (LYD0 points to YH(*,2).)
                                lyd0 = me%dls1%lyh + me%dls1%nyh
                                do i = 1, me%dls1%n
                                    Rwork(i+lyd0-1) = Ydoti(i)
                                enddo
                            endif
                            !  Load and invert the EWT array.  (H is temporarily set to 1.0.)--------
                            call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                            do i = 1, me%dls1%n
                                if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                                    call ewt_not_positive()
                                    return
                                endif
                                Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                            enddo
                            !  Call DIPREPI and DPREPI to do sparse matrix preprocessing.------------
                            me%dls1%lacor = min(me%dls1%lacor,Lrw)
                            call diprepi(me,Neq,Y,Ydoti,Rwork,Lrw,Iwork(lia),Iwork(lja),Iwork(lic),Iwork(ljc),ipflag)
                            lenrw = me%dls1%lwm - 1 + me%dlss%lenwk + me%dlss%lrest
                            Iwork(17) = lenrw
                            if ( ipflag/=-1 ) Iwork(23) = me%dlss%ipian
                            if ( ipflag/=-1 ) Iwork(24) = me%dlss%ipjan
                            ipgo = -ipflag + 1
                            select case (ipgo)
                            case (2)
                                call rwork_insufficient_for_dprepi()
                                return
                            case (3)
                                call rwork_insufficient_for_jgroup()
                                return
                            case (4)
                                call rwork_insufficient_for_odrv()
                                return
                            case (5)
                                call odrv_error()
                                return
                            case (6)
                                call rwork_insufficient_for_cdrv()
                                return
                            case (7)
                                call cdrv_error()
                                return
                            case (8,9)
                                call ires_error_in_dprepi()
                                return
                            case default
                                Iwork(22) = me%dls1%lyh
                                if ( lenrw>Lrw ) then
                                    call rwork_insufficient()
                                    return
                                endif
                                !  Compute initial dy/dt, if necessary, and load it into YH.-------------
                                lyd0 = me%dls1%lyh + me%dls1%n
                                if ( Istate==0 ) then
                                    call take_iwk(me, me%dlss%lrat*me%dlss%lenwk, iwm)
                                    call dainvgs(me,Neq,T,Y,Rwork(me%dls1%lwm),iwm,Rwork(me%dls1%lacor),Rwork(lyd0),ier)
                                    call give_iwk(me, iwm)
                                    me%dls1%nfe = me%dls1%nfe + 1
                                    igo = ier + 1
                                    select case (igo)
                                    case (2)
                                        !  DAINVGS failed because RES set IRES to 2 or 3. -----------------------
                                        msg = 'DLSODIS- Attempt to initialize dy/dt failed       '
                                        call me%xerrwd(msg,50,209,0,0,0,0,0,0.0_wp,0.0_wp)
                                        msg = '      because residual routine set its error flag '
                                        call me%xerrwd(msg,50,209,0,0,0,0,0,0.0_wp,0.0_wp)
                                        msg = '      to IRES = (I1)'
                                        call me%xerrwd(msg,20,209,0,1,ier,0,0,0.0_wp,0.0_wp)
                                        Istate = -8
                                        return
                                    case (3,4)
                                        !  DAINVGS failed because matrix A was singular. ------------------------
                                        msg = 'DLSODIS- Attempt to initialize dy/dt failed because matrix A'
                                        call me%xerrwd(msg,60,208,0,0,0,0,0,0.0_wp,0.0_wp)
                                        msg = '     was singular.  CDRV returned zero pivot error flag.    '
                                        call me%xerrwd(msg,60,208,0,0,0,0,0,0.0_wp,0.0_wp)
                                        msg = 'DAINVGS set its error flag to IER = (I1)'
                                        call me%xerrwd(msg,40,208,0,1,ier,0,0,0.0_wp,0.0_wp)
                                        Istate = -8
                                        return
                                    case default
                                    endselect
                                endif
                                !  Check TCRIT for legality (ITASK = 4 or 5). ---------------------------
                                if ( Itask==4 .or. Itask==5 ) then
                                    tcrit = Rwork(1)
                                    if ( (tcrit-Tout)*(Tout-T)<0.0_wp ) then
                                        call tcrit_behind_tout()
                                        return
                                    endif
                                    if ( h0/=0.0_wp .and. (T+h0-tcrit)*h0>0.0_wp ) h0 = tcrit - T
                                endif
                                !  Initialize all remaining parameters. ---------------------------------
                                me%dls1%uround = epsilon(0.0_wp)
                                me%dls1%jstart = 0
                                Rwork(me%dls1%lwm) = sqrt(me%dls1%uround)
                                me%dls1%nhnil = 0
                                me%dls1%nje = 0
                                me%dlss%nlu = 0
                                me%dls1%nslast = 0
                                me%dls1%hu = 0.0_wp
                                me%dls1%nqu = 0
                                me%dls1%ccmax = 0.3_wp
                                me%dls1%maxcor = 3
                                me%dls1%msbp = 20
                                me%dls1%mxncf = 10
                                ! -----------------------------------------------------------------------
                                !  The coding below computes the step size, H0, to be attempted on the
                                !  first step, unless the user has supplied a value for this.
                                !  First check that TOUT - T differs significantly from zero.
                                !  A scalar tolerance quantity TOL is computed, as MAX(RTOL(i))
                                !  if this is positive, or MAX(ATOL(i)/ABS(Y(i))) otherwise, adjusted
                                !  so as to be between 100*UROUND and 1.0E-3.
                                !  Then the computed value H0 is given by..
                                !                                       NEQ
                                !    H0**2 = TOL / ( w0**-2 + (1/NEQ) * Sum ( YDOT(i)/ywt(i) )**2  )
                                !                                        1
                                !  where   w0      = MAX ( ABS(T), ABS(TOUT) ),
                                !          YDOT(i) = i-th component of initial value of dy/dt,
                                !          ywt(i)  = EWT(i)/TOL  (a weight for y(i)).
                                !  The sign of H0 is inferred from the initial values of TOUT and T.
                                ! -----------------------------------------------------------------------
                                if ( h0==0.0_wp ) then
                                    tdist = abs(Tout-T)
                                    w0 = max(abs(T),abs(Tout))
                                    if ( tdist<2.0_wp*me%dls1%uround*w0 ) then
                                        msg = 'DLSODIS- TOUT(=R1) too close to T(=R2) to start integration.'
                                        call me%xerrwd(msg,60,22,0,0,0,0,2,Tout,T)
                                        call illegal_input()
                                        return
                                    else
                                        tol = Rtol(1)
                                        if ( Itol>2 ) then
                                            do i = 1, me%dls1%n
                                                tol = max(tol,Rtol(i))
                                            enddo
                                        endif
                                        if ( tol<=0.0_wp ) then
                                            atoli = Atol(1)
                                            do i = 1, me%dls1%n
                                                if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
                                                ayi = abs(Y(i))
                                                if ( ayi/=0.0_wp ) tol = max(tol,atoli/ayi)
                                            enddo
                                        endif
                                        tol = max(tol,100.0_wp*me%dls1%uround)
                                        tol = min(tol,0.001_wp)
                                        sum = dvnorm(me%dls1%n,Rwork(lyd0),Rwork(me%dls1%lewt))
                                        sum = 1.0_wp/(tol*w0*w0) + tol*sum**2
                                        h0 = 1.0_wp/sqrt(sum)
                                        h0 = min(h0,tdist)
                                        h0 = sign(h0,Tout-T)
                                    endif
                                endif
                                !  Adjust H0 if necessary to meet HMAX bound. ---------------------------
                                rh = abs(h0)*me%dls1%hmxi
                                if ( rh>1.0_wp ) h0 = h0/rh
                                !  Load H with H0 and scale YH(*,2) by H0. ------------------------------
                                me%dls1%h = h0
                                do i = 1, me%dls1%n
                                    Rwork(i+lyd0-1) = h0*Rwork(i+lyd0-1)
                                enddo
                                first_step = .true.   ! (skip Block D, and the EWT update before the first step)
                            endselect
                        else
                            ! -----------------------------------------------------------------------
                            !  ISTATE = 3.  Move YH to its new location.
                            !  Note that only the part of YH needed for the next step, namely
                            !  MIN(NQ+1,MAXORD+2) columns, is actually moved.
                            !  A temporary error weight array EWT is loaded if MOSS = 2 or 4.
                            !  Sparse matrix processing is done in DIPREPI/DPREPI.
                            !  If MAXORD was reduced below NQ, then the pointers are finally set
                            !  so that SAVR is identical to (YH*,MAXORD+2)
                            ! -----------------------------------------------------------------------
                            lyhd = me%dls1%lyh - lyhn
                            imax = lyhn - 1 + me%dlss%lenyhm
                            !  Move YH.  Move right if LYHD < 0; move left if LYHD > 0. -------------
                            if ( lyhd<0 ) then
                                do i = lyhn, imax
                                    j = imax + lyhn - i
                                    Rwork(j) = Rwork(j+lyhd)
                                enddo
                            endif
                            if ( lyhd>0 ) then
                                do i = lyhn, imax
                                    Rwork(i) = Rwork(i+lyhd)
                                enddo
                            endif
                            me%dls1%lyh = lyhn
                            Iwork(22) = me%dls1%lyh
                            if ( me%dlss%moss==2 .or. me%dlss%moss==4 ) then
                                !  Temporarily load EWT if MOSS = 2 or 4.
                                call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                                do i = 1, me%dls1%n
                                    if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                                        call ewt_not_positive()
                                        return
                                    endif
                                    Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                                enddo
                            endif
                            !  DIPREPI and DPREPI do sparse matrix preprocessing. -------------------
                            me%dls1%lsavf = min(me%dls1%lsavf,Lrw)
                            me%dls1%lewt = min(me%dls1%lewt,Lrw)
                            me%dls1%lacor = min(me%dls1%lacor,Lrw)
                            call diprepi(me,Neq,Y,Ydoti,Rwork,Lrw,Iwork(lia),Iwork(lja),Iwork(lic),Iwork(ljc),ipflag)
                            lenrw = me%dls1%lwm - 1 + me%dlss%lenwk + me%dlss%lrest
                            Iwork(17) = lenrw
                            if ( ipflag/=-1 ) Iwork(23) = me%dlss%ipian
                            if ( ipflag/=-1 ) Iwork(24) = me%dlss%ipjan
                            ipgo = -ipflag + 1
                            select case (ipgo)
                            case (2)
                                call rwork_insufficient_for_dprepi()
                                return
                            case (3)
                                call rwork_insufficient_for_jgroup()
                                return
                            case (4)
                                call rwork_insufficient_for_odrv()
                                return
                            case (5)
                                call odrv_error()
                                return
                            case (6)
                                call rwork_insufficient_for_cdrv()
                                return
                            case (7)
                                call cdrv_error()
                                return
                            case (8,9)
                                call ires_error_in_dprepi()
                                return
                            case default
                                Iwork(22) = me%dls1%lyh
                                lyd0 = me%dls1%lyh + me%dls1%n
                                if ( lenrw>Lrw ) then
                                    call rwork_insufficient()
                                    return
                                endif
                                !  Set flag to signal changes to DSTODI.---------------------------------
                                me%dls1%jstart = -1
                                if ( me%dls1%nq>me%dls1%maxord ) then
                                    !  MAXORD was reduced below NQ.  Copy YH(*,MAXORD+2) into YDOTI. --------
                                    do i = 1, me%dls1%n
                                        Ydoti(i) = Rwork(i+me%dls1%lsavf-1)
                                    enddo
                                endif
                                if ( me%dls1%n/=me%dls1%nyh ) then
                                    !  NEQ was reduced.  Zero part of YH to avoid undefined references. -----
                                    i1 = me%dls1%lyh + me%dls1%l*me%dls1%nyh
                                    i2 = me%dls1%lyh + (me%dls1%maxord+1)*me%dls1%nyh - 1
                                    if ( i1<=i2 ) then
                                        do i = i1, i2
                                            Rwork(i) = 0.0_wp
                                        enddo
                                    endif
                                endif
                            endselect
                        endif
                    endif
                endif
            endif   ! (ISTATE /= 2)
        endif
        ! -----------------------------------------------------------------------
        !  Block D.
        !  The next code block is for continuation calls only (ISTATE = 2 or 3)
        !  and is to check stop conditions before taking a step.
        ! -----------------------------------------------------------------------
        if ( .not.first_step ) then
            BLOCKD: block
                me%dls1%nslast = me%dls1%nst
                select case (Itask)
                case (2)
                    exit BLOCKD
                case (3)
                    tp = me%dls1%tn - me%dls1%hu*(1.0_wp+100.0_wp*me%dls1%uround)
                    if ( (tp-Tout)*me%dls1%h>0.0_wp ) then
                        msg = 'DLSODIS- ITASK = I1 and TOUT (=R1) behind TCUR - HU (= R2)  '
                        call me%xerrwd(msg,60,23,0,1,Itask,0,2,Tout,tp)
                        call illegal_input()
                        return
                    else
                        if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
                            call return_at_tn()
                            return
                        endif
                        exit BLOCKD
                    endif
                case (4)
                    tcrit = Rwork(1)
                    if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                        call tcrit_behind_tcur()
                        return
                    endif
                    if ( (tcrit-Tout)*me%dls1%h<0.0_wp ) then
                        call tcrit_behind_tout()
                        return
                    endif
                    if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
                        call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                        if ( iflag/=0 ) then
                            call trouble_in_dintdy()
                            return
                        endif
                        T = Tout
                        call return_ok()
                        return
                    endif
                case (5)
                    tcrit = Rwork(1)
                    if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                        call tcrit_behind_tcur()
                        return
                    endif
                case default
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) exit BLOCKD
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    if ( iflag/=0 ) then
                        call trouble_in_dintdy()
                        return
                    endif
                    T = Tout
                    call return_ok()
                    return
                endselect
                hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                if ( ihit ) then
                    call return_at_tn()
                    return
                endif
                tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                    me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                    if ( Istate==2 ) me%dls1%jstart = -2
                endif
            end block BLOCKD
        endif   ! (.not.first_step)
    endif
    ! -----------------------------------------------------------------------
    !  Block E.
    !  The next block is normally executed for all calls and contains
    !  the call to the one-step core integrator DSTODI.
    !
    !  This is a looping point for the integration steps.
    !
    !  First check for too many steps being taken, update EWT (if not at
    !  start of problem), check for too much accuracy being requested, and
    !  check for H below the roundoff level in T.
    ! -----------------------------------------------------------------------
    STEP: do
        if ( .not.first_step ) then
            if ( (me%dls1%nst-me%dls1%nslast)>=me%dls1%mxstep ) then
                ! -----------------------------------------------------------------------
                !  Block H.
                !  The following block handles all unsuccessful returns other than
                !  those for illegal input.  First the error message routine is called.
                !  If there was an error test or convergence test failure, IMXER is set.
                !  Then Y is loaded from YH and T is set to TN.
                !  The optional outputs are loaded into the work arrays before returning.
                ! -----------------------------------------------------------------------
                !  The maximum number of steps was taken before reaching TOUT. ----------
                msg = 'DLSODIS- At current T (=R1), MXSTEP (=I1) steps   '
                call me%xerrwd(msg,50,201,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      taken on this call before reaching TOUT     '
                call me%xerrwd(msg,50,201,0,1,me%dls1%mxstep,0,1,me%dls1%tn,0.0_wp)
                Istate = -1
                call error_return_with_ydoti()
                return
            else
                call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                do i = 1, me%dls1%n
                    if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                        !  EWT(i) .le. 0.0 for some i (not at start of problem). ----------------
                        ewti = Rwork(me%dls1%lewt+i-1)
                        msg = 'DLSODIS- At T (=R1), EWT(I1) has become R2 .le. 0.'
                        call me%xerrwd(msg,50,202,0,1,i,0,2,me%dls1%tn,ewti)
                        Istate = -6
                        call error_return()
                        return
                    else
                        Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                    endif
                enddo
            endif
        endif
        first_step = .false.
        tolsf = me%dls1%uround*dvnorm(me%dls1%n,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
        if ( tolsf<=1.0_wp ) then
            if ( (me%dls1%tn+me%dls1%h)==me%dls1%tn ) then
                me%dls1%nhnil = me%dls1%nhnil + 1
                if ( me%dls1%nhnil<=me%dls1%mxhnil ) then
                    msg = 'DLSODIS- Warning..Internal T (=R1) and H (=R2) are'
                    call me%xerrwd(msg,50,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '      such that in the machine, T + H = T on the next step  '
                    call me%xerrwd(msg,60,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '     (H = step size). Solver will continue anyway.'
                    call me%xerrwd(msg,50,101,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                    if ( me%dls1%nhnil>=me%dls1%mxhnil ) then
                        msg = 'DLSODIS- Above warning has been issued I1 times.  '
                        call me%xerrwd(msg,50,102,0,0,0,0,0,0.0_wp,0.0_wp)
                        msg = '     It will not be issued again for this problem.'
                        call me%xerrwd(msg,50,102,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                    endif
                endif
            endif
            ! -----------------------------------------------------------------------
            !      CALL DSTODI(NEQ,Y,YH,NYH,YH1,EWT,SAVF,SAVR,ACOR,WM,WM,RES,
            !                  ADDA,JAC,DPRJIS,DSOLSS)
            !  Note: SAVF in DSTODI occupies the same space as YDOTI in DLSODIS.
            ! -----------------------------------------------------------------------
            call take_iwk(me, me%dlss%lrat*me%dlss%lenwk, iwm)
            call dstodi(me,Neq,Y,Rwork(me%dls1%lyh),me%dls1%nyh,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt), &
                      & Ydoti,Rwork(me%dls1%lsavf),Rwork(me%dls1%lacor),           &
                      & Rwork(me%dls1%lwm),iwm,dprjis,dsolss)
            call give_iwk(me, iwm)
            kgo = 1 - me%dls1%kflag
            select case (kgo)
            case (2)
                !  KFLAG = -1.  Error test failed repeatedly or with ABS(H) = HMIN. -----
                msg = 'DLSODIS- At T (=R1) and step size H (=R2), the    '
                call me%xerrwd(msg,50,204,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '     error test failed repeatedly or with ABS(H) = HMIN     '
                call me%xerrwd(msg,60,204,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -4
                call compute_imxer()
                return
            case (3)
                !  KFLAG = -2.  Convergence failed repeatedly or with ABS(H) = HMIN. ----
                msg = 'DLSODIS- At T (=R1) and step size H (=R2), the    '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      corrector convergence failed repeatedly     '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      or with ABS(H) = HMIN   '
                call me%xerrwd(msg,30,205,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -5
                call compute_imxer()
                return
            case (4)
            case (5)
                !  IRES = 3 returned by RES, despite retries by DSTODI. -----------------
                msg = 'DLSODIS- At T (=R1) residual routine returned     '
                call me%xerrwd(msg,50,206,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '    error IRES = 3 repeatedly.'
                call me%xerrwd(msg,30,206,1,0,0,0,0,me%dls1%tn,0.0_wp)
                Istate = -7
                call error_return()
                return
            case (6)
                !  KFLAG = -5.  Fatal error flag returned by DPRJIS or DSOLSS (CDRV). ---
                msg = 'DLSODIS- At T (=R1) and step size H (=R2), a fatal'
                call me%xerrwd(msg,50,207,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      error flag was returned by CDRV (by way of  '
                call me%xerrwd(msg,50,207,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      Subroutine DPRJIS or DSOLSS)      '
                call me%xerrwd(msg,40,207,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -9
                call error_return_with_ydoti()
                return
            case default
                !
                !  KGO = 1:success; 2:error test failure; 3:convergence failure;
                !        4:RES ordered return; 5:RES returned error;
                !        6:fatal error from CDRV via DPRJIS or DSOLSS.
                ! -----------------------------------------------------------------------
                !  Block F.
                !  The following block handles the case of a successful return from the
                !  core integrator (KFLAG = 0).  Test for stop conditions.
                ! -----------------------------------------------------------------------
                me%dls1%init = 1
                select case (Itask)
                case (2)
                case (3)
                    !  ITASK = 3.  Jump to exit if TOUT was reached. ------------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                case (4)
                    !  ITASK = 4.  See if TOUT or TCRIT was reached.  Adjust H if necessary.
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) then
                        hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                        ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                        if ( .not.(ihit) ) then
                            tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                            if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                                me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                                me%dls1%jstart = -2
                            endif
                            cycle STEP
                        endif
                    else
                        call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                        T = Tout
                        call return_ok()
                        return
                    endif
                case (5)
                    !  ITASK = 5.  See if TCRIT was reached and jump to exit. ---------------
                    hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                    ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                case default
                    !  ITASK = 1.  If TOUT has been reached, interpolate. -------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    T = Tout
                    call return_ok()
                    return
                endselect
            endselect
        else
            tolsf = tolsf*2.0_wp
            if ( me%dls1%nst==0 ) then
                msg = 'DLSODIS- At start of problem, too much accuracy   '
                call me%xerrwd(msg,50,26,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      requested for precision of machine..  See TOLSF (=R1) '
                call me%xerrwd(msg,60,26,0,0,0,0,1,tolsf,0.0_wp)
                Rwork(14) = tolsf
                call illegal_input()
                return
            else
                !  Too much accuracy requested for machine precision. -------------------
                msg = 'DLSODIS- At T (=R1), too much accuracy requested  '
                call me%xerrwd(msg,50,203,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      for precision of machine..  See TOLSF (=R2) '
                call me%xerrwd(msg,50,203,0,0,0,0,2,me%dls1%tn,tolsf)
                Rwork(14) = tolsf
                Istate = -2
                call error_return()
                return
            endif
        endif
        ! -----------------------------------------------------------------------
        !  Block G.
        !  The following block handles all successful returns from DLSODIS.
        !  if ITASK .ne. 1, Y is loaded from YH and T is set accordingly.
        !  ISTATE is set to 2, and the optional outputs are loaded into the
        !  work arrays before returning.
        ! -----------------------------------------------------------------------
        call return_at_tn()
        return
    enddo STEP

contains

    subroutine return_at_tn()   ! (label 300)
        integer :: i
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        T = me%dls1%tn
        if ( Itask==4 .or. Itask==5 ) then
            if ( ihit ) T = tcrit
        endif
        call return_ok()
    end subroutine return_at_tn

    subroutine return_ok()   ! (label 400)
        Istate = 2
        if ( me%dls1%kflag==-3 ) Istate = 3
        Rwork(11) = me%dls1%hu
        Rwork(12) = me%dls1%h
        Rwork(13) = me%dls1%tn
        Iwork(11) = me%dls1%nst
        Iwork(12) = me%dls1%nfe
        Iwork(13) = me%dls1%nje
        Iwork(14) = me%dls1%nqu
        Iwork(15) = me%dls1%nq
        Iwork(19) = me%dlss%nnz
        Iwork(20) = me%dlss%ngp
        Iwork(21) = me%dlss%nlu
        Iwork(25) = me%dlss%nzl
        Iwork(26) = me%dlss%nzu
    end subroutine return_ok

    subroutine compute_imxer()   ! (label 500)
        integer :: i
        big = 0.0_wp
        imxer = 1
        do i = 1, me%dls1%n
            size = abs(Rwork(i+me%dls1%lacor-1)*Rwork(i+me%dls1%lewt-1))
            if ( big<size ) then
                big = size
                imxer = i
            endif
        enddo
        Iwork(16) = imxer
        !  Compute residual if relevant. ----------------------------------------
        call error_return_with_ydoti()
    end subroutine compute_imxer

    subroutine error_return_with_ydoti()   ! (label 600)
        integer :: i
        lyd0 = me%dls1%lyh + me%dls1%nyh
        do i = 1, me%dls1%n
            Rwork(i+me%dls1%lsavf-1) = Rwork(i+lyd0-1)/me%dls1%h
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        ires = 1
        call me%call_ode_res(Neq,me%dls1%tn,Y,Rwork(me%dls1%lsavf),Ydoti,ires)
        me%dls1%nfe = me%dls1%nfe + 1
        if ( ires>1 ) then
            msg = 'DLSODIS- Residual routine set its flag IRES       '
            call me%xerrwd(msg,50,210,0,0,0,0,0,0.0_wp,0.0_wp)
            msg = '      to (I1) when called for final output.       '
            call me%xerrwd(msg,50,210,0,1,ires,0,0,0.0_wp,0.0_wp)
        endif
        call error_outputs()
    end subroutine error_return_with_ydoti

    subroutine error_return()   ! (label 700)
        integer :: i
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        call error_outputs()
    end subroutine error_return

    subroutine error_outputs()   ! (label 800)
        T = me%dls1%tn
        Rwork(11) = me%dls1%hu
        Rwork(12) = me%dls1%h
        Rwork(13) = me%dls1%tn
        Iwork(11) = me%dls1%nst
        Iwork(12) = me%dls1%nfe
        Iwork(13) = me%dls1%nje
        Iwork(14) = me%dls1%nqu
        Iwork(15) = me%dls1%nq
        Iwork(19) = me%dlss%nnz
        Iwork(20) = me%dlss%ngp
        Iwork(21) = me%dlss%nlu
        Iwork(25) = me%dlss%nzl
        Iwork(26) = me%dlss%nzu
    end subroutine error_outputs

    subroutine mf_illegal()   ! (label 900)
        msg = 'DLSODIS- MF (=I1) illegal.    '
        call me%xerrwd(msg,30,8,0,1,Mf,0,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine mf_illegal

    subroutine rwork_insufficient()   ! (label 1000)
        msg = 'DLSODIS- RWORK length is insufficient to proceed. '
        call me%xerrwd(msg,50,17,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENRW (=I1), exceeds LRW (=I2)'
        call me%xerrwd(msg,60,17,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine rwork_insufficient

    subroutine iwork_insufficient()   ! (label 1100)
        msg = 'DLSODIS- IWORK length is insufficient to proceed. '
        call me%xerrwd(msg,50,18,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENIW (=I1), exceeds LIW (=I2)'
        call me%xerrwd(msg,60,18,0,2,leniw,Liw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine iwork_insufficient

    subroutine ewt_not_positive()   ! (label 1200)
        ewti = Rwork(me%dls1%lewt+i-1)
        msg = 'DLSODIS- EWT(I1) is R1 .le. 0.0         '
        call me%xerrwd(msg,40,21,0,1,i,0,1,ewti,0.0_wp)
        call illegal_input()
    end subroutine ewt_not_positive

    subroutine tcrit_behind_tcur()   ! (label 1300)
        msg = 'DLSODIS- ITASK = 4 or 5 and TCRIT (=R1) behind TCUR (=R2)   '
        call me%xerrwd(msg,60,24,0,0,0,0,2,tcrit,me%dls1%tn)
        call illegal_input()
    end subroutine tcrit_behind_tcur

    subroutine tcrit_behind_tout()   ! (label 1400)
        msg = 'DLSODIS- ITASK = 4 or 5 and TCRIT (=R1) behind TOUT (=R2)   '
        call me%xerrwd(msg,60,25,0,0,0,0,2,tcrit,Tout)
        call illegal_input()
    end subroutine tcrit_behind_tout

    subroutine trouble_in_dintdy()   ! (label 1500)
        msg = 'DLSODIS- Trouble in DINTDY.  ITASK = I1, TOUT = R1'
        call me%xerrwd(msg,50,27,0,1,Itask,0,1,Tout,0.0_wp)
        call illegal_input()
    end subroutine trouble_in_dintdy

    subroutine rwork_insufficient_for_dprepi()   ! (label 1600)
        msg = 'DLSODIS- RWORK length insufficient (for Subroutine DPREPI). '
        call me%xerrwd(msg,60,28,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENRW (=I1), exceeds LRW (=I2)'
        call me%xerrwd(msg,60,28,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine rwork_insufficient_for_dprepi

    subroutine rwork_insufficient_for_jgroup()   ! (label 1700)
        msg = 'DLSODIS- RWORK length insufficient (for Subroutine JGROUP). '
        call me%xerrwd(msg,60,29,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENRW (=I1), exceeds LRW (=I2)'
        call me%xerrwd(msg,60,29,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine rwork_insufficient_for_jgroup

    subroutine rwork_insufficient_for_odrv()   ! (label 1800)
        msg = 'DLSODIS- RWORK length insufficient (for Subroutine ODRV).   '
        call me%xerrwd(msg,60,30,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENRW (=I1), exceeds LRW (=I2)'
        call me%xerrwd(msg,60,30,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine rwork_insufficient_for_odrv

    subroutine odrv_error()   ! (label 1900)
        msg = 'DLSODIS- Error from ODRV in Yale Sparse Matrix Package.     '
        call me%xerrwd(msg,60,31,0,0,0,0,0,0.0_wp,0.0_wp)
        imul = (me%dlss%iys-1)/me%dls1%n
        irem = me%dlss%iys - imul*me%dls1%n
        msg = '      At T (=R1), ODRV returned error flag = I1*NEQ + I2.   '
        call me%xerrwd(msg,60,31,0,2,imul,irem,1,me%dls1%tn,0.0_wp)
        call illegal_input()
    end subroutine odrv_error

    subroutine rwork_insufficient_for_cdrv()   ! (label 2000)
        msg = 'DLSODIS- RWORK length insufficient (for Subroutine CDRV).   '
        call me%xerrwd(msg,60,32,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENRW (=I1), exceeds LRW (=I2)'
        call me%xerrwd(msg,60,32,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine rwork_insufficient_for_cdrv

    subroutine cdrv_error()   ! (label 2100)
        msg = 'DLSODIS- Error from CDRV in Yale Sparse Matrix Package.     '
        call me%xerrwd(msg,60,33,0,0,0,0,0,0.0_wp,0.0_wp)
        imul = (me%dlss%iys-1)/me%dls1%n
        irem = me%dlss%iys - imul*me%dls1%n
        msg = '      At T (=R1), CDRV returned error flag = I1*NEQ + I2.   '
        call me%xerrwd(msg,60,33,0,2,imul,irem,1,me%dls1%tn,0.0_wp)
        if ( imul==2 ) then
            msg = '        Duplicate entry in sparsity structure descriptors.  '
            call me%xerrwd(msg,60,33,0,0,0,0,0,0.0_wp,0.0_wp)
        endif
        if ( imul==3 .or. imul==6 ) then
            msg = '        Insufficient storage for NSFC (called by CDRV).     '
            call me%xerrwd(msg,60,33,0,0,0,0,0,0.0_wp,0.0_wp)
        endif
        call illegal_input()
    end subroutine cdrv_error

    subroutine ires_error_in_dprepi()   ! (label 2200)
        msg = 'DLSODIS- At T (=R1) residual routine (called by DPREPI)     '
        call me%xerrwd(msg,60,34,0,0,0,0,0,0.0_wp,0.0_wp)
        ier = -ipflag - 5
        msg = '     returned error IRES (=I1)'
        call me%xerrwd(msg,30,34,0,1,ier,0,1,me%dls1%tn,0.0_wp)
        !
        call illegal_input()
    end subroutine ires_error_in_dprepi

    subroutine illegal_input()   ! (label 2300)
        Istate = -3
    end subroutine illegal_input

end subroutine dlsodis

!----------------------------------------------------------------------------------------------------------------------------------!
!==================================================================================================================================!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!==================================================================================================================================!
!>
!!### Synopsis
!!
!! DLSOIBT: Livermore Solver for Ordinary differential equations given
!!          in Implicit form, with Block-Tridiagonal Jacobian treatment.
!!
!! DLSOIBT solves the initial value problem for linearly implicit
!! systems of first order ODEs,
!!```text
!!     A(t,y) * dy/dt = g(t,y),  where A(t,y) is a square matrix,
!!```
!! or, in component form,
!!```text
!!     ( a   * ( dy / dt ))  + ... +  ( a     * ( dy   / dt ))  =
!!        i,1      1                     i,NEQ      NEQ
!!
!!      =   g ( t, y, y ,..., y    )   ( i = 1,...,NEQ )
!!           i      1   2       NEQ
!!```
!! If A is singular, this is a differential-algebraic system.
!!
!! DLSOIBT is a variant version of the DLSODI package, for the case where
!! the matrices A, dg/dy, and d(A*s)/dy are all block-tridiagonal.
!!
!! This version is in double precision.
!!
!!-----------------------------------------------------------------------
!!### Summary of Usage.
!!
!! Communication between the user and the DLSOIBT package, for normal
!! situations, is summarized here.  This summary describes only a subset
!! of the full set of options available.  See the full description for
!! details, including optional communication, nonstandard options,
!! and instructions for special situations.  See also the example
!! problem (with program and output) following this summary.
!!
!! **A.** First, provide a subroutine of the form:
!!```fortran
!!               SUBROUTINE RES (NEQ, T, Y, S, R, IRES)
!!               DOUBLE PRECISION T, Y(*), S(*), R(*)
!!```
!! which computes the residual function
!!```text
!!     r = g(t,y)  -  A(t,y) * s
!!```
!! as a function of t and the vectors y and s.  (s is an internally
!! generated approximation to dy/dt.)  The arrays Y and S are inputs
!! to the RES routine and should not be altered.  The residual
!! vector is to be stored in the array R.  The argument IRES should be
!! ignored for casual use of DLSOIBT.  (For uses of IRES, see the
!! paragraph on RES in the full description below.)
!!
!! **B.** Next, identify the block structure of the matrices A = A(t,y) and
!! dr/dy.  DLSOIBT must deal internally with a linear combination, P, of
!! these two matrices.  The matrix P (hence both A and dr/dy) must have
!! a block-tridiagonal form with fixed structure parameters
!!
!!        MB = block size, MB .ge. 1, and
!!        NB = number of blocks in each direction, NB .ge. 4,
!!
!! with MB\*NB = NEQ.  In each of the NB block-rows of the matrix P
!! (each consisting of MB consecutive rows), the nonzero elements are
!! to lie in three consecutive MB by MB blocks.  In block-rows
!! 2 through NB - 1, these are centered about the main diagonal.
!!
!! in block-rows 1 and NB, they are the diagonal blocks and the two
!! blocks adjacent to the diagonal block.  (Thus block positions (1,3)
!! and (NB,NB-2) can be nonzero.)
!!
!! Alternatively, P (hence A and dr/dy) may be only approximately
!! equal to matrices with this form, and DLSOIBT should still succeed.
!! The block-tridiagonal matrix P is described by three arrays,
!! each of size MB by MB by NB:
!!
!!         PA = array of diagonal blocks,
!!         PB = array of superdiagonal (and one subdiagonal) blocks, and
!!         PC = array of subdiagonal (and one superdiagonal) blocks.
!!
!! Specifically, the three MB by MB blocks in the k-th block-row of P
!! are stored in (reading across):
!!
!!         PC(*,*,k) = block to the left of the diagonal block,
!!         PA(*,*,k) = diagonal block, and
!!         PB(*,*,k) = block to the right of the diagonal block,
!!
!! except for k = 1, where the three blocks (reading across) are
!!
!!         PA(*,*,1) (= diagonal block), PB(*,*,1), and PC(*,*,1),
!!
!! and k = NB, where they are
!!
!!         PB(*,*,NB), PC(*,*,NB), and PA(*,*,NB) (= diagonal block).
!!
!! (Each asterisk \* stands for an index that ranges from 1 to MB.)
!!
!! **C.** You must also provide a subroutine of the form:
!!```fortran
!!     SUBROUTINE ADDA (NEQ, T, Y, MB, NB, PA, PB, PC)
!!     DOUBLE PRECISION T, Y(*), PA(MB,MB,NB), PB(MB,MB,NB), PC(MB,MB,NB)
!!```
!! which adds the nonzero blocks of the matrix A = A(t,y) to the
!! contents of the arrays PA, PB, and PC, following the structure
!! description in Paragraph B above.
!! T and the Y array are input and should not be altered.
!! Thus the affect of ADDA should be the following:
!!```fortran
!!     DO K = 1,NB
!!       DO J = 1,MB
!!         DO I = 1,MB
!!           PA(I,J,K) = PA(I,J,K) +
!!             ( (I,J) element of K-th diagonal block of A)
!!           PB(I,J,K) = PB(I,J,K) +
!!             ( (I,J) element of block in block position (K,K+1) of A,
!!             or in block position (NB,NB-2) if K = NB)
!!           PC(I,J,K) = PC(I,J,K) +
!!             ( (I,J) element of block in block position (K,K-1) of A,
!!             or in block position (1,3) if K = 1)
!!         ENDDO
!!       ENDDO
!!     ENDDO
!!```
!!
!! **D.** For the sake of efficiency, you are encouraged to supply the
!! Jacobian matrix dr/dy in closed form, where r = g(t,y) - A(t,y)\*s
!! (s = a fixed vector) as above.  If dr/dy is being supplied,
!! use MF = 21, and provide a subroutine of the form:
!!```fortran
!!     SUBROUTINE JAC (NEQ, T, Y, S, MB, NB, PA, PB, PC)
!!     DOUBLE PRECISION T, Y(*), S(*), PA(MB,MB,NB), PB(MB,MB,NB), &
!!    &                 PC(MB,MB,NB)
!!```
!! which computes dr/dy as a function of t, y, and s.  Here T, Y, and
!! S are inputs, and the routine is to load dr/dy into PA, PB, PC,
!! according to the structure description in Paragraph B above.
!!
!! That is, load the diagonal blocks into PA, the superdiagonal blocks
!! (and block (NB,NB-2) ) into PB, and the subdiagonal blocks (and
!! block (1,3) ) into PC.  The blocks in block-row k of dr/dy are to
!! be loaded into PA(\*,\*,k), PB(\*,\*,k), and PC(\*,\*,k).
!!
!! Only nonzero elements need be loaded, and the indexing
!! of PA, PB, and PC is the same as in the ADDA routine.
!!
!! Note that if A is independent of Y (or this dependence
!! is weak enough to be ignored) then JAC is to compute dg/dy.
!!
!! If it is not feasible to provide a JAC routine, use
!! MF = 22, and DLSOIBT will compute an approximate Jacobian
!! internally by difference quotients.
!!
!! **E.** Next decide whether or not to provide the initial value of the
!! derivative vector dy/dt.  If the initial value of A(t,y) is
!! nonsingular (and not too ill-conditioned), you may let DLSOIBT compute
!! this vector (ISTATE = 0).  (DLSOIBT will solve the system A\*s = g for
!! s, with initial values of A and g.)  If A(t,y) is initially
!! singular, then the system is a differential-algebraic system, and
!! you must make use of the particular form of the system to compute the
!! initial values of y and dy/dt.  In that case, use ISTATE = 1 and
!! load the initial value of dy/dt into the array YDOTI.
!!
!! The input array YDOTI and the initial Y array must be consistent with
!! the equations A\*dy/dt = g.  This implies that the initial residual
!! r = g(t,y) - A(t,y)\*YDOTI  must be approximately zero.
!!
!! **F.** Write a main program which calls Subroutine DLSOIBT once for
!! each point at which answers are desired.  This should also provide
!! for possible use of logical unit 6 for output of error messages by
!! DLSOIBT.  on the first call to DLSOIBT, supply arguments as follows:
!!
!! RES
!!
!! : name of user subroutine for residual function r.
!!
!! ADDA
!!
!! : name of user subroutine for computing and adding A(t,y).
!!
!! JAC
!!
!! : name of user subroutine for Jacobian matrix dr/dy
!! (MF = 21).  If not used, pass a dummy name.
!!
!! Note: the names for the RES and ADDA routines and (if used) the
!! JAC routine must be declared External in the calling program.
!!
!! NEQ
!!
!! : number of scalar equations in the system.
!!
!! Y
!!
!! : array of initial values, of length NEQ.
!!
!! YDOTI
!!
!! : array of length NEQ (containing initial dy/dt if ISTATE = 1).
!!
!! T
!!
!! : the initial value of the independent variable.
!!
!! TOUT
!!
!! : first point where output is desired (.ne. T).
!!
!! ITOL
!!
!! : 1 or 2 according as ATOL (below) is a scalar or array.
!!
!! RTOL
!!
!! : relative tolerance parameter (scalar).
!!
!! ATOL
!!
!! : absolute tolerance parameter (scalar or array).
!! the estimated local error in y(i) will be controlled so as
!! to be roughly less (in magnitude) than
!!```text
!!             EWT(i) = RTOL*ABS(Y(i)) + ATOL     if ITOL = 1, or
!!             EWT(i) = RTOL*ABS(Y(i)) + ATOL(i)  if ITOL = 2.
!!```
!! Thus the local error test passes if, in each component,
!! either the absolute error is less than ATOL (or ATOL(i)),
!! or the relative error is less than RTOL.
!! Use RTOL = 0.0 for pure absolute error control, and
!! use ATOL = 0.0 (or ATOL(i) = 0.0) for pure relative error
!! control.  Caution: Actual (global) errors may exceed these
!! local tolerances, so choose them conservatively.
!!
!! ITASK
!!
!! : 1 for normal computation of output values of y at t = TOUT.
!!
!! ISTATE
!!
!! : integer flag (input and output).  Set ISTATE = 1 if the
!! initial dy/dt is supplied, and 0 otherwise.
!!
!! IOPT
!!
!! : 0 to indicate no optional inputs used.
!!
!! RWORK
!!
!! : real work array of length at least:
!!
!!             22 + 9*NEQ + 3*MB*MB*NB        for MF = 21 or 22.
!!
!! LRW
!!
!! : declared length of RWORK (in user's dimension).
!!
!! IWORK
!!
!! : integer work array of length at least 20 + NEQ.
!! Input in IWORK(1) the block size MB and in IWORK(2) the
!! number NB of blocks in each direction along the matrix A.
!! These must satisfy  MB .ge. 1, NB .ge. 4, and MB\*NB = NEQ.
!!
!! LIW
!!
!! : declared length of IWORK (in user's dimension).
!!
!! MF
!!
!! : method flag.  Standard values are:
!!
!!          21 for a user-supplied Jacobian.
!!          22 for an internally generated Jacobian.
!!
!!  For other choices of MF, see the paragraph on MF in
!!  the full description below.
!!
!! Note that the main program must declare arrays Y, YDOTI, RWORK, IWORK,
!! and possibly ATOL.
!!
!! **G.** The output from the first call (or any call) is:
!!
!! Y
!!
!! : array of computed values of y(t) vector.
!!
!! T
!!
!! : corresponding value of independent variable (normally TOUT).
!!
!! ISTATE
!!
!! : ISTATE values:
!!
!!  value | description
!!  ----- | -----------------------------------------------------------
!!     2  | if DLSOIBT was successful, negative otherwise.
!!    -1  | means excess work done on this call (check all inputs).
!!    -2  | means excess accuracy requested (tolerances too small).
!!    -3  | means illegal input detected (see printed message).
!!    -4  | means repeated error test failures (check all inputs).
!!    -5  | means repeated convergence failures (perhaps bad Jacobian
!!        | supplied or wrong choice of tolerances).
!!    -6  | means error weight became zero during problem. (Solution
!!        | component i vanished, and ATOL or ATOL(i) = 0.)
!!    -7  | cannot occur in casual use.
!!    -8  | means DLSOIBT was unable to compute the initial dy/dt.
!!        | In casual use, this means A(t,y) is initially singular.
!!        | Supply YDOTI and use ISTATE = 1 on the first call.
!!
!! If DLSOIBT returns ISTATE = -1, -4, or -5, then the output of
!! DLSOIBT also includes YDOTI = array containing residual vector
!! r = g - A \* dy/dt  evaluated at the current t, y, and dy/dt.
!!
!! **H.** To continue the integration after a successful return, simply
!! reset TOUT and call DLSOIBT again.  No other parameters need be reset.
!!
!!-----------------------------------------------------------------------
!!### Example Problem.
!!
!! The following is an example problem, with the coding needed
!! for its solution by DLSOIBT.  The problem comes from the partial
!! differential equation (the Burgers equation)
!!```text
!!   du/dt  =  - u * du/dx  +  eta * d**2 u/dx**2,   eta = .05,
!! on -1 .le. x .le. 1.  The boundary conditions are
!!   du/dx = 0  at x = -1 and at x = 1.
!! The initial profile is a square wave,
!!   u = 1 in ABS(x) .lt. .5,  u = .5 at ABS(x) = .5,  u = 0 elsewhere.
!! The PDE is discretized in x by a simplified Galerkin method,
!! using piecewise linear basis functions, on a grid of 40 intervals.
!! The equations at x = -1 and 1 use a 3-point difference approximation
!! for the right-hand side.  The result is a system A * dy/dt = g(y),
!! of size NEQ = 41, where y(i) is the approximation to u at x = x(i),
!! with x(i) = -1 + (i-1)*delx, delx = 2/(NEQ-1) = .05.  The individual
!! equations in the system are
!!   dy(1)/dt = ( y(3) - 2*y(2) + y(1) ) * eta / delx**2,
!!   dy(NEQ)/dt = ( y(NEQ-2) - 2*y(NEQ-1) + y(NEQ) ) * eta / delx**2,
!! and for i = 2, 3, ..., NEQ-1,
!!   (1/6) dy(i-1)/dt + (4/6) dy(i)/dt + (1/6) dy(i+1)/dt
!!       = ( y(i-1)**2 - y(i+1)**2 ) / (4*delx)
!!         + ( y(i+1) - 2*y(i) + y(i-1) ) * eta / delx**2.
!!```
!! The following coding solves the problem with MF = 21, with output
!! of solution statistics at t = .1, .2, .3, and .4, and of the
!! solution vector at t = .4.  Here the block size is just MB = 1.
!!
!!```fortran
!!program dlsoibt_ex
!!use m_odepack
!!implicit none
!!external addabt
!!external jacbt
!!external resid
!!
!!integer,parameter :: dp=kind(0.0d0)
!!real(kind=dp) :: atol,rtol,t,tout
!!integer :: i,io,iopt,istate,itask,itol,liw,lrw,mf,neq
!!integer,dimension(61) :: iwork
!!real(kind=dp),dimension(514) :: rwork
!!real(kind=dp),dimension(41) :: y,ydoti
!!
!!   neq = 41
!!   do i = 1,neq
!!      y(i) = 0.0
!!   enddo
!!   y(11) = 0.5
!!   do i = 12,30
!!      y(i) = 1.0
!!   enddo
!!   y(31) = 0.5
!!   t = 0.0
!!   tout = 0.1
!!   itol = 1
!!   rtol = 1.0D-4
!!   atol = 1.0D-5
!!   itask = 1
!!   istate = 0
!!   iopt = 0
!!   lrw = 514
!!   liw = 61
!!   iwork(1) = 1
!!   iwork(2) = neq
!!   mf = 21
!!   do io = 1,4
!!      call dlsoibt(resid,addabt,jacbt,[neq],y,ydoti,t,tout,itol,[rtol],    &
!!                 & [atol],itask,istate,iopt,rwork,lrw,iwork,liw,mf)
!!      write (6,99010) t,iwork(11),iwork(12),iwork(13)
!!   99010 format (' At t =',f5.2,'   No. steps =',i4,'  No. r-s =',i4,      &
!!                &'  No. J-s =',i3)
!!      if ( istate/=2 ) then
!!         write (6,99020) istate
!!   99020 format (///' Error halt.. ISTATE =',i3)
!!         stop 1
!!      else
!!         tout = tout + 0.1
!!      endif
!!   enddo
!!   write (6,99030) (y(i),i=1,neq)
!!   99030 format (/' Final solution values..'/9(5D12.4/))
!!
!!end program dlsoibt_ex
!!
!!subroutine resid(N,T,Y,S,R,Ires)
!!implicit none
!!integer,parameter                       ::  dp=kind(0.0d0)
!!
!!integer,intent(in)                      ::  N
!!real(kind=dp)                           ::  T
!!real(kind=dp),intent(in),dimension(N)   ::  Y
!!real(kind=dp),intent(in),dimension(N)   ::  S
!!real(kind=dp),intent(out),dimension(N)  ::  R
!!integer                                 ::  Ires
!!
!!real(kind=dp),save                      ::  delx,eta
!!real(kind=dp)                           ::  eodsq
!!integer                                 ::  i,nm1
!!
!!data eta/0.05/,delx/0.05/
!!   eodsq = eta/delx**2
!!   R(1) = eodsq*(Y(3)-2.0*Y(2)+Y(1)) - S(1)
!!   nm1 = N - 1
!!   do i = 2,nm1
!!      R(i) = (Y(i-1)**2-Y(i+1)**2)/(4.0*delx)                              &
!!           & + eodsq*(Y(i+1)-2.0*Y(i)+Y(i-1)) - (S(i-1)+4.0*S(i)+S(i+1))   &
!!           & /6.0
!!   enddo
!!   R(N) = eodsq*(Y(N-2)-2.0*Y(nm1)+Y(N)) - S(N)
!!end subroutine resid
!!
!!subroutine addabt(N,T,Y,Mb,Nb,Pa,Pb,Pc)
!!implicit                                         none
!!integer,parameter                                ::    dp=kind(0.0d0)
!!
!!integer,intent(in)                               ::    N
!!real(kind=dp)                                    ::    T
!!real(kind=dp),dimension(N)                       ::    Y
!!integer,intent(in)                               ::    Mb
!!integer,intent(in)                               ::    Nb
!!real(kind=dp),intent(inout),dimension(Mb,Mb,Nb)  ::    Pa
!!real(kind=dp),intent(inout),dimension(Mb,Mb,Nb)  ::    Pb
!!real(kind=dp),intent(inout),dimension(Mb,Mb,Nb)  ::    Pc
!!
!!integer                                          ::    k,nm1
!!
!!   Pa(1,1,1) = Pa(1,1,1) + 1.0
!!   nm1 = N - 1
!!   do k = 2,nm1
!!      Pa(1,1,k) = Pa(1,1,k) + (4.0/6.0)
!!      Pb(1,1,k) = Pb(1,1,k) + (1.0/6.0)
!!      Pc(1,1,k) = Pc(1,1,k) + (1.0/6.0)
!!   enddo
!!   Pa(1,1,N) = Pa(1,1,N) + 1.0
!!end subroutine addabt
!!
!!subroutine jacbt(N,T,Y,S,Mb,Nb,Pa,Pb,Pc)
!!implicit none
!!integer,parameter                              ::    dp=kind(0.0d0)
!!integer,intent(in)                             ::    N
!!real(kind=dp)                                  ::    T
!!real(kind=dp),intent(in),dimension(N)          ::    Y
!!real(kind=dp),dimension(N)                     ::    S
!!integer,intent(in)                             ::    Mb
!!integer,intent(in)                             ::    Nb
!!real(kind=dp),intent(out),dimension(Mb,Mb,Nb)  ::    Pa
!!real(kind=dp),intent(out),dimension(Mb,Mb,Nb)  ::    Pb
!!real(kind=dp),intent(out),dimension(Mb,Mb,Nb)  ::    Pc
!!real(kind=dp),save                             ::    delx,eta
!!real(kind=dp)                                  ::    eodsq
!!integer                                        ::    k
!!
!!data eta/0.05/,delx/0.05/
!!   eodsq = eta/delx**2
!!   Pa(1,1,1) = eodsq
!!   Pb(1,1,1) = -2.0*eodsq
!!   Pc(1,1,1) = eodsq
!!   do k = 2,N
!!      Pa(1,1,k) = -2.0*eodsq
!!      Pb(1,1,k) = -Y(k+1)*(0.5/delx) + eodsq
!!      Pc(1,1,k) = Y(k-1)*(0.5/delx) + eodsq
!!   enddo
!!   Pb(1,1,N) = eodsq
!!   Pc(1,1,N) = -2.0*eodsq
!!   Pa(1,1,N) = eodsq
!!end subroutine jacbt
!!```
!!
!! The output of this program (on a CDC-7600 in single precision)
!! is as follows:
!!```text
!! At t = 0.10   No. steps =  35  No. r-s =  45  No. J-s =  9
!! At t = 0.20   No. steps =  43  No. r-s =  54  No. J-s = 10
!! At t = 0.30   No. steps =  48  No. r-s =  60  No. J-s = 11
!! At t = 0.40   No. steps =  51  No. r-s =  64  No. J-s = 12
!!
!! Final solution values..
!!  1.2747e-02  1.1997e-02  1.5560e-02  2.3767e-02  3.7224e-02
!!  5.6646e-02  8.2645e-02  1.1557e-01  1.5541e-01  2.0177e-01
!!  2.5397e-01  3.1104e-01  3.7189e-01  4.3530e-01  5.0000e-01
!!  5.6472e-01  6.2816e-01  6.8903e-01  7.4612e-01  7.9829e-01
!!  8.4460e-01  8.8438e-01  9.1727e-01  9.4330e-01  9.6281e-01
!!  9.7632e-01  9.8426e-01  9.8648e-01  9.8162e-01  9.6617e-01
!!  9.3374e-01  8.7535e-01  7.8236e-01  6.5321e-01  5.0003e-01
!!  3.4709e-01  2.1876e-01  1.2771e-01  7.3671e-02  5.0642e-02
!!  5.4496e-02
!!```
!!-----------------------------------------------------------------------
!!#### Full Description of User Interface to DLSOIBT.
!!
!! The user interface to DLSOIBT consists of the following parts.
!!
!! 1.   The call sequence to Subroutine DLSOIBT, which is a driver
!!      routine for the solver.  This includes descriptions of both
!!      the call sequence arguments and of user-supplied routines.
!!      Following these descriptions is a description of
!!      optional inputs available through the call sequence, and then
!!      a description of optional outputs (in the work arrays).
!!
!! 2.   Descriptions of other routines in the DLSOIBT package that may be
!!      (optionally) called by the user.  These provide the ability to
!!      alter error message handling, save and restore the internal
!!      Common, and obtain specified derivatives of the solution y(t).
!!
!! 3.   Descriptions of Common blocks to be declared in overlay
!!      or similar environments, or to be saved when doing an interrupt
!!      of the problem and continued solution later.
!!
!! 4.   Description of two routines in the DLSOIBT package, either of
!!      which the user may replace with his/her own version, if desired.
!!      These relate to the measurement of errors.
!!
!!-----------------------------------------------------------------------
!!#### Part 1.  Call Sequence.
!!
!! The call sequence parameters used for input only are
!!     RES, ADDA, JAC, NEQ, TOUT, ITOL, RTOL, ATOL, ITASK,
!!     IOPT, LRW, LIW, MF,
!!
!! and those used for both input and output are
!!     Y, T, ISTATE, YDOTI.
!!
!! The work arrays RWORK and IWORK are also used for additional and
!! optional inputs and optional outputs.  (The term output here refers
!! to the return from Subroutine DLSOIBT to the user's calling program.)
!!
!! The legality of input parameters will be thoroughly checked on the
!! initial call for the problem, but not checked thereafter unless a
!! change in input parameters is flagged by ISTATE = 3 on input.
!!
!! The descriptions of the call arguments are as follows.
!!
!! RES
!!
!! : the name of the user-supplied subroutine which supplies
!! the residual vector for the ODE system, defined by
!!```text
!!            r = g(t,y) - A(t,y) * s
!!```
!! as a function of the scalar t and the vectors
!! s and y (s approximates dy/dt).  This subroutine
!! is to have the form
!!```fortran
!!              SUBROUTINE RES (NEQ, T, Y, S, R, IRES)
!!              DOUBLE PRECISION T, Y(*), S(*), R(*)
!!```
!! where NEQ, T, Y, S, and IRES are input, and R and
!! IRES are output. Y, S, and R are arrays of length NEQ.
!!
!! On input, IRES indicates how DLSOIBT will use the
!! returned array R, as follows:
!!
!!             IRES = 1  means that DLSOIBT needs the full residual,
!!                       r = g - A\*s, exactly.
!!             IRES = -1 means that DLSOIBT is using R only to compute
!!                       the Jacobian dr/dy by difference quotients.
!!
!! The RES routine can ignore IRES, or it can omit some terms
!! if IRES = -1.  If A does not depend on y, then RES can
!! just return R = g when IRES = -1.  If g - A\*s contains other
!! additive terms that are independent of y, these can also be
!! dropped, if done consistently, when IRES = -1.
!!
!! The subroutine should set the flag IRES if it
!! encounters a halt condition or illegal input.
!! Otherwise, it should not reset IRES.  On output,
!!
!! IRES = 1 or -1 represents a normal return, and
!! DLSOIBT continues integrating the ODE.  Leave IRES
!! unchanged from its input value.
!!
!! IRES = 2 tells DLSOIBT to immediately return control
!! to the calling program, with ISTATE = 3.  This lets
!! the calling program change parameters of the problem
!! if necessary.
!!
!! IRES = 3 represents an error condition (for example, an
!! illegal value of y).  DLSOIBT tries to integrate the system
!! without getting IRES = 3 from RES.  If it cannot, DLSOIBT
!! returns with ISTATE = -7 or -1.
!!
!! On an DLSOIBT return with ISTATE = 3, -1, or -7, the
!! values of T and Y returned correspond to the last point
!! reached successfully without getting the flag IRES = 2 or 3.
!!
!! The flag values IRES = 2 and 3 should not be used to
!! handle switches or root-stop conditions.  This is better
!! done by calling DLSOIBT in a one-step mode and checking the
!! stopping function for a sign change at each step.
!!
!! If quantities computed in the RES routine are needed
!! externally to DLSOIBT, an extra call to RES should be made
!! for this purpose, for consistent and accurate results.
!! To get the current dy/dt for the S argument, use DINTDY.
!!
!! RES must be declared External in the calling
!! program. See note below for more about RES.
!!
!! ADDA
!!
!! : the name of the user-supplied subroutine which adds the
!! matrix A = A(t,y) to another matrix, P, stored in
!! block-tridiagonal form.  This routine is to have the form
!!```fortran
!!         SUBROUTINE ADDA (NEQ, T, Y, MB, NB, PA, PB, PC)
!!         DOUBLE PRECISION T, Y(*), PA(MB,MB,NB), PB(MB,MB,NB), &
!!        &                 PC(MB,MB,NB)
!!```
!! where NEQ, T, Y, MB, NB, and the arrays PA, PB, and PC
!! are input, and the arrays PA, PB, and PC are output.
!! Y is an array of length NEQ, and the arrays PA, PB, PC
!! are all MB by MB by NB.
!!
!! Here a block-tridiagonal structure is assumed for A(t,y),
!! and also for the matrix P to which A is added here,
!! as described in Paragraph B of the Summary of Usage above.
!! Thus the affect of ADDA should be the following:
!!```fortran
!!         DO K = 1,NB
!!           DO J = 1,MB
!!             DO I = 1,MB
!!               PA(I,J,K) = PA(I,J,K) +
!!                 ( (I,J) element of K-th diagonal block of A)
!!               PB(I,J,K) = PB(I,J,K) +
!!                 ( (I,J) element of block (K,K+1) of A,
!!                 or block (NB,NB-2) if K = NB)
!!               PC(I,J,K) = PC(I,J,K) +
!!                 ( (I,J) element of block (K,K-1) of A,
!!                 or block (1,3) if K = 1)
!!             ENDDO
!!           ENDDO
!!         ENDDO
!!```
!! ADDA must be declared External in the calling program.
!! See note below for more information about ADDA.
!!
!! JAC
!!
!! : the name of the user-supplied subroutine which supplies
!! the Jacobian matrix, dr/dy, where r = g - A\*s.  JAC is
!! required if MITER = 1.  Otherwise a dummy name can be
!! passed.  This subroutine is to have the form
!!```fortran
!!         SUBROUTINE JAC (NEQ, T, Y, S, MB, NB, PA, PB, PC)
!!         DOUBLE PRECISION T, Y(*), S(*), PA(MB,MB,NB),
!!        &                 PB(MB,MB,NB), PC(MB,MB,NB)
!!```
!! where NEQ, T, Y, S, MB, NB, and the arrays PA, PB, and PC
!! are input, and the arrays PA, PB, and PC are output.
!! Y and S are arrays of length NEQ, and the arrays PA, PB, PC
!! are all MB by MB by NB.
!!
!! PA, PB, and PC are to be loaded with partial derivatives
!! (elements of the Jacobian matrix) on output, in terms of the
!! block-tridiagonal structure assumed, as described
!! in Paragraph B of the Summary of Usage above.
!!
!! That is, load the diagonal blocks into PA, the
!! superdiagonal blocks (and block (NB,NB-2) ) into PB, and
!! the subdiagonal blocks (and block (1,3) ) into PC.
!!
!! The blocks in block-row k of dr/dy are to be loaded into
!! PA(\*,\*,k), PB(\*,\*,k), and PC(\*,\*,k).
!!
!! Thus the affect of JAC should be the following:
!!
!!```fortran
!!          DO K = 1,NB
!!            DO J = 1,MB
!!              DO I = 1,MB
!!                PA(I,J,K) = ( (I,J) element of
!!                  K-th diagonal block of dr/dy)
!!                PB(I,J,K) = ( (I,J) element of block (K,K+1)
!!                  of dr/dy, or block (NB,NB-2) if K = NB)
!!                PC(I,J,K) = ( (I,J) element of block (K,K-1)
!!                  of dr/dy, or block (1,3) if K = 1)
!!              ENDDO
!!            ENDDO
!!          ENDDO
!!```
!! PA, PB, and PC are preset to zero by the solver,
!! so that only the nonzero elements need be loaded by JAC.
!! Each call to JAC is preceded by a call to RES with the same
!! arguments NEQ, T, Y, and S.  Thus to gain some efficiency,
!! intermediate quantities shared by both calculations may be
!! saved in a user Common block by RES and not recomputed by JAC
!! if desired.  Also, JAC may alter the Y array, if desired.
!!
!! JAC need not provide dr/dy exactly.  A crude
!! approximation will do, so that DLSOIBT may be used when
!! A and dr/dy are not really block-tridiagonal, but are close
!! to matrices that are.
!!
!! JAC must be declared External in the calling program.
!! See note below for more about JAC.
!!
!! Note on RES, ADDA, and JAC:
!!
!! These subroutines may access user-defined quantities in
!! NEQ(2),... and/or in Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in the subroutines) and/or Y has length
!! exceeding NEQ(1).  However, these routines should not alter
!! NEQ(1), Y(1),...,Y(NEQ) or any other input variables.
!! See the descriptions of NEQ and Y below.
!!
!! NEQ
!!
!! : the size of the system (number of first order ordinary
!! differential equations or scalar algebraic equations).
!! Used only for input.
!!
!! NEQ may be decreased, but not increased, during the problem.
!! If NEQ is decreased (with ISTATE = 3 on input), the
!! remaining components of Y should be left undisturbed, if
!! these are to be accessed in RES, ADDA, or JAC.
!!
!! Normally, NEQ is a scalar, and it is generally referred to
!! as a scalar in this user interface description.  However,
!! NEQ may be an array, with NEQ(1) set to the system size.
!!
!! (The DLSOIBT package accesses only NEQ(1).)  In either case,
!! this parameter is passed as the NEQ argument in all calls
!! to RES, ADDA, and JAC.  Hence, if it is an array,
!!
!! locations NEQ(2),... may be used to store other integer data
!! and pass it to RES, ADDA, or JAC.  Each such subroutine
!! must include NEQ in a Dimension statement in that case.
!!
!! Y
!!
!! : a real array for the vector of dependent variables, of
!! length NEQ or more.  Used for both input and output on the
!! first call (ISTATE = 0 or 1), and only for output on other
!! calls.  On the first call, Y must contain the vector of
!! initial values.  On output, Y contains the computed solution
!! vector, evaluated at t.  If desired, the Y array may be used
!! for other purposes between calls to the solver.
!!
!! This array is passed as the Y argument in all calls to RES,
!! ADDA, and JAC.  Hence its length may exceed NEQ,
!! and locations Y(NEQ+1),... may be used to store other real
!! data and pass it to RES, ADDA, or JAC.  (The DLSOIBT
!! package accesses only Y(1),...,Y(NEQ). )
!!
!! YDOTI
!!
!! : a real array for the initial value of the vector
!! dy/dt and for work space, of dimension at least NEQ.
!!
!! On input:
!!
!! If ISTATE = 0 then DLSOIBT will compute the initial value
!! of dy/dt, if A is nonsingular.  Thus YDOTI will
!! serve only as work space and may have any value.
!!
!! If ISTATE = 1 then YDOTI must contain the initial value
!! of dy/dt.
!!
!! If ISTATE = 2 or 3 (continuation calls) then YDOTI
!! may have any value.
!!
!! Note: If the initial value of A is singular, then
!! DLSOIBT cannot compute the initial value of dy/dt, so
!! it must be provided in YDOTI, with ISTATE = 1.
!!
!! On output, when DLSOIBT terminates abnormally with ISTATE =
!! -1, -4, or -5, YDOTI will contain the residual
!! r = g(t,y) - A(t,y)\*(dy/dt).  If r is large, t is near
!! its initial value, and YDOTI is supplied with ISTATE = 1,
!! there may have been an incorrect input value of
!! YDOTI = dy/dt, or the problem (as given to DLSOIBT)
!! may not have a solution.
!!
!! If desired, the YDOTI array may be used for other
!! purposes between calls to the solver.
!!
!! T
!!
!! : the independent variable.  On input, T is used only on the
!! first call, as the initial point of the integration.
!!
!! On output, after each call, T is the value at which a
!! computed solution y is evaluated (usually the same as TOUT).
!! On an error return, T is the farthest point reached.
!!
!! TOUT
!!
!! : the next value of t at which a computed solution is desired.
!! Used only for input.
!!
!! When starting the problem (ISTATE = 0 or 1), TOUT may be
!! equal to T for one call, then should .ne. T for the next
!! call.  For the initial T, an input value of TOUT .ne. T is
!! used in order to determine the direction of the integration
!! (i.e. the algebraic sign of the step sizes) and the rough
!! scale of the problem.  Integration in either direction
!! (forward or backward in t) is permitted.
!!
!! If ITASK = 2 or 5 (one-step modes), TOUT is ignored after
!! the first call (i.e. the first call with TOUT .ne. T).
!! Otherwise, TOUT is required on every call.
!!
!! If ITASK = 1, 3, or 4, the values of TOUT need not be
!! monotone, but a value of TOUT which backs up is limited
!! to the current internal T interval, whose endpoints are
!! TCUR - HU and TCUR (see optional outputs, below, for
!! TCUR and HU).
!!
!! ITOL
!!
!! : an indicator for the type of error control.  See
!! description below under ATOL.  Used only for input.
!!
!! RTOL
!!
!! : a relative error tolerance parameter, either a scalar or
!! an array of length NEQ.  See description below under ATOL.
!! Input only.
!!
!! ATOL
!!
!! : an absolute error tolerance parameter, either a scalar or
!! an array of length NEQ.  Input only.
!!
!! The input parameters ITOL, RTOL, and ATOL determine
!! the error control performed by the solver.  The solver will
!! control the vector E = (E(i)) of estimated local errors
!! in y, according to an inequality of the form
!!```text
!!                      RMS-norm of ( E(i)/EWT(i) )   .le.   1,
!!          where       EWT(i) = RTOL(i)*ABS(Y(i)) + ATOL(i),
!!```
!! and the RMS-norm (root-mean-square norm) here is
!! RMS-norm(v) = SQRT(sum v(i)**2 / NEQ).  Here EWT = (EWT(i))
!! is a vector of weights which must always be positive, and
!! the values of RTOL and ATOL should all be non-negative.
!! The following table gives the types (scalar/array) of
!! RTOL and ATOL, and the corresponding form of EWT(i).
!!
!!  ITOL |  RTOL   |   ATOL   |      EWT(i)
!!  ---- | ------- | -------- | -----------------------------
!!   1   | scalar  |  scalar  |  RTOL\*ABS(Y(i)) + ATOL
!!   2   | scalar  |  array   |  RTOL\*ABS(Y(i)) + ATOL(i)
!!   3   | array   |  scalar  |  RTOL(i)\*ABS(Y(i)) + ATOL
!!   4   | array   |  scalar  |  RTOL(i)\*ABS(Y(i)) + ATOL(i)
!!
!! When either of these parameters is a scalar, it need not
!! be dimensioned in the user's calling program.
!!
!! If none of the above choices (with ITOL, RTOL, and ATOL
!! fixed throughout the problem) is suitable, more general
!! error controls can be obtained by substituting
!! user-supplied routines for the setting of EWT and/or for
!! the norm calculation.  See Part 4 below.
!!
!! If global errors are to be estimated by making a repeated
!! run on the same problem with smaller tolerances, then all
!! components of RTOL and ATOL (i.e. of EWT) should be scaled
!! down uniformly.
!!
!! ITASK
!!
!! : an index specifying the task to be performed.
!! Input only.  ITASK has the following values and meanings.
!!
!!  value | description
!!  ----- | ---------------------------------------------------------
!!      1 | means normal computation of output values of y(t) at
!!        | t = TOUT (by overshooting and interpolating).
!!      2 | means take one step only and return.
!!      3 | means stop at the first internal mesh point at or
!!        | beyond t = TOUT and return.
!!      4 | means normal computation of output values of y(t) at
!!        | t = TOUT but without overshooting t = TCRIT.
!!        | TCRIT must be input as RWORK(1).  TCRIT may be equal to
!!        | or beyond TOUT, but not behind it in the direction of
!!        | integration.  This option is useful if the problem
!!        | has a singularity at or beyond t = TCRIT.
!!      5 | means take one step, without passing TCRIT, and return.
!!        | TCRIT must be input as RWORK(1).
!!
!! **Note**:  If ITASK = 4 or 5 and the solver reaches TCRIT
!! (within roundoff), it will return T = TCRIT (exactly) to
!! indicate this (unless ITASK = 4 and TOUT comes before TCRIT,
!! in which case answers at t = TOUT are returned first).
!!
!! ISTATE
!!
!! : an index used for input and output to specify the
!! state of the calculation.
!!
!! On input, the values of ISTATE are as follows.
!!
!!  value | description
!!  ----- | ---------------------------------------------------------
!!      0 | means this is the first call for the problem, and
!!        | DLSOIBT is to compute the initial value of dy/dt
!!        | (while doing other initializations).  See note below.
!!      1 | means this is the first call for the problem, and
!!        | the initial value of dy/dt has been supplied in
!!        | YDOTI (DLSOIBT will do other initializations).
!!        | See note below.
!!      2 | means this is not the first call, and the calculation
!!        | is to continue normally, with no change in any input
!!        | parameters except possibly TOUT and ITASK.
!!        | (If ITOL, RTOL, and/or ATOL are changed between calls
!!        | with ISTATE = 2, the new values will be used but not
!!        | tested for legality.)
!!      3 | means this is not the first call, and the
!!        | calculation is to continue normally, but with
!!        | a change in input parameters other than
!!        | TOUT and ITASK.  Changes are allowed in
!!        | NEQ, ITOL, RTOL, ATOL, IOPT, LRW, LIW, MF, MB, NB,
!!        | and any of the optional inputs except H0.
!!        | (See IWORK description for MB and NB.)
!!
!! Note:  A preliminary call with TOUT = T is not counted
!! as a first call here, as no initialization or checking of
!! input is done.  (Such a call is sometimes useful for the
!! purpose of outputting the initial conditions.)
!! Thus the first call for which TOUT .ne. T requires
!! ISTATE = 0 or 1 on input.
!!
!! On output, ISTATE has the following values and meanings.
!!
!!  value | description
!!  ----- | ---------------------------------------------------------
!!      0 | or 1  means nothing was done; TOUT = t and
!!        | ISTATE = 0 or 1 on input.
!!      2 | means that the integration was performed successfully.
!!      3 | means that the user-supplied Subroutine RES signalled
!!        | DLSOIBT to halt the integration and return (IRES = 2).
!!        | Integration as far as T was achieved with no occurrence
!!        | of IRES = 2, but this flag was set on attempting the
!!        | next step.
!!     -1 | means an excessive amount of work (more than MXSTEP
!!        | steps) was done on this call, before completing the
!!        | requested task, but the integration was otherwise
!!        | successful as far as T.  (MXSTEP is an optional input
!!        | and is normally 500.)  To continue, the user may
!!        | simply reset ISTATE to a value .gt. 1 and call again
!!        | (the excess work step counter will be reset to 0).
!!        | In addition, the user may increase MXSTEP to avoid
!!        | this error return (see below on optional inputs).
!!     -2 | means too much accuracy was requested for the precision
!!        | of the machine being used.  This was detected before
!!        | completing the requested task, but the integration
!!        | was successful as far as T.  To continue, the tolerance
!!        | parameters must be reset, and ISTATE must be set
!!        | to 3.  The optional output TOLSF may be used for this
!!        | purpose.  (Note: If this condition is detected before
!!        | taking any steps, then an illegal input return
!!        | (ISTATE = -3) occurs instead.)
!!     -3 | means illegal input was detected, before taking any
!!        | integration steps.  See written message for details.
!!        | Note:  If the solver detects an infinite loop of calls
!!        | to the solver with illegal input, it will cause
!!        | the run to stop.
!!     -4 | means there were repeated error test failures on
!!        | one attempted step, before completing the requested
!!        | task, but the integration was successful as far as T.
!!        | The problem may have a singularity, or the input
!!        | may be inappropriate.
!!     -5 | means there were repeated convergence test failures on
!!        | one attempted step, before completing the requested
!!        | task, but the integration was successful as far as T.
!!        | This may be caused by an inaccurate Jacobian matrix.
!!     -6 | means EWT(i) became zero for some i during the
!!        | integration.  Pure relative error control (ATOL(i) = 0.0)
!!        | was requested on a variable which has now vanished.
!!        | The integration was successful as far as T.
!!     -7 | means that the user-supplied Subroutine RES set
!!        | its error flag (IRES = 3) despite repeated tries by
!!        | DLSOIBT to avoid that condition.
!!     -8 | means that ISTATE was 0 on input but DLSOIBT was unable
!!        | to compute the initial value of dy/dt.  See the
!!        | printed message for details.
!!
!! Note:  Since the normal output value of ISTATE is 2,
!! it does not need to be reset for normal continuation.
!! Similarly, ISTATE (= 3) need not be reset if RES told
!! DLSOIBT to return because the calling program must change
!! the parameters of the problem.
!!
!! Also, since a negative input value of ISTATE will be
!! regarded as illegal, a negative output value requires the
!! user to change it, and possibly other inputs, before
!! calling the solver again.
!!
!! IOPT
!!
!! : an integer flag to specify whether or not any optional
!! inputs are being used on this call.  Input only.
!! The optional inputs are listed separately below.
!!
!!       IOPT = 0 means no optional inputs are being used.
!!                Default values will be used in all cases.
!!       IOPT = 1 means one or more optional inputs are being used.
!!
!! RWORK
!!
!! : a real working array (double precision).
!! The length of RWORK must be at least
!!```text
!!             20 + NYH*(MAXORD + 1) + 3*NEQ + LENWM    where
!!          NYH    = the initial value of NEQ,
!!          MAXORD = 12 (if METH = 1) or 5 (if METH = 2) (unless a
!!                   smaller value is given as an optional input),
!!          LENWM  = 3*MB*MB*NB + 2.
!!          (See MF description for the definition of METH.)
!! Thus if MAXORD has its default value and NEQ is constant,
!! this length is
!!             22 + 16*NEQ + 3*MB*MB*NB     for MF = 11 or 12,
!!             22 + 9*NEQ + 3*MB*MB*NB      for MF = 21 or 22.
!!```text
!! The first 20 words of RWORK are reserved for conditional
!! and optional inputs and optional outputs.
!!
!! The following word in RWORK is a conditional input:
!!```text
!!            RWORK(1) = TCRIT = critical value of t which the solver
!!                       is not to overshoot.  Required if ITASK is
!!                       4 or 5, and ignored otherwise.  (See ITASK.)
!!```
!! LRW
!!
!! : the length of the array RWORK, as declared by the user.
!! (This will be checked by the solver.)
!!
!! IWORK
!!
!! : an integer work array.  The length of IWORK must be at least
!! 20 + NEQ .  The first few words of IWORK are used for
!! additional and optional inputs and optional outputs.
!!
!! The following 2 words in IWORK are additional required
!! inputs to DLSOIBT:
!!            IWORK(1) = MB = block size
!!            IWORK(2) = NB = number of blocks in the main diagonal
!! These must satisfy  MB .ge. 1, NB .ge. 4, and MB\*NB = NEQ.
!!
!! LIW
!!
!! : the length of the array IWORK, as declared by the user.
!! (This will be checked by the solver.)
!!
!! Note:  The work arrays must not be altered between calls to DLSOIBT
!! for the same problem, except possibly for the additional and
!! optional inputs, and except for the last 3\*NEQ words of RWORK.
!! The latter space is used for internal scratch space, and so is
!! available for use by the user outside DLSOIBT between calls, if
!! desired (but not for use by RES, ADDA, or JAC).
!!
!! MF
!!
!! : the method flag.  used only for input.  The legal values of
!! MF are 11, 12, 21, and 22.
!!
!! MF has decimal digits METH and MITER: MF = 10\*METH + MITER.
!! METH indicates the basic linear multistep method:
!!
!!  METH | description
!!  ---- | -------------------------------------
!!     1 | means the implicit Adams method.
!!     2 | means the method based on Backward
!!       | Differentiation Formulas (BDFS).
!!
!! The BDF method is strongly preferred for stiff
!! problems, while the Adams method is preferred when the
!! problem is not stiff.  If the matrix A(t,y) is
!! nonsingular, stiffness here can be taken to mean that of
!! the explicit ODE system dy/dt = A-inverse \* g.  If A is
!! singular, the concept of stiffness is not well defined.
!!
!! If you do not know whether the problem is stiff, we
!! recommend using METH = 2.  If it is stiff, the advantage
!! of METH = 2 over METH = 1 will be great, while if it is
!! not stiff, the advantage of METH = 1 will be slight.
!! If maximum efficiency is important, some experimentation
!! with METH may be necessary.
!!
!! MITER indicates the corrector iteration method:
!!
!!  MITER | description
!!  ----- | -------------------------------------
!!      1 | means chord iteration with a user-supplied
!!        | block-tridiagonal Jacobian.
!!        |
!!      2 | means chord iteration with an internally
!!        | generated (difference quotient) block-
!!        | tridiagonal Jacobian approximation, using
!!        | 3\*MB+1 extra calls to RES per dr/dy evaluation.
!!
!! If MITER = 1, the user must supply a Subroutine JAC
!! (the name is arbitrary) as described above under JAC.
!!
!! For MITER = 2, a dummy argument can be used.
!!
!!-----------------------------------------------------------------------
!!#### Optional Inputs.
!!
!! The following is a list of the optional inputs provided for in the
!! call sequence.  (See also Part 2.)  For each such input variable,
!! this table lists its name as used in this documentation, its
!! location in the call sequence, its meaning, and the default value.
!! The use of any of these inputs requires IOPT = 1, and in that
!! case all of these inputs are examined.  A value of zero for any
!! of these optional inputs will cause the default value to be used.
!! Thus to use a subset of the optional inputs, simply preload
!! locations 5 to 10 in RWORK and IWORK to 0.0 and 0 respectively, and
!! then set those of interest to nonzero values.
!!
!!  Name   | Location |     Meaning and Default Value
!!  ------ | -------- | -------------------------------------------------
!!  H0     | RWORK(5) | the step size to be attempted on the first step.
!!         |          | The default value is determined by the solver.
!!         |          |
!!  HMAX   | RWORK(6) | the maximum absolute step size allowed.
!!         |          | The default value is infinite.
!!         |          |
!!  HMIN   | RWORK(7) | the minimum absolute step size allowed.
!!         |          | The default value is 0.  (This lower bound is not
!!         |          | enforced on the final step before reaching TCRIT
!!         |          | when ITASK = 4 or 5.)
!!         |          |
!!  MAXORD | IWORK(5) | the maximum order to be allowed.  The default
!!         |          | value is 12 if METH = 1, and 5 if METH = 2.
!!         |          | If MAXORD exceeds the default value, it will
!!         |          | be reduced to the default value.
!!         |          | If MAXORD is changed during the problem, it may
!!         |          | cause the current order to be reduced.
!!         |          |
!!  MXSTEP | IWORK(6) | maximum number of (internally defined) steps
!!         |          | allowed during one call to the solver.
!!         |          | The default value is 500.
!!         |          |
!!  MXHNIL | IWORK(7) | maximum number of messages printed (per problem)
!!         |          | warning that T + H = T on a step (H = step size).
!!         |          | This must be positive to result in a non-default
!!         |          | value.  The default value is 10.
!!
!!-----------------------------------------------------------------------
!! Optional Outputs.
!!
!! As optional additional output from DLSOIBT, the variables listed
!! below are quantities related to the performance of DLSOIBT
!! which are available to the user.  These are communicated by way of
!! the work arrays, but also have internal mnemonic names as shown.
!! Except where stated otherwise, all of these outputs are defined
!! on any successful return from DLSOIBT, and on any return with
!! ISTATE = -1, -2, -4, -5, -6, or -7.  On a return with -3 (illegal
!! input) or -8, they will be unchanged from their existing values
!! (if any), except possibly for TOLSF, LENRW, and LENIW.
!! On any error return, outputs relevant to the error will be defined,
!! as noted below.
!!
!!  Name  | Location |     Meaning
!!  ----- | -------- | ---------------------------------------------------
!!  HU    | RWORK(11)| the step size in t last used (successfully).
!!        |          |
!!  HCUR  | RWORK(12)| the step size to be attempted on the next step.
!!        |          |
!!  TCUR  | RWORK(13)| the current value of the independent variable
!!        |          | which the solver has actually reached, i.e. the
!!        |          | current internal mesh point in t.  On output, TCUR
!!        |          | will always be at least as far as the argument
!!        |          | T, but may be farther (if interpolation was done).
!!        |          |
!!  TOLSF | RWORK(14)| a tolerance scale factor, greater than 1.0,
!!        |          | computed when a request for too much accuracy was
!!        |          | detected (ISTATE = -3 if detected at the start of
!!        |          | the problem, ISTATE = -2 otherwise).  If ITOL is
!!        |          | left unaltered but RTOL and ATOL are uniformly
!!        |          | scaled up by a factor of TOLSF for the next call,
!!        |          | then the solver is deemed likely to succeed.
!!        |          | (The user may also ignore TOLSF and alter the
!!        |          | tolerance parameters in any other way appropriate.)
!!        |          |
!!  NST   | IWORK(11)| the number of steps taken for the problem so far.
!!        |          |
!!  NRE   | IWORK(12)| the number of residual evaluations (RES calls)
!!        |          | for the problem so far.
!!        |          |
!!  NJE   | IWORK(13)| the number of Jacobian evaluations (each involving
!!        |          | an evaluation of a and dr/dy) for the problem so
!!        |          | far.  This equals the number of calls to ADDA and
!!        |          | (if MITER = 1) to JAC, and the number of matrix
!!        |          | LU decompositions.
!!        |          |
!!  NQU   | IWORK(14)| the method order last used (successfully).
!!        |          |
!!  NQCUR | IWORK(15)| the order to be attempted on the next step.
!!        |          |
!!  IMXER | IWORK(16)| the index of the component of largest magnitude in
!!        |          | the weighted local error vector ( E(i)/EWT(i) ),
!!        |          | on an error return with ISTATE = -4 or -5.
!!        |          |
!!  LENRW | IWORK(17)| the length of RWORK actually required.
!!        |          | This is defined on normal returns and on an illegal
!!        |          | input return for insufficient storage.
!!        |          |
!!  LENIW | IWORK(18)| the length of IWORK actually required.
!!        |          | This is defined on normal returns and on an illegal
!!        |          | input return for insufficient storage.
!!        |          |
!!
!! The following two arrays are segments of the RWORK array which
!! may also be of interest to the user as optional outputs.
!! For each array, the table below gives its internal name,
!! its base address in RWORK, and its description.
!!
!! Name  | Base Address |    Description
!! ----- | ------------ | ------------------------------------------------
!! YH    | 21           | the Nordsieck history array, of size NYH by
!!       |              | (NQCUR + 1), where NYH is the initial value
!!       |              | of NEQ.  For j = 0,1,...,NQCUR, column j+1
!!       |              | of YH contains HCUR\*\*j/factorial(j) times
!!       |              | the j-th derivative of the interpolating
!!       |              | polynomial currently representing the solution,
!!       |              | evaluated at t = TCUR.
!!       |              |
!! ACOR  |  LENRW-NEQ+1 | array of size NEQ used for the accumulated
!!       |              | corrections on each step, scaled on output to
!!       |              | represent the estimated local error in y on
!!       |              | the last step.  This is the vector E in the
!!       |              | description of the error control.  It is
!!       |              | defined only on a return from DLSOIBT with
!!       |              | ISTATE = 2.
!!
!!-----------------------------------------------------------------------
!!#### Part 2.  Other Routines Callable.
!!
!! The following are optional calls which the user may make to
!! gain additional capabilities in conjunction with DLSOIBT.
!! (The routines XSETUN and XSETF are designed to conform to the
!! SLATEC error handling package.)
!!
!!  Form of Call                |    Function
!!  --------------------------- | ------------------------------------------
!!   CALL XSETUN(LUN)           | Set the logical unit number, LUN, for
!!                              | output of messages from DLSOIBT, if
!!                              | the default is not desired.
!!                              | The default value of LUN is 6.
!!                              |
!!   CALL XSETF(MFLAG)          | Set a flag to control the printing of
!!                              | messages by DLSOIBT.
!!                              | MFLAG = 0 means do not print. (Danger:
!!                              | This risks losing valuable information.)
!!                              | MFLAG = 1 means print (the default).
!!                              |
!!                              | Either of the above calls may be made at
!!                              | any time and will take effect immediately.
!!                              |
!!   CALL DSRCOM(RSAV,ISAV,JOB) | saves and restores the contents of
!!                              | the internal Common blocks used by
!!                              | DLSOIBT (see Part 3 below).
!!                              | RSAV must be a real array of length 218
!!                              | or more, and ISAV must be an integer
!!                              | array of length 37 or more.
!!                              |      JOB=1 means save Common into RSAV/ISAV.
!!                              |      JOB=2 means restore Common from RSAV/ISAV.
!!                              | DSRCOM is useful if one is
!!                              | interrupting a run and restarting
!!                              | later, or alternating between two or
!!                              | more problems solved with DLSOIBT.
!!                              |
!!   CALL DINTDY(,,,,,)         | Provide derivatives of y, of various
!!        (see below)           | orders, at a specified point t, if
!!                              | desired.  It may be called only after
!!                              | a successful return from DLSOIBT.
!!
!! The detailed instructions for using DINTDY are as follows.
!! The form of the call is:
!!```fortran
!!   CALL DINTDY (T, K, RWORK(21), NYH, DKY, IFLAG)
!!```
!! The input parameters are:
!!
!! T
!!
!! : value of independent variable where answers are desired
!! (normally the same as the t last returned by DLSOIBT).
!! For valid results, T must lie between TCUR - HU and TCUR.
!! (See optional outputs for TCUR and HU.)
!!
!! K
!!
!! : integer order of the derivative desired.  K must satisfy
!! 0 .le. K .le. NQCUR, where NQCUR is the current order
!! (see optional outputs).  The capability corresponding
!! to K = 0, i.e. computing y(t), is already provided
!! by DLSOIBT directly.  Since NQCUR .ge. 1, the first
!! derivative dy/dt is always available with DINTDY.
!!
!! RWORK(21)
!!
!! : the base address of the history array YH.
!!
!! NYH
!!
!! : column length of YH, equal to the initial value of NEQ.
!!
!! The output parameters are:
!!
!! DKY
!!
!! : a real array of length NEQ containing the computed value
!! of the K-th derivative of y(t).
!! IFLAG
!!
!! : integer flag, returned as 0 if K and T were legal,
!! -1 if K was illegal, and -2 if T was illegal.
!! On an error return, a message is also written.
!!
!!-----------------------------------------------------------------------
!!#### Part 3.  Save and Restore Program State
!!
!! If the solution of a given problem by DLSOIBT is to be interrupted
!! and then later continued, such as when restarting an interrupted run
!! or alternating between two or more problems, the user should save,
!! following the return from the last DLSOIBT call prior to the
!! interruption, the contents of the call sequence variables and the
!! internal state variables, and later restore these values before the
!! next DLSOIBT call for that problem.  To save and restore the values
!! , use Subroutine DSRCOM (see Part 2 above).
!!
!!-----------------------------------------------------------------------
!!#### Part 4.  Optionally Replaceable Solver Routines.
!!
!! Below are descriptions of two routines in the DLSOIBT package which
!! relate to the measurement of errors.  Either routine can be
!! replaced by a user-supplied version, if desired.  However, since such
!! a replacement may have a major impact on performance, it should be
!! done only when absolutely necessary, and only with great caution.
!! (Note: The means by which the package version of a routine is
!! superseded by the user's version may be system-dependent.)
!!
!!#### (a) DEWSET()
!!
!! The following subroutine is called just before each internal
!! integration step, and sets the array of error weights, EWT, as
!! described under ITOL/RTOL/ATOL above:
!!
!!         SUBROUTINE DEWSET (NEQ, ITOL, RTOL, ATOL, YCUR, EWT)
!!
!! where NEQ, ITOL, RTOL, and ATOL are as in the DLSOIBT call sequence,
!! YCUR contains the current dependent variable vector, and
!! EWT is the array of weights set by DEWSET.
!!
!! If the user supplies this subroutine, it must return in EWT(i)
!! (i = 1,...,NEQ) a positive quantity suitable for comparing errors
!! in y(i) to.  The EWT array returned by DEWSET is passed to the DVNORM
!! routine (see below), and also used by DLSOIBT in the computation
!! of the optional output IMXER, the diagonal Jacobian approximation,
!! and the increments for difference quotient Jacobians.
!!
!! In the user-supplied version of DEWSET, it may be desirable to use
!! the current values of derivatives of y.  Derivatives up to order NQ
!! are available from the history array YH, described above under
!! optional outputs.  In DEWSET, YH is identical to the YCUR array,
!! extended to NQ + 1 columns with a column length of NYH and scale
!! factors of H\*\*j/factorial(j).  On the first call for the problem,
!! given by NST = 0, NQ is 1 and H is temporarily set to 1.0.
!! NYH is the initial value of NEQ.  The quantities NQ, H, and NST
!! can be obtained by including in DEWSET the statements:
!!```fortran
!!      DOUBLE PRECISION RLS
!!      COMMON /DLS001/ RLS(218),ILS(37)
!!      NQ = ILS(33)
!!      NST = ILS(34)
!!      H = RLS(212)
!!```
!! Thus, for example, the current value of dy/dt can be obtained as
!! YCUR(NYH+i)/H  (i=1,...,NEQ)  (and the division by H is
!! unnecessary when NST = 0).
!!
!!#### (b) DVNORM()
!!
!! The following is a real function routine which computes the weighted
!! root-mean-square norm of a vector v:
!!```text
!!     D = DVNORM (N, V, W)
!!```
!! where:
!!```text
!!   N = the length of the vector,
!!   V = real array of length N containing the vector,
!!   W = real array of length N containing weights,
!!   D = SQRT( (1/N) * sum(V(i)*W(i))**2 ).
!!```
!! DVNORM is called with N = NEQ and with W(i) = 1.0/EWT(i), where
!! EWT is as set by Subroutine DEWSET.
!!
!! If the user supplies this function, it should return a non-negative
!! value of DVNORM suitable for use in the error control in DLSOIBT.
!! None of the arguments should be altered by DVNORM.
!! For example, a user-supplied DVNORM routine might:
!!  - substitute a max-norm of (V(i)\*W(i)) for the RMS-norm, or
!!  - ignore some components of V in the norm, with the effect of
!!    suppressing the error control on those components of y.
!!
!!-----------------------------------------------------------------------
!!### Pedigree:
!!
!! Reference:
!!     Alan C. Hindmarsh,  ODEPACK, A Systematized Collection of ODE
!!     Solvers, in Scientific Computing,  R. S. Stepleman et al. (Eds.),
!!     North-Holland, Amsterdam, 1983, pp. 55-64.

!! This is based on the the 18 November 2003 version of ODEPACK
!!-----------------------------------------------------------------------
!!
!! Authors:       Alan C. Hindmarsh and Jeffrey F. Painter
!!                Center for Applied Scientific Computing, L-561
!!                Lawrence Livermore National Laboratory
!!                Livermore, CA 94551
!! and
!!                Charles S. Kenney
!! formerly at:   Naval Weapons Center
!!                China Lake, CA 93555
!!
! -----------------------------------------------------------------------
! ### REVISION HISTORY  (YYYYMMDD)
!  19840625  DATE WRITTEN
!  19870330  Major update: corrected comments throughout;
!            removed TRET from Common; rewrote EWSET with 4 loops;
!            fixed t test in INTDY; added Cray directives in STODI;
!            in STODI, fixed DELP init. and logic around PJAC call;
!            combined routines to save/restore Common;
!            passed LEVEL = 0 in error message calls (except run abort).
!  20010425  Major update: convert source lines to upper case;
!            added *DECK lines; changed from 1 to * in dummy dimensions;
!            changed names R1MACH/D1MACH to RUMACH/DUMACH;
!            renamed routines for uniqueness across single/double prec.;
!            converted intrinsic names to generic form;
!            removed ILLIN and NTREP (data loaded) from Common;
!            removed all 'own' variables from Common;
!            changed error messages to quoted strings;
!            replaced XERRWV/XERRWD with 1993 revised version;
!            converted prologues, comments, error messages to mixed case;
!            converted arithmetic IF statements to logical IF statements;
!            numerous corrections to prologues and internal comments.
!  20010507  Converted single precision source to double precision.
!  20020502  Corrected declarations in descriptions of user routines.
!  20031105  Restored 'own' variables to Common block, to enable
!            interrupt/restart feature.
!  20031112  Added SAVE statements for data-loaded constants.
!  20031117  Changed internal names NRE, LSAVR to NFE, LSAVF resp.
!
! -----------------------------------------------------------------------
!  Other routines in the DLSOIBT package.
!
!  In addition to Subroutine DLSOIBT, the DLSOIBT package includes the
!  following subroutines and function routines:
!   DAIGBT   computes the initial value of the vector
!              dy/dt = A-inverse * g
!   DINTDY   computes an interpolated value of the y vector at t = TOUT.
!   DSTODI   is the core integrator, which does one step of the
!            integration and the associated error control.
!   DCFODE   sets all method coefficients and test constants.
!   DEWSET   sets the error weight vector EWT before each step.
!   DVNORM   computes the weighted RMS-norm of a vector.
!   DSRCOM   is a user-callable routine to save and restore
!            the contents of the internal Common blocks.
!   DPJIBT   computes and preprocesses the Jacobian matrix
!            and the Newton iteration matrix P.
!   DSLSBT   manages solution of linear system in chord iteration.
!   DDECBT and DSOLBT   are routines for solving block-tridiagonal
!            systems of linear algebraic equations.
!   DGEFA and DGESL   are routines from LINPACK for solving full
!            systems of linear algebraic equations.
!   DDOT     is one of the basic linear algebra modules (BLAS).
!   XERRWD, XSETUN, XSETF, and IXSAV handle the printing of all
!            error messages and warnings.  XERRWD is machine-dependent.
!  Note:  DVNORM, DDOT, and IXSAV are function routines.
!  All the others are subroutines.
!
!!-----------------------------------------------------------------------
recursive subroutine dlsoibt(me,Neq,Y,Ydoti,T,Tout,Itol,Rtol,Atol,Itask,Istate,Iopt,Rwork,Lrw,Iwork,Liw,Mf)

    class(odepack_class), intent(inout) :: me   !! the solver state
    logical :: first_step   !! the first step of the problem (ISTATE = 1)
    real(wp), dimension(*) :: Y, Ydoti
    real(wp), dimension(*), intent(in) :: Atol
    real(wp), dimension(*), intent(in) :: Rtol
    real(wp) :: atoli, ayi, big, ewti, h0, hmax, hmx, rh, rtoli, size, sum, tcrit, tdist, tnext, tol, tolsf, tp, w0
    integer :: i, i1, i2, ier, iflag, imxer, ires, kgo, leniw, lenrw, lenwm, lp, lyd0, mb, nb
    logical :: ihit
    integer, intent(in) :: Iopt
    integer, intent(inout) :: Istate
    integer, intent(in) :: Itask
    integer, intent(in) :: Itol
    integer, intent(in) :: Liw
    integer, intent(in) :: Lrw
    integer, intent(in) :: Mf
    integer, intent(inout), dimension(Liw) :: Iwork
    integer, parameter :: mord(2) = [12, 5]   !! default maximum orders (Adams, BDF)
    character(60) :: msg
    integer, parameter :: mxhnl0 = 10, mxstp0 = 500   !! default MXHNIL, MXSTEP
    integer, dimension(*) :: Neq
    real(wp), intent(inout), dimension(Lrw) :: Rwork
    real(wp), intent(inout) :: T
    real(wp), intent(in) :: Tout
    !
    ! -----------------------------------------------------------------------
    !  The following internal Common block contains
    !  (a) variables which are local to any subroutine but whose values must
    !      be preserved between calls to the routine ("own" variables), and
    !  (b) variables which are communicated between subroutines.
    !  The block DLS001 is declared in subroutines DLSOIBT, DINTDY, DSTODI,
    !  DPJIBT, and DSLSBT.
    !  Groups of variables are replaced by dummy arrays in the Common
    !  declarations in routines where those variables are not used.
    ! -----------------------------------------------------------------------
    !
    ihit = .false.
    ! -----------------------------------------------------------------------
    !  Block A.
    !  This code block is executed on every call.
    !  It tests ISTATE and ITASK for legality and branches appropriately.
    !  If ISTATE .gt. 1 but the flag INIT shows that initialization has
    !  not yet been done, an error return occurs.
    !  If ISTATE = 0 or 1 and TOUT = T, return immediately.
    ! -----------------------------------------------------------------------
    first_step = .false.
    if ( Istate<0 .or. Istate>3 ) then
        ! -----------------------------------------------------------------------
        !  Block I.
        !  The following block handles all error returns due to illegal input
        !  (ISTATE = -3), as detected before calling the core integrator.
        !  First the error message routine is called.  If the illegal input
        !  is a negative ISTATE, the run is aborted (apparent infinite loop).
        ! -----------------------------------------------------------------------
        msg = 'DLSOIBT- ISTATE (=I1) illegal.'
        call me%xerrwd(msg,30,1,0,1,Istate,0,0,0.0_wp,0.0_wp)
        if ( Istate>=0 ) then
            call illegal_input()
            return
        endif
        !
        msg = 'DLSOIBT- Run aborted.. apparent infinite loop.    '
        call me%xerrwd(msg,50,303,2,0,0,0,0,0.0_wp,0.0_wp)
        return
    else
        if ( Itask<1 .or. Itask>5 ) then
            msg = 'DLSOIBT- ITASK (=I1) illegal. '
            call me%xerrwd(msg,30,2,0,1,Itask,0,0,0.0_wp,0.0_wp)
            call illegal_input()
            return
        else
            if ( Istate<=1 ) then
                me%dls1%init = 0
                if ( Tout==T ) return
            elseif ( me%dls1%init==0 ) then
                msg = 'DLSOIBT- ISTATE.gt.1 but DLSOIBT not initialized. '
                call me%xerrwd(msg,50,3,0,0,0,0,0,0.0_wp,0.0_wp)
                call illegal_input()
                return
            endif
            if ( Istate/=2 ) then   ! (ISTATE = 2: skip to the stop conditions, Block D)
                ! -----------------------------------------------------------------------
                !  Block B.
                !  The next code block is executed for the initial call (ISTATE = 0 or 1)
                !  or for a continuation call with parameter changes (ISTATE = 3).
                !  It contains checking of all inputs and various initializations.
                !
                !  First check legality of the non-optional inputs NEQ, ITOL, IOPT,
                !  MF, MB, and NB.
                ! -----------------------------------------------------------------------
                if ( Neq(1)<=0 ) then
                    msg = 'DLSOIBT- NEQ (=I1) .lt. 1     '
                    call me%xerrwd(msg,30,4,0,1,Neq(1),0,0,0.0_wp,0.0_wp)
                    call illegal_input()
                    return
                else
                    if ( Istate>1 ) then
                        if ( Neq(1)>me%dls1%n ) then
                            msg = 'DLSOIBT- ISTATE = 3 and NEQ increased (I1 to I2). '
                            call me%xerrwd(msg,50,5,0,2,me%dls1%n,Neq(1),0,0.0_wp,0.0_wp)
                            call illegal_input()
                            return
                        endif
                    endif
                    me%dls1%n = Neq(1)
                    if ( Itol<1 .or. Itol>4 ) then
                        msg = 'DLSOIBT- ITOL (=I1) illegal.  '
                        call me%xerrwd(msg,30,6,0,1,Itol,0,0,0.0_wp,0.0_wp)
                        call illegal_input()
                        return
                    elseif ( Iopt<0 .or. Iopt>1 ) then
                        msg = 'DLSOIBT- IOPT (=I1) illegal.  '
                        call me%xerrwd(msg,30,7,0,1,Iopt,0,0,0.0_wp,0.0_wp)
                        call illegal_input()
                        return
                    else
                        me%dls1%meth = Mf/10
                        me%dls1%miter = Mf - 10*me%dls1%meth
                        if ( me%dls1%meth<1 .or. me%dls1%meth>2 ) then
                            call mf_illegal()
                            return
                        endif
                        if ( me%dls1%miter<1 .or. me%dls1%miter>2 ) then
                            call mf_illegal()
                            return
                        endif
                        mb = Iwork(1)
                        nb = Iwork(2)
                        if ( mb<1 .or. mb>me%dls1%n ) then
                            call mb_nb_illegal()
                            return
                        endif
                        if ( nb<4 ) then
                            msg = 'DLSOIBT- NB (=I1) .lt. 4 illegal.       '
                            call me%xerrwd(msg,40,10,0,1,nb,0,0,0.0_wp,0.0_wp)
                            call illegal_input()
                            return
                        else
                            if ( mb*nb/=me%dls1%n ) then
                                call mb_nb_illegal()
                                return
                            endif
                            !  Next process and check the optional inputs. --------------------------
                            if ( Iopt==1 ) then
                                me%dls1%maxord = Iwork(5)
                                if ( me%dls1%maxord<0 ) then
                                    msg = 'DLSOIBT- MAXORD (=I1) .lt. 0  '
                                    call me%xerrwd(msg,30,11,0,1,me%dls1%maxord,0,0,0.0_wp,0.0_wp)
                                    call illegal_input()
                                    return
                                else
                                    if ( me%dls1%maxord==0 ) me%dls1%maxord = 100
                                    me%dls1%maxord = min(me%dls1%maxord,mord(me%dls1%meth))
                                    me%dls1%mxstep = Iwork(6)
                                    if ( me%dls1%mxstep<0 ) then
                                        msg = 'DLSOIBT- MXSTEP (=I1) .lt. 0  '
                                        call me%xerrwd(msg,30,12,0,1,me%dls1%mxstep,0,0,0.0_wp,0.0_wp)
                                        call illegal_input()
                                        return
                                    else
                                        if ( me%dls1%mxstep==0 ) me%dls1%mxstep = mxstp0
                                        me%dls1%mxhnil = Iwork(7)
                                        if ( me%dls1%mxhnil<0 ) then
                                            msg = 'DLSOIBT- MXHNIL (=I1) .lt. 0  '
                                            call me%xerrwd(msg,30,13,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                                            call illegal_input()
                                            return
                                        else
                                            if ( me%dls1%mxhnil==0 ) me%dls1%mxhnil = mxhnl0
                                            if ( Istate<=1 ) then
                                                h0 = Rwork(5)
                                                if ( (Tout-T)*h0<0.0_wp ) then
                                                    msg = 'DLSOIBT- TOUT (=R1) behind T (=R2)      '
                                                    call me%xerrwd(msg,40,14,0,0,0,0,2,Tout,T)
                                                    msg = '      Integration direction is given by H0 (=R1)  '
                                                    call me%xerrwd(msg,50,14,0,0,0,0,1,h0,0.0_wp)
                                                    call illegal_input()
                                                    return
                                                endif
                                            endif
                                            hmax = Rwork(6)
                                            if ( hmax<0.0_wp ) then
                                                msg = 'DLSOIBT- HMAX (=R1) .lt. 0.0  '
                                                call me%xerrwd(msg,30,15,0,0,0,0,1,hmax,0.0_wp)
                                                call illegal_input()
                                                return
                                            else
                                                me%dls1%hmxi = 0.0_wp
                                                if ( hmax>0.0_wp ) me%dls1%hmxi = 1.0_wp/hmax
                                                me%dls1%hmin = Rwork(7)
                                                if ( me%dls1%hmin<0.0_wp ) then
                                                    msg = 'DLSOIBT- HMIN (=R1) .lt. 0.0  '
                                                    call me%xerrwd(msg,30,16,0,0,0,0,1,me%dls1%hmin,0.0_wp)
                                                    call illegal_input()
                                                    return
                                                endif
                                            endif
                                        endif
                                    endif
                                endif
                            else
                                me%dls1%maxord = mord(me%dls1%meth)
                                me%dls1%mxstep = mxstp0
                                me%dls1%mxhnil = mxhnl0
                                if ( Istate<=1 ) h0 = 0.0_wp
                                me%dls1%hmxi = 0.0_wp
                                me%dls1%hmin = 0.0_wp
                            endif
                            ! -----------------------------------------------------------------------
                            !  Set work array pointers and check lengths LRW and LIW.
                            !  Pointers to segments of RWORK and IWORK are named by prefixing L to
                            !  the name of the segment.  E.g., the segment YH starts at RWORK(LYH).
                            !  Segments of RWORK (in order) are denoted YH, WM, EWT, SAVR, ACOR.
                            ! -----------------------------------------------------------------------
                            me%dls1%lyh = 21
                            if ( Istate<=1 ) me%dls1%nyh = me%dls1%n
                            me%dls1%lwm = me%dls1%lyh + (me%dls1%maxord+1)*me%dls1%nyh
                            lenwm = 3*mb*mb*nb + 2
                            me%dls1%lewt = me%dls1%lwm + lenwm
                            me%dls1%lsavf = me%dls1%lewt + me%dls1%n
                            me%dls1%lacor = me%dls1%lsavf + me%dls1%n
                            lenrw = me%dls1%lacor + me%dls1%n - 1
                            Iwork(17) = lenrw
                            me%dls1%liwm = 1
                            leniw = 20 + me%dls1%n
                            Iwork(18) = leniw
                            if ( lenrw>Lrw ) then
                                msg = 'DLSOIBT- RWORK length needed, LENRW (=I1), exceeds LRW (=I2)'
                                call me%xerrwd(msg,60,17,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
                                call illegal_input()
                                return
                            elseif ( leniw>Liw ) then
                                msg = 'DLSOIBT- IWORK length needed, LENIW (=I1), exceeds LIW (=I2)'
                                call me%xerrwd(msg,60,18,0,2,leniw,Liw,0,0.0_wp,0.0_wp)
                                call illegal_input()
                                return
                            else
                                !  Check RTOL and ATOL for legality. ------------------------------------
                                rtoli = Rtol(1)
                                atoli = Atol(1)
                                do i = 1, me%dls1%n
                                    if ( Itol>=3 ) rtoli = Rtol(i)
                                    if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
                                    if ( rtoli<0.0_wp ) then
                                        msg = 'DLSOIBT- RTOL(=I1) is R1 .lt. 0.0       '
                                        call me%xerrwd(msg,40,19,0,1,i,0,1,rtoli,0.0_wp)
                                        call illegal_input()
                                        return
                                    elseif ( atoli<0.0_wp ) then
                                        msg = 'DLSOIBT- ATOL(=I1) is R1 .lt. 0.0       '
                                        call me%xerrwd(msg,40,20,0,1,i,0,1,atoli,0.0_wp)
                                        call illegal_input()
                                        return
                                    endif
                                enddo
                                if ( Istate<=1 ) then
                                    ! -----------------------------------------------------------------------
                                    !  Block C.
                                    !  The next block is for the initial call only (ISTATE = 0 or 1).
                                    !  It contains all remaining initializations, the call to DAIGBT
                                    !  (if ISTATE = 1), and the calculation of the initial step size.
                                    !  The error weights in EWT are inverted after being loaded.
                                    ! -----------------------------------------------------------------------
                                    me%dls1%uround = epsilon(0.0_wp)
                                    me%dls1%tn = T
                                    if ( Itask==4 .or. Itask==5 ) then
                                        tcrit = Rwork(1)
                                        if ( (tcrit-Tout)*(Tout-T)<0.0_wp ) then
                                            call tcrit_behind_tout()
                                            return
                                        endif
                                        if ( h0/=0.0_wp .and. (T+h0-tcrit)*h0>0.0_wp ) h0 = tcrit - T
                                    endif
                                    me%dls1%jstart = 0
                                    Rwork(me%dls1%lwm) = sqrt(me%dls1%uround)
                                    me%dls1%nhnil = 0
                                    me%dls1%nst = 0
                                    me%dls1%nfe = 0
                                    me%dls1%nje = 0
                                    me%dls1%nslast = 0
                                    me%dls1%hu = 0.0_wp
                                    me%dls1%nqu = 0
                                    me%dls1%ccmax = 0.3_wp
                                    me%dls1%maxcor = 3
                                    me%dls1%msbp = 20
                                    me%dls1%mxncf = 10
                                    !  Compute initial dy/dt, if necessary, and load it and initial Y into YH
                                    lyd0 = me%dls1%lyh + me%dls1%nyh
                                    lp = me%dls1%lwm + 1
                                    if ( Istate==1 ) then
                                        !  Initial dy/dt was supplied.  Load into YH (LYD0 points to YH(*,2).). -
                                        do i = 1, me%dls1%n
                                            Rwork(i+me%dls1%lyh-1) = Y(i)
                                            Rwork(i+lyd0-1) = Ydoti(i)
                                        enddo
                                    else
                                        !  DLSOIBT must compute initial dy/dt (LYD0 points to YH(*,2)). ---------
                                        call daigbt(me,Neq,T,Y,Rwork(lyd0),mb,nb,Rwork(lp),Iwork(21),ier)
                                        me%dls1%nfe = me%dls1%nfe + 1
                                        if ( ier<0 ) then
                                            !  DAIGBT failed because a diagonal block of A matrix was singular. -----
                                            ier = -ier
                                            msg = 'DLSOIBT- Attempt to initialize dy/dt failed:  Matrix A has a'
                                            call me%xerrwd(msg,60,207,0,0,0,0,0,0.0_wp,0.0_wp)
                                            msg = '      singular diagonal block, block no. = (I1)   '
                                            call me%xerrwd(msg,50,207,0,1,ier,0,0,0.0_wp,0.0_wp)
                                            Istate = -8
                                            return
                                        elseif ( ier>0 ) then
                                            !  DAIGBT failed because RES set IRES to 2 or 3. ------------------------
                                            msg = 'DLSOIBT- Attempt to initialize dy/dt failed       '
                                            call me%xerrwd(msg,50,208,0,0,0,0,0,0.0_wp,0.0_wp)
                                            msg = '      because residual routine set its error flag '
                                            call me%xerrwd(msg,50,208,0,0,0,0,0,0.0_wp,0.0_wp)
                                            msg = '      to IRES = (I1)'
                                            call me%xerrwd(msg,20,208,0,1,ier,0,0,0.0_wp,0.0_wp)
                                            Istate = -8
                                            return
                                        else
                                            do i = 1, me%dls1%n
                                                Rwork(i+me%dls1%lyh-1) = Y(i)
                                            enddo
                                        endif
                                    endif
                                    !  Load and invert the EWT array.  (H is temporarily set to 1.0.) -------
                                    me%dls1%nq = 1
                                    me%dls1%h = 1.0_wp
                                    call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                                    do i = 1, me%dls1%n
                                        if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                                            ewti = Rwork(me%dls1%lewt+i-1)
                                            msg = 'DLSOIBT- EWT(I1) is R1 .le. 0.0         '
                                            call me%xerrwd(msg,40,21,0,1,i,0,1,ewti,0.0_wp)
                                            call illegal_input()
                                            return
                                        else
                                            Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                                        endif
                                    enddo
                                    ! -----------------------------------------------------------------------
                                    !  The coding below computes the step size, H0, to be attempted on the
                                    !  first step, unless the user has supplied a value for this.
                                    !  First check that TOUT - T differs significantly from zero.
                                    !  A scalar tolerance quantity TOL is computed, as MAX(RTOL(i))
                                    !  if this is positive, or MAX(ATOL(i)/ABS(Y(i))) otherwise, adjusted
                                    !  so as to be between 100*UROUND and 1.0E-3.
                                    !  Then the computed value H0 is given by..
                                    !                                       NEQ
                                    !    H0**2 = TOL / ( w0**-2 + (1/NEQ) * Sum ( YDOT(i)/ywt(i) )**2  )
                                    !                                        1
                                    !  where   w0      = MAX ( ABS(T), ABS(TOUT) ),
                                    !          YDOT(i) = i-th component of initial value of dy/dt,
                                    !          ywt(i)  = EWT(i)/TOL  (a weight for y(i)).
                                    !  The sign of H0 is inferred from the initial values of TOUT and T.
                                    ! -----------------------------------------------------------------------
                                    if ( h0==0.0_wp ) then
                                        tdist = abs(Tout-T)
                                        w0 = max(abs(T),abs(Tout))
                                        if ( tdist<2.0_wp*me%dls1%uround*w0 ) then
                                            msg = 'DLSOIBT- TOUT(=R1) too close to T(=R2) to start integration.'
                                            call me%xerrwd(msg,60,22,0,0,0,0,2,Tout,T)
                                            call illegal_input()
                                            return
                                        else
                                            tol = Rtol(1)
                                            if ( Itol>2 ) then
                                                do i = 1, me%dls1%n
                                                    tol = max(tol,Rtol(i))
                                                enddo
                                            endif
                                            if ( tol<=0.0_wp ) then
                                                atoli = Atol(1)
                                                do i = 1, me%dls1%n
                                                    if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
                                                    ayi = abs(Y(i))
                                                    if ( ayi/=0.0_wp ) tol = max(tol,atoli/ayi)
                                                enddo
                                            endif
                                            tol = max(tol,100.0_wp*me%dls1%uround)
                                            tol = min(tol,0.001_wp)
                                            sum = dvnorm(me%dls1%n,Rwork(lyd0),Rwork(me%dls1%lewt))
                                            sum = 1.0_wp/(tol*w0*w0) + tol*sum**2
                                            h0 = 1.0_wp/sqrt(sum)
                                            h0 = min(h0,tdist)
                                            h0 = sign(h0,Tout-T)
                                        endif
                                    endif
                                    !  Adjust H0 if necessary to meet HMAX bound. ---------------------------
                                    rh = abs(h0)*me%dls1%hmxi
                                    if ( rh>1.0_wp ) h0 = h0/rh
                                    !  Load H with H0 and scale YH(*,2) by H0. ------------------------------
                                    me%dls1%h = h0
                                    do i = 1, me%dls1%n
                                        Rwork(i+lyd0-1) = h0*Rwork(i+lyd0-1)
                                    enddo
                                    first_step = .true.   ! (skip Block D, and the EWT update before the first step)
                                else
                                    !  If ISTATE = 3, set flag to signal parameter changes to DSTODI. -------
                                    me%dls1%jstart = -1
                                    if ( me%dls1%nq>me%dls1%maxord ) then
                                        !  MAXORD was reduced below NQ.  Copy YH(*,MAXORD+2) into YDOTI.---------
                                        do i = 1, me%dls1%n
                                            Ydoti(i) = Rwork(i+me%dls1%lwm-1)
                                        enddo
                                    endif
                                    !  Reload WM(1) = RWORK(lWM), since lWM may have changed. ---------------
                                    Rwork(me%dls1%lwm) = sqrt(me%dls1%uround)
                                    if ( me%dls1%n/=me%dls1%nyh ) then
                                        !  NEQ was reduced.  Zero part of YH to avoid undefined references. -----
                                        i1 = me%dls1%lyh + me%dls1%l*me%dls1%nyh
                                        i2 = me%dls1%lyh + (me%dls1%maxord+1)*me%dls1%nyh - 1
                                        if ( i1<=i2 ) then
                                            do i = i1, i2
                                                Rwork(i) = 0.0_wp
                                            enddo
                                        endif
                                    endif
                                endif
                            endif
                        endif
                    endif
                endif
            endif   ! (ISTATE /= 2)
        endif
        ! -----------------------------------------------------------------------
        !  Block D.
        !  The next code block is for continuation calls only (ISTATE = 2 or 3)
        !  and is to check stop conditions before taking a step.
        ! -----------------------------------------------------------------------
        if ( .not.first_step ) then
            BLOCKD: block
                me%dls1%nslast = me%dls1%nst
                select case (Itask)
                case (2)
                    exit BLOCKD
                case (3)
                    tp = me%dls1%tn - me%dls1%hu*(1.0_wp+100.0_wp*me%dls1%uround)
                    if ( (tp-Tout)*me%dls1%h>0.0_wp ) then
                        msg = 'DLSOIBT- ITASK = I1 and TOUT (=R1) behind TCUR - HU (= R2)  '
                        call me%xerrwd(msg,60,23,0,1,Itask,0,2,Tout,tp)
                        call illegal_input()
                        return
                    else
                        if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
                            call return_at_tn()
                            return
                        endif
                        exit BLOCKD
                    endif
                case (4)
                    tcrit = Rwork(1)
                    if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                        call tcrit_behind_tcur()
                        return
                    endif
                    if ( (tcrit-Tout)*me%dls1%h<0.0_wp ) then
                        call tcrit_behind_tout()
                        return
                    endif
                    if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
                        call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                        if ( iflag/=0 ) then
                            call trouble_in_dintdy()
                            return
                        endif
                        T = Tout
                        call return_ok()
                        return
                    endif
                case (5)
                    tcrit = Rwork(1)
                    if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                        call tcrit_behind_tcur()
                        return
                    endif
                case default
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) exit BLOCKD
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    if ( iflag/=0 ) then
                        call trouble_in_dintdy()
                        return
                    endif
                    T = Tout
                    call return_ok()
                    return
                endselect
                hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                if ( ihit ) then
                    call return_at_tn()
                    return
                endif
                tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                    me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                    if ( Istate==2 ) me%dls1%jstart = -2
                endif
            end block BLOCKD
        endif   ! (.not.first_step)
    endif
    ! -----------------------------------------------------------------------
    !  Block E.
    !  The next block is normally executed for all calls and contains
    !  the call to the one-step core integrator DSTODI.
    !
    !  This is a looping point for the integration steps.
    !
    !  First check for too many steps being taken, update EWT (if not at
    !  start of problem), check for too much accuracy being requested, and
    !  check for H below the roundoff level in T.
    ! -----------------------------------------------------------------------
    STEP: do
        if ( .not.first_step ) then
            if ( (me%dls1%nst-me%dls1%nslast)>=me%dls1%mxstep ) then
                ! -----------------------------------------------------------------------
                !  Block H.
                !  The following block handles all unsuccessful returns other than
                !  those for illegal input.  First the error message routine is called.
                !  If there was an error test or convergence test failure, IMXER is set.
                !  Then Y is loaded from YH and T is set to TN.
                !  The optional outputs are loaded into the work arrays before returning.
                ! -----------------------------------------------------------------------
                !  The maximum number of steps was taken before reaching TOUT. ----------
                msg = 'DLSOIBT- At current T (=R1), MXSTEP (=I1) steps   '
                call me%xerrwd(msg,50,201,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      taken on this call before reaching TOUT     '
                call me%xerrwd(msg,50,201,0,1,me%dls1%mxstep,0,1,me%dls1%tn,0.0_wp)
                Istate = -1
                call error_return_with_ydoti()
                return
            else
                call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                do i = 1, me%dls1%n
                    if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                        !  EWT(i) .le. 0.0 for some i (not at start of problem). ----------------
                        ewti = Rwork(me%dls1%lewt+i-1)
                        msg = 'DLSOIBT- At T (=R1), EWT(I1) has become R2 .le. 0.'
                        call me%xerrwd(msg,50,202,0,1,i,0,2,me%dls1%tn,ewti)
                        Istate = -6
                        call error_return()
                        return
                    else
                        Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                    endif
                enddo
            endif
        endif
        first_step = .false.
        tolsf = me%dls1%uround*dvnorm(me%dls1%n,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
        if ( tolsf<=1.0_wp ) then
            if ( (me%dls1%tn+me%dls1%h)==me%dls1%tn ) then
                me%dls1%nhnil = me%dls1%nhnil + 1
                if ( me%dls1%nhnil<=me%dls1%mxhnil ) then
                    msg = 'DLSOIBT- Warning..Internal T (=R1) and H (=R2) are'
                    call me%xerrwd(msg,50,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '      such that in the machine, T + H = T on the next step  '
                    call me%xerrwd(msg,60,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '     (H = step size). Solver will continue anyway.'
                    call me%xerrwd(msg,50,101,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                    if ( me%dls1%nhnil>=me%dls1%mxhnil ) then
                        msg = 'DLSOIBT- Above warning has been issued I1 times.  '
                        call me%xerrwd(msg,50,102,0,0,0,0,0,0.0_wp,0.0_wp)
                        msg = '     It will not be issued again for this problem.'
                        call me%xerrwd(msg,50,102,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                    endif
                endif
            endif
            ! -----------------------------------------------------------------------
            !      CALL DSTODI(NEQ,Y,YH,NYH,YH1,EWT,SAVF,SAVR,ACOR,WM,IWM,RES,
            !                  ADDA,JAC,DPJIBT,DSLSBT)
            !  Note: SAVF in DSTODI occupies the same space as YDOTI in DLSOIBT.
            ! -----------------------------------------------------------------------
            call dstodi(me,Neq,Y,Rwork(me%dls1%lyh),me%dls1%nyh,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt), &
                      & Ydoti,Rwork(me%dls1%lsavf),Rwork(me%dls1%lacor),           &
                      & Rwork(me%dls1%lwm),Iwork(me%dls1%liwm),dpjibt,dslsbt)
            kgo = 1 - me%dls1%kflag
            select case (kgo)
            case (2)
                !  KFLAG = -1.  Error test failed repeatedly or with ABS(H) = HMIN. -----
                msg = 'DLSOIBT- At T (=R1) and step size H (=R2), the    '
                call me%xerrwd(msg,50,204,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = 'error test failed repeatedly or with ABS(H) = HMIN'
                call me%xerrwd(msg,50,204,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -4
                call compute_imxer()
                return
            case (3)
                !  KFLAG = -2.  Convergence failed repeatedly or with ABS(H) = HMIN. ----
                msg = 'DLSOIBT- At T (=R1) and step size H (=R2), the    '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      corrector convergence failed repeatedly     '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      or with ABS(H) = HMIN   '
                call me%xerrwd(msg,30,205,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -5
                call compute_imxer()
                return
            case (4)
            case (5)
                !  IRES = 3 returned by RES, despite retries by DSTODI.------------------
                msg = 'DLSOIBT- At T (=R1) residual routine returned     '
                call me%xerrwd(msg,50,206,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      error IRES = 3 repeatedly.        '
                call me%xerrwd(msg,40,206,0,0,0,0,1,me%dls1%tn,0.0_wp)
                Istate = -7
                call error_return()
                return
            case default
                !
                !  KGO = 1:success; 2:error test failure; 3:convergence failure;
                !        4:RES ordered return; 5:RES returned error.
                ! -----------------------------------------------------------------------
                !  Block F.
                !  The following block handles the case of a successful return from the
                !  core integrator (KFLAG = 0).  Test for stop conditions.
                ! -----------------------------------------------------------------------
                me%dls1%init = 1
                select case (Itask)
                case (2)
                case (3)
                    !  ITASK = 3.  Jump to exit if TOUT was reached. ------------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                case (4)
                    !  ITASK = 4.  See if TOUT or TCRIT was reached.  Adjust H if necessary.
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) then
                        hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                        ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                        if ( .not.(ihit) ) then
                            tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                            if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                                me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                                me%dls1%jstart = -2
                            endif
                            cycle STEP
                        endif
                    else
                        call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                        T = Tout
                        call return_ok()
                        return
                    endif
                case (5)
                    !  ITASK = 5.  see if TCRIT was reached and jump to exit. ---------------
                    hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                    ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                case default
                    !  ITASK = 1.  If TOUT has been reached, interpolate. -------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    T = Tout
                    call return_ok()
                    return
                endselect
            endselect
        else
            tolsf = tolsf*2.0_wp
            if ( me%dls1%nst==0 ) then
                msg = 'DLSOIBT- At start of problem, too much accuracy   '
                call me%xerrwd(msg,50,26,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      requested for precision of machine..  See TOLSF (=R1) '
                call me%xerrwd(msg,60,26,0,0,0,0,1,tolsf,0.0_wp)
                Rwork(14) = tolsf
                call illegal_input()
                return
            else
                !  Too much accuracy requested for machine precision. -------------------
                msg = 'DLSOIBT- At T (=R1), too much accuracy requested  '
                call me%xerrwd(msg,50,203,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      for precision of machine..  See TOLSF (=R2) '
                call me%xerrwd(msg,50,203,0,0,0,0,2,me%dls1%tn,tolsf)
                Rwork(14) = tolsf
                Istate = -2
                call error_return()
                return
            endif
        endif
        ! -----------------------------------------------------------------------
        !  Block G.
        !  The following block handles all successful returns from DLSOIBT.
        !  If ITASK .ne. 1, Y is loaded from YH and T is set accordingly.
        !  ISTATE is set to 2, and the optional outputs are loaded into the
        !  work arrays before returning.
        ! -----------------------------------------------------------------------
        call return_at_tn()
        return
    enddo STEP

contains

    subroutine return_at_tn()   ! (label 300)
        integer :: i
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        T = me%dls1%tn
        if ( Itask==4 .or. Itask==5 ) then
            if ( ihit ) T = tcrit
        endif
        call return_ok()
    end subroutine return_at_tn

    subroutine return_ok()   ! (label 400)
        Istate = 2
        if ( me%dls1%kflag==-3 ) Istate = 3
        Rwork(11) = me%dls1%hu
        Rwork(12) = me%dls1%h
        Rwork(13) = me%dls1%tn
        Iwork(11) = me%dls1%nst
        Iwork(12) = me%dls1%nfe
        Iwork(13) = me%dls1%nje
        Iwork(14) = me%dls1%nqu
        Iwork(15) = me%dls1%nq
    end subroutine return_ok

    subroutine compute_imxer()   ! (label 500)
        integer :: i
        big = 0.0_wp
        imxer = 1
        do i = 1, me%dls1%n
            size = abs(Rwork(i+me%dls1%lacor-1)*Rwork(i+me%dls1%lewt-1))
            if ( big<size ) then
                big = size
                imxer = i
            endif
        enddo
        Iwork(16) = imxer
        !  Compute residual if relevant. ----------------------------------------
        call error_return_with_ydoti()
    end subroutine compute_imxer

    subroutine error_return_with_ydoti()   ! (label 600)
        integer :: i
        lyd0 = me%dls1%lyh + me%dls1%nyh
        do i = 1, me%dls1%n
            Rwork(i+me%dls1%lsavf-1) = Rwork(i+lyd0-1)/me%dls1%h
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        ires = 1
        call me%call_ode_res(Neq,me%dls1%tn,Y,Rwork(me%dls1%lsavf),Ydoti,ires)
        me%dls1%nfe = me%dls1%nfe + 1
        if ( ires>1 ) then
            msg = 'DLSOIBT- Residual routine set its flag IRES       '
            call me%xerrwd(msg,50,210,0,0,0,0,0,0.0_wp,0.0_wp)
            msg = '      to (I1) when called for final output.       '
            call me%xerrwd(msg,50,210,0,1,ires,0,0,0.0_wp,0.0_wp)
        endif
        call error_outputs()
    end subroutine error_return_with_ydoti

    subroutine error_return()   ! (label 700)
        integer :: i
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        call error_outputs()
    end subroutine error_return

    subroutine error_outputs()   ! (label 800)
        T = me%dls1%tn
        Rwork(11) = me%dls1%hu
        Rwork(12) = me%dls1%h
        Rwork(13) = me%dls1%tn
        Iwork(11) = me%dls1%nst
        Iwork(12) = me%dls1%nfe
        Iwork(13) = me%dls1%nje
        Iwork(14) = me%dls1%nqu
        Iwork(15) = me%dls1%nq
    end subroutine error_outputs

    subroutine mf_illegal()   ! (label 900)
        msg = 'DLSOIBT- MF (=I1) illegal.    '
        call me%xerrwd(msg,30,8,0,1,Mf,0,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine mf_illegal

    subroutine mb_nb_illegal()   ! (label 1000)
        msg = 'DLSOIBT- MB (=I1) or NB (=I2) illegal.  '
        call me%xerrwd(msg,40,9,0,2,mb,nb,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine mb_nb_illegal

    subroutine tcrit_behind_tcur()   ! (label 1100)
        msg = 'DLSOIBT- ITASK = 4 or 5 and TCRIT (=R1) behind TCUR (=R2)   '
        call me%xerrwd(msg,60,24,0,0,0,0,2,tcrit,me%dls1%tn)
        call illegal_input()
    end subroutine tcrit_behind_tcur

    subroutine tcrit_behind_tout()   ! (label 1200)
        msg = 'DLSOIBT- ITASK = 4 or 5 and TCRIT (=R1) behind TOUT (=R2)   '
        call me%xerrwd(msg,60,25,0,0,0,0,2,tcrit,Tout)
        call illegal_input()
    end subroutine tcrit_behind_tout

    subroutine trouble_in_dintdy()   ! (label 1300)
        msg = 'DLSOIBT- Trouble in DINTDY.  ITASK = I1, TOUT = R1'
        call me%xerrwd(msg,50,27,0,1,Itask,0,1,Tout,0.0_wp)
        !
        call illegal_input()
    end subroutine trouble_in_dintdy

    subroutine illegal_input()   ! (label 1400)
        Istate = -3
    end subroutine illegal_input

end subroutine dlsoibt

!----------------------------------------------------------------------------------------------------------------------------------!
!==================================================================================================================================!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!==================================================================================================================================!
!>
!!### Synopsis
!!
!! DLSODKR: Livermore Solver for Ordinary Differential equations,
!!          with preconditioned Krylov iteration methods for the
!!          Newton correction linear systems, and with Rootfinding.
!!
!! DLSODKR solves the initial value problem for stiff or nonstiff
!! systems of first order ODEs,
!!```text
!!     dy/dt = f(t,y),  or, in component form,
!!     dy(i)/dt = f(i) = f(i,t,y(1),y(2),...,y(NEQ)) (i = 1,...,NEQ).
!!```
!! At the same time, it locates the roots of any of a set of functions
!!```text
!!     g(i) = g(i,t,y(1),...,y(NEQ))  (i = 1,...,ng).
!!```
!!
!!   This version is in double precision.
!!
!!-----------------------------------------------------------------------
!!### Introduction.
!!
!! This is a modification of the DLSODE package, and differs from it
!! in five ways:

!! 1.  It uses various preconditioned Krylov subspace iteration methods
!!     for the linear algebraic systems that arise in the case of stiff
!!     systems.  See the introductory notes below.
!! 2.  It does automatic switching between functional (fixpoint)
!!     iteration and Newton iteration in the corrector iteration.
!! 3.  It finds the root of at least one of a set of constraint
!!     functions g(i) of the independent and dependent variables.
!!     It finds only those roots for which some g(i), as a function
!!     of t, changes sign in the interval of integration.
!!     It then returns the solution at the root, if that occurs
!!     sooner than the specified stop condition, and otherwise returns
!!     the solution according the specified stop condition.
!! 4.  It supplies to JAC an input flag, JOK, which indicates whether
!!     JAC may (optionally) bypass the evaluation of Jacobian matrix data
!!     and instead process saved data (with the current value of scalar hl0).
!! 5.  It contains a new subroutine that calculates the initial step
!!     size to be attempted.
!!
!!### Introduction to the Krylov methods in DLSODKR:
!!
!! The linear systems that must be solved have the form
!!```text
!!   A * x  = b,  where  A = identity - hl0 * (df/dy) .
!!```
!! Here hl0 is a scalar, and df/dy is the Jacobian matrix of partial
!! derivatives of f (NEQ by NEQ).
!!
!! The particular Krylov method is chosen by setting the second digit,
!! MITER, in the method flag MF.
!! Currently, the values of MITER have the following meanings:
!!
!!  MITER  | description
!!  ------ | ------------------------------------------------------------
!!   1     | means the Scaled Preconditioned Incomplete
!!         | Orthogonalization Method (SPIOM).
!!         |
!!   2     | means an incomplete version of the preconditioned scaled
!!         | Generalized Minimal Residual method (SPIGMR).
!!         | This is the best choice in general.
!!         |
!!   3     | means the Preconditioned Conjugate Gradient method (PCG).
!!         | Recommended only when df/dy is symmetric or nearly so.
!!         |
!!   4     | means the scaled Preconditioned Conjugate Gradient method
!!         | (PCGS).  Recommended only when D-inverse \* df/dy \* D is
!!         | symmetric or nearly so, where D is the diagonal scaling
!!         | matrix with elements 1/EWT(i) (see RTOL/ATOL description).
!!         |
!!   9     | means that only a user-supplied matrix P (approximating A)
!!         | will be used, with no Krylov iteration done.  This option
!!         | allows the user to provide the complete linear system
!!         | solution algorithm, if desired.
!!
!! The user can apply preconditioning to the linear system A\*x = b,
!! by means of arbitrary matrices (the preconditioners).
!!
!! In the case of SPIOM and SPIGMR, one can apply left and right
!! preconditioners P1 and P2, and the basic iterative method is then
!! applied to the matrix (P1-inverse)\*A\*(P2-inverse) instead of to the
!! matrix A.  The product P1\*P2 should be an approximation to matrix A
!! such that linear systems with P1 or P2 are easier to solve than with
!! A.  Preconditioning from the left only or right only means using
!! P2 = identity or P1 = identity, respectively.
!!
!! In the case of the PCG and PCGS methods, there is only one
!! preconditioner matrix P (but it can be the product of more than one).
!! It should approximate the matrix A but allow for relatively
!! easy solution of linear systems with coefficient matrix P.
!! For PCG, P should be positive definite symmetric, or nearly so,
!! and for PCGS, the scaled preconditioner D-inverse \* P \* D
!! should be symmetric or nearly so.
!!
!! If the Jacobian J = df/dy splits in a natural way into a sum
!! J = J1 + J2, then one possible choice of preconditioners is
!! P1 = identity - hl0 \* J1  and  P2 = identity - hl0 \* J2
!! provided each of these is easy to solve (or approximately solve).
!!
!!-----------------------------------------------------------------------
!! Summary of Usage.
!!
!! Communication between the user and the DLSODKR package, for normal
!! situations, is summarized here.  This summary describes only a subset
!! of the full set of options available.  See the full description for
!! details, including optional communication, nonstandard options,
!! and instructions for special situations.  See also the demonstration
!! program distributed with this solver.
!!
!! **A.** First provide a subroutine of the form:
!!```fortran
!!               SUBROUTINE F (NEQ, T, Y, YDOT)
!!               DOUBLE PRECISION T, Y(*), YDOT(*)
!!```
!! which supplies the vector function f by loading YDOT(i) with f(i).
!!
!! **B.** Provide a subroutine of the form:
!!```fortran
!!               SUBROUTINE G (NEQ, T, Y, NG, GOUT)
!!               DOUBLE PRECISION T, Y(*), GOUT(NG)
!!```
!! which supplies the vector function g by loading GOUT(i) with
!! g(i), the i-th constraint function whose root is sought.
!!
!! **C.** Next determine (or guess) whether or not the problem is stiff.
!! Stiffness occurs when the Jacobian matrix df/dy has an eigenvalue
!! whose real part is negative and large in magnitude, compared to the
!! reciprocal of the t span of interest.  If the problem is nonstiff,
!! use a method flag MF = 10.  If it is stiff, MF should be between 21
!! and 24, or possibly 29.  MF = 22 is generally the best choice.
!! Use 23 or 24 only if symmetry is present.  Use MF = 29 if the
!! complete linear system solution is to be provided by the user.
!! The following four parameters must also be set.
!!```text
!!  IWORK(1) = LWP  = length of real array WP for preconditioning.
!!  IWORK(2) = LIWP = length of integer array IWP for preconditioning.
!!  IWORK(3) = JPRE = preconditioner type flag:
!!                  = 0 for no preconditioning (P1 = P2 = P = identity)
!!                  = 1 for left-only preconditioning (P2 = identity)
!!                  = 2 for right-only preconditioning (P1 = identity)
!!                  = 3 for two-sided preconditioning (and PCG or PCGS)
!!  IWORK(4) = JACFLG = flag for whether JAC is called.
!!                    = 0 if JAC is not to be called,
!!                    = 1 if JAC is to be called.
!!```
!! Use JACFLG = 1 if JAC computes any nonconstant data for use in
!! preconditioning, such as Jacobian elements.
!! The arrays WP and IWP are work arrays under the user's control,
!! for use in the routines that perform preconditioning operations.
!!
!! **D.** If the problem is stiff, you must supply two routines that deal
!! with the preconditioning of the linear systems to be solved.
!!
!! These are as follows:
!!```fortran
!!     SUBROUTINE JAC (F, NEQ, T, Y, YSV, REWT, FTY,V,HL0,JOK,WP,IWP,IER)
!!     DOUBLE PRECISION T, Y(*), YSV(*), REWT(*), FTY(*), V(*), HL0,WP(*)
!!     INTEGER IWP(*)
!!```
!! This routine must evaluate and preprocess any parts of the
!! Jacobian matrix df/dy involved in the preconditioners P1, P2, P.
!! The Y and FTY arrays contain the current values of y and f(t,y),
!! respectively, and YSV also contains the current value of y.
!! The array V is work space of length NEQ.
!!
!! JAC must multiply all computed Jacobian elements by the scalar
!! -HL0, add the identity matrix, and do any factorization
!! operations called for, in preparation for solving linear systems
!! with a coefficient matrix of P1, P2, or P.  The matrix P1\*P2 or P
!! should be an approximation to  identity - hl0 \* (df/dy).
!! JAC should return IER = 0 if successful, and IER .ne. 0 if not.
!! (If IER .ne. 0, a smaller time step will be tried.)
!!
!! JAC may alter Y and V, but not YSV, REWT, FTY, or HL0.
!!
!! The JOK argument can be ignored (or see full description below).
!!```fortran
!!     SUBROUTINE PSOL (NEQ, T, Y, FTY, WK, HL0, WP, IWP, B, LR, IER)
!!     DOUBLE PRECISION T, Y(*), FTY(*), WK(*), HL0, WP(*), B(*)
!!     INTEGER IWP(*)
!!```
!! This routine must solve a linear system with B as right-hand
!! side and one of the preconditioning matrices, P1, P2, or P, as
!! coefficient matrix, and return the solution vector in B.
!!
!! LR is a flag concerning left vs right preconditioning, input
!! to PSOL.  PSOL is to use P1 if LR = 1 and P2 if LR = 2.
!!
!! In the case of the PCG or PCGS method, LR will be 3, and PSOL
!! should solve the system P\*x = B with the preconditioner matrix P.
!!
!! In the case MF = 29 (no Krylov iteration), LR will be 0,
!! and PSOL is to return in B the desired approximate solution
!! to A \* x = B, where A = identity - hl0 \* (df/dy).
!!
!! PSOL can use data generated in the JAC routine and stored in
!! WP and IWP.  WK is a work array of length NEQ.
!!
!! The argument HL0 is the current value of the scalar appearing
!! in the linear system.  If the old value, at the time of the last
!! JAC call, is needed, it must have been saved by JAC in WP.
!!
!! on return, PSOL should set the error flag IER as follows:
!!```text
!!       IER = 0 if PSOL was successful,
!!       IER .gt. 0 if a recoverable error occurred, meaning that the
!!              time step will be retried,
!!       IER .lt. 0 if an unrecoverable error occurred, meaning that the
!!              solver is to stop immediately.
!!```
!! **E.** Write a main program which calls Subroutine DLSODKR once for
!! each point at which answers are desired.  This should also provide
!! for possible use of logical unit 6 for output of error messages
!! by DLSODKR.  On the first call to DLSODKR, supply arguments as
!! follows:
!!
!! F
!!
!! : name of subroutine for right-hand side vector f.
!!   This name must be declared External in calling program.
!!
!! NEQ
!!
!! : number of first order ODEs.
!!
!! Y
!!
!! : array of initial values, of length NEQ.
!!
!! T
!!
!! : the initial value of the independent variable.
!!
!! TOUT
!!
!! : first point where output is desired (.ne. T).
!!
!! ITOL
!!
!! : 1 or 2 according as ATOL (below) is a scalar or array.
!!
!! RTOL
!!
!! : relative tolerance parameter (scalar).
!!
!! ATOL
!!
!! : absolute tolerance parameter (scalar or array).
!!   The estimated local error in y(i) will be controlled so as
!!   to be roughly less (in magnitude) than
!!             EWT(i) = RTOL\*ABS(Y(i)) + ATOL     if ITOL = 1, or
!!             EWT(i) = RTOL\*ABS(Y(i)) + ATOL(i)  if ITOL = 2.
!!   Thus the local error test passes if, in each component,
!!   either the absolute error is less than ATOL (or ATOL(i)),
!!   or the relative error is less than RTOL.
!!   Use RTOL = 0.0 for pure absolute error control, and
!!   use ATOL = 0.0 (or ATOL(i) = 0.0) for pure relative error
!!   control.  Caution: Actual (global) errors may exceed these
!!   local tolerances, so choose them conservatively.
!!
!! ITASK
!!
!! : 1 for normal computation of output values of y at t = TOUT.
!!
!! ISTATE
!!
!! : integer flag (input and output).  Set ISTATE = 1.
!!
!! IOPT
!!
!! : 0 to indicate no optional inputs used.
!!
!! RWORK
!!
!! : real work array of length at least:
!!```text
!!        20 + 16*NEQ + 3*NG           for MF = 10,
!!        45 + 17*NEQ + 3*NG + LWP     for MF = 21,
!!        61 + 17*NEQ + 3*NG + LWP     for MF = 22,
!!        20 + 15*NEQ + 3*NG + LWP     for MF = 23 or 24,
!!        20 + 12*NEQ + 3*NG + LWP     for MF = 29.
!!```
!!
!! LRW
!!
!! : declared length of RWORK (in user's dimension).
!!
!! IWORK
!!
!! : integer work array of length at least:
!!```text
!!        30            for MF = 10,
!!        35 + LIWP     for MF = 21,
!!        30 + LIWP     for MF = 22, 23, 24, or 29.
!!```
!!
!! LIW
!!
!! : declared length of IWORK (in user's dimension).
!!
!! JAC,PSOL
!!
!! : names of subroutines for preconditioning.
!! These names must be declared External in the calling program.
!!
!! MF
!!
!! : method flag.  Standard values are:
!!
!!  value | description
!!  ----- | --------------------------------------------------------
!!    10  | for nonstiff (Adams) method.
!!    21  | for stiff (BDF) method, with preconditioned SIOM.
!!    22  | for stiff method, with preconditioned GMRES method.
!!    23  | for stiff method, with preconditioned CG method.
!!    24  | for stiff method, with scaled preconditioned CG method.
!!    29  | for stiff method, with user's PSOL routine only.
!!
!! G
!!
!! : name of subroutine for constraint functions, whose
!! roots are desired during the integration.
!! This name must be declared External in calling program.
!!
!! NG
!!
!! : number of constraint functions g(i).  If there are none,
!! set NG = 0, and pass a dummy name for G.
!!
!! JROOT
!!
!! : integer array of length NG for output of root information.
!! See next paragraph.
!!
!! Note that the main program must declare arrays Y, RWORK, IWORK,
!! JROOT, and possibly ATOL.
!!
!! **F.** The output from the first call (or any call) is:
!!
!! Y
!!
!! : array of computed values of y(t) vector.
!!
!! T
!!
!! : corresponding value of independent variable (normally TOUT).
!!
!! ISTATE
!!
!! : values and meanings:
!!
!!  value  | description
!!  ------ | -------------------------------------------------------
!!  2 or 3 | if DLSODKR was successful, negative otherwise.
!!       2 | means no root was found, and TOUT was reached as desired.
!!       3 | means a root was found prior to reaching TOUT.
!!      -1 | means excess work done on this call (perhaps wrong MF).
!!      -2 | means excess accuracy requested (tolerances too small).
!!      -3 | means illegal input detected (see printed message).
!!      -4 | means repeated error test failures (check all inputs).
!!      -5 | means repeated convergence failures (perhaps bad JAC
!!         | or PSOL routine supplied or wrong choice of MF or
!!         | tolerances, or this solver is inappropriate).
!!      -6 | means error weight became zero during problem. (Solution
!!         | component i vanished, and ATOL or ATOL(i) = 0.)
!!      -7 | means an unrecoverable error occurred in PSOL.
!!
!! JROOT
!!
!! : array showing roots found if ISTATE = 3 on return.
!!   JROOT(i) = 1 if g(i) has a root at T, or 0 otherwise.
!!
!! **G.** To continue the integration after a successful return, proceed
!! as follows:
!!
!! 1.  If ISTATE = 2 on return, reset TOUT and call DLSODKR again.
!! 2.  If ISTATE = 3 on return, reset ISTATE to 2 and call DLSODKR again.
!!
!! In either case, no other parameters need be reset.
!!
!!-----------------------------------------------------------------------
!!#### Full Description of User Interface to DLSODKR.
!!
!! The user interface to DLSODKR consists of the following parts.
!!
!! 1.   The call sequence to Subroutine DLSODKR, which is a driver
!!      routine for the solver.  This includes descriptions of both
!!      the call sequence arguments and of user-supplied routines.
!!      Following these descriptions is a description of
!!      optional inputs available through the call sequence, and then
!!      a description of optional outputs (in the work arrays).
!!
!! 2.   Descriptions of other routines in the DLSODKR package that may be
!!      (optionally) called by the user.  These provide the ability to
!!      alter error message handling, save and restore the internal
!!      Common, and obtain specified derivatives of the solution y(t).
!!
!! 3.   Descriptions of Common blocks to be declared in overlay
!!      or similar environments, or to be saved when doing an interrupt
!!      of the problem and continued solution later.
!!
!! 4.   Description of two routines in the DLSODKR package, either of
!!      which the user may replace with his/her own version, if desired.
!!      These relate to the measurement of errors.
!!
!!-----------------------------------------------------------------------
!!#### Part 1.  Call Sequence.
!!
!! The call sequence parameters used for input only are
!!  F, NEQ, TOUT, ITOL, RTOL, ATOL, ITASK, IOPT, LRW, LIW, JAC, PSOL, MF,
!!  G, and NG,
!!
!! that used only for output is  JROOT,
!! and those used for both input and output are
!!  Y, T, ISTATE.
!!
!! The work arrays RWORK and IWORK are also used for conditional and
!! optional inputs and optional outputs.  (The term output here refers
!! to the return from Subroutine DLSODKR to the user's calling program.)
!!
!! The legality of input parameters will be thoroughly checked on the
!! initial call for the problem, but not checked thereafter unless a
!! change in input parameters is flagged by ISTATE = 3 on input.
!!
!! The descriptions of the call arguments are as follows.
!!
!! F
!!
!! : the name of the user-supplied subroutine defining the
!! ODE system.  The system must be put in the first-order
!! form dy/dt = f(t,y), where f is a vector-valued function
!! of the scalar t and the vector y.  Subroutine F is to
!! compute the function f.  It is to have the form
!!```fortran
!!           SUBROUTINE F (NEQ, T, Y, YDOT)
!!           DOUBLE PRECISION T, Y(*), YDOT(*)
!!```
!! where NEQ, T, and Y are input, and the array YDOT = f(t,y)
!! is output.  Y and YDOT are arrays of length NEQ.
!! Subroutine F should not alter Y(1),...,Y(NEQ).
!! F must be declared External in the calling program.
!!
!! Subroutine F may access user-defined quantities in
!! NEQ(2),... and/or in Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in F) and/or Y has length exceeding NEQ(1).
!! See the descriptions of NEQ and Y below.
!!
!! If quantities computed in the F routine are needed
!! externally to DLSODKR, an extra call to F should be made
!! for this purpose, for consistent and accurate results.
!! If only the derivative dy/dt is needed, use DINTDY instead.
!!
!! NEQ
!!
!! : the size of the ODE system (number of first order
!! ordinary differential equations).  Used only for input.
!! NEQ may be decreased, but not increased, during the problem.
!! If NEQ is decreased (with ISTATE = 3 on input), the
!! remaining components of Y should be left undisturbed, if
!! these are to be accessed in the user-supplied routines.
!!
!! Normally, NEQ is a scalar, and it is generally referred to
!! as a scalar in this user interface description.  However,
!! NEQ may be an array, with NEQ(1) set to the system size.
!! (The DLSODKR package accesses only NEQ(1).)  In either case,
!! this parameter is passed as the NEQ argument in all calls
!! to the user-supplied routines.  Hence, if it is an array,
!! locations NEQ(2),... may be used to store other integer data
!! and pass it to the user-supplied routines. Each such routine
!! must include NEQ in a Dimension statement in that case.
!!
!! Y
!!
!! : a real array for the vector of dependent variables, of
!! length NEQ or more.  Used for both input and output on the
!! first call (ISTATE = 1), and only for output on other calls.
!! On the first call, Y must contain the vector of initial
!! values.  On output, Y contains the computed solution vector,
!! evaluated at T.  If desired, the Y array may be used
!! for other purposes between calls to the solver.
!!
!! This array is passed as the Y argument in all calls to F, G,
!! JAC, and PSOL.  Hence its length may exceed NEQ, and
!! locations Y(NEQ+1),... may be used to store other real data
!! and pass it to the user-supplied routines.
!! (The DLSODKR package accesses only Y(1),...,Y(NEQ).)
!!
!! T
!!
!! : the independent variable.  On input, T is used only on the
!! first call, as the initial point of the integration.
!! On output, after each call, T is the value at which a
!! computed solution y is evaluated (usually the same as TOUT).
!! If a root was found, T is the computed location of the
!! root reached first, on output.
!! On an error return, T is the farthest point reached.
!!
!! TOUT
!!
!! : the next value of t at which a computed solution is desired.
!! Used only for input.
!!
!! When starting the problem (ISTATE = 1), TOUT may be equal
!! to T for one call, then should .ne. T for the next call.
!! For the initial T, an input value of TOUT .ne. T is used
!! in order to determine the direction of the integration
!! (i.e. the algebraic sign of the step sizes) and the rough
!! scale of the problem.  Integration in either direction
!! (forward or backward in t) is permitted.
!!
!! If ITASK = 2 or 5 (one-step modes), TOUT is ignored after
!! the first call (i.e. the first call with TOUT .ne. T).
!! Otherwise, TOUT is required on every call.
!!
!! If ITASK = 1, 3, or 4, the values of TOUT need not be
!! monotone, but a value of TOUT which backs up is limited
!! to the current internal T interval, whose endpoints are
!! TCUR - HU and TCUR (see optional outputs, below, for
!! TCUR and HU).
!!
!! ITOL
!!
!! : an indicator for the type of error control.  See
!! description below under ATOL.  Used only for input.
!!
!! RTOL
!!
!! : a relative error tolerance parameter, either a scalar or
!! an array of length NEQ.  See description below under ATOL.
!! Input only.
!!
!! ATOL
!!
!! : an absolute error tolerance parameter, either a scalar or
!! an array of length NEQ.  Input only.
!!
!! The input parameters ITOL, RTOL, and ATOL determine
!! the error control performed by the solver.  The solver will
!! control the vector E = (E(i)) of estimated local errors
!! in y, according to an inequality of the form
!!```text
!!                    RMS-norm of ( E(i)/EWT(i) )   .le.   1,
!!        where       EWT(i) = RTOL(i)*ABS(Y(i)) + ATOL(i),
!!```
!! and the RMS-norm (root-mean-square norm) here is
!! RMS-norm(v) = SQRT(sum v(i)\*\*2 / NEQ).  Here EWT = (EWT(i))
!! is a vector of weights which must always be positive, and
!! the values of RTOL and ATOL should all be non-negative.
!! The following table gives the types (scalar/array) of
!! RTOL and ATOL, and the corresponding form of EWT(i).
!!
!!  ITOL  | RTOL    | ATOL     | EWT(i)
!!  ----- | ------- | -------- | -----------------------------
!!    1   | scalar  |  scalar  |  RTOL\*ABS(Y(i)) + ATOL
!!    2   | scalar  |  array   |  RTOL\*ABS(Y(i)) + ATOL(i)
!!    3   | array   |  scalar  |  RTOL(i)\*ABS(Y(i)) + ATOL
!!    4   | array   |  array   |  RTOL(i)\*ABS(Y(i)) + ATOL(i)
!!
!! When either of these parameters is a scalar, it need not
!! be dimensioned in the user's calling program.
!!
!! If none of the above choices (with ITOL, RTOL, and ATOL
!! fixed throughout the problem) is suitable, more general
!! error controls can be obtained by substituting
!! user-supplied routines for the setting of EWT and/or for
!! the norm calculation.  See Part 4 below.
!!
!! If global errors are to be estimated by making a repeated
!! run on the same problem with smaller tolerances, then all
!! components of RTOL and ATOL (i.e. of EWT) should be scaled
!! down uniformly.
!!
!! ITASK
!!
!! : an index specifying the task to be performed.
!! Input only.  ITASK has the following values and meanings.
!!
!!  value | description
!!  ----- | -------------------------------------------------------
!!      1 | means normal computation of output values of y(t) at
!!        | t = TOUT (by overshooting and interpolating).
!!      2 | means take one step only and return.
!!      3 | means stop at the first internal mesh point at or
!!        | beyond t = TOUT and return.
!!      4 | means normal computation of output values of y(t) at
!!        | t = TOUT but without overshooting t = TCRIT.
!!        | TCRIT must be input as RWORK(1).  TCRIT may be equal to
!!        | or beyond TOUT, but not behind it in the direction of
!!        | integration.  This option is useful if the problem
!!        | has a singularity at or beyond t = TCRIT.
!!      5 | means take one step, without passing TCRIT, and return.
!!        | TCRIT must be input as RWORK(1).
!!
!! Note:  If ITASK = 4 or 5 and the solver reaches TCRIT
!! (within roundoff), it will return T = TCRIT (exactly) to
!! indicate this (unless ITASK = 4 and TOUT comes before TCRIT,
!! in which case answers at T = TOUT are returned first).
!!
!! ISTATE
!!
!! : an index used for input and output to specify the
!! the state of the calculation.
!!
!! On input, the values of ISTATE are as follows.
!!
!!  value | description
!!  ----- | -------------------------------------------------------
!!      1 | means this is the first call for the problem
!!        | (initializations will be done).  See note below.
!!      2 | means this is not the first call, and the calculation
!!        | is to continue normally, with no change in any input
!!        | parameters except possibly TOUT and ITASK.
!!        | (If ITOL, RTOL, and/or ATOL are changed between calls
!!        | with ISTATE = 2, the new values will be used but not
!!        | tested for legality.)
!!      3 | means this is not the first call, and the
!!        | calculation is to continue normally, but with
!!        | a change in input parameters other than
!!        | TOUT and ITASK.  Changes are allowed in
!!        | NEQ, ITOL, RTOL, ATOL, IOPT, LRW, LIW, MF,
!!        | and any of the optional inputs except H0.
!!        | In addition, immediately following a return with
!!        | ISTATE = 3 (root found), NG and G may be changed.
!!        | (But changing NG from 0 to .gt. 0 is not allowed.)
!!        |
!!        |  Note:  A preliminary call with TOUT = T is not counted
!!        |  as a first call here, as no initialization or checking of
!!        |  input is done.  (Such a call is sometimes useful for the
!!        |  purpose of outputting the initial conditions.)
!!        |  Thus the first call for which TOUT .ne. T requires
!!        |  ISTATE = 1 on input.
!!
!! On output, ISTATE has the following values and meanings.
!!
!!  value | description
!!  ----- | -------------------------------------------------------
!!      1 | means nothing was done; TOUT = T and ISTATE = 1 on input.
!!      2 | means the integration was performed successfully.
!!      3 | means the integration was successful, and one or more
!!        | roots were found before satisfying the stop condition
!!        | specified by ITASK.  See JROOT.
!!     -1 | means an excessive amount of work (more than MXSTEP
!!        | steps) was done on this call, before completing the
!!        | requested task, but the integration was otherwise
!!        | successful as far as T.  (MXSTEP is an optional input
!!        | and is normally 500.)  To continue, the user may
!!        | simply reset ISTATE to a value .gt. 1 and call again
!!        | (the excess work step counter will be reset to 0).
!!        | In addition, the user may increase MXSTEP to avoid
!!        | this error return (see below on optional inputs).
!!     -2 | means too much accuracy was requested for the precision
!!        | of the machine being used.  This was detected before
!!        | completing the requested task, but the integration
!!        | was successful as far as T.  To continue, the tolerance
!!        | parameters must be reset, and ISTATE must be set
!!        | to 3.  The optional output TOLSF may be used for this
!!        | purpose.  (Note: If this condition is detected before
!!        | taking any steps, then an illegal input return
!!        | (ISTATE = -3) occurs instead.)
!!     -3 | means illegal input was detected, before taking any
!!        | integration steps.  See written message for details.
!!        | Note:  If the solver detects an infinite loop of calls
!!        | to the solver with illegal input, it will cause
!!        | the run to stop.
!!     -4 | means there were repeated error test failures on
!!        | one attempted step, before completing the requested
!!        | task, but the integration was successful as far as T.
!!        | The problem may have a singularity, or the input
!!        | may be inappropriate.
!!     -5 | means there were repeated convergence test failures on
!!        | one attempted step, before completing the requested
!!        | task, but the integration was successful as far as T.
!!     -6 | means EWT(i) became zero for some i during the
!!        | integration.  Pure relative error control (ATOL(i)=0.0)
!!        | was requested on a variable which has now vanished.
!!        | The integration was successful as far as T.
!!     -7 | means the PSOL routine returned an unrecoverable error
!!        | flag (IER .lt. 0).  The integration was successful as
!!        | far as T.
!!
!!  **Note**:  Since the normal output value of ISTATE is 2,
!!  it does not need to be reset for normal continuation.
!!  Also, since a negative input value of ISTATE will be
!!  regarded as illegal, a negative output value requires the
!!  user to change it, and possibly other inputs, before
!!  calling the solver again.
!!
!! IOPT
!!
!! : an integer flag to specify whether or not any optional
!! inputs are being used on this call.  Input only.
!! The optional inputs are listed separately below.
!!
!!          IOPT = 0 means no optional inputs are being used.
!!                   Default values will be used in all cases.
!!          IOPT = 1 means one or more optional inputs are being used.
!!
!! RWORK
!!
!! : a real working array (double precision).
!!```text
!!      The length of RWORK must be at least
!!         20 + NYH*(MAXORD+1) + 3*NEQ + 3*NG + LENLS + LWP    where
!!      NYH    = the initial value of NEQ,
!!      MAXORD = 12 (if METH = 1) or 5 (if METH = 2) (unless a
!!               smaller value is given as an optional input),
!!      LENLS = length of work space for linear system (Krylov)
!!              method, excluding preconditioning:
!!        LENLS = 0                               if MITER = 0,
!!        LENLS = NEQ*(MAXL+3) + MAXL**2          if MITER = 1,
!!        LENLS = NEQ*(MAXL+3+MIN(1,MAXL-KMP))
!!             + (MAXL+3)*MAXL + 1                if MITER = 2,
!!        LENLS = 6*NEQ                           if MITER = 3 or 4,
!!        LENLS = 3*NEQ                           if MITER = 9.
!!      (See the MF description for METH and MITER, and the
!!      list of optional inputs for MAXL and KMP.)
!!      LWP = length of real user work space for preconditioning
!!      (see JAC/PSOL).
!!      Thus if default values are used and NEQ is constant,
!!      this length is:
!!         20 + 16*NEQ + 3*NG           for MF = 10,
!!         45 + 24*NEQ + 3*NG + LWP     for MF = 11,
!!         61 + 24*NEQ + 3*NG + LWP     for MF = 12,
!!         20 + 22*NEQ + 3*NG + LWP     for MF = 13 or 14,
!!         20 + 19*NEQ + 3*NG + LWP     for MF = 19,
!!         20 + 9*NEQ + 3*NG            for MF = 20,
!!         45 + 17*NEQ + 3*NG + LWP     for MF = 21,
!!         61 + 17*NEQ + 3*NG + LWP     for MF = 22,
!!         20 + 15*NEQ + 3*NG + LWP     for MF = 23 or 24,
!!         20 + 12*NEQ + 3*NG + LWP     for MF = 29.
!!```
!! The first 20 words of RWORK are reserved for conditional
!! and optional inputs and optional outputs.
!!
!! The following word in RWORK is a conditional input:
!!
!! RWORK(1) = TCRIT = critical value of t which the solver
!! is not to overshoot.  Required if ITASK is
!! 4 or 5, and ignored otherwise.  (See ITASK.)
!!
!! LRW
!!
!! : the length of the array RWORK, as declared by the user.
!! (This will be checked by the solver.)
!!
!! IWORK
!!
!! : an integer work array.  The length of IWORK must be at least
!!             30                 if MITER = 0 (MF = 10 or 20),
!!             30 + MAXL + LIWP   if MITER = 1 (MF = 11, 21),
!!             30 + LIWP          if MITER = 2, 3, 4, or 9.
!!          MAXL = 5 unless a different optional input value is given.
!!          LIWP = length of integer user work space for preconditioning
!!          (see conditional input list following).
!!          The first few words of IWORK are used for conditional and
!!          optional inputs and optional outputs.
!!
!!          The following 4 words in IWORK are conditional inputs,
!!          required if MITER .ge. 1:
!!          IWORK(1) = LWP  = length of real array WP for use in
!!                     preconditioning (part of RWORK array).
!!          IWORK(2) = LIWP = length of integer array IWP for use in
!!                     preconditioning (part of IWORK array).
!!                     The arrays WP and IWP are work arrays under the
!!                     user's control, for use in the routines that
!!                     perform preconditioning operations (JAC and PSOL).
!!          IWORK(3) = JPRE = preconditioner type flag:
!!                   = 0 for no preconditioning (P1 = P2 = P = identity)
!!                   = 1 for left-only preconditioning (P2 = identity)
!!                   = 2 for right-only preconditioning (P1 = identity)
!!                   = 3 for two-sided preconditioning (and PCG or PCGS)
!!          IWORK(4) = JACFLG = flag for whether JAC is called.
!!                   = 0 if JAC is not to be called,
!!                   = 1 if JAC is to be called.
!!                     Use JACFLG = 1 if JAC computes any nonconstant
!!                     data needed in preconditioning operations,
!!                     such as some of the Jacobian elements.
!!
!! LIW
!!
!! : the length of the array IWORK, as declared by the user.
!! (This will be checked by the solver.)
!!
!! Note:  The work arrays must not be altered between calls to DLSODKR
!! for the same problem, except possibly for the conditional and
!! optional inputs, and except for the last 3\*NEQ words of RWORK.
!! The latter space is used for internal scratch space, and so is
!! available for use by the user outside DLSODKR between calls, if
!! desired (but not for use by any of the user-supplied routines).
!!
!! JAC
!!
!! : the name of the user-supplied routine to compute any
!! Jacobian elements (or approximations) involved in the
!! matrix preconditioning operations (MITER .ge. 1).
!! It is to have the form
!!```fortran
!!        SUBROUTINE JAC (F, NEQ, T, Y, YSV, REWT, FTY, V, &
!!       &                HL0, JOK, WP, IWP, IER)
!!        DOUBLE PRECISION T, Y(*), YSV(*), REWT(*), FTY(*), V(*), &
!!       &                 HL0, WP(*)
!!        INTEGER IWP(*)
!!```
!! This routine must evaluate and preprocess any parts of the
!! Jacobian matrix df/dy used in the preconditioners P1, P2, P.
!!
!! The Y and FTY arrays contain the current values of y and
!! f(t,y), respectively, and the YSV array also contains
!! the current y vector.  The array V is work space of length
!! NEQ for use by JAC.  REWT is the array of reciprocal error
!! weights (1/EWT).  JAC must multiply all computed Jacobian
!! elements by the scalar -HL0, add the identity matrix, and do
!! any factorization operations called for, in preparation
!! for solving linear systems with a coefficient matrix of
!! P1, P2, or P.  The matrix P1\*P2 or P should be an &
!! approximation to  identity - hl0 \* (df/dy).  JAC should
!! return IER = 0 if successful, and IER .ne. 0 if not.
!!
!! (If IER .ne. 0, a smaller time step will be tried.)
!! The arrays WP (of length LWP) and IWP (of length LIWP)
!! are for use by JAC and PSOL for work space and for storage
!! of data needed for the solution of the preconditioner
!! linear systems.  Their lengths and contents are under the
!! user's control.
!!
!! The argument JOK is an input flag for optional use
!! by JAC in deciding whether to recompute Jacobian elements
!! or use saved values.  If JOK = -1, then JAC must compute
!! any relevant Jacobian elements (or approximations) used in
!! the preconditioners.  Optionally, JAC may also save these
!! elements for later reuse.  If JOK = 1, the integrator has
!! made a judgement (based on the convergence history and the
!! value of HL0) that JAC need not recompute Jacobian elements,
!! but instead use saved values, and the current value of HL0,
!! to reconstruct the preconditioner matrices, followed by
!! any required factorizations.  This may be cost-effective if
!! Jacobian elements are costly and storage is available.
!!
!! JAC may alter Y and V, but not YSV, REWT, FTY, or HL0.
!! JAC must be declared External in the calling program.
!!
!! Subroutine JAC may access user-defined quantities in
!! NEQ(2),... and/or in Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in JAC) and/or Y has length exceeding NEQ(1).
!! See the descriptions of NEQ and Y above.
!!
!! PSOL
!!
!! : the name of the user-supplied routine for the
!! solution of preconditioner linear systems.
!! It is to have the form
!!```fortran
!!         SUBROUTINE PSOL (NEQ, T, Y, FTY, WK,HL0, WP,IWP, B, LR,IER)
!!         DOUBLE PRECISION T, Y(*), FTY(*), WK(*), HL0, WP(*), B(*)
!!         INTEGER IWP(*)
!!```
!! This routine must solve a linear system with B as right-hand
!! side and one of the preconditioning matrices, P1, P2, or P,
!! as coefficient matrix, and return the solution vector in B.
!! LR is a flag concerning left vs right preconditioning, input
!! to PSOL.  PSOL is to use P1 if LR = 1 and P2 if LR = 2.
!! In the case of the PCG or PCGS method, LR will be 3, and PSOL
!! should solve the system P\*x = B with the preconditioner P.
!! In the case MITER = 9 (no Krylov iteration), LR will be 0,
!! and PSOL is to return in B the desired approximate solution
!! to A \* x = B, where A = identity - hl0 \* (df/dy).
!! PSOL can use data generated in the JAC routine and stored in
!! WP and IWP.
!!
!! The Y and FTY arrays contain the current values of y and
!! f(t,y), respectively.  The array WK is work space of length
!! NEQ for use by PSOL.
!!
!! The argument HL0 is the current value of the scalar appearing
!! in the linear system.  If the old value, as of the last
!! JAC call, is needed, it must have been saved by JAC in WP.
!!
!! On return, PSOL should set the error flag IER as follows:
!!```text
!!        IER = 0 if PSOL was successful,
!!        IER .gt. 0 on a recoverable error, meaning that the
!!               time step will be retried,
!!        IER .lt. 0 on an unrecoverable error, meaning that the
!!               solver is to stop immediately.
!!      PSOL may not alter Y, FTY, or HL0.
!!      PSOL must be declared External in the calling program.
!!           Subroutine PSOL may access user-defined quantities in
!!      NEQ(2),... and Y(NEQ(1)+1),... if NEQ is an array
!!      (dimensioned in PSOL) and/or Y has length exceeding NEQ(1).
!!      See the descriptions of NEQ and Y above.
!!```
!! MF
!!
!! : the method flag.  Used only for input.  The legal values of
!! MF are 10, 11, 12, 13, 14, 19, 20, 21, 22, 23, 24, and 29.
!! MF has decimal digits METH and MITER: MF = 10\*METH + MITER.
!! METH indicates the basic linear multistep method:
!!
!!  METH | description
!!  ---- | ----------------------------------------------------
!!     1 | means the implicit Adams method.
!!     2 | means the method based on Backward
!!
!! Differentiation Formulas (BDFs).
!!
!! MITER indicates the corrector iteration method:

!!  MITER | description
!!  ----- | ----------------------------------------------------
!!  0     | means functional iteration (no linear system
!!        | is involved).
!!  1     | means Newton iteration with Scaled Preconditioned
!!        | Incomplete Orthogonalization Method (SPIOM)
!!        | for the linear systems.
!!  2     | means Newton iteration with Scaled Preconditioned
!!        | Incomplete Generalized Minimal Residual method
!!        | (SPIGMR) for the linear systems.
!!  3     | means Newton iteration with Preconditioned
!!        | Conjugate Gradient method (PCG)
!!        | for the linear systems.
!!  4     | means Newton iteration with scaled preconditioned
!!        | Conjugate Gradient method (PCGS)
!!        | for the linear systems.
!!  9     | means Newton iteration with only the
!!        | user-supplied PSOL routine called (no Krylov
!!        | iteration) for the linear systems.
!!        | JPRE is ignored, and PSOL is called with LR = 0.
!!
!! See comments in the introduction about the choice of MITER.
!! If MITER .ge. 1, the user must supply routines JAC and PSOL
!! (the names are arbitrary) as described above.
!! For MITER = 0, a dummy argument can be used.
!!
!! G
!!
!! : the name of subroutine for constraint functions, whose
!! roots are desired during the integration.  It is to have
!! the form
!!```fortran
!!          SUBROUTINE G (NEQ, T, Y, NG, GOUT)
!!          DOUBLE PRECISION T, Y(*), GOUT(NG)
!!```
!! where NEQ, T, Y, and NG are input, and the array GOUT
!! is output.  NEQ, T, and Y have the same meaning as in
!! the F routine, and GOUT is an array of length NG.
!! For i = 1,...,NG, this routine is to load into GOUT(i)
!! the value at (t,y) of the i-th constraint function g(i).
!! DLSODKR will find roots of the g(i) of odd multiplicity
!! (i.e. sign changes) as they occur during the integration.
!! G must be declared External in the calling program.
!!
!! Caution: Because of numerical errors in the functions
!! g(i) due to roundoff and integration error, DLSODKR may
!! return false roots, or return the same root at two or more
!! nearly equal values of t.  If such false roots are
!! suspected, the user should consider smaller error tolerances
!! and/or higher precision in the evaluation of the g(i).
!!
!! If a root of some g(i) defines the end of the problem,
!! the input to DLSODKR should nevertheless allow integration
!! to a point slightly past that root, so that DLSODKR can
!! locate the root by interpolation.
!!
!! Subroutine G may access user-defined quantities in
!! NEQ(2),... and Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in G) and/or Y has length exceeding NEQ(1).
!! See the descriptions of NEQ and Y above.
!!
!! NG
!!
!! : number of constraint functions g(i).  If there are none,
!! set NG = 0, and pass a dummy name for G.
!!
!! JROOT
!!
!! : integer array of length NG.  Used only for output.
!! On a return with ISTATE = 3 (one or more roots found),
!! JROOT(i) = 1 if g(i) has a root at t, or JROOT(i) = 0 if not.
!!-----------------------------------------------------------------------
!! Optional Inputs.
!!
!! The following is a list of the optional inputs provided for in the
!! call sequence.  (See also Part 2.)  For each such input variable,
!! this table lists its name as used in this documentation, its
!! location in the call sequence, its meaning, and the default value.
!! The use of any of these inputs requires IOPT = 1, and in that
!! case all of these inputs are examined.  A value of zero for any
!! of these optional inputs will cause the default value to be used.
!! Thus to use a subset of the optional inputs, simply preload
!! locations 5 to 10 in RWORK and IWORK to 0.0 and 0 respectively, and
!! then set those of interest to nonzero values.
!!
!! Name  | Location |     Meaning and Default Value
!!       |          |
!! H0    | RWORK(5) | the step size to be attempted on the first step.
!!       |          | The default value is determined by the solver.
!!       |          |
!! HMAX  | RWORK(6) | the maximum absolute step size allowed.
!!       |          | The default value is infinite.
!!       |          |
!! HMIN  | RWORK(7) | the minimum absolute step size allowed.
!!       |          | The default value is 0.  (This lower bound is not
!!       |          | enforced on the final step before reaching TCRIT
!!       |          | when ITASK = 4 or 5.)
!!       |          |
!! DELT  | RWORK(8) | convergence test constant in Krylov iteration
!!       |          | algorithm.  The default is .05.
!!       |          |
!! MAXORD| IWORK(5) | the maximum order to be allowed.  The default
!!       |          | value is 12 if METH = 1, and 5 if METH = 2.
!!       |          | If MAXORD exceeds the default value, it will
!!       |          | be reduced to the default value.
!!       |          | If MAXORD is changed during the problem, it may
!!       |          | cause the current order to be reduced.
!!       |          |
!! MXSTEP| IWORK(6) | maximum number of (internally defined) steps
!!       |          | allowed during one call to the solver.
!!       |          | The default value is 500.
!!       |          |
!! MXHNIL| IWORK(7) | maximum number of messages printed (per problem)
!!       |          | warning that T + H = T on a step (H = step size).
!!       |          | This must be positive to result in a non-default
!!       |          | value.  The default value is 10.
!!       |          |
!! MAXL  | IWORK(8) | maximum number of iterations in the SPIOM, SPIGMR,
!!       |          | PCG, or PCGS algorithm (.le. NEQ).
!!       |          | The default is MAXL = MIN(5,NEQ).
!!       |          |
!! KMP   | IWORK(9) | number of vectors on which orthogonalization
!!       |          | is done in SPIOM or SPIGMR algorithm (.le. MAXL).
!!       |          | The default is KMP = MAXL.
!!       |          |
!!       |          | Note:  When KMP .lt. MAXL and MF = 22, the length
!!       |          | of RWORK must be defined accordingly.  See
!!       |          | the definition of RWORK above.
!!       |          |
!!
!!-----------------------------------------------------------------------
!! Optional Outputs.
!!
!! As optional additional output from DLSODKR, the variables listed
!! below are quantities related to the performance of DLSODKR
!! which are available to the user.  These are communicated by way of
!! the work arrays, but also have internal mnemonic names as shown.
!!
!! Except where stated otherwise, all of these outputs are defined
!! on any successful return from DLSODKR, and on any return with
!! ISTATE = -1, -2, -4, -5, -6, or -7.  On an illegal input return
!! (ISTATE = -3), they will be unchanged from their existing values
!! (if any), except possibly for TOLSF, LENRW, and LENIW.
!!
!! On any error return, outputs relevant to the error will be defined,
!! as noted below.
!!
!!  Name  |  Location |     Meaning
!!  ----- | --------- | ---------------------------------------------------
!!  HU    |  RWORK(11)| the step size in t last used (successfully).
!!        |           |
!!  HCUR  |  RWORK(12)| the step size to be attempted on the next step.
!!        |           |
!!  TCUR  |  RWORK(13)| the current value of the independent variable
!!        |           | which the solver has actually reached, i.e. the
!!        |           | current internal mesh point in t.  On output, TCUR
!!        |           | will always be at least as far as the argument
!!        |           | T, but may be farther (if interpolation was done).
!!        |           |
!!  TOLSF |  RWORK(14)| a tolerance scale factor, greater than 1.0,
!!        |           | computed when a request for too much accuracy was
!!        |           | detected (ISTATE = -3 if detected at the start of
!!        |           | the problem, ISTATE = -2 otherwise).  If ITOL is
!!        |           | left unaltered but RTOL and ATOL are uniformly
!!        |           | scaled up by a factor of TOLSF for the next call,
!!        |           | then the solver is deemed likely to succeed.
!!        |           | (The user may also ignore TOLSF and alter the
!!        |           | tolerance parameters in any other way appropriate.)
!!        |           |
!!  NGE   |  IWORK(10)| the number of g evaluations for the problem so far.
!!        |           |
!!  NST   |  IWORK(11)| the number of steps taken for the problem so far.
!!        |           |
!!  NFE   |  IWORK(12)| the number of f evaluations for the problem so far.
!!        |           |
!!  NPE   |  IWORK(13)| the number of calls to JAC so far (for evaluation
!!        |           | of preconditioners).
!!        |           |
!!  NQU   |  IWORK(14)| the method order last used (successfully).
!!        |           |
!!  NQCUR |  IWORK(15)| the order to be attempted on the next step.
!!        |           |
!!  IMXER |  IWORK(16)| the index of the component of largest magnitude in
!!        |           | the weighted local error vector ( E(i)/EWT(i) ),
!!        |           | on an error return with ISTATE = -4 or -5.
!!        |           |
!!  LENRW |  IWORK(17)| the length of RWORK actually required.
!!        |           | This is defined on normal returns and on an illegal
!!        |           | input return for insufficient storage.
!!        |           |
!!  LENIW |  IWORK(18)| the length of IWORK actually required.
!!        |           | This is defined on normal returns and on an illegal
!!        |           | input return for insufficient storage.
!!        |           |
!!  NNI   |  IWORK(19)| number of nonlinear iterations so far (each of
!!        |           | which calls an iterative linear solver).
!!        |           |
!!  NLI   |  IWORK(20)| number of linear iterations so far.
!!        |           | Note: A measure of the success of algorithm is
!!        |           | the average number of linear iterations per
!!        |           | nonlinear iteration, given by NLI/NNI.
!!        |           | If this is close to MAXL, MAXL may be too small.
!!        |           |
!!  NPS   |  IWORK(21)| number of preconditioning solve operations
!!        |           | (PSOL calls) so far.
!!        |           |
!!  NCFN  |  IWORK(22)| number of convergence failures of the nonlinear
!!        |           | (Newton) iteration so far.
!!        |           | Note: A measure of success is the overall
!!        |           | rate of nonlinear convergence failures, NCFN/NST.
!!        |           |
!!  NCFL  |  IWORK(23)| number of convergence failures of the linear
!!        |           | iteration so far.
!!        |           | Note: A measure of success is the overall
!!        |           | rate of linear convergence failures, NCFL/NNI.
!!        |           |
!!  NSFI  |  IWORK(24)| number of functional iteration steps so far.
!!        |           | Note: A measure of the extent to which the
!!        |           | problem is nonstiff is the ratio NSFI/NST.
!!        |           |
!!  NJEV  |  IWORK(25)| number of JAC calls with JOK = -1 so far
!!        |           | (number of evaluations of Jacobian data).
!!        |           |
!!
!! The following two arrays are segments of the RWORK array which
!! may also be of interest to the user as optional outputs.
!! For each array, the table below gives its internal name,
!! its base address in RWORK, and its description.
!!
!!  Name  | Base Address  |   Description
!!  ----- | ------------- | -----------------------------------------------
!!  YH    | 21 + 3\*NG    | the Nordsieck history array, of size NYH by
!!        |               | (NQCUR + 1), where NYH is the initial value
!!        |               | of NEQ.  For j = 0,1,...,NQCUR, column j+1
!!        |               | of YH contains HCUR\*\*j/factorial(j) times
!!        |               | the j-th derivative of the interpolating
!!        |               | polynomial currently representing the solution,
!!        |               | evaluated at t = TCUR.
!!        |               |
!!  ACOR  |  LENRW-NEQ+1  | array of size NEQ used for the accumulated
!!        |               | corrections on each step, scaled on output
!!        |               | to represent the estimated local error in y
!!        |               | on the last step.  This is the vector E in
!!        |               | the description of the error control.  It is
!!        |               | defined only on a successful return from
!!        |               | DLSODKR.
!!
!!-----------------------------------------------------------------------
!!#### Part 2.  Other Routines Callable.
!!
!! The following are optional calls which the user may make to
!! gain additional capabilities in conjunction with DLSODKR.
!! (The routines XSETUN and XSETF are designed to conform to the
!! SLATEC error handling package.)
!!
!!  Form of Call              |      Function
!!  ------------------------- | ------------------------------------------
!!  CALL XSETUN(LUN)          | Set the logical unit number, LUN, for
!!                            | output of messages from DLSODKR, if
!!                            | the default is not desired.
!!                            | The default value of LUN is 6.
!!                            |
!!  CALL XSETF(MFLAG)         | Set a flag to control the printing of
!!                            | messages by DLSODKR.
!!                            | MFLAG = 0 means do not print. (Danger:
!!                            | This risks losing valuable information.)
!!                            | MFLAG = 1 means print (the default).
!!                            |
!!                            | Either of the above calls may be made at
!!                            | any time and will take effect immediately.
!!                            |
!!  CALL DSRCKR(RSAV,ISAV,JOB)| saves and restores the contents of
!!                            | the internal Common blocks used by
!!                            | DLSODKR (see Part 3 below).
!!                            | RSAV must be a real array of length 228
!!                            | or more, and ISAV must be an integer
!!                            | array of length 63 or more.
!!                            |     JOB=1 means save Common into RSAV/ISAV.
!!                            |     JOB=2 means restore Common from RSAV/ISAV.
!!                            |
!!                            | DSRCKR is useful if one is
!!                            | interrupting a run and restarting
!!                            | later, or alternating between two or
!!                            | more problems solved with DLSODKR.
!!                            |
!!  CALL DINTDY(,,,,,)        | Provide derivatives of y, of various
!!       (see below)          | orders, at a specified point t, if
!!                            | desired.  It may be called only after
!!                            | a successful return from DLSODKR.
!!
!! The detailed instructions for using DINTDY are as follows.
!! The form of the call is:
!!```fortran
!!   LYH = 21 + 3*NG
!!   CALL DINTDY (T, K, RWORK(LYH), NYH, DKY, IFLAG)
!!```
!! The input parameters are:
!!
!! T
!!
!! : value of independent variable where answers are desired
!! (normally the same as the T last returned by DLSODKR).
!! For valid results, T must lie between TCUR - HU and TCUR.
!! (See optional outputs for TCUR and HU.)
!! K
!!
!! : integer order of the derivative desired.  K must satisfy
!! 0 .le. K .le. NQCUR, where NQCUR is the current order
!! (see optional outputs).  The capability corresponding
!! to K = 0, i.e. computing y(T), is already provided
!! by DLSODKR directly.  Since NQCUR .ge. 1, the first
!! derivative dy/dt is always available with DINTDY.
!! LYH
!!
!! : 21 + 3\*NG = base address in RWORK of the history array YH.
!! NYH
!!
!! : column length of YH, equal to the initial value of NEQ.
!!
!! The output parameters are:
!!
!! DKY
!!
!! : a real array of length NEQ containing the computed value
!!             of the K-th derivative of y(t).
!! IFLAG
!!
!! : integer flag, returned as 0 if K and T were legal,
!! -1 if K was illegal, and -2 if T was illegal.
!! On an error return, a message is also written.
!!-----------------------------------------------------------------------
!!#### Part 3.  Common Blocks.
!!
!! If DLSODKR is to be used in an overlay situation, the user
!! must declare, in the primary overlay, the variables in:
!!```text
!!   (1) the call sequence to DLSODKR, and
!!   (2) the four internal Common blocks
!!         /DLS001/  of length  255  (218 double precision words
!!                      followed by 37 integer words),
!!         /DLS002/  of length   5  (1 double precision word
!!                      followed by  4 integer words),
!!         /DLPK01/  of length  17  (4 double precision words
!!                      followed by 13 integer words),
!!         /DLSR01/  of length  14     (5 double precision words
!!                      followed by  9 integer words).
!!```
!!
!! If DLSODKR is used on a system in which the contents of internal
!! Common blocks are not preserved between calls, the user should
!! declare the above Common blocks in the calling program to insure
!! that their contents are preserved.
!!
!! If the solution of a given problem by DLSODKR is to be interrupted
!! and then later continued, such as when restarting an interrupted run
!! or alternating between two or more problems, the user should save,
!! following the return from the last DLSODKR call prior to the
!! interruption, the contents of the call sequence variables and the
!! internal Common blocks, and later restore these values before the
!! next DLSODKR call for that problem.  To save and restore the Common
!! blocks, use Subroutine DSRCKR (see Part 2 above).
!!
!!-----------------------------------------------------------------------
!!#### Part 4.  Optionally Replaceable Solver Routines.
!!
!! Below are descriptions of two routines in the DLSODKR package which
!! relate to the measurement of errors.  Either routine can be
!! replaced by a user-supplied version, if desired.  However, since such
!! a replacement may have a major impact on performance, it should be
!! done only when absolutely necessary, and only with great caution.
!! (Note: The means by which the package version of a routine is
!! superseded by the user's version may be system-dependent.)
!!
!! (a) DEWSET()
!!
!! The following subroutine is called just before each internal
!! integration step, and sets the array of error weights, EWT, as
!! described under ITOL/RTOL/ATOL above:
!!```fortran
!!     SUBROUTINE DEWSET (NEQ, ITOL, RTOL, ATOL, YCUR, EWT)
!!```
!! where NEQ, ITOL, RTOL, and ATOL are as in the DLSODKR call sequence,
!! YCUR contains the current dependent variable vector, and
!! EWT is the array of weights set by DEWSET.
!!
!! If the user supplies this subroutine, it must return in EWT(i)
!! (i = 1,...,NEQ) a positive quantity suitable for comparing errors
!! in y(i) to.  The EWT array returned by DEWSET is passed to the DVNORM
!! routine (see below), and also used by DLSODKR in the computation
!! of the optional output IMXER, the diagonal Jacobian approximation,
!! and the increments for difference quotient Jacobians.
!!
!! In the user-supplied version of DEWSET, it may be desirable to use
!! the current values of derivatives of y.  Derivatives up to order NQ
!! are available from the history array YH, described above under
!! optional outputs.  In DEWSET, YH is identical to the YCUR array,
!! extended to NQ + 1 columns with a column length of NYH and scale
!! factors of H\*\*j/factorial(j).  On the first call for the problem,
!! given by NST = 0, NQ is 1 and H is temporarily set to 1.0.
!! NYH is the initial value of NEQ.  The quantities NQ, H, and NST
!! can be obtained by including in DEWSET the statements:
!!```fortran
!!     DOUBLE PRECISION RLS
!!     COMMON /DLS001/ RLS(218),ILS(37)
!!     NQ = ILS(33)
!!     NST = ILS(34)
!!     H = RLS(212)
!!```
!! Thus, for example, the current value of dy/dt can be obtained as
!! YCUR(NYH+i)/H  (i=1,...,NEQ)  (and the division by H is
!! unnecessary when NST = 0).
!!
!! (b) DVNORM()
!! The following is a real function routine which computes the weighted
!! root-mean-square norm of a vector v:
!!```text
!!     D = DVNORM (N, V, W)
!! where:
!!   N = the length of the vector,
!!   V = real array of length N containing the vector,
!!   W = real array of length N containing weights,
!!   D = SQRT( (1/N) * sum(V(i)*W(i))**2 ).
!!```
!! DVNORM is called with N = NEQ and with W(i) = 1.0/EWT(i), where
!! EWT is as set by Subroutine DEWSET.
!!
!! If the user supplies this function, it should return a non-negative
!! value of DVNORM suitable for use in the error control in DLSODKR.
!! None of the arguments should be altered by DVNORM.
!! For example, a user-supplied DVNORM routine might:
!!
!!   - substitute a max-norm of (V(i)\*W(i)) for the RMS-norm, or
!!   - ignore some components of V in the norm, with the effect of
!!     suppressing the error control on those components of y.
!!
!!-----------------------------------------------------------------------
!!### Pedigree:
!!
!!   This is the 18 November 2003 version of
!!   DLSODKR is derived from the Livermore Solver for Ordinary
!!   Differential Equations package ODEPACK,
!!
!!-----------------------------------------------------------------------
!! References:
!! 1.  Peter N. Brown and Alan C. Hindmarsh, Reduced Storage Matrix
!!     Methods in Stiff ODE Systems, J. Appl. Math. & Comp., 31 (1989),
!!     pp. 40-91; also  L.L.N.L. Report UCRL-95088, Rev. 1, June 1987.
!! 2.  Alan C. Hindmarsh,  ODEPACK, A Systematized Collection of ODE
!!     Solvers, in Scientific Computing, R. S. Stepleman et al. (Eds.),
!!     North-Holland, Amsterdam, 1983, pp. 55-64.
!!-----------------------------------------------------------------------
!! Authors:       Alan C. Hindmarsh and Peter N. Brown
!!                Center for Applied Scientific Computing, L-561
!!                Lawrence Livermore National Laboratory
!!                Livermore, CA 94551
!!-----------------------------------------------------------------------
!
! ### REVISION HISTORY  (YYYYMMDD)
!  19900117  DATE WRITTEN
!  19900503  Added iteration switching (functional/Newton).
!  19900802  Added flag for Jacobian-saving in user preconditioner.
!  19900910  Added new initial stepsize routine LHIN.
!  19901019  Corrected LHIN - y array restored.
!  19910909  Changed names STOPK to STOKA, PKSET to SETPK;
!            removed unused variables in driver declarations;
!            minor corrections to main prologue.
!  20010425  Major update: convert source lines to upper case;
!            added *DECK lines; changed from 1 to * in dummy dimensions;
!            changed names R1MACH/D1MACH to RUMACH/DUMACH;
!            renamed routines for uniqueness across single/double prec.;
!            converted intrinsic names to generic form;
!            removed ILLIN and NTREP (data loaded) from Common;
!            removed all 'own' variables from Common;
!            changed error messages to quoted strings;
!            replaced XERRWV/XERRWD with 1993 revised version;
!            converted prologues, comments, error messages to mixed case;
!            numerous corrections to prologues and internal comments.
!  20010507  Converted single precision source to double precision.
!  20020502  Corrected declarations in descriptions of user routines.
!  20030603  Corrected duplicate type declaration for DUMACH.
!  20031105  Restored 'own' variables to Common blocks, to enable
!            interrupt/restart feature.
!  20031112  Added SAVE statements for data-loaded constants.
!  20031117  Changed internal name NPE to NJE.
!
! -----------------------------------------------------------------------
!  Other routines in the DLSODKR package.
!
!  In addition to Subroutine DLSODKR, the DLSODKR package includes the
!  following subroutines and function routines:
!   DLHIN    calculates a step size to be attempted initially.
!   DRCHEK   does preliminary checking for roots, and serves as an
!            interface between Subroutine DLSODKR and Subroutine DROOTS.
!   DROOTS   finds the leftmost root of a set of functions.
!   DINTDY   computes an interpolated value of the y vector at t = TOUT.
!   DEWSET   sets the error weight vector EWT before each step.
!   DVNORM   computes the weighted RMS-norm of a vector.
!   DSTOKA   is the core integrator, which does one step of the
!            integration and the associated error control.
!   DCFODE   sets all method coefficients and test constants.
!   DSETPK   interfaces between DSTOKA and the JAC routine.
!   DSOLPK   manages solution of linear system in Newton iteration.
!   DSPIOM   performs the SPIOM algorithm.
!   DATV     computes a scaled, preconditioned product (I-hl0*J)*v.
!   DORTHOG  orthogonalizes a vector against previous basis vectors.
!   DHEFA    generates an LU factorization of a Hessenberg matrix.
!   DHESL    solves a Hessenberg square linear system.
!   DSPIGMR  performs the SPIGMR algorithm.
!   DHEQR    generates a QR factorization of a Hessenberg matrix.
!   DHELS    finds the least squares solution of a Hessenberg system.
!   DPCG     performs preconditioned conjugate gradient algorithm (PCG).
!   DPCGS    performs the PCGS algorithm.
!   DATP     computes the product A*p, where A = I - hl0*df/dy.
!   DUSOL    interfaces to the user's PSOL routine (MITER = 9).
!   DSRCKR   is a user-callable routine to save and restore
!            the contents of the internal Common blocks.
!   DAXPY, DCOPY, DDOT, DNRM2, and DSCAL   are basic linear
!            algebra modules (from the BLAS collection).
!   XERRWD, XSETUN, XSETF, and IXSAV handle the printing of all
!            error messages and warnings.  XERRWD is machine-dependent.
!  Note:  DVNORM, DDOT, DNRM2, and IXSAV are function
!  routines.  All the others are subroutines.
!
!------------------------------------------------------------------------
recursive subroutine dlsodkr(me,Neq,Y,T,Tout,Itol,Rtol,Atol,Itask,Istate,Iopt,Rwork,Lrw,Iwork,Liw,Mf,Ng,Jroot)

    class(odepack_class), intent(inout) :: me   !! the solver state
    logical :: first_step   !! the first step of the problem (ISTATE = 1)
    real(wp), dimension(*) :: Y
    real(wp), dimension(*), intent(in) :: Atol
    real(wp), dimension(*), intent(in) :: Rtol
    real(wp) :: atoli, avdim, big, ewti, h0, hmax, hmx, rcfl, rcfn, rh, rtoli, size, tcrit, tnext, tolsf, tp
    integer :: i, i1, i2, ier, iflag, imxer, irfp, irt, kgo, leniw, leniwk, lenrw, lenwk, lenwm, lenyh, lf0, liwp,     &
             & lwp, lyhnew, ncfl0, ncfn0, niter, nli0, nni0, nnid, nstd, nwarn
    logical :: ihit, lavd, lcfl, lcfn, lwarn
    integer, intent(in) :: Iopt
    integer, intent(inout) :: Istate
    integer, intent(in) :: Itask
    integer, intent(in) :: Itol
    integer, intent(in) :: Liw
    integer, intent(in) :: Lrw
    integer, intent(in) :: Mf
    integer, intent(in) :: Ng
    integer, intent(inout), dimension(Liw) :: Iwork
    integer, dimension(*) :: Neq
    integer, intent(inout) :: Jroot(*)
    integer, parameter :: mord(2) = [12, 5]   !! default maximum orders (Adams, BDF)
    character(60) :: msg
    integer, parameter :: mxhnl0 = 10, mxstp0 = 500   !! default MXHNIL, MXSTEP
    real(wp), intent(inout), dimension(Lrw) :: Rwork
    real(wp), intent(inout) :: T
    real(wp), intent(in) :: Tout
    !
    ! -----------------------------------------------------------------------
    !  The following four internal Common blocks contain
    !  (a) variables which are local to any subroutine but whose values must
    !      be preserved between calls to the routine ("own" variables), and
    !  (b) variables which are communicated between subroutines.
    !  The block DLS001 is declared in subroutines DLSODKR, DINTDY,
    !  DSTOKA, DSOLPK, and DATV.
    !  The block DLS002 is declared in subroutines DLSODKR and DSTOKA.
    !  The block DLSR01 is declared in subroutines DLSODKR, DRCHEK, DROOTS.
    !  The block DLPK01 is declared in subroutines DLSODKR, DSTOKA, DSETPK,
    !  and DSOLPK.
    !  Groups of variables are replaced by dummy arrays in the Common
    !  declarations in routines where those variables are not used.
    ! -----------------------------------------------------------------------
    !
    ihit = .false.
    ! -----------------------------------------------------------------------
    !  Block A.
    !  This code block is executed on every call.
    !  It tests ISTATE and ITASK for legality and branches appropriately.
    !  If ISTATE .gt. 1 but the flag INIT shows that initialization has
    !  not yet been done, an error return occurs.
    !  If ISTATE = 1 and TOUT = T, return immediately.
    ! -----------------------------------------------------------------------
    if (ng.ne.0) jroot(:ng) = 0

    first_step = .false.
    if ( Istate<1 .or. Istate>3 ) then
        ! -----------------------------------------------------------------------
        !  Block I.
        !  The following block handles all error returns due to illegal input
        !  (ISTATE = -3), as detected before calling the core integrator.
        !  First the error message routine is called.  If the illegal input
        !  is a negative ISTATE, the run is aborted (apparent infinite loop).
        ! -----------------------------------------------------------------------
        msg = 'DLSODKR-  ISTATE(=I1) illegal.'
        call me%xerrwd(msg,30,1,0,1,Istate,0,0,0.0_wp,0.0_wp)
        if ( Istate>=0 ) then
            call illegal_input()
            return
        endif
        !
        msg = 'DLSODKR-  Run aborted.. apparent infinite loop.   '
        call me%xerrwd(msg,50,303,2,0,0,0,0,0.0_wp,0.0_wp)
        return
    else
        if ( Itask<1 .or. Itask>5 ) then
            msg = 'DLSODKR-  ITASK (=I1) illegal.'
            call me%xerrwd(msg,30,2,0,1,Itask,0,0,0.0_wp,0.0_wp)
            call illegal_input()
            return
        else
            me%dlsr%itaskc = Itask
            if ( Istate==1 ) then
                me%dls1%init = 0
                if ( Tout==T ) return
            elseif ( me%dls1%init==0 ) then
                msg = 'DLSODKR- ISTATE.gt.1 but DLSODKR not initialized. '
                call me%xerrwd(msg,50,3,0,0,0,0,0,0.0_wp,0.0_wp)
                call illegal_input()
                return
            endif
            if ( Istate/=2 ) then   ! (ISTATE = 2: skip to the stop conditions, Block D)
                ! -----------------------------------------------------------------------
                !  Block B.
                !  The next code block is executed for the initial call (ISTATE = 1),
                !  or for a continuation call with parameter changes (ISTATE = 3).
                !  It contains checking of all inputs and various initializations.
                !
                !  First check legality of the non-optional inputs NEQ, ITOL, IOPT, MF,
                !  and NG.
                ! -----------------------------------------------------------------------
                if ( Neq(1)<=0 ) then
                    msg = 'DLSODKR-  NEQ (=I1) .lt. 1    '
                    call me%xerrwd(msg,30,4,0,1,Neq(1),0,0,0.0_wp,0.0_wp)
                    call illegal_input()
                    return
                else
                    if ( Istate/=1 ) then
                        if ( Neq(1)>me%dls1%n ) then
                            msg = 'DLSODKR-  ISTATE = 3 and NEQ increased (I1 to I2).'
                            call me%xerrwd(msg,50,5,0,2,me%dls1%n,Neq(1),0,0.0_wp,0.0_wp)
                            call illegal_input()
                            return
                        endif
                    endif
                    me%dls1%n = Neq(1)
                    if ( Itol<1 .or. Itol>4 ) then
                        msg = 'DLSODKR-  ITOL (=I1) illegal. '
                        call me%xerrwd(msg,30,6,0,1,Itol,0,0,0.0_wp,0.0_wp)
                        call illegal_input()
                        return
                    elseif ( Iopt<0 .or. Iopt>1 ) then
                        msg = 'DLSODKR-  IOPT (=I1) illegal. '
                        call me%xerrwd(msg,30,7,0,1,Iopt,0,0,0.0_wp,0.0_wp)
                        call illegal_input()
                        return
                    else
                        me%dls1%meth = Mf/10
                        me%dls1%miter = Mf - 10*me%dls1%meth
                        if ( me%dls1%meth<1 .or. me%dls1%meth>2 ) then
                            call mf_illegal()
                            return
                        endif
                        if ( me%dls1%miter<0 ) then
                            call mf_illegal()
                            return
                        endif
                        if ( me%dls1%miter>4 .and. me%dls1%miter<9 ) then
                            call mf_illegal()
                            return
                        endif
                        if ( me%dls1%miter>=1 ) me%dlpk%jpre = Iwork(3)
                        me%dlpk%jacflg = 0
                        if ( me%dls1%miter>=1 ) me%dlpk%jacflg = Iwork(4)
                        if ( Ng<0 ) then
                            msg = 'DLSODKR-  NG (=I1) .lt. 0     '
                            call me%xerrwd(msg,30,30,0,1,Ng,0,0,0.0_wp,0.0_wp)
                            call illegal_input()
                            return
                        else
                            if ( Istate/=1 ) then
                                if ( me%dlsr%irfnd==0 .and. Ng/=me%dlsr%ngc ) then
                                    msg = 'DLSODKR-  NG changed (from I1 to I2) illegally,   '
                                    call me%xerrwd(msg,50,31,0,0,0,0,0,0.0_wp,0.0_wp)
                                    msg = '      i.e. not immediately after a root was found.'
                                    call me%xerrwd(msg,50,31,0,2,me%dlsr%ngc,Ng,0,0.0_wp,0.0_wp)
                                    call illegal_input()
                                    return
                                endif
                            endif
                            me%dlsr%ngc = Ng
                            !  Next process and check the optional inputs. --------------------------
                            if ( Iopt==1 ) then
                                me%dls1%maxord = Iwork(5)
                                if ( me%dls1%maxord<0 ) then
                                    msg = 'DLSODKR-  MAXORD (=I1) .lt. 0 '
                                    call me%xerrwd(msg,30,11,0,1,me%dls1%maxord,0,0,0.0_wp,0.0_wp)
                                    call illegal_input()
                                    return
                                else
                                    if ( me%dls1%maxord==0 ) me%dls1%maxord = 100
                                    me%dls1%maxord = min(me%dls1%maxord,mord(me%dls1%meth))
                                    me%dls1%mxstep = Iwork(6)
                                    if ( me%dls1%mxstep<0 ) then
                                        msg = 'DLSODKR-  MXSTEP (=I1) .lt. 0 '
                                        call me%xerrwd(msg,30,12,0,1,me%dls1%mxstep,0,0,0.0_wp,0.0_wp)
                                        call illegal_input()
                                        return
                                    else
                                        if ( me%dls1%mxstep==0 ) me%dls1%mxstep = mxstp0
                                        me%dls1%mxhnil = Iwork(7)
                                        if ( me%dls1%mxhnil<0 ) then
                                            msg = 'DLSODKR-  MXHNIL (=I1) .lt. 0 '
                                            call me%xerrwd(msg,30,13,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                                            call illegal_input()
                                            return
                                        else
                                            if ( me%dls1%mxhnil==0 ) me%dls1%mxhnil = mxhnl0
                                            if ( Istate==1 ) then
                                                h0 = Rwork(5)
                                                if ( (Tout-T)*h0<0.0_wp ) then
                                                    msg = 'DLSODKR-  TOUT (=R1) behind T (=R2)     '
                                                    call me%xerrwd(msg,40,14,0,0,0,0,2,Tout,T)
                                                    msg = '      Integration direction is given by H0 (=R1)  '
                                                    call me%xerrwd(msg,50,14,0,0,0,0,1,h0,0.0_wp)
                                                    call illegal_input()
                                                    return
                                                endif
                                            endif
                                            hmax = Rwork(6)
                                            if ( hmax<0.0_wp ) then
                                                msg = 'DLSODKR-  HMAX (=R1) .lt. 0.0 '
                                                call me%xerrwd(msg,30,15,0,0,0,0,1,hmax,0.0_wp)
                                                call illegal_input()
                                                return
                                            else
                                                me%dls1%hmxi = 0.0_wp
                                                if ( hmax>0.0_wp ) me%dls1%hmxi = 1.0_wp/hmax
                                                me%dls1%hmin = Rwork(7)
                                                if ( me%dls1%hmin<0.0_wp ) then
                                                    msg = 'DLSODKR-  HMIN (=R1) .lt. 0.0 '
                                                    call me%xerrwd(msg,30,16,0,0,0,0,1,me%dls1%hmin,0.0_wp)
                                                    call illegal_input()
                                                    return
                                                else
                                                    me%dlpk%maxl = Iwork(8)
                                                    if ( me%dlpk%maxl==0 ) me%dlpk%maxl = 5
                                                    me%dlpk%maxl = min(me%dlpk%maxl,me%dls1%n)
                                                    me%dlpk%kmp = Iwork(9)
                                                    if ( me%dlpk%kmp==0 .or. me%dlpk%kmp>me%dlpk%maxl ) me%dlpk%kmp = me%dlpk%maxl
                                                    me%dlpk%delt = Rwork(8)
                                                    if ( me%dlpk%delt==0.0_wp ) me%dlpk%delt = 0.05_wp
                                                endif
                                            endif
                                        endif
                                    endif
                                endif
                            else
                                me%dls1%maxord = mord(me%dls1%meth)
                                me%dls1%mxstep = mxstp0
                                me%dls1%mxhnil = mxhnl0
                                if ( Istate==1 ) h0 = 0.0_wp
                                me%dls1%hmxi = 0.0_wp
                                me%dls1%hmin = 0.0_wp
                                me%dlpk%maxl = min(5,me%dls1%n)
                                me%dlpk%kmp = me%dlpk%maxl
                                me%dlpk%delt = 0.05_wp
                            endif
                            ! -----------------------------------------------------------------------
                            !  Set work array pointers and check lengths LRW and LIW.
                            !  Pointers to segments of RWORK and IWORK are named by prefixing L to
                            !  the name of the segment.  E.g., the segment YH starts at RWORK(LYH).
                            !  RWORK segments (in order) are denoted  G0, G1, GX, YH, WM,
                            !  EWT, SAVF, SAVX, ACOR.
                            ! -----------------------------------------------------------------------
                            if ( Istate==1 ) me%dls1%nyh = me%dls1%n
                            me%dlsr%lg0 = 21
                            me%dlsr%lg1 = me%dlsr%lg0 + Ng
                            me%dlsr%lgx = me%dlsr%lg1 + Ng
                            lyhnew = me%dlsr%lgx + Ng
                            if ( Istate==1 ) me%dls1%lyh = lyhnew
                            if ( lyhnew/=me%dls1%lyh ) then
                                !  If ISTATE = 3 and NG was changed, shift YH to its new location. ------
                                lenyh = me%dls1%l*me%dls1%nyh
                                if ( Lrw>=lyhnew-1+lenyh ) then
                                    i1 = 1
                                    if ( lyhnew>me%dls1%lyh ) i1 = -1
                                    !X!call dcopy(lenyh,Rwork(dls1%lyh),i1,Rwork(lyhnew),i1)
                                    Rwork(lyhnew:lyhnew+lenyh-1:i1) = Rwork(me%dls1%lyh:me%dls1%lyh+lenyh-1:i1) !X!
                                    me%dls1%lyh = lyhnew
                                endif
                            endif
                            me%dls1%lwm = me%dls1%lyh + (me%dls1%maxord+1)*me%dls1%nyh
                            if ( me%dls1%miter==0 ) lenwk = 0
                            if ( me%dls1%miter==1 ) lenwk = me%dls1%n*(me%dlpk%maxl+2) + me%dlpk%maxl*me%dlpk%maxl
                            if ( me%dls1%miter==2 ) lenwk = me%dls1%n*(me%dlpk%maxl+2+min(1, &
                                                                                          me%dlpk%maxl-me%dlpk%kmp)) + &
                                                            (me%dlpk%maxl+3)*me%dlpk%maxl + 1
                            if ( me%dls1%miter==3 .or. me%dls1%miter==4 ) lenwk = 5*me%dls1%n
                            if ( me%dls1%miter==9 ) lenwk = 2*me%dls1%n
                            lwp = 0
                            if ( me%dls1%miter>=1 ) lwp = Iwork(1)
                            lenwm = lenwk + lwp
                            me%dlpk%locwp = lenwk + 1
                            me%dls1%lewt = me%dls1%lwm + lenwm
                            me%dls1%lsavf = me%dls1%lewt + me%dls1%n
                            me%dlpk%lsavx = me%dls1%lsavf + me%dls1%n
                            me%dls1%lacor = me%dlpk%lsavx + me%dls1%n
                            if ( me%dls1%miter==0 ) me%dls1%lacor = me%dls1%lsavf + me%dls1%n
                            lenrw = me%dls1%lacor + me%dls1%n - 1
                            Iwork(17) = lenrw
                            me%dls1%liwm = 31
                            leniwk = 0
                            if ( me%dls1%miter==1 ) leniwk = me%dlpk%maxl
                            liwp = 0
                            if ( me%dls1%miter>=1 ) liwp = Iwork(2)
                            leniw = 30 + leniwk + liwp
                            me%dlpk%lociwp = leniwk + 1
                            Iwork(18) = leniw
                            if ( lenrw>Lrw ) then
                                msg = 'DLSODKR-  RWORK length needed, LENRW(=I1), exceeds LRW(=I2) '
                                call me%xerrwd(msg,60,17,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
                                call illegal_input()
                                return
                            elseif ( leniw>Liw ) then
                                msg = 'DLSODKR-  IWORK length needed, LENIW(=I1), exceeds LIW(=I2) '
                                call me%xerrwd(msg,60,18,0,2,leniw,Liw,0,0.0_wp,0.0_wp)
                                call illegal_input()
                                return
                            else
                                !  Check RTOL and ATOL for legality. ------------------------------------
                                rtoli = Rtol(1)
                                atoli = Atol(1)
                                do i = 1, me%dls1%n
                                    if ( Itol>=3 ) rtoli = Rtol(i)
                                    if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
                                    if ( rtoli<0.0_wp ) then
                                        msg = 'DLSODKR-  RTOL(I1) is R1 .lt. 0.0       '
                                        call me%xerrwd(msg,40,19,0,1,i,0,1,rtoli,0.0_wp)
                                        call illegal_input()
                                        return
                                    elseif ( atoli<0.0_wp ) then
                                        msg = 'DLSODKR-  ATOL(I1) is R1 .lt. 0.0       '
                                        call me%xerrwd(msg,40,20,0,1,i,0,1,atoli,0.0_wp)
                                        call illegal_input()
                                        return
                                    endif
                                enddo
                                !  Load SQRT(N) and its reciprocal in Common. ---------------------------
                                me%dlpk%sqrtn = sqrt(real(me%dls1%n, wp))
                                me%dlpk%rsqrtn = 1.0_wp/me%dlpk%sqrtn
                                if ( Istate==1 ) then
                                    ! -----------------------------------------------------------------------
                                    !  Block C.
                                    !  The next block is for the initial call only (ISTATE = 1).
                                    !  It contains all remaining initializations, the initial call to F,
                                    !  and the calculation of the initial step size.
                                    !  The error weights in EWT are inverted after being loaded.
                                    ! -----------------------------------------------------------------------
                                    me%dls1%uround = epsilon(0.0_wp)
                                    me%dls1%tn = T
                                    if ( Itask==4 .or. Itask==5 ) then
                                        tcrit = Rwork(1)
                                        if ( (tcrit-Tout)*(Tout-T)<0.0_wp ) then
                                            call tcrit_behind_tout()
                                            return
                                        endif
                                        if ( h0/=0.0_wp .and. (T+h0-tcrit)*h0>0.0_wp ) h0 = tcrit - T
                                    endif
                                    me%dls1%jstart = 0
                                    me%dls1%nhnil = 0
                                    me%dls1%nst = 0
                                    me%dls1%nje = 0
                                    me%dls1%nslast = 0
                                    nli0 = 0
                                    nni0 = 0
                                    ncfn0 = 0
                                    ncfl0 = 0
                                    nwarn = 0
                                    me%dls1%hu = 0.0_wp
                                    me%dls1%nqu = 0
                                    me%dls1%ccmax = 0.3_wp
                                    me%dls1%maxcor = 3
                                    me%dls1%msbp = 20
                                    me%dls1%mxncf = 10
                                    me%dlpk%nni = 0
                                    me%dlpk%nli = 0
                                    me%dlpk%nps = 0
                                    me%dlpk%ncfn = 0
                                    me%dlpk%ncfl = 0
                                    me%dls%nsfi = 0
                                    me%dls%njev = 0
                                    !  Initial call to F.  (LF0 points to YH(*,2).) -------------------------
                                    lf0 = me%dls1%lyh + me%dls1%nyh
                                    call me%call_ode_f(Neq,T,Y,Rwork(lf0))
                                    me%dls1%nfe = 1
                                    !  Load the initial value vector in YH. ---------------------------------
                                    do i = 1, me%dls1%n
                                        Rwork(i+me%dls1%lyh-1) = Y(i)
                                    enddo
                                    !  Load and invert the EWT array.  (H is temporarily set to 1.0.) -------
                                    me%dls1%nq = 1
                                    me%dls1%h = 1.0_wp
                                    call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                                    do i = 1, me%dls1%n
                                        if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                                            ewti = Rwork(me%dls1%lewt+i-1)
                                            msg = 'DLSODKR-  EWT(I1) is R1 .le. 0.0        '
                                            call me%xerrwd(msg,40,21,0,1,i,0,1,ewti,0.0_wp)
                                            call illegal_input()
                                            return
                                        else
                                            Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                                        endif
                                    enddo
                                    if ( h0==0.0_wp ) then
                                        !  Call DLHIN to set initial step size H0 to be attempted. --------------
                                        call dlhin(me,Neq,me%dls1%n,T,Rwork(me%dls1%lyh),Rwork(lf0),Tout,me%dls1%uround, &
                                                   Rwork(me%dls1%lewt),Itol,Atol,Y,     &
                                                 & Rwork(me%dls1%lacor),h0,niter,ier)
                                        me%dls1%nfe = me%dls1%nfe + niter
                                        if ( ier/=0 ) then
                                            msg = 'DLSODKR- TOUT(=R1) too close to T(=R2) to start integration.'
                                            call me%xerrwd(msg,60,22,0,0,0,0,2,Tout,T)
                                            call illegal_input()
                                            return
                                        endif
                                    endif
                                    !  Adjust H0 if necessary to meet HMAX bound. ---------------------------
                                    rh = abs(h0)*me%dls1%hmxi
                                    if ( rh>1.0_wp ) h0 = h0/rh
                                    !  Load H with H0 and scale YH(*,2) by H0. ------------------------------
                                    me%dls1%h = h0
                                    do i = 1, me%dls1%n
                                        Rwork(i+lf0-1) = h0*Rwork(i+lf0-1)
                                    enddo
                                    !  Check for a zero of g at T. ------------------------------------------
                                    me%dlsr%irfnd = 0
                                    me%dlsr%toutc = Tout
                                    first_step = .true.   ! (skip Block D, and the EWT update before the first step)
                                    if ( me%dlsr%ngc/=0 ) then
                                        call drchek(me,1,Neq,Y,Rwork(me%dls1%lyh),me%dls1%nyh,Rwork(me%dlsr%lg0), &
                                                    Rwork(me%dlsr%lg1),Rwork(me%dlsr%lgx),Jroot,irt)
                                        if ( irt/=0 ) then   ! (a root at the initial point)
                                            msg = 'DLSODKR-  One or more components of g has a root  '
                                            call me%xerrwd(msg,50,32,0,0,0,0,0,0.0_wp,0.0_wp)
                                            msg = '      too near to the initial point.    '
                                            call me%xerrwd(msg,40,32,0,0,0,0,0,0.0_wp,0.0_wp)
                                            call illegal_input()
                                            return
                                        endif
                                    endif
                                else
                                    !  If ISTATE = 3, set flag to signal parameter changes to DSTOKA.--------
                                    me%dls1%jstart = -1
                                    if ( me%dls1%nq>me%dls1%maxord ) then
                                        !  MAXORD was reduced below NQ.  Copy YH(*,MAXORD+2) into SAVF. ---------
                                        do i = 1, me%dls1%n
                                            Rwork(i+me%dls1%lsavf-1) = Rwork(i+me%dls1%lwm-1)
                                        enddo
                                    endif
                                    if ( me%dls1%n/=me%dls1%nyh ) then
                                        !  NEQ was reduced.  Zero part of YH to avoid undefined references. -----
                                        i1 = me%dls1%lyh + me%dls1%l*me%dls1%nyh
                                        i2 = me%dls1%lyh + (me%dls1%maxord+1)*me%dls1%nyh - 1
                                        if ( i1<=i2 ) then
                                            do i = i1, i2
                                                Rwork(i) = 0.0_wp
                                            enddo
                                        endif
                                    endif
                                endif
                            endif
                        endif
                    endif
                endif
            endif   ! (ISTATE /= 2)
        endif
        ! -----------------------------------------------------------------------
        !  Block D.
        !  The next code block is for continuation calls only (ISTATE = 2 or 3)
        !  and is to check stop conditions before taking a step.
        !  First, DRCHEK is called to check for a root within the dlsr%last step
        !  taken, other than the dlsr%last root found there, if any.
        !  If ITASK = 2 or 5, and y(TN) has not yet been returned to the user
        !  because of an intervening root, return through Block G.
        ! -----------------------------------------------------------------------
        if ( .not.first_step ) then
            BLOCKD: block
                me%dls1%nslast = me%dls1%nst
                !
                irfp = me%dlsr%irfnd
                if ( me%dlsr%ngc/=0 ) then
                    if ( Itask==1 .or. Itask==4 ) me%dlsr%toutc = Tout
                    call drchek(me,2,Neq,Y,Rwork(me%dls1%lyh),me%dls1%nyh,Rwork(me%dlsr%lg0),Rwork(me%dlsr%lg1), &
                                Rwork(me%dlsr%lgx),Jroot,irt)
                    if ( irt==1 ) then
                        me%dlsr%irfnd = 1
                        Istate = 3
                        T = me%dlsr%t0
                        call return_outputs()
                        return
                    endif
                endif
                me%dlsr%irfnd = 0
                if ( irfp==1 .and. me%dlsr%tlast/=me%dls1%tn .and. Itask==2 ) then
                    call return_at_tn()
                    return
                endif
                !
                nli0 = me%dlpk%nli
                nni0 = me%dlpk%nni
                ncfn0 = me%dlpk%ncfn
                ncfl0 = me%dlpk%ncfl
                nwarn = 0
                select case (Itask)
                case (2)
                    exit BLOCKD
                case (3)
                    tp = me%dls1%tn - me%dls1%hu*(1.0_wp+100.0_wp*me%dls1%uround)
                    if ( (tp-Tout)*me%dls1%h>0.0_wp ) then
                        msg = 'DLSODKR-  ITASK = I1 and TOUT (=R1) behind TCUR - HU (= R2) '
                        call me%xerrwd(msg,60,23,0,1,Itask,0,2,Tout,tp)
                        call illegal_input()
                        return
                    else
                        if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
                            call return_at_tn()
                            return
                        endif
                        exit BLOCKD
                    endif
                case (4)
                    tcrit = Rwork(1)
                    if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                        call tcrit_behind_tcur()
                        return
                    endif
                    if ( (tcrit-Tout)*me%dls1%h<0.0_wp ) then
                        call tcrit_behind_tout()
                        return
                    endif
                    if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
                        call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                        if ( iflag/=0 ) then
                            call trouble_in_dintdy()
                            return
                        endif
                        T = Tout
                        Istate = 2
                        call return_outputs()
                        return
                    endif
                case (5)
                    tcrit = Rwork(1)
                    if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                        call tcrit_behind_tcur()
                        return
                    endif
                case default
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) exit BLOCKD
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    if ( iflag/=0 ) then
                        call trouble_in_dintdy()
                        return
                    endif
                    T = Tout
                    Istate = 2
                    call return_outputs()
                    return
                endselect
                hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                if ( ihit ) T = tcrit
                if ( irfp==1 .and. me%dlsr%tlast/=me%dls1%tn .and. Itask==5 ) then
                    call return_at_tn()
                    return
                endif
                if ( ihit ) then
                    call return_at_tn()
                    return
                endif
                tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                    me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                    if ( Istate==2 ) me%dls1%jstart = -2
                endif
            end block BLOCKD
        endif   ! (.not.first_step)
    endif
    ! -----------------------------------------------------------------------
    !  Block E.
    !  The next block is normally executed for all calls and contains
    !  the call to the one-step core integrator DSTOKA.
    !
    !  This is a looping point for the integration steps.
    !
    !  First check for too many steps being taken,
    !  check for poor Newton/Krylov method performance, update EWT (if not
    !  at start of problem), check for too much accuracy being requested,
    !  and check for H below the roundoff level in T.
    ! -----------------------------------------------------------------------
    STEP: do
        if ( .not.first_step ) then
            if ( (me%dls1%nst-me%dls1%nslast)>=me%dls1%mxstep ) then
                ! -----------------------------------------------------------------------
                !  Block H.
                !  The following block handles all unsuccessful returns other than
                !  those for illegal input.  First the error message routine is called.
                !  If there was an error test or convergence test failure, IMXER is set.
                !  Then Y is loaded from YH and T is set to TN.
                !  The optional outputs are loaded into the work arrays before returning.
                ! -----------------------------------------------------------------------
                !  The maximum number of steps was taken before reaching TOUT. ----------
                msg = 'DLSODKR-  At current T (=R1), MXSTEP (=I1) steps  '
                call me%xerrwd(msg,50,201,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      taken on this call before reaching TOUT     '
                call me%xerrwd(msg,50,201,0,1,me%dls1%mxstep,0,1,me%dls1%tn,0.0_wp)
                Istate = -1
                call error_return()
                return
            else
                nstd = me%dls1%nst - me%dls1%nslast
                nnid = me%dlpk%nni - nni0
                if ( nstd>=10 .and. nnid/=0 ) then
                    avdim = real(me%dlpk%nli-nli0, wp)/real(nnid, wp)
                    rcfn = real(me%dlpk%ncfn-ncfn0, wp)/real(nstd, wp)
                    rcfl = real(me%dlpk%ncfl-ncfl0, wp)/real(nnid, wp)
                    lavd = avdim>(me%dlpk%maxl-0.05_wp)
                    lcfn = rcfn>0.9_wp
                    lcfl = rcfl>0.9_wp
                    lwarn = lavd .or. lcfn .or. lcfl
                    if ( lwarn ) then
                        nwarn = nwarn + 1
                        if ( nwarn<=10 ) then
                            if ( lavd ) then
                                msg = 'DLSODKR- Warning. Poor iterative algorithm performance seen '
                                call me%xerrwd(msg,60,111,0,0,0,0,0,0.0_wp,0.0_wp)
                            endif
                            if ( lavd ) then
                                msg = '      at T = R1 by average no. of linear iterations = R2    '
                                call me%xerrwd(msg,60,111,0,0,0,0,2,me%dls1%tn,avdim)
                            endif
                            if ( lcfn ) then
                                msg = 'DLSODKR- Warning. Poor iterative algorithm performance seen '
                                call me%xerrwd(msg,60,112,0,0,0,0,0,0.0_wp,0.0_wp)
                            endif
                            if ( lcfn ) then
                                msg = '      at T = R1 by nonlinear convergence failure rate = R2  '
                                call me%xerrwd(msg,60,112,0,0,0,0,2,me%dls1%tn,rcfn)
                            endif
                            if ( lcfl ) then
                                msg = 'DLSODKR- Warning. Poor iterative algorithm performance seen '
                                call me%xerrwd(msg,60,113,0,0,0,0,0,0.0_wp,0.0_wp)
                            endif
                            if ( lcfl ) then
                                msg = '      at T = R1 by linear convergence failure rate = R2     '
                                call me%xerrwd(msg,60,113,0,0,0,0,2,me%dls1%tn,rcfl)
                            endif
                        endif
                    endif
                endif
                call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                do i = 1, me%dls1%n
                    if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                        !  EWT(i) .le. 0.0 for some i (not at start of problem). ----------------
                        ewti = Rwork(me%dls1%lewt+i-1)
                        msg = 'DLSODKR-  At T(=R1), EWT(I1) has become R2 .le. 0.'
                        call me%xerrwd(msg,50,202,0,1,i,0,2,me%dls1%tn,ewti)
                        Istate = -6
                        call error_return()
                        return
                    else
                        Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                    endif
                enddo
            endif
        endif
        first_step = .false.
        tolsf = me%dls1%uround*dvnorm(me%dls1%n,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
        if ( tolsf<=1.0_wp ) then
            if ( (me%dls1%tn+me%dls1%h)==me%dls1%tn ) then
                me%dls1%nhnil = me%dls1%nhnil + 1
                if ( me%dls1%nhnil<=me%dls1%mxhnil ) then
                    msg = 'DLSODKR-  Warning.. Internal T(=R1) and H(=R2) are'
                    call me%xerrwd(msg,50,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '      such that in the machine, T + H = T on the next step  '
                    call me%xerrwd(msg,60,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '     (H = step size). Solver will continue anyway.'
                    call me%xerrwd(msg,50,101,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                    if ( me%dls1%nhnil>=me%dls1%mxhnil ) then
                        msg = 'DLSODKR-  Above warning has been issued I1 times. '
                        call me%xerrwd(msg,50,102,0,0,0,0,0,0.0_wp,0.0_wp)
                        msg = '     It will not be issued again for this problem.'
                        call me%xerrwd(msg,50,102,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                    endif
                endif
            endif
            ! -----------------------------------------------------------------------
            !      CALL DSTOKA(NEQ,Y,YH,NYH,YH,EWT,SAVF,SAVX,ACOR,WM,IWM,f,JAC,PSOL)
            ! -----------------------------------------------------------------------
            call dstoka(me,Neq,Y,Rwork(me%dls1%lyh),me%dls1%nyh,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt), &
                      & Rwork(me%dls1%lsavf),Rwork(me%dlpk%lsavx),Rwork(me%dls1%lacor)&
                      & ,Rwork(me%dls1%lwm),Iwork(me%dls1%liwm))
            kgo = 1 - me%dls1%kflag
            select case (kgo)
            case (2)
                !  KFLAG = -1.  Error test failed repeatedly or with ABS(H) = HMIN. -----
                msg = 'DLSODKR- At T(=R1) and step size H(=R2), the error'
                call me%xerrwd(msg,50,204,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      test failed repeatedly or with ABS(H) = HMIN'
                call me%xerrwd(msg,50,204,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -4
                !  Compute IMXER if relevant. -------------------------------------------
                big = 0.0_wp
                imxer = 1
                do i = 1, me%dls1%n
                    size = abs(Rwork(i+me%dls1%lacor-1)*Rwork(i+me%dls1%lewt-1))
                    if ( big<size ) then
                        big = size
                        imxer = i
                    endif
                enddo
                Iwork(16) = imxer
                call error_return()
                return
            case (3)
                !  KFLAG = -2.  Convergence failed repeatedly or with ABS(H) = HMIN. ----
                msg = 'DLSODKR-  At T (=R1) and step size H (=R2), the   '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      corrector convergence failed repeatedly     '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      or with ABS(H) = HMIN   '
                call me%xerrwd(msg,30,205,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -5
                call error_return()
                return
            case (4)
                !  KFLAG = -3.  Unrecoverable error from PSOL. --------------------------
                msg = 'DLSODKR-  At T (=R1) an unrecoverable error return'
                call me%xerrwd(msg,50,206,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      was made from Subroutine PSOL     '
                call me%xerrwd(msg,40,206,0,0,0,0,1,me%dls1%tn,0.0_wp)
                Istate = -7
                call error_return()
                return
            case default
                ! -----------------------------------------------------------------------
                !  Block F.
                !  The following block handles the case of a successful return from the
                !  core integrator (KFLAG = 0).
                !  Call DRCHEK to check for a root within the dlsr%last step.
                !  Then, if no root was found, check for stop conditions.
                ! -----------------------------------------------------------------------
                me%dls1%init = 1
                !
                if ( me%dlsr%ngc/=0 ) then
                    call drchek(me,3,Neq,Y,Rwork(me%dls1%lyh),me%dls1%nyh,Rwork(me%dlsr%lg0),Rwork(me%dlsr%lg1), &
                                Rwork(me%dlsr%lgx),Jroot,irt)
                    if ( irt==1 ) then
                        me%dlsr%irfnd = 1
                        Istate = 3
                        T = me%dlsr%t0
                        call return_outputs()
                        return
                    endif
                endif
                !
                select case (Itask)
                case (2)
                case (3)
                    !  ITASK = 3.  Jump to exit if TOUT was reached. ------------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                case (4)
                    !  ITASK = 4.  See if TOUT or TCRIT was reached.  Adjust H if necessary.
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) then
                        hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                        ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                        if ( .not.(ihit) ) then
                            tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                            if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                                me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                                me%dls1%jstart = -2
                            endif
                            cycle STEP
                        endif
                    else
                        call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                        T = Tout
                        Istate = 2
                        call return_outputs()
                        return
                    endif
                case (5)
                    !  ITASK = 5.  See if TCRIT was reached and jump to exit. ---------------
                    hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                    ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                case default
                    !  ITASK = 1.  If TOUT has been reached, interpolate. -------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    T = Tout
                    Istate = 2
                    call return_outputs()
                    return
                endselect
            endselect
        else
            tolsf = tolsf*2.0_wp
            if ( me%dls1%nst==0 ) then
                msg = 'DLSODKR-  At start of problem, too much accuracy  '
                call me%xerrwd(msg,50,26,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      requested for precision of machine..  See TOLSF (=R1) '
                call me%xerrwd(msg,60,26,0,0,0,0,1,tolsf,0.0_wp)
                Rwork(14) = tolsf
                call illegal_input()
                return
            else
                !  Too much accuracy requested for machine precision. -------------------
                msg = 'DLSODKR-  At T (=R1), too much accuracy requested '
                call me%xerrwd(msg,50,203,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      for precision of machine..  See TOLSF (=R2) '
                call me%xerrwd(msg,50,203,0,0,0,0,2,me%dls1%tn,tolsf)
                Rwork(14) = tolsf
                Istate = -2
                call error_return()
                return
            endif
        endif
        ! -----------------------------------------------------------------------
        !  Block G.
        !  The following block handles all successful returns from DLSODKR.
        !  If ITASK .ne. 1, Y is loaded from YH and T is set accordingly.
        !  ISTATE is set to 2, and the optional outputs are loaded into the
        !  work arrays before returning.
        ! -----------------------------------------------------------------------
        call return_at_tn()
        return
    enddo STEP

contains

    subroutine return_at_tn()   ! (label 300)
        integer :: i
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        T = me%dls1%tn
        if ( Itask==4 .or. Itask==5 ) then
            if ( ihit ) T = tcrit
        endif
        Istate = 2
        call return_outputs()
    end subroutine return_at_tn

    subroutine return_outputs()   ! (label 400)
        Rwork(11) = me%dls1%hu
        Rwork(12) = me%dls1%h
        Rwork(13) = me%dls1%tn
        Iwork(11) = me%dls1%nst
        Iwork(12) = me%dls1%nfe
        Iwork(13) = me%dls1%nje
        Iwork(14) = me%dls1%nqu
        Iwork(15) = me%dls1%nq
        Iwork(19) = me%dlpk%nni
        Iwork(20) = me%dlpk%nli
        Iwork(21) = me%dlpk%nps
        Iwork(22) = me%dlpk%ncfn
        Iwork(23) = me%dlpk%ncfl
        Iwork(24) = me%dls%nsfi
        Iwork(25) = me%dls%njev
        Iwork(10) = me%dlsr%nge
        me%dlsr%tlast = T
    end subroutine return_outputs

    subroutine error_return()   ! (label 500)
        integer :: i
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        T = me%dls1%tn
        Rwork(11) = me%dls1%hu
        Rwork(12) = me%dls1%h
        Rwork(13) = me%dls1%tn
        Iwork(11) = me%dls1%nst
        Iwork(12) = me%dls1%nfe
        Iwork(13) = me%dls1%nje
        Iwork(14) = me%dls1%nqu
        Iwork(15) = me%dls1%nq
        Iwork(19) = me%dlpk%nni
        Iwork(20) = me%dlpk%nli
        Iwork(21) = me%dlpk%nps
        Iwork(22) = me%dlpk%ncfn
        Iwork(23) = me%dlpk%ncfl
        Iwork(24) = me%dls%nsfi
        Iwork(25) = me%dls%njev
        Iwork(10) = me%dlsr%nge
        me%dlsr%tlast = T
    end subroutine error_return

    subroutine mf_illegal()   ! (label 600)
        msg = 'DLSODKR-  MF (=I1) illegal.   '
        call me%xerrwd(msg,30,8,0,1,Mf,0,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine mf_illegal

    subroutine tcrit_behind_tcur()   ! (label 700)
        msg = 'DLSODKR-  ITASK = 4 or 5 and TCRIT (=R1) behind TCUR (=R2)  '
        call me%xerrwd(msg,60,24,0,0,0,0,2,tcrit,me%dls1%tn)
        call illegal_input()
    end subroutine tcrit_behind_tcur

    subroutine tcrit_behind_tout()   ! (label 800)
        msg = 'DLSODKR-  ITASK = 4 or 5 and TCRIT (=R1) behind TOUT (=R2)  '
        call me%xerrwd(msg,60,25,0,0,0,0,2,tcrit,Tout)
        call illegal_input()
    end subroutine tcrit_behind_tout

    subroutine trouble_in_dintdy()   ! (label 900)
        msg = 'DLSODKR-  Trouble in DINTDY. ITASK = I1, TOUT = R1'
        call me%xerrwd(msg,50,27,0,1,Itask,0,1,Tout,0.0_wp)
        !
        call illegal_input()
    end subroutine trouble_in_dintdy

    subroutine illegal_input()   ! (label 1000)
        Istate = -3
    end subroutine illegal_input

end subroutine dlsodkr

!----------------------------------------------------------------------------------------------------------------------------------!
!==================================================================================================================================!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!==================================================================================================================================!
!>
!!### Synopsis
!!
!! DLSODPK: Livermore Solver for Ordinary Differential equations,
!!          with Preconditioned Krylov iteration methods for the
!!          Newton correction linear systems.
!!
!! DLSODPK solves the initial value problem for stiff or nonstiff
!! systems of first order ODEs,
!!```text
!!     dy/dt = f(t,y),  or, in component form,
!!     dy(i)/dt = f(i) = f(i,t,y(1),y(2),...,y(NEQ)) (i = 1,...,NEQ).
!!```
!!
!! This version is in double precision.
!!
!!-----------------------------------------------------------------------
!!### Introduction.
!!
!! This is a modification of the DLSODE package which incorporates
!! various preconditioned Krylov subspace iteration methods for the
!! linear algebraic systems that arise in the case of stiff systems.
!!
!! The linear systems that must be solved have the form
!!```text
!!   A * x  = b,  where  A = identity - hl0 * (df/dy) .
!!```
!! Here hl0 is a scalar, and df/dy is the Jacobian matrix of partial
!! derivatives of f (NEQ by NEQ).
!!
!! The particular Krylov method is chosen by setting the second digit,
!! MITER, in the method flag MF.
!! Currently, the values of MITER have the following meanings:
!!
!!  MITER     | description
!!  --------- | ----------------------------------------------------------
!!          1 | means the preconditioned Scaled Incomplete
!!            | Orthogonalization Method (SPIOM).
!!            |
!!          2 | means an incomplete version of the Preconditioned Scaled
!!            | Generalized Minimal Residual method (SPIGMR).
!!            | This is the best choice in general.
!!            |
!!          3 | means the Preconditioned Conjugate Gradient method (PCG).
!!            | Recommended only when df/dy is symmetric or nearly so.
!!            |
!!          4 | means the scaled Preconditioned Conjugate Gradient method
!!            | (PCGS).  Recommended only when D-inverse \* df/dy \* D is
!!            | symmetric or nearly so, where D is the diagonal scaling
!!            | matrix with elements 1/EWT(i) (see RTOL/ATOL description).
!!            |
!!          9 | means that only a user-supplied matrix P (approximating A)
!!            | will be used, with no Krylov iteration done.  This option
!!            | allows the user to provide the complete linear system
!!            | solution algorithm, if desired.
!!            |
!!
!! The user can apply preconditioning to the linear system A\*x = b,
!! by means of arbitrary matrices (the preconditioners).
!!
!! In the case of SPIOM and SPIGMR, one can apply left and right
!! preconditioners P1 and P2, and the basic iterative method is then
!! applied to the matrix (P1-inverse)\*A\*(P2-inverse) instead of to the
!! matrix A.  The product P1\*P2 should be an approximation to matrix A
!! such that linear systems with P1 or P2 are easier to solve than with
!! A.  Preconditioning from the left only or right only means using
!! P2 = identity or P1 = identity, respectively.
!!
!! In the case of the PCG and PCGS methods, there is only one
!! preconditioner matrix P (but it can be the product of more than one).
!! It should approximate the matrix A but allow for relatively
!! easy solution of linear systems with coefficient matrix P.
!!
!! For PCG, P should be positive definite symmetric, or nearly so,
!! and for PCGS, the scaled preconditioner D-inverse \* P \* D
!! should be symmetric or nearly so.
!!
!! If the Jacobian J = df/dy splits in a natural way into a sum
!! J = J1 + J2, then one possible choice of preconditioners is
!! P1 = identity - hl0 \* J1  and  P2 = identity - hl0 \* J2
!! provided each of these is easy to solve (or approximately solve).
!!-----------------------------------------------------------------------
!!### Summary of Usage.
!!
!! Communication between the user and the DLSODPK package, for normal
!! situations, is summarized here.  This summary describes only a subset
!! of the full set of options available.  See the full description for
!! details, including optional communication, nonstandard options,
!! and instructions for special situations.  See also the demonstration
!! program distributed with this solver.
!!
!! **A.** First provide a subroutine of the form:
!!```fortran
!!       SUBROUTINE F (NEQ, T, Y, YDOT)
!!       DOUBLE PRECISION T, Y(*), YDOT(*)
!!```
!! which supplies the vector function f by loading YDOT(i) with f(i).
!!
!! **B.** Next determine (or guess) whether or not the problem is stiff.
!! Stiffness occurs when the Jacobian matrix df/dy has an eigenvalue
!! whose real part is negative and large in magnitude, compared to the
!! reciprocal of the t span of interest.  If the problem is nonstiff,
!! use a method flag MF = 10.  If it is stiff, MF should be between 21
!! and 24, or possibly 29.  MF = 22 is generally the best choice.
!! Use 23 or 24 only if symmetry is present.  Use MF = 29 if the
!! complete linear system solution is to be provided by the user.
!! The following four parameters must also be set.
!!
!!```text
!!  IWORK(1) = LWP  = length of real array WP for preconditioning.
!!  IWORK(2) = LIWP = length of integer array IWP for preconditioning.
!!  IWORK(3) = JPRE = preconditioner type flag:
!!                  = 0 for no preconditioning (P1 = P2 = P = identity)
!!                  = 1 for left-only preconditioning (P2 = identity)
!!                  = 2 for right-only preconditioning (P1 = identity)
!!                  = 3 for two-sided preconditioning (and PCG or PCGS)
!!  IWORK(4) = JACFLG = flag for whether JAC is called.
!!                    = 0 if JAC is not to be called,
!!                    = 1 if JAC is to be called.
!!```
!!  Use JACFLG = 1 if JAC computes any nonconstant data for use in
!!  preconditioning, such as Jacobian elements.
!!  The arrays WP and IWP are work arrays under the user's control,
!!  for use in the routines that perform preconditioning operations.
!!
!! **C.** If the problem is stiff, you must supply two routines that deal
!! with the preconditioning of the linear systems to be solved.
!! These are as follows:
!!```fortran
!!     SUBROUTINE JAC (F, NEQ, T, Y, YSV, REWT, FTY, V, HL0, WP,IWP, IER)
!!     DOUBLE PRECISION T, Y(*),YSV(*), REWT(*), FTY(*), V(*), HL0, WP(*)
!!     INTEGER IWP(*)
!!```
!! This routine must evaluate and preprocess any parts of the
!! Jacobian matrix df/dy involved in the preconditioners P1, P2, P.
!! The Y and FTY arrays contain the current values of y and f(t,y),
!! respectively, and YSV also contains the current value of y.
!! The array V is work space of length NEQ.
!!
!! JAC must multiply all computed Jacobian elements by the scalar
!! -HL0, add the identity matrix, and do any factorization
!! operations called for, in preparation for solving linear systems
!! with a coefficient matrix of P1, P2, or P.  The matrix P1\*P2 or P
!! should be an approximation to  identity - HL0 \* (df/dy).
!! JAC should return IER = 0 if successful, and IER .ne. 0 if not.
!! (If IER .ne. 0, a smaller time step will be tried.)
!!```fortran
!!     SUBROUTINE PSOL (NEQ, T, Y, FTY, WK, HL0, WP, IWP, B, LR, IER)
!!     DOUBLE PRECISION T, Y(*), FTY(*), WK(*), HL0, WP(*), B(*)
!!     INTEGER IWP(*)
!!```
!! This routine must solve a linear system with B as right-hand
!! side and one of the preconditioning matrices, P1, P2, or P, as
!! coefficient matrix, and return the solution vector in B.
!!
!! LR is a flag concerning left vs right preconditioning, input
!! to PSOL.  PSOL is to use P1 if LR = 1 and P2 if LR = 2.
!! In the case of the PCG or PCGS method, LR will be 3, and PSOL
!! should solve the system P\*x = B with the preconditioner matrix P.
!! In the case MF = 29 (no Krylov iteration), LR will be 0,
!! and PSOL is to return in B the desired approximate solution
!! to A \* x = B, where A = identity - HL0 \* (df/dy).
!!
!! PSOL can use data generated in the JAC routine and stored in
!! WP and IWP.  WK is a work array of length NEQ.
!!
!! The argument HL0 is the current value of the scalar appearing
!! in the linear system.  If the old value, at the time of the last
!! JAC call, is needed, it must have been saved by JAC in WP.
!! On return, PSOL should set the error flag IER as follows:
!!
!!       IER = 0 if PSOL was successful,
!!       IER .gt. 0 if a recoverable error occurred, meaning that the
!!              time step will be retried,
!!       IER .lt. 0 if an unrecoverable error occurred, meaning that the
!!              solver is to stop immediately.
!!
!! **D.** Write a main program which calls Subroutine DLSODPK once for
!! each point at which answers are desired.  This should also provide
!! for possible use of logical unit 6 for output of error messages by
!! DLSODPK.  On the first call to DLSODPK, supply arguments as follows:
!!
!! F
!!
!! : name of subroutine for right-hand side vector f.
!! This name must be declared External in calling program.
!!
!! NEQ
!!
!! : number of first order ODEs.
!!
!! Y
!!
!! : array of initial values, of length NEQ.
!!
!! T
!!
!! : the initial value of the independent variable.
!!
!! TOUT
!!
!! : first point where output is desired (.ne. T).
!!
!! ITOL
!!
!! : 1 or 2 according as ATOL (below) is a scalar or array.
!!
!! RTOL
!!
!! : relative tolerance parameter (scalar).
!!
!! ATOL
!!
!! : absolute tolerance parameter (scalar or array).
!! the estimated local error in y(i) will be controlled so as
!! to be roughly less (in magnitude) than
!!```text
!!             EWT(i) = RTOL*ABS(Y(i)) + ATOL     if ITOL = 1, or
!!             EWT(i) = RTOL*ABS(Y(i)) + ATOL(i)  if ITOL = 2.
!!```
!! Thus the local error test passes if, in each component,
!! either the absolute error is less than ATOL (or ATOL(i)),
!! or the relative error is less than RTOL.
!!
!! Use RTOL = 0.0 for pure absolute error control, and
!! use ATOL = 0.0 (or ATOL(i) = 0.0) for pure relative error
!! control.  Caution: Actual (global) errors may exceed these
!! local tolerances, so choose them conservatively.
!!
!! ITASK
!!
!! : 1 for normal computation of output values of y at t = TOUT.
!!
!! ISTATE
!!
!! : integer flag (input and output).  Set ISTATE = 1.
!!
!! IOPT
!!
!! : 0 to indicate no optional inputs used.
!!
!! RWORK
!!
!! : real work array of length at least:
!!```text
!!        20 + 16*NEQ           for MF = 10,
!!        45 + 17*NEQ + LWP     for MF = 21,
!!        61 + 17*NEQ + LWP     for MF = 22,
!!        20 + 15*NEQ + LWP     for MF = 23 or 24,
!!        20 + 12*NEQ + LWP     for MF = 29.
!!```
!!
!! LRW
!!
!! : declared length of RWORK (in user's dimension).
!!
!! IWORK
!!
!! : integer work array of length at least:
!!```text
!!        30            for MF = 10,
!!        35 + LIWP     for MF = 21,
!!        30 + LIWP     for MF = 22, 23, 24, or 29.
!!```
!!
!! LIW
!!
!! : declared length of IWORK (in user's dimension).
!!
!! JAC,PSOL
!!
!! : names of subroutines for preconditioning.
!! These names must be declared External in the calling program.
!!
!! MF
!!
!! : method flag.  Standard values are:
!!
!!  value | description
!!  ----- | -------------------------------------------------------
!!     10 | for nonstiff (Adams) method.
!!     21 | for stiff (BDF) method, with preconditioned SIOM.
!!     22 | for stiff method, with preconditioned GMRES method.
!!     23 | for stiff method, with preconditioned CG method.
!!     24 | for stiff method, with scaled preconditioned CG method.
!!     29 | for stiff method, with user's PSOL routine only.
!!
!! Note that the main program must declare arrays Y, RWORK, IWORK,
!! and possibly ATOL.
!!
!! **E.** The output from the first call (or any call) is:
!!
!!      Y = array of computed values of y(t) vector.
!!      T = corresponding value of independent variable (normally TOUT).
!! ISTATE
!!
!! : table of values:
!!
!!  value | description
!!  ----- | --------------------------------------------------------------
!!      2 | if DLSODPK was successful, negative otherwise.
!!     -1 | means excess work done on this call (perhaps wrong MF).
!!     -2 | means excess accuracy requested (tolerances too small).
!!     -3 | means illegal input detected (see printed message).
!!     -4 | means repeated error test failures (check all inputs).
!!     -5 | means repeated convergence failures (perhaps bad JAC
!!        | or PSOL routine supplied or wrong choice of MF or
!!        | tolerances, or this solver is inappropriate).
!!     -6 | means error weight became zero during problem. (Solution
!!        | component i vanished, and ATOL or ATOL(i) = 0.)
!!     -7 | means an unrecoverable error occurred in PSOL.
!!
!! **F.** To continue the integration after a successful return, simply
!! reset TOUT and call DLSODPK again.  No other parameters need be reset.
!!
!!-----------------------------------------------------------------------
!!#### Full Description of User Interface to DLSODPK.
!!
!! The user interface to DLSODPK consists of the following parts.
!!
!! 1.   The call sequence to Subroutine DLSODPK, which is a driver
!!      routine for the solver.  This includes descriptions of both
!!      the call sequence arguments and of user-supplied routines.
!!      Following these descriptions is a description of
!!      optional inputs available through the call sequence, and then
!!      a description of optional outputs (in the work arrays).
!!
!! 2.   Descriptions of other routines in the DLSODPK package that may be
!!      (optionally) called by the user.  These provide the ability to
!!      alter error message handling, save and restore the internal
!!      Common, and obtain specified derivatives of the solution y(t).
!!
!! 3.   Descriptions of Common blocks to be declared in overlay
!!      or similar environments, or to be saved when doing an interrupt
!!      of the problem and continued solution later.
!!
!! 4.   Description of two routines in the DLSODPK package, either of
!!      which the user may replace with his/her own version, if desired.
!!      These relate to the measurement of errors.
!!
!!-----------------------------------------------------------------------
!!#### Part 1.  Call Sequence.
!!
!! The call sequence parameters used for input only are
!!  F, NEQ, TOUT, ITOL, RTOL, ATOL, ITASK, IOPT, LRW, LIW, JAC, PSOL, MF,
!!
!! and those used for both input and output are
!!  Y, T, ISTATE.
!!
!! The work arrays RWORK and IWORK are also used for conditional and
!! optional inputs and optional outputs.  (The term output here refers
!! to the return from Subroutine DLSODPK to the user's calling program.)
!!
!! The legality of input parameters will be thoroughly checked on the
!! initial call for the problem, but not checked thereafter unless a
!! change in input parameters is flagged by ISTATE = 3 on input.
!!
!! The descriptions of the call arguments are as follows.
!!
!! F
!!
!! : the name of the user-supplied subroutine defining the
!! ODE system.  The system must be put in the first-order
!! form dy/dt = f(t,y), where f is a vector-valued function
!! of the scalar t and the vector y.  Subroutine F is to
!! compute the function f.  It is to have the form
!!```fortran
!!          SUBROUTINE F (NEQ, T, Y, YDOT)
!!          DOUBLE PRECISION T, Y(*), YDOT(*)
!!```
!! where NEQ, T, and Y are input, and the array YDOT = f(t,y)
!! is output.  Y and YDOT are arrays of length NEQ.
!! Subroutine F should not alter Y(1),...,Y(NEQ).
!! F must be declared External in the calling program.
!!
!! Subroutine F may access user-defined quantities in
!! NEQ(2),... and/or in Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in F) and/or Y has length exceeding NEQ(1).
!! See the descriptions of NEQ and Y below.
!!
!! If quantities computed in the F routine are needed
!! externally to DLSODPK, an extra call to F should be made
!! for this purpose, for consistent and accurate results.
!! If only the derivative dy/dt is needed, use DINTDY instead.
!!
!! NEQ
!!
!! : the size of the ODE system (number of first order
!! ordinary differential equations).  Used only for input.
!! NEQ may be decreased, but not increased, during the problem.
!! If NEQ is decreased (with ISTATE = 3 on input), the
!! remaining components of Y should be left undisturbed, if
!! these are to be accessed in the user-supplied subroutines.
!!
!! Normally, NEQ is a scalar, and it is generally referred to
!! as a scalar in this user interface description.  However,
!! NEQ may be an array, with NEQ(1) set to the system size.
!! (The DLSODPK package accesses only NEQ(1).)  In either case,
!! this parameter is passed as the NEQ argument in all calls
!! to F, JAC, and PSOL.  Hence, if it is an array, locations
!! NEQ(2),... may be used to store other integer data and pass
!! it to the user-supplied subroutines.  Each such routine must
!! include NEQ in a Dimension statement in that case.
!!
!! Y
!!
!! : a real array for the vector of dependent variables, of
!! length NEQ or more.  Used for both input and output on the
!! first call (ISTATE = 1), and only for output on other calls.
!! On the first call, Y must contain the vector of initial
!! values.  On output, Y contains the computed solution vector,
!! evaluated at T.  If desired, the Y array may be used
!! for other purposes between calls to the solver.
!!
!! This array is passed as the Y argument in all calls to F,
!! JAC, and PSOL. Hence its length may exceed NEQ, and locations
!! Y(NEQ+1),... may be used to store other real data and
!! pass it to the user-supplied subroutines.  (The DLSODPK
!! package accesses only Y(1),...,Y(NEQ).)
!!
!! T
!!
!! : the independent variable.  On input, T is used only on the
!! first call, as the initial point of the integration.
!! On output, after each call, T is the value at which a
!! computed solution y is evaluated (usually the same as TOUT).
!! On an error return, T is the farthest point reached.
!!
!! TOUT
!!
!! : the next value of t at which a computed solution is desired.
!! Used only for input.
!!
!! When starting the problem (ISTATE = 1), TOUT may be equal
!! to T for one call, then should .ne. T for the next call.
!! For the initial T, an input value of TOUT .ne. T is used
!! in order to determine the direction of the integration
!! (i.e. the algebraic sign of the step sizes) and the rough
!! scale of the problem.  Integration in either direction
!! (forward or backward in t) is permitted.
!!
!! If ITASK = 2 or 5 (one-step modes), TOUT is ignored after
!! the first call (i.e. the first call with TOUT .ne. T).
!! Otherwise, TOUT is required on every call.
!!
!! If ITASK = 1, 3, or 4, the values of TOUT need not be
!! monotone, but a value of TOUT which backs up is limited
!! to the current internal T interval, whose endpoints are
!! TCUR - HU and TCUR (see optional outputs, below, for
!! TCUR and HU).
!!
!! ITOL
!!
!! : an indicator for the type of error control.  See
!! description below under ATOL.  Used only for input.
!!
!! RTOL
!!
!! : a relative error tolerance parameter, either a scalar or
!! an array of length NEQ.  See description below under ATOL.
!! Input only.
!!
!! ATOL
!!
!! : an absolute error tolerance parameter, either a scalar or
!! an array of length NEQ.  Input only.
!!
!! The input parameters ITOL, RTOL, and ATOL determine
!! the error control performed by the solver.  The solver will
!! control the vector E = (E(i)) of estimated local errors
!! in y, according to an inequality of the form
!!```text
!!                  RMS-norm of ( E(i)/EWT(i) )   .le.   1,
!!      where       EWT(i) = RTOL(i)*ABS(Y(i)) + ATOL(i),
!!```
!! and the RMS-norm (root-mean-square norm) here is
!! RMS-norm(v) = SQRT(sum v(i)\*\*2 / NEQ).  Here EWT = (EWT(i))
!! is a vector of weights which must always be positive, and
!! the values of RTOL and ATOL should all be non-negative.
!! the following table gives the types (scalar/array) of
!! RTOL and ATOL, and the corresponding form of EWT(i).
!!
!!  ITOL |  RTOL   |   ATOL   |      EWT(i)
!!  ---- | ------- | -------- | -------------------------------
!!   1   | scalar  |  scalar  |  RTOL\*ABS(Y(i)) + ATOL
!!   2   | scalar  |  array   |  RTOL\*ABS(Y(i)) + ATOL(i)
!!   3   | array   |  scalar  |  RTOL(i)\*ABS(Y(i)) + ATOL
!!   4   | array   |  array   |  RTOL(i)\*ABS(Y(i)) + ATOL(i)
!!
!! When either of these parameters is a scalar, it need not
!! be dimensioned in the user's calling program.
!!
!! If none of the above choices (with ITOL, RTOL, and ATOL
!! fixed throughout the problem) is suitable, more general
!! error controls can be obtained by substituting
!! user-supplied routines for the setting of EWT and/or for
!! the norm calculation.  See Part 4 below.
!!
!! If global errors are to be estimated by making a repeated
!! run on the same problem with smaller tolerances, then all
!! components of RTOL and ATOL (i.e. of EWT) should be scaled
!! down uniformly.
!!
!! ITASK  = an index specifying the task to be performed.
!!
!! Input only.  ITASK has the following values and meanings.
!!
!!  value | description
!!  ----- | --------------------------------------------------------------
!!     1  | means normal computation of output values of y(t) at
!!        | t = TOUT (by overshooting and interpolating).
!!     2  | means take one step only and return.
!!     3  | means stop at the first internal mesh point at or
!!        | beyond t = TOUT and return.
!!     4  | means normal computation of output values of y(t) at
!!        | t = TOUT but without overshooting t = TCRIT.
!!        | TCRIT must be input as RWORK(1).  TCRIT may be equal to
!!        | or beyond TOUT, but not behind it in the direction of
!!        | integration.  This option is useful if the problem
!!        | has a singularity at or beyond t = TCRIT.
!!     5  | means take one step, without passing TCRIT, and return.
!!        | TCRIT must be input as RWORK(1).
!!
!! **Note**:  If ITASK = 4 or 5 and the solver reaches TCRIT
!! (within roundoff), it will return T = TCRIT (exactly) to
!! indicate this (unless ITASK = 4 and TOUT comes before TCRIT,
!! in which case answers at t = TOUT are returned first).
!!
!! ISTATE = an index used for input and output to specify the
!!          the state of the calculation.
!!
!! On input, the values of ISTATE are as follows:
!!
!!  value | description
!!  ----- | --------------------------------------------------------------
!!     1  | means this is the first call for the problem
!!        | (initializations will be done).  See note below.
!!     2  | means this is not the first call, and the calculation
!!        | is to continue normally, with no change in any input
!!        | parameters except possibly TOUT and ITASK.
!!        | (If ITOL, RTOL, and/or ATOL are changed between calls
!!        | with ISTATE = 2, the new values will be used but not
!!        | tested for legality.)
!!     3  | means this is not the first call, and the
!!        | calculation is to continue normally, but with
!!        | a change in input parameters other than
!!        | TOUT and ITASK.  Changes are allowed in
!!        | NEQ, ITOL, RTOL, ATOL, IOPT, LRW, LIW, MF,
!!        | and any of the optional inputs except H0.
!!
!! **Note**:  A preliminary call with TOUT = T is not counted
!! as a first call here, as no initialization or checking of
!! input is done.  (Such a call is sometimes useful for the
!! purpose of outputting the initial conditions.)
!! Thus the first call for which TOUT .ne. T requires
!! ISTATE = 1 on input.
!!
!! On output, ISTATE has the following values and meanings.
!!
!!   value | description
!!   ----- | --------------------------------------------------------------
!!       1 | means nothing was done; TOUT = T and ISTATE = 1 on input.
!!       2 | means the integration was performed successfully.
!!      -1 | means an excessive amount of work (more than MXSTEP
!!         | steps) was done on this call, before completing the
!!         | requested task, but the integration was otherwise
!!         | successful as far as T.  (MXSTEP is an optional input
!!         | and is normally 500.)  To continue, the user may
!!         | simply reset ISTATE to a value .gt. 1 and call again
!!         | (the excess work step counter will be reset to 0).
!!         | In addition, the user may increase MXSTEP to avoid
!!         | this error return (see below on optional inputs).
!!      -2 | means too much accuracy was requested for the precision
!!         | of the machine being used.  This was detected before
!!         | completing the requested task, but the integration
!!         | was successful as far as T.  To continue, the tolerance
!!         | parameters must be reset, and ISTATE must be set
!!         | to 3.  The optional output TOLSF may be used for this
!!         | purpose.  (Note: If this condition is detected before
!!         | taking any steps, then an illegal input return
!!         | (ISTATE = -3) occurs instead.)
!!      -3 | means illegal input was detected, before taking any
!!         | integration steps.  See written message for details.
!!         | Note:  If the solver detects an infinite loop of calls
!!         | to the solver with illegal input, it will cause
!!         | the run to stop.
!!      -4 | means there were repeated error test failures on
!!         | one attempted step, before completing the requested
!!         | task, but the integration was successful as far as T.
!!         | The problem may have a singularity, or the input
!!         | may be inappropriate.
!!      -5 | means there were repeated convergence test failures on
!!         | one attempted step, before completing the requested
!!         | task, but the integration was successful as far as T.
!!      -6 | means EWT(i) became zero for some i during the
!!         | integration.  Pure relative error control (ATOL(i)=0.0)
!!         | was requested on a variable which has now vanished.
!!         | The integration was successful as far as T.
!!      -7 | means the PSOL routine returned an unrecoverable error
!!         | flag (IER .lt. 0).  The integration was successful as
!!         | far as T.
!!
!! **Note**:  since the normal output value of ISTATE is 2,
!! it does not need to be reset for normal continuation.
!! Also, since a negative input value of ISTATE will be
!! regarded as illegal, a negative output value requires the
!! user to change it, and possibly other inputs, before
!! calling the solver again.
!!
!! IOPT
!! : an integer flag to specify whether or not any optional
!! inputs are being used on this call.  Input only.
!! The optional inputs are listed separately below.
!!
!!      IOPT = 0 means no optional inputs are being used.
!!               Default values will be used in all cases.
!!      IOPT = 1 means one or more optional inputs are being used.
!!
!! RWORK
!!
!! : a real working array (double precision).
!!```text
!!       The length of RWORK must be at least
!!          20 + NYH*(MAXORD + 1) + 3*NEQ + LENLS + LWP    where
!!       NYH    = the initial value of NEQ,
!!       MAXORD = 12 (if METH = 1) or 5 (if METH = 2) (unless a
!!                smaller value is given as an optional input),
!!       LENLS = length of work space for linear system (Krylov)
!!               method, excluding preconditioning:
!!         LENLS = 0                               if MITER = 0,
!!         LENLS = NEQ*(MAXL+3) + MAXL**2          if MITER = 1,
!!         LENLS = NEQ*(MAXL+3+MIN(1,MAXL-KMP))
!!              + (MAXL+3)*MAXL + 1                if MITER = 2,
!!         LENLS = 6*NEQ                           if MITER = 3 or 4,
!!         LENLS = 3*NEQ                           if MITER = 9.
!!```
!! (See the MF description for METH and MITER, and the
!! list of optional inputs for MAXL and KMP.)
!!
!! LWP
!!
!! : length of real user work space for preconditioning
!! (see JAC/PSOL).
!! Thus if default values are used and NEQ is constant,
!! this length is:
!!```text
!!             20 + 16*NEQ           for MF = 10,
!!             45 + 24*NEQ + LWP     FOR MF = 11,
!!             61 + 24*NEQ + LWP     FOR MF = 12,
!!             20 + 22*NEQ + LWP     FOR MF = 13 OR 14,
!!             20 + 19*NEQ + LWP     FOR MF = 19,
!!             20 + 9*NEQ            FOR MF = 20,
!!             45 + 17*NEQ + LWP     FOR MF = 21,
!!             61 + 17*NEQ + LWP     FOR MF = 22,
!!             20 + 15*NEQ + LWP     FOR MF = 23 OR 24,
!!             20 + 12*NEQ + LWP     for MF = 29.
!!```
!! The first 20 words of RWORK are reserved for conditional
!! and optional inputs and optional outputs.
!!
!! The following word in RWORK is a conditional input:
!!```text
!!         RWORK(1) = TCRIT = critical value of t which the solver
!!                    is not to overshoot.  Required if ITASK is
!!                    4 or 5, and ignored otherwise.  (See ITASK.)
!!```
!!
!! LRW
!!
!! : the length of the array RWORK, as declared by the user.
!! (This will be checked by the solver.)
!!
!! IWORK
!!
!! : an integer work array.  The length of IWORK must be at least
!!
!!             30                 if MITER = 0 (MF = 10 or 20),
!!             30 + MAXL + LIWP   if MITER = 1 (MF = 11, 21),
!!             30 + LIWP          if MITER = 2, 3, 4, or 9.
!!
!!          MAXL = 5 unless a different optional input value is given.
!!          LIWP = length of integer user work space for preconditioning
!!          (see conditional input list following).
!!
!! The first few words of IWORK are used for conditional and
!! optional inputs and optional outputs.
!!
!! The following 4 words in IWORK are conditional inputs,
!! required if MITER .ge. 1:
!!```text
!!          IWORK(1) = LWP  = length of real array WP for use in
!!                     preconditioning (part of RWORK array).
!!          IWORK(2) = LIWP = length of integer array IWP for use in
!!                     preconditioning (part of IWORK array).
!!                     The arrays WP and IWP are work arrays under the
!!                     user's control, for use in the routines that
!!                     perform preconditioning operations (JAC and PSOL).
!!          IWORK(3) = JPRE = preconditioner type flag:
!!                   = 0 for no preconditioning (P1 = P2 = P = identity)
!!                   = 1 for left-only preconditioning (P2 = identity)
!!                   = 2 for right-only preconditioning (P1 = identity)
!!                   = 3 for two-sided preconditioning (and PCG or PCGS)
!!          IWORK(4) = JACFLG = flag for whether JAC is called.
!!                   = 0 if JAC is not to be called,
!!                   = 1 if JAC is to be called.
!!                     Use JACFLG = 1 if JAC computes any nonconstant
!!                     data needed in preconditioning operations,
!!                     such as some of the Jacobian elements.
!!```
!! LIW
!!
!! : the length of the array IWORK, as declared by the user.
!! (This will be checked by the solver.)
!!
!! Note:  The work arrays must not be altered between calls to DLSODPK
!! for the same problem, except possibly for the conditional and
!! optional inputs, and except for the last 3\*NEQ words of RWORK.
!! The latter space is used for internal scratch space, and so is
!! available for use by the user outside DLSODPK between calls, if
!! desired (but not for use by any of the user-supplied subroutines).
!!
!! JAC
!!
!! : the name of the user-supplied routine to compute any
!! Jacobian elements (or approximations) involved in the
!! matrix preconditioning operations (MITER .ge. 1).
!! It is to have the form
!!```fortran
!!            SUBROUTINE JAC (F, NEQ, T, Y, YSV, REWT, FTY, V, &
!!           &                HL0, WP, IWP, IER)
!!            DOUBLE PRECISION T, Y(*),YSV(*), REWT(*), FTY(*), V(*), &
!!           &                 HL0, WP(*)
!!            INTEGER IWP(*)
!!```
!! This routine must evaluate and preprocess any parts of the
!! Jacobian matrix df/dy used in the preconditioners P1, P2, P.
!!
!! The Y and FTY arrays contain the current values of y and
!! f(t,y), respectively, and YSV also contains the current
!! value of y.  The array V is work space of length
!! NEQ for use by JAC.  REWT is the array of reciprocal error
!! weights (1/EWT).  JAC must multiply all computed Jacobian
!! elements by the scalar -HL0, add the identity matrix, and do
!! any factorization operations called for, in preparation
!! for solving linear systems with a coefficient matrix of
!! P1, P2, or P.  The matrix P1\*P2 or P should be an
!! approximation to  identity - HL0 \* (df/dy).  JAC should
!! return IER = 0 if successful, and IER .ne. 0 if not.
!! (If IER .ne. 0, a smaller time step will be tried.)
!! The arrays WP (of length LWP) and IWP (of length LIWP)
!! are for use by JAC and PSOL for work space and for storage
!! of data needed for the solution of the preconditioner
!! linear systems.  Their lengths and contents are under the
!! user's control.
!!
!! The JAC routine may save relevant Jacobian elements (or
!! approximations) used in the preconditioners, along with the
!! value of HL0, and use these to reconstruct preconditioner
!! matrices later without reevaluationg those elements.
!!
!! This may be cost-effective if JAC is called with HL0
!! considerably different from its earlier value, indicating
!! that a corrector convergence failure has occurred because
!! of the change in HL0, not because of changes in the
!! value of the Jacobian.  In doing this, use the saved and
!! current values of HL0 to decide whether to use saved
!! or reevaluated elements.
!!
!! JAC may alter V, but may not alter Y, YSV, REWT, FTY, or HL0.
!!
!! JAC must be declared External in the calling program.
!!
!! Subroutine JAC may access user-defined quantities in
!! NEQ(2),... and/or in Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in JAC) and/or Y has length exceeding NEQ(1).
!! See the descriptions of NEQ and Y above.
!!
!! PSOL
!!
!! : the name of the user-supplied routine for the
!! solution of preconditioner linear systems.
!! It is to have the form
!!```fortran
!!            SUBROUTINE PSOL (NEQ, T, Y, FTY, WK,HL0, WP,IWP, B, LR,IER)
!!            DOUBLE PRECISION T, Y(*), FTY(*), WK(*), HL0, WP(*), B(*)
!!            INTEGER IWP(*)
!!```
!! This routine must solve a linear system with B as right-hand
!! side and one of the preconditioning matrices, P1, P2, or P,
!! as coefficient matrix, and return the solution vector in B.
!!
!! LR is a flag concerning left vs right preconditioning, input
!! to PSOL.  PSOL is to use P1 if LR = 1 and P2 if LR = 2.
!!
!! In the case of the PCG or PCGS method, LR will be 3, and PSOL
!! should solve the system P\*x = B with the preconditioner P.
!!
!! In the case MITER = 9 (no Krylov iteration), LR will be 0,
!! and PSOL is to return in B the desired approximate solution
!! to A \* x = B, where A = identity - HL0 \* (df/dy).
!!
!! PSOL can use data generated in the JAC routine and stored in
!! WP and IWP.
!!
!! The Y and FTY arrays contain the current values of y and
!! f(t,y), respectively.  The array WK is work space of length
!! NEQ for use by PSOL.
!!
!! The argument HL0 is the current value of the scalar appearing
!! in the linear system.  If the old value, as of the last
!! JAC call, is needed, it must have been saved by JAC in WP.
!! On return, PSOL should set the error flag IER as follows:
!!
!!         IER = 0 if PSOL was successful,
!!         IER .gt. 0 on a recoverable error, meaning that the
!!                time step will be retried,
!!         IER .lt. 0 on an unrecoverable error, meaning that the
!!                solver is to stop immediately.
!!
!! PSOL may not alter Y, FTY, or HL0.
!!
!! PSOL must be declared External in the calling program.
!!
!! Subroutine PSOL may access user-defined quantities in
!! NEQ(2),... and Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in PSOL) and/or Y has length exceeding NEQ(1).
!! See the descriptions of NEQ and Y above.
!!
!! MF
!!
!! : the method flag.  Used only for input.  The legal values of
!! MF are 10, 11, 12, 13, 14, 19, 20, 21, 22, 23, 24, and 29.
!!
!! MF has decimal digits METH and MITER: MF = 10\*METH + MITER.
!! METH indicates the basic linear multistep method:
!!
!!  METH  | description
!!  ----- | -------------------------------------
!!      1 | means the implicit Adams method.
!!      2 | means the method based on Backward
!!        | Differentiation Formulas (BDFs).
!!
!! MITER indicates the corrector iteration method:
!!
!!  MITER | description
!!  ----- | --------------------------------------------------
!!      0 | means functional iteration (no linear system
!!        | is involved).
!!      1 | means Newton iteration with Scaled Preconditioned
!!        | Incomplete Orthogonalization Method (SPIOM)
!!        | for the linear systems.
!!      2 | means Newton iteration with Scaled Preconditioned
!!        | Generalized Minimal Residual method (SPIGMR)
!!        | for the linear systems.
!!      3 | means Newton iteration with Preconditioned
!!        | Conjugate Gradient method (PCG)
!!        | for the linear systems.
!!      4 | means Newton iteration with scaled Preconditioned
!!        | Conjugate Gradient method (PCGS)
!!        | for the linear systems.
!!      9 | means Newton iteration with only the
!!        | user-supplied PSOL routine called (no Krylov
!!        | iteration) for the linear systems.
!!        | JPRE is ignored, and PSOL is called with LR = 0.
!!        |
!!
!! See comments in the introduction about the choice of MITER.
!! If MITER .ge. 1, the user must supply routines JAC and PSOL
!! (the names are arbitrary) as described above.
!! For MITER = 0, dummy arguments can be used.
!!
!!-----------------------------------------------------------------------
!!### Optional Inputs.
!!
!! The following is a list of the optional inputs provided for in the
!! call sequence.  (See also Part 2.)  For each such input variable,
!! this table lists its name as used in this documentation, its
!! location in the call sequence, its meaning, and the default value.
!! The use of any of these inputs requires IOPT = 1, and in that
!! case all of these inputs are examined.  A value of zero for any
!! of these optional inputs will cause the default value to be used.
!! Thus to use a subset of the optional inputs, simply preload
!! locations 5 to 10 in RWORK and IWORK to 0.0 and 0 respectively, and
!! then set those of interest to nonzero values.
!!
!! Name  | Location |     Meaning and Default Value
!! ----- | -------- | ----------------------------------------------------
!! H0    | RWORK(5) | the step size to be attempted on the first step.
!!       |          | The default value is determined by the solver.
!!       |          |
!! HMAX  | RWORK(6) | the maximum absolute step size allowed.
!!       |          | The default value is infinite.
!!       |          |
!! HMIN  | RWORK(7) | the minimum absolute step size allowed.
!!       |          | The default value is 0.  (This lower bound is not
!!       |          | enforced on the final step before reaching TCRIT
!!       |          | when ITASK = 4 or 5.)
!!       |          |
!! DELT  | RWORK(8) | convergence test constant in Krylov iteration
!!       |          | algorithm.  The default is .05.
!!       |          |
!! MAXORD| IWORK(5) | the maximum order to be allowed.  The default
!!       |          | value is 12 if METH = 1, and 5 if METH = 2.
!!       |          | If MAXORD exceeds the default value, it will
!!       |          | be reduced to the default value.
!!       |          | If MAXORD is changed during the problem, it may
!!       |          | cause the current order to be reduced.
!!       |          |
!! MXSTEP| IWORK(6) | maximum number of (internally defined) steps
!!       |          | allowed during one call to the solver.
!!       |          | The default value is 500.
!!       |          |
!! MXHNIL| IWORK(7) | maximum number of messages printed (per problem)
!!       |          | warning that T + H = T on a step (H = step size).
!!       |          | This must be positive to result in a non-default
!!       |          | value.  The default value is 10.
!!       |          |
!! MAXL  | IWORK(8) | maximum number of iterations in the SPIOM, SPIGMR,
!!       |          | PCG, or PCGS algorithm (.le. NEQ).
!!       |          | The default is MAXL = MIN(5,NEQ).
!!       |          |
!! KMP   | IWORK(9) | number of vectors on which orthogonalization
!!       |          | is done in SPIOM or SPIGMR algorithm (.le. MAXL).
!!       |          | The default is KMP = MAXL.
!!       |          | Note:  When KMP .lt. MAXL and MF = 22, the length
!!       |          |        of RWORK must be defined accordingly.  See
!!       |          |        the definition of RWORK above.
!!       |          |
!!
!!-----------------------------------------------------------------------
!!#### Optional Outputs.
!!
!! As optional additional output from DLSODPK, the variables listed
!! below are quantities related to the performance of DLSODPK
!! which are available to the user.  These are communicated by way of
!! the work arrays, but also have internal mnemonic names as shown.
!! Except where stated otherwise, all of these outputs are defined
!! on any successful return from DLSODPK, and on any return with
!! ISTATE = -1, -2, -4, -5, -6, or -7.  On an illegal input return
!! (ISTATE = -3), they will be unchanged from their existing values
!! (if any), except possibly for TOLSF, LENRW, and LENIW.
!! On any error return, outputs relevant to the error will be defined,
!! as noted below.
!!
!! Name  | Location  |     Meaning
!! ----- | --------- | ---------------------------------------------------
!! HU    | RWORK(11) | the step size in t last used (successfully).
!!       |           |
!! HCUR  | RWORK(12) | the step size to be attempted on the next step.
!!       |           |
!! TCUR  | RWORK(13) | the current value of the independent variable
!!       |           | which the solver has actually reached, i.e. the
!!       |           | current internal mesh point in t.  On output, TCUR
!!       |           | will always be at least as far as the argument
!!       |           | T, but may be farther (if interpolation was done).
!!       |           |
!! TOLSF | RWORK(14) | a tolerance scale factor, greater than 1.0,
!!       |           | computed when a request for too much accuracy was
!!       |           | detected (ISTATE = -3 if detected at the start of
!!       |           | the problem, ISTATE = -2 otherwise).  If ITOL is
!!       |           | left unaltered but RTOL and ATOL are uniformly
!!       |           | scaled up by a factor of TOLSF for the next call,
!!       |           | then the solver is deemed likely to succeed.
!!       |           | (The user may also ignore TOLSF and alter the
!!       |           | tolerance parameters in any other way appropriate.)
!!       |           |
!! NST   | IWORK(11) | the number of steps taken for the problem so far.
!!       |           |
!! NFE   | IWORK(12) | the number of f evaluations for the problem so far.
!!       |           |
!! NPE   | IWORK(13) | the number of calls to JAC so far (for Jacobian
!!       |           | evaluation associated with preconditioning).
!!       |           |
!! NQU   | IWORK(14) | the method order last used (successfully).
!!       |           |
!! NQCUR | IWORK(15) | the order to be attempted on the next step.
!!       |           |
!! IMXER | IWORK(16) | the index of the component of largest magnitude in
!!       |           | the weighted local error vector ( E(i)/EWT(i) ),
!!       |           | on an error return with ISTATE = -4 or -5.
!!       |           |
!! LENRW | IWORK(17) | the length of RWORK actually required.
!!       |           | This is defined on normal returns and on an illegal
!!       |           | input return for insufficient storage.
!!       |           |
!! LENIW | IWORK(18) | the length of IWORK actually required.
!!       |           | This is defined on normal returns and on an illegal
!!       |           | input return for insufficient storage.
!!       |           |
!! NNI   | IWORK(19) | number of nonlinear iterations so far (each of
!!       |           | which calls an iterative linear solver).
!!       |           |
!! NLI   | IWORK(20) | number of linear iterations so far.
!!       |           | Note: A measure of the success of algorithm is
!!       |           | the average number of linear iterations per
!!       |           | nonlinear iteration, given by NLI/NNI.
!!       |           | If this is close to MAXL, MAXL may be too small.
!!       |           |
!! NPS   | IWORK(21) | number of preconditioning solve operations
!!       |           | (PSOL calls) so far.
!!       |           |
!! NCFN  | IWORK(22) | number of convergence failures of the nonlinear
!!       |           | (Newton) iteration so far.
!!       |           | Note: A measure of success is the overall
!!       |           | rate of nonlinear convergence failures, NCFN/NST.
!!       |           |
!! NCFL  | IWORK(23) | number of convergence failures of the linear
!!       |           | iteration so far.
!!       |           | Note: A measure of success is the overall
!!       |           | rate of linear convergence failures, NCFL/NNI.
!!
!!
!! The following two arrays are segments of the RWORK array which
!! may also be of interest to the user as optional outputs.
!! For each array, the table below gives its internal name,
!! its base address in RWORK, and its description.
!!
!! Name  | Base Address  |    Description
!! ----- | ------------- | -----------------------------------------------
!! YH    | 21            | the Nordsieck history array, of size NYH by
!!       |               | (NQCUR + 1), where NYH is the initial value
!!       |               | of NEQ.  For j = 0,1,...,NQCUR, column j+1
!!       |               | of YH contains HCUR\*\*j/factorial(j) times
!!       |               | the j-th derivative of the interpolating
!!       |               | polynomial currently representing the solution,
!!       |               | evaluated at t = TCUR.
!!       |               |
!! ACOR  |  LENRW-NEQ+1  | array of size NEQ used for the accumulated
!!       |               | corrections on each step, scaled on output
!!       |               | to represent the estimated local error in y
!!       |               | on the last step.  This is the vector E in
!!       |               | the description of the error control.  It is
!!       |               | defined only on a successful return from
!!       |               | DLSODPK.
!!
!!-----------------------------------------------------------------------
!! Part 2.  Other Routines Callable.
!!
!! The following are optional calls which the user may make to
!! gain additional capabilities in conjunction with DLSODPK.
!! (The routines XSETUN and XSETF are designed to conform to the
!! SLATEC error handling package.)
!!
!!  Form of Call               | Function
!!  -------------------------- | ------------------------------------------
!!   CALL XSETUN(LUN)          | Set the logical unit number, LUN, for
!!                             | output of messages from DLSODPK, if
!!                             | the default is not desired.
!!                             | The default value of lun is 6.
!!                             |
!!   CALL XSETF(MFLAG)         | Set a flag to control the printing of
!!                             | messages by DLSODPK.
!!                             | MFLAG = 0 means do not print. (Danger:
!!                             | This risks losing valuable information.)
!!                             | MFLAG = 1 means print (the default).
!!                             |
!!                             | Either of the above calls may be made at
!!                             | any time and will take effect immediately.
!!                             |
!!   CALL DSRCPK(RSAV,ISAV,JOB)| saves and restores the contents of
!!                             | the internal Common blocks used by
!!                             | DLSODPK (see Part 3 below).
!!                             | RSAV must be a real array of length 222
!!                             | or more, and ISAV must be an integer
!!                             | array of length 50 or more.
!!                             |      JOB=1 means save Common into RSAV/ISAV.
!!                             |      JOB=2 means restore Common from RSAV/ISAV.
!!                             | DSRCPK is useful if one is
!!                             | interrupting a run and restarting
!!                             | later, or alternating between two or
!!                             | more problems solved with DLSODPK.
!!                             |
!!   CALL DINTDY(,,,,,)        | Provide derivatives of y, of various
!!        (See below)          | orders, at a specified point t, if
!!                             | desired.  It may be called only after
!!                             | a successful return from DLSODPK.
!!
!! The detailed instructions for using DINTDY are as follows.
!! The form of the call is:
!!```fortran
!!   CALL DINTDY (T, K, RWORK(21), NYH, DKY, IFLAG)
!!```
!! The input parameters are:
!!
!! T
!!
!! : value of independent variable where answers are desired
!! (normally the same as the T last returned by DLSODPK).
!! for valid results, T must lie between TCUR - HU and TCUR.
!! (See optional outputs for TCUR and HU.)
!! K
!!
!! : integer order of the derivative desired.  K must satisfy
!! 0 .le. K .le. NQCUR, where NQCUR is the current order
!! (see optional outputs).  The capability corresponding
!! to K = 0, i.e. computing y(T), is already provided
!! by DLSODPK directly.  Since NQCUR .ge. 1, the first
!! derivative dy/dt is always available with DINTDY.
!!
!! RWORK(21)
!!
!! : the base address of the history array YH.
!!
!! NYH
!!
!! : column length of YH, equal to the initial value of NEQ.
!!
!! The output parameters are:
!!
!! DKY
!!
!! : a real array of length NEQ containing the computed value
!! of the K-th derivative of y(t).
!!
!! IFLAG
!!
!! : integer flag, returned as 0 if K and T were legal,
!! -1 if K was illegal, and -2 if T was illegal.
!! On an error return, a message is also written.
!!
!!-----------------------------------------------------------------------
!!#### Part 3.  Save and Restore Program State
!!
!! If the solution of a given problem by DLSODPK is to be interrupted
!! and then later continued, such as when restarting an interrupted run
!! or alternating between two or more problems, the user should save,
!! following the return from the last DLSODPK call prior to the
!! interruption, the contents of the call sequence variables and the
!! internal state variable, and later restore these values before the
!! next DLSODPK call for that problem.  To save and restore the values
!! , use Subroutine DSRCPK (see Part 2 above).
!!
!!-----------------------------------------------------------------------
!! Part 4.  Optionally Replaceable Solver Routines.
!!
!! below are descriptions of two routines in the DLSODPK package which
!! relate to the measurement of errors.  Either routine can be
!! replaced by a user-supplied version, if desired.  However, since such
!! a replacement may have a major impact on performance, it should be
!! done only when absolutely necessary, and only with great caution.
!! (Note: The means by which the package version of a routine is
!! superseded by the user's version may be system-dependent.)
!!
!!#### (a) DEWSET()
!!
!! The following subroutine is called just before each internal
!! integration step, and sets the array of error weights, EWT, as
!! described under ITOL/RTOL/ATOL above:
!!```fortran
!!     SUBROUTINE DEWSET (NEQ, ITOL, RTOL, ATOL, YCUR, EWT)
!!```
!! where NEQ, ITOL, RTOL, and ATOL are as in the DLSODPK call sequence,
!! YCUR contains the current dependent variable vector, and
!! EWT is the array of weights set by DEWSET.
!!
!! If the user supplies this subroutine, it must return in EWT(i)
!! (i = 1,...,NEQ) a positive quantity suitable for comparing errors
!! in y(i) to.  The EWT array returned by DEWSET is passed to the DVNORM
!! routine (see below), and also used by DLSODPK in the computation
!! of the optional output IMXER, the diagonal Jacobian approximation,
!! and the increments for difference quotient Jacobians.
!!
!! In the user-supplied version of DEWSET, it may be desirable to use
!! the current values of derivatives of y.  Derivatives up to order NQ
!! are available from the history array YH, described above under
!! optional outputs.  In DEWSET, YH is identical to the YCUR array,
!! extended to NQ + 1 columns with a column length of NYH and scale
!! factors of H\*\*j/factorial(j).  On the first call for the problem,
!! given by NST = 0, NQ is 1 and H is temporarily set to 1.0.
!! NYH is the initial value of NEQ.  The quantities NQ, H, and NST
!! can be obtained by including in DEWSET the statements:
!!```fortran
!!     DOUBLE PRECISION RLS
!!     COMMON /DLS001/ RLS(218),ILS(37)
!!     NQ = ILS(33)
!!     NST = ILS(34)
!!     H = RLS(212)
!!```
!! Thus, for example, the current value of dy/dt can be obtained as
!! YCUR(NYH+i)/H  (i=1,...,NEQ)  (and the division by H is
!! unnecessary when NST = 0).
!!
!!#### (b) DVNORM()
!!
!! The following is a real function routine which computes the weighted
!! root-mean-square norm of a vector v:
!!```text
!!     D = DVNORM (N, V, W)
!!```
!! where:
!!```text
!!   N = the length of the vector,
!!   V = real array of length N containing the vector,
!!   W = real array of length N containing weights,
!!   D = SQRT( (1/N) * sum(V(i)*W(i))**2 ).
!!```
!! DVNORM is called with N = NEQ and with W(i) = 1.0/EWT(i), where
!! EWT is as set by Subroutine DEWSET.
!!
!! If the user supplies this function, it should return a non-negative
!! value of DVNORM suitable for use in the error control in DLSODPK.
!! None of the arguments should be altered by DVNORM.
!! For example, a user-supplied DVNORM routine might:

!!  - substitute a max-norm of (V(i)\*W(i)) for the RMS-norm, or
!!  - ignore some components of V in the norm, with the effect of
!!    suppressing the error control on those components of y.
!!
!!-----------------------------------------------------------------------
!!### Pedigree:
!!
!! DLSODE is derived from the 18 November 2003 version of
!! Livermore Solver for Ordinary
!! Differential Equations package ODEPACK,
!!
!! References:
!!
!! 1.  Peter N. Brown and Alan C. Hindmarsh, Reduced Storage Matrix
!!     Methods in Stiff ODE Systems, J. Appl. Math. & Comp., 31 (1989),
!!     pp. 40-91; also  L.L.N.L. Report UCRL-95088, Rev. 1, June 1987.
!! 2.  Alan C. Hindmarsh,  ODEPACK, A Systematized Collection of ODE
!!     Solvers, in Scientific Computing, R. S. Stepleman et al. (Eds.),
!!     North-Holland, Amsterdam, 1983, pp. 55-64.
!!
!!-----------------------------------------------------------------------
!!
!! Authors:       Alan C. Hindmarsh and Peter N. Brown
!!                Center for Applied Scientific Computing, L-561
!!                Lawrence Livermore National Laboratory
!!                Livermore, CA 94551
!!
! -----------------------------------------------------------------------
! ### REVISION HISTORY  (YYYYMMDD)
!  19860901  DATE WRITTEN
!  19861010  Numerous minor revisions to SPIOM and SPGMR routines;
!            minor corrections to prologues and comments.
!  19870114  Changed name SPGMR to SPIGMR; revised residual norm
!            calculation in SPIGMR (for incomplete case);
!            revised error return logic in SPIGMR;
!  19870330  Major update: corrected comments throughout;
!            removed TRET from Common; rewrote EWSET with 4 loops;
!            fixed t test in INTDY; added Cray directives in STODPK;
!            in STODPK, fixed DELP init. and logic around PJAC call;
!            combined routines to save/restore Common;
!            passed LEVEL = 0 in error message calls (except run abort).
!  19871130  Added option MITER = 9; shortened WM array by 2;
!            revised early return from SPIOM and SPIGMR;
!            replaced copy loops with SCOPY/DCOPY calls;
!            minor corrections/revisions to SOLPK, SPIGMR, ATV, ATP;
!            corrections to main prologue and internal comments.
!  19880304  Corrections to type declarations in SOLPK, SPIOM, USOL.
!  19891025  Added ISTATE = -7 return; minor revisions to USOL;
!            added initialization of JACFLG in main driver;
!            removed YH and NYH from PKSET call list;
!            minor revisions to SPIOM and SPIGMR;
!            corrections to main prologue and internal comments.
!  19900803  Added YSV to JAC call list; minor comment corrections.
!  20010425  Major update: convert source lines to upper case;
!            added *DECK lines; changed from 1 to * in dummy dimensions;
!            changed names R1MACH/D1MACH to RUMACH/DUMACH;
!            renamed routines for uniqueness across single/double prec.;
!            converted intrinsic names to generic form;
!            removed ILLIN and NTREP (data loaded) from Common;
!            removed all 'own' variables from Common;
!            changed error messages to quoted strings;
!            replaced XERRWV/XERRWD with 1993 revised version;
!            converted prologues, comments, error messages to mixed case;
!            numerous corrections to prologues and internal comments.
!  20010507  Converted single precision source to double precision.
!  20020502  Corrected declarations in descriptions of user routines.
!  20030603  Corrected duplicate type declaration for DUMACH.
!  20031105  Restored 'own' variables to Common blocks, to enable
!            interrupt/restart feature.
!  20031112  Added SAVE statements for data-loaded constants.
!  20031117  Changed internal name NPE to NJE.
!
! -----------------------------------------------------------------------
!  Other routines in the DLSODPK package.
!
!  In addition to Subroutine DLSODPK, the DLSODPK package includes the
!  following subroutines and function routines:
!   DINTDY   computes an interpolated value of the y vector at t = TOUT.
!   DEWSET   sets the error weight vector EWT before each step.
!   DVNORM   computes the weighted RMS-norm of a vector.
!   DSTODPK  is the core integrator, which does one step of the
!            integration and the associated error control.
!   DCFODE   sets all method coefficients and test constants.
!   DPKSET   interfaces between DSTODPK and the JAC routine.
!   DSOLPK   manages solution of linear system in Newton iteration.
!   DSPIOM   performs the SPIOM algorithm.
!   DATV     computes a scaled, preconditioned product (I-hl0*J)*v.
!   DORTHOG  orthogonalizes a vector against previous basis vectors.
!   DHEFA    generates an LU factorization of a Hessenberg matrix.
!   DHESL    solves a Hessenberg square linear system.
!   DSPIGMR  performs the SPIGMR algorithm.
!   DHEQR    generates a QR factorization of a Hessenberg matrix.
!   DHELS    finds the least squares solution of a Hessenberg system.
!   DPCG     performs Preconditioned Conjugate Gradient algorithm (PCG).
!   DPCGS    performs the PCGS algorithm.
!   DATP     computes the product A*p, where A = I - hl0*df/dy.
!   DUSOL    interfaces to the user's PSOL routine (MITER = 9).
!   DSRCPK   is a user-callable routine to save and restore
!            the contents of the internal Common blocks.
!   DAXPY, DCOPY, DDOT, DNRM2, and DSCAL   are basic linear
!            algebra modules (from the BLAS collection).
!   XERRWD, XSETUN, XSETF, and IXSAV handle the printing of all
!            error messages and warnings.  XERRWD is machine-dependent.
!  Note:  DVNORM, DDOT, DNRM2, and IXSAV are function
!  routines.  All the others are subroutines.
!
!!-----------------------------------------------------------------------
recursive subroutine dlsodpk(me,Neq,Y,T,Tout,Itol,Rtol,Atol,Itask,Istate,Iopt,Rwork,Lrw,Iwork,Liw,Mf)

    class(odepack_class), intent(inout) :: me   !! the solver state
    logical :: first_step   !! the first step of the problem (ISTATE = 1)
    real(wp), dimension(*) :: Y
    real(wp), dimension(*), intent(in) :: Atol
    real(wp), dimension(*), intent(in) :: Rtol
    real(wp) :: atoli, avdim, ayi, big, ewti, h0, hmax, hmx, rcfl, rcfn, rh, rtoli, size, sum, tcrit, tdist, tnext ,&
              & tol, tolsf, tp, w0
    integer :: i, i1, i2, iflag, imxer, kgo, leniw, leniwk, lenrw, lenwk, lenwm, lf0, liwp, lwp, ncfl0, ncfn0, nli0,   &
             & nni0, nnid, nstd, nwarn
    logical :: ihit, lavd, lcfl, lcfn, lwarn
    integer, intent(in) :: Iopt
    integer, intent(inout) :: Istate
    integer, intent(in) :: Itask
    integer, intent(in) :: Itol
    integer, intent(in) :: Liw
    integer, intent(in) :: Lrw
    integer, intent(in) :: Mf
    integer, intent(inout), dimension(Liw) :: Iwork
    integer, parameter :: mord(2) = [12, 5]   !! default maximum orders (Adams, BDF)
    character(60) :: msg
    integer, parameter :: mxhnl0 = 10, mxstp0 = 500   !! default MXHNIL, MXSTEP
    integer, dimension(*) :: Neq
    real(wp), intent(inout), dimension(Lrw) :: Rwork
    real(wp), intent(inout) :: T
    real(wp), intent(in) :: Tout
    !
    ! -----------------------------------------------------------------------
    !  The following two internal Common blocks contain
    !  (a) variables which are local to any subroutine but whose values must
    !      be preserved between calls to the routine ("own" variables), and
    !  (b) variables which are communicated between subroutines.
    !  The block DLS001 is declared in subroutines DLSODPK, DINTDY, DSTODPK,
    !  DSOLPK, and DATV.
    !  The block DLPK01 is declared in subroutines DLSODPK, DSTODPK, DPKSET,
    !  and DSOLPK.
    !  Groups of variables are replaced by dummy arrays in the Common
    !  declarations in routines where those variables are not used.
    ! -----------------------------------------------------------------------
    !
    ihit = .false.
    ! -----------------------------------------------------------------------
    !  Block A.
    !  This code block is executed on every call.
    !  It tests ISTATE and ITASK for legality and branches appropriately.
    !  If ISTATE .gt. 1 but the flag INIT shows that initialization has
    !  not yet been done, an error return occurs.
    !  If ISTATE = 1 and TOUT = T, return immediately.
    ! -----------------------------------------------------------------------
    first_step = .false.
    if ( Istate<1 .or. Istate>3 ) then
        ! -----------------------------------------------------------------------
        !  Block I.
        !  The following block handles all error returns due to illegal input
        !  (ISTATE = -3), as detected before calling the core integrator.
        !  First the error message routine is called.  If the illegal input
        !  is a negative ISTATE, the run is aborted (apparent infinite loop).
        ! -----------------------------------------------------------------------
        msg = 'DLSODPK-  ISTATE(=I1) illegal.'
        call me%xerrwd(msg,30,1,0,1,Istate,0,0,0.0_wp,0.0_wp)
        if ( Istate>=0 ) then
            call illegal_input()
            return
        endif
        !
        msg = 'DLSODPK-  Run aborted.. apparent infinite loop.   '
        call me%xerrwd(msg,50,303,2,0,0,0,0,0.0_wp,0.0_wp)
        return
    else
        if ( Itask<1 .or. Itask>5 ) then
            msg = 'DLSODPK-  ITASK (=I1) illegal.'
            call me%xerrwd(msg,30,2,0,1,Itask,0,0,0.0_wp,0.0_wp)
            call illegal_input()
            return
        else
            if ( Istate==1 ) then
                me%dls1%init = 0
                if ( Tout==T ) return
            elseif ( me%dls1%init==0 ) then
                msg = 'DLSODPK-  ISTATE.gt.1 but DLSODPK not initialized.'
                call me%xerrwd(msg,50,3,0,0,0,0,0,0.0_wp,0.0_wp)
                call illegal_input()
                return
            endif
            if ( Istate/=2 ) then   ! (ISTATE = 2: skip to the stop conditions, Block D)
                ! -----------------------------------------------------------------------
                !  Block B.
                !  The next code block is executed for the initial call (ISTATE = 1),
                !  or for a continuation call with parameter changes (ISTATE = 3).
                !  It contains checking of all inputs and various initializations.
                !
                !  First check legality of the non-optional inputs NEQ, ITOL, IOPT, MF.
                ! -----------------------------------------------------------------------
                if ( Neq(1)<=0 ) then
                    msg = 'DLSODPK-  NEQ (=I1) .lt. 1    '
                    call me%xerrwd(msg,30,4,0,1,Neq(1),0,0,0.0_wp,0.0_wp)
                    call illegal_input()
                    return
                else
                    if ( Istate/=1 ) then
                        if ( Neq(1)>me%dls1%n ) then
                            msg = 'DLSODPK-  ISTATE = 3 and NEQ increased (I1 to I2).'
                            call me%xerrwd(msg,50,5,0,2,me%dls1%n,Neq(1),0,0.0_wp,0.0_wp)
                            call illegal_input()
                            return
                        endif
                    endif
                    me%dls1%n = Neq(1)
                    if ( Itol<1 .or. Itol>4 ) then
                        msg = 'DLSODPK-  ITOL (=I1) illegal. '
                        call me%xerrwd(msg,30,6,0,1,Itol,0,0,0.0_wp,0.0_wp)
                        call illegal_input()
                        return
                    elseif ( Iopt<0 .or. Iopt>1 ) then
                        msg = 'DLSODPK-  IOPT (=I1) illegal. '
                        call me%xerrwd(msg,30,7,0,1,Iopt,0,0,0.0_wp,0.0_wp)
                        call illegal_input()
                        return
                    else
                        me%dls1%meth = Mf/10
                        me%dls1%miter = Mf - 10*me%dls1%meth
                        if ( me%dls1%meth<1 .or. me%dls1%meth>2 ) then
                            call mf_illegal()
                            return
                        endif
                        if ( me%dls1%miter<0 ) then
                            call mf_illegal()
                            return
                        endif
                        if ( me%dls1%miter>4 .and. me%dls1%miter<9 ) then
                            call mf_illegal()
                            return
                        endif
                        if ( me%dls1%miter>=1 ) me%dlpk%jpre = Iwork(3)
                        me%dlpk%jacflg = 0
                        if ( me%dls1%miter>=1 ) me%dlpk%jacflg = Iwork(4)
                        !  Next process and check the optional inputs. --------------------------
                        if ( Iopt==1 ) then
                            me%dls1%maxord = Iwork(5)
                            if ( me%dls1%maxord<0 ) then
                                msg = 'DLSODPK-  MAXORD (=I1) .lt. 0 '
                                call me%xerrwd(msg,30,11,0,1,me%dls1%maxord,0,0,0.0_wp,0.0_wp)
                                call illegal_input()
                                return
                            else
                                if ( me%dls1%maxord==0 ) me%dls1%maxord = 100
                                me%dls1%maxord = min(me%dls1%maxord,mord(me%dls1%meth))
                                me%dls1%mxstep = Iwork(6)
                                if ( me%dls1%mxstep<0 ) then
                                    msg = 'DLSODPK-  MXSTEP (=I1) .lt. 0 '
                                    call me%xerrwd(msg,30,12,0,1,me%dls1%mxstep,0,0,0.0_wp,0.0_wp)
                                    call illegal_input()
                                    return
                                else
                                    if ( me%dls1%mxstep==0 ) me%dls1%mxstep = mxstp0
                                    me%dls1%mxhnil = Iwork(7)
                                    if ( me%dls1%mxhnil<0 ) then
                                        msg = 'DLSODPK-  MXHNIL (=I1) .lt. 0 '
                                        call me%xerrwd(msg,30,13,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                                        call illegal_input()
                                        return
                                    else
                                        if ( me%dls1%mxhnil==0 ) me%dls1%mxhnil = mxhnl0
                                        if ( Istate==1 ) then
                                            h0 = Rwork(5)
                                            if ( (Tout-T)*h0<0.0_wp ) then
                                                msg = 'DLSODPK-  TOUT (=R1) behind T (=R2)     '
                                                call me%xerrwd(msg,40,14,0,0,0,0,2,Tout,T)
                                                msg = '      Integration direction is given by H0 (=R1)  '
                                                call me%xerrwd(msg,50,14,0,0,0,0,1,h0,0.0_wp)
                                                call illegal_input()
                                                return
                                            endif
                                        endif
                                        hmax = Rwork(6)
                                        if ( hmax<0.0_wp ) then
                                            msg = 'DLSODPK-  HMAX (=R1) .lt. 0.0 '
                                            call me%xerrwd(msg,30,15,0,0,0,0,1,hmax,0.0_wp)
                                            call illegal_input()
                                            return
                                        else
                                            me%dls1%hmxi = 0.0_wp
                                            if ( hmax>0.0_wp ) me%dls1%hmxi = 1.0_wp/hmax
                                            me%dls1%hmin = Rwork(7)
                                            if ( me%dls1%hmin<0.0_wp ) then
                                                msg = 'DLSODPK-  HMIN (=R1) .lt. 0.0 '
                                                call me%xerrwd(msg,30,16,0,0,0,0,1,me%dls1%hmin,0.0_wp)
                                                call illegal_input()
                                                return
                                            else
                                                me%dlpk%maxl = Iwork(8)
                                                if ( me%dlpk%maxl==0 ) me%dlpk%maxl = 5
                                                me%dlpk%maxl = min(me%dlpk%maxl,me%dls1%n)
                                                me%dlpk%kmp = Iwork(9)
                                                if ( me%dlpk%kmp==0 .or. me%dlpk%kmp>me%dlpk%maxl ) me%dlpk%kmp = me%dlpk%maxl
                                                me%dlpk%delt = Rwork(8)
                                                if ( me%dlpk%delt==0.0_wp ) me%dlpk%delt = 0.05_wp
                                            endif
                                        endif
                                    endif
                                endif
                            endif
                        else
                            me%dls1%maxord = mord(me%dls1%meth)
                            me%dls1%mxstep = mxstp0
                            me%dls1%mxhnil = mxhnl0
                            if ( Istate==1 ) h0 = 0.0_wp
                            me%dls1%hmxi = 0.0_wp
                            me%dls1%hmin = 0.0_wp
                            me%dlpk%maxl = min(5,me%dls1%n)
                            me%dlpk%kmp = me%dlpk%maxl
                            me%dlpk%delt = 0.05_wp
                        endif
                        ! -----------------------------------------------------------------------
                        !  Set work array pointers and check lengths LRW and LIW.
                        !  Pointers to segments of RWORK and IWORK are named by prefixing L to
                        !  the name of the segment.  E.g., the segment YH starts at RWORK(LYH).
                        !  RWORK segments (in order) are denoted  YH, WM, EWT, SAVF, SAVX, ACOR.
                        ! -----------------------------------------------------------------------
                        me%dls1%lyh = 21
                        if ( Istate==1 ) me%dls1%nyh = me%dls1%n
                        me%dls1%lwm = me%dls1%lyh + (me%dls1%maxord+1)*me%dls1%nyh
                        if ( me%dls1%miter==0 ) lenwk = 0
                        if ( me%dls1%miter==1 ) lenwk = me%dls1%n*(me%dlpk%maxl+2) + me%dlpk%maxl*me%dlpk%maxl
                        if ( me%dls1%miter==2 ) lenwk = me%dls1%n*(me%dlpk%maxl+2+min(1, &
                                                                                      me%dlpk%maxl-me%dlpk%kmp)) + (me%dlpk%maxl+ &
                                                                                                                    3)* &
                                                        me%dlpk%maxl + 1
                        if ( me%dls1%miter==3 .or. me%dls1%miter==4 ) lenwk = 5*me%dls1%n
                        if ( me%dls1%miter==9 ) lenwk = 2*me%dls1%n
                        lwp = 0
                        if ( me%dls1%miter>=1 ) lwp = Iwork(1)
                        lenwm = lenwk + lwp
                        me%dlpk%locwp = lenwk + 1
                        me%dls1%lewt = me%dls1%lwm + lenwm
                        me%dls1%lsavf = me%dls1%lewt + me%dls1%n
                        me%dlpk%lsavx = me%dls1%lsavf + me%dls1%n
                        me%dls1%lacor = me%dlpk%lsavx + me%dls1%n
                        if ( me%dls1%miter==0 ) me%dls1%lacor = me%dls1%lsavf + me%dls1%n
                        lenrw = me%dls1%lacor + me%dls1%n - 1
                        Iwork(17) = lenrw
                        me%dls1%liwm = 31
                        leniwk = 0
                        if ( me%dls1%miter==1 ) leniwk = me%dlpk%maxl
                        liwp = 0
                        if ( me%dls1%miter>=1 ) liwp = Iwork(2)
                        leniw = 30 + leniwk + liwp
                        me%dlpk%lociwp = leniwk + 1
                        Iwork(18) = leniw
                        if ( lenrw>Lrw ) then
                            msg = 'DLSODPK-  RWORK length needed, LENRW(=I1), exceeds LRW(=I2) '
                            call me%xerrwd(msg,60,17,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
                            call illegal_input()
                            return
                        elseif ( leniw>Liw ) then
                            msg = 'DLSODPK-  IWORK length needed, LENIW(=I1), exceeds LIW(=I2) '
                            call me%xerrwd(msg,60,18,0,2,leniw,Liw,0,0.0_wp,0.0_wp)
                            call illegal_input()
                            return
                        else
                            !  Check RTOL and ATOL for legality. ------------------------------------
                            rtoli = Rtol(1)
                            atoli = Atol(1)
                            do i = 1, me%dls1%n
                                if ( Itol>=3 ) rtoli = Rtol(i)
                                if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
                                if ( rtoli<0.0_wp ) then
                                    msg = 'DLSODPK-  RTOL(I1) is R1 .lt. 0.0       '
                                    call me%xerrwd(msg,40,19,0,1,i,0,1,rtoli,0.0_wp)
                                    call illegal_input()
                                    return
                                elseif ( atoli<0.0_wp ) then
                                    msg = 'DLSODPK-  ATOL(I1) is R1 .lt. 0.0       '
                                    call me%xerrwd(msg,40,20,0,1,i,0,1,atoli,0.0_wp)
                                    call illegal_input()
                                    return
                                endif
                            enddo
                            !  Load SQRT(N) and its reciprocal in Common. ---------------------------
                            me%dlpk%sqrtn = sqrt(real(me%dls1%n, wp))
                            me%dlpk%rsqrtn = 1.0_wp/me%dlpk%sqrtn
                            if ( Istate==1 ) then
                                ! -----------------------------------------------------------------------
                                !  Block C.
                                !  The next block is for the initial call only (ISTATE = 1).
                                !  It contains all remaining initializations, the initial call to F,
                                !  and the calculation of the initial step size.
                                !  The error weights in EWT are inverted after being loaded.
                                ! -----------------------------------------------------------------------
                                me%dls1%uround = epsilon(0.0_wp)
                                me%dls1%tn = T
                                if ( Itask==4 .or. Itask==5 ) then
                                    tcrit = Rwork(1)
                                    if ( (tcrit-Tout)*(Tout-T)<0.0_wp ) then
                                        call tcrit_behind_tout()
                                        return
                                    endif
                                    if ( h0/=0.0_wp .and. (T+h0-tcrit)*h0>0.0_wp ) h0 = tcrit - T
                                endif
                                me%dls1%jstart = 0
                                me%dls1%nhnil = 0
                                me%dls1%nst = 0
                                me%dls1%nje = 0
                                me%dls1%nslast = 0
                                nli0 = 0
                                nni0 = 0
                                ncfn0 = 0
                                ncfl0 = 0
                                nwarn = 0
                                me%dls1%hu = 0.0_wp
                                me%dls1%nqu = 0
                                me%dls1%ccmax = 0.3_wp
                                me%dls1%maxcor = 3
                                me%dls1%msbp = 20
                                me%dls1%mxncf = 10
                                me%dlpk%nni = 0
                                me%dlpk%nli = 0
                                me%dlpk%nps = 0
                                me%dlpk%ncfn = 0
                                me%dlpk%ncfl = 0
                                !  Initial call to F.  (LF0 points to YH(*,2).) -------------------------
                                lf0 = me%dls1%lyh + me%dls1%nyh
                                call me%call_ode_f(Neq,T,Y,Rwork(lf0))
                                me%dls1%nfe = 1
                                !  Load the initial value vector in YH. ---------------------------------
                                do i = 1, me%dls1%n
                                    Rwork(i+me%dls1%lyh-1) = Y(i)
                                enddo
                                !  Load and invert the EWT array.  (H is temporarily set to 1.0.) -------
                                me%dls1%nq = 1
                                me%dls1%h = 1.0_wp
                                call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                                do i = 1, me%dls1%n
                                    if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                                        ewti = Rwork(me%dls1%lewt+i-1)
                                        msg = 'DLSODPK-  EWT(I1) is R1 .le. 0.0        '
                                        call me%xerrwd(msg,40,21,0,1,i,0,1,ewti,0.0_wp)
                                        call illegal_input()
                                        return
                                    else
                                        Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                                    endif
                                enddo
                                ! -----------------------------------------------------------------------
                                !  The coding below computes the step size, H0, to be attempted on the
                                !  first step, unless the user has supplied a value for this.
                                !  First check that TOUT - T differs significantly from zero.
                                !  A scalar tolerance quantity TOL is computed, as MAX(RTOL(i))
                                !  if this is positive, or MAX(ATOL(i)/ABS(Y(i))) otherwise, adjusted
                                !  so as to be between 100*UROUND and 1.0E-3.
                                !  Then the computed value H0 is given by..
                                !                                       NEQ
                                !    H0**2 = TOL / ( w0**-2 + (1/NEQ) * Sum ( f(i)/ywt(i) )**2  )
                                !                                        1
                                !  where   w0     = MAX ( ABS(T), ABS(TOUT) ),
                                !          f(i)   = i-th component of initial value of f,
                                !          ywt(i) = EWT(i)/TOL  (a weight for y(i)).
                                !  The sign of H0 is inferred from the initial values of TOUT and T.
                                ! -----------------------------------------------------------------------
                                if ( h0==0.0_wp ) then
                                    tdist = abs(Tout-T)
                                    w0 = max(abs(T),abs(Tout))
                                    if ( tdist<2.0_wp*me%dls1%uround*w0 ) then
                                        msg = 'DLSODPK- TOUT(=R1) too close to T(=R2) to start integration.'
                                        call me%xerrwd(msg,60,22,0,0,0,0,2,Tout,T)
                                        call illegal_input()
                                        return
                                    else
                                        tol = Rtol(1)
                                        if ( Itol>2 ) then
                                            do i = 1, me%dls1%n
                                                tol = max(tol,Rtol(i))
                                            enddo
                                        endif
                                        if ( tol<=0.0_wp ) then
                                            atoli = Atol(1)
                                            do i = 1, me%dls1%n
                                                if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
                                                ayi = abs(Y(i))
                                                if ( ayi/=0.0_wp ) tol = max(tol,atoli/ayi)
                                            enddo
                                        endif
                                        tol = max(tol,100.0_wp*me%dls1%uround)
                                        tol = min(tol,0.001_wp)
                                        sum = dvnorm(me%dls1%n,Rwork(lf0),Rwork(me%dls1%lewt))
                                        sum = 1.0_wp/(tol*w0*w0) + tol*sum**2
                                        h0 = 1.0_wp/sqrt(sum)
                                        h0 = min(h0,tdist)
                                        h0 = sign(h0,Tout-T)
                                    endif
                                endif
                                !  Adjust H0 if necessary to meet HMAX bound. ---------------------------
                                rh = abs(h0)*me%dls1%hmxi
                                if ( rh>1.0_wp ) h0 = h0/rh
                                !  Load H with H0 and scale YH(*,2) by H0. ------------------------------
                                me%dls1%h = h0
                                do i = 1, me%dls1%n
                                    Rwork(i+lf0-1) = h0*Rwork(i+lf0-1)
                                enddo
                                first_step = .true.   ! (skip Block D, and the EWT update before the first step)
                            else
                                !  If ISTATE = 3, set flag to signal parameter changes to DSTODPK. ------
                                me%dls1%jstart = -1
                                if ( me%dls1%nq>me%dls1%maxord ) then
                                    !  MAXORD was reduced below NQ.  Copy YH(*,MAXORD+2) into SAVF. ---------
                                    do i = 1, me%dls1%n
                                        Rwork(i+me%dls1%lsavf-1) = Rwork(i+me%dls1%lwm-1)
                                    enddo
                                endif
                                if ( me%dls1%n/=me%dls1%nyh ) then
                                    !  NEQ was reduced.  Zero part of YH to avoid undefined references. -----
                                    i1 = me%dls1%lyh + me%dls1%l*me%dls1%nyh
                                    i2 = me%dls1%lyh + (me%dls1%maxord+1)*me%dls1%nyh - 1
                                    if ( i1<=i2 ) then
                                        do i = i1, i2
                                            Rwork(i) = 0.0_wp
                                        enddo
                                    endif
                                endif
                            endif
                        endif
                    endif
                endif
            endif   ! (ISTATE /= 2)
        endif
        ! -----------------------------------------------------------------------
        !  Block D.
        !  The next code block is for continuation calls only (ISTATE = 2 or 3)
        !  and is to check stop conditions before taking a step.
        ! -----------------------------------------------------------------------
        if ( .not.first_step ) then
            BLOCKD: block
                me%dls1%nslast = me%dls1%nst
                nli0 = me%dlpk%nli
                nni0 = me%dlpk%nni
                ncfn0 = me%dlpk%ncfn
                ncfl0 = me%dlpk%ncfl
                nwarn = 0
                select case (Itask)
                case (2)
                    exit BLOCKD
                case (3)
                    tp = me%dls1%tn - me%dls1%hu*(1.0_wp+100.0_wp*me%dls1%uround)
                    if ( (tp-Tout)*me%dls1%h>0.0_wp ) then
                        msg = 'DLSODPK-  ITASK = I1 and TOUT (=R1) behind TCUR - HU (= R2) '
                        call me%xerrwd(msg,60,23,0,1,Itask,0,2,Tout,tp)
                        call illegal_input()
                        return
                    else
                        if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
                            call return_at_tn()
                            return
                        endif
                        exit BLOCKD
                    endif
                case (4)
                    tcrit = Rwork(1)
                    if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                        call tcrit_behind_tcur()
                        return
                    endif
                    if ( (tcrit-Tout)*me%dls1%h<0.0_wp ) then
                        call tcrit_behind_tout()
                        return
                    endif
                    if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
                        call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                        if ( iflag/=0 ) then
                            call trouble_in_dintdy()
                            return
                        endif
                        T = Tout
                        call return_ok()
                        return
                    endif
                case (5)
                    tcrit = Rwork(1)
                    if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
                        call tcrit_behind_tcur()
                        return
                    endif
                case default
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) exit BLOCKD
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    if ( iflag/=0 ) then
                        call trouble_in_dintdy()
                        return
                    endif
                    T = Tout
                    call return_ok()
                    return
                endselect
                hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                if ( ihit ) then
                    call return_at_tn()
                    return
                endif
                tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                    me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                    if ( Istate==2 ) me%dls1%jstart = -2
                endif
            end block BLOCKD
        endif   ! (.not.first_step)
    endif
    ! -----------------------------------------------------------------------
    !  Block E.
    !  The next block is normally executed for all calls and contains
    !  the call to the one-step core integrator DSTODPK.
    !
    !  This is a looping point for the integration steps.
    !
    !  First check for too many steps being taken,
    !  Check for poor Newton/Krylov method performance, update EWT (if not
    !  at start of problem), check for too much accuracy being requested,
    !  and check for H below the roundoff level in T.
    ! -----------------------------------------------------------------------
    STEP: do
        if ( .not.first_step ) then
            if ( (me%dls1%nst-me%dls1%nslast)>=me%dls1%mxstep ) then
                ! -----------------------------------------------------------------------
                !  Block H.
                !  The following block handles all unsuccessful returns other than
                !  those for illegal input.  First the error message routine is called.
                !  If there was an error test or convergence test failure, IMXER is set.
                !  Then Y is loaded from YH and T is set to TN.
                !  The optional outputs are loaded into the work arrays before returning.
                ! -----------------------------------------------------------------------
                !  The maximum number of steps was taken before reaching TOUT. ----------
                msg = 'DLSODPK-  At current T (=R1), MXSTEP (=I1) steps  '
                call me%xerrwd(msg,50,201,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      taken on this call before reaching TOUT     '
                call me%xerrwd(msg,50,201,0,1,me%dls1%mxstep,0,1,me%dls1%tn,0.0_wp)
                Istate = -1
                call error_return()
                return
            else
                nstd = me%dls1%nst - me%dls1%nslast
                nnid = me%dlpk%nni - nni0
                if ( nstd>=10 .and. nnid/=0 ) then
                    avdim = real(me%dlpk%nli-nli0, wp)/real(nnid, wp)
                    rcfn = real(me%dlpk%ncfn-ncfn0, wp)/real(nstd, wp)
                    rcfl = real(me%dlpk%ncfl-ncfl0, wp)/real(nnid, wp)
                    lavd = avdim>(me%dlpk%maxl-0.05_wp)
                    lcfn = rcfn>0.9_wp
                    lcfl = rcfl>0.9_wp
                    lwarn = lavd .or. lcfn .or. lcfl
                    if ( lwarn ) then
                        nwarn = nwarn + 1
                        if ( nwarn<=10 ) then
                            if ( lavd ) then
                                msg = 'DLSODPK- Warning. Poor iterative algorithm performance seen '
                                call me%xerrwd(msg,60,111,0,0,0,0,0,0.0_wp,0.0_wp)
                            endif
                            if ( lavd ) then
                                msg = '      at T = R1 by average no. of linear iterations = R2    '
                                call me%xerrwd(msg,60,111,0,0,0,0,2,me%dls1%tn,avdim)
                            endif
                            if ( lcfn ) then
                                msg = 'DLSODPK- Warning. Poor iterative algorithm performance seen '
                                call me%xerrwd(msg,60,112,0,0,0,0,0,0.0_wp,0.0_wp)
                            endif
                            if ( lcfn ) then
                                msg = '      at T = R1 by nonlinear convergence failure rate = R2  '
                                call me%xerrwd(msg,60,112,0,0,0,0,2,me%dls1%tn,rcfn)
                            endif
                            if ( lcfl ) then
                                msg = 'DLSODPK- Warning. Poor iterative algorithm performance seen '
                                call me%xerrwd(msg,60,113,0,0,0,0,0,0.0_wp,0.0_wp)
                            endif
                            if ( lcfl ) then
                                msg = '      at T = R1 by linear convergence failure rate = R2     '
                                call me%xerrwd(msg,60,113,0,0,0,0,2,me%dls1%tn,rcfl)
                            endif
                        endif
                    endif
                endif
                call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
                do i = 1, me%dls1%n
                    if ( Rwork(i+me%dls1%lewt-1)<=0.0_wp ) then
                        !  EWT(i) .le. 0.0 for some i (not at start of problem). ----------------
                        ewti = Rwork(me%dls1%lewt+i-1)
                        msg = 'DLSODPK-  At T (=R1), EWT(I1) has become R2.le.0. '
                        call me%xerrwd(msg,50,202,0,1,i,0,2,me%dls1%tn,ewti)
                        Istate = -6
                        call error_return()
                        return
                    else
                        Rwork(i+me%dls1%lewt-1) = 1.0_wp/Rwork(i+me%dls1%lewt-1)
                    endif
                enddo
            endif
        endif
        first_step = .false.
        tolsf = me%dls1%uround*dvnorm(me%dls1%n,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
        if ( tolsf<=1.0_wp ) then
            if ( (me%dls1%tn+me%dls1%h)==me%dls1%tn ) then
                me%dls1%nhnil = me%dls1%nhnil + 1
                if ( me%dls1%nhnil<=me%dls1%mxhnil ) then
                    msg = 'DLSODPK-  Warning..Internal T(=R1) and H(=R2) are '
                    call me%xerrwd(msg,50,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '      such that in the machine, T + H = T on the next step  '
                    call me%xerrwd(msg,60,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '     (H = step size). Solver will continue anyway.'
                    call me%xerrwd(msg,50,101,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                    if ( me%dls1%nhnil>=me%dls1%mxhnil ) then
                        msg = 'DLSODPK-  Above warning has been issued I1 times. '
                        call me%xerrwd(msg,50,102,0,0,0,0,0,0.0_wp,0.0_wp)
                        msg = '     It will not be issued again for this problem.'
                        call me%xerrwd(msg,50,102,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                    endif
                endif
            endif
            ! -----------------------------------------------------------------------
            !      CALL DSTODPK(NEQ,Y,YH,NYH,YH,EWT,SAVF,SAVX,ACOR,WM,IWM,f,JAC,PSOL)
            ! -----------------------------------------------------------------------
            call dstodpk(me,Neq,Y,Rwork(me%dls1%lyh),me%dls1%nyh,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt), &
                       & Rwork(me%dls1%lsavf),Rwork(me%dlpk%lsavx),                &
                       & Rwork(me%dls1%lacor),Rwork(me%dls1%lwm),Iwork(me%dls1%liwm))
            kgo = 1 - me%dls1%kflag
            select case (kgo)
            case (2)
                !  KFLAG = -1.  Error test failed repeatedly or with ABS(H) = HMIN. -----
                msg = 'DLSODPK-  At T(=R1), step size H(=R2), the error  '
                call me%xerrwd(msg,50,204,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      test failed repeatedly or with ABS(H) = HMIN'
                call me%xerrwd(msg,50,204,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -4
                call compute_imxer()
                return
            case (3)
                !  KFLAG = -2.  Convergence failed repeatedly or with ABS(H) = HMIN. ----
                msg = 'DLSODPK-  At T (=R1) and step size H (=R2), the   '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      corrector convergence failed repeatedly     '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      or with ABS(H) = HMIN   '
                call me%xerrwd(msg,30,205,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -5
                call compute_imxer()
                return
            case (4)
                !  KFLAG = -3.  Unrecoverable error from PSOL. --------------------------
                msg = 'DLSODPK-  At T (=R1) an unrecoverable error return'
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      was made from Subroutine PSOL     '
                call me%xerrwd(msg,40,205,0,0,0,0,1,me%dls1%tn,0.0_wp)
                Istate = -7
                call error_return()
                return
            case default
                ! -----------------------------------------------------------------------
                !  Block F.
                !  The following block handles the case of a successful return from the
                !  core integrator (KFLAG = 0).  Test for stop conditions.
                ! -----------------------------------------------------------------------
                me%dls1%init = 1
                select case (Itask)
                case (2)
                case (3)
                    !  ITASK = 3.  Jump to exit if TOUT was reached. ------------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                case (4)
                    !  ITASK = 4.  See if TOUT or TCRIT was reached.  Adjust H if necessary.
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) then
                        hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                        ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                        if ( .not.(ihit) ) then
                            tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                            if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                                me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                                me%dls1%jstart = -2
                            endif
                            cycle STEP
                        endif
                    else
                        call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                        T = Tout
                        call return_ok()
                        return
                    endif
                case (5)
                    !  ITASK = 5.  see if TCRIT was reached and jump to exit. ---------------
                    hmx = abs(me%dls1%tn) + abs(me%dls1%h)
                    ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
                case default
                    !  ITASK = 1.  If TOUT has been reached, interpolate. -------------------
                    if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) cycle STEP
                    call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
                    T = Tout
                    call return_ok()
                    return
                endselect
            endselect
        else
            tolsf = tolsf*2.0_wp
            if ( me%dls1%nst==0 ) then
                msg = 'DLSODPK-  At start of problem, too much accuracy  '
                call me%xerrwd(msg,50,26,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      requested for precision of machine..  See TOLSF (=R1) '
                call me%xerrwd(msg,60,26,0,0,0,0,1,tolsf,0.0_wp)
                Rwork(14) = tolsf
                call illegal_input()
                return
            else
                !  Too much accuracy requested for machine precision. -------------------
                msg = 'DLSODPK-  At T (=R1), too much accuracy requested '
                call me%xerrwd(msg,50,203,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      for precision of machine..  See TOLSF (=R2) '
                call me%xerrwd(msg,50,203,0,0,0,0,2,me%dls1%tn,tolsf)
                Rwork(14) = tolsf
                Istate = -2
                call error_return()
                return
            endif
        endif
        ! -----------------------------------------------------------------------
        !  Block G.
        !  The following block handles all successful returns from DLSODPK.
        !  If ITASK .ne. 1, Y is loaded from YH and T is set accordingly.
        !  ISTATE is set to 2, and the optional outputs are loaded into the
        !  work arrays before returning.
        ! -----------------------------------------------------------------------
        call return_at_tn()
        return
    enddo STEP

contains

    subroutine return_at_tn()   ! (label 300)
        integer :: i
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        T = me%dls1%tn
        if ( Itask==4 .or. Itask==5 ) then
            if ( ihit ) T = tcrit
        endif
        call return_ok()
    end subroutine return_at_tn

    subroutine return_ok()   ! (label 400)
        Istate = 2
        Rwork(11) = me%dls1%hu
        Rwork(12) = me%dls1%h
        Rwork(13) = me%dls1%tn
        Iwork(11) = me%dls1%nst
        Iwork(12) = me%dls1%nfe
        Iwork(13) = me%dls1%nje
        Iwork(14) = me%dls1%nqu
        Iwork(15) = me%dls1%nq
        Iwork(19) = me%dlpk%nni
        Iwork(20) = me%dlpk%nli
        Iwork(21) = me%dlpk%nps
        Iwork(22) = me%dlpk%ncfn
        Iwork(23) = me%dlpk%ncfl
    end subroutine return_ok

    subroutine compute_imxer()   ! (label 500)
        integer :: i
        big = 0.0_wp
        imxer = 1
        do i = 1, me%dls1%n
            size = abs(Rwork(i+me%dls1%lacor-1)*Rwork(i+me%dls1%lewt-1))
            if ( big<size ) then
                big = size
                imxer = i
            endif
        enddo
        Iwork(16) = imxer
        !  Set Y vector, T, and optional outputs. -------------------------------
        call error_return()
    end subroutine compute_imxer

    subroutine error_return()   ! (label 600)
        integer :: i
        do i = 1, me%dls1%n
            Y(i) = Rwork(i+me%dls1%lyh-1)
        enddo
        T = me%dls1%tn
        Rwork(11) = me%dls1%hu
        Rwork(12) = me%dls1%h
        Rwork(13) = me%dls1%tn
        Iwork(11) = me%dls1%nst
        Iwork(12) = me%dls1%nfe
        Iwork(13) = me%dls1%nje
        Iwork(14) = me%dls1%nqu
        Iwork(15) = me%dls1%nq
        Iwork(19) = me%dlpk%nni
        Iwork(20) = me%dlpk%nli
        Iwork(21) = me%dlpk%nps
        Iwork(22) = me%dlpk%ncfn
        Iwork(23) = me%dlpk%ncfl
    end subroutine error_return

    subroutine mf_illegal()   ! (label 700)
        msg = 'DLSODPK-  MF (=I1) illegal.   '
        call me%xerrwd(msg,30,8,0,1,Mf,0,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine mf_illegal

    subroutine tcrit_behind_tcur()   ! (label 800)
        msg = 'DLSODPK-  ITASK = 4 or 5 and TCRIT (=R1) behind TCUR (=R2)  '
        call me%xerrwd(msg,60,24,0,0,0,0,2,tcrit,me%dls1%tn)
        call illegal_input()
    end subroutine tcrit_behind_tcur

    subroutine tcrit_behind_tout()   ! (label 900)
        msg = 'DLSODPK-  ITASK = 4 or 5 and TCRIT (=R1) behind TOUT (=R2)  '
        call me%xerrwd(msg,60,25,0,0,0,0,2,tcrit,Tout)
        call illegal_input()
    end subroutine tcrit_behind_tout

    subroutine trouble_in_dintdy()   ! (label 1000)
        msg = 'DLSODPK-  Trouble in DINTDY. ITASK = I1, TOUT = R1'
        call me%xerrwd(msg,50,27,0,1,Itask,0,1,Tout,0.0_wp)
        !
        call illegal_input()
    end subroutine trouble_in_dintdy

    subroutine illegal_input()   ! (label 1100)
        Istate = -3
    end subroutine illegal_input

end subroutine dlsodpk

end module odepack_drivers
