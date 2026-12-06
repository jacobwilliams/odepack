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
    class(odepack_solver), intent(inout) :: me   !! the solver state
    real(wp), intent(in) :: t
    integer, intent(in) :: k
    integer, intent(in) :: nyh
    real(wp), intent(in) :: yh(nyh,*)
    real(wp), intent(inout) :: dky(*)
    integer, intent(inout) :: iflag
    call dintdy(me, t, k, yh, nyh, dky, iflag)
end subroutine solver_dintdy

!-----------------------------------------------------------------------
!> DLSODE for this solver (the original calling sequence).
recursive subroutine solver_dlsode(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,mf)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    procedure(ode_f) :: f
    procedure(ode_jac) :: jac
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

!-----------------------------------------------------------------------
!> DLSODA for this solver (the original calling sequence).
recursive subroutine solver_dlsoda(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,jt)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    procedure(ode_f) :: f
    procedure(ode_jac) :: jac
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

!-----------------------------------------------------------------------
!> DLSODAR for this solver (the original calling sequence).
recursive subroutine solver_dlsodar(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,jt,g,ng,jroot)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    procedure(ode_f) :: f
    procedure(ode_jac) :: jac
    procedure(ode_g) :: g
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

!-----------------------------------------------------------------------
!> DLSODES for this solver (the original calling sequence).
recursive subroutine solver_dlsodes(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,mf)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    procedure(ode_f) :: f
    procedure(lsodes_jac) :: jac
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

!-----------------------------------------------------------------------
!> DLSODI for this solver (the original calling sequence).
recursive subroutine solver_dlsodi(me, res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    procedure(ode_res) :: res
    procedure(lsodi_adda) :: adda
    procedure(lsodi_jac) :: jac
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

!-----------------------------------------------------------------------
!> DLSODIS for this solver (the original calling sequence).
recursive subroutine solver_dlsodis(me, res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    procedure(ode_res) :: res
    procedure(lsodis_adda) :: adda
    procedure(lsodis_jac) :: jac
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

!-----------------------------------------------------------------------
!> DLSOIBT for this solver (the original calling sequence).
recursive subroutine solver_dlsoibt(me, res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    procedure(ode_res) :: res
    procedure(lsoibt_adda) :: adda
    procedure(lsoibt_jac) :: jac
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

!-----------------------------------------------------------------------
!> DLSODPK for this solver (the original calling sequence).
recursive subroutine solver_dlsodpk(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,psol,mf)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    procedure(ode_f) :: f
    procedure(lsodpk_jac) :: jac
    procedure(krylov_psol) :: psol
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

!-----------------------------------------------------------------------
!> DLSODKR for this solver (the original calling sequence).
recursive subroutine solver_dlsodkr(me, f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,psol,mf,g,ng,jroot)
    class(odepack_solver), intent(inout) :: me   !! the solver state
    procedure(ode_f) :: f
    procedure(lsodkr_jac) :: jac
    procedure(krylov_psol) :: psol
    procedure(ode_g) :: g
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

end module odepack_drivers
