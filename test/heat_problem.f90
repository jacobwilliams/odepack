!> The linear heat equation, used by the tests of the Krylov solvers
!! (DLSODPK, DLSODKR).
!!
!! y_i' = c (y_{i-1} - 2 y_i + y_{i+1}),  i = 1..n,  y_0 = y_{n+1} = 0,
!! with c = (n+1)^2 and y_i(0) = sin(pi i/(n+1)). The initial value is an
!! eigenvector of the discrete Laplacian, so the exact solution is
!! y_i(t) = exp(lambda t) y_i(0), with lambda = -4 c sin^2(pi/(2(n+1))).
!!
!! The preconditioner is the Jacobi (diagonal) one, 1/(1 - hl0*J(i,i)).
!!
!! The routines are given with the original interfaces (fheat, jac_heat,
!! jac_heat_kr, psol_heat, g_heat) and with those of the odepack module
!! (heat, heat_psetup, heat_psol, heat_g, which call the former).
module heat_problem
use odepack, only: wp, ode_solver
use odepack_callbacks, only: ode_f
implicit none
private
public                      :: wp
integer, parameter, public  :: n = 20
real(wp), parameter         :: pi = acos(-1.0_wp)
real(wp), parameter         :: c = real(n + 1, wp)**2
real(wp), parameter, public :: lambda = -4.0_wp*c*sin(pi/real(2*(n + 1), wp))**2
integer, public             :: jpre = 1             !! the preconditioner type in use
real(wp), parameter, public :: groot_level = 0.5_wp !! root: y(n/2) = groot_level
public                      :: y0, exact, fheat, jac_heat, jac_heat_kr, psol_heat, g_heat, root_time
public                      :: heat, heat_psetup, heat_psol, heat_g
contains

function y0()
    real(wp) :: y0(n)
    integer  :: i
    do i = 1, n
        y0(i) = sin(pi*real(i, wp)/real(n + 1, wp))
    end do
end function y0

function exact(t)
    real(wp), intent(in) :: t
    real(wp)             :: exact(n)
    exact = exp(lambda*t)*y0()
end function exact

real(wp) function root_time()
    !! when y(n/2) = groot_level
    real(wp) :: ym(n)
    ym = y0()
    root_time = log(groot_level/ym(n/2))/lambda
end function root_time

subroutine fheat(neq, t, y, ydot)
    integer  :: neq(*)
    real(wp) :: t, y(*), ydot(*)
    integer  :: i
    do i = 1, n
        ydot(i) = -2.0_wp*y(i)
        if (i > 1) ydot(i) = ydot(i) + y(i - 1)
        if (i < n) ydot(i) = ydot(i) + y(i + 1)
        ydot(i) = c*ydot(i)
    end do
end subroutine fheat

subroutine jac_heat(f, neq, t, y, ysv, rewt, fty, v, hl0, wp_, iwp, ier)
    !! DLSODPK: the Jacobi preconditioner
    procedure(ode_f) :: f
    integer          :: neq(*), iwp(*), ier
    real(wp)         :: t, y(*), ysv(*), rewt(*), fty(*), v(*), hl0, wp_(*)
    wp_(1:n) = 1.0_wp/(1.0_wp + 2.0_wp*c*hl0)
    ier = 0
end subroutine jac_heat

subroutine jac_heat_kr(f, neq, t, y, ysv, rewt, fty, v, hl0, jok, wp_, iwp, ier)
    !! DLSODKR: the same (nothing to save, so JOK is not needed)
    procedure(ode_f) :: f
    integer          :: neq(*), jok, iwp(*), ier
    real(wp)         :: t, y(*), ysv(*), rewt(*), fty(*), v(*), hl0, wp_(*)
    wp_(1:n) = 1.0_wp/(1.0_wp + 2.0_wp*c*hl0)
    ier = 0
end subroutine jac_heat_kr

subroutine psol_heat(neq, t, y, fty, wk, hl0, wp_, iwp, b, lr, ier)
    !! P1 = the Jacobi preconditioner, P2 = identity (JPRE = 3);
    !! or the one preconditioner used (JPRE = 1, 2, PCG/PCGS, MITER = 9)
    integer  :: neq(*), iwp(*), lr, ier
    real(wp) :: t, y(*), fty(*), wk(*), hl0, wp_(*), b(*)
    ier = 0
    if (lr == 2 .and. jpre == 3) return
    b(1:n) = b(1:n)*wp_(1:n)
end subroutine psol_heat

subroutine g_heat(neq, t, y, ng, gout)
    integer  :: neq(*), ng
    real(wp) :: t, y(*), gout(*)
    gout(1) = y(n/2) - groot_level
end subroutine g_heat

! the interfaces of the odepack module

subroutine heat(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    real(wp)                         :: yc(n)
    yc = y
    call fheat([n], t, yc, ydot)
end subroutine heat

subroutine heat_psetup(me, t, y, ysv, rewt, fty, v, hl0, jok, wpre, iwp, ier)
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
    real(wp)                         :: tc, ysvc(n), rewtc(n), ftyc(n)
    tc = t
    ysvc = ysv
    rewtc = rewt
    ftyc = fty
    call jac_heat_kr(fheat, [n], tc, y, ysvc, rewtc, ftyc, v, hl0, jok, wpre, iwp, ier)
end subroutine heat_psetup

subroutine heat_psol(me, t, y, fty, wk, hl0, wpre, iwp, b, lr, ier)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), fty(:)
    real(wp), intent(inout)          :: wk(:)
    real(wp), intent(in)             :: hl0
    real(wp), intent(inout)          :: wpre(:)
    integer, intent(inout)           :: iwp(:)
    real(wp), intent(inout)          :: b(:)
    integer, intent(in)              :: lr
    integer, intent(out)             :: ier
    real(wp)                         :: tc, yc(n), ftyc(n)
    tc = t
    yc = y
    ftyc = fty
    call psol_heat([n], tc, yc, ftyc, wk, hl0, wpre, iwp, b, lr, ier)
end subroutine heat_psol

subroutine heat_g(me, t, y, gout)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: gout(:)
    real(wp)                         :: tc, yc(n)
    tc = t
    yc = y
    call g_heat([n], tc, yc, size(gout), gout)
end subroutine heat_g

end module heat_problem
