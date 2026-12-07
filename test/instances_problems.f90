!> Problems for test_instances and test_threads: Robertson (stiff,
!! lsode_solver), van der Pol (lsoda_solver) and a decaying oscillator with
!! roots (lsodar_solver). Each has a start_ routine, and a step_ routine
!! that does output step k (step_ for k = 1..nout gives the whole run).
module instances_problems
use odepack
implicit none
private
integer, parameter, public :: nout = 6
public                     :: start_robertson, step_robertson, start_vdp, step_vdp, start_roots, step_roots

abstract interface
    subroutine hook()
    end subroutine hook
end interface
!> called from frob: lets a test run something nested in f
procedure(hook), pointer, public :: inside_f => null()

contains

subroutine frob(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot(1) = -0.04_wp*y(1) + 1.0e4_wp*y(2)*y(3)
    ydot(3) = 3.0e7_wp*y(2)*y(2)
    ydot(2) = -ydot(1) - ydot(3)
    if (associated(inside_f)) call inside_f()
end subroutine frob

subroutine jrob(me, t, y, ml, mu, pd)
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
end subroutine jrob

subroutine fvdp(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot(1) = y(2)
    ydot(2) = 20.0_wp*(1.0_wp - y(1)**2)*y(2) - y(1)
end subroutine fvdp

subroutine fosc(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot(1) = y(2)
    ydot(2) = -y(1) - 0.1_wp*y(2)
end subroutine fosc

subroutine gosc(me, t, y, gout)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: gout(:)
    gout(1) = y(1)
    gout(2) = y(2)
end subroutine gosc

!> Robertson, BDF with a user Jacobian (DLSODE, MF = 21).
subroutine start_robertson(s)
    type(lsode_solver), intent(inout) :: s
    call s%initialize(3, frob, jrob, method=ODE_BDF)
    call s%set_tolerances(1.0e-4_wp, [1.0e-8_wp, 1.0e-14_wp, 1.0e-6_wp])
    call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp])
end subroutine start_robertson

subroutine step_robertson(s, k, out)
    type(lsode_solver), intent(inout) :: s
    integer, intent(in)               :: k
    real(wp), intent(inout)           :: out(:,:) !! (4, nout): t, y
    real(wp)                          :: y(3)
    call s%integrate(0.4_wp*10.0_wp**(k - 1), y)
    out(:, k) = [s%t(), y]
end subroutine step_robertson

!> van der Pol (mu = 20), with method switching (DLSODA, JT = 2).
subroutine start_vdp(s)
    type(lsoda_solver), intent(inout) :: s
    call s%initialize(2, fvdp)
    call s%set_tolerances(1.0e-8_wp, 1.0e-10_wp)
    call s%set_limits(max_steps=20000)   ! (the sharp transitions need many steps)
    call s%start(0.0_wp, [2.0_wp, 0.0_wp])
end subroutine start_vdp

subroutine step_vdp(s, k, out)
    type(lsoda_solver), intent(inout) :: s
    integer, intent(in)               :: k
    real(wp), intent(inout)           :: out(:,:) !! (3, nout)
    real(wp)                          :: y(2)
    call s%integrate(10.0_wp*k, y)
    out(:, k) = [s%t(), y]
end subroutine step_vdp

!> A damped oscillator, stopping at every zero of y and y' (DLSODAR).
subroutine start_roots(s)
    type(lsodar_solver), intent(inout) :: s
    call s%initialize(2, fosc)
    call s%set_tolerances(1.0e-10_wp, 1.0e-12_wp)
    call s%set_roots(2, gosc)
    call s%start(0.0_wp, [1.0_wp, 0.0_wp])
end subroutine start_roots

subroutine step_roots(s, k, out)
    !! (each step is the next root, or t = 100)
    type(lsodar_solver), intent(inout) :: s
    integer, intent(in)                :: k
    real(wp), intent(inout)            :: out(:,:) !! (3, nout)
    real(wp)                           :: y(2)
    call s%integrate(100.0_wp, y)
    out(:, k) = [s%t(), y]
end subroutine step_roots

end module instances_problems
