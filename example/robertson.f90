!> The Robertson chemical kinetics problem (stiff), with lsode_solver.
!!
!!     y1' = -0.04 y1 + 1e4 y2 y3
!!     y2' =  0.04 y1 - 1e4 y2 y3 - 3e7 y2^2
!!     y3' =  3e7 y2^2
!!
!! from y = (1, 0, 0) at t = 0, printed at t = 0.4, 4, ..., 4e10.
program robertson
use odepack
implicit none

type(lsode_solver) :: s
type(ode_stats)    :: st
real(wp)           :: y(3), tout
integer            :: k, status

call s%initialize(3, f, jac=jac, method=ODE_BDF)
call s%set_tolerances(1.0e-4_wp, [1.0e-6_wp, 1.0e-10_wp, 1.0e-6_wp])
call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp])

tout = 0.4_wp
do k = 1, 12
    call s%integrate(tout, y, status)
    if (status /= ODE_SUCCESS) error stop s%message()
    write (*, '(A,ES11.4,A,3ES14.6)') ' At t =', tout, '   y =', y
    tout = tout*10.0_wp
end do

st = s%stats()
write (*, '(/A,I4,A,I4,A,I4)') ' No. steps =', st%steps, ',  No. f-s =', st%f_evaluations, &
    ',  No. J-s =', st%jacobian_evaluations

contains

subroutine f(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot(1) = -0.04_wp*y(1) + 1.0e4_wp*y(2)*y(3)
    ydot(3) = 3.0e7_wp*y(2)*y(2)
    ydot(2) = -ydot(1) - ydot(3)
end subroutine f

subroutine jac(me, t, y, ml, mu, pd)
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
end subroutine jac

end program robertson
