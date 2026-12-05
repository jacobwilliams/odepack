!> The linear heat equation, used by the tests of the Krylov solvers
!! (DLSODPK, DLSODKR).
!!
!! y_i' = c (y_{i-1} - 2 y_i + y_{i+1}),  i = 1..n,  y_0 = y_{n+1} = 0,
!! with c = (n+1)^2 and y_i(0) = sin(pi i/(n+1)). The initial value is an
!! eigenvector of the discrete Laplacian, so the exact solution is
!! y_i(t) = exp(lambda t) y_i(0), with lambda = -4 c sin^2(pi/(2(n+1))).
!!
!! The preconditioner is the Jacobi (diagonal) one, 1/(1 - hl0*J(i,i)).
module heat_problem
    implicit none
    private
    integer, parameter, public :: wp = kind(1.0d0)
    integer, parameter, public :: n = 20
    real(wp), parameter :: pi = acos(-1.0_wp)
    real(wp), parameter :: c = real(n + 1, wp)**2
    real(wp), parameter, public :: lambda = -4.0_wp*c*sin(pi/real(2*(n + 1), wp))**2
    integer, public :: jpre = 1       !! the preconditioner type in use
    real(wp), parameter, public :: groot_level = 0.5_wp   !! root: y(n/2) = groot_level
    public :: y0, exact, fheat, jac_heat, jac_heat_kr, psol_heat, g_heat, root_time
contains

    function y0()
        real(wp) :: y0(n)
        integer :: i
        do i = 1, n
            y0(i) = sin(pi*real(i, wp)/real(n + 1, wp))
        end do
    end function y0

    function exact(t)
        real(wp), intent(in) :: t
        real(wp) :: exact(n)
        exact = exp(lambda*t)*y0()
    end function exact

    real(wp) function root_time()
        !! when y(n/2) = groot_level
        real(wp) :: ym(n)
        ym = y0()
        root_time = log(groot_level/ym(n/2))/lambda
    end function root_time

    subroutine fheat(neq, t, y, ydot)
        integer :: neq(*)
        real(wp) :: t, y(*), ydot(*)
        integer :: i
        do i = 1, n
            ydot(i) = -2.0_wp*y(i)
            if (i > 1) ydot(i) = ydot(i) + y(i - 1)
            if (i < n) ydot(i) = ydot(i) + y(i + 1)
            ydot(i) = c*ydot(i)
        end do
    end subroutine fheat

    subroutine jac_heat(f, neq, t, y, ysv, rewt, fty, v, hl0, wp_, iwp, ier)
        !! DLSODPK: the Jacobi preconditioner
        external :: f
        integer :: neq(*), iwp(*), ier
        real(wp) :: t, y(*), ysv(*), rewt(*), fty(*), v(*), hl0, wp_(*)
        wp_(1:n) = 1.0_wp/(1.0_wp + 2.0_wp*c*hl0)
        ier = 0
    end subroutine jac_heat

    subroutine jac_heat_kr(f, neq, t, y, ysv, rewt, fty, v, hl0, jok, wp_, iwp, ier)
        !! DLSODKR: the same (nothing to save, so JOK is not needed)
        external :: f
        integer :: neq(*), jok, iwp(*), ier
        real(wp) :: t, y(*), ysv(*), rewt(*), fty(*), v(*), hl0, wp_(*)
        wp_(1:n) = 1.0_wp/(1.0_wp + 2.0_wp*c*hl0)
        ier = 0
    end subroutine jac_heat_kr

    subroutine psol_heat(neq, t, y, fty, wk, hl0, wp_, iwp, b, lr, ier)
        !! P1 = the Jacobi preconditioner, P2 = identity (JPRE = 3);
        !! or the one preconditioner used (JPRE = 1, 2, PCG/PCGS, MITER = 9)
        integer :: neq(*), iwp(*), lr, ier
        real(wp) :: t, y(*), fty(*), wk(*), hl0, wp_(*), b(*)
        ier = 0
        if (lr == 2 .and. jpre == 3) return
        b(1:n) = b(1:n)*wp_(1:n)
    end subroutine psol_heat

    subroutine g_heat(neq, t, y, ng, gout)
        integer :: neq(*), ng
        real(wp) :: t, y(*), gout(*)
        gout(1) = y(n/2) - groot_level
    end subroutine g_heat

end module heat_problem
