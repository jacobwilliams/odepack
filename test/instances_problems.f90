!> Problems for test_instances and test_threads: Robertson (stiff, DLSODE),
!! van der Pol (DLSODA) and a decaying oscillator with roots (DLSODAR).
module instances_problems
    use M_odepack, only: odepack_solver
    implicit none
    private
    integer, parameter, public :: wp = kind(1.0d0)
    integer, parameter, public :: nout = 6
    public :: run_robertson, run_vdp, run_roots
    public :: frob, jrob, fvdp, fosc, gosc, jdummy

    !> hook called from frob: lets a test run something nested in F
    procedure(), pointer, public :: inside_f => null()

contains

    subroutine frob(neq, t, y, ydot)
        integer :: neq(*)
        real(wp) :: t, y(*), ydot(*)
        ydot(1) = -0.04_wp*y(1) + 1.0e4_wp*y(2)*y(3)
        ydot(3) = 3.0e7_wp*y(2)*y(2)
        ydot(2) = -ydot(1) - ydot(3)
        if (associated(inside_f)) call inside_f()
    end subroutine frob

    subroutine jrob(neq, t, y, ml, mu, pd, nrowpd)
        integer :: neq(*), ml, mu, nrowpd
        real(wp) :: t, y(*), pd(nrowpd, *)
        pd(1, 1) = -0.04_wp
        pd(1, 2) = 1.0e4_wp*y(3)
        pd(1, 3) = 1.0e4_wp*y(2)
        pd(2, 1) = 0.04_wp
        pd(2, 3) = -pd(1, 3)
        pd(3, 2) = 6.0e7_wp*y(2)
        pd(2, 2) = -pd(1, 2) - pd(3, 2)
    end subroutine jrob

    subroutine fvdp(neq, t, y, ydot)
        integer :: neq(*)
        real(wp) :: t, y(*), ydot(*)
        ydot(1) = y(2)
        ydot(2) = 20.0_wp*(1.0_wp - y(1)**2)*y(2) - y(1)
    end subroutine fvdp

    subroutine fosc(neq, t, y, ydot)
        integer :: neq(*)
        real(wp) :: t, y(*), ydot(*)
        ydot(1) = y(2)
        ydot(2) = -y(1) - 0.1_wp*y(2)
    end subroutine fosc

    subroutine gosc(neq, t, y, ng, gout)
        integer :: neq(*), ng
        real(wp) :: t, y(*), gout(*)
        gout(1) = y(1)
        gout(2) = y(2)
    end subroutine gosc

    subroutine jdummy(neq, t, y, ml, mu, pd, nrowpd)
        integer :: neq(*), ml, mu, nrowpd
        real(wp) :: t, y(*), pd(nrowpd, *)
    end subroutine jdummy

    !> Robertson with DLSODE (MF = 21). With step > 0, only output step
    !! `step` is done, continuing from the given state (for interleaving).
    subroutine run_robertson(s, y, t, istate, rwork, iwork, out, step)
        class(odepack_solver), intent(inout) :: s
        real(wp), intent(inout) :: y(3), t, rwork(:)
        integer, intent(inout) :: istate, iwork(:)
        real(wp), intent(inout) :: out(:, :)     !! (4, nout): t, y
        integer, intent(in), optional :: step
        integer :: k, k1, k2
        real(wp) :: tout
        k1 = 1; k2 = nout
        if (present(step)) then
            k1 = step; k2 = step
        end if
        do k = k1, k2
            tout = 0.4_wp*10.0_wp**(k - 1)
            call s%dlsode(frob, [3], y, t, tout, 2, [1.0e-4_wp], [1.0e-8_wp, 1.0e-14_wp, 1.0e-6_wp], &
                          1, istate, 0, rwork, size(rwork), iwork, size(iwork), jrob, 21)
            out(:, k) = [t, y]
        end do
    end subroutine run_robertson

    !> van der Pol (mu = 20) with DLSODA (JT = 2): switches between methods
    subroutine run_vdp(s, y, t, istate, rwork, iwork, out, step)
        class(odepack_solver), intent(inout) :: s
        real(wp), intent(inout) :: y(2), t, rwork(:)
        integer, intent(inout) :: istate, iwork(:)
        real(wp), intent(inout) :: out(:, :)     !! (3, nout)
        integer, intent(in), optional :: step
        integer :: k, k1, k2
        real(wp) :: tout
        k1 = 1; k2 = nout
        if (present(step)) then
            k1 = step; k2 = step
        end if
        if (istate == 1) then
            rwork(5:10) = 0.0_wp
            iwork(5:10) = 0
            iwork(6) = 20000      ! MXSTEP: the sharp transitions need many steps
        end if
        do k = k1, k2
            tout = 10.0_wp*k
            call s%dlsoda(fvdp, [2], y, t, tout, 1, [1.0e-8_wp], [1.0e-10_wp], 1, istate, 1, &
                          rwork, size(rwork), iwork, size(iwork), jdummy, 2)
            out(:, k) = [t, y]
        end do
    end subroutine run_vdp

    !> a damped oscillator with DLSODAR, stopping at every zero of y and y'
    subroutine run_roots(s, y, t, istate, rwork, iwork, out, step)
        class(odepack_solver), intent(inout) :: s
        real(wp), intent(inout) :: y(2), t, rwork(:)
        integer, intent(inout) :: istate, iwork(:)
        real(wp), intent(inout) :: out(:, :)     !! (3, nout)
        integer, intent(in), optional :: step
        integer :: k, k1, k2, jroot(2)
        real(wp) :: tout
        k1 = 1; k2 = nout
        if (present(step)) then
            k1 = step; k2 = step
        end if
        do k = k1, k2          ! each "step" is the next root (or t = 100)
            tout = 100.0_wp
            call s%dlsodar(fosc, [2], y, t, tout, 1, [1.0e-10_wp], [1.0e-12_wp], 1, istate, 0, &
                           rwork, size(rwork), iwork, size(iwork), jdummy, 2, gosc, 2, jroot)
            if (istate == 3) istate = 2
            out(:, k) = [t, y]
        end do
    end subroutine run_roots

end module instances_problems
