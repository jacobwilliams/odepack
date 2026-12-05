!> Regression tests for bugs found during the modernization
!! (see MODERNIZATION.md).
!!
!! 1. DRCHEK (root finding in DLSODAR and DLSODKR), from the earlier f90
!!    conversion: with ITASK = 2, 3 or 5 the end of the root search
!!    interval was never set, and with ITASK = 1 a root beyond TOUT (but
!!    inside the last step) was returned before TOUT itself.
!!    Problem: y' = -y, y(0) = 1, root of g = y - 0.5 at t = ln 2.
!! 2. DLSODPK and DLSODKR computed SQRTN = SQRT(REAL(N)) in single precision
!!    (in the original code). SQRTN and RSQRTN scale the error weights in
!!    the Krylov iterations. Checked: they are sqrt(N) and 1/sqrt(N) in
!!    double precision, with N = 20, where the two differ.
!! 3. DPREPI (DLSODIS) ignored an error from RES in the loops that compute
!!    the structure from RES calls (MOSS = 2 or 4), and went on with a
!!    half-built structure. Checked: with MF = 222 and RES returning
!!    IRES = 2 on its third call (in that loop), DLSODIS stops at once with
!!    ISTATE = -3.
module regressions_problem
    implicit none
    private
    integer, parameter, public :: wp = kind(1.0d0)
    real(wp), parameter, public :: troot = log(2.0_wp)
    public :: fdecay, gdecay, jac_dummy, jac_kr_dummy, psol_dummy, fdecay_n
    public :: res_count, adda_unit, jac_is_dummy
    integer, public :: nres = 0          !! calls of res_count
    integer, public :: res_fail_at = -1  !! res_count returns IRES = 2 at this call
contains
    subroutine fdecay(neq, t, y, ydot)
        integer :: neq(*)
        real(wp) :: t, y(*), ydot(*)
        ydot(1) = -y(1)
    end subroutine fdecay
    subroutine fdecay_n(neq, t, y, ydot)
        integer :: neq(*)
        real(wp) :: t, y(*), ydot(*)
        ydot(1:neq(1)) = -y(1:neq(1))
    end subroutine fdecay_n
    subroutine res_count(neq, t, y, s, r, ires)
        !! r = -y - s (A = I), counting the calls
        integer :: neq(*), ires
        real(wp) :: t, y(*), s(*), r(*)
        nres = nres + 1
        if (nres == res_fail_at) then
            ires = 2
            return
        end if
        r(1:neq(1)) = -y(1:neq(1))
        if (ires == -1) return
        r(1:neq(1)) = r(1:neq(1)) - s(1:neq(1))
    end subroutine res_count
    subroutine adda_unit(neq, t, y, j, ia, ja, p)
        integer :: neq(*), j, ia(*), ja(*)
        real(wp) :: t, y(*), p(*)
        p(j) = p(j) + 1.0_wp
    end subroutine adda_unit
    subroutine jac_is_dummy(neq, t, y, s, j, ia, ja, pdj)
        integer :: neq(*), j, ia(*), ja(*)
        real(wp) :: t, y(*), s(*), pdj(*)
    end subroutine jac_is_dummy
    subroutine gdecay(neq, t, y, ng, gout)
        integer :: neq(*), ng
        real(wp) :: t, y(*), gout(*)
        gout(1) = y(1) - 0.5_wp
    end subroutine gdecay
    subroutine jac_dummy(neq, t, y, ml, mu, pd, nrowpd)
        integer :: neq(*), ml, mu, nrowpd
        real(wp) :: t, y(*), pd(nrowpd, *)
        pd(1, 1) = -1.0_wp
    end subroutine jac_dummy
    subroutine jac_kr_dummy(f, neq, t, y, ysv, rewt, fty, v, hl0, jok, wp_, iwp, ier)
        external :: f
        integer :: neq(*), jok, iwp(*), ier
        real(wp) :: t, y(*), ysv(*), rewt(*), fty(*), v(*), hl0, wp_(*)
        ier = 0
    end subroutine jac_kr_dummy
    subroutine psol_dummy(neq, t, y, fty, wk, hl0, wp_, iwp, b, lr, ier)
        integer :: neq(*), iwp(*), lr, ier
        real(wp) :: t, y(*), fty(*), wk(*), hl0, wp_(*), b(*)
        ier = 0
    end subroutine psol_dummy
end module regressions_problem

program test_regressions
    use M_odepack, only: dlsodar, dlsodkr, dlsodis, odepack_solver
    use regressions_problem
    implicit none

    integer :: nfail
    nfail = 0
    call check('dlsodar')
    call check('dlsodkr')
    call check_sqrtn('dlsodpk')
    call check_sqrtn('dlsodkr')
    call check_dprepi_res_error()
    if (nfail > 0) error stop 'test_regressions: FAILED'
    write (*, '(A)') 'test_regressions: all cases passed'

contains

    subroutine integrate(solver, itask, tout, y, t, istate, rwork, iwork, jroot)
        character(len=*), intent(in) :: solver
        integer, intent(in) :: itask
        real(wp), intent(inout) :: tout, y(1), t
        integer, intent(inout) :: istate, iwork(:), jroot(1)
        real(wp), intent(inout) :: rwork(:)
        real(wp), parameter :: rtol = 1.0e-10_wp, atol = 1.0e-12_wp
        select case (solver)
        case ('dlsodar')
            call dlsodar(fdecay, [1], y, t, tout, 1, [rtol], [atol], itask, istate, 0, &
                         rwork, size(rwork), iwork, size(iwork), jac_dummy, 2, &
                         gdecay, 1, jroot)
        case ('dlsodkr')
            call dlsodkr(fdecay, [1], y, t, tout, 1, [rtol], [atol], itask, istate, 0, &
                         rwork, size(rwork), iwork, size(iwork), jac_kr_dummy, psol_dummy, 10, &
                         gdecay, 1, jroot)
        end select
    end subroutine integrate

    subroutine check_dprepi_res_error()
        !! bug 3: RES failing in DPREPI's structure loop (MOSS = 2)
        integer, parameter :: n = 3
        real(wp) :: y(n), ydoti(n), t, tout, rwork(2000)
        integer :: iwork(500), istate
        y = 1.0_wp; ydoti = -1.0_wp; t = 0.0_wp; tout = 1.0_wp
        istate = 1; rwork = 0.0_wp; iwork = 0
        nres = 0
        res_fail_at = 3
        call dlsodis(res_count, adda_unit, jac_is_dummy, [n], y, ydoti, t, tout, 1, [1.0e-6_wp], &
                     [1.0e-8_wp], 1, istate, 0, rwork, size(rwork), iwork, size(iwork), 222)
        res_fail_at = -1
        call expect('dlsodis: RES error in the structure determination stops it', &
                    istate == -3 .and. t == 0.0_wp .and. nres == 3)
    end subroutine check_dprepi_res_error

    subroutine check_sqrtn(solver)
        !! SQRTN and RSQRTN in double precision (bug 2)
        character(len=*), intent(in) :: solver
        integer, parameter :: n = 20
        type(odepack_solver) :: s
        real(wp) :: y(n), t, tout, rwork(500)
        integer :: iwork(100), istate, jroot(1)
        real(wp), parameter :: rtol = 1.0e-6_wp, atol = 1.0e-8_wp
        y = 1.0_wp; t = 0.0_wp; tout = 0.1_wp; istate = 1; rwork = 0.0_wp; iwork = 0
        select case (solver)
        case ('dlsodpk')
            call s%dlsodpk(fdecay_n, [n], y, t, tout, 1, [rtol], [atol], 1, istate, 0, &
                           rwork, size(rwork), iwork, size(iwork), jac_kr_dummy, psol_dummy, 10)
        case ('dlsodkr')
            call s%dlsodkr(fdecay_n, [n], y, t, tout, 1, [rtol], [atol], 1, istate, 0, &
                           rwork, size(rwork), iwork, size(iwork), jac_kr_dummy, psol_dummy, 10, &
                           gdecay, 1, jroot)
        end select
        call expect(solver//': SQRTN = sqrt(N) in double precision', &
                    istate == 2 .and. s%dlpk%sqrtn == sqrt(real(n, wp)) .and. &
                    s%dlpk%rsqrtn == 1.0_wp/sqrt(real(n, wp)))
    end subroutine check_sqrtn

    subroutine check(solver)
        character(len=*), intent(in) :: solver
        real(wp) :: y(1), t, tout, rwork(200)
        integer :: iwork(100), istate, jroot(1), k, nroot
        real(wp) :: tfound

        ! (a) ITASK = 1, with TOUT just before the root: TOUT must be
        !     returned first (ISTATE = 2), and then the root.
        y = 1.0_wp; t = 0.0_wp; istate = 1; rwork = 0.0_wp; iwork = 0
        tout = troot - 1.0e-3_wp
        call integrate(solver, 1, tout, y, t, istate, rwork, iwork, jroot)
        call expect(solver//' ITASK=1: stops at TOUT before the root', &
                    istate == 2 .and. t == tout)
        tout = 1.0_wp
        call integrate(solver, 1, tout, y, t, istate, rwork, iwork, jroot)
        call expect(solver//' ITASK=1: then finds the root', &
                    istate == 3 .and. abs(t - troot) < 1.0e-8_wp)

        ! (b) ITASK = 2 (one step at a time): exactly one root, at ln 2
        y = 1.0_wp; t = 0.0_wp; istate = 1; rwork = 0.0_wp; iwork = 0
        tout = 1.0_wp
        nroot = 0
        tfound = -1.0_wp
        do k = 1, 1000
            call integrate(solver, 2, tout, y, t, istate, rwork, iwork, jroot)
            if (istate < 0) exit
            if (istate == 3) then
                nroot = nroot + 1
                tfound = t
                istate = 2
            end if
            if (t >= tout) exit
        end do
        call expect(solver//' ITASK=2: one root, at ln 2', &
                    istate > 0 .and. nroot == 1 .and. abs(tfound - troot) < 1.0e-8_wp)
    end subroutine check

    subroutine expect(what, ok)
        character(len=*), intent(in) :: what
        logical, intent(in) :: ok
        if (ok) then
            write (*, '(2A)') 'ok      ', what
        else
            write (*, '(2A)') 'FAILED  ', what
            nfail = nfail + 1
        end if
    end subroutine expect

end program test_regressions
