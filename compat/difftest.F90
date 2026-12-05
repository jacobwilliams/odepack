! Differential test driver for ODEPACK.
!
! Built twice by compat/run.sh: against the original F77 code in
! compat/odepack (default), and with -DNEWLIB against the library in src/.
! Each scenario is selected by a command-line integer, 100*driver + case;
! with no argument, the program lists all the scenario numbers. Everything
! is printed at full precision so the two builds can be compared.
!
! Drivers: 1 DLSODE, 2 DLSODA, 3 DLSODAR, 4 DLSODES, 5 DLSODI, 6 DLSOIBT,
!          7 DLSODIS, 8 DLSODPK, 9 DLSODKR.
!
! Cases (see run_case for the details):
!    1-6   standard runs with the driver's six base configurations
!    7-29  tolerances, ITASK = 2..5, optional inputs, ISTATE = 3 changes,
!          DINTDY, saving/restoring the state (DSRC*), error returns,
!          failing user routines, roots, message control, abort,
!          too little work space
!   30-51  illegal input
!   52-56  ISTATE = 3 with a new method, or with a new H and order;
!          repeated convergence and error test failures
!   57     RES returning IRES = 2 or 3 at each kind of call (implicit drivers)
!   58-59  method switching in DLSODA(R): BDF above MXORDN; error at roundoff
!          with a stability-limited step (problem 6)
!   60-61  sparse drivers: RES failing during the structure determination
!          (DLSODIS); too little work space for each configuration
!   62-66  continuation calls answered from the last step, and stop-condition
!          errors; MU or MF illegal; abort on ISTATE < 0; NEQ reduced
!   67-68  DLSODA(R): work space too small for the stiff method; root
!          drivers: two roots in one step
!   71-    standard runs with further method flags (per driver)
!
! Problems: 1 Robertson chemical kinetics (stiff, 3 equations)
!           2 van der Pol, mu = 1 (nonstiff, 2 equations)
!           3 diffusion with a quadratic sink (stiff, 20 equations,
!             tridiagonal Jacobian)
!           4 van der Pol, mu = 100 (stiff in parts)
!           5 y' = -y + 1e100 sin(1e300 t) (4 equations): no step size passes
!             the error test, for repeated error test failures
!           6 y' = -1000 (y - 1), y(0) = 2 (4 equations): stiff, then constant
! For the implicit drivers (DLSODI, DLSOIBT, DLSODIS) each problem is
! written as A*dy/dt = f(t,y) with a constant diagonal A.
!
! Output lines start with a two-letter tag (R, Y, IW, RW, NC, JR, DK, ...),
! so that the results can later be told apart from the library's messages.

module difftest_mod
#ifdef NEWLIB
    use M_odepack
#endif
    implicit none

    integer, parameter :: wp = kind(1.0d0)
    integer, parameter :: nmax = 21              !! (20 + 1 for the NEQ test)
    integer, parameter :: lrwmax = 20000, liwmax = 2000
    character(len=8), parameter :: drivers(9) = [character(len=8) :: &
        'lsode', 'lsoda', 'lsodar', 'lsodes', 'lsodi', 'lsoibt', 'lsodis', 'lsodpk', 'lsodkr']

    !> state of one integration: everything passed to the driver
    type :: run_t
        character(len=8) :: drv = ''
        integer :: iprob = 1
        integer :: n = 0
        integer :: neq(1) = 0
        real(wp) :: y(nmax) = 0.0_wp
        real(wp) :: ydoti(nmax) = 0.0_wp
        real(wp) :: t = 0.0_wp
        real(wp) :: tout = 0.0_wp
        integer :: itol = 1
        real(wp) :: rtol(nmax) = 0.0_wp
        real(wp) :: atol(nmax) = 0.0_wp
        integer :: itask = 1
        integer :: istate = 1
        integer :: iopt = 0
        integer :: lrw = lrwmax
        integer :: liw = liwmax
        real(wp) :: rwork(lrwmax) = 0.0_wp
        integer :: iwork(liwmax) = 0
        integer :: mf = 0          !! MF, or JT for DLSODA and DLSODAR
        integer :: ng = 0
        integer :: jroot(4) = 0
        logical :: banded = .false.
        integer :: jpre = 0
        integer :: jacflg = 1
    end type run_t

    type(run_t) :: s                !! the current integration

    ! counters of user routine calls
    integer :: nf = 0, nj = 0, na = 0, nps = 0, ngc = 0
    ! problem settings
    real(wp) :: amass(nmax) = 0.0_wp   !! diagonal of A for the implicit drivers
    real(wp) :: groff = 0.0_wp         !! offset of the first root function
    logical :: close_roots = .false.   !! the second root function nearly equal to the first
    integer :: fail_after = -1         !! if > 0, RES, JAC or PSOL fail after so many calls
    integer :: fail_ires = 3           !! the IRES that RES returns then

#ifndef NEWLIB
    external :: dlsode, dlsoda, dlsodar, dlsodes, dlsodi, dlsoibt, dlsodis, dlsodpk, dlsodkr
    external :: dintdy, dsrcom, dsrcma, dsrcar, dsrcms, dsrcpk, dsrckr, xsetf, xsetun
#endif

contains

    !=========================================================================
    ! output

    subroutine wr(tag, x)
        character(len=*), intent(in) :: tag
        real(wp), intent(in) :: x(:)
        integer :: i
        do i = 1, size(x), 4
            write (*, '(A2,1X,4ES25.16E3)') tag, x(i:min(i + 3, size(x)))
        end do
    end subroutine wr

    subroutine wi(tag, k)
        character(len=*), intent(in) :: tag
        integer, intent(in) :: k(:)
        integer :: i
        do i = 1, size(k), 10
            write (*, '(A2,1X,10I12)') tag, k(i:min(i + 9, size(k)))
        end do
    end subroutine wi

    subroutine report()
        write (*, '(A2,1X,I4,ES25.16E3)') 'R ', s%istate, s%t
        call wr('Y ', s%y(1:s%n))
        call wi('IW', s%iwork(10:26))
        call wr('RW', s%rwork(11:15))
        call wi('NC', [nf, nj, na, nps, ngc])
        if (s%ng > 0 .and. s%istate == 3) call wi('JR', s%jroot(1:s%ng))
    end subroutine report

    !=========================================================================
    ! the problems

    subroutine rhs(n, t, y, f)
        integer, intent(in) :: n
        real(wp), intent(in) :: t, y(*)
        real(wp), intent(out) :: f(*)
        real(wp) :: c, yl, yr, mu
        integer :: i
        select case (s%iprob)
        case (1)
            f(1) = -0.04_wp*y(1) + 1.0e4_wp*y(2)*y(3)
            f(3) = 3.0e7_wp*y(2)*y(2)
            f(2) = -f(1) - f(3)
        case (2, 4)
            mu = merge(1.0_wp, 100.0_wp, s%iprob == 2)
            f(1) = y(2)
            f(2) = mu*(1.0_wp - y(1)**2)*y(2) - y(1)
        case (3)
            c = real(n + 1, wp)**2
            do i = 1, n
                yl = 0.0_wp
                yr = 0.0_wp
                if (i > 1) yl = y(i - 1)
                if (i < n) yr = y(i + 1)
                f(i) = c*(yl - 2.0_wp*y(i) + yr) - y(i)**2
            end do
        case (5)
            do i = 1, n
                f(i) = -y(i) + 1.0e100_wp*sin(1.0e300_wp*t)
            end do
        case (6)
            do i = 1, n
                f(i) = -1000.0_wp*(y(i) - 1.0_wp)
            end do
        end select
    end subroutine rhs

    subroutine dfdy(n, t, y, pd)
        !! the full Jacobian df/dy
        integer, intent(in) :: n
        real(wp), intent(in) :: t, y(*)
        real(wp), intent(out) :: pd(nmax, nmax)
        real(wp) :: c, mu
        integer :: i
        pd = 0.0_wp
        select case (s%iprob)
        case (1)
            pd(1, 1) = -0.04_wp
            pd(1, 2) = 1.0e4_wp*y(3)
            pd(1, 3) = 1.0e4_wp*y(2)
            pd(3, 2) = 6.0e7_wp*y(2)
            pd(2, 1) = 0.04_wp
            pd(2, 2) = -pd(1, 2) - pd(3, 2)
            pd(2, 3) = -pd(1, 3)
        case (2, 4)
            mu = merge(1.0_wp, 100.0_wp, s%iprob == 2)
            pd(1, 2) = 1.0_wp
            pd(2, 1) = -2.0_wp*mu*y(1)*y(2) - 1.0_wp
            pd(2, 2) = mu*(1.0_wp - y(1)**2)
        case (3)
            c = real(n + 1, wp)**2
            do i = 1, n
                pd(i, i) = -2.0_wp*c - 2.0_wp*y(i)
                if (i > 1) pd(i, i - 1) = c
                if (i < n) pd(i, i + 1) = c
            end do
        case (5)
            do i = 1, n
                pd(i, i) = -1.0_wp
            end do
        case (6)
            do i = 1, n
                pd(i, i) = -1000.0_wp
            end do
        end select
    end subroutine dfdy

    logical function nonzero(i, j)
        !! the sparsity pattern of df/dy
        integer, intent(in) :: i, j
        select case (s%iprob)
        case (3)
            nonzero = abs(i - j) <= 1
        case (5, 6)
            nonzero = i == j
        case default
            nonzero = .true.
        end select
    end function nonzero

    !=========================================================================
    ! user routines

    subroutine fcn(neq, t, y, ydot)
        integer :: neq(*)
        real(wp) :: t, y(*), ydot(*)
        nf = nf + 1
        call rhs(neq(1), t, y, ydot)
    end subroutine fcn

    subroutine jac(neq, t, y, ml, mu, pd, nrowpd)
        !! DLSODE, DLSODA, DLSODAR: full or banded df/dy
        integer :: neq(*), ml, mu, nrowpd
        real(wp) :: t, y(*), pd(nrowpd, *)
        real(wp) :: j(nmax, nmax)
        integer :: i, k, n
        nj = nj + 1
        n = neq(1)
        call dfdy(n, t, y, j)
        if (s%banded) then
            do k = 1, n
                do i = max(1, k - mu), min(n, k + ml)
                    pd(i - k + mu + 1, k) = j(i, k)
                end do
            end do
        else
            pd(1:n, 1:n) = j(1:n, 1:n)
        end if
    end subroutine jac

    subroutine jac_s(neq, t, y, k, ian, jan, pdj)
        !! DLSODES: column k of df/dy
        integer :: neq(*), k, ian(*), jan(*)
        real(wp) :: t, y(*), pdj(*)
        real(wp) :: j(nmax, nmax)
        integer :: n
        nj = nj + 1
        n = neq(1)
        call dfdy(n, t, y, j)
        pdj(1:n) = j(1:n, k)
    end subroutine jac_s

    subroutine res(neq, t, y, sv, r, ires)
        !! DLSODI, DLSOIBT, DLSODIS: r = f(t,y) - A*s
        integer :: neq(*), ires
        real(wp) :: t, y(*), sv(*), r(*)
        integer :: n
        nf = nf + 1
        n = neq(1)
        if (fail_after > 0 .and. nf > fail_after) then
            ires = fail_ires
            return
        end if
        call rhs(n, t, y, r)
        if (ires == -1) return
        r(1:n) = r(1:n) - amass(1:n)*sv(1:n)
    end subroutine res

    subroutine adda(neq, t, y, ml, mu, p, nrowp)
        !! DLSODI: add A to P (full or banded)
        integer :: neq(*), ml, mu, nrowp
        real(wp) :: t, y(*), p(nrowp, *)
        integer :: i
        na = na + 1
        do i = 1, neq(1)
            if (s%banded) then
                p(mu + 1, i) = p(mu + 1, i) + amass(i)
            else
                p(i, i) = p(i, i) + amass(i)
            end if
        end do
    end subroutine adda

    subroutine jac_i(neq, t, y, sv, ml, mu, p, nrowp)
        !! DLSODI: dr/dy (= df/dy, since A is constant)
        integer :: neq(*), ml, mu, nrowp
        real(wp) :: t, y(*), sv(*), p(nrowp, *)
        call jac(neq, t, y, ml, mu, p, nrowp)
    end subroutine jac_i

    subroutine adda_bt(neq, t, y, mb, nb, pa, pb, pc)
        !! DLSOIBT: add A to the diagonal blocks
        integer :: neq(*), mb, nb
        real(wp) :: t, y(*), pa(mb, mb, nb), pb(mb, mb, nb), pc(mb, mb, nb)
        integer :: i, k
        na = na + 1
        do k = 1, nb
            do i = 1, mb
                pa(i, i, k) = pa(i, i, k) + amass((k - 1)*mb + i)
            end do
        end do
    end subroutine adda_bt

    subroutine jac_bt(neq, t, y, sv, mb, nb, pa, pb, pc)
        !! DLSOIBT: dr/dy in block tridiagonal form
        integer :: neq(*), mb, nb
        real(wp) :: t, y(*), sv(*), pa(mb, mb, nb), pb(mb, mb, nb), pc(mb, mb, nb)
        real(wp) :: j(nmax, nmax)
        integer :: i, k, n, kr, kc, ir, jc
        nj = nj + 1
        n = neq(1)
        call dfdy(n, t, y, j)
        do k = 1, n
            do i = 1, n
                if (j(i, k) == 0.0_wp) cycle
                kr = (i - 1)/mb + 1
                kc = (k - 1)/mb + 1
                ir = i - (kr - 1)*mb
                jc = k - (kc - 1)*mb
                if (kc == kr) then
                    pa(ir, jc, kr) = j(i, k)
                else if (kc == kr + 1) then
                    pb(ir, jc, kr) = j(i, k)
                else if (kc == kr - 1) then
                    pc(ir, jc, kr) = j(i, k)
                end if
            end do
        end do
    end subroutine jac_bt

    subroutine adda_s(neq, t, y, k, ip, jp, pa)
        !! DLSODIS: add column k of A
        integer :: neq(*), k, ip(*), jp(*)
        real(wp) :: t, y(*), pa(*)
        na = na + 1
        pa(k) = pa(k) + amass(k)
    end subroutine adda_s

    subroutine jac_is(neq, t, y, sv, k, ip, jp, pdj)
        !! DLSODIS: column k of dr/dy
        integer :: neq(*), k, ip(*), jp(*)
        real(wp) :: t, y(*), sv(*), pdj(*)
        call jac_s(neq, t, y, k, ip, jp, pdj)
    end subroutine jac_is

    subroutine groot(neq, t, y, ng, gout)
        !! DLSODAR, DLSODKR: root functions
        integer :: neq(*), ng
        real(wp) :: t, y(*), gout(*)
        integer :: n
        ngc = ngc + 1
        n = neq(1)
        select case (s%iprob)
        case (1)
            gout(1) = y(1) - 1.0e-4_wp - groff
            if (ng > 1) gout(2) = y(3) - 1.0e-2_wp
        case (2, 4)
            gout(1) = y(1) - groff
            if (ng > 1) gout(2) = y(2)
        case (3)
            gout(1) = y(n/2) - 0.5_wp - groff
            if (ng > 1) gout(2) = y(1) - 0.1_wp
            if (ng > 1 .and. close_roots) gout(2) = y(n/2) - 0.5_wp - 1.0e-7_wp
        case (5)
            gout(1) = y(1) - 0.5_wp
            if (ng > 1) gout(2) = y(2) - 0.25_wp
        case (6)
            gout(1) = y(1) - 1.5_wp
            if (ng > 1) gout(2) = y(2) - 1.25_wp
        end select
    end subroutine groot

    subroutine jac_pk(f, neq, t, y, ysv, rewt, fty, v, hl0, wp_, iwp, ier)
        !! DLSODPK: Jacobi preconditioner, 1/(1 - hl0*J(i,i)) in wp(1:n)
        external :: f
        integer :: neq(*), iwp(*), ier
        real(wp) :: t, y(*), ysv(*), rewt(*), fty(*), v(*), hl0, wp_(*)
        real(wp) :: j(nmax, nmax)
        integer :: i, n
        nj = nj + 1
        n = neq(1)
        ier = 0
        if (fail_after > 0 .and. nj > fail_after) then
            ier = 1
            return
        end if
        call dfdy(n, t, y, j)
        do i = 1, n
            wp_(n + i) = j(i, i)
            wp_(i) = 1.0_wp/(1.0_wp - hl0*j(i, i))
        end do
    end subroutine jac_pk

    subroutine jac_kr(f, neq, t, y, ysv, rewt, fty, v, hl0, jok, wp_, iwp, ier)
        !! DLSODKR: as jac_pk, but reuses the saved diagonal when jok = 1
        external :: f
        integer :: neq(*), jok, iwp(*), ier
        real(wp) :: t, y(*), ysv(*), rewt(*), fty(*), v(*), hl0, wp_(*)
        real(wp) :: j(nmax, nmax)
        integer :: i, n
        nj = nj + 1
        n = neq(1)
        ier = 0
        if (fail_after > 0 .and. nj > fail_after) then
            ier = 1
            return
        end if
        if (jok == -1) then
            call dfdy(n, t, y, j)
            do i = 1, n
                wp_(n + i) = j(i, i)
            end do
        else
            na = na + 1      ! (counts the reuses)
        end if
        do i = 1, n
            wp_(i) = 1.0_wp/(1.0_wp - hl0*wp_(n + i))
        end do
    end subroutine jac_kr

    subroutine psol(neq, t, y, fty, wk, hl0, wp_, iwp, b, lr, ier)
        !! DLSODPK, DLSODKR: apply the Jacobi preconditioner.
        !! With JPRE = 3 it is P1 (LR = 1), and P2 is the identity.
        integer :: neq(*), iwp(*), lr, ier
        real(wp) :: t, y(*), fty(*), wk(*), hl0, wp_(*), b(*)
        real(wp) :: c
        integer :: n
        nps = nps + 1
        n = neq(1)
        ier = 0
        if (fail_after > 0 .and. nps > fail_after) then
            ier = -1
            return
        end if
        if (lr == 2 .and. s%jpre == 3) return
        if (s%jacflg == 0) then   ! no JAC: a constant approximation of the diagonal
            c = real(n + 1, wp)**2
            b(1:n) = b(1:n)/(1.0_wp + 2.0_wp*c*hl0)
        else
            b(1:n) = b(1:n)*wp_(1:n)
        end if
    end subroutine psol

    !=========================================================================
    ! calling the drivers

    subroutine call_solver()
        select case (s%drv)
        case ('lsode')
            call dlsode(fcn, s%neq, s%y, s%t, s%tout, s%itol, s%rtol, s%atol, s%itask, s%istate, &
                        s%iopt, s%rwork, s%lrw, s%iwork, s%liw, jac, s%mf)
        case ('lsoda')
            call dlsoda(fcn, s%neq, s%y, s%t, s%tout, s%itol, s%rtol, s%atol, s%itask, s%istate, &
                        s%iopt, s%rwork, s%lrw, s%iwork, s%liw, jac, s%mf)
        case ('lsodar')
            call dlsodar(fcn, s%neq, s%y, s%t, s%tout, s%itol, s%rtol, s%atol, s%itask, s%istate, &
                         s%iopt, s%rwork, s%lrw, s%iwork, s%liw, jac, s%mf, groot, s%ng, s%jroot)
        case ('lsodes')
            call dlsodes(fcn, s%neq, s%y, s%t, s%tout, s%itol, s%rtol, s%atol, s%itask, s%istate, &
                         s%iopt, s%rwork, s%lrw, s%iwork, s%liw, jac_s, s%mf)
        case ('lsodi')
            call dlsodi(res, adda, jac_i, s%neq, s%y, s%ydoti, s%t, s%tout, s%itol, s%rtol, s%atol, &
                        s%itask, s%istate, s%iopt, s%rwork, s%lrw, s%iwork, s%liw, s%mf)
        case ('lsoibt')
            call dlsoibt(res, adda_bt, jac_bt, s%neq, s%y, s%ydoti, s%t, s%tout, s%itol, s%rtol, &
                         s%atol, s%itask, s%istate, s%iopt, s%rwork, s%lrw, s%iwork, s%liw, s%mf)
        case ('lsodis')
            call dlsodis(res, adda_s, jac_is, s%neq, s%y, s%ydoti, s%t, s%tout, s%itol, s%rtol, &
                         s%atol, s%itask, s%istate, s%iopt, s%rwork, s%lrw, s%iwork, s%liw, s%mf)
        case ('lsodpk')
            call dlsodpk(fcn, s%neq, s%y, s%t, s%tout, s%itol, s%rtol, s%atol, s%itask, s%istate, &
                         s%iopt, s%rwork, s%lrw, s%iwork, s%liw, jac_pk, psol, s%mf)
        case ('lsodkr')
            call dlsodkr(fcn, s%neq, s%y, s%t, s%tout, s%itol, s%rtol, s%atol, s%itask, s%istate, &
                         s%iopt, s%rwork, s%lrw, s%iwork, s%liw, jac_kr, psol, s%mf, groot, s%ng, &
                         s%jroot)
        end select
    end subroutine call_solver

    subroutine save_restore(job)
        !! save (job = 1) or restore (job = 2) the library's internal state
        integer, intent(in) :: job
        real(wp), save :: rsav(300)
        integer, save :: isav(100)
        select case (s%drv)
        case ('lsode', 'lsodi', 'lsoibt')
            call dsrcom(rsav, isav, job)
        case ('lsoda')
            call dsrcma(rsav, isav, job)
        case ('lsodar')
            call dsrcar(rsav, isav, job)
        case ('lsodes', 'lsodis')
            call dsrcms(rsav, isav, job)
        case ('lsodpk')
            call dsrcpk(rsav, isav, job)
        case ('lsodkr')
            call dsrckr(rsav, isav, job)
        end select
    end subroutine save_restore

    !=========================================================================
    ! configurations

    subroutine base_config(d, k, iprob, mf, kv)
        !! configuration k of driver d: problem, MF (or JT), and kv:
        !! the block size (DLSOIBT) or JPRE + 10*(1 - JACFLG) (Krylov drivers)
        integer, intent(in) :: d, k
        integer, intent(out) :: iprob, mf, kv
        integer, parameter :: nc = 22
        integer :: c(3, nc)
        c = 0
        select case (d)
        case (1)  ! lsode
            c(:, 1:12) = reshape([1, 21, 0, 1, 22, 0, 2, 10, 0, 3, 24, 0, 3, 25, 0, 2, 11, 0, &
                                  1, 12, 0, 1, 13, 0, 3, 14, 0, 3, 15, 0, 2, 20, 0, 1, 23, 0], [3, 12])
        case (2, 3)  ! lsoda, lsodar (JT)
            c(:, 1:8) = reshape([1, 1, 0, 1, 2, 0, 2, 2, 0, 3, 4, 0, 3, 5, 0, 4, 2, 0, &
                                 4, 1, 0, 2, 1, 0], [3, 8])
        case (4)  ! lsodes
            c(:, 1:14) = reshape([1, 121, 0, 1, 222, 0, 2, 10, 0, 3, 21, 0, 3, 22, 0, 2, 111, 0, &
                                  1, 122, 0, 1, 221, 0, 2, 211, 0, 2, 212, 0, 2, 112, 0, &
                                  3, 11, 0, 3, 12, 0, 2, 20, 0], [3, 14])
        case (5)  ! lsodi
            c(:, 1:9) = reshape([1, 21, 0, 1, 22, 0, 2, 12, 0, 3, 24, 0, 3, 25, 0, 2, 11, 0, &
                                 3, 14, 0, 3, 15, 0, 1, 12, 0], [3, 9])
        case (6)  ! lsoibt (problem 3 only; kv = block size)
            c(:, 1:9) = reshape([3, 21, 2, 3, 22, 2, 3, 12, 2, 3, 21, 4, 3, 22, 4, 3, 11, 2, &
                                 3, 21, 1, 3, 22, 5, 3, 11, 10], [3, 9])
        case (7)  ! lsodis
            c(:, 1:14) = reshape([1, 121, 0, 1, 222, 0, 2, 112, 0, 3, 21, 0, 3, 22, 0, 2, 111, 0, &
                                  1, 122, 0, 1, 221, 0, 3, 321, 0, 3, 322, 0, 3, 421, 0, &
                                  3, 422, 0, 3, 11, 0, 3, 12, 0], [3, 14])
        case (8, 9)  ! lsodpk, lsodkr (kv = JPRE + 10*(1 - JACFLG))
            c(:, 1:20) = reshape([3, 21, 1, 3, 22, 1, 2, 10, 0, 3, 23, 3, 3, 24, 3, 3, 29, 1, &
                                  3, 11, 1, 3, 12, 2, 3, 13, 3, 3, 14, 3, 3, 19, 1, &
                                  3, 21, 0, 3, 21, 2, 3, 21, 3, 3, 22, 0, 3, 22, 2, 3, 22, 3, &
                                  3, 21, 11, 3, 23, 13, 1, 21, 1], [3, 20])
        end select
        iprob = c(1, k)
        mf = c(2, k)
        kv = c(3, k)
    end subroutine base_config

    integer function nconfigs(d)
        integer, intent(in) :: d
        integer :: k, iprob, mf, kv
        nconfigs = 0
        do k = 1, 22
            call base_config(d, k, iprob, mf, kv)
            if (iprob == 0) exit
            nconfigs = k
        end do
    end function nconfigs

    function touts(iprob) result(tt)
        integer, intent(in) :: iprob
        real(wp), allocatable :: tt(:)
        select case (iprob)
        case (1); tt = [0.4_wp, 4.0_wp, 40.0_wp, 400.0_wp, 4000.0_wp, 4.0e4_wp]
        case (2); tt = [1.0_wp, 2.0_wp, 4.0_wp, 7.0_wp, 10.0_wp]
        case (3); tt = [0.01_wp, 0.03_wp, 0.1_wp, 0.3_wp, 1.0_wp]
        case (4); tt = [10.0_wp, 50.0_wp, 100.0_wp, 150.0_wp, 200.0_wp]
        case (5); tt = [1.0e-3_wp, 1.0e-2_wp, 0.1_wp, 1.0_wp]
        case (6); tt = [1.0e-3_wp, 1.0e-2_wp, 0.1_wp, 1.0_wp, 10.0_wp]
        end select
    end function touts

    logical function is_implicit()
        is_implicit = any(s%drv == [character(len=8) :: 'lsodi', 'lsoibt', 'lsodis'])
    end function is_implicit

    logical function is_krylov()
        is_krylov = any(s%drv == [character(len=8) :: 'lsodpk', 'lsodkr'])
    end function is_krylov

    logical function is_lsoda()
        is_lsoda = any(s%drv == [character(len=8) :: 'lsoda', 'lsodar'])
    end function is_lsoda

    subroutine setup(d, k)
        !! start a new integration with configuration k of driver d
        integer, intent(in) :: d, k
        integer :: iprob, mf, kv
        call base_config(d, k, iprob, mf, kv)
        call setup_with(d, iprob, mf, kv)
    end subroutine setup

    subroutine setup_with(d, iprob, mf, kv)
        integer, intent(in) :: d, iprob, mf, kv
        integer :: i, n
        real(wp) :: f0(nmax)
        real(wp), parameter :: pi = acos(-1.0_wp)
        s = run_t()
        s%drv = drivers(d)
        s%iprob = iprob
        s%mf = mf
        nf = 0; nj = 0; na = 0; nps = 0; ngc = 0
        select case (iprob)
        case (1)
            n = 3
            s%y(1:3) = [1.0_wp, 0.0_wp, 0.0_wp]
            s%itol = 2
            s%rtol(1) = 1.0e-4_wp
            s%atol(1:3) = [1.0e-6_wp, 1.0e-10_wp, 1.0e-6_wp]
        case (2, 4)
            n = 2
            s%y(1:2) = [2.0_wp, 0.0_wp]
            s%itol = 1
            s%rtol(1) = 1.0e-8_wp
            s%atol(1) = 1.0e-8_wp
        case (3)
            n = 20
            do i = 1, n
                s%y(i) = sin(pi*real(i, wp)/real(n + 1, wp))
            end do
            s%itol = 1
            s%rtol(1) = 1.0e-6_wp
            s%atol(1) = 1.0e-8_wp
        case (5)
            n = 4
            s%y(1:n) = 1.0_wp
            s%itol = 1
            s%rtol(1) = 0.0_wp      ! (absolute: Y grows huge)
            s%atol(1) = 1.0e-10_wp
        case (6)
            n = 4
            s%y(1:n) = 2.0_wp
            s%itol = 1
            s%rtol(1) = 1.0e-8_wp
            s%atol(1) = 1.0e-10_wp
        end select
        s%n = n
        s%neq(1) = n
        do i = 1, nmax
            amass(i) = 1.0_wp + 0.1_wp*real(i, wp)
        end do
        groff = 0.0_wp
        close_roots = .false.
        fail_after = -1
        fail_ires = 3
        if (s%drv == 'lsodar') s%ng = 2
        if (s%drv == 'lsodkr') s%ng = 1
        select case (s%drv)
        case ('lsode', 'lsodi')
            s%banded = any(mod(mf, 10) == [4, 5])
        case ('lsoda', 'lsodar')
            s%banded = any(mf == [4, 5])
        case ('lsoibt')
            s%iwork(1) = kv
            s%iwork(2) = n/kv
        case ('lsodpk', 'lsodkr')
            s%jpre = mod(kv, 10)
            s%jacflg = 1 - kv/10
            if (mod(mf, 10) >= 1) then
                s%iwork(1) = 2*n
                s%iwork(2) = 1
                s%iwork(3) = s%jpre
                s%iwork(4) = s%jacflg
            end if
        end select
        if (s%banded) s%iwork(1:2) = 1
        call set_structure()
        if (is_implicit()) then   ! ISTATE = 1: dy/dt given
            call rhs(n, 0.0_wp, s%y, f0)
            s%ydoti(1:n) = f0(1:n)/amass(1:n)
        end if
    end subroutine setup_with

    subroutine set_structure()
        !! IA/JA (and IC/JC) in IWORK for DLSODES and DLSODIS, where needed
        integer :: moss, miter, i, j, k, n, lc
        n = s%n
        moss = s%mf/100
        miter = mod(s%mf, 10)
        if (s%drv == 'lsodes' .and. moss == 0 .and. (miter == 1 .or. miter == 2)) then
            call pattern(31, .false.)
        else if (s%drv == 'lsodis' .and. any(moss == [0, 3, 4])) then
            ! IA/JA: the (diagonal) structure of A
            do j = 1, n + 1
                s%iwork(30 + j) = j
            end do
            do k = 1, n
                s%iwork(31 + n + k) = k
            end do
            if (moss == 0) then  ! IC/JC: the structure of dr/dy
                lc = 31 + n + n
                call pattern(lc + 1, .true.)
            end if
        end if
    contains
        subroutine pattern(l0, dummy)
            !! column pointers at iwork(l0:l0+n), row indices after them
            integer, intent(in) :: l0
            logical, intent(in) :: dummy
            integer :: nz
            nz = 0
            do j = 1, n
                s%iwork(l0 + j - 1) = nz + 1
                do i = 1, n
                    if (nonzero(i, j)) then
                        nz = nz + 1
                        s%iwork(l0 + n + nz) = i
                    end if
                end do
            end do
            s%iwork(l0 + n) = nz + 1
        end subroutine pattern
    end subroutine set_structure

    !=========================================================================
    ! running

    subroutine run_to(tlist, keep_going)
        !! integrate to each of the output times, continuing past roots
        real(wp), intent(in) :: tlist(:)
        logical, intent(in), optional :: keep_going   !! continue after an error
        integer :: k, it
        do k = 1, size(tlist)
            s%tout = tlist(k)
            do it = 1, 50
                call call_solver()
                call report()
                if (s%istate == 3 .and. s%ng > 0) then
                    s%istate = 2
                    cycle
                end if
                exit
            end do
            if (s%istate < 0) then
                if (.not. present(keep_going)) return
                if (.not. keep_going) return
                s%istate = 2
            end if
        end do
    end subroutine run_to

    subroutine cont(itask, tout)
        !! one continuation call (ISTATE = 2) with this ITASK and TOUT; after
        !! an error, ISTATE is set back to 2 for the next one
        integer, intent(in) :: itask
        real(wp), intent(in) :: tout
        s%itask = itask
        s%istate = 2
        s%tout = tout
        write (*, '(A2,1X,I4,ES25.16E3)') 'CT', itask, tout
        call call_solver()
        call report()
        if (s%istate < 0) s%istate = 2
    end subroutine cont

    subroutine run_steps(tend, maxsteps)
        !! ITASK = 2: one step at a time
        real(wp), intent(in) :: tend
        integer, intent(in) :: maxsteps
        integer :: k
        s%itask = 2
        s%tout = tend
        do k = 1, maxsteps
            call call_solver()
            call report()
            if (s%istate < 0) return
            if (s%istate == 3) s%istate = 2
            if (s%t >= tend) return
        end do
    end subroutine run_steps

    subroutine set_maxord(m)
        !! the maximum order: IWORK(5), or MXORDN/MXORDS for DLSODA(R)
        integer, intent(in) :: m
        if (is_lsoda()) then
            s%iwork(8) = m
            s%iwork(9) = m
        else
            s%iwork(5) = m
        end if
    end subroutine set_maxord

    subroutine intdy_checks()
        !! DINTDY inside the last step, and its error returns
        real(wp) :: dky(nmax), tcur, hu, tq
        integer :: k, iflag, lyh, nq
        lyh = 21
        if (s%drv == 'lsodes' .or. s%drv == 'lsodis') lyh = s%iwork(22)
        tcur = s%rwork(13)
        hu = s%rwork(11)
        nq = s%iwork(14)
        do k = -1, nq + 1
            tq = tcur - 0.5_wp*hu
            dky = 0.0_wp
            call dintdy(tq, k, s%rwork(lyh), s%n, dky, iflag)
            write (*, '(A2,1X,2I4)') 'DK', k, iflag
            call wr('DK', dky(1:s%n))
        end do
        tq = tcur - 3.0_wp*hu
        call dintdy(tq, 0, s%rwork(lyh), s%n, dky, iflag)
        write (*, '(A2,1X,2I4)') 'DK', 0, iflag
        tq = tcur
        call dintdy(tq, 1, s%rwork(lyh), s%n, dky, iflag)
        write (*, '(A2,1X,2I4)') 'DK', 1, iflag
        call wr('DK', dky(1:s%n))
    end subroutine intdy_checks

    !=========================================================================
    ! the scenarios

    subroutine run_case(d, c)
        integer, intent(in) :: d, c
        real(wp), allocatable :: tt(:)
        type(run_t) :: sa
        integer :: k, iprob, mf, kv, n0

        if (c <= 6 .or. c >= 71) then
            ! standard run with a configuration
            k = c
            if (c >= 71) k = c - 64
            call setup(d, k)
            call run_to(touts(s%iprob))
            return
        end if

        call setup(d, 1)
        tt = touts(s%iprob)

        select case (c)

        case (7)  ! ITOL = 3 and 4: a different RTOL for each component
            do k = 3, 4
                call setup(d, 1)
                s%itol = k
                s%rtol(1:s%n) = [(1.0e-4_wp*(1.0_wp + 0.1_wp*real(n0, wp)), n0=1, s%n)]
                if (k == 3) s%atol(2:s%n) = 0.0_wp
                if (k == 3) s%atol(1) = 1.0e-7_wp
                if (k == 4 .and. s%iprob /= 1) s%atol(1:s%n) = 1.0e-8_wp
                call run_to(tt)
            end do

        case (8)  ! ITASK = 2: one step at a time
            call run_steps(tt(2), 400)

        case (9)  ! ITASK = 3: stop at the first mesh point at or beyond TOUT
            s%itask = 3
            call run_to(tt)

        case (10)  ! ITASK = 4: TCRIT, never stepping past it
            s%itask = 4
            s%rwork(1) = tt(3)
            call run_to(tt, keep_going=.true.)

        case (11)  ! ITASK = 5: one step at a time, up to TCRIT
            s%rwork(1) = tt(2)
            s%itask = 5
            s%tout = tt(2)
            do k = 1, 400
                call call_solver()
                call report()
                if (s%istate < 0) exit
                if (s%istate == 3) s%istate = 2
                if (s%t >= tt(2)) exit
            end do
            ! then ITASK = 4 beyond, with a new TCRIT
            s%itask = 4
            s%rwork(1) = tt(4)
            call run_to(tt(3:4))

        case (12)  ! optional inputs
            s%iopt = 1
            s%rwork(5) = 1.0e-6_wp
            s%rwork(6) = tt(size(tt))/4.0_wp
            s%rwork(7) = 1.0e-12_wp
            s%iwork(6) = 3000
            s%iwork(7) = 2
            if (is_lsoda()) then
                s%iwork(5) = 1       ! IXPR: print method switches
                s%iwork(8) = 4
                s%iwork(9) = 3
            else
                s%iwork(5) = 3
            end if
            if (s%drv == 'lsodes') s%rwork(8) = 1.0e-10_wp      ! SETH
            if (is_krylov()) then
                s%iwork(8) = 3       ! MAXL
                s%iwork(9) = 2       ! KMP
                s%rwork(8) = 0.01_wp ! DELT
            end if
            call run_to(tt)

        case (13)  ! ISTATE = 3: new tolerances and a new method flag
            call run_to(tt(1:2))
            call base_config(d, 2, iprob, mf, kv)
            if (iprob == s%iprob) s%mf = mf
            s%rtol(1) = s%rtol(1)*0.01_wp
            s%atol(1:s%n) = s%atol(1:s%n)*0.01_wp
            s%istate = 3
            call run_to(tt(3:))

        case (14)  ! ISTATE = 3: lower maximum order, HMAX, HMIN
            call run_to(tt(1:3))
            s%iopt = 1
            call set_maxord(2)
            s%rwork(6) = (tt(4) - tt(3))/50.0_wp
            s%rwork(7) = 1.0e-10_wp
            s%istate = 3
            call run_to(tt(4:4))
            s%rwork(6) = 0.0_wp
            call set_maxord(1)
            s%istate = 3
            call run_to(tt(5:))

        case (15)  ! DINTDY
            call run_steps(tt(2), 25)
            call intdy_checks()

        case (16)  ! save the state, run another problem, restore and continue
            call run_to(tt(1:2))
            call save_restore(1)
            sa = s
            write (*, '(A)') 'SV other problem'
            call setup(d, 3)
            call run_to(touts(s%iprob))
            s = sa
            call save_restore(2)
            write (*, '(A)') 'SV restored'
            call run_to(tt(3:))

        case (17)  ! too much work (MXSTEP), then continue
            s%iopt = 1
            s%iwork(6) = 10
            s%tout = tt(size(tt))
            do k = 1, 4
                call call_solver()
                call report()
                if (s%istate == 3) s%istate = 2
                if (s%istate /= -1) exit
                s%istate = 2
            end do

        case (18)  ! too much accuracy requested: at the start (ISTATE = -3),
                   ! and during the integration (-2), then continue with TOLSF
            s%rtol(1:s%n) = 1.0e-20_wp
            s%atol(1:s%n) = 1.0e-30_wp
            call run_to(tt(1:1))
            call setup(d, 1)
            call run_to(tt(1:1))
            s%rtol(1:s%n) = 1.0e-20_wp
            s%atol(1:s%n) = 1.0e-30_wp
            s%istate = 3
            call run_to(tt(2:2))
            if (s%istate == -2) then
                s%rtol(1:s%n) = s%rtol(1:s%n)*s%rwork(14)*10.0_wp
                s%atol(1:s%n) = s%atol(1:s%n)*s%rwork(14)*10.0_wp
                s%istate = 3
                call run_to(tt(2:3))
            end if

        case (19)  ! HMIN too large: repeated error test or convergence failures
            s%iopt = 1
            s%rwork(7) = tt(1)/5.0_wp
            s%rwork(5) = tt(1)/5.0_wp
            call run_to(tt)

        case (20)  ! T + H = T (MXHNIL warnings)
            s%t = 1.0e18_wp
            s%iopt = 1
            s%rwork(5) = 1.0_wp
            s%rwork(6) = 1.0_wp
            s%iwork(6) = 30
            s%iwork(7) = 3
            call run_to([1.0e18_wp + 1.0e4_wp])

        case (21)  ! TOUT = T on the first call; TOUT too close to T
            call run_to([0.0_wp])
            ! (relative to T: with T = 0 the step underflows to 0 instead)
            call setup(d, 1)
            s%t = 1.0_wp
            call run_to([nearest(1.0_wp, 1.0_wp)])

        case (22)  ! H0 of the wrong sign
            s%iopt = 1
            s%rwork(5) = -1.0e-3_wp
            call run_to(tt(1:1))
            call setup(d, 1)
            ! integrating backward from t = tt(2)
            s%t = tt(2)
            call run_to([tt(1)])

        case (23)  ! failing user routines (RES IRES = 3, JAC IER > 0, PSOL IER < 0)
            fail_after = 30
            call run_to(tt)
            if (is_krylov()) then
                call setup(d, 1)
                fail_after = 3
                nj = 0
                call run_to(tt)
            end if

        case (24)  ! implicit drivers: ISTATE = 0 (initial dy/dt computed), singular A
            if (.not. is_implicit()) then
                write (*, '(A)') 'NA'
                return
            end if
            s%istate = 0
            s%ydoti = 0.0_wp
            call run_to(tt)
            call setup(d, 1)
            s%istate = 0
            amass(1) = 0.0_wp
            call run_to(tt(1:1))

        case (25)  ! roots: at the initial point, a change of NG, ITASK = 2
            if (s%ng == 0) then
                write (*, '(A)') 'NA'
                return
            end if
            call setup(d, 3)
            tt = touts(s%iprob)
            groff = s%y(1)
            if (s%iprob == 3) groff = s%y(s%n/2) - 0.5_wp
            call run_to(tt)
            call setup(d, 3)
            s%ng = 1
            call run_to(tt(1:2))
            s%ng = 2
            s%istate = 3
            call run_to(tt(3:))
            call setup(d, 3)
            call run_steps(tt(3), 300)

        case (26)  ! message control: XSETF, XSETUN
            call xsetf(0)
            s%itol = 5
            call run_to(tt(1:1))
            call xsetf(1)
            call xsetun(6)
            call run_to(tt(1:1))

        case (27)  ! illegal input on many calls in a row: the run is stopped
            s%itol = 5
            do k = 1, 7
                call run_to(tt(1:1))
            end do
            write (*, '(A)') 'NOT STOPPED'

        case (28)  ! an error weight becomes zero during the integration
            call run_to(tt(1:1))
            s%itol = 4
            s%rtol(1:s%n) = s%rtol(1)
            s%atol(1:s%n) = 1.0e-8_wp
            s%rtol(s%n) = 0.0_wp
            s%atol(s%n) = 0.0_wp
            s%istate = 3
            call run_to(tt(2:2))

        case (29)  ! too little work space, from far too little to enough
            ! (for the sparse drivers this reaches the storage checks in
            ! the symbolic and numerical factorizations)
            ! first with far too little, to get the minimum length (LENRW)
            call setup(d, 4)
            tt = touts(s%iprob)
            s%lrw = 20
            call run_to(tt(1:1))
            n0 = s%iwork(17)
            ! then from that minimum up, in small steps
            do k = 0, 40
                call setup(d, 4)
                s%lrw = n0 + 8*k
                write (*, '(A2,1X,I6)') 'LR', s%lrw
                call run_to(tt(1:2))
            end do

        case (30:51)
            call illegal(d, c)

        case (52)  ! ISTATE = 3 with the other method (BDF <-> Adams)
            if (is_lsoda()) then
                write (*, '(A)') 'NA'
                return
            end if
            call run_to(tt(1:2))
            if (mod(s%mf/10, 10) == 2) then
                s%mf = s%mf - 10
            else
                s%mf = s%mf + 10
            end if
            s%istate = 3
            call run_to(tt(3:))

        case (53)  ! ISTATE = 3 with a new H (TCRIT inside the next step)
                   ! and a lower maximum order at the same time
            call run_to(tt(1:3))
            s%itask = 4
            s%rwork(1) = s%rwork(13) + 0.5_wp*s%rwork(12)   ! TCUR + HCUR/2
            s%iopt = 1
            call set_maxord(1)
            s%istate = 3
            call run_to([s%rwork(1)])
            s%itask = 1
            call run_to(tt(4:))

        case (54)  ! repeated corrector convergence failures (MXNCF):
                   ! functional iteration on a stiff problem, from a huge H0
            if (is_implicit()) then
                write (*, '(A)') 'NA'
                return
            end if
            if (.not. is_lsoda()) s%mf = 10
            s%iopt = 1
            s%rwork(5) = tt(size(tt))
            call run_to(tt)
            ! and with HMIN: the failures reach HMIN
            call setup(d, 1)
            tt = touts(s%iprob)
            if (.not. is_lsoda()) s%mf = 10
            s%iopt = 1
            s%rwork(5) = tt(size(tt))
            s%rwork(7) = tt(size(tt))/100.0_wp
            call run_to(tt)

        case (57)  ! implicit drivers: RES returns IRES = 2 (stop), then
                   ! IRES = 3 (try a smaller step), after 1 to 15 calls: in
                   ! the first call of a step, in PJAC, or in the iteration
            if (.not. is_implicit()) then
                write (*, '(A)') 'NA'
                return
            end if
            do kv = 2, 3
                do k = 1, 15
                    call setup(d, 1)
                    fail_after = k
                    fail_ires = kv
                    write (*, '(A2,1X,2I4)') 'FA', kv, k
                    call run_to(tt(1:2))
                end do
            end do

        case (60)  ! DLSODIS: RES fails during the structure determination,
                   ! for each MOSS = 1..4, at several calls
            if (s%drv /= 'lsodis') then
                write (*, '(A)') 'NA'
                return
            end if
            do kv = 1, nconfigs(d)
                call base_config(d, kv, iprob, mf, n0)
                if (mf/100 == 0) cycle
                do k = 1, 22
                    if (k > 6 .and. mod(k, 5) /= 0 .and. k /= 21 .and. k /= 22) cycle
                    call setup(d, kv)
                    tt = touts(s%iprob)
                    fail_after = k
                    fail_ires = 2 + mod(k, 2)
                    write (*, '(A2,1X,3I4)') 'FA', mf, k, fail_ires
                    call run_to(tt(1:1))
                end do
            end do

        case (61)  ! the sparse drivers: too little work space, for each
                   ! configuration (each way of getting the structure)
            if (s%drv /= 'lsodes' .and. s%drv /= 'lsodis') then
                write (*, '(A)') 'NA'
                return
            end if
            do kv = 1, nconfigs(d)
                call setup(d, kv)
                tt = touts(s%iprob)
                s%lrw = 20
                call run_to(tt(1:1))
                n0 = s%iwork(17)
                do k = 0, 30
                    call setup(d, kv)
                    s%lrw = n0 + 4*k
                    write (*, '(A2,1X,2I6)') 'LR', s%mf, s%lrw
                    call run_to(tt(1:1))
                end do
            end do

        case (62)  ! continuation calls answered from the last step, and the
                   ! stop-condition errors (Block D of the drivers)
            call run_to(tt(1:1))
            ! ITASK = 1, TOUT inside the last step: interpolation, no step
            call cont(1, s%t + 0.5_wp*(s%rwork(13) - s%t))
            ! ITASK = 3, TOUT reached: return at TCUR
            call cont(3, s%t)
            ! ITASK = 3, TOUT behind TCUR - HU: error
            call cont(3, s%rwork(13) - 3.0_wp*s%rwork(11))
            ! ITASK = 4: TOUT inside the last step: interpolation
            s%rwork(1) = s%rwork(13) + 10.0_wp*s%rwork(12)
            call cont(4, s%rwork(13) - 0.5_wp*s%rwork(11))
            ! ITASK = 4: TOUT far behind: DINTDY fails
            s%rwork(1) = s%rwork(13) + 10.0_wp*s%rwork(12)
            call cont(4, s%rwork(13) - 3.0_wp*s%rwork(11))
            ! ITASK = 4 and 5: TCRIT behind TCUR: error
            s%rwork(1) = s%rwork(13) - 0.5_wp*s%rwork(11)
            call cont(4, s%rwork(13) + s%rwork(12))
            call cont(5, s%rwork(13) + s%rwork(12))
            ! ITASK = 5: TCRIT = TCUR (hit): return at TCUR
            s%rwork(1) = s%rwork(13)
            call cont(5, s%rwork(13) + s%rwork(12))

        case (63)  ! MU illegal (banded configuration)
            call setup(d, 4)
            tt = touts(s%iprob)
            s%iwork(2) = -1
            call run_to(tt(1:1))

        case (64)  ! MF with an illegal iteration digit
            s%mf = (s%mf/10)*10 + 7
            call run_to(tt(1:1))

        case (65)  ! the first call with ISTATE < 0: the run is aborted
            s%istate = -1
            call run_to(tt(1:1))
            write (*, '(A)') 'NOT STOPPED'

        case (66)  ! ISTATE = 3 with NEQ reduced
            call run_to(tt(1:1))
            s%neq(1) = s%n - 1
            s%istate = 3
            call run_to(tt(2:2))

        case (67)  ! DLSODA(R): work space enough for the nonstiff method,
                   ! not for the stiff one (a warning, then ISTATE = -7 at the
                   ! switch); MXORDS < 0
            if (.not. is_lsoda()) then
                write (*, '(A)') 'NA'
                return
            end if
            call setup_with(d, 3, 2, 0)
            s%lrw = 400
            call run_to(touts(3))
            call setup_with(d, 3, 2, 0)
            s%liw = 25
            call run_to(touts(3))
            call setup(d, 1)
            s%iopt = 1
            s%iwork(9) = -1
            call run_to(tt(1:1))

        case (68)  ! root finding drivers: two roots in the same step, the
                   ! second found at the start of the next call; with
                   ! ITASK = 1, 2 and 5
            if (s%drv /= 'lsodar' .and. s%drv /= 'lsodkr') then
                write (*, '(A)') 'NA'
                return
            end if
            do k = 1, 3
                call setup(d, 4)
                tt = touts(s%iprob)
                s%ng = 2
                close_roots = .true.
                if (k == 1) then
                    call run_to(tt)
                else if (k == 2) then
                    call run_steps(tt(3), 300)
                else
                    s%rwork(1) = tt(3)
                    s%itask = 5
                    s%tout = tt(3)
                    do n0 = 1, 300
                        call call_solver()
                        call report()
                        if (s%istate < 0) exit
                        if (s%istate == 3) s%istate = 2
                        if (s%t >= tt(3)) exit
                    end do
                end if
            end do

        case (55, 56)  ! repeated error test failures (problem 5); with
                       ! HMIN (56), until the step size is HMIN
            call base_config(d, 1, iprob, mf, kv)
            if (s%drv == 'lsoibt') kv = 1
            call setup_with(d, 5, mf, kv)
            s%iopt = 1
            s%rwork(5) = 1.0_wp
            ! (DLSODA starts with functional iteration, and the Krylov
            ! iterations do not converge on this problem either, unless H0 is
            ! small; then the error test can fail)
            if (is_lsoda() .or. is_krylov()) s%rwork(5) = 1.0e-3_wp
            if (c == 56) s%rwork(7) = 1.0e-3_wp
            if (c == 56 .and. (is_lsoda() .or. is_krylov())) s%rwork(7) = 1.0e-9_wp
            call run_to(touts(5))

        case (58)  ! DLSODA(R): switching between the methods with
                   ! MXORDN = 1, so that BDF is at a higher order than Adams
            if (.not. is_lsoda()) then
                write (*, '(A)') 'NA'
                return
            end if
            call setup_with(d, 4, 2, 0)
            s%iopt = 1
            s%iwork(5) = 1       ! (IXPR: print the method switches)
            s%iwork(6) = 50000   ! (MXSTEP: Adams at order 1 needs many steps)
            s%iwork(8) = 1
            call run_to(touts(4))

        case (59)  ! problem 6: a stiff problem that settles on a constant:
                   ! (for DLSODA) the error is at roundoff level, with the
                   ! step limited by stability
            call base_config(d, 1, iprob, mf, kv)
            if (s%drv == 'lsoibt') kv = 1
            call setup_with(d, 6, mf, kv)
            call run_to(touts(6))

        case default
            write (*, '(A)') 'NA'
        end select
    end subroutine run_case

    subroutine illegal(d, c)
        !! illegal input: one error per case
        integer, intent(in) :: d, c
        real(wp), allocatable :: tt(:)
        tt = touts(s%iprob)
        select case (c)
        case (30); s%neq(1) = 0
        case (31); s%itask = 6
        case (32); s%istate = 7
        case (33); s%itol = 5
        case (34); s%iopt = 2
        case (35); s%mf = 99
        case (36)  ! bad band, block or preconditioner sizes
            call setup(d, 4)
            tt = touts(s%iprob)
            s%iwork(1) = -1
        case (37)
            s%iopt = 1
            s%iwork(5) = -1
            if (is_lsoda()) s%iwork(5) = 5
        case (38); s%iopt = 1; s%iwork(6) = -1
        case (39); s%iopt = 1; s%iwork(7) = -1
        case (40); s%iopt = 1; s%rwork(6) = -1.0_wp
        case (41); s%iopt = 1; s%rwork(7) = -1.0_wp
        case (42); s%rtol(1) = -1.0_wp
        case (43); s%atol(1) = -1.0_wp
        case (44); s%lrw = 20
        case (45); s%liw = 10
        case (46); s%itask = 4; s%rwork(1) = tt(1)/2.0_wp
        case (47); s%itol = 1; s%rtol(1) = 0.0_wp; s%atol(1) = 0.0_wp
        case (48)  ! NEQ increased on a continuation call
            call run_to(tt(1:1))
            s%neq(1) = s%n + 1
            s%istate = 3
        case (49); s%istate = 2
        case (50)  ! TOUT behind T, beyond the last step
            call run_to(tt(1:3))
        case (51)  ! driver-specific inputs
            if (is_lsoda()) then
                s%iopt = 1
                s%iwork(8) = -1
            else if (s%drv == 'lsodar') then
                s%ng = -1
            else if (is_krylov()) then
                s%iopt = 1
                s%iwork(8) = -1
            else if (s%drv == 'lsoibt') then
                s%iwork(2) = 3
            else
                write (*, '(A)') 'NA'
                return
            end if
        end select
        if (c == 50) then
            call run_to(tt(1:1))
        else
            call run_to(tt(1:2))
        end if
    end subroutine illegal

end module difftest_mod

program difftest
    use difftest_mod
    implicit none
    character(len=32) :: arg
    integer :: id, d, c
    if (command_argument_count() < 1) then
        ! list the scenarios
        do d = 1, 9
            do c = 1, 29
                write (*, '(I0)') 100*d + c
            end do
            do c = 30, 68
                write (*, '(I0)') 100*d + c
            end do
            do c = 71, 64 + nconfigs(d)
                write (*, '(I0)') 100*d + c
            end do
        end do
        stop
    end if
    call get_command_argument(1, arg)
    read (arg, *) id
    d = id/100
    c = mod(id, 100)
    write (*, '(A,I0,2A)') 'scenario ', id, ' ', trim(drivers(d))
    call run_case(d, c)
end program difftest
