!> lsodpk_solver and lsodkr_solver (the odepack module) against DLSODPK and
!! DLSODKR with the original calling sequence: the same problems and
!! settings must give exactly the same results and statistics. The problem
!! is the heat equation of heat_problem, with its Jacobi preconditioner.
module krylov_test_problems
use odepack, only: wp, ode_solver
use heat_problem, only: n, fheat, jac_heat_kr, psol_heat, g_heat
implicit none
private
public :: heat, heat_psetup, heat_psol, heat_g
contains

subroutine heat(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in) :: t, y(:)
    real(wp), intent(out) :: ydot(:)
    real(wp) :: yc(n)
    yc = y
    call fheat([n], t, yc, ydot)
end subroutine heat

subroutine heat_psetup(me, t, y, ysv, rewt, fty, v, hl0, jok, wpre, iwp, ier)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in) :: t
    real(wp), intent(inout) :: y(:)
    real(wp), intent(in) :: ysv(:), rewt(:), fty(:)
    real(wp), intent(inout) :: v(:)
    real(wp), intent(in) :: hl0
    integer, intent(in) :: jok
    real(wp), intent(inout) :: wpre(:)
    integer, intent(inout) :: iwp(:)
    integer, intent(out) :: ier
    real(wp) :: tc, ysvc(n), rewtc(n), ftyc(n)
    tc = t
    ysvc = ysv
    rewtc = rewt
    ftyc = fty
    call jac_heat_kr(fheat, [n], tc, y, ysvc, rewtc, ftyc, v, hl0, jok, wpre, iwp, ier)
end subroutine heat_psetup

subroutine heat_psol(me, t, y, fty, wk, hl0, wpre, iwp, b, lr, ier)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in) :: t, y(:), fty(:)
    real(wp), intent(inout) :: wk(:)
    real(wp), intent(in) :: hl0
    real(wp), intent(inout) :: wpre(:)
    integer, intent(inout) :: iwp(:)
    real(wp), intent(inout) :: b(:)
    integer, intent(in) :: lr
    integer, intent(out) :: ier
    real(wp) :: tc, yc(n), ftyc(n)
    tc = t
    yc = y
    ftyc = fty
    call psol_heat([n], tc, yc, ftyc, wk, hl0, wpre, iwp, b, lr, ier)
end subroutine heat_psol

subroutine heat_g(me, t, y, gout)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in) :: t, y(:)
    real(wp), intent(out) :: gout(:)
    real(wp) :: tc, yc(n)
    tc = t
    yc = y
    call g_heat([n], tc, yc, size(gout), gout)
end subroutine heat_g

end module krylov_test_problems

program test_krylov_solver
use odepack
use M_odepack, only: dlsodpk, dlsodkr
use heat_problem, only: n, jpre, y0, fheat, jac_heat, jac_heat_kr, psol_heat, g_heat
use krylov_test_problems
implicit none

integer, parameter :: ncase = 13
integer, parameter :: mfs(ncase) = [10, 11, 12, 13, 14, 19, 21, 21, 21, 22, 23, 24, 29]
integer, parameter :: jpres(ncase) = [0, 1, 2, 3, 3, 1, 0, 1, 3, 2, 3, 3, 1]
integer :: nfail = 0, k
character(len=40) :: label

do k = 1, ncase
    write (label, '(A,I0,A,I0)') 'mf = ', mfs(k), ', jpre = ', jpres(k)
    call compare('dlsodpk: '//trim(label), mfs(k), jpres(k))
    call compare('dlsodkr: '//trim(label), mfs(k), jpres(k), kr=.true.)
end do
call compare('dlsodpk: mf = 22, no preconditioner routines', 22, 0, nojac=.true.)
call compare('dlsodpk: mf = 22, MAXL, KMP, DELT, MAXORD', 22, 1, opts=.true.)
call compare('dlsodpk: mf = 21, MAXL, KMP, DELT, MAXORD', 21, 1, opts=.true.)
call compare('dlsodpk: mf = 22, one step at a time', 22, 1, steps=.true.)
call compare('dlsodkr: mf = 22, MAXL, KMP, DELT, MAXORD', 22, 1, kr=.true., opts=.true.)
call compare('dlsodkr: mf = 22, a root', 22, 1, kr=.true., roots=.true.)
call compare('dlsodkr: mf = 12, a root, one step at a time', 12, 2, kr=.true., roots=.true., steps=.true.)

if (nfail > 0) error stop 'test_krylov_solver: FAILED'
write (*, '(A)') 'test_krylov_solver: all cases passed'

contains

subroutine compare(what, mf, jp, kr, nojac, opts, steps, roots)
    character(len=*), intent(in) :: what
    integer, intent(in) :: mf, jp
    logical, intent(in), optional :: kr, nojac, opts, steps, roots
    logical :: ukr, nj, op, st, rt, same
    type(lsodpk_solver), target :: spk
    type(lsodkr_solver), target :: skr
    class(lsodpk_solver), pointer :: s
    integer, parameter :: lrw = 2000, liw = 200
    real(wp), parameter :: touts(4) = [0.01_wp, 0.03_wp, 0.1_wp, 0.3_wp]
    real(wp) :: y(n), yl(n), t, tout, rwork(lrw)
    integer :: iwork(liw), istate, istat, iopt, ng, jroot(1), nsteps, k, itask, nroots
    type(ode_stats) :: sts
    ukr = .false.; if (present(kr)) ukr = kr
    nj = .false.; if (present(nojac)) nj = nojac
    op = .false.; if (present(opts)) op = opts
    st = .false.; if (present(steps)) st = steps
    rt = .false.; if (present(roots)) rt = roots
    if (ukr) then
        s => skr
    else
        s => spk
    end if
    jpre = jp
    ng = merge(1, 0, rt)

    if (nj) then
        call s%initialize(n, heat, method=mf/10, krylov=mod(mf, 10), status=istat)
    else
        call s%initialize(n, heat, heat_psetup, heat_psol, method=mf/10, krylov=mod(mf, 10), &
                          preconditioning=jp, lwp=2*n, liwp=1, status=istat)
    end if
    if (istat /= ODE_SUCCESS) then
        call check(what//' ('//s%message()//')', .false.)
        return
    end if
    call s%set_tolerances(1.0e-6_wp, 1.0e-8_wp)
    if (op) then
        call s%set_krylov_options(maxl=3, kmp=2, delt=0.1_wp)
        call s%set_limits(max_order=3)
    end if
    if (rt) call skr%set_roots(1, heat_g)
    call s%start(0.0_wp, y0())

    rwork = 0.0_wp
    iwork = 0
    iopt = 0
    if (mod(mf, 10) >= 1) then
        if (.not. nj) then
            iwork(1) = 2*n
            iwork(2) = 1
        end if
        iwork(3) = jp
        iwork(4) = merge(0, 1, nj)
    end if
    if (op) then
        iopt = 1
        iwork(5) = 3
        iwork(8) = 3
        iwork(9) = 2
        rwork(8) = 0.1_wp
    end if
    yl = y0()
    t = 0.0_wp
    istate = 1
    jroot = 0

    same = .true.
    nroots = 0
    nsteps = merge(500, 3*size(touts), st)
    k = 1
    do while (k <= nsteps)
        if (st) then
            tout = touts(size(touts))
            call s%step(tout, y, istat)
            itask = 2
        else
            tout = touts(min(k, size(touts)))
            call s%integrate(tout, y, istat)
            itask = 1
        end if
        if (ukr) then
            call dlsodkr(fheat, [n], yl, t, tout, 1, [1.0e-6_wp], [1.0e-8_wp], itask, istate, iopt, rwork, lrw, &
                         iwork, liw, jac_heat_kr, psol_heat, mf, g_heat, ng, jroot)
        else
            call dlsodpk(fheat, [n], yl, t, tout, 1, [1.0e-6_wp], [1.0e-8_wp], itask, istate, iopt, rwork, lrw, &
                         iwork, liw, jac_heat, psol_heat, mf)
        end if
        if (st) then
            k = k + 1
            if (t >= tout) k = nsteps + 1
        else
            ! (after a root: on to the same tout)
            if (istate /= 3) k = k + 1
            if (k > size(touts)) k = nsteps + 1
        end if
        sts = s%stats()
        same = same .and. all(y == yl) .and. s%t() == t &
               .and. istat == merge(0, merge(ODE_ROOT, istate, istate == 3), istate == 2) &
               .and. sts%steps == iwork(11) .and. sts%f_evaluations == iwork(12) &
               .and. sts%jacobian_evaluations == iwork(13) .and. sts%last_step == rwork(11) &
               .and. sts%real_work == iwork(17) .and. sts%integer_work == iwork(18) &
               .and. sts%nonlinear_iterations == iwork(19) .and. sts%linear_iterations == iwork(20) &
               .and. sts%psol_calls == iwork(21) .and. sts%nonlinear_failures == iwork(22) &
               .and. sts%linear_failures == iwork(23)
        if (ukr) then
            same = same .and. sts%g_evaluations == iwork(10) .and. sts%functional_steps == iwork(24) &
                   .and. sts%jacobian_data_evaluations == iwork(25)
            if (istate == 3) same = same .and. all(skr%roots() == jroot)
            if (istat == ODE_ROOT) nroots = nroots + 1
        end if
        if (istate == 3) istate = 2
        if (istate < 0 .or. .not. same) exit
    end do
    if (rt) then
        write (*, '(A,I0,A)') '        (', nroots, ' roots)'
        same = same .and. nroots > 0
    end if
    call check(what, same .and. istate > 0)
end subroutine compare

subroutine check(what, ok)
    character(len=*), intent(in) :: what
    logical, intent(in) :: ok
    if (ok) then
        write (*, '(2A)') 'ok      ', what
    else
        write (*, '(2A)') 'FAILED  ', what
        nfail = nfail + 1
    end if
end subroutine check

end program test_krylov_solver
