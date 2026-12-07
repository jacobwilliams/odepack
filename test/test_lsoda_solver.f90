!> lsoda_solver and lsodar_solver (the odepack module) against DLSODA and
!! DLSODAR with the original calling sequence: the same problems and
!! settings must give exactly the same results and statistics.
module lsoda_test_problems
use odepack, only: wp, ode_solver
implicit none
private
public                     :: rob, rob_jac, vdp, heat, heat_jac, osc, rob_g, osc_g
public                     :: f_rob, j_rob, f_vdp, f_heat, j_heat, f_osc, g_rob, g_osc
integer, parameter, public :: nheat = 20
contains

! new interfaces
subroutine rob(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    call rob_rhs(y, ydot)
end subroutine rob
subroutine rob_jac(me, t, y, ml, mu, pd)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: ml, mu
    real(wp), intent(inout)          :: pd(:,:)
    call rob_jacobian(y, pd)
end subroutine rob_jac
subroutine vdp(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    call vdp_rhs(y, ydot)
end subroutine vdp
subroutine heat(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    call heat_rhs(y, ydot)
end subroutine heat
subroutine heat_jac(me, t, y, ml, mu, pd)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: ml, mu
    real(wp), intent(inout)          :: pd(:,:)
    call heat_band(y, mu, pd)
end subroutine heat_jac
subroutine osc(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot(1) = y(2)
    ydot(2) = -y(1) - 0.1_wp*y(2)
end subroutine osc
subroutine rob_g(me, t, y, gout)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: gout(:)
    gout(1) = y(1) - 1.0e-4_wp
    gout(2) = y(3) - 1.0e-2_wp
end subroutine rob_g
subroutine osc_g(me, t, y, gout)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: gout(:)
    gout(1) = y(1)
    gout(2) = y(2)
end subroutine osc_g

! the original interfaces
subroutine f_rob(neq, t, y, ydot)
    integer  :: neq(*)
    real(wp) :: t, y(*), ydot(*)
    call rob_rhs(y(1:3), ydot(1:3))
end subroutine f_rob
subroutine j_rob(neq, t, y, ml, mu, pd, nrowpd)
    integer  :: neq(*), ml, mu, nrowpd
    real(wp) :: t, y(*), pd(nrowpd,*)
    call rob_jacobian(y(1:3), pd(1:3, 1:3))
end subroutine j_rob
subroutine f_vdp(neq, t, y, ydot)
    integer  :: neq(*)
    real(wp) :: t, y(*), ydot(*)
    call vdp_rhs(y(1:2), ydot(1:2))
end subroutine f_vdp
subroutine f_heat(neq, t, y, ydot)
    integer  :: neq(*)
    real(wp) :: t, y(*), ydot(*)
    call heat_rhs(y(1:nheat), ydot(1:nheat))
end subroutine f_heat
subroutine j_heat(neq, t, y, ml, mu, pd, nrowpd)
    integer  :: neq(*), ml, mu, nrowpd
    real(wp) :: t, y(*), pd(nrowpd,*)
    call heat_band(y(1:nheat), mu, pd(1:ml + mu + 1, 1:nheat))
end subroutine j_heat
subroutine f_osc(neq, t, y, ydot)
    integer  :: neq(*)
    real(wp) :: t, y(*), ydot(*)
    ydot(1) = y(2)
    ydot(2) = -y(1) - 0.1_wp*y(2)
end subroutine f_osc
subroutine g_rob(neq, t, y, ng, gout)
    integer  :: neq(*), ng
    real(wp) :: t, y(*), gout(*)
    gout(1) = y(1) - 1.0e-4_wp
    gout(2) = y(3) - 1.0e-2_wp
end subroutine g_rob
subroutine g_osc(neq, t, y, ng, gout)
    integer  :: neq(*), ng
    real(wp) :: t, y(*), gout(*)
    gout(1) = y(1)
    gout(2) = y(2)
end subroutine g_osc

! the problems
subroutine rob_rhs(y, ydot)
    real(wp), intent(in)  :: y(:)
    real(wp), intent(out) :: ydot(:)
    ydot(1) = -0.04_wp*y(1) + 1.0e4_wp*y(2)*y(3)
    ydot(3) = 3.0e7_wp*y(2)*y(2)
    ydot(2) = -ydot(1) - ydot(3)
end subroutine rob_rhs
subroutine rob_jacobian(y, pd)
    real(wp), intent(in)    :: y(:)
    real(wp), intent(inout) :: pd(:,:)
    pd(1, 1) = -0.04_wp
    pd(1, 2) = 1.0e4_wp*y(3)
    pd(1, 3) = 1.0e4_wp*y(2)
    pd(2, 1) = 0.04_wp
    pd(2, 3) = -pd(1, 3)
    pd(3, 2) = 6.0e7_wp*y(2)
    pd(2, 2) = -pd(1, 2) - pd(3, 2)
end subroutine rob_jacobian
subroutine vdp_rhs(y, ydot)
    !! van der Pol, mu = 100: stiff in parts, so DLSODA switches methods
    real(wp), intent(in)  :: y(:)
    real(wp), intent(out) :: ydot(:)
    ydot(1) = y(2)
    ydot(2) = 100.0_wp*(1.0_wp - y(1)**2)*y(2) - y(1)
end subroutine vdp_rhs
subroutine heat_rhs(y, ydot)
    real(wp), intent(in)  :: y(:)
    real(wp), intent(out) :: ydot(:)
    real(wp)              :: c, yl, yr
    integer               :: i
    c = real(nheat + 1, wp)**2
    do i = 1, nheat
        yl = 0.0_wp
        yr = 0.0_wp
        if (i > 1) yl = y(i - 1)
        if (i < nheat) yr = y(i + 1)
        ydot(i) = c*(yl - 2.0_wp*y(i) + yr) - y(i)**2
    end do
end subroutine heat_rhs
subroutine heat_band(y, mu, pd)
    real(wp), intent(in)    :: y(:)
    integer, intent(in)     :: mu
    real(wp), intent(inout) :: pd(:,:)
    real(wp)                :: c
    integer                 :: i
    c = real(nheat + 1, wp)**2
    do i = 1, nheat
        pd(mu + 1, i) = -2.0_wp*c - 2.0_wp*y(i)
        if (i > 1) pd(mu + 2, i - 1) = c
        if (i < nheat) pd(mu, i + 1) = c
    end do
end subroutine heat_band

end module lsoda_test_problems

program test_lsoda_solver
use odepack
use odepack_legacy, only: dlsoda, dlsodar
use lsoda_test_problems
implicit none

integer :: nfail = 0

call compare('robertson, user Jacobian', 1, 1)
call compare('robertson, internal Jacobian', 1, 2)
call compare('van der Pol mu = 100 (method switches)', 2, 2)
call compare('heat, user banded Jacobian', 3, 4)
call compare('heat, internal banded Jacobian', 3, 5)
call compare('van der Pol, MXORDN = 4, MXORDS = 3, MXSTEP', 2, 2, orders=.true.)
call compare('robertson, TCRIT', 1, 1, tcrit=.true.)
call compare('van der Pol, one step at a time', 2, 2, steps=.true.)
call compare('dlsodar: robertson, a root (y3 = 0.01)', 1, 1, roots=.true.)
call compare('dlsodar: oscillator, roots of y and y''', 4, 2, roots=.true.)
call compare('dlsodar: oscillator, roots, one step at a time', 4, 2, roots=.true., steps=.true.)

if (nfail > 0) error stop 'test_lsoda_solver: FAILED'
write (*, '(A)') 'test_lsoda_solver: all cases passed'

contains

subroutine compare(what, iprob, jt, orders, tcrit, steps, roots)
    character(len=*), intent(in)  :: what
    integer, intent(in)           :: iprob, jt
    logical, intent(in), optional :: orders, tcrit, steps, roots
    logical                       :: od, tc, st, rt
    type(lsoda_solver), target    :: sa
    type(lsodar_solver), target   :: sr
    class(lsoda_solver), pointer  :: s
    integer                       :: n, k, istat, istate, itol, iopt, lrw, liw, nout, jroot(2), kind, nsteps, itask, nroots
    real(wp), allocatable         :: y0(:), y(:), yl(:), rtol(:), atol(:), rwork(:), touts(:)
    integer, allocatable          :: iwork(:)
    real(wp)                      :: t, tout
    type(ode_stats)               :: sts
    logical                       :: same
    od = .false.; if (present(orders)) od = orders
    tc = .false.; if (present(tcrit)) tc = tcrit
    st = .false.; if (present(steps)) st = steps
    rt = .false.; if (present(roots)) rt = roots
    if (rt) then
        s => sr
    else
        s => sa
    end if

    select case (iprob)
    case (1)
        n = 3
        y0 = [1.0_wp, 0.0_wp, 0.0_wp]
        rtol = [1.0e-4_wp]
        atol = [1.0e-6_wp, 1.0e-10_wp, 1.0e-6_wp]
        touts = [0.4_wp, 4.0_wp, 40.0_wp, 400.0_wp, 4000.0_wp]
    case (2)
        n = 2
        y0 = [2.0_wp, 0.0_wp]
        rtol = [1.0e-6_wp]
        atol = [1.0e-8_wp]
        touts = [20.0_wp, 60.0_wp, 100.0_wp, 140.0_wp]
    case (3)
        n = nheat
        y0 = [(sin(acos(-1.0_wp)*real(k, wp)/real(n + 1, wp)), k=1, n)]
        rtol = [1.0e-6_wp]
        atol = [1.0e-8_wp]
        touts = [0.01_wp, 0.03_wp, 0.1_wp, 0.3_wp]
    case (4)
        n = 2
        y0 = [1.0_wp, 0.0_wp]
        rtol = [1.0e-8_wp]
        atol = [1.0e-10_wp]
        touts = [5.0_wp, 10.0_wp, 15.0_wp]
    end select
    itol = merge(2, 1, size(atol) > 1)
    nout = size(touts)
    if (tc) nout = 3
    allocate (y(n), yl(n))

    kind = merge(ODE_USER_JACOBIAN, ODE_INTERNAL_JACOBIAN, jt == 1 .or. jt == 4)
    select case (iprob)
    case (1)
        call s%initialize(n, rob, jac=rob_jac, jacobian=kind, status=istat)
    case (2)
        call s%initialize(n, vdp, status=istat)
    case (3)
        call s%initialize(n, heat, jac=heat_jac, jacobian=kind, ml=1, mu=1, status=istat)
    case (4)
        call s%initialize(n, osc, status=istat)
    end select
    if (size(atol) > 1) then
        call s%set_tolerances(rtol(1), atol)
    else
        call s%set_tolerances(rtol(1), atol(1))
    end if
    if (od) then
        call s%set_max_orders(nonstiff=4, stiff=3)
        call s%set_limits(max_steps=5000)
    end if
    if (tc) call s%set_tcrit(touts(3))
    if (rt) then
        if (iprob == 1) call sr%set_roots(2, rob_g)
        if (iprob == 4) call sr%set_roots(2, osc_g)
    end if
    call s%start(0.0_wp, y0)

    lrw = 2000
    liw = 200
    allocate (rwork(lrw), iwork(liw))
    rwork = 0.0_wp
    iwork = 0
    iopt = 0
    if (iprob == 3) then
        iwork(1) = 1
        iwork(2) = 1
    end if
    if (od) then
        iopt = 1
        iwork(6) = 5000
        iwork(8) = 4
        iwork(9) = 3
    end if
    if (tc) rwork(1) = touts(3)
    yl = y0
    t = 0.0_wp
    istate = 1
    jroot = 0

    same = .true.
    nroots = 0
    nsteps = merge(400, 3*nout, st)
    k = 1
    do while (k <= nsteps)
        if (st) then
            tout = touts(size(touts))
            call s%step(tout, y, istat)
            itask = merge(5, 2, tc)
        else
            tout = touts(min(k, nout))
            call s%integrate(tout, y, istat)
            itask = merge(4, 1, tc)
        end if
        select case (iprob)
        case (1)
            if (rt) then
                call dlsodar(f_rob, [n], yl, t, tout, itol, rtol, atol, itask, istate, iopt, rwork, lrw, iwork, &
                             liw, j_rob, jt, g_rob, 2, jroot)
            else
                call dlsoda(f_rob, [n], yl, t, tout, itol, rtol, atol, itask, istate, iopt, rwork, lrw, iwork, &
                            liw, j_rob, jt)
            end if
        case (2)
            call dlsoda(f_vdp, [n], yl, t, tout, itol, rtol, atol, itask, istate, iopt, rwork, lrw, iwork, &
                        liw, j_rob, jt)
        case (3)
            call dlsoda(f_heat, [n], yl, t, tout, itol, rtol, atol, itask, istate, iopt, rwork, lrw, iwork, &
                        liw, j_heat, jt)
        case (4)
            call dlsodar(f_osc, [n], yl, t, tout, itol, rtol, atol, itask, istate, iopt, rwork, lrw, iwork, &
                         liw, j_rob, jt, g_osc, 2, jroot)
        end select
        if (st) then
            k = k + 1
            if (t >= tout) k = nsteps + 1
        else
            ! (after a root: on to the same tout)
            if (istate /= 3) k = k + 1
            if (k > nout) k = nsteps + 1
        end if
        sts = s%stats()
        same = same .and. all(y == yl) .and. s%t() == t .and. istat == merge(0, merge(ODE_ROOT, istate, istate == 3), &
                                                                             istate == 2) .and. sts%steps == iwork(11) .and. &
               sts%f_evaluations == iwork(12) &
               .and. sts%jacobian_evaluations == iwork(13) .and. sts%last_step == rwork(11) &
               .and. sts%method_used == iwork(19) .and. sts%next_method == iwork(20) .and. sts%t_switch == rwork(15)
        if (rt) then
            same = same .and. sts%g_evaluations == iwork(10)
            if (istate == 3) same = same .and. all(sr%roots() == jroot)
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
    logical, intent(in)          :: ok
    if (ok) then
        write (*, '(2A)') 'ok      ', what
    else
        write (*, '(2A)') 'FAILED  ', what
        nfail = nfail + 1
    end if
end subroutine check

end program test_lsoda_solver
