!> lsode_solver (the odepack module) against DLSODE with the original calling
!! sequence: the same problems and settings must give exactly the same
!! results and statistics.
module lsode_solver_problems
use odepack, only: wp, ode_solver
implicit none
private
public                     :: robertson, robertson_jac, heat, heat_jac, vdp
public                     :: f_rob, jac_rob, f_heat, jac_heat, f_vdp
integer, parameter, public :: nheat = 20
contains

! the problems, with the new interfaces

subroutine robertson(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot(1) = -0.04_wp*y(1) + 1.0e4_wp*y(2)*y(3)
    ydot(3) = 3.0e7_wp*y(2)*y(2)
    ydot(2) = -ydot(1) - ydot(3)
end subroutine robertson

subroutine robertson_jac(me, t, y, ml, mu, pd)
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
end subroutine robertson_jac

subroutine heat(me, t, y, ydot)
    !! diffusion with a quadratic sink (banded Jacobian, ml = mu = 1)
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
    real(wp)                         :: c
    integer                          :: i
    c = real(nheat + 1, wp)**2
    do i = 1, nheat
        pd(mu + 1, i) = -2.0_wp*c - 2.0_wp*y(i) ! (i,i)
        if (i > 1) pd(mu + 2, i - 1) = c        ! (i,i-1)
        if (i < nheat) pd(mu, i + 1) = c        ! (i,i+1)
    end do
end subroutine heat_jac

subroutine vdp(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot(1) = y(2)
    ydot(2) = (1.0_wp - y(1)**2)*y(2) - y(1)
end subroutine vdp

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

! the same, with the original interfaces

subroutine f_rob(neq, t, y, ydot)
    integer  :: neq(*)
    real(wp) :: t, y(*), ydot(*)
    ydot(1) = -0.04_wp*y(1) + 1.0e4_wp*y(2)*y(3)
    ydot(3) = 3.0e7_wp*y(2)*y(2)
    ydot(2) = -ydot(1) - ydot(3)
end subroutine f_rob

subroutine jac_rob(neq, t, y, ml, mu, pd, nrowpd)
    integer  :: neq(*), ml, mu, nrowpd
    real(wp) :: t, y(*), pd(nrowpd,*)
    pd(1, 1) = -0.04_wp
    pd(1, 2) = 1.0e4_wp*y(3)
    pd(1, 3) = 1.0e4_wp*y(2)
    pd(2, 1) = 0.04_wp
    pd(2, 3) = -pd(1, 3)
    pd(3, 2) = 6.0e7_wp*y(2)
    pd(2, 2) = -pd(1, 2) - pd(3, 2)
end subroutine jac_rob

subroutine f_heat(neq, t, y, ydot)
    integer  :: neq(*)
    real(wp) :: t, y(*), ydot(*)
    call heat_rhs(y(1:nheat), ydot(1:nheat))
end subroutine f_heat

subroutine jac_heat(neq, t, y, ml, mu, pd, nrowpd)
    integer  :: neq(*), ml, mu, nrowpd
    real(wp) :: t, y(*), pd(nrowpd,*)
    real(wp) :: c
    integer  :: i
    c = real(nheat + 1, wp)**2
    do i = 1, nheat
        pd(mu + 1, i) = -2.0_wp*c - 2.0_wp*y(i)
        if (i > 1) pd(mu + 2, i - 1) = c
        if (i < nheat) pd(mu, i + 1) = c
    end do
end subroutine jac_heat

subroutine f_vdp(neq, t, y, ydot)
    integer  :: neq(*)
    real(wp) :: t, y(*), ydot(*)
    ydot(1) = y(2)
    ydot(2) = (1.0_wp - y(1)**2)*y(2) - y(1)
end subroutine f_vdp

end module lsode_solver_problems

!> a problem with data: y' = -k y, with k in the solver (an extension of
!! lsode_solver)
module decay_problem
use odepack, only: wp, ode_solver, lsode_solver
implicit none
private
type, extends(lsode_solver), public :: decay_solver
    real(wp) :: k = 1.0_wp !! the rate
    integer  :: calls = 0  !! calls of f
end type decay_solver
public :: decay
contains
subroutine decay(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    select type (me)
    class is (decay_solver)
        me%calls = me%calls + 1
        ydot = -me%k*y
    end select
end subroutine decay
end module decay_problem

program test_lsode_solver
use odepack
use odepack_legacy, only: dlsode, dintdy
use lsode_solver_problems
use decay_problem
implicit none

integer             :: nfail = 0
real(wp), parameter :: pi = acos(-1.0_wp)

! Robertson: BDF with the user's Jacobian, an internal one, a diagonal one;
! vector tolerances
call compare('robertson, BDF, user Jacobian', 1, 21, ODE_BDF, ODE_USER_JACOBIAN)
call compare('robertson, BDF, internal Jacobian', 1, 22, ODE_BDF, ODE_INTERNAL_JACOBIAN)
call compare('robertson, BDF, diagonal Jacobian', 1, 23, ODE_BDF, ODE_DIAGONAL_JACOBIAN)
! diffusion: banded Jacobian, user and internal
call compare('heat, BDF, user banded Jacobian', 2, 24, ODE_BDF, ODE_USER_JACOBIAN, banded=.true.)
call compare('heat, BDF, internal banded Jacobian', 2, 25, ODE_BDF, ODE_INTERNAL_JACOBIAN, banded=.true.)
! van der Pol: Adams, functional iteration and Newton
call compare('van der Pol, Adams, functional iteration', 3, 10, ODE_ADAMS, ODE_FUNCTIONAL_ITERATION)
call compare('van der Pol, Adams, internal Jacobian', 3, 12, ODE_ADAMS, ODE_INTERNAL_JACOBIAN)
! the options
call compare('robertson, with TCRIT (ITASK = 4)', 1, 21, ODE_BDF, ODE_USER_JACOBIAN, tcrit=.true.)
call compare('robertson, one step at a time (ITASK = 2)', 1, 21, ODE_BDF, ODE_USER_JACOBIAN, steps=.true.)
call compare('robertson, H0, HMAX, MAXORD, MXSTEP', 1, 22, ODE_BDF, ODE_INTERNAL_JACOBIAN, options=.true.)
call compare('robertson, new tolerances after the start (ISTATE = 3)', 1, 21, ODE_BDF, ODE_USER_JACOBIAN, &
             retol=.true.)
call compare('heat, interpolate (DINTDY)', 2, 24, ODE_BDF, ODE_USER_JACOBIAN, banded=.true., interp=.true.)

call extension()
call errors()
call messages()

if (nfail > 0) error stop 'test_lsode_solver: FAILED'
write (*, '(A)') 'test_lsode_solver: all cases passed'

contains

subroutine compare(what, iprob, mf, method, jacobian, banded, tcrit, steps, options, retol, interp)
    character(len=*), intent(in)  :: what
    integer, intent(in)           :: iprob, mf, method, jacobian
    logical, intent(in), optional :: banded, tcrit, steps, options, retol, interp
    logical                       :: band, tc, st, op, rt, ip
    type(lsode_solver)            :: s
    integer                       :: n, k, istat, istate, itol, iopt, lrw, liw, iflag, nout
    real(wp), allocatable         :: y0(:), y(:), yl(:), rtol(:), atol(:), rwork(:), touts(:), dky(:), dkl(:)
    integer, allocatable          :: iwork(:)
    real(wp)                      :: t, tout
    type(ode_stats)               :: sts
    logical                       :: same
    band = .false.; if (present(banded)) band = banded
    tc = .false.; if (present(tcrit)) tc = tcrit
    st = .false.; if (present(steps)) st = steps
    op = .false.; if (present(options)) op = options
    rt = .false.; if (present(retol)) rt = retol
    ip = .false.; if (present(interp)) ip = interp

    select case (iprob)
    case (1)
        n = 3
        y0 = [1.0_wp, 0.0_wp, 0.0_wp]
        rtol = [1.0e-4_wp]
        atol = [1.0e-6_wp, 1.0e-10_wp, 1.0e-6_wp]
        touts = [0.4_wp, 4.0_wp, 40.0_wp, 400.0_wp, 4000.0_wp]
    case (2)
        n = nheat
        y0 = [(sin(pi*real(k, wp)/real(n + 1, wp)), k=1, n)]
        rtol = [1.0e-6_wp]
        atol = [1.0e-8_wp]
        touts = [0.01_wp, 0.03_wp, 0.1_wp, 0.3_wp]
    case (3)
        n = 2
        y0 = [2.0_wp, 0.0_wp]
        rtol = [1.0e-8_wp]
        atol = [1.0e-8_wp]
        touts = [1.0_wp, 2.0_wp, 4.0_wp, 7.0_wp]
    end select
    itol = merge(2, 1, size(atol) > 1)
    nout = size(touts)
    if (tc) nout = 3   ! (TOUT may not be beyond TCRIT = touts(3))
    allocate (y(n), yl(n), dky(n), dkl(n))

    ! the new interface
    select case (iprob)
    case (1)
        call s%initialize(n, robertson, jac=robertson_jac, method=method, jacobian=jacobian, status=istat)
    case (2)
        if (band) then
            call s%initialize(n, heat, jac=heat_jac, method=method, jacobian=jacobian, ml=1, mu=1, status=istat)
        else
            call s%initialize(n, heat, jac=heat_jac, method=method, jacobian=jacobian, status=istat)
        end if
    case (3)
        call s%initialize(n, vdp, method=method, jacobian=jacobian, status=istat)
    end select
    if (size(atol) > 1) then
        call s%set_tolerances(rtol(1), atol)
    else
        call s%set_tolerances(rtol(1), atol(1))
    end if
    if (op) then
        call s%set_step(h0=1.0e-6_wp, hmax=100.0_wp)
        call s%set_limits(max_order=3, max_steps=2000)
    end if
    if (tc) call s%set_tcrit(touts(3))
    call s%start(0.0_wp, y0)

    ! the original calling sequence
    lrw = 2000
    liw = 200
    allocate (rwork(lrw), iwork(liw))
    rwork = 0.0_wp
    iwork = 0
    iopt = 0
    if (band) then
        iwork(1) = 1
        iwork(2) = 1
    end if
    if (op) then
        iopt = 1
        rwork(5) = 1.0e-6_wp
        rwork(6) = 100.0_wp
        iwork(5) = 3
        iwork(6) = 2000
    end if
    if (tc) rwork(1) = touts(3)
    yl = y0
    t = 0.0_wp
    istate = 1

    same = .true.
    do k = 1, merge(60, nout, st)
        if (st) then
            tout = touts(nout)
            call s%step(tout, y, istat)
            call dlsode(f_for(iprob), [n], yl, t, tout, itol, rtol, atol, merge(5, 2, tc), istate, iopt, &
                        rwork, lrw, iwork, liw, jac_for(iprob), mf)
        else
            tout = touts(k)
            if (rt .and. k == 3) then
                ! new (tighter) tolerances after the start
                call s%set_tolerances(rtol(1)*0.1_wp, atol*0.1_wp)
                rtol = rtol*0.1_wp
                atol = atol*0.1_wp
                istate = 3
            end if
            call s%integrate(tout, y, istat)
            call dlsode(f_for(iprob), [n], yl, t, tout, itol, rtol, atol, merge(4, 1, tc), istate, iopt, &
                        rwork, lrw, iwork, liw, jac_for(iprob), mf)
        end if
        sts = s%stats()
        same = same .and. all(y == yl) .and. s%t() == t .and. istat == merge(0, istate, istate == 2) &
               .and. sts%steps == iwork(11) .and. sts%f_evaluations == iwork(12) &
               .and. sts%jacobian_evaluations == iwork(13) .and. sts%last_step == rwork(11) &
               .and. sts%next_order == iwork(15) .and. sts%real_work == iwork(17)
        if (ip) then
            ! the first derivative in the middle of the last step
            call s%interpolate(sts%tcur - 0.5_wp*sts%last_step, 1, dky, istat)
            call dintdy(rwork(13) - 0.5_wp*rwork(11), 1, rwork(21), n, dkl, iflag)
            same = same .and. all(dky == dkl) .and. istat == 0 .and. iflag == 0
        end if
        if (istate < 0 .or. .not. same) exit
    end do
    call check(what, same .and. istate > 0)
end subroutine compare

function f_for(iprob) result(p)
    integer, intent(in)       :: iprob
    procedure(f_rob), pointer :: p
    select case (iprob)
    case (1)
        p => f_rob
    case (2)
        p => f_heat
    case default
        p => f_vdp
    end select
end function f_for

function jac_for(iprob) result(p)
    integer, intent(in)         :: iprob
    procedure(jac_rob), pointer :: p
    select case (iprob)
    case (2)
        p => jac_heat
    case default
        p => jac_rob
    end select
end function jac_for

subroutine extension()
    !! problem data in an extension of the solver type
    type(decay_solver) :: s
    type(ode_stats)    :: st
    real(wp)           :: y(2)
    integer            :: istat
    s%k = 2.0_wp
    call s%initialize(2, decay, method=ODE_ADAMS, jacobian=ODE_FUNCTIONAL_ITERATION)
    call s%set_tolerances(1.0e-10_wp, 1.0e-12_wp)
    call s%start(0.0_wp, [1.0_wp, 3.0_wp])
    call s%integrate(1.0_wp, y, istat)
    st = s%stats()
    call check('extension: problem data in the solver', istat == ODE_SUCCESS .and. &
               all(abs(y - [1.0_wp, 3.0_wp]*exp(-2.0_wp)) < 1.0e-8_wp) .and. s%calls == st%f_evaluations)
end subroutine extension

subroutine errors()
    !! wrong use: a status and a message, nothing printed or stopped
    type(lsode_solver) :: s
    real(wp)           :: y(3)
    integer            :: istat
    logical            :: ok
    call s%integrate(1.0_wp, y, istat)
    ok = istat == ODE_ILLEGAL_INPUT .and. len(s%message()) > 0
    call s%initialize(3, robertson, jacobian=ODE_USER_JACOBIAN, status=istat)
    ok = ok .and. istat == ODE_ILLEGAL_INPUT    ! (no jac)
    call s%initialize(3, robertson, jac=robertson_jac, status=istat)
    call s%set_tolerances([1.0e-4_wp, 1.0e-4_wp], 1.0e-6_wp, istat)
    ok = ok .and. istat == ODE_ILLEGAL_INPUT    ! (2 tolerances for 3 equations)
    call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp], istat)
    ok = ok .and. istat == ODE_ILLEGAL_INPUT    ! (no tolerances set)
    call s%set_tolerances(1.0e-4_wp, 1.0e-6_wp)
    call s%start(0.0_wp, [1.0_wp, 0.0_wp], istat)
    ok = ok .and. istat == ODE_ILLEGAL_INPUT    ! (size of y0)
    call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp], istat)
    ok = ok .and. istat == ODE_SUCCESS
    call s%set_limits(max_steps=5)
    call s%integrate(4.0e5_wp, y, istat)
    ok = ok .and. istat == ODE_TOO_MUCH_WORK
    call s%set_limits(max_steps=0)
    call s%integrate(4.0e5_wp, y, istat)        ! (and it goes on from there)
    ok = ok .and. istat == ODE_SUCCESS .and. s%t() == 4.0e5_wp
    call check('errors: status codes', ok)
end subroutine errors

subroutine messages()
    !! the messages of ODEPACK: recorded, not printed (unless asked), and
    !! only those of the last call
    type(lsode_solver)            :: s
    real(wp)                      :: y(3)
    integer                       :: istat, u, ios
    character(len=200)            :: line
    character(len=:), allocatable :: printed
    logical                       :: ok
    call s%initialize(3, robertson, jac=robertson_jac)
    call s%set_tolerances(1.0e-4_wp, 1.0e-6_wp)
    call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp])
    call s%set_limits(max_steps=5)
    call s%integrate(4.0e5_wp, y, istat)
    ok = istat == ODE_TOO_MUCH_WORK .and. index(s%messages(), 'MXSTEP') > 0
    call s%set_limits(max_steps=0)
    call s%integrate(4.0e5_wp, y, istat)
    ok = ok .and. istat == ODE_SUCCESS .and. len(s%messages()) == 0
    call check('messages: recorded, and only those of the last call', ok)
    ! printed too, on a unit: the same text
    open (newunit=u, status='scratch', action='readwrite')
    call s%set_message_printing(.true., unit=u)
    call s%set_limits(max_steps=3)
    call s%integrate(4.0e9_wp, y, istat)
    rewind (u)
    printed = ''
    do
        read (u, '(a)', iostat=ios) line
        if (ios /= 0) exit
        if (len(printed) > 0) printed = printed//new_line('a')
        printed = printed//trim(line)
    end do
    close (u)
    ok = istat == ODE_TOO_MUCH_WORK .and. printed == s%messages() .and. len(printed) > 0
    call check('messages: printed when asked, as recorded', ok)
end subroutine messages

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

end program test_lsode_solver
