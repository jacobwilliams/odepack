!> lsodes_solver (the odepack module) against DLSODES with the original
!! calling sequence: the same problems and settings must give exactly the
!! same results and statistics.
module lsodes_test_problems
use odepack, only: wp, ode_solver
implicit none
private
public                     :: heat, heat_jac, rob, rob_jac, f_heat, j_heat, f_rob, j_rob, heat_structure
integer, parameter, public :: nheat = 20
contains

! new interfaces
subroutine heat(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    call heat_rhs(y, ydot)
end subroutine heat
subroutine heat_jac(me, t, y, j, pdj)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: j
    real(wp), intent(inout)          :: pdj(:)
    call heat_column(y, j, pdj)
end subroutine heat_jac
subroutine rob(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    call rob_rhs(y, ydot)
end subroutine rob
subroutine rob_jac(me, t, y, j, pdj)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: j
    real(wp), intent(inout)          :: pdj(:)
    call rob_column(y, j, pdj)
end subroutine rob_jac

! the original interfaces
subroutine f_heat(neq, t, y, ydot)
    integer  :: neq(*)
    real(wp) :: t, y(*), ydot(*)
    call heat_rhs(y(1:nheat), ydot(1:nheat))
end subroutine f_heat
subroutine j_heat(neq, t, y, j, ian, jan, pdj)
    integer  :: neq(*), j, ian(*), jan(*)
    real(wp) :: t, y(*), pdj(*)
    call heat_column(y(1:nheat), j, pdj(1:nheat))
end subroutine j_heat
subroutine f_rob(neq, t, y, ydot)
    integer  :: neq(*)
    real(wp) :: t, y(*), ydot(*)
    call rob_rhs(y(1:3), ydot(1:3))
end subroutine f_rob
subroutine j_rob(neq, t, y, j, ian, jan, pdj)
    integer  :: neq(*), j, ian(*), jan(*)
    real(wp) :: t, y(*), pdj(*)
    call rob_column(y(1:3), j, pdj(1:3))
end subroutine j_rob

! the problems
subroutine heat_rhs(y, ydot)
    !! a nonlinear heat equation (tridiagonal Jacobian)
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
subroutine heat_column(y, j, pdj)
    real(wp), intent(in)    :: y(:)
    integer, intent(in)     :: j
    real(wp), intent(inout) :: pdj(:)
    real(wp)                :: c
    c = real(nheat + 1, wp)**2
    pdj(j) = -2.0_wp*c - 2.0_wp*y(j)
    if (j > 1) pdj(j - 1) = c
    if (j < nheat) pdj(j + 1) = c
end subroutine heat_column
subroutine heat_structure(ia, ja)
    !! the tridiagonal structure, by columns
    integer, allocatable, intent(out) :: ia(:), ja(:)
    integer                           :: j, i
    allocate (ia(nheat + 1), ja(0))
    ia(1) = 1
    do j = 1, nheat
        do i = max(1, j - 1), min(nheat, j + 1)
            ja = [ja, i]
        end do
        ia(j + 1) = size(ja) + 1
    end do
end subroutine heat_structure
subroutine rob_rhs(y, ydot)
    real(wp), intent(in)  :: y(:)
    real(wp), intent(out) :: ydot(:)
    ydot(1) = -0.04_wp*y(1) + 1.0e4_wp*y(2)*y(3)
    ydot(3) = 3.0e7_wp*y(2)*y(2)
    ydot(2) = -ydot(1) - ydot(3)
end subroutine rob_rhs
subroutine rob_column(y, j, pdj)
    real(wp), intent(in)    :: y(:)
    integer, intent(in)     :: j
    real(wp), intent(inout) :: pdj(:)
    select case (j)
    case (1)
        pdj(1) = -0.04_wp
        pdj(2) = 0.04_wp
    case (2)
        pdj(1) = 1.0e4_wp*y(3)
        pdj(3) = 6.0e7_wp*y(2)
        pdj(2) = -pdj(1) - pdj(3)
    case (3)
        pdj(1) = 1.0e4_wp*y(2)
        pdj(2) = -pdj(1)
    end select
end subroutine rob_column

end module lsodes_test_problems

program test_lsodes_solver
use odepack
use odepack_legacy, only: dlsodes
use lsodes_test_problems
implicit none

integer :: nfail = 0

call compare('heat, given structure, user Jacobian', 1, 21)
call compare('heat, given structure, internal Jacobian', 1, 22)
call compare('heat, structure from jac, user Jacobian', 1, 121)
call compare('heat, structure from jac, internal Jacobian', 1, 122)
call compare('heat, structure from f, user Jacobian', 1, 221)
call compare('heat, structure from f, internal Jacobian', 1, 222)
call compare('heat, Adams, given structure, user Jacobian', 1, 11)
call compare('heat, diagonal Jacobian', 1, 23)
call compare('heat, Adams, functional iteration, MXSTEP', 1, 10, opts=.true.)
call compare('robertson, structure from f', 2, 222)
call compare('robertson, structure from jac, user Jacobian', 2, 121)
call compare('heat, given structure, work space enlarged', 1, 21, small=.true.)
call compare('heat, structure from f, work space enlarged', 1, 222, small=.true.)
call compare('heat, structure from f, SETH and MAXORD', 1, 222, opts=.true.)
call compare('heat, given structure, one step at a time', 1, 21, steps=.true.)
call compare('heat, structure from jac, MAXORD changed after the start', 1, 122, change=.true.)
call compare('robertson, structure from f, MAXORD changed', 2, 222, change=.true.)
call compare('robertson, structure from f, MAXORD changed, small work space', 2, 222, change=.true., &
             small=.true.)

if (nfail > 0) error stop 'test_lsodes_solver: FAILED'
write (*, '(A)') 'test_lsodes_solver: all cases passed'

contains

subroutine compare(what, iprob, mf, small, opts, steps, change)
    character(len=*), intent(in)  :: what
    integer, intent(in)           :: iprob, mf
    logical, intent(in), optional :: small, opts, steps, change
    logical                       :: sm, op, st, ch, same
    type(lsodes_solver)           :: s
    integer, parameter            :: lrw = 5000, liw = 300
    integer                       :: n, k, istat, istate, itol, iopt, nout, nsteps, itask, moss, meth, miter
    integer, allocatable          :: ia(:), ja(:)
    real(wp), allocatable         :: y0(:), y(:), yl(:), rtol(:), atol(:), touts(:)
    real(wp)                      :: t, tout, rwork(lrw)
    integer                       :: iwork(liw)
    type(ode_stats)               :: sts
    sm = .false.; if (present(small)) sm = small
    op = .false.; if (present(opts)) op = opts
    st = .false.; if (present(steps)) st = steps
    ch = .false.; if (present(change)) ch = change
    moss = mf/100
    meth = mod(mf, 100)/10
    miter = mod(mf, 10)

    select case (iprob)
    case (1)
        n = nheat
        y0 = [(sin(acos(-1.0_wp)*real(k, wp)/real(n + 1, wp)), k=1, n)]
        rtol = [1.0e-6_wp]
        atol = [1.0e-8_wp]
        touts = [0.01_wp, 0.03_wp, 0.1_wp, 0.3_wp]
        call heat_structure(ia, ja)
    case (2)
        n = 3
        y0 = [1.0_wp, 0.0_wp, 0.0_wp]
        rtol = [1.0e-4_wp]
        atol = [1.0e-6_wp, 1.0e-10_wp, 1.0e-6_wp]
        touts = [0.4_wp, 4.0_wp, 40.0_wp, 400.0_wp, 4000.0_wp]
        ia = [1, 3, 6, 8]
        ja = [1, 2, 1, 2, 3, 1, 2]
    end select
    itol = merge(2, 1, size(atol) > 1)
    nout = size(touts)
    allocate (y(n), yl(n))

    ! the new interface
    if (moss == 0 .and. (miter == 1 .or. miter == 2)) then
        if (iprob == 1) then
            call s%initialize(n, heat, heat_jac, method=meth, jacobian=miter, ia=ia, ja=ja, status=istat)
        else
            call s%initialize(n, rob, rob_jac, method=meth, jacobian=miter, ia=ia, ja=ja, status=istat)
        end if
    else if (iprob == 1) then
        call s%initialize(n, heat, heat_jac, method=meth, jacobian=miter, sparsity=moss, status=istat)
    else
        call s%initialize(n, rob, rob_jac, method=meth, jacobian=miter, sparsity=moss, status=istat)
    end if
    if (sm) then
        ! (the work space is enlarged as needed)
        if (moss == 0 .and. (miter == 1 .or. miter == 2)) then
            call s%initialize(n, heat, heat_jac, method=meth, jacobian=miter, ia=ia, ja=ja, nnz=1, &
                              status=istat)
        else if (iprob == 1) then
            call s%initialize(n, heat, heat_jac, method=meth, jacobian=miter, sparsity=moss, nnz=1, &
                              status=istat)
        else
            call s%initialize(n, rob, rob_jac, method=meth, jacobian=miter, sparsity=moss, nnz=1, &
                              status=istat)
        end if
    end if
    if (istat /= ODE_SUCCESS) then
        call check(what//' ('//s%message()//')', .false.)
        return
    end if
    if (size(atol) > 1) then
        call s%set_tolerances(rtol(1), atol)
    else
        call s%set_tolerances(rtol(1), atol(1))
    end if
    if (op) then
        call s%set_jacobian_threshold(1.0e-3_wp)
        call s%set_limits(max_order=3, max_steps=5000)
    end if
    call s%start(0.0_wp, y0)

    ! the original interface
    rwork = 0.0_wp
    iwork = 0
    iopt = 0
    if (moss == 0 .and. (miter == 1 .or. miter == 2)) then
        iwork(31:31 + n) = ia
        iwork(32 + n:31 + n + size(ja)) = ja
    end if
    if (op) then
        iopt = 1
        iwork(5) = 3
        iwork(6) = 5000
        rwork(8) = 1.0e-3_wp
    end if
    yl = y0
    t = 0.0_wp
    istate = 1

    same = .true.
    nsteps = merge(500, nout, st)
    k = 1
    do while (k <= nsteps)
        if (ch .and. k == 3) then
            call s%set_limits(max_order=3)
            iopt = 1
            iwork(5) = 3
            istate = 3
        end if
        if (st) then
            tout = touts(nout)
            call s%step(tout, y, istat)
            itask = 2
        else
            tout = touts(k)
            call s%integrate(tout, y, istat)
            itask = 1
        end if
        if (iprob == 1) then
            call dlsodes(f_heat, [n], yl, t, tout, itol, rtol, atol, itask, istate, iopt, rwork, lrw, iwork, &
                         liw, j_heat, mf)
        else
            call dlsodes(f_rob, [n], yl, t, tout, itol, rtol, atol, itask, istate, iopt, rwork, lrw, iwork, &
                         liw, j_rob, mf)
        end if
        k = k + 1
        if (st .and. t >= tout) k = nsteps + 1
        sts = s%stats()
        same = same .and. all(y == yl) .and. s%t() == t .and. istat == merge(0, istate, istate == 2) &
               .and. sts%steps == iwork(11) .and. sts%f_evaluations == iwork(12) &
               .and. sts%jacobian_evaluations == iwork(13) .and. sts%last_step == rwork(11) &
               .and. sts%last_order == iwork(14) .and. sts%real_work == iwork(17) &
               .and. sts%nonzeros == iwork(19) .and. sts%column_groups == iwork(20) &
               .and. sts%lu_decompositions == iwork(21) .and. sts%nonzeros_l == iwork(25) &
               .and. sts%nonzeros_u == iwork(26)
        if (istate < 0 .or. .not. same) exit
    end do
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

end program test_lsodes_solver
