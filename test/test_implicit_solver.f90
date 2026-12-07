!> lsodi_solver, lsoibt_solver and lsodis_solver (the odepack module) against
!! DLSODI, DLSOIBT and DLSODIS with the original calling sequence: the same
!! problems and settings must give exactly the same results and statistics.
!!
!! The problem: A(y) dy/dt = g(y), g the discrete heat operator
!! (tridiagonal), with A = diag(1 + y_i^2/2) (amode 1), a constant
!! tridiagonal mass matrix (amode 2), or 0 (amode 3: singular). The
!! matrices are computed in full and then put in each storage form.
module implicit_test_problems
use odepack, only: wp, ode_solver
implicit none
private
integer, parameter, public :: n = 20, mb = 2, nb = 10
integer, public            :: amode = 1        !! the kind of A
logical, public            :: banded = .false. !! DLSODI: banded matrices (ml = mu = 1)
integer, public            :: side = 1         !! 1: the new interface is calling, 2: the original one
integer, public            :: nres(2) = 0      !! the calls of res, by side
integer, public            :: stop_at = -1     !! res sets ires = 2 at this call (of each side)
public                     :: y0, ydot0
public                     :: res, adda_i, jac_i, adda_bt, jac_bt, adda_s, jac_s
public                     :: res_l, adda_i_l, jac_i_l, adda_bt_l, jac_bt_l, adda_s_l, jac_s_l
contains

function y0()
    real(wp) :: y0(n)
    integer  :: i
    y0 = [(sin(acos(-1.0_wp)*real(i, wp)/real(n + 1, wp)), i=1, n)]
end function y0

function ydot0()
    !! dy/dt at y0, for amode 1
    real(wp) :: ydot0(n)
    real(wp) :: y(n)
    y = y0()
    ydot0 = g(y)/(1.0_wp + 0.5_wp*y**2)
end function ydot0

function g(y)
    real(wp), intent(in) :: y(:)
    real(wp)             :: g(n)
    real(wp)             :: c
    integer              :: i
    c = real(n + 1, wp)**2
    do i = 1, n
        g(i) = -2.0_wp*y(i)
        if (i > 1) g(i) = g(i) + y(i - 1)
        if (i < n) g(i) = g(i) + y(i + 1)
        g(i) = c*g(i)
    end do
end function g

function amat(y) result(a)
    real(wp), intent(in) :: y(:)
    real(wp)             :: a(n, n)
    integer              :: i
    a = 0.0_wp
    select case (amode)
    case (1)
        do i = 1, n
            a(i, i) = 1.0_wp + 0.5_wp*y(i)**2
        end do
    case (2)
        do i = 1, n
            a(i, i) = 2.0_wp/3.0_wp
            if (i > 1) a(i, i - 1) = 1.0_wp/6.0_wp
            if (i < n) a(i, i + 1) = 1.0_wp/6.0_wp
        end do
    end select
end function amat

function jmat(y, s) result(p)
    !! dr/dy = dg/dy - d(A(y) s)/dy
    real(wp), intent(in) :: y(:), s(:)
    real(wp)             :: p(n, n)
    real(wp)             :: c
    integer              :: i
    c = real(n + 1, wp)**2
    p = 0.0_wp
    do i = 1, n
        p(i, i) = -2.0_wp*c
        if (i > 1) p(i, i - 1) = c
        if (i < n) p(i, i + 1) = c
        if (amode == 1) p(i, i) = p(i, i) - y(i)*s(i)
    end do
end function jmat

subroutine residual(y, s, r, ires)
    real(wp), intent(in)   :: y(:), s(:)
    real(wp), intent(out)  :: r(:)
    integer, intent(inout) :: ires
    nres(side) = nres(side) + 1
    r = g(y) - matmul(amat(y), s)
    if (nres(side) == stop_at) ires = 2
end subroutine residual

! the storage forms
subroutine add_full_or_band(a, ml, mu, p)
    real(wp), intent(in)    :: a(n, n)
    integer, intent(in)     :: ml, mu
    real(wp), intent(inout) :: p(:,:)
    integer                 :: i, j
    if (banded) then
        do j = 1, n
            do i = max(1, j - mu), min(n, j + ml)
                p(i - j + mu + 1, j) = p(i - j + mu + 1, j) + a(i, j)
            end do
        end do
    else
        p(1:n, 1:n) = p(1:n, 1:n) + a
    end if
end subroutine add_full_or_band
subroutine add_blocks(a, pa, pb, pc)
    real(wp), intent(in)    :: a(n, n)
    real(wp), intent(inout) :: pa(mb, mb, nb), pb(mb, mb, nb), pc(mb, mb, nb)
    integer                 :: k, r0
    do k = 1, nb
        r0 = (k - 1)*mb
        pa(:, :, k) = pa(:, :, k) + a(r0 + 1:r0 + mb, r0 + 1:r0 + mb)
        if (k < nb) pb(:, :, k) = pb(:, :, k) + a(r0 + 1:r0 + mb, r0 + mb + 1:r0 + 2*mb)
        if (k > 1) pc(:, :, k) = pc(:, :, k) + a(r0 + 1:r0 + mb, r0 - mb + 1:r0)
    end do
end subroutine add_blocks

! new interfaces
subroutine res(me, t, y, s, r, ires)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), s(:)
    real(wp), intent(out)            :: r(:)
    integer, intent(inout)           :: ires
    call residual(y, s, r, ires)
end subroutine res
subroutine adda_i(me, t, y, ml, mu, p)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: ml, mu
    real(wp), intent(inout)          :: p(:,:)
    call add_full_or_band(amat(y), ml, mu, p)
end subroutine adda_i
subroutine jac_i(me, t, y, s, ml, mu, p)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), s(:)
    integer, intent(in)              :: ml, mu
    real(wp), intent(inout)          :: p(:,:)
    call add_full_or_band(jmat(y, s), ml, mu, p)
end subroutine jac_i
subroutine adda_bt(me, t, y, mb_, nb_, pa, pb, pc)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: mb_, nb_
    real(wp), intent(inout)          :: pa(:,:,:), pb(:,:,:), pc(:,:,:)
    call add_blocks(amat(y), pa, pb, pc)
end subroutine adda_bt
subroutine jac_bt(me, t, y, s, mb_, nb_, pa, pb, pc)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), s(:)
    integer, intent(in)              :: mb_, nb_
    real(wp), intent(inout)          :: pa(:,:,:), pb(:,:,:), pc(:,:,:)
    call add_blocks(jmat(y, s), pa, pb, pc)
end subroutine jac_bt
subroutine adda_s(me, t, y, j, p)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: j
    real(wp), intent(inout)          :: p(:)
    real(wp)                         :: a(n, n)
    a = amat(y)
    p = p + a(:, j)
end subroutine adda_s
subroutine jac_s(me, t, y, s, j, pdj)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), s(:)
    integer, intent(in)              :: j
    real(wp), intent(inout)          :: pdj(:)
    real(wp)                         :: p(n, n)
    p = jmat(y, s)
    pdj = pdj + p(:, j)
end subroutine jac_s

! the original interfaces
subroutine res_l(neq, t, y, s, r, ires)
    integer  :: neq(*), ires
    real(wp) :: t, y(*), s(*), r(*)
    call residual(y(1:n), s(1:n), r(1:n), ires)
end subroutine res_l
subroutine adda_i_l(neq, t, y, ml, mu, p, nrowp)
    integer  :: neq(*), ml, mu, nrowp
    real(wp) :: t, y(*), p(nrowp, *)
    if (banded) then
        call add_full_or_band(amat(y(1:n)), ml, mu, p(1:ml + mu + 1, 1:n))
    else
        call add_full_or_band(amat(y(1:n)), ml, mu, p(1:n, 1:n))
    end if
end subroutine adda_i_l
subroutine jac_i_l(neq, t, y, s, ml, mu, p, nrowp)
    integer  :: neq(*), ml, mu, nrowp
    real(wp) :: t, y(*), s(*), p(nrowp, *)
    if (banded) then
        call add_full_or_band(jmat(y(1:n), s(1:n)), ml, mu, p(1:ml + mu + 1, 1:n))
    else
        call add_full_or_band(jmat(y(1:n), s(1:n)), ml, mu, p(1:n, 1:n))
    end if
end subroutine jac_i_l
subroutine adda_bt_l(neq, t, y, mb_, nb_, pa, pb, pc)
    integer  :: neq(*), mb_, nb_
    real(wp) :: t, y(*), pa(mb, mb, nb), pb(mb, mb, nb), pc(mb, mb, nb)
    call add_blocks(amat(y(1:n)), pa, pb, pc)
end subroutine adda_bt_l
subroutine jac_bt_l(neq, t, y, s, mb_, nb_, pa, pb, pc)
    integer  :: neq(*), mb_, nb_
    real(wp) :: t, y(*), s(*), pa(mb, mb, nb), pb(mb, mb, nb), pc(mb, mb, nb)
    call add_blocks(jmat(y(1:n), s(1:n)), pa, pb, pc)
end subroutine jac_bt_l
subroutine adda_s_l(neq, t, y, j, ia, ja, p)
    integer  :: neq(*), j, ia(*), ja(*)
    real(wp) :: t, y(*), p(*)
    real(wp) :: a(n, n)
    a = amat(y(1:n))
    p(1:n) = p(1:n) + a(:, j)
end subroutine adda_s_l
subroutine jac_s_l(neq, t, y, s, j, ia, ja, pdj)
    integer  :: neq(*), j, ia(*), ja(*)
    real(wp) :: t, y(*), s(*), pdj(*)
    real(wp) :: p(n, n)
    p = jmat(y(1:n), s(1:n))
    pdj(1:n) = pdj(1:n) + p(:, j)
end subroutine jac_s_l

end module implicit_test_problems

program test_implicit_solver
use odepack
use odepack_legacy, only: dlsodi, dlsoibt, dlsodis
use implicit_test_problems
implicit none

integer, parameter :: LSODI = 1, LSOIBT = 2, LSODIS = 3
integer            :: nfail = 0

call compare('dlsodi: full, user Jacobian', LSODI, 21)
call compare('dlsodi: full, internal Jacobian', LSODI, 22)
call compare('dlsodi: banded, user Jacobian', LSODI, 24)
call compare('dlsodi: banded, internal Jacobian', LSODI, 25)
call compare('dlsodi: Adams, banded, user Jacobian', LSODI, 14)
call compare('dlsodi: mass matrix, banded', LSODI, 24, am=2)
call compare('dlsodi: mass matrix, full, internal Jacobian', LSODI, 22, am=2)
call compare('dlsodi: dy/dt given at the start', LSODI, 24, ydot=.true.)
call compare('dlsodi: one step at a time', LSODI, 25, steps=.true.)
call compare('dlsodi: res stops it (ires = 2), then on', LSODI, 24, stop=40)
call compare('dlsodi: A singular at the start', LSODI, 21, am=3)
call compare('dlsoibt: user Jacobian', LSOIBT, 21)
call compare('dlsoibt: internal Jacobian', LSOIBT, 22)
call compare('dlsoibt: Adams', LSOIBT, 11)
call compare('dlsoibt: mass matrix', LSOIBT, 21, am=2)
call compare('dlsoibt: dy/dt given at the start', LSOIBT, 22, ydot=.true.)
call compare('dlsoibt: res stops it (ires = 2), then on', LSOIBT, 21, stop=40)
call compare('dlsodis: all structures given, user Jacobian', LSODIS, 21)
call compare('dlsodis: all structures given, internal Jacobian', LSODIS, 22)
call compare('dlsodis: structures from jac and adda', LSODIS, 121)
call compare('dlsodis: structures from res and adda', LSODIS, 222)
call compare('dlsodis: A given, dr/dy from jac', LSODIS, 321)
call compare('dlsodis: A given, dr/dy from res', LSODIS, 422)
call compare('dlsodis: Adams, all given', LSODIS, 11)
call compare('dlsodis: mass matrix, from res', LSODIS, 222, am=2)
call compare('dlsodis: dy/dt given at the start', LSODIS, 21, ydot=.true.)
call compare('dlsodis: work space enlarged', LSODIS, 222, small=.true.)
call compare('dlsodis: res stops it (ires = 2), then on', LSODIS, 121, stop=60)
call compare('dlsodi: MAXORD changed after the start', LSODI, 24, change=.true.)
call compare('dlsoibt: MAXORD changed after the start', LSOIBT, 21, change=.true.)
call compare('dlsodis: MAXORD changed after the start, from res', LSODIS, 222, change=.true.)
call compare('dlsodis: MAXORD changed after the start, from jac', LSODIS, 121, change=.true.)
call compare('dlsodis: MAXORD changed after the start, all given', LSODIS, 21, change=.true.)

if (nfail > 0) error stop 'test_implicit_solver: FAILED'
write (*, '(A)') 'test_implicit_solver: all cases passed'

contains

subroutine compare(what, family, mf, am, ydot, steps, stop, small, change)
    character(len=*), intent(in)    :: what
    integer, intent(in)             :: family, mf
    integer, intent(in), optional   :: am, stop
    logical, intent(in), optional   :: ydot, steps, small, change
    logical                         :: yd, st, sm, ch, same
    type(lsodi_solver), target      :: si
    type(lsoibt_solver), target     :: sb
    type(lsodis_solver), target     :: ss
    class(implicit_solver), pointer :: s
    integer, parameter              :: lrw = 20000, liw = 400
    real(wp), parameter             :: touts(4) = [0.01_wp, 0.03_wp, 0.1_wp, 0.3_wp]
    real(wp)                        :: y(n), yl(n), ydoti(n), t, tout, rwork(lrw)
    integer                         :: iwork(liw), istate, istat, k, nsteps, itask, meth, miter, moss, nout, nstops, lc, iopt
    integer, allocatable            :: ia(:), ja(:)
    type(ode_stats)                 :: sts
    amode = 1; if (present(am)) amode = am
    yd = .false.; if (present(ydot)) yd = ydot
    st = .false.; if (present(steps)) st = steps
    sm = .false.; if (present(small)) sm = small
    ch = .false.; if (present(change)) ch = change
    stop_at = -1; if (present(stop)) stop_at = stop
    nres = 0
    moss = mf/100
    meth = mod(mf, 100)/10
    miter = mod(mf, 10)
    banded = family == LSODI .and. miter >= 4
    call tridiagonal(ia, ja)

    ! the new interface
    select case (family)
    case (LSODI)
        s => si
        if (banded) then
            call si%initialize(n, res, adda_i, jac_i, method=meth, jacobian=miter - 3, ml=1, mu=1, status=istat)
        else
            call si%initialize(n, res, adda_i, jac_i, method=meth, jacobian=miter, status=istat)
        end if
    case (LSOIBT)
        s => sb
        call sb%initialize(mb, nb, res, adda_bt, jac_bt, method=meth, jacobian=miter, status=istat)
    case (LSODIS)
        s => ss
        select case (moss)
        case (0)
            call ss%initialize(n, res, adda_s, jac_s, method=meth, jacobian=miter, ia=ia, ja=ja, ic=ia, jc=ja, &
                               status=istat)
        case (1)
            call ss%initialize(n, res, adda_s, jac_s, method=meth, jacobian=miter, status=istat)
        case (2)
            if (sm) then
                call ss%initialize(n, res, adda_s, jac_s, method=meth, jacobian=miter, &
                                   sparsity=ODE_SPARSITY_FROM_RES, nnz=1, status=istat)
            else
                call ss%initialize(n, res, adda_s, jac_s, method=meth, jacobian=miter, &
                                   sparsity=ODE_SPARSITY_FROM_RES, status=istat)
            end if
        case (3)
            call ss%initialize(n, res, adda_s, jac_s, method=meth, jacobian=miter, ia=ia, ja=ja, status=istat)
        case (4)
            call ss%initialize(n, res, adda_s, jac_s, method=meth, jacobian=miter, sparsity=ODE_SPARSITY_FROM_RES, &
                               ia=ia, ja=ja, status=istat)
        end select
    end select
    if (istat /= ODE_SUCCESS) then
        call check(what//' ('//s%message()//')', .false.)
        return
    end if
    call s%set_tolerances(1.0e-6_wp, 1.0e-8_wp)
    call s%start(0.0_wp, y0())
    if (yd) call s%set_initial_derivative(ydot0())

    ! the original interface
    rwork = 0.0_wp
    iwork = 0
    if (banded) then
        iwork(1) = 1
        iwork(2) = 1
    end if
    if (family == LSOIBT) then
        iwork(1) = mb
        iwork(2) = nb
    end if
    if (family == LSODIS .and. (moss == 0 .or. moss >= 3)) then
        iwork(31:31 + n) = ia
        iwork(32 + n:31 + n + size(ja)) = ja
        if (moss == 0) then
            lc = 31 + n + size(ja)
            iwork(lc + 1:lc + n + 1) = ia
            iwork(lc + n + 2:lc + n + 1 + size(ja)) = ja
        end if
    end if
    yl = y0()
    t = 0.0_wp
    istate = 0
    ydoti = 0.0_wp
    if (yd) then
        istate = 1
        ydoti = ydot0()
    end if

    iopt = 0
    same = .true.
    nout = size(touts)
    nsteps = merge(500, 3*nout, st)
    nstops = 0
    k = 1
    do while (k <= nsteps)
        if (st) then
            tout = touts(nout)
            itask = 2
        else
            tout = touts(min(k, nout))
            itask = 1
        end if
        if (ch .and. k == 3) then
            call s%set_limits(max_order=3)
            iopt = 1
            iwork(5) = 3
            istate = 3
        end if
        side = 1
        if (st) then
            call s%step(tout, y, istat)
        else
            call s%integrate(tout, y, istat)
        end if
        side = 2
        select case (family)
        case (LSODI)
            call dlsodi(res_l, adda_i_l, jac_i_l, [n], yl, ydoti, t, tout, 1, [1.0e-6_wp], [1.0e-8_wp], itask, &
                        istate, iopt, rwork, lrw, iwork, liw, mf)
        case (LSOIBT)
            call dlsoibt(res_l, adda_bt_l, jac_bt_l, [n], yl, ydoti, t, tout, 1, [1.0e-6_wp], [1.0e-8_wp], itask, &
                         istate, iopt, rwork, lrw, iwork, liw, mf)
        case (LSODIS)
            call dlsodis(res_l, adda_s_l, jac_s_l, [n], yl, ydoti, t, tout, 1, [1.0e-6_wp], [1.0e-8_wp], itask, &
                         istate, iopt, rwork, lrw, iwork, liw, mf)
        end select
        if (st) then
            k = k + 1
            if (t >= tout) k = nsteps + 1
        else
            ! (after a stop by res: on to the same tout)
            if (istate /= 3) k = k + 1
            if (k > nout) k = nsteps + 1
        end if
        sts = s%stats()
        same = same .and. all(y == yl) .and. s%t() == t &
               .and. istat == merge(0, merge(ODE_RES_STOP, istate, istate == 3), istate == 2) &
               .and. (sm .or. nres(1) == nres(2))
        ! (with a work space to enlarge, the attempts that ran out of space
        ! may already have called res, so the calls can differ)
        if (istate > 0) same = same .and. sts%steps == iwork(11) .and. sts%f_evaluations == iwork(12) &
                               .and. sts%jacobian_evaluations == iwork(13) .and. sts%last_step == rwork(11) &
                               .and. sts%real_work == iwork(17)
        if (family == LSODIS .and. istate > 0) &
            same = same .and. sts%nonzeros == iwork(19) .and. sts%column_groups == iwork(20) &
                   .and. sts%lu_decompositions == iwork(21) .and. sts%nonzeros_l == iwork(25) &
                   .and. sts%nonzeros_u == iwork(26)
        if (istate == 3) then
            nstops = nstops + 1
            istate = 2
        end if
        if (istate < 0 .or. .not. same) exit
    end do
    if (amode == 3) then
        ! (the expected failure)
        call check(what, same .and. istate == ODE_INITIAL_YDOT_FAILED)
    else
        if (present(stop)) same = same .and. nstops == 1
        call check(what, same .and. istate > 0)
    end if
end subroutine compare

subroutine tridiagonal(ia, ja)
    !! the tridiagonal structure, by columns
    integer, allocatable, intent(out) :: ia(:), ja(:)
    integer                           :: j, i
    allocate (ia(n + 1), ja(0))
    ia(1) = 1
    do j = 1, n
        do i = max(1, j - 1), min(n, j + 1)
            ja = [ja, i]
        end do
        ia(j + 1) = size(ja) + 1
    end do
end subroutine tridiagonal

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

end program test_implicit_solver
