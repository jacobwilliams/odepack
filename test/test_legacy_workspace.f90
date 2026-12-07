!> The work arrays and sparsity structures of the original calling
!! sequences, in the ways the odepack module does not use them (it sizes the
!! work arrays itself):
!!
!! 1. DLSODES and DLSODIS with RWORK too short for the sparse
!!    preprocessing: as LRW grows, the preprocessing runs out of space in
!!    DPREP (DPREPI), then in JGROUP, ODRV and CDRV, and each stops the
!!    solver (ISTATE = -3) with its own message, and with the length needed
!!    so far (IWORK(17)) .gt. LRW. Problem: N = 60, every equation coupled
!!    to every other (a full Jacobian, the most space), MF = 222 (structure
!!    from F or RES, internal difference quotients).
!! 2. DLSODES with a sparsity structure (IA, JA in IWORK, MF = 022) that
!!    names an entry twice: CDRV returns an error at the start, and the
!!    solver stops (ISTATE = -3) at T = 0.
module legacy_workspace_problem
use odepack_kinds, only: wp
implicit none
private
public                     :: wp, ffull, fdecay3, jac_dummy, resfull, adda_unit, jac_is_dummy
integer, parameter, public :: nfull = 60
contains
subroutine ffull(neq, t, y, ydot)
    !! y' = -2 y + 0.01 sum(y): a full Jacobian
    integer  :: neq(*)
    real(wp) :: t, y(*), ydot(*)
    ydot(1:neq(1)) = -2.0_wp*y(1:neq(1)) + 0.01_wp*sum(y(1:neq(1)))
end subroutine ffull
subroutine fdecay3(neq, t, y, ydot)
    integer  :: neq(*)
    real(wp) :: t, y(*), ydot(*)
    ydot(1:3) = -y(1:3)
end subroutine fdecay3
subroutine jac_dummy(neq, t, y, j, ian, jan, pdj)
    integer  :: neq(*), j, ian(*), jan(*)
    real(wp) :: t, y(*), pdj(*)
    error stop 'jac_dummy called'
end subroutine jac_dummy
subroutine resfull(neq, t, y, s, r, ires)
    !! r = -2 y + 0.01 sum(y) - s (A = I): a full Jacobian
    integer  :: neq(*), ires
    real(wp) :: t, y(*), s(*), r(*)
    r(1:neq(1)) = -2.0_wp*y(1:neq(1)) + 0.01_wp*sum(y(1:neq(1)))
    if (ires == -1) return
    r(1:neq(1)) = r(1:neq(1)) - s(1:neq(1))
end subroutine resfull
subroutine adda_unit(neq, t, y, j, ia, ja, p)
    integer  :: neq(*), j, ia(*), ja(*)
    real(wp) :: t, y(*), p(*)
    p(j) = p(j) + 1.0_wp
end subroutine adda_unit
subroutine jac_is_dummy(neq, t, y, s, j, ia, ja, pdj)
    integer  :: neq(*), j, ia(*), ja(*)
    real(wp) :: t, y(*), s(*), pdj(*)
    error stop 'jac_is_dummy called'
end subroutine jac_is_dummy
end module legacy_workspace_problem

program test_legacy_workspace
use odepack_legacy, only: odepack_solver
use legacy_workspace_problem
implicit none

integer :: nfail
nfail = 0
call short_rwork('dlsodes')
call short_rwork('dlsodis')
call duplicate_entry()
if (nfail > 0) error stop 'test_legacy_workspace: FAILED'
write (*, '(A)') 'test_legacy_workspace: all cases passed'

contains

subroutine short_rwork(solver)
    !! 1: RWORK too short for each stage of the sparse preprocessing
    character(len=*), intent(in) :: solver
    character(len=6)             :: stages(4)
    type(odepack_solver)         :: s
    real(wp)                     :: y(nfull), ydoti(nfull), t, rwork(20000)
    integer                      :: iwork(100), istate, lrw, k
    integer                      :: first(size(stages)) !! the first LRW with each message (0: none)
    logical                      :: ok(size(stages))    !! ISTATE, T and IWORK(17) as expected at each
    logical                      :: found
    stages = [character(len=6) :: merge('DPREP ', 'DPREPI', solver == 'dlsodes'), 'JGROUP', 'ODRV', 'CDRV']
    first = 0
    ok = .true.
    s%mesflg = 0
    do lrw = 20, size(rwork)
        y = 1.0_wp; ydoti = 0.0_wp; t = 0.0_wp; istate = 1; rwork = 0.0_wp; iwork = 0
        call s%clear_messages()
        select case (solver)
        case ('dlsodes')
            call s%dlsodes(ffull, [nfull], y, t, 1.0_wp, 1, [1.0e-6_wp], [1.0e-8_wp], 1, istate, 0, &
                           rwork, lrw, iwork, size(iwork), jac_dummy, 222)
        case ('dlsodis')
            ! (ISTATE = 0: dy/dt at the start computed by the solver)
            istate = 0
            call s%dlsodis(resfull, adda_unit, jac_is_dummy, [nfull], y, ydoti, t, 1.0_wp, 1, [1.0e-6_wp], &
                           [1.0e-8_wp], 1, istate, 0, rwork, lrw, iwork, size(iwork), 222)
        end select
        if (istate == 2) exit
        found = .false.
        do k = 1, size(stages)
            if (index(s%message_log, '(for Subroutine '//trim(stages(k))//').') > 0) then
                found = .true.
                if (first(k) == 0) first(k) = lrw
                ok(k) = ok(k) .and. istate == -3 .and. t == 0.0_wp .and. iwork(17) > lrw
            end if
        end do
        if (.not. found .and. index(s%message_log, 'RWORK length is insufficient to proceed') == 0) then
            call expect(solver//', short RWORK: an unexpected message at LRW = '//str(lrw), .false.)
            write (*, '(A)') s%message_log
            return
        end if
    end do
    call expect(solver//', short RWORK: it succeeds with enough RWORK', istate == 2 .and. t == 1.0_wp)
    do k = 1, size(stages)
        call expect(solver//', short RWORK: stops in '//trim(stages(k))//' (first at LRW = '// &
                    str(first(k))//')', first(k) > 0 .and. ok(k))
    end do
    call expect(solver//', short RWORK: in the order '//trim(stages(1))//', JGROUP, ODRV, CDRV', &
                all(first(1:3) < first(2:4)))
end subroutine short_rwork

subroutine duplicate_entry()
    !! 2: an entry named twice in IA, JA
    type(odepack_solver) :: s
    real(wp)             :: y(3), t, rwork(500)
    integer              :: iwork(100), istate
    y = 1.0_wp; t = 0.0_wp; istate = 1; rwork = 0.0_wp; iwork = 0
    ! (by columns: rows 1, 2, 1 in column 1, rows 2, 3 in columns 2 and 3)
    iwork(31:34) = [1, 4, 6, 8]
    iwork(35:41) = [1, 2, 1, 2, 3, 2, 3]
    s%mesflg = 0
    call s%dlsodes(fdecay3, [3], y, t, 1.0_wp, 1, [1.0e-6_wp], [1.0e-8_wp], 1, istate, 0, &
                   rwork, size(rwork), iwork, size(iwork), jac_dummy, 22)
    call expect('dlsodes: a duplicate entry in IA, JA stops it (CDRV error)', &
                istate == -3 .and. t == 0.0_wp .and. &
                index(s%message_log, 'Error from CDRV in Yale Sparse Matrix Package') > 0)
end subroutine duplicate_entry

function str(i) result(s)
    integer, intent(in)           :: i
    character(len=:), allocatable :: s
    character(len=12)             :: buf
    write (buf, '(I0)') i
    s = trim(buf)
end function str

subroutine expect(what, ok)
    character(len=*), intent(in) :: what
    logical, intent(in)          :: ok
    if (ok) then
        write (*, '(2A)') 'ok      ', what
    else
        write (*, '(2A)') 'FAILED  ', what
        nfail = nfail + 1
    end if
end subroutine expect

end program test_legacy_workspace
