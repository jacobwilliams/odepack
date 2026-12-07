!> Several solvers at the same time: each must give exactly the same
!! results as when run alone.
!!
!! 1. interleaved: three solvers (lsode_solver, lsoda_solver, lsodar_solver)
!!    advanced in turn
!! 2. nested: a complete lsoda_solver integration inside the f of an
!!    lsode_solver one
!! 3. copied: a solver copied mid-run (with its work arrays) continues the
!!    same as the original
program test_instances
use odepack
use instances_problems
implicit none

real(wp) :: rob_ref(4, nout), vdp_ref(3, nout), osc_ref(3, nout)
real(wp) :: rob(4, nout), vdp(3, nout), osc(3, nout)
integer  :: nfail = 0
logical  :: inner_done = .false.

! the reference: each problem alone
call alone_robertson(rob_ref)
call alone_vdp(vdp_ref)
call alone_roots(osc_ref)

call interleaved()
call nested()
call copied()

if (nfail > 0) error stop 'test_instances: FAILED'
write (*, '(A)') 'test_instances: all cases passed'

contains

subroutine alone_robertson(out)
    real(wp), intent(out) :: out(4, nout)
    type(lsode_solver)    :: s
    integer               :: k
    call start_robertson(s)
    do k = 1, nout
        call step_robertson(s, k, out)
    end do
end subroutine alone_robertson

subroutine alone_vdp(out)
    real(wp), intent(out) :: out(3, nout)
    type(lsoda_solver)    :: s
    integer               :: k
    call start_vdp(s)
    do k = 1, nout
        call step_vdp(s, k, out)
    end do
end subroutine alone_vdp

subroutine alone_roots(out)
    real(wp), intent(out) :: out(3, nout)
    type(lsodar_solver)   :: s
    integer               :: k
    call start_roots(s)
    do k = 1, nout
        call step_roots(s, k, out)
    end do
end subroutine alone_roots

subroutine interleaved()
    type(lsode_solver)  :: s1
    type(lsoda_solver)  :: s2
    type(lsodar_solver) :: s3
    integer             :: k
    call start_robertson(s1)
    call start_vdp(s2)
    call start_roots(s3)
    do k = 1, nout
        call step_robertson(s1, k, rob)
        call step_vdp(s2, k, vdp)
        call step_roots(s3, k, osc)
    end do
    call check('interleaved: lsode_solver', all(rob == rob_ref))
    call check('interleaved: lsoda_solver', all(vdp == vdp_ref))
    call check('interleaved: lsodar_solver', all(osc == osc_ref))
end subroutine interleaved

subroutine nested()
    ! a complete lsoda_solver integration inside the first call of f
    inner_done = .false.
    inside_f => run_inside
    call alone_robertson(rob)
    inside_f => null()
    call check('nested: outer lsode_solver', all(rob == rob_ref))
    call check('nested: inner lsoda_solver', inner_done .and. all(vdp == vdp_ref))
end subroutine nested

subroutine run_inside()
    if (inner_done) return
    inner_done = .true.
    call alone_vdp(vdp)
end subroutine run_inside

subroutine copied()
    type(lsode_solver) :: s1, s2
    real(wp)           :: out2(4, nout)
    integer            :: k
    call start_robertson(s1)
    do k = 1, 3
        call step_robertson(s1, k, rob)
    end do
    s2 = s1                                  ! copy the solver, with its data
    out2 = rob
    do k = 4, nout
        call step_robertson(s2, k, out2)
        call step_robertson(s1, k, rob)
    end do
    call check('copied: original', all(rob == rob_ref))
    call check('copied: copy', all(out2 == rob_ref))
end subroutine copied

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

end program test_instances
