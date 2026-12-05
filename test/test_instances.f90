!> Several solvers at the same time (odepack_solver): each must give exactly
!! the same results as when run alone.
!!
!! 1. interleaved: three solvers (DLSODE, DLSODA, DLSODAR) advanced in turn
!! 2. nested: a complete DLSODA integration inside the F of a DLSODE one
!! 3. copied: a solver copied mid-run (with its work arrays) continues the
!!    same as the original
!! 4. the legacy routines (built-in solver) give the same as a solver object
program test_instances
    use M_odepack, only: odepack_solver, dlsode
    use instances_problems
    implicit none

    integer, parameter :: lrw = 500, liw = 100
    real(wp) :: rob_ref(4, nout), vdp_ref(3, nout), osc_ref(3, nout)
    real(wp) :: rob(4, nout), vdp(3, nout), osc(3, nout)
    integer :: nfail = 0
    logical :: inner_done = .false.

    ! the reference: each problem alone
    call alone_robertson(rob_ref)
    call alone_vdp(vdp_ref)
    call alone_roots(osc_ref)

    call interleaved()
    call nested()
    call copied()
    call legacy()

    if (nfail > 0) error stop 'test_instances: FAILED'
    write (*, '(A)') 'test_instances: all cases passed'

contains

    subroutine alone_robertson(out)
        real(wp), intent(out) :: out(4, nout)
        type(odepack_solver) :: s
        real(wp) :: y(3), t, rwork(lrw)
        integer :: istate, iwork(liw)
        y = [1.0_wp, 0.0_wp, 0.0_wp]; t = 0.0_wp; istate = 1; rwork = 0.0_wp; iwork = 0
        call run_robertson(s, y, t, istate, rwork, iwork, out)
    end subroutine alone_robertson

    subroutine alone_vdp(out)
        real(wp), intent(out) :: out(3, nout)
        type(odepack_solver) :: s
        real(wp) :: y(2), t, rwork(lrw)
        integer :: istate, iwork(liw)
        y = [2.0_wp, 0.0_wp]; t = 0.0_wp; istate = 1; rwork = 0.0_wp; iwork = 0
        call run_vdp(s, y, t, istate, rwork, iwork, out)
    end subroutine alone_vdp

    subroutine alone_roots(out)
        real(wp), intent(out) :: out(3, nout)
        type(odepack_solver) :: s
        real(wp) :: y(2), t, rwork(lrw)
        integer :: istate, iwork(liw)
        y = [1.0_wp, 0.0_wp]; t = 0.0_wp; istate = 1; rwork = 0.0_wp; iwork = 0
        call run_roots(s, y, t, istate, rwork, iwork, out)
    end subroutine alone_roots

    subroutine interleaved()
        type(odepack_solver) :: s1, s2, s3
        real(wp) :: y1(3), y2(2), y3(2), t1, t2, t3, rw1(lrw), rw2(lrw), rw3(lrw)
        integer :: is1, is2, is3, iw1(liw), iw2(liw), iw3(liw), k
        y1 = [1.0_wp, 0.0_wp, 0.0_wp]; t1 = 0.0_wp; is1 = 1; rw1 = 0.0_wp; iw1 = 0
        y2 = [2.0_wp, 0.0_wp]; t2 = 0.0_wp; is2 = 1; rw2 = 0.0_wp; iw2 = 0
        y3 = [1.0_wp, 0.0_wp]; t3 = 0.0_wp; is3 = 1; rw3 = 0.0_wp; iw3 = 0
        do k = 1, nout
            call run_robertson(s1, y1, t1, is1, rw1, iw1, rob, step=k)
            call run_vdp(s2, y2, t2, is2, rw2, iw2, vdp, step=k)
            call run_roots(s3, y3, t3, is3, rw3, iw3, osc, step=k)
        end do
        call check('interleaved: DLSODE', all(rob == rob_ref))
        call check('interleaved: DLSODA', all(vdp == vdp_ref))
        call check('interleaved: DLSODAR', all(osc == osc_ref))
    end subroutine interleaved

    subroutine nested()
        ! a complete DLSODA integration inside the first call of F
        inner_done = .false.
        inside_f => run_inside
        call alone_robertson(rob)
        inside_f => null()
        call check('nested: outer DLSODE', all(rob == rob_ref))
        call check('nested: inner DLSODA', inner_done .and. all(vdp == vdp_ref))
    end subroutine nested

    subroutine run_inside()
        if (inner_done) return
        inner_done = .true.
        call alone_vdp(vdp)
    end subroutine run_inside

    subroutine copied()
        type(odepack_solver) :: s1, s2
        real(wp) :: y1(3), y2(3), t1, t2, rw1(lrw), rw2(lrw), out2(4, nout)
        integer :: is1, is2, iw1(liw), iw2(liw), k
        y1 = [1.0_wp, 0.0_wp, 0.0_wp]; t1 = 0.0_wp; is1 = 1; rw1 = 0.0_wp; iw1 = 0
        do k = 1, 3
            call run_robertson(s1, y1, t1, is1, rw1, iw1, rob, step=k)
        end do
        s2 = s1                                  ! copy the solver and its data
        y2 = y1; t2 = t1; is2 = is1; rw2 = rw1; iw2 = iw1
        out2 = rob
        do k = 4, nout
            call run_robertson(s2, y2, t2, is2, rw2, iw2, out2, step=k)
            call run_robertson(s1, y1, t1, is1, rw1, iw1, rob, step=k)
        end do
        call check('copied: original', all(rob == rob_ref))
        call check('copied: copy', all(out2 == rob_ref))
    end subroutine copied

    subroutine legacy()
        real(wp) :: y(3), t, tout, rwork(lrw)
        integer :: istate, iwork(liw), k
        y = [1.0_wp, 0.0_wp, 0.0_wp]; t = 0.0_wp; istate = 1; rwork = 0.0_wp; iwork = 0
        do k = 1, nout
            tout = 0.4_wp*10.0_wp**(k - 1)
            call dlsode(frob, [3], y, t, tout, 2, [1.0e-4_wp], [1.0e-8_wp, 1.0e-14_wp, 1.0e-6_wp], &
                        1, istate, 0, rwork, lrw, iwork, liw, jrob, 21)
            rob(:, k) = [t, y]
        end do
        call check('legacy DLSODE = solver%dlsode', all(rob == rob_ref))
    end subroutine legacy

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

end program test_instances
