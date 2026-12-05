!> Solvers in parallel threads (OpenMP): each thread runs its own solvers and
!! must get exactly the results of a serial run.
!!
!! Run with OpenMP:  pixi run test-threads
!! (without -fopenmp it runs serially, and still passes)
program test_threads
    use M_odepack, only: odepack_solver
    use instances_problems
    implicit none

    integer, parameter :: ntask = 64, lrw = 500, liw = 100
    real(wp) :: rob_ref(4, nout), vdp_ref(3, nout), osc_ref(3, nout)
    real(wp) :: rob(4, nout, ntask), vdp(3, nout, ntask), osc(3, nout, ntask)
    integer :: i, nbad

    call run_all(rob_ref, vdp_ref, osc_ref)

    !$omp parallel do schedule(dynamic)
    do i = 1, ntask
        call run_all(rob(:, :, i), vdp(:, :, i), osc(:, :, i))
    end do
    !$omp end parallel do

    nbad = 0
    do i = 1, ntask
        if (any(rob(:, :, i) /= rob_ref) .or. any(vdp(:, :, i) /= vdp_ref) .or. &
            any(osc(:, :, i) /= osc_ref)) nbad = nbad + 1
    end do
    write (*, '(A,I0,A,I0,A)') 'test_threads: ', ntask - nbad, ' of ', ntask, &
        ' parallel runs identical to the serial run'
    if (nbad > 0) error stop 'test_threads: FAILED'

contains

    subroutine run_all(rob, vdp, osc)
        !! the three problems, each with its own solver
        real(wp), intent(out) :: rob(4, nout), vdp(3, nout), osc(3, nout)
        type(odepack_solver) :: s1, s2, s3
        real(wp) :: y3(3), y2(2), t, rwork(lrw)
        integer :: istate, iwork(liw)
        y3 = [1.0_wp, 0.0_wp, 0.0_wp]; t = 0.0_wp; istate = 1; rwork = 0.0_wp; iwork = 0
        call run_robertson(s1, y3, t, istate, rwork, iwork, rob)
        y2 = [2.0_wp, 0.0_wp]; t = 0.0_wp; istate = 1; rwork = 0.0_wp; iwork = 0
        call run_vdp(s2, y2, t, istate, rwork, iwork, vdp)
        y2 = [1.0_wp, 0.0_wp]; t = 0.0_wp; istate = 1; rwork = 0.0_wp; iwork = 0
        call run_roots(s3, y2, t, istate, rwork, iwork, osc)
    end subroutine run_all

end program test_threads
