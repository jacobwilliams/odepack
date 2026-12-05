!> Test of DLSODPK: the heat equation (see heat_problem) with every method
!! flag and preconditioner type, checked against the exact solution.
program dlsodpk_test
    use M_odepack, only: dlsodpk
    use heat_problem
    implicit none

    integer, parameter :: lrw = 2000, liw = 200
    real(wp), parameter :: touts(4) = [0.01_wp, 0.03_wp, 0.1_wp, 0.3_wp]
    real(wp), parameter :: rtol = 1.0e-6_wp, atol = 1.0e-8_wp
    ! tolerance for the error, relative to the size of the solution
    real(wp), parameter :: errtol = 1.0e-4_wp
    integer, parameter :: ncase = 13
    integer, parameter :: mfs(ncase) = [10, 11, 12, 13, 14, 19, 21, 21, 21, 22, 23, 24, 29]
    integer, parameter :: jpres(ncase) = [0, 1, 2, 3, 3, 1, 0, 1, 3, 2, 3, 3, 1]

    real(wp) :: y(n), t, tout, rwork(lrw), err, errmax
    integer :: iwork(liw), istate, k, i, nfail

    nfail = 0
    do k = 1, ncase
        jpre = jpres(k)
        rwork = 0.0_wp
        iwork = 0
        iwork(1) = 2*n     ! LWP
        iwork(2) = 1       ! LIWP
        iwork(3) = jpre    ! JPRE
        iwork(4) = 1       ! JACFLG
        y = y0()
        t = 0.0_wp
        istate = 1
        errmax = 0.0_wp
        do i = 1, size(touts)
            tout = touts(i)
            call dlsodpk(fheat, [n], y, t, tout, 1, [rtol], [atol], 1, istate, 0, &
                         rwork, lrw, iwork, liw, jac_heat, psol_heat, mfs(k))
            if (istate < 0) exit
            err = maxval(abs(y - exact(t)))/maxval(abs(exact(t)))
            errmax = max(errmax, err)
        end do
        write (*, '(A,I3,A,I2,A,I3,A,ES10.2,A,4I6)') 'mf =', mfs(k), '  jpre =', jpre, &
            '  istate =', istate, '  error =', errmax, &
            '  nst, nfe, nni, nli =', iwork(11), iwork(12), iwork(19), iwork(20)
        if (istate < 0 .or. errmax > errtol) then
            write (*, '(A)') '   FAILED'
            nfail = nfail + 1
        end if
    end do

    if (nfail > 0) error stop 'dlsodpk_test: FAILED'
    write (*, '(A)') 'dlsodpk_test: all cases passed'
end program dlsodpk_test
