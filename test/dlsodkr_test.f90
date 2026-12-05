!> Test of DLSODKR: the heat equation (see heat_problem) with every method
!! flag and preconditioner type, checked against the exact solution, and
!! the root of y(n/2) = 0.5 checked against its exact time.
program dlsodkr_test
    use M_odepack, only: dlsodkr
    use heat_problem
    implicit none

    integer, parameter :: lrw = 2000, liw = 200
    real(wp), parameter :: touts(4) = [0.01_wp, 0.03_wp, 0.1_wp, 0.3_wp]
    real(wp), parameter :: rtol = 1.0e-6_wp, atol = 1.0e-8_wp
    ! tolerances for the error in the solution (relative to its size) and
    ! in the root time (relative)
    real(wp), parameter :: errtol = 1.0e-4_wp, roottol = 1.0e-4_wp
    integer, parameter :: ncase = 13
    integer, parameter :: mfs(ncase) = [10, 11, 12, 13, 14, 19, 21, 21, 21, 22, 23, 24, 29]
    integer, parameter :: jpres(ncase) = [0, 1, 2, 3, 3, 1, 0, 1, 3, 2, 3, 3, 1]

    real(wp) :: y(n), t, tout, rwork(lrw), err, errmax, troot
    integer :: iwork(liw), istate, k, i, nfail, jroot(1), nroot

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
        nroot = 0
        troot = -1.0_wp
        i = 1
        do while (i <= size(touts))
            tout = touts(i)
            jroot = 0
            call dlsodkr(fheat, [n], y, t, tout, 1, [rtol], [atol], 1, istate, 0, &
                         rwork, lrw, iwork, liw, jac_heat_kr, psol_heat, mfs(k), &
                         g_heat, 1, jroot)
            if (istate < 0) exit
            err = maxval(abs(y - exact(t)))/maxval(abs(exact(t)))
            errmax = max(errmax, err)
            if (istate == 3) then     ! a root: continue to the same TOUT
                nroot = nroot + 1
                troot = t
                istate = 2
            else
                i = i + 1
            end if
        end do
        err = abs(troot - root_time())/root_time()
        write (*, '(A,I3,A,I2,A,I3,A,ES10.2,A,I2,A,ES10.2)') 'mf =', mfs(k), '  jpre =', jpre, &
            '  istate =', istate, '  error =', errmax, '  roots =', nroot, '  root error =', err
        if (istate < 0 .or. errmax > errtol .or. nroot /= 1 .or. err > roottol) then
            write (*, '(A)') '   FAILED'
            nfail = nfail + 1
        end if
    end do

    if (nfail > 0) error stop 'dlsodkr_test: FAILED'
    write (*, '(A)') 'dlsodkr_test: all cases passed'
end program dlsodkr_test
