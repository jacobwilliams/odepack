!> Test of lsodpk_solver (DLSODPK): the heat equation (see heat_problem) with every method
!! flag and preconditioner type, checked against the exact solution.
program dlsodpk_test
use odepack
use heat_problem
implicit none

real(wp), parameter :: touts(4) = [0.01_wp, 0.03_wp, 0.1_wp, 0.3_wp]
real(wp), parameter :: rtol = 1.0e-6_wp, atol = 1.0e-8_wp
! tolerance for the error, relative to the size of the solution
real(wp), parameter :: errtol = 1.0e-4_wp
integer, parameter  :: ncase = 13
integer, parameter  :: mfs(ncase) = [10, 11, 12, 13, 14, 19, 21, 21, 21, 22, 23, 24, 29]
integer, parameter  :: jpres(ncase) = [0, 1, 2, 3, 3, 1, 0, 1, 3, 2, 3, 3, 1]

type(lsodpk_solver) :: s
type(ode_stats)     :: st
real(wp)            :: y(n), err, errmax
integer             :: istat, k, i, nfail

nfail = 0
do k = 1, ncase
    jpre = jpres(k)
    call s%initialize(n, heat, heat_psetup, heat_psol, method=mfs(k)/10, krylov=mod(mfs(k), 10), &
                      preconditioning=jpre, lwp=2*n, liwp=1)
    call s%set_tolerances(rtol, atol)
    call s%start(0.0_wp, y0())
    errmax = 0.0_wp
    do i = 1, size(touts)
        call s%integrate(touts(i), y, istat)
        if (istat < 0) exit
        err = maxval(abs(y - exact(s%t())))/maxval(abs(exact(s%t())))
        errmax = max(errmax, err)
    end do
    st = s%stats()
    write (*, '(A,I3,A,I2,A,I3,A,ES10.2,A,4I6)') 'mf =', mfs(k), '  jpre =', jpre, &
        '  status =', istat, '  error =', errmax, &
        '  nst, nfe, nni, nli =', st%steps, st%f_evaluations, st%nonlinear_iterations, st%linear_iterations
    if (istat < 0 .or. errmax > errtol) then
        write (*, '(A)') '   FAILED'
        nfail = nfail + 1
    end if
end do

if (nfail > 0) error stop 'dlsodpk_test: FAILED'
write (*, '(A)') 'dlsodpk_test: all cases passed'
end program dlsodpk_test
