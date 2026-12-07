!> Test of lsodkr_solver (DLSODKR): the heat equation (see heat_problem) with every method
!! flag and preconditioner type, checked against the exact solution, and
!! the root of y(n/2) = 0.5 checked against its exact time.
program dlsodkr_test
use odepack
use heat_problem
implicit none

real(wp), parameter :: touts(4) = [0.01_wp, 0.03_wp, 0.1_wp, 0.3_wp]
real(wp), parameter :: rtol = 1.0e-6_wp, atol = 1.0e-8_wp
! tolerances for the error in the solution (relative to its size) and
! in the root time (relative)
real(wp), parameter :: errtol = 1.0e-4_wp, roottol = 1.0e-4_wp
integer, parameter  :: ncase = 13
integer, parameter  :: mfs(ncase) = [10, 11, 12, 13, 14, 19, 21, 21, 21, 22, 23, 24, 29]
integer, parameter  :: jpres(ncase) = [0, 1, 2, 3, 3, 1, 0, 1, 3, 2, 3, 3, 1]

type(lsodkr_solver) :: s
real(wp)            :: y(n), t, err, errmax, troot
integer             :: istat, k, i, nfail, nroot

nfail = 0
do k = 1, ncase
    jpre = jpres(k)
    call s%initialize(n, heat, heat_psetup, heat_psol, method=mfs(k)/10, krylov=mod(mfs(k), 10), &
                      preconditioning=jpre, lwp=2*n, liwp=1)
    call s%set_tolerances(rtol, atol)
    call s%set_roots(1, heat_g)
    call s%start(0.0_wp, y0())
    errmax = 0.0_wp
    nroot = 0
    troot = -1.0_wp
    i = 1
    do while (i <= size(touts))
        call s%integrate(touts(i), y, istat)
        if (istat < 0) exit
        t = s%t()
        err = maxval(abs(y - exact(t)))/maxval(abs(exact(t)))
        errmax = max(errmax, err)
        if (istat == ODE_ROOT) then     ! a root: continue to the same tout
            nroot = nroot + 1
            troot = t
        else
            i = i + 1
        end if
    end do
    err = abs(troot - root_time())/root_time()
    write (*, '(A,I3,A,I2,A,I3,A,ES10.2,A,I2,A,ES10.2)') 'mf =', mfs(k), '  jpre =', jpre, &
        '  status =', istat, '  error =', errmax, '  roots =', nroot, '  root error =', err
    if (istat < 0 .or. errmax > errtol .or. nroot /= 1 .or. err > roottol) then
        write (*, '(A)') '   FAILED'
        nfail = nfail + 1
    end if
end do

if (nfail > 0) error stop 'dlsodkr_test: FAILED'
write (*, '(A)') 'dlsodkr_test: all cases passed'
end program dlsodkr_test
