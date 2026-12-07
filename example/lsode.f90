!>
!! Demonstration program for the DLSODE package.
!! This is the version of 14 June 2001.
!!
!! This version is in double precision.
!!
!! The package is used to solve two simple problems,
!! one with a full Jacobian, the other with a banded Jacobian,
!! with all 8 of the appropriate values of mf in each case.
!! If the errors are too large, or other difficulty occurs,
!! a warning message is printed.  All output is on unit lout = 6.
!!
!! This version uses the odepack module (the object-oriented interface),
!! with lsode_solver; its output is that of the original demo.
!-----------------------------------------------------------------------
program lsode
use odepack
implicit none

real(wp), parameter :: rtol = 0.0_wp, atol = 1.0e-6_wp
real(wp), parameter :: tout1 = 1.39283880203_wp, dtout = 2.214773875_wp
real(wp), parameter :: alph1 = 1.0_wp, alph2 = 1.0_wp
integer, parameter  :: ng = 5
integer, parameter  :: itol = 1

type(lsode_solver)    :: s
type(ode_stats)       :: st
real(wp)              :: er, erm, ero, t, tout
real(wp), allocatable :: y(:)
integer               :: iout, meth, miter, mf, neq, nerr, nfea, nout, mband, istat
integer, parameter    :: ml = 5, mu = 0

nerr = 0

! First problem
neq = 2
nout = 4
write (*, 99001) neq, itol, rtol, atol
99001 format(/' Demonstration program for DLSODE package'// &
             /' Problem 1:  Van der Pol oscillator:'/ &
             '  xdotdot - 3*(1 - x**2)*xdot + x = 0, ', &
             '   x(0) = 2, xdot(0) = 0'/' neq =', i2/' itol =', i3, &
             '   rtol =', d10.1, '   atol =', d10.1//)
do meth = 1, 2
    do miter = 0, 3
        mf = 10*meth + miter
        write (*, 99002) mf
99002   format(///' Solution with mf =', i3//5x, &
               't               x               xdot       nq      h'//)
        call s%initialize(neq, f1, jac1, method=meth, jacobian=miter)
        call s%set_tolerances(rtol, atol)
        call s%start(0.0_wp, [2.0_wp, 0.0_wp])
        allocate (y(neq))
        tout = tout1
        ero = 0.0_wp
        do iout = 1, nout
            call s%integrate(tout, y, istat)
            st = s%stats()
            t = s%t()
            write (*, 99003) t, y(1), y(2), st%last_order, st%last_step
99003       format(d15.5, d16.5, d14.3, i5, d14.3)
            if (istat < 0) exit
            if (mod(iout, 2) == 0) then
                er = abs(y(1))/atol
                ero = max(ero, er)
                if (er > 1000.0_wp) then
                    write (*, 99008)
                    nerr = nerr + 1
                end if
            end if
            tout = tout + dtout
        end do
        if (istat < 0) nerr = nerr + 1
        st = s%stats()
        nfea = st%f_evaluations
        if (miter == 2) nfea = st%f_evaluations - neq*st%jacobian_evaluations
        if (miter == 3) nfea = st%f_evaluations - st%jacobian_evaluations
        write (*, 99009) st%real_work, st%integer_work, st%steps, st%f_evaluations, nfea, &
            st%jacobian_evaluations, ero
        deallocate (y)
    end do
end do

! Second problem
neq = 25
mband = ml + mu + 1
nout = 5
write (*, 99004) neq, ml, mu, itol, rtol, atol
99004 format(///70('-')///' Problem 2: ydot = A * y , where', &
             '  A is a banded lower triangular matrix'/12x, &
             'derived from 2-D advection PDE'/' neq =', i3, '   ml =', i2, &
             '   mu =', i2/' itol =', i3, '   rtol =', d10.1, '   atol =', &
             d10.1//)
do meth = 1, 2
    do miter = 0, 5
        if (miter == 1 .or. miter == 2) cycle
        mf = 10*meth + miter
        write (*, 99005) mf
99005   format(///' Solution with mf =', i3//5x, &
               't             max.err.     nq      h'//)
        select case (miter)
        case (4, 5)
            call s%initialize(neq, f2, jac2, method=meth, jacobian=miter - 3, ml=ml, mu=mu)
        case default
            call s%initialize(neq, f2, jac2, method=meth, jacobian=miter)
        end select
        call s%set_tolerances(rtol, atol)
        allocate (y(neq))
        y = 0.0_wp
        y(1) = 1.0_wp
        call s%start(0.0_wp, y)
        tout = 0.01_wp
        ero = 0.0_wp
        do iout = 1, nout
            call s%integrate(tout, y, istat)
            t = s%t()
            call edit2(y, t, erm)
            st = s%stats()
            write (*, 99006) t, erm, st%last_order, st%last_step
99006       format(d15.5, d14.3, i5, d14.3)
            if (istat < 0) exit
            er = erm/atol
            ero = max(ero, er)
            if (er > 1000.0_wp) then
                write (*, 99008)
                nerr = nerr + 1
            end if
            tout = tout*10.0_wp
        end do
        if (istat < 0) nerr = nerr + 1
        st = s%stats()
        nfea = st%f_evaluations
        if (miter == 5) nfea = st%f_evaluations - mband*st%jacobian_evaluations
        if (miter == 3) nfea = st%f_evaluations - st%jacobian_evaluations
        write (*, 99009) st%real_work, st%integer_work, st%steps, st%f_evaluations, nfea, &
            st%jacobian_evaluations, ero
        deallocate (y)
    end do
end do
write (*, 99007) nerr
99007 format(////' Number of errors encountered =', i3)
99008 format(//' Warning: error exceeds 1000 * tolerance'//)
99009 format(//' Final statistics for this run:'/' rwork size =', i4, &
             '   iwork size =', i4/' number of steps =', &
             i5/' number of f-s   =', i5/' (excluding J-s) =', &
             i5/' number of J-s   =', i5/' error overrun =', d10.2)

contains

subroutine f1(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot(1) = y(2)
    ydot(2) = 3.0_wp*(1.0_wp - y(1)*y(1))*y(2) - y(1)
end subroutine f1

subroutine jac1(me, t, y, ml, mu, pd)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: ml, mu
    real(wp), intent(inout)          :: pd(:,:)
    pd(1, 1) = 0.0_wp
    pd(1, 2) = 1.0_wp
    pd(2, 1) = -6.0_wp*y(1)*y(2) - 1.0_wp
    pd(2, 2) = 3.0_wp*(1.0_wp - y(1)*y(1))
end subroutine jac1

subroutine f2(me, t, y, ydot)
    !! ydot = A y, A from a 2-D advection PDE on an ng by ng grid
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    real(wp)                         :: d
    integer                          :: i, j, k
    do j = 1, ng
        do i = 1, ng
            k = i + (j - 1)*ng
            d = -2.0_wp*y(k)
            if (i /= 1) d = d + y(k - 1)*alph1
            if (j /= 1) d = d + y(k - ng)*alph2
            ydot(k) = d
        end do
    end do
end subroutine f2

subroutine jac2(me, t, y, ml, mu, pd)
    !! the banded Jacobian: pd(i-j+mu+1, j) = df_i/dy_j
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: ml, mu
    real(wp), intent(inout)          :: pd(:,:)
    integer                          :: j, mband, mu1, mu2
    mband = ml + mu + 1
    mu1 = mu + 1
    mu2 = mu + 2
    do j = 1, size(y)
        pd(mu1, j) = -2.0_wp
        pd(mu2, j) = alph1
        pd(mband, j) = alph2
    end do
    do j = ng, size(y), ng
        pd(mu2, j) = 0.0_wp
    end do
end subroutine jac2

subroutine edit2(y, t, erm)
    !! the maximum error of y at t
    real(wp), intent(in)  :: y(:), t
    real(wp), intent(out) :: erm
    real(wp)              :: a1, a2, er, ex, yt
    integer               :: i, j, k
    erm = 0.0_wp
    if (t == 0.0_wp) return
    ex = 0.0_wp
    if (t <= 30.0_wp) ex = exp(-2.0_wp*t)
    a2 = 1.0_wp
    do j = 1, ng
        a1 = 1.0_wp
        do i = 1, ng
            k = i + (j - 1)*ng
            yt = t**(i + j - 2)*ex*a1*a2
            er = abs(y(k) - yt)
            erm = max(erm, er)
            a1 = a1*alph1/i
        end do
        a2 = a2*alph2/j
    end do
end subroutine edit2

end program lsode
