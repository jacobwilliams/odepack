!>
!! Demonstration program for the DLSODA package.
!! This is the version of 14 June 2001.
!!
!! This version is in double precision.
!!
!! The package is used to solve two simple problems,
!! one with a full Jacobian, the other with a banded Jacobian,
!! with the 2 appropriate values of jt in each case.
!! If the errors are too large, or other difficulty occurs,
!! a warning message is printed.  All output is on unit lout = 6.
!!
!! This version uses the odepack module (the object-oriented interface),
!! with lsoda_solver; its output is that of the original demo.
!!-----------------------------------------------------------------------
program lsoda
use odepack
implicit none

real(wp), parameter :: rtol = 0.0_wp
real(wp), parameter :: tout1 = 16.921743_wp, dtout = 17.341162_wp
real(wp), parameter :: alph1 = 1.0_wp, alph2 = 1.0_wp
integer, parameter  :: ng = 5, itol = 1
integer, parameter  :: ml = 5, mu = 0

type(lsoda_solver)    :: s
type(ode_stats)       :: st
real(wp)              :: atol, dtout0, dtout1, er, erm, ero, t, tout
real(wp), allocatable :: y(:)
integer               :: iout, jt, mband, neq, nerr, nfea, nout, istat

nerr = 0
atol = 1.0e-8_wp

! First problem
neq = 2
nout = 4
write (*, 99001) neq, itol, rtol, atol
99001 format(/'Demonstration program for DLSODA package'//// &
             ' Problem 1:   Van der Pol oscillator:'/ &
             '              xdotdot - 20*(1 - x**2)*xdot + x = 0, ', &
             '   x(0) = 2, xdot(0) = 0'/' neq =', i2/' itol =', i3, &
             '   rtol =', d10.1, '   atol =', d10.1//)
do jt = 1, 2
    write (*, 99002) jt
99002 format(//' Solution with jt =', &
             i3//'  t               x               xdot       meth', &
             '   nq     h           tsw'//)
    call s%initialize(neq, f1, jac1, jacobian=jt)
    call s%set_tolerances(rtol, atol)
    call s%start(0.0_wp, [2.0_wp, 0.0_wp])
    allocate (y(neq))
    dtout0 = 0.5_wp*tout1
    dtout1 = 0.5_wp*dtout
    tout = dtout0
    ero = 0.0_wp
    do iout = 1, nout
        call s%integrate(tout, y, istat)
        st = s%stats()
        t = s%t()
        write (*, 99003) t, y(1), y(2), st%method_used, st%last_order, st%last_step, st%t_switch
99003   format(d12.5, d16.5, d14.3, 2i6, 2d13.3)
        if (istat < 0) exit
        if (mod(iout, 2) == 0) then
            er = abs(y(1))
            ero = max(ero, er)
            if (er > 1.0e-2_wp) then
                write (*, 99010)
                nerr = nerr + 1
            end if
        end if
        if (iout == 1) tout = tout + dtout0
        if (iout > 1) tout = tout + dtout1
    end do
    if (istat < 0) nerr = nerr + 1
    st = s%stats()
    nfea = st%f_evaluations
    if (jt == 2) nfea = st%f_evaluations - neq*st%jacobian_evaluations
    write (*, 99004) st%real_work, st%integer_work, st%steps, st%f_evaluations, nfea, &
        st%jacobian_evaluations, ero
99004 format(//' Final statistics for this run:'/' rwork size =', i4, &
             '   iwork size =', i4/' number of steps =', &
             i5/' number of f-s   =', i5/' (excluding J-s) =', &
             i5/' number of J-s   =', i5/' max. error at root =', &
             d10.2)
    deallocate (y)
end do

! Second problem
neq = 25
mband = ml + mu + 1
atol = 1.0e-6_wp
nout = 5
write (*, 99005) neq, ml, mu, itol, rtol, atol
99005 format(///80('-')///' Problem 2: ydot = A * y , where', &
             '  A is a banded lower triangular matrix'/ &
             '            derived from 2-D advection PDE'/' neq =', i3, &
             '   ml =', i2, '   mu =', i2/' itol =', i3, '   rtol =', d10.1, &
             '   atol =', d10.1//)
do jt = 4, 5
    write (*, 99006) jt
99006 format(//' Solution with jt =', &
             i3//'     t             max.err.     meth   ', &
             'nq      h            tsw'//)
    call s%initialize(neq, f2, jac2, jacobian=jt - 3, ml=ml, mu=mu)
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
        write (*, 99007) t, erm, st%method_used, st%last_order, st%last_step, st%t_switch
99007   format(d15.5, d14.3, 2i6, 2d14.3)
        if (istat < 0) exit
        er = erm/atol
        ero = max(ero, er)
        if (er > 1000.0_wp) then
            write (*, 99010)
            nerr = nerr + 1
        end if
        tout = tout*10.0_wp
    end do
    if (istat < 0) nerr = nerr + 1
    st = s%stats()
    nfea = st%f_evaluations
    if (jt == 5) nfea = st%f_evaluations - mband*st%jacobian_evaluations
    write (*, 99008) st%real_work, st%integer_work, st%steps, st%f_evaluations, nfea, &
        st%jacobian_evaluations, ero
99008 format(//' Final statistics for this run:'/' rwork size =', i4, &
             '   iwork size =', i4/' number of steps =', &
             i5/' number of f-s   =', i5/' (excluding J-s) =', &
             i5/' number of J-s   =', i5/' error overrun =', d10.2)
    deallocate (y)
end do
write (*, 99009) nerr
99009 format(///' Number of errors encountered =', i3)
99010 format(//' Warning: value at root exceeds 1.0d-2'//)

contains

subroutine f1(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot(1) = y(2)
    ydot(2) = 20.0_wp*(1.0_wp - y(1)*y(1))*y(2) - y(1)
end subroutine f1

subroutine jac1(me, t, y, ml, mu, pd)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: ml, mu
    real(wp), intent(inout)          :: pd(:,:)
    pd(1, 1) = 0.0_wp
    pd(1, 2) = 1.0_wp
    pd(2, 1) = -40.0_wp*y(1)*y(2) - 1.0_wp
    pd(2, 2) = 20.0_wp*(1.0_wp - y(1)*y(1))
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

end program lsoda
