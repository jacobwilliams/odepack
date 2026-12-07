!>
!! Demonstration program for the DLSODAR package.
!! This is the version of 14 June 2001.
!!
!! This version is in double precision.
!!
!! The DLSODAR package is used to solve two simple problems,
!! one nonstiff and one intermittently stiff.
!! If the errors are too large, or other difficulty occurs,
!! a warning message is printed.  All output is on unit lout = 6.
!!
!! This version uses the odepack module (the object-oriented interface),
!! with lsodar_solver; its output is that of the original demo.
!-----------------------------------------------------------------------
program lsodar
use odepack
implicit none

type(lsodar_solver)  :: s
type(ode_stats)      :: st
real(wp)             :: er, ero, errt, rtol, t, tout, tzero, yt, atol(2), y(2)
integer              :: iout, jt, kroot, neq, nerr, nfea, istat
integer, allocatable :: jroot(:)

nerr = 0
!-----------------------------------------------------------------------
! First problem.
! The initial value problem is:
!   dy/dt = ((2*log(y) + 8)/t - 5)*y,  y(1) = 1,  1 .le. t .le. 6
! The solution is  y(t) = exp(-t**2 + 5*t - 4)
! The two root functions are:
!   g1 = ((2*log(y)+8)/t - 5)*y (= dy/dt)  (with root at t = 2.5),
!   g2 = log(y) - 2.2491  (with roots at t = 2.47 and 2.53)
!-----------------------------------------------------------------------
neq = 1
rtol = 1.0e-6_wp
atol(1) = 1.0e-6_wp
jt = 2
write (*, 99001) 1, rtol, atol(1), jt
99001 format(/' Demonstration program for DLSODAR package'//// &
             ' First problem'// &
             /' Problem is  dy/dt = ((2*log(y)+8)/t - 5)*y,  y(1) = 1' &
             //' Solution is  y(t) = exp(-t**2 + 5*t - 4)'// &
             ' Root functions are:'/10x, &
             ' g1 = dy/dt  (root at t = 2.5)'/10x, &
             ' g2 = log(y) - 2.2491  (roots at t = 2.47 and t = 2.53)' &
             //' itol =', i3, '   rtol =', d10.1, '   atol =', &
             d10.1//' jt =', i3///)
call s%initialize(neq, f1, jacobian=ODE_INTERNAL_JACOBIAN)
call s%set_tolerances(rtol, atol(1))
call s%set_roots(2, gr1)
call s%start(1.0_wp, [1.0_wp])

! Integrate to tout = 2, 3, 4, 5, 6.
tout = 2.0_wp
ero = 0.0_wp
outer1: do iout = 1, 5
    do
        call s%integrate(tout, y(1:1), istat)
        t = s%t()
        ! Print y and the error in y, and a warning if the error is too large.
        yt = exp(-t*t + 5.0_wp*t - 4.0_wp)
        er = y(1) - yt
        write (*, 99002) t, y(1), er
99002   format(' At t =', d15.7, 5x, 'y =', d15.7, 5x, 'error =', d12.4)
        if (istat < 0) exit outer1
        er = abs(er)/(rtol*abs(y(1)) + atol(1))
        ero = max(ero, er)
        if (er > 1000.0_wp) then
            write (*, 99003)
99003       format(//' Warning: error exceeds 1000 * tolerance'//)
            nerr = nerr + 1
        end if
        if (istat /= ODE_ROOT) then
            ! no root found: the next tout
            tout = tout + 1.0_wp
            exit
        end if
        ! a root was found: write it and check its location, then go on
        jroot = s%roots()
        write (*, 99004) t, jroot(1), jroot(2)
99004   format(/' Root found at t =', d15.7, 5x, 'jroot =', 2i5)
        if (jroot(1) == 1) errt = t - 2.5_wp
        if (jroot(2) == 1 .and. t <= 2.5_wp) errt = t - 2.47_wp
        if (jroot(2) == 1 .and. t > 2.5_wp) errt = t - 2.53_wp
        write (*, 99005) errt
99005   format(' Error in t location of root is', d12.4/)
        if (abs(errt) > 1.0e-3_wp) then
            write (*, 99006)
99006       format(//' Warning: root error exceeds 1.0d-3'//)
            nerr = nerr + 1
        end if
    end do
end do outer1

! Problem complete: the final statistics.
if (istat < 0) nerr = nerr + 1
st = s%stats()
nfea = st%f_evaluations
if (jt == 2) nfea = st%f_evaluations - neq*st%jacobian_evaluations
write (*, 99007) st%real_work, st%integer_work, st%steps, st%f_evaluations, nfea, &
    st%jacobian_evaluations, st%g_evaluations, ero
99007 format(//' Final statistics for this run:'/' rwork size =', i4, &
             '   iwork size =', i4/' number of steps =', &
             i5/' number of f-s   =', i5/' (excluding j-s) =', &
             i5/' number of j-s   =', i5/' number of g-s   =', &
             i5/' error overrun =', d10.2)

!-----------------------------------------------------------------------
! Second problem (Van der Pol oscillator).
! The initial value problem is (after reduction of 2nd order ODE):
!   dy1/dt = y2,  dy2/dt = 100*(1 - y1**2)*y2 - y1,
!   y1(0) = 2,  y2(0) = 0,  0 .le. t .le. 200
! The root function is  g = y1.
! An analytic solution is not known, but the zeros of y1 are known
! to 15 figures for purposes of checking the accuracy.
!-----------------------------------------------------------------------
rtol = 1.0e-6_wp
atol = [1.0e-6_wp, 1.0e-4_wp]
write (*, 99008) 2, rtol, atol(1), atol(2)
99008 format(////80('*')//' Second problem (Van der Pol oscillator)'// &
             ' Problem is dy1/dt = y2,  dy2/dt = 100*(1-y1**2)*y2 - y1' &
             /'            y1(0) = 2,  y2(0) = 0'// &
             ' Root function is  g = y1'//' itol =', i3, '   rtol =', &
             d10.1, '   atol =', 2d10.1)
do jt = 1, 2
    neq = 2
    call s%initialize(neq, f2, jac2, jacobian=jt)
    call s%set_tolerances(rtol, atol)
    call s%set_roots(1, gr2)
    call s%start(0.0_wp, [2.0_wp, 0.0_wp])
    tout = 20.0_wp
    write (*, 99009) jt
99009 format(///' Solution with jt =', i2//)
    ! Integrate to tout = 20, 40, ..., 200.
    outer2: do iout = 1, 10
        do
            call s%integrate(tout, y, istat)
            t = s%t()
            write (*, 99010) t, y(1), y(2)
99010       format(' At t =', d15.7, 5x, 'y1 =', d15.7, 5x, 'y2 =', d15.7)
            if (istat < 0) exit outer2
            if (istat /= ODE_ROOT) then
                tout = tout + 20.0_wp
                exit
            end if
            write (*, 99011) t
99011       format(/' Root found at t =', d15.7)
            kroot = int(t/81.2_wp + 0.5_wp)
            tzero = 81.17237787055_wp + (kroot - 1)*81.41853556212_wp
            errt = t - tzero
            write (*, 99012) errt
99012       format(' Error in t location of root is', d12.4//)
            if (abs(errt) > 1.0e-1_wp) then
                write (*, 99013)
99013           format(//' Warning: root error exceeds 1.0d-1'//)
                nerr = nerr + 1
            end if
        end do
    end do outer2

    if (istat < 0) nerr = nerr + 1
    st = s%stats()
    nfea = st%f_evaluations
    if (jt == 2) nfea = st%f_evaluations - neq*st%jacobian_evaluations
    write (*, 99014) st%real_work, st%integer_work, st%steps, st%f_evaluations, nfea, &
        st%jacobian_evaluations, st%g_evaluations
99014 format(//' Final statistics for this run:'/'  rwork size =', &
             i4, '   iwork size =', i4/'  number of steps =', &
             i5/'  number of f-s   =', i5/'  (excluding j-s) =', &
             i5/'  number of j-s   =', i5/'  number of g-s   =', i5)
end do

write (*, 99015) nerr
99015 format(///' Total number of errors encountered =', i3)

contains

subroutine f1(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot(1) = ((2.0_wp*log(y(1)) + 8.0_wp)/t - 5.0_wp)*y(1)
end subroutine f1

subroutine gr1(me, t, y, groot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: groot(:)
    groot(1) = ((2.0_wp*log(y(1)) + 8.0_wp)/t - 5.0_wp)*y(1)
    groot(2) = log(y(1)) - 2.2491_wp
end subroutine gr1

subroutine f2(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot(1) = y(2)
    ydot(2) = 100.0_wp*(1.0_wp - y(1)*y(1))*y(2) - y(1)
end subroutine f2

subroutine jac2(me, t, y, ml, mu, pd)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: ml, mu
    real(wp), intent(inout)          :: pd(:,:)
    pd(1, 1) = 0.0_wp
    pd(1, 2) = 1.0_wp
    pd(2, 1) = -200.0_wp*y(1)*y(2) - 1.0_wp
    pd(2, 2) = 100.0_wp*(1.0_wp - y(1)*y(1))
end subroutine jac2

subroutine gr2(me, t, y, groot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: groot(:)
    groot(1) = y(1)
end subroutine gr2

end program lsodar
