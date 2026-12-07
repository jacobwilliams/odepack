!> The example of the DLSODAR documentation (the Robertson chemical
!! kinetics problem, with two root functions), with lsodar_solver.
program dlsodar_ex
use odepack
implicit none

type(lsodar_solver) :: s
type(ode_stats)     :: st
real(wp)            :: rtol, t, tout, y(3)
real(wp)            :: atol(3)
integer             :: iout, istat, jroot(2)

call reference()

rtol = 1.0e-4_wp
atol(1) = 1.0e-6_wp
atol(2) = 1.0e-10_wp
atol(3) = 1.0e-6_wp
call s%initialize(3, fex, jacobian=ODE_INTERNAL_JACOBIAN)   ! (JT = 2)
call s%set_tolerances(rtol, atol)
call s%set_roots(2, gex)
y(1) = 1.0_wp
y(2) = 0.0_wp
y(3) = 0.0_wp
t = 0.0_wp
call s%start(t, y)
tout = 0.4_wp
do iout = 1, 12
    do
        call s%integrate(tout, y, istat)
        t = s%t()
        write (6, 99010) t, y(1), y(2), y(3)
99010   format(' At t =', d12.4, '   Y =', 3D14.6)
        if (istat < 0) then
            write (6, 99020) istat
99020       format(///' Error halt.. ISTATE =', i3)
            stop 1
        else if (istat == ODE_SUCCESS) then
            tout = tout*10.0_wp
            exit
        else
            jroot = s%roots()
            write (6, 99030) jroot(1), jroot(2)
99030       format(5x, ' The above line is a root,  JROOT =', 2I5)
        end if
    end do
end do
st = s%stats()
write (6, 99040) st%steps, st%f_evaluations, st%jacobian_evaluations, st%g_evaluations, &
    st%method_used, st%t_switch
99040 format(/' No. steps =', i4, '  No. f-s =', i4, '  No. J-s =', i4, &
             '  No. g-s =', i4/' Method last used =', i2, &
             '   Last switch was at t =', d12.4)

contains

subroutine fex(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot(1) = -0.04_wp*y(1) + 1.0e4_wp*y(2)*y(3)
    ydot(3) = 3.0e7_wp*y(2)*y(2)
    ydot(2) = -ydot(1) - ydot(3)
end subroutine fex

subroutine gex(me, t, y, gout)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: gout(:)
    gout(1) = y(1) - 1.0e-4_wp
    gout(2) = y(3) - 1.0e-2_wp
end subroutine gex

subroutine reference()
    implicit none
    integer                      :: i
    character(len=:),allocatable :: original(:)
    write(*,'(a)') '>PROCEDURE dlsodar'
    original = [ CHARACTER(LEN=128) :: &
                 ' The output of this program (on a CDC-7600 in single precision)',&
                 ' is as follows:',&
                 '',&
                 '   At t =  2.6400e-01   y =  9.899653e-01  3.470563e-05  1.000000e-02',&
                 '        The above line is a root,  JROOT =    0    1',&
                 '   At t =  4.0000e-01   Y =  9.851712e-01  3.386380e-05  1.479493e-02',&
                 '   At t =  4.0000e+00   Y =  9.055333e-01  2.240655e-05  9.444430e-02',&
                 '   At t =  4.0000e+01   Y =  7.158403e-01  9.186334e-06  2.841505e-01',&
                 '   At t =  4.0000e+02   Y =  4.505250e-01  3.222964e-06  5.494717e-01',&
                 '   At t =  4.0000e+03   Y =  1.831975e-01  8.941774e-07  8.168016e-01',&
                 '   At t =  4.0000e+04   Y =  3.898730e-02  1.621940e-07  9.610125e-01',&
                 '   At t =  4.0000e+05   Y =  4.936363e-03  1.984221e-08  9.950636e-01',&
                 '   At t =  4.0000e+06   Y =  5.161831e-04  2.065786e-09  9.994838e-01',&
                 '   At t =  2.0745e+07   Y =  1.000000e-04  4.000395e-10  9.999000e-01',&
                 '        The above line is a root,  JROOT =    1    0',&
                 '   At t =  4.0000e+07   Y =  5.179817e-05  2.072032e-10  9.999482e-01',&
                 '   At t =  4.0000e+08   Y =  5.283401e-06  2.113371e-11  9.999947e-01',&
                 '   At t =  4.0000e+09   Y =  4.659031e-07  1.863613e-12  9.999995e-01',&
                 '   At t =  4.0000e+10   Y =  1.404280e-08  5.617126e-14  1.000000e+00',&
                 '',&
                 '   No. steps = 361  No. f-s = 693  No. J-s =  64  No. g-s = 390',&
                 '   Method last used = 2   Last switch was at t =  6.0092e-03',&
                 '']

    write(*,'(a)') (trim(original(i)),i=1,size(original))
    write(*,'(a)') ' >NOW IT PRODUCES'
end subroutine reference

end program dlsodar_ex
