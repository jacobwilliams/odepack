!> The example of the DLSODI documentation (the Robertson chemical kinetics
!! problem, as a differential-algebraic system), with lsodi_solver.
program dlsodi_ex
use odepack
implicit none

type(lsodi_solver) :: s
type(ode_stats)    :: st
real(wp)           :: rtol, t, tout, y(3), ydoti(3)
real(wp)           :: atol(3)
integer            :: iout, istat

call reference()

rtol = 1.0e-4_wp
atol(1) = 1.0e-6_wp
atol(2) = 1.0e-10_wp
atol(3) = 1.0e-6_wp
call s%initialize(3, resid, aplusp, dgbydy, method=ODE_BDF, jacobian=ODE_USER_JACOBIAN)   ! (MF = 21)
call s%set_tolerances(rtol, atol)
y(1) = 1.0_wp
y(2) = 0.0_wp
y(3) = 0.0_wp
ydoti(1) = -0.04_wp
ydoti(2) = 0.04_wp
ydoti(3) = 0.0_wp
t = 0.0_wp
call s%start(t, y)
call s%set_initial_derivative(ydoti)   ! (ISTATE = 1)
tout = 0.4_wp
do iout = 1, 12
    call s%integrate(tout, y, istat)
    t = s%t()
    write (6, 99010) t, y(1), y(2), y(3)
99010 format(' At t =', d12.4, '   Y =', 3D14.6)
    if (istat < 0) then
        write (6, 99020) istat
99020   format(///' Error halt.. ISTATE =', i3)
        stop 1
    else
        tout = tout*10.0_wp
    end if
end do
st = s%stats()
write (6, 99030) st%steps, st%f_evaluations, st%jacobian_evaluations
99030 format(/' No. steps =', i4, '  No. r-s =', i4, '  No. J-s =', i4)

contains

subroutine resid(me, t, y, s, r, ires)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), s(:)
    real(wp), intent(out)            :: r(:)
    integer, intent(inout)           :: ires
    r(1) = -0.04_wp*y(1) + 1.0e4_wp*y(2)*y(3) - s(1)
    r(2) = 0.04_wp*y(1) - 1.0e4_wp*y(2)*y(3) - 3.0e7_wp*y(2)*y(2) - s(2)
    r(3) = y(1) + y(2) + y(3) - 1.0_wp
end subroutine resid

subroutine aplusp(me, t, y, ml, mu, p)
    !! add A to p
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: ml, mu
    real(wp), intent(inout)          :: p(:,:)
    p(1, 1) = p(1, 1) + 1.0_wp
    p(2, 2) = p(2, 2) + 1.0_wp
end subroutine aplusp

subroutine dgbydy(me, t, y, s, ml, mu, p)
    !! dr/dy (= dg/dy)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), s(:)
    integer, intent(in)              :: ml, mu
    real(wp), intent(inout)          :: p(:,:)
    p(1, 1) = -0.04_wp
    p(1, 2) = 1.0e4_wp*y(3)
    p(1, 3) = 1.0e4_wp*y(2)
    p(2, 1) = 0.04_wp
    p(2, 2) = -1.0e4_wp*y(3) - 6.0e7_wp*y(2)
    p(2, 3) = -1.0e4_wp*y(2)
    p(3, 1) = 1.0_wp
    p(3, 2) = 1.0_wp
    p(3, 3) = 1.0_wp
end subroutine dgbydy

subroutine reference()
    implicit none
    integer                      :: i
    character(len=:),allocatable :: original(:)
    write(*,'(a)') '>PROCEDURE dlsodi'
    original = [ CHARACTER(LEN=128) :: &
                 ' The output of this program (on a CDC-7600 in single precision)',&
                 ' is as follows:',&
                 '',&
                 '   At t =  4.0000e-01   Y =  9.851726e-01  3.386406e-05  1.479357e-02',&
                 '   At t =  4.0000e+00   Y =  9.055142e-01  2.240418e-05  9.446344e-02',&
                 '   At t =  4.0000e+01   Y =  7.158050e-01  9.184616e-06  2.841858e-01',&
                 '   At t =  4.0000e+02   Y =  4.504846e-01  3.222434e-06  5.495122e-01',&
                 '   At t =  4.0000e+03   Y =  1.831701e-01  8.940379e-07  8.168290e-01',&
                 '   At t =  4.0000e+04   Y =  3.897016e-02  1.621193e-07  9.610297e-01',&
                 '   At t =  4.0000e+05   Y =  4.935213e-03  1.983756e-08  9.950648e-01',&
                 '   At t =  4.0000e+06   Y =  5.159269e-04  2.064759e-09  9.994841e-01',&
                 '   At t =  4.0000e+07   Y =  5.306413e-05  2.122677e-10  9.999469e-01',&
                 '   At t =  4.0000e+08   Y =  5.494532e-06  2.197826e-11  9.999945e-01',&
                 '   At t =  4.0000e+09   Y =  5.129457e-07  2.051784e-12  9.999995e-01',&
                 '   At t =  4.0000e+10   Y = -7.170472e-08 -2.868188e-13  1.000000e+00',&
                 '',&
                 '   No. steps = 330  No. r-s = 404  No. J-s =  69',&
                 '',&
                 '']

    write(*,'(a)') (trim(original(i)),i=1,size(original))
    write(*,'(a)') ' >NOW IT PRODUCES'
end subroutine reference

end program dlsodi_ex
