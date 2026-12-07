!> The example of the DLSODE documentation (the Robertson chemical kinetics
!! problem), with lsode_solver.
program dlsode_ex
use odepack
implicit none

type(lsode_solver) :: s
type(ode_stats)    :: st
real(wp)           :: rtol, t, tout, y(3)
real(wp)           :: atol(3)
integer            :: iout, istat

call reference()

rtol = 1.0e-4_wp
atol(1) = 1.0e-6_wp
atol(2) = 1.0e-10_wp
atol(3) = 1.0e-6_wp
call s%initialize(3, fex, jex, method=ODE_BDF, jacobian=ODE_USER_JACOBIAN)   ! (MF = 21)
call s%set_tolerances(rtol, atol)
call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp])
tout = 0.4_wp
do iout = 1, 12
    call s%integrate(tout, y, istat)
    t = s%t()
    write (6, 99010) t, y(1), y(2), y(3)
99010 format(' At t =', d12.4, '   y =', 3D14.6)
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
99030 format(/' No. steps =', i4, ',  No. f-s =', i4, ',  No. J-s =', i4)

contains

subroutine fex(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    ydot(1) = -0.04_wp*y(1) + 1.0e4_wp*y(2)*y(3)
    ydot(3) = 3.0e7_wp*y(2)*y(2)
    ydot(2) = -ydot(1) - ydot(3)
end subroutine fex

subroutine jex(me, t, y, ml, mu, pd)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: ml, mu
    real(wp), intent(inout)          :: pd(:,:)
    pd(1, 1) = -0.04_wp
    pd(1, 2) = 1.0e4_wp*y(3)
    pd(1, 3) = 1.0e4_wp*y(2)
    pd(2, 1) = 0.04_wp
    pd(2, 3) = -pd(1, 3)
    pd(3, 2) = 6.0e7_wp*y(2)
    pd(2, 2) = -pd(1, 2) - pd(3, 2)
end subroutine jex

subroutine reference()
    implicit none
    integer                      :: i
    character(len=:),allocatable :: original(:)
    write(*,'(a)') '>PROCEDURE dlsode'
    original = [ CHARACTER(LEN=128) :: &
                 '     The output from this program (on a Cray-1 in single precision)',&
                 '     is as follows.',&
                 '',&
                 '     At t =  4.0000e-01   y =  9.851726e-01  3.386406e-05  1.479357e-02',&
                 '     At t =  4.0000e+00   y =  9.055142e-01  2.240418e-05  9.446344e-02',&
                 '     At t =  4.0000e+01   y =  7.158050e-01  9.184616e-06  2.841858e-01',&
                 '     At t =  4.0000e+02   y =  4.504846e-01  3.222434e-06  5.495122e-01',&
                 '     At t =  4.0000e+03   y =  1.831701e-01  8.940379e-07  8.168290e-01',&
                 '     At t =  4.0000e+04   y =  3.897016e-02  1.621193e-07  9.610297e-01',&
                 '     At t =  4.0000e+05   y =  4.935213e-03  1.983756e-08  9.950648e-01',&
                 '     At t =  4.0000e+06   y =  5.159269e-04  2.064759e-09  9.994841e-01',&
                 '     At t =  4.0000e+07   y =  5.306413e-05  2.122677e-10  9.999469e-01',&
                 '     At t =  4.0000e+08   y =  5.494530e-06  2.197825e-11  9.999945e-01',&
                 '     At t =  4.0000e+09   y =  5.129458e-07  2.051784e-12  9.999995e-01',&
                 '     At t =  4.0000e+10   y = -7.170603e-08 -2.868241e-13  1.000000e+00',&
                 '']

    write(*,'(a)') (trim(original(i)),i=1,size(original))
    write(*,'(a)') ' >NOW IT PRODUCES'
end subroutine reference

end program dlsode_ex
