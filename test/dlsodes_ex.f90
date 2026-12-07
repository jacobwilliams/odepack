!> The example of the DLSODES documentation (a chemical kinetics problem
!! with 12 species and a sparse Jacobian), with lsodes_solver.
program dlsodes_ex
use odepack
implicit none

integer, parameter  :: neq = 12
type(lsodes_solver) :: s
type(ode_stats)     :: st
real(wp)            :: atol, rtol, t, tout, y(neq)
integer             :: i, iout, nnzlu, istat

call reference()

rtol = 1.0e-4_wp
atol = 1.0e-6_wp
! (MF = 121: the structure from calls of jac, which also gives the Jacobian)
call s%initialize(neq, fex, jex, method=ODE_BDF, jacobian=ODE_USER_JACOBIAN, sparsity=ODE_SPARSITY_FROM_JAC)
call s%set_tolerances(rtol, atol)
do i = 1, neq
    y(i) = 0.0_wp
end do
y(1) = 1.0_wp
call s%start(0.0_wp, y)
tout = 0.1_wp
do iout = 1, 5
    call s%integrate(tout, y, istat)
    st = s%stats()
    t = s%t()
    write (6, 99010) t, st%steps, st%last_step, (y(i), i=1, neq)
99010 format(//' At t =', d11.3, 4x, ' No. steps =', i5, 4x, ' Last step =', &
             d11.3/'  Y array =  ', 4D14.5/13x, 4D14.5/13x, 4D14.5)
    if (istat < 0) then
        write (6, 99020) istat
99020   format(///' Error halt.. ISTATE =', i3)
        stop 1
    else
        tout = tout*10.0_wp
    end if
end do
st = s%stats()
nnzlu = st%nonzeros_l + st%nonzeros_u + neq
write (6, 99030) st%real_work, st%integer_work, st%steps, st%f_evaluations, st%jacobian_evaluations, &
    st%lu_decompositions, st%nonzeros, nnzlu
99030 format(//' Required RWORK size =', i4, '   IWORK size =', &
             i4/' No. steps =', i4, '   No. f-s =', i4, '   No. J-s =', i4, &
             '   No. LU-s =', i4/' No. of nonzeros in J =', i5, &
             '   No. of nonzeros in LU =', i5)

contains

subroutine fex(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    real(wp), parameter              :: rk1 = 0.1_wp, rk2 = 10.0_wp, rk3 = 50.0_wp, rk4 = 2.5_wp, rk5 = 0.1_wp, &
                                        rk6 = 10.0_wp, rk7 = 50.0_wp, rk8 = 2.5_wp, rk9 = 50.0_wp, rk10 = 5.0_wp, &
                                        rk11 = 50.0_wp, rk12 = 50.0_wp, rk13 = 50.0_wp, rk14 = 30.0_wp, &
                                        rk15 = 100.0_wp, rk16 = 2.5_wp, rk17 = 100.0_wp
    real(wp), parameter              :: rk18 = 2.5_wp, rk19 = 50.0_wp, rk20 = 50.0_wp
    ydot(1) = -rk1*y(1)
    ydot(2) = rk1*y(1) + rk11*rk14*y(4) + rk19*rk14*y(5) - rk3*y(2)*y(3)    &
            & - rk15*y(2)*y(12) - rk2*y(2)
    ydot(3) = rk2*y(2) - rk5*y(3) - rk3*y(2)*y(3) - rk7*y(10)*y(3)          &
            & + rk11*rk14*y(4) + rk12*rk14*y(6)
    ydot(4) = rk3*y(2)*y(3) - rk11*rk14*y(4) - rk4*y(4)
    ydot(5) = rk15*y(2)*y(12) - rk19*rk14*y(5) - rk16*y(5)
    ydot(6) = rk7*y(10)*y(3) - rk12*rk14*y(6) - rk8*y(6)
    ydot(7) = rk17*y(10)*y(12) - rk20*rk14*y(7) - rk18*y(7)
    ydot(8) = rk9*y(10) - rk13*rk14*y(8) - rk10*y(8)
    ydot(9) = rk4*y(4) + rk16*y(5) + rk8*y(6) + rk18*y(7)
    ydot(10) = rk5*y(3) + rk12*rk14*y(6) + rk20*rk14*y(7) + rk13*rk14*y(8)  &
             & - rk7*y(10)*y(3) - rk17*y(10)*y(12) - rk6*y(10) - rk9*y(10)
    ydot(11) = rk10*y(8)
    ydot(12) = rk6*y(10) + rk19*rk14*y(5) + rk20*rk14*y(7) - rk15*y(2)*y(12)&
             & - rk17*y(10)*y(12)
end subroutine fex

subroutine jex(me, t, y, j, pdj)
    !! column j of the Jacobian
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: j
    real(wp), intent(inout)          :: pdj(:)
    real(wp), parameter              :: rk1 = 0.1_wp, rk2 = 10.0_wp, rk3 = 50.0_wp, rk4 = 2.5_wp, rk5 = 0.1_wp, &
                                        rk6 = 10.0_wp, rk7 = 50.0_wp, rk8 = 2.5_wp, rk9 = 50.0_wp, rk10 = 5.0_wp, &
                                        rk11 = 50.0_wp, rk12 = 50.0_wp, rk13 = 50.0_wp, rk14 = 30.0_wp, &
                                        rk15 = 100.0_wp, rk16 = 2.5_wp, rk17 = 100.0_wp
    real(wp), parameter              :: rk18 = 2.5_wp, rk19 = 50.0_wp, rk20 = 50.0_wp
    select case (j)
    case (2)
        pdj(2) = -rk3*y(3) - rk15*y(12) - rk2
        pdj(3) = rk2 - rk3*y(3)
        pdj(4) = rk3*y(3)
        pdj(5) = rk15*y(12)
        pdj(12) = -rk15*y(12)
    case (3)
        pdj(2) = -rk3*y(2)
        pdj(3) = -rk5 - rk3*y(2) - rk7*y(10)
        pdj(4) = rk3*y(2)
        pdj(6) = rk7*y(10)
        pdj(10) = rk5 - rk7*y(10)
    case (4)
        pdj(2) = rk11*rk14
        pdj(3) = rk11*rk14
        pdj(4) = -rk11*rk14 - rk4
        pdj(9) = rk4
    case (5)
        pdj(2) = rk19*rk14
        pdj(5) = -rk19*rk14 - rk16
        pdj(9) = rk16
        pdj(12) = rk19*rk14
    case (6)
        pdj(3) = rk12*rk14
        pdj(6) = -rk12*rk14 - rk8
        pdj(9) = rk8
        pdj(10) = rk12*rk14
    case (7)
        pdj(7) = -rk20*rk14 - rk18
        pdj(9) = rk18
        pdj(10) = rk20*rk14
        pdj(12) = rk20*rk14
    case (8)
        pdj(8) = -rk13*rk14 - rk10
        pdj(10) = rk13*rk14
        pdj(11) = rk10
    case (9)
    case (10)
        pdj(3) = -rk7*y(3)
        pdj(6) = rk7*y(3)
        pdj(7) = rk17*y(12)
        pdj(8) = rk9
        pdj(10) = -rk7*y(3) - rk17*y(12) - rk6 - rk9
        pdj(12) = rk6 - rk17*y(12)
    case (11)
    case (12)
        pdj(2) = -rk15*y(2)
        pdj(5) = rk15*y(2)
        pdj(7) = rk17*y(10)
        pdj(10) = -rk17*y(10)
        pdj(12) = -rk15*y(2) - rk17*y(10)
    case default
        pdj(1) = -rk1
        pdj(2) = rk1
    endselect
end subroutine jex

subroutine reference()
    implicit none
    integer                      :: i
    character(len=:),allocatable :: original(:)
    write(*,'(a)') '>PROCEDURE dlsodes'
    original = [ CHARACTER(LEN=128) :: &
                 ' The output of this program (on a Cray-1 in single precision)',&
                 ' is as follows:',&
                 '',&
                 '',&
                 ' At t =  1.000e-01     No. steps =   12     Last step =  1.515e-02',&
                 '  Y array =     9.90050e-01   6.28228e-03   3.65313e-03   7.51934e-07',&
                 '                1.12167e-09   1.18458e-09   1.77291e-12   3.26476e-07',&
                 '                5.46720e-08   9.99500e-06   4.48483e-08   2.76398e-06',&
                 '',&
                 '',&
                 ' At t =  1.000e+00     No. steps =   33     Last step =  7.880e-02',&
                 '  Y array =     9.04837e-01   9.13105e-03   8.20622e-02   2.49177e-05',&
                 '                1.85055e-06   1.96797e-06   1.46157e-07   2.39557e-05',&
                 '                3.26306e-05   7.21621e-04   5.06433e-05   3.05010e-03',&
                 '',&
                 '',&
                 ' At t =  1.000e+01     No. steps =   48     Last step =  1.239e+00',&
                 '  Y array =     3.67876e-01   3.68958e-03   3.65133e-01   4.48325e-05',&
                 '                6.10798e-05   4.33148e-05   5.90211e-05   1.18449e-04',&
                 '                3.15235e-03   3.56531e-03   4.15520e-03   2.48741e-01',&
                 '',&
                 '',&
                 ' At t =  1.000e+02     No. steps =   91     Last step =  3.764e+00',&
                 '  Y array =     4.44981e-05   4.42666e-07   4.47273e-04  -3.53257e-11',&
                 '                2.81577e-08  -9.67741e-11   2.77615e-07   1.45322e-07',&
                 '                1.56230e-02   4.37394e-06   1.60104e-02   9.52246e-01',&
                 '',&
                 '',&
                 ' At t =  1.000e+03     No. steps =  111     Last step =  4.156e+02',&
                 '  Y array =    -2.65492e-13   2.60539e-14  -8.59563e-12   6.29355e-14',&
                 '               -1.78066e-13   5.71471e-13  -1.47561e-12   4.58078e-15',&
                 '                1.56314e-02   1.37878e-13   1.60184e-02   9.52719e-01',&
                 '',&
                 '',&
                 ' Required RWORK size = 442   IWORK size =  30',&
                 ' No. steps = 111   No. f-s = 142   No. J-s =   2   No. LU-s =  20',&
                 ' No. of nonzeros in J =   44   No. of nonzeros in LU =   50',&
                 '']

    write(*,'(a)') (trim(original(i)),i=1,size(original))
    write(*,'(a)') ' >NOW IT PRODUCES'
end subroutine reference

end program dlsodes_ex
