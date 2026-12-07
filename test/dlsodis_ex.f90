!> The example of the DLSODIS documentation (a Galerkin form of the
!! Burgers equation, with periodic boundary conditions), with
!! lsodis_solver.
program dlsodis_ex
use odepack
implicit none

integer, parameter  :: neq = 40
type(lsodis_solver) :: s
type(ode_stats)     :: st
real(wp)            :: atol, rtol, delx, t, tout, y(neq)
real(wp)            :: eodsq, r4d ! the problem parameters
integer             :: nm1
integer             :: i, io, nnzlu, istat

call reference()

rtol = 1.0e-3_wp
atol = 1.0e-3_wp
delx = 2.0_wp/neq
r4d = 0.25_wp/delx
eodsq = 0.05_wp/delx**2
nm1 = neq - 1
! (MF = 121: the structures from calls of jac and adda)
call s%initialize(neq, resid, addasp, jacsp, method=ODE_BDF, jacobian=ODE_USER_JACOBIAN, &
                  sparsity=ODE_SPARSITY_FROM_JAC)
call s%set_tolerances(rtol, atol)
do i = 1, neq
    y(i) = 0.0_wp
end do
y(11) = 0.5_wp
do i = 12, 30
    y(i) = 1.0_wp
end do
y(31) = 0.5_wp
t = 0.0_wp
call s%start(t, y)   ! (dy/dt is computed: ISTATE = 0)
tout = 0.1_wp
do io = 1, 4
    call s%integrate(tout, y, istat)
    st = s%stats()
    t = s%t()
    write (6, 99010) t, st%steps, st%last_step
99010 format(' At t =', f5.2, '   No. steps =', i4, '    Last step =', &
             d12.4)
    if (istat /= ODE_SUCCESS) then
        write (6, 99020) istat
99020   format(///' Error halt.. ISTATE =', i3)
        stop 1
    else
        tout = tout + 0.1_wp
    end if
end do
write (6, 99030) (y(i), i=1, neq)
99030 format(/' Final solution values..'/8(5D12.4/))
st = s%stats()
write (6, 99040) st%real_work, st%integer_work, st%steps, st%f_evaluations, st%jacobian_evaluations
99040 format(/' Required RW size =', i5, '   IW size =', &
             i4/' No. steps =', i4, '   No. r-s =', i4, '   No. J-s =', i4)
nnzlu = st%nonzeros_l + st%nonzeros_u + neq
write (6, 99050) st%nonzeros, nnzlu
99050 format(' No. of nonzeros in P matrix =', i4, &
             '   No. of nonzeros in LU =', i4)

contains

subroutine gfun(n, y, g)
    integer, intent(in)   :: n
    real(wp), intent(in)  :: y(n)
    real(wp), intent(out) :: g(n)
    integer               :: i
    g(1) = r4d*(y(n)**2 - y(2)**2) + eodsq*(y(2) - 2.0_wp*y(1) + y(n))
    do i = 2, nm1
        g(i) = r4d*(y(i - 1)**2 - y(i + 1)**2) + eodsq*(y(i + 1) - 2.0_wp*y(i) + y(i - 1))
    end do
    g(n) = r4d*(y(nm1)**2 - y(1)**2) + eodsq*(y(1) - 2.0_wp*y(n) + y(nm1))
end subroutine gfun

subroutine resid(me, t, y, s, r, ires)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), s(:)
    real(wp), intent(out)            :: r(:)
    integer, intent(inout)           :: ires
    integer                          :: i, n
    n = size(y)
    call gfun(n, y, r)
    r(1) = r(1) - (s(n) + 4.0_wp*s(1) + s(2))/6.0_wp
    do i = 2, nm1
        r(i) = r(i) - (s(i - 1) + 4.0_wp*s(i) + s(i + 1))/6.0_wp
    end do
    r(n) = r(n) - (s(nm1) + 4.0_wp*s(n) + s(1))/6.0_wp
end subroutine resid

subroutine addasp(me, t, y, j, p)
    !! add column j of A to p
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: j
    real(wp), intent(inout)          :: p(:)
    integer                          :: jm1, jp1, n
    n = size(y)
    jm1 = j - 1
    jp1 = j + 1
    if (j == n) jp1 = 1
    if (j == 1) jm1 = n
    p(j) = p(j) + (2.0_wp/3.0_wp)
    p(jp1) = p(jp1) + (1.0_wp/6.0_wp)
    p(jm1) = p(jm1) + (1.0_wp/6.0_wp)
end subroutine addasp

subroutine jacsp(me, t, y, s, j, pdj)
    !! column j of dr/dy
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), s(:)
    integer, intent(in)              :: j
    real(wp), intent(inout)          :: pdj(:)
    integer                          :: jm1, jp1, n
    n = size(y)
    jm1 = j - 1
    jp1 = j + 1
    if (j == 1) jm1 = n
    if (j == n) jp1 = 1
    pdj(jm1) = -2.0_wp*r4d*y(j) + eodsq
    pdj(j) = -2.0_wp*eodsq
    pdj(jp1) = 2.0_wp*r4d*y(j) + eodsq
end subroutine jacsp

subroutine reference()
    implicit none
    integer                      :: i
    character(len=:),allocatable :: original(:)
    write(*,'(a)') '>PROCEDURE dlsodis'
    original = [ CHARACTER(LEN=128) :: &
                 ' The output of this program (on a CDC-7600 in single precision)',&
                 ' is as follows:',&
                 '',&
                 ' At t = 0.10   No. steps =  15    Last step =  1.6863e-02',&
                 ' At t = 0.20   No. steps =  19    Last step =  2.4101e-02',&
                 ' At t = 0.30   No. steps =  22    Last step =  4.3143e-02',&
                 ' At t = 0.40   No. steps =  24    Last step =  5.7819e-02',&
                 '',&
                 ' Final solution values..',&
                 '  1.8371e-02  1.3578e-02  1.5864e-02  2.3805e-02  3.7245e-02',&
                 '  5.6630e-02  8.2538e-02  1.1538e-01  1.5522e-01  2.0172e-01',&
                 '  2.5414e-01  3.1150e-01  3.7259e-01  4.3608e-01  5.0060e-01',&
                 '  5.6482e-01  6.2751e-01  6.8758e-01  7.4415e-01  7.9646e-01',&
                 '  8.4363e-01  8.8462e-01  9.1853e-01  9.4500e-01  9.6433e-01',&
                 '  9.7730e-01  9.8464e-01  9.8645e-01  9.8138e-01  9.6584e-01',&
                 '  9.3336e-01  8.7497e-01  7.8213e-01  6.5315e-01  4.9997e-01',&
                 '  3.4672e-01  2.1758e-01  1.2461e-01  6.6208e-02  3.3784e-02',&
                 '',&
                 ' Required RW size = 1409   IW size =  30',&
                 ' No. steps =  24   No. r-s =  33   No. J-s =   8',&
                 ' No. of nonzeros in P matrix = 120   No. of nonzeros in LU = 194',&
                 '',&
                 '']

    write(*,'(a)') (trim(original(i)),i=1,size(original))
    write(*,'(a)') ' >NOW IT PRODUCES'
end subroutine reference

end program dlsodis_ex
