!> The example of the DLSOIBT documentation (a Galerkin form of the
!! Burgers equation, with blocks of size 1), with lsoibt_solver.
program dlsoibt_ex
use odepack
implicit none

integer, parameter  :: neq = 41
type(lsoibt_solver) :: s
type(ode_stats)     :: st
real(wp)            :: atol, rtol, t, tout, y(neq)
integer             :: i, io, istat

call reference()

rtol = 1.0e-4_wp
atol = 1.0e-5_wp
call s%initialize(1, neq, resid, addabt, jacbt, method=ODE_BDF, jacobian=ODE_USER_JACOBIAN)   ! (MF = 21)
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
    write (6, 99010) t, st%steps, st%f_evaluations, st%jacobian_evaluations
99010 format(' At t =', f5.2, '   No. steps =', i4, '  No. r-s =', i4, &
             '  No. J-s =', i3)
    if (istat /= ODE_SUCCESS) then
        write (6, 99020) istat
99020   format(///' Error halt.. ISTATE =', i3)
        stop 1
    else
        tout = tout + 0.1_wp
    end if
end do
write (6, 99030) (y(i), i=1, neq)
99030 format(/' Final solution values..'/9(5D12.4/))

contains

subroutine resid(me, t, y, s, r, ires)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), s(:)
    real(wp), intent(out)            :: r(:)
    integer, intent(inout)           :: ires
    real(wp), parameter              :: eta = 0.05_wp, delx = 0.05_wp
    real(wp)                         :: eodsq
    integer                          :: i, n, nm1
    n = size(y)
    eodsq = eta/delx**2
    r(1) = eodsq*(y(3) - 2.0_wp*y(2) + y(1)) - s(1)
    nm1 = n - 1
    do i = 2, nm1
        r(i) = (y(i - 1)**2 - y(i + 1)**2)/(4.0_wp*delx) &
               + eodsq*(y(i + 1) - 2.0_wp*y(i) + y(i - 1)) - (s(i - 1) + 4.0_wp*s(i) + s(i + 1)) &
               /6.0_wp
    end do
    r(n) = eodsq*(y(n - 2) - 2.0_wp*y(nm1) + y(n)) - s(n)
end subroutine resid

subroutine addabt(me, t, y, mb, nb, pa, pb, pc)
    !! add the blocks of A
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: mb, nb
    real(wp), intent(inout)          :: pa(:,:,:), pb(:,:,:), pc(:,:,:)
    integer                          :: k, n, nm1
    n = size(y)
    pa(1, 1, 1) = pa(1, 1, 1) + 1.0_wp
    nm1 = n - 1
    do k = 2, nm1
        pa(1, 1, k) = pa(1, 1, k) + (4.0_wp/6.0_wp)
        pb(1, 1, k) = pb(1, 1, k) + (1.0_wp/6.0_wp)
        pc(1, 1, k) = pc(1, 1, k) + (1.0_wp/6.0_wp)
    end do
    pa(1, 1, n) = pa(1, 1, n) + 1.0_wp
end subroutine addabt

subroutine jacbt(me, t, y, s, mb, nb, pa, pb, pc)
    !! the blocks of dr/dy
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), s(:)
    integer, intent(in)              :: mb, nb
    real(wp), intent(inout)          :: pa(:,:,:), pb(:,:,:), pc(:,:,:)
    real(wp), parameter              :: delx = 0.05_wp, eta = 0.05_wp
    real(wp)                         :: eodsq
    integer                          :: k, n
    n = size(y)
    eodsq = eta/delx**2
    pa(1, 1, 1) = eodsq
    pb(1, 1, 1) = -2.0_wp*eodsq
    pc(1, 1, 1) = eodsq
    do k = 2, n - 1
        pa(1, 1, k) = -2.0_wp*eodsq
        pb(1, 1, k) = -y(k + 1)*(0.5_wp/delx) + eodsq
        pc(1, 1, k) = y(k - 1)*(0.5_wp/delx) + eodsq
    end do
    pb(1, 1, n) = eodsq
    pc(1, 1, n) = -2.0_wp*eodsq
    pa(1, 1, n) = eodsq
end subroutine jacbt

subroutine reference()
    implicit none
    integer                      :: i
    character(len=:),allocatable :: original(:)
    write(*,'(a)') '>PROCEDURE dlsoibt'
    original = [ CHARACTER(LEN=128) :: &
                 ' The output of this program (on a CDC-7600 in single precision)',&
                 ' is as follows:',&
                 '',&
                 ' At t = 0.10   No. steps =  35  No. r-s =  45  No. J-s =  9',&
                 ' At t = 0.20   No. steps =  43  No. r-s =  54  No. J-s = 10',&
                 ' At t = 0.30   No. steps =  48  No. r-s =  60  No. J-s = 11',&
                 ' At t = 0.40   No. steps =  51  No. r-s =  64  No. J-s = 12',&
                 '',&
                 ' Final solution values..',&
                 '  1.2747e-02  1.1997e-02  1.5560e-02  2.3767e-02  3.7224e-02',&
                 '  5.6646e-02  8.2645e-02  1.1557e-01  1.5541e-01  2.0177e-01',&
                 '  2.5397e-01  3.1104e-01  3.7189e-01  4.3530e-01  5.0000e-01',&
                 '  5.6472e-01  6.2816e-01  6.8903e-01  7.4612e-01  7.9829e-01',&
                 '  8.4460e-01  8.8438e-01  9.1727e-01  9.4330e-01  9.6281e-01',&
                 '  9.7632e-01  9.8426e-01  9.8648e-01  9.8162e-01  9.6617e-01',&
                 '  9.3374e-01  8.7535e-01  7.8236e-01  6.5321e-01  5.0003e-01',&
                 '  3.4709e-01  2.1876e-01  1.2771e-01  7.3671e-02  5.0642e-02',&
                 '  5.4496e-02',&
                 '',&
                 '']

    write(*,'(a)') (trim(original(i)),i=1,size(original))
    write(*,'(a)') ' >NOW IT PRODUCES'
end subroutine reference

end program dlsoibt_ex
