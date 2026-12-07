!> The bundled BLAS/LINPACK subset (odepack_linalg), in the ways ODEPACK
!! itself does not use it: non-unit strides, transposed solves, row
!! interchanges in banded factorizations, a singular banded matrix, and the
!! scaling of DNRM2 for very large and very small values. Each result is
!! checked against a plain computation.
program test_linalg
use odepack_kinds, only: wp
use odepack_linalg, only: daxpy, dcopy, ddot, dscal, idamax, dnrm2, dgefa, dgesl, dgbfa, dgbsl
implicit none

integer :: nfail = 0

call level1()
call norms()
call full_lu()
call large_lu()
call banded_lu()

if (nfail > 0) error stop 'test_linalg: FAILED'
write (*, '(A)') 'test_linalg: all cases passed'

contains

subroutine level1()
    !! the vector routines with strides 2 and 3 (every 2nd and 3rd element)
    real(wp) :: x(12), y(12), y0(12), d
    integer  :: i
    x = [(real(i, wp), i=1, 12)]
    y0 = [(real(13 - i, wp)/4.0_wp, i=1, 12)]
    ! daxpy: y(1:12:3) += 2 x(1:8:2)
    y = y0
    call daxpy(4, 2.0_wp, x, 2, y, 3)
    call check('daxpy, strides 2 and 3', all(y(1:12:3) == y0(1:12:3) + 2.0_wp*x(1:8:2)) .and. &
               all(y(2:12:3) == y0(2:12:3)) .and. all(y(3:12:3) == y0(3:12:3)))
    ! dcopy
    y = y0
    call dcopy(4, x, 3, y, 2)
    call check('dcopy, strides 3 and 2', all(y(1:8:2) == x(1:12:3)) .and. all(y(2:8:2) == y0(2:8:2)))
    ! ddot
    d = ddot(4, x, 2, y0, 3)
    call check('ddot, strides 2 and 3', abs(d - sum(x(1:8:2)*y0(1:12:3))) <= 100*epsilon(1.0_wp)*abs(d))
    ! dscal
    y = y0
    call dscal(6, -3.0_wp, y, 2)
    call check('dscal, stride 2', all(y(1:12:2) == -3.0_wp*y0(1:12:2)) .and. all(y(2:12:2) == y0(2:12:2)))
    ! idamax: the largest |x(i)| among every 3rd element
    y = [1.0_wp, 9.0_wp, 0.0_wp, -7.0_wp, 9.0_wp, 0.0_wp, 2.0_wp, 9.0_wp, 0.0_wp, 5.0_wp, 9.0_wp, 0.0_wp]
    call check('idamax, stride 3', idamax(4, y, 3) == 2)
end subroutine level1

subroutine norms()
    !! dnrm2: values that need scaling (very large, very small), mixed with
    !! ordinary ones, and with a stride
    real(wp) :: x(4)
    ! (beyond DNRM2's thresholds for scaling, in any real kind)
    real(wp), parameter :: big = huge(1.0_wp)**0.9_wp, small = tiny(1.0_wp)**0.9_wp
    x = [3.0_wp*big, 4.0_wp*big, 0.0_wp, 0.0_wp]
    call check('dnrm2, large values', close(dnrm2(2, x, 1), 5.0_wp*big))
    x = [3.0_wp*small, 4.0_wp*small, 0.0_wp, 0.0_wp]
    call check('dnrm2, small values', close(dnrm2(2, x, 1), 5.0_wp*small))
    x = [big, 1.0_wp, 0.0_wp, 0.0_wp]
    call check('dnrm2, large and ordinary values', close(dnrm2(2, x, 1), big))
    x = [small, 1.0_wp, 0.0_wp, 0.0_wp]
    call check('dnrm2, small and ordinary values', close(dnrm2(2, x, 1), 1.0_wp))
    x = [3.0_wp, 7.0_wp, 4.0_wp, 7.0_wp]
    call check('dnrm2, stride 2', close(dnrm2(2, x, 2), 5.0_wp))
    ! values near the overflow threshold, with a representable norm (bug 2 of
    ! the earlier conversion: the scaling constants overflowed)
    x = [0.3_wp*huge(1.0_wp), 0.4_wp*huge(1.0_wp), 0.0_wp, 0.0_wp]
    call check('dnrm2, values near huge', close(dnrm2(2, x, 1), 0.5_wp*huge(1.0_wp)))
    x = [3.0_wp*tiny(1.0_wp), 4.0_wp*tiny(1.0_wp), 0.0_wp, 0.0_wp]
    call check('dnrm2, values near tiny', close(dnrm2(2, x, 1), 5.0_wp*tiny(1.0_wp)))
end subroutine norms

subroutine full_lu()
    !! dgefa/dgesl: A x = b and A^T x = b, with row interchanges
    integer, parameter :: n = 4
    real(wp)           :: a(n, n), lu(n, n), x(n), b(n)
    integer            :: ipvt(n), info
    a = reshape([0.1_wp, 4.0_wp, 1.0_wp, 0.5_wp, &
                 2.0_wp, 0.2_wp, 3.0_wp, 1.0_wp, &
                 1.0_wp, 1.0_wp, 0.3_wp, 5.0_wp, &
                 0.5_wp, 2.0_wp, 1.0_wp, 0.4_wp], [n, n])
    lu = a
    call dgefa(lu, n, n, ipvt, info)
    b = [1.0_wp, 2.0_wp, 3.0_wp, 4.0_wp]
    x = b
    call dgesl(lu, n, n, ipvt, x, 0)
    call check('dgefa/dgesl: A x = b', info == 0 .and. residual(matmul(a, x), b))
    x = b
    call dgesl(lu, n, n, ipvt, x, 1)
    call check('dgefa/dgesl: A^T x = b', residual(matmul(transpose(a), x), b))
end subroutine full_lu

subroutine large_lu()
    !! dgefa/dgesl for a larger matrix (n = 300: with -DUSE_LAPACK, beyond the
    !! default LAPACK_MIN_N, so LAPACK factors it): A x = b and A^T x = b
    integer, parameter    :: n = 300
    real(wp), allocatable :: a(:,:), lu(:,:), x(:), b(:)
    integer               :: ipvt(n), info, i, j
    allocate (a(n, n), lu(n, n), x(n), b(n))
    do j = 1, n
        do i = 1, n
            ! (pseudo-random, in [-0.5, 0.5): well conditioned, and pivoting needed)
            a(i, j) = real(mod(7919*i + 104729*j + 31*i*j, 1000), wp)/1000.0_wp - 0.5_wp
        end do
    end do
    b = [(cos(real(i, wp)), i=1, n)]
    lu = a
    call dgefa(lu, n, n, ipvt, info)
    x = b
    call dgesl(lu, n, n, ipvt, x, 0)
    call check('dgefa/dgesl, n = 300: A x = b', info == 0 .and. residual(matmul(a, x), b, n))
    x = b
    call dgesl(lu, n, n, ipvt, x, 1)
    call check('dgefa/dgesl, n = 300: A^T x = b', residual(matmul(transpose(a), x), b, n))
end subroutine large_lu

subroutine banded_lu()
    !! dgbfa/dgbsl with ml = 1, mu = 2: row interchanges (a small diagonal),
    !! A x = b and A^T x = b; then a singular matrix
    integer, parameter :: n = 5, ml = 1, mu = 2, lda = 2*ml + mu + 1
    real(wp)           :: a(n, n), abd(lda, n), x(n), b(n)
    integer            :: ipvt(n), info, i, j
    a = 0.0_wp
    do j = 1, n
        do i = max(1, j - mu), min(n, j + ml)
            a(i, j) = 1.0_wp + 0.5_wp*i - 0.25_wp*j
        end do
        a(j, j) = 0.01_wp*j          ! (small: the subdiagonal element is the pivot)
    end do
    call band(a, abd)
    call dgbfa(abd, lda, n, ml, mu, ipvt, info)
    b = [1.0_wp, -2.0_wp, 3.0_wp, -4.0_wp, 5.0_wp]
    x = b
    call dgbsl(abd, lda, n, ml, mu, ipvt, x, 0)
    call check('dgbfa/dgbsl: A x = b, with row interchanges', info == 0 .and. any(ipvt /= [(i, i=1, n)]) .and. &
               residual(matmul(a, x), b))
    x = b
    call dgbsl(abd, lda, n, ml, mu, ipvt, x, 1)
    call check('dgbfa/dgbsl: A^T x = b', residual(matmul(transpose(a), x), b))
    ! singular: column 3 is zero
    a(:, 3) = 0.0_wp
    call band(a, abd)
    call dgbfa(abd, lda, n, ml, mu, ipvt, info)
    call check('dgbfa: a singular matrix (INFO = 3)', info == 3)
end subroutine banded_lu

subroutine band(a, abd)
    !! LINPACK's band storage: a(i,j) in abd(ml+mu+1+i-j, j), rows 1 to ml
    !! free for the fill-in
    real(wp), intent(in)  :: a(:,:)
    real(wp), intent(out) :: abd(:,:)
    integer, parameter    :: ml = 1, mu = 2
    integer               :: i, j, n
    n = size(a, 1)
    abd = 0.0_wp
    do j = 1, n
        do i = max(1, j - mu), min(n, j + ml)
            abd(ml + mu + 1 + i - j, j) = a(i, j)
        end do
    end do
end subroutine band

logical function residual(ax, b, scale)
    !! |A x - b| small, relative to |b| (and to the order of A, scale)
    real(wp), intent(in)          :: ax(:), b(:)
    integer, intent(in), optional :: scale
    integer                       :: f
    f = 1
    if (present(scale)) f = scale
    residual = maxval(abs(ax - b)) <= 1000*f*epsilon(1.0_wp)*maxval(abs(b))
end function residual

logical function close(a, b)
    real(wp), intent(in) :: a, b
    close = abs(a - b) <= 100*epsilon(1.0_wp)*abs(b)
end function close

subroutine check(what, ok)
    character(len=*), intent(in) :: what
    logical, intent(in)          :: ok
    if (ok) then
        write (*, '(2A)') 'ok      ', what
    else
        write (*, '(2A)') 'FAILED  ', what
        nfail = nfail + 1
    end if
end subroutine check

end program test_linalg
