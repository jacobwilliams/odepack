!>
!! Demonstration program for the DLSODES package.
!! This is the version of 14 June 2001.
!!
!! This version is in double precision.
!!
!! The package is used for each of the relevant values of mf to solve
!! the problem ydot = A * y, where A is the 9 by 9 sparse matrix
!!```text
!!
!!               -4  1     1
!!                1 -4  1     1
!!                   1 -4        1
!!                        -4  1     1
!!       A =               1 -4  1     1
!!                            1 -4        1
!!                                 -4  1
!!                                  1 -4  1
!!                                     1 -4
!!
!!```
!! The initial conditions are  y(0) = (1, 2, 3, ..., 9).
!! Output is printed at t = 1, 2, and 3.
!! Each case is solved first with nominal (large) values of lrw and liw,
!! and then with values given by lenrw and leniw (optional outputs)
!! on the first run, as a check on these computed work array lengths.
!! If the errors are too large, or other difficulty occurs,
!! a warning message is printed.
!! All output is on unit lout, which is data-loaded to 6 below.
!!
!! This version uses the odepack module (the object-oriented interface),
!! with lsodes_solver; its output is that of the original demo.
!! The original demo solved each case a second time with the work array
!! lengths computed on the first run (LENRW, LENIW), as a check on these.
!! The solver now sizes its work arrays itself, but the second run (to
!! t = 1) is kept, and the lengths are printed as before. The structure
!! descriptor arrays (IAN, JAN) are printed from the solver's sparsity().
!-----------------------------------------------------------------------
program lsodes
use odepack
implicit none

integer, parameter  :: igrid = 3, neq = igrid**2
real(wp), parameter :: rtol = 0.0_wp, atol = 1.0e-5_wp

type(lsodes_solver)  :: s
type(ode_stats)      :: st
real(wp)             :: erm, ero, t, tout, y(neq)
integer              :: i, iout, irun, j, k, l, m, meth, mf, miter, moss, nerr, nfea, nout, lrw, liw, istat
integer              :: ia(neq + 1), ja(50)
integer, allocatable :: ian(:), jan(:)

write (*, "(/,'Demonstration problem for the DLSODES package',/,/)")
nerr = 0
y = [(real(i, wp), i=1, neq)]
! the structure of A, by columns
ia(1) = 1
k = 1
do m = 1, igrid
    do l = 1, igrid
        j = l + (m - 1)*igrid
        if (m > 1) then
            ja(k) = j - igrid
            k = k + 1
        end if
        if (l > 1) then
            ja(k) = j - 1
            k = k + 1
        end if
        ja(k) = j
        k = k + 1
        if (l < igrid) then
            ja(k) = j + 1
            k = k + 1
        end if
        ia(j + 1) = k
    end do
end do
write (*, 99001) neq, 0.0_wp, rtol, atol, (y(i), i=1, neq)
99001 format(' neq =', i4, 5x, 't0 =', f4.1, 5x, 'rtol =', d12.3, 5x, 'atol =', &
             d12.3//' Initial y vector =  ', 9f5.1)

! Loop over all relevant methods.
do moss = 0, 2
    do meth = 1, 2
        do miter = 0, 3
            if ((miter == 0 .or. miter == 3) .and. moss /= 0) cycle
            mf = 100*moss + 10*meth + miter
            write (*, 99008)
            ! First run: 3 output points.
            irun = 1
            lrw = 1000
            liw = 90
            nout = 3
            do
                write (*, 99002) mf, lrw, liw
99002           format(//'Run with mf =', i4, '.', 5x, &
                       'Input work lengths lrw, liw =', 2i6/)
                if (moss == 0) then
                    call s%initialize(neq, fdem, jdem, method=meth, jacobian=miter, ia=ia, ja=ja)
                else
                    call s%initialize(neq, fdem, jdem, method=meth, jacobian=miter, sparsity=moss)
                end if
                call s%set_tolerances(rtol, atol)
                call s%start(0.0_wp, [(real(i, wp), i=1, neq)])
                tout = 1.0_wp
                ero = 0.0_wp
                ! Loop over output points. Do output and accuracy check at each.
                do iout = 1, nout
                    call s%integrate(tout, y, istat)
                    st = s%stats()
                    t = s%t()
                    call edit(y, iout, erm)
                    write (*, 99003) t, st%steps, st%last_step, st%last_order, erm, (y(i), i=1, neq)
99003               format('At t =', f5.1, 3x, 'nst =', i4, 3x, 'hu =', &
                           d12.3, 3x, 'nqu =', i3, 3x, ' max. err. =', &
                           d11.3/'  y array =    ', 4d15.6/5d15.6)
                    if (istat < 0) exit
                    erm = erm/atol
                    ero = max(ero, erm)
                    if (erm > 100.0_wp) then
                        write (*, 99004)
99004                   format(//' Warning: error exceeds 100 * tolerance'//)
                        nerr = nerr + 1
                    end if
                    tout = tout + 1.0_wp
                end do
                if (istat < 0) nerr = nerr + 1
                if (irun == 2) exit
                ! Print final statistics (first run only).
                st = s%stats()
                nfea = st%f_evaluations
                if (miter == 2) nfea = st%f_evaluations - st%column_groups*st%jacobian_evaluations
                if (miter == 3) nfea = st%f_evaluations - st%jacobian_evaluations
                write (*, 99005) st%real_work, st%integer_work, st%steps, st%f_evaluations, nfea, &
                    st%jacobian_evaluations, ero
99005           format(/'Final statistics for this run:'/ &
                       ' rwork size =', i4, '   iwork size =', &
                       i4/' number of steps =', &
                       i5/' number of f-s   =', &
                       i5/' (excluding J-s) =', &
                       i5/' number of J-s   =', &
                       i5/' error overrun =', d10.2)
                if (miter == 1 .or. miter == 2) write (*, 99006) st%nonzeros, st%column_groups, &
                    st%lu_decompositions, st%nonzeros_l, st%nonzeros_u
99006           format(' number of nonzeros in J = ', &
                       i5/' number of J index groups =', &
                       i5/' number of LU decomp-s    =', &
                       i5/' nonzeros in strict lower factor =', &
                       i5/' nonzeros in strict upper factor =', i5)
                if (istat < 0) exit
                if (miter == 1 .or. miter == 2) then
                    call s%sparsity(ian, jan)
                    write (*, 99009) ian
99009               format(/' structure descriptor array ian ='/(20i4))
                    write (*, 99010) jan
99010               format(/' structure descriptor array jan ='/(20i4))
                end if
                ! Second run: 1 output point.
                irun = irun + 1
                lrw = st%real_work
                liw = st%integer_work
                nout = 1
            end do
        end do
    end do
end do

write (*, 99008)
write (*, 99007) nerr
99007 format(//'Number of errors encountered =', i3)
99008 format(//80('*'))

contains

subroutine fdem(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    integer                          :: j, l, m
    ydot = 0.0_wp
    do m = 1, igrid
        do l = 1, igrid
            j = l + (m - 1)*igrid
            if (m /= 1) ydot(j - igrid) = ydot(j - igrid) + y(j)
            if (l /= 1) ydot(j - 1) = ydot(j - 1) + y(j)
            ydot(j) = ydot(j) - 4.0_wp*y(j)
            if (l /= igrid) ydot(j + 1) = ydot(j + 1) + y(j)
        end do
    end do
end subroutine fdem

subroutine jdem(me, t, y, j, pdj)
    !! column j of the Jacobian
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: j
    real(wp), intent(inout)          :: pdj(:)
    integer                          :: l, m
    m = (j - 1)/igrid + 1
    l = j - (m - 1)*igrid
    pdj(j) = -4.0_wp
    if (m /= 1) pdj(j - igrid) = 1.0_wp
    if (l /= 1) pdj(j - 1) = 1.0_wp
    if (l /= igrid) pdj(j + 1) = 1.0_wp
end subroutine jdem

subroutine edit(y, iout, erm)
    !! the maximum error of y at t = iout
    real(wp), intent(in)  :: y(:)
    integer, intent(in)   :: iout
    real(wp), intent(out) :: erm
    real(wp), parameter   :: yex(9, 3) = reshape([ &
        6.687279e-01_wp, 9.901910e-01_wp, 7.603061e-01_wp, &
        8.077979e-01_wp, 1.170226e+00_wp, 8.810605e-01_wp, 5.013331e-01_wp, &
        7.201389e-01_wp, 5.379644e-01_wp, 1.340488e-01_wp, 1.917157e-01_wp, &
        1.374034e-01_wp, 1.007882e-01_wp, 1.437868e-01_wp, 1.028010e-01_wp, &
        3.844343e-02_wp, 5.477593e-02_wp, 3.911435e-02_wp, 1.929166e-02_wp, &
        2.735444e-02_wp, 1.939611e-02_wp, 1.055981e-02_wp, 1.496753e-02_wp, &
        1.060897e-02_wp, 2.913689e-03_wp, 4.128975e-03_wp, 2.925977e-03_wp], [9, 3])
    erm = maxval(abs(y(1:neq) - yex(1:neq, iout)))
end subroutine edit

end program lsodes
