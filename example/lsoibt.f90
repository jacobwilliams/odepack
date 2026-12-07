!>
!! Demonstration program for the DLSOIBT package.
!! This is the version of 14 June 2001.
!!
!! This version is in double precision.
!!
!! This program solves a semi-discretized form of the following system
!! Of three PDEs (each similar to a Burgers equation):
!!
!!   u(i)   =  -(u(1)+u(2)+u(3)) u(i)   +  eta(i) u(i)    (i=1,2,3),
!!       t                           x                xx
!!
!! on the interval  -1 .le. x .le. 1, and with time t .ge. 0.
!! The diffusion coefficients are eta(*) = .1, .02, .01.
!! The boundary conditions are u(i) = 0 at x = -1 and x = 1 for all i.
!! The initial profile for each u(i) is a square wave:
!!     u(i) = 0         on 1/2 .lt. abs(x) .le. 1
!!     u(i) = amp(i)/2  on abs(x) = 1/2
!!     u(i) = amp(i)    on 0 .le. abs(x) .lt. 1/2
!! where the amplitudes are amp(*) = .2, .3, .5.
!!
!! A simplified Galerkin treatment of the spatial variable x is used,
!! with piecewise linear basis functions on a uniform mesh of 100
!! intervals.  The result is a system of ODEs in the discrete values
!! u(i,k) approximating u(i)  (i=1,2,3) at the interior points
!! (k = 1,...,99).  The ODEs are:
!!
!!    .            .        .
!!   (u(i,k-1) + 4 u(i,k) + u(i,k+1))/6  =
!!
!!     -(1/6dx) (c(k-1)dul(i) + 2c(k)(dul(i)+dur(i)) + c(k+1)dur(i))
!!
!!     + (eta(i)/dx**2) (dur(i) - dul(i))     (i=1,2,3,  k=1,...,99),
!!
!! where
!!     c(j) = u(1,j)+u(2,j)+u(3,j),   dx = .02 = the interval size,
!!     dul(i) = u(i,k) - u(i,k-1),   dur(i) = u(i,k+1) - u(i,k).
!! Terms involving boundary values (subscripts 0 or 100) are dropped
!! from the equations for k = 1 and k = 99 above.
!!
!! The problem is run for each of the 4 values of mf, and for two values
!! of the tolerances.  Output is taken at t = .1, .2, .3, .4.
!! Output is on unit lout, set to 6 in a data statement below.
!!
!! This version uses the odepack module (the object-oriented interface),
!! with lsoibt_solver; its output is that of the original demo.
!-----------------------------------------------------------------------
program lsoibt
use odepack
implicit none

integer, parameter  :: nint = 100, ncomp = 3, nip = nint - 1, nm1 = nip - 1, neq = ncomp*nip
integer, parameter  :: nout = 4
real(wp), parameter :: eta(ncomp) = [0.1_wp, 0.02_wp, 0.01_wp]
real(wp), parameter :: tinit = 0.0_wp, tlast = 0.4_wp
real(wp), parameter :: tout(nout) = [0.10_wp, 0.20_wp, 0.30_wp, 0.40_wp]
real(wp), parameter :: tols(2) = [1.0e-3_wp, 1.0e-6_wp]

type(lsoibt_solver) :: s
type(ode_stats)     :: st
real(wp)            :: eodsq(ncomp), r6d ! the problem parameters
real(wp)            :: abermx, atol, dx, errfac, rtol, t, y(neq)
integer             :: i, io, jtol, meth, mf, miter, nerr, istat

! The mesh parameters.
dx = 2.0_wp/nint
r6d = 1.0_wp/(6.0_wp*dx)
do i = 1, ncomp
    eodsq(i) = eta(i)/dx**2
end do
nerr = 0

write (*, 99001)
99001 format(/20x, ' Demonstration Problem for DLSOIBT'//10x, &
             'Galerkin method solution of system of 3 PDEs:'//10x, &
             '  u(i)   =  -(u(1)+u(2)+u(3)) u(i)   +  eta(i) u(i)', 5x, &
             '(i=1,2,3)', /16x, 't', 27x, 'x', 16x, 'xx'//10x, &
             'x interval is -1 to 1,  zero boundary conditions'/10x, &
             'x discretized using piecewise linear basis functions')
write (*, 99002) eta, tinit, tlast, nint, ncomp, nip, neq
99002 format(/10x, 'Fixed parameters are as follows:'/13x, &
             'Diffusion coefficients are eta =', 3d10.2/13x, 't0 = ', &
             d12.5/13x, 'tlast = ', d12.5/13x, &
             'Uniform mesh, number of intervals =', i4/13x, &
             'Block size mb =', i2/13x, 'Number of blocks nb =', i4/13x, &
             'ODE system size neq =', i5//)
write (*, 99003)
99003 format(/'Initial profiles:'/)
call setic(y)
call edit(y)

! The jtol loop is over error tolerances.
do jtol = 1, 2
    rtol = tols(jtol)
    atol = rtol
    ! The meth/miter loops cover the 4 methods.
    do meth = 1, 2
        methods: do miter = 1, 2
            mf = 10*meth + miter
            call s%initialize(ncomp, nip, res, addabt, jacbt, method=meth, jacobian=miter)
            call s%set_tolerances(rtol, atol)
            call setic(y)
            call s%start(tinit, y)   ! (dy/dt is computed)
            write (*, 99004) rtol, atol, mf
99004       format(////90('*')//'Run with rtol =', d9.1, '  atol =', &
                   d9.1, '   mf =', i3///)
            ! Loop over output times for each case
            do io = 1, nout
                call s%integrate(tout(io), y, istat)
                st = s%stats()
                t = s%t()
                write (*, 99005) t, st%last_step, st%last_order, st%steps
99005           format(' At time t =', d12.5, '  current h =', d12.5, &
                       '  current order =', i2, '  current nst =', i5/)
                if (io == nout) call edit(y)
                ! If it failed, print a message and go to the next case.
                if (istat /= ODE_SUCCESS) then
                    write (*, 99006) mf, t, istat
99006               format(//20x, 'Final time reached for mf = ', i2, &
                           ' was t = ', d12.5/25x, 'at which istate = ', &
                           i2//)
                    nerr = nerr + 1
                    cycle methods
                end if
            end do
            ! Print final statistics.
            write (*, 99007) mf, st%steps, st%f_evaluations, st%jacobian_evaluations, &
                st%real_work, st%integer_work
99007       format(//'Final statistics for mf = ', i2, ':', i5, &
                   ' steps,', i6, ' res,', i6, ' jacobians,'/30x, &
                   'rwork size =', i6, ',  iwork size =', i6)
            ! Estimate the final error and print the result.
            call maxerr(y, abermx)
            errfac = abermx/tols(jtol)
            if (errfac < 100.0_wp) then
                write (*, 99008) errfac
99008           format('Final output is correct to within ', d9.2, &
                       '  times local error tolerance. ')
            else
                write (*, 99009) errfac
99009           format('Final output is wrong by ', d9.2, &
                       '  times local error tolerance.')
                nerr = nerr + 1
            end if
        end do methods
    end do
end do

write (*, 99010) nerr
99010 format(//90('*')//'Run completed: ', i3, ' errors encountered')

contains

subroutine setic(y)
    !! the initial profiles: square waves
    real(wp), intent(out) :: y(ncomp, nip)
    real(wp), parameter   :: amp(ncomp) = [0.2_wp, 0.3_wp, 0.5_wp]
    integer               :: k, n14, n34
    n14 = nint/4
    n34 = 3*n14
    do k = 1, nip
        if (k < n14 .or. k > n34) then
            y(:, k) = 0.0_wp
        else if (k == n14 .or. k == n34) then
            y(:, k) = 0.5_wp*amp
        else
            y(:, k) = amp
        end if
    end do
end subroutine setic

subroutine res(me, t, y, v, r, ires)
    !! r = g(y) - A v
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), v(:)
    real(wp), intent(out)            :: r(:)
    integer, intent(inout)           :: ires
    call gfun(y, r)
    if (ires == -1) return
    call subav(r, v)
end subroutine res

subroutine gfun(y, g)
    real(wp), intent(in)  :: y(ncomp, nip)
    real(wp), intent(out) :: g(ncomp, nip)
    real(wp)              :: cc, cl, cr, dli, dri
    integer               :: i, k
    ! left-most interior point (k = 1)
    cc = y(1, 1) + y(2, 1) + y(3, 1)
    cr = y(1, 2) + y(2, 2) + y(3, 2)
    do i = 1, ncomp
        dri = y(i, 2) - y(i, 1)
        g(i, 1) = -r6d*(2.0_wp*cc*y(i, 2) + cr*dri) + eodsq(i)*(dri - y(i, 1))
    end do
    ! interior points k = 2 to nip-1
    do k = 2, nm1
        cl = y(1, k - 1) + y(2, k - 1) + y(3, k - 1)
        cc = y(1, k) + y(2, k) + y(3, k)
        cr = y(1, k + 1) + y(2, k + 1) + y(3, k + 1)
        do i = 1, ncomp
            dli = y(i, k) - y(i, k - 1)
            dri = y(i, k + 1) - y(i, k)
            g(i, k) = -r6d*(cl*dli + 2.0_wp*cc*(dli + dri) + cr*dri) + eodsq(i)*(dri - dli)
        end do
    end do
    ! right-most interior point (k = nip)
    cl = y(1, nm1) + y(2, nm1) + y(3, nm1)
    cc = y(1, nip) + y(2, nip) + y(3, nip)
    do i = 1, ncomp
        dli = y(i, nip) - y(i, nm1)
        g(i, nip) = -r6d*(cl*dli - 2.0_wp*cc*y(i, nm1)) - eodsq(i)*(y(i, nip) + dli)
    end do
end subroutine gfun

subroutine subav(r, v)
    !! r = r - A v
    real(wp), intent(inout) :: r(ncomp, nip)
    real(wp), intent(in)    :: v(ncomp, nip)
    real(wp)                :: aa1, aa4
    integer                 :: i, k
    aa1 = 1.0_wp/6.0_wp
    aa4 = 4.0_wp/6.0_wp
    do i = 1, ncomp
        r(i, 1) = r(i, 1) - (aa4*v(i, 1) + aa1*v(i, 2))
    end do
    do k = 2, nm1
        do i = 1, ncomp
            r(i, k) = r(i, k) - (aa1*v(i, k - 1) + aa4*v(i, k) + aa1*v(i, k + 1))
        end do
    end do
    do i = 1, ncomp
        r(i, nip) = r(i, nip) - (aa1*v(i, nm1) + aa4*v(i, nip))
    end do
end subroutine subav

subroutine addabt(me, t, y, mb, nb, pa, pb, pc)
    !! add the blocks of A
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    integer, intent(in)              :: mb, nb
    real(wp), intent(inout)          :: pa(:,:,:), pb(:,:,:), pc(:,:,:)
    real(wp)                         :: aa1, aa4
    integer                          :: i, k
    aa1 = 1.0_wp/6.0_wp
    aa4 = 4.0_wp/6.0_wp
    do k = 1, nb
        do i = 1, mb
            pa(i, i, k) = pa(i, i, k) + aa4
        end do
        if (k /= nb) then
            do i = 1, mb
                pb(i, i, k) = pb(i, i, k) + aa1
            end do
        end if
        if (k /= 1) then
            do i = 1, mb
                pc(i, i, k) = pc(i, i, k) + aa1
            end do
        end if
    end do
end subroutine addabt

subroutine jacbt(me, t, y, s, mb, nb, pa, pb, pc)
    !! the blocks of dr/dy (= dg/dy)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), s(:)
    integer, intent(in)              :: mb, nb
    real(wp), intent(inout)          :: pa(:,:,:), pb(:,:,:), pc(:,:,:)
    real(wp)                         :: yb(ncomp, nip)
    real(wp)                         :: cc, cl, cr, dlj, drj, paij, pbij, pcij, terma, termb, termc
    integer                          :: i, j, k
    yb = reshape(y, [ncomp, nip])
    ! left-most interior point (k = 1)
    cc = yb(1, 1) + yb(2, 1) + yb(3, 1)
    cr = yb(1, 2) + yb(2, 2) + yb(3, 2)
    terma = r6d*cr
    termb = -r6d*(2.0_wp*cc + cr)
    do j = 1, mb
        drj = yb(j, 2) - yb(j, 1)
        paij = -r6d*2.0_wp*yb(j, 2)
        pbij = -r6d*drj
        do i = 1, mb
            pa(i, j, 1) = paij
            pb(i, j, 1) = pbij
        end do
        pa(j, j, 1) = pa(j, j, 1) + terma - 2.0_wp*eodsq(j)
        pb(j, j, 1) = pb(j, j, 1) + termb + eodsq(j)
    end do
    ! interior points k = 2 to nip-1
    do k = 2, nm1
        cl = yb(1, k - 1) + yb(2, k - 1) + yb(3, k - 1)
        cc = yb(1, k) + yb(2, k) + yb(3, k)
        cr = yb(1, k + 1) + yb(2, k + 1) + yb(3, k + 1)
        terma = r6d*(cr - cl)
        termb = -r6d*(2.0_wp*cc + cr)
        termc = r6d*(2.0_wp*cc + cl)
        do j = 1, mb
            dlj = yb(j, k) - yb(j, k - 1)
            drj = yb(j, k + 1) - yb(j, k)
            paij = -r6d*2.0_wp*(dlj + drj)
            pbij = -r6d*drj
            pcij = -r6d*dlj
            do i = 1, mb
                pa(i, j, k) = paij
                pb(i, j, k) = pbij
                pc(i, j, k) = pcij
            end do
            pa(j, j, k) = pa(j, j, k) + terma - 2.0_wp*eodsq(j)
            pb(j, j, k) = pb(j, j, k) + termb + eodsq(j)
            pc(j, j, k) = pc(j, j, k) + termc + eodsq(j)
        end do
    end do
    ! right-most interior point (k = nip)
    cl = yb(1, nm1) + yb(2, nm1) + yb(3, nm1)
    cc = yb(1, nip) + yb(2, nip) + yb(3, nip)
    terma = -r6d*cl
    termc = r6d*(2.0_wp*cc + cl)
    do j = 1, mb
        dlj = yb(j, nip) - yb(j, nm1)
        paij = r6d*2.0_wp*yb(j, nm1)
        pcij = -r6d*dlj
        do i = 1, mb
            pa(i, j, nip) = paij
            pc(i, j, nip) = pcij
        end do
        pa(j, j, nip) = pa(j, j, nip) + terma - 2.0_wp*eodsq(j)
        pc(j, j, nip) = pc(j, j, nip) + termc + eodsq(j)
    end do
end subroutine jacbt

subroutine edit(y)
    real(wp), intent(in) :: y(ncomp, nip)
    integer              :: i
    do i = 1, ncomp
        write (*, 99001) i, y(i, :)
99001   format(' Values of PDE component i =', i3/15(7d12.4/))
    end do
end subroutine edit

subroutine maxerr(y, abermx)
    !! the maximum error, against the correct solution at t = 0.4
    real(wp), intent(in)  :: y(ncomp, nip)
    real(wp), intent(out) :: abermx
    real(wp), parameter   :: u1(99) = [ &
        1.70956682e-03_wp, 3.43398445e-03_wp, 5.18783349e-03_wp, 6.98515842e-03_wp,&
        8.83921016e-03_wp, 1.07622016e-02_wp, 1.27650806e-02_wp, 1.48573251e-02_wp,&
        1.70467655e-02_wp, 1.93394396e-02_wp, 2.17394852e-02_wp, 2.42490773e-02_wp,&
        2.68684152e-02_wp, 2.95957660e-02_wp, 3.24275691e-02_wp, 3.53586054e-02_wp,&
        3.83822285e-02_wp, 4.14906520e-02_wp, 4.46752791e-02_wp, 4.79270545e-02_wp,&
        5.12368132e-02_wp, 5.45956048e-02_wp, 5.79949684e-02_wp, 6.14271460e-02_wp,&
        6.48852271e-02_wp, 6.83632267e-02_wp, 7.18561029e-02_wp, 7.53597274e-02_wp,&
        7.88708192e-02_wp, 8.23868545e-02_wp, 8.59059616e-02_wp, 8.94268082e-02_wp,&
        9.29484864e-02_wp, 9.64703968e-02_wp, 9.99921344e-02_wp, 1.03513375e-01_wp,&
        1.07033760e-01_wp, 1.10552783e-01_wp, 1.14069668e-01_wp, 1.17583246e-01_wp,&
        1.21091827e-01_wp, 1.24593066e-01_wp, 1.28083828e-01_wp, 1.31560049e-01_wp,&
        1.35016617e-01_wp, 1.38447256e-01_wp, 1.41844451e-01_wp, 1.45199401e-01_wp,&
        1.48502033e-01_wp, 1.51741065e-01_wp, 1.54904135e-01_wp, 1.57977973e-01_wp,&
        1.60948623e-01_wp, 1.63801670e-01_wp, 1.66522463e-01_wp, 1.69096305e-01_wp,&
        1.71508595e-01_wp, 1.73744902e-01_wp, 1.75790974e-01_wp, 1.77632682e-01_wp,&
        1.79255895e-01_wp, 1.80646319e-01_wp, 1.81789276e-01_wp, 1.82669470e-01_wp,&
        1.83270725e-01_wp, 1.83575716e-01_wp, 1.83565712e-01_wp, 1.83220322e-01_wp,&
        1.82517279e-01_wp, 1.81432251e-01_wp, 1.79938706e-01_wp, 1.78007835e-01_wp,&
        1.75608540e-01_wp, 1.72707519e-01_wp, 1.69269456e-01_wp, 1.65257378e-01_wp,&
        1.60633244e-01_wp, 1.55358941e-01_wp, 1.49398029e-01_wp, 1.42718981e-01_wp,&
        1.35301474e-01_wp, 1.27148627e-01_wp, 1.18308730e-01_wp, 1.08905085e-01_wp,&
        9.91559295e-02_wp, 8.93515884e-02_wp, 7.97824293e-02_wp, 7.06663514e-02_wp,&
        6.21244732e-02_wp, 5.41994827e-02_wp, 4.68848207e-02_wp, 4.01465202e-02_wp,&
        3.39357642e-02_wp, 2.81954415e-02_wp, 2.28635569e-02_wp, 1.78750916e-02_wp,&
        1.31630892e-02_wp, 8.65933391e-03_wp, 4.29480447e-03_wp]
    real(wp), parameter   :: u2(99) = [ &
        7.17416019e-06_wp, 1.70782645e-05_wp, 3.31245126e-05_wp, 6.01588363e-05_wp,&
        1.05339286e-04_wp, 1.79174771e-04_wp, 2.96719122e-04_wp, 4.78862606e-04_wp,&
        7.53598916e-04_wp, 1.15707860e-03_wp, 1.73420412e-03_wp, 2.53849668e-03_wp,&
        3.63099110e-03_wp, 5.07800919e-03_wp, 6.94782549e-03_wp, 9.30645443e-03_wp,&
        1.22130079e-02_wp, 1.57152366e-02_wp, 1.98459102e-02_wp, 2.46205841e-02_wp,&
        3.00370492e-02_wp, 3.60764461e-02_wp, 4.27057301e-02_wp, 4.98809820e-02_wp,&
        5.75510102e-02_wp, 6.56607602e-02_wp, 7.41541974e-02_wp, 8.29764928e-02_wp,&
        9.20754824e-02_wp, 1.01402468e-01_wp, 1.10912474e-01_wp, 1.20564094e-01_wp,&
        1.30319039e-01_wp, 1.40141489e-01_wp, 1.49997326e-01_wp, 1.59853293e-01_wp,&
        1.69676126e-01_wp, 1.79431680e-01_wp, 1.89084097e-01_wp, 1.98595037e-01_wp,&
        2.07923034e-01_wp, 2.17023055e-01_wp, 2.25846345e-01_wp, 2.34340694e-01_wp,&
        2.42451240e-01_wp, 2.50121934e-01_wp, 2.57297724e-01_wp, 2.63927433e-01_wp,&
        2.69967170e-01_wp, 2.75383917e-01_wp, 2.80158840e-01_wp, 2.84289739e-01_wp,&
        2.87792167e-01_wp, 2.90698875e-01_wp, 2.93057586e-01_wp, 2.94927384e-01_wp,&
        2.96374262e-01_wp, 2.97466488e-01_wp, 2.98270390e-01_wp, 2.98847025e-01_wp,&
        2.99249945e-01_wp, 2.99524080e-01_wp, 2.99705593e-01_wp, 2.99822450e-01_wp,&
        2.99895431e-01_wp, 2.99939301e-01_wp, 2.99963931e-01_wp, 2.99975129e-01_wp,&
        2.99974996e-01_wp, 2.99961526e-01_wp, 2.99927041e-01_wp, 2.99854809e-01_wp,&
        2.99712769e-01_wp, 2.99442742e-01_wp, 2.98942676e-01_wp, 2.98038511e-01_wp,&
        2.96441259e-01_wp, 2.93684573e-01_wp, 2.89040478e-01_wp, 2.81421884e-01_wp,&
        2.69315148e-01_wp, 2.50874185e-01_wp, 2.24457680e-01_wp, 1.89885662e-01_wp,&
        1.49894358e-01_wp, 1.09927672e-01_wp, 7.54041273e-02_wp, 4.90259517e-02_wp,&
        3.06080023e-02_wp, 1.85165524e-02_wp, 1.09104125e-02_wp, 6.27726960e-03_wp,&
        3.53002680e-03_wp, 1.94049735e-03_wp, 1.04218859e-03_wp, 5.45964314e-04_wp,&
        2.77379128e-04_wp, 1.33343739e-04_wp, 5.32660444e-05_wp]
    real(wp), parameter   :: u3(99) = [ &
        1.86765383e-10_wp, 1.96772458e-09_wp, 1.19111389e-08_wp, 5.54964761e-08_wp,&
        2.18340713e-07_wp, 7.55899524e-07_wp, 2.35604385e-06_wp, 6.70801745e-06_wp,&
        1.76224112e-05_wp, 4.30351929e-05_wp, 9.82592148e-05_wp, 2.10736217e-04_wp,&
        4.26209304e-04_wp, 8.15657041e-04_wp, 1.48160943e-03_wp, 2.56186555e-03_wp,&
        4.22851247e-03_wp, 6.68078970e-03_wp, 1.01317466e-02_wp, 1.47903961e-02_wp,&
        2.08424987e-02_wp, 2.84336008e-02_wp, 3.76573037e-02_wp, 4.85502549e-02_wp,&
        6.10936693e-02_wp, 7.52198901e-02_wp, 9.08218891e-02_wp, 1.07763660e-01_wp,&
        1.25889931e-01_wp, 1.45034247e-01_wp, 1.65025016e-01_wp, 1.85689556e-01_wp,&
        2.06856371e-01_wp, 2.28356037e-01_wp, 2.50021072e-01_wp, 2.71685149e-01_wp,&
        2.93181998e-01_wp, 3.14344301e-01_wp, 3.35002907e-01_wp, 3.54986687e-01_wp,&
        3.74123404e-01_wp, 3.92241969e-01_wp, 4.09176451e-01_wp, 4.24772089e-01_wp,&
        4.38893320e-01_wp, 4.51433444e-01_wp, 4.62324969e-01_wp, 4.71549073e-01_wp,&
        4.79142163e-01_wp, 4.85197409e-01_wp, 4.89859810e-01_wp, 4.93314543e-01_wp,&
        4.95770115e-01_wp, 4.97439231e-01_wp, 4.98520996e-01_wp, 4.99187563e-01_wp,&
        4.99576941e-01_wp, 4.99791928e-01_wp, 4.99903753e-01_wp, 4.99958343e-01_wp,&
        4.99983239e-01_wp, 4.99993785e-01_wp, 4.99997902e-01_wp, 4.99999367e-01_wp,&
        4.99999835e-01_wp, 4.99999965e-01_wp, 4.99999995e-01_wp, 5.00000000e-01_wp,&
        5.00000000e-01_wp, 4.99999997e-01_wp, 4.99999976e-01_wp, 4.99999863e-01_wp,&
        4.99999315e-01_wp, 4.99996914e-01_wp, 4.99987300e-01_wp, 4.99951740e-01_wp,&
        4.99829328e-01_wp, 4.99435130e-01_wp, 4.98245007e-01_wp, 4.94883400e-01_wp,&
        4.86081966e-01_wp, 4.65174923e-01_wp, 4.21856650e-01_wp, 3.47885738e-01_wp,&
        2.49649938e-01_wp, 1.51648615e-01_wp, 7.80173239e-02_wp, 3.47983164e-02_wp,&
        1.38686441e-02_wp, 5.05765688e-03_wp, 1.71052539e-03_wp, 5.38966324e-04_wp,&
        1.57923694e-04_wp, 4.27352191e-05_wp, 1.05512005e-05_wp, 2.33068621e-06_wp,&
        4.45404604e-07_wp, 6.88336884e-08_wp, 7.23875975e-09_wp]
    real(wp)              :: ae1, ae2, ae3
    integer               :: k
    abermx = 0.0_wp
    do k = 1, nip
        ae1 = abs(y(1, k) - u1(k))
        ae2 = abs(y(2, k) - u2(k))
        ae3 = abs(y(3, k) - u3(k))
        abermx = max(abermx, ae1, ae2, ae3)
    end do
end subroutine maxerr

end program lsoibt
