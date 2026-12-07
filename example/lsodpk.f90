!>
!! Demonstration program for DLSODPK.
!! ODE system from ns-species interaction pde in 2 dimensions.
!! This is the version of 14 June 2001.
!!
!! This version is in double precision.
!-----------------------------------------------------------------------
!! This program solves a stiff ODE system that arises from a system
!! of partial differential equations.  The PDE system is a food web
!! population model, with predator-prey interaction and diffusion on
!! the unit square in two dimensions.  The dependent variable vector is
!!```text
!!         1   2        ns
!!   c = (c , c , ..., c  )
!!```
!! and the PDEs are as follows:
!!```text
!!     i               i      i
!!   dc /dt  =  d(i)*(c    + c   )  +  f (x,y,c)  (i=1,...,ns)
!!                     xx     yy        i
!!
!! where
!!                  i          ns         j
!!   f (x,y,c)  =  c *(b(i) + sum a(i,j)*c )
!!    i                       j=1
!!```
!! The number of species is ns = 2*np, with the first np being prey and
!! the last np being predators.  The coefficients a(i,j), b(i), d(i) are:
!!```text
!!   a(i,i) = -a  (all i)
!!   a(i,j) = -g  (i .le. np, j .gt. np)
!!   a(i,j) =  e  (i .gt. np, j .le. np)
!!   b(i) =  b*(1 + alpha*x*y)  (i .le. np)
!!   b(i) = -b*(1 + alpha*x*y)  (i .gt. np)
!!   d(i) = dprey  (i .le. np)
!!   d(i) = dpred  (i .gt. np)
!!```
!! The various scalar parameters are set in subroutine setpar.
!!
!! The boundary conditions are: normal derivative = 0.
!! A polynomial in x and y is used to set the initial conditions.
!!
!! The PDEs are discretized by central differencing on a mx by my mesh.
!!
!! The ODE system is solved by DLSODPK using method flag values
!! mf = 10, 21, 22, 23, 24, 29.  The final time is tmax = 10, except
!! that for mf = 10 it is tmax = 1.0d-3 because the problem is stiff,
!! and for mf = 23 and 24 it is tmax = 2 because the lack of symmetry
!! in the problem makes these methods more costly.
!!
!! Two preconditioner matrices are used.  One uses a fixed number of
!! Gauss-Seidel iterations based on the diffusion terms only.
!! The other preconditioner is a block-diagonal matrix based on
!! the partial derivatives of the interaction terms f only, using
!! block-grouping (computing only a subset of the ns by ns blocks).
!! For mf = 21 and 22, these two preconditioners are applied on
!! the left and right, respectively, and for mf = 23 and 24 the product
!! of the two is used as the one preconditioner matrix.
!! For mf = 29, the inverse of the product is applied.
!!
!! Two output files are written: one with the problem description and
!! and performance statistics on unit 6, and one with solution profiles
!! at selected output times (for mf = 22 only) on unit 8.
!!-----------------------------------------------------------------------
!! Note: In addition to the main program and 10 subroutines
!! given below, this program requires the LINPACK subroutines
!! DGEFA and DGESL, and the BLAS routine DAXPY.
!!-----------------------------------------------------------------------
!!### Reference:
!!     Peter N. Brown and Alan C. Hindmarsh,
!!     Reduced Storage Matrix Methods in Stiff ODE Systems,
!!     J. Appl. Math. & Comp., 31 (1989), pp. 40-91;
!!     Also LLNL Report UCRL-95088, Rev. 1, June 1987.
!!
!! This version uses the odepack module (the object-oriented interface),
!! with lsodpk_solver; its output is that of the original demo.
!! The preconditioner uses the library's LINPACK routines DGEFA and DGESL
!! and the BLAS routine DAXPY (module odepack_linalg), and DVNORM (module
!! odepack_norms). In the original, the interaction rates computed by f
!! were kept in the second half of an array of length 2*neq passed as y;
!! here they are kept in the array rates.
!-----------------------------------------------------------------------
program lsodpk
use odepack
use odepack_linalg, only: daxpy, dgefa, dgesl
use odepack_norms, only: dvnorm
implicit none

! the problem parameters (set in setpar)
real(wp) :: aa, ee, gg, bb, dprey, dpred, alph
real(wp) :: ax, ay, dx, dy
real(wp) :: acoef(20, 20), bcoef(20), cox(20), coy(20), diff(20)
integer  :: ns, mx, my, mxns
! the preconditioner parameters
real(wp)              :: uround, srur
integer               :: mp, mq, mpsq, itmax
integer               :: meshx, meshy, ngx, ngy, ngrp, mxmp
integer               :: jgx(21), jgy(21), jigx(50), jigy(50), jxr(20), jyr(20)
real(wp), allocatable :: rates(:)   ! the interaction rates, from the last call of fweb

type(lsodpk_solver)   :: s
type(ode_stats)       :: st
real(wp)              :: atol, avdim, rcfl, rcfn, rtol, t, tout
real(wp), allocatable :: cc(:)
integer               :: i, iout, jpre, k, mf, neq, nfldif, nfndif, nli, nlidif, nni, nnidif, nout, nsdif, nst, ncfn, ncfl, istat
integer, parameter    :: mfs(6) = [10, 21, 22, 23, 24, 29]

open (unit=8, file='ccout', status='replace')

ax = 1.0_wp
ay = 1.0_wp
! Set the problem parameters.
call setpar()
neq = ns*mx*my
mxns = mx*ns
dx = ax/(mx - 1)
dy = ay/(my - 1)
do i = 1, ns
    cox(i) = diff(i)/dx**2
    coy(i) = diff(i)/dy**2
end do
allocate (cc(neq), rates(neq))

! Write heading.
write (*, 99001) ns, mx, my, neq
99001 format(' Demonstration program for DLSODPK package'// &
             ' Food web problem with ns species, ns =', i4/ &
             ' Predator-prey interaction and diffusion on a 2-d square' &
             //' Mesh dimensions (mx,my) =', &
             2i4/' Total system size is neq =', i7//)
write (*, 99002) aa, ee, gg, bb, dprey, dpred, alph
99002 format(' Matrix parameters:  a =', d12.4, '   e =', d12.4, '   g =', &
             d12.4/20x, ' b =', d12.4//' Diffusion coefficients: dprey =' &
             , d12.4, '   dpred =', d12.4/' Rate parameter alpha =', &
             d12.4//)

! Set the method parameters.
jpre = ODE_BOTH_PRECONDITIONING
mp = ns
mq = mx*my
mpsq = ns*ns
uround = epsilon(0.0_wp)
srur = sqrt(uround)
meshx = mx
meshy = my
mxmp = meshx*mp
ngx = 2
ngy = 2
ngrp = ngx*ngy
call gset(meshx, ngx, jgx, jigx, jxr)
call gset(meshy, ngy, jgy, jigy, jyr)
itmax = 5
rtol = 1.0e-5_wp
atol = rtol
write (*, 99003) ngrp, ngx, ngy, itmax, rtol, atol
99003 format(' Preconditioning uses interaction-only block-diagonal', &
             ' matrix'/ &
             ' with block-grouping, and Gauss-Seidel iterations'// &
             ' Number of diagonal block groups = ngrp =', i4, &
             '   (ngx by ngy, ngx =', i2, '  ngy =', i2, &
             ' )'//' G-S preconditioner uses itmax iterations, itmax =' &
             , i3//' Tolerance parameters: rtol =', d10.2, '   atol =', &
             d10.2)

! Loop over mf values 10, 21, ..., 24, 29.
do k = 1, size(mfs)
    mf = mfs(k)
    write (*, 99004) mf
99004 format(//80('-')//' Solution with mf =', &
             i3//'   t       nstep  nfe  nni  nli  npe  nq', &
             4x, 'h          avdim    ncf rate    lcf rate')
    call s%initialize(neq, fweb, jacbg, solsbg, method=mf/10, krylov=mod(mf, 10), preconditioning=jpre, &
                      lwp=mpsq*ngrp, liwp=mp*ngrp)
    call s%set_tolerances(rtol, atol)
    t = 0.0_wp
    tout = 1.0e-8_wp
    nout = 18
    if (mf == 10) nout = 6
    if (mf == 23 .or. mf == 24) nout = 10
    call cinit(cc)
    call s%start(t, cc)
    if (mf == 22) call outweb(t, cc, ns, mx, my, 8)
    nli = 0
    nni = 0
    ncfn = 0
    ncfl = 0
    nst = 0
    ! Loop over output times.
    do iout = 1, nout
        call s%integrate(tout, cc, istat)
        st = s%stats()
        t = s%t()
        nsdif = st%steps - nst
        nst = st%steps
        nnidif = st%nonlinear_iterations - nni
        nni = st%nonlinear_iterations
        nlidif = st%linear_iterations - nli
        nli = st%linear_iterations
        nfndif = st%nonlinear_failures - ncfn
        ncfn = st%nonlinear_failures
        nfldif = st%linear_failures - ncfl
        ncfl = st%linear_failures
        avdim = 0.0_wp
        rcfn = 0.0_wp
        rcfl = 0.0_wp
        if (nnidif > 0) avdim = real(nlidif, wp)/real(nnidif, wp)
        if (nsdif > 0) rcfn = real(nfndif, wp)/real(nsdif, wp)
        if (nnidif > 0) rcfl = real(nfldif, wp)/real(nnidif, wp)
        write (*, 99005) t, nst, st%f_evaluations, nni, nli, st%jacobian_evaluations, &
            st%last_order, st%last_step, avdim, rcfn, rcfl
99005   format(d10.2, i5, i6, 3i5, i4, 2d11.2, d10.2, d12.2)
        if (mf == 22 .and. mod(iout, 3) == 0) call outweb(t, cc, ns, mx, my, 8)
        if (istat == ODE_SUCCESS) then
            if (tout > 0.9_wp) tout = tout + 1.0_wp
            if (tout < 0.9_wp) tout = tout*10.0_wp
        else
            write (*, 99006) t
99006       format(//' final time reached =', d12.4//)
            exit
        end if
    end do

    st = s%stats()
    if (st%nonlinear_iterations > 0) avdim = real(st%linear_iterations, wp)/real(st%nonlinear_iterations, wp)
    write (*, 99007) st%real_work, st%integer_work, st%steps, st%f_evaluations, &
        st%jacobian_evaluations, st%psol_calls, st%nonlinear_iterations, st%linear_iterations, &
        avdim, st%nonlinear_failures, st%linear_failures
99007 format(//' Final statistics for this run:'/ &
             ' rwork size =', i8, '   iwork size =', &
             i6/' number of time steps            =', &
             i5/' number of f evaluations         =', &
             i5/' number of preconditioner evals. =', &
             i5/' number of preconditioner solves =', &
             i5/' number of nonlinear iterations  =', &
             i5/' number of linear iterations     =', &
             i5/' average subspace dimension  =', f8.4/i5, &
             ' nonlinear conv. failures,', i5, &
             ' linear conv. failures')
end do

contains

subroutine setpar()
    integer :: i, j, np
    np = 3
    mx = 6
    my = 6
    aa = 1.0_wp
    ee = 1.0e4_wp
    gg = 0.5e-6_wp
    bb = 1.0_wp
    dprey = 1.0_wp
    dpred = 0.5_wp
    alph = 1.0_wp
    ns = 2*np
    acoef = 0.0_wp   ! (only some elements are set below; rate reads all of acoef(1:ns,1:ns))
    do j = 1, np
        do i = 1, np
            acoef(np + i, j) = ee
            acoef(i, np + j) = -gg
        end do
        acoef(j, j) = -aa
        acoef(np + j, np + j) = -aa
        bcoef(j) = bb
        bcoef(np + j) = -bb
        diff(j) = dprey
        diff(np + j) = dpred
    end do
end subroutine setpar

subroutine gset(m, ng, jg, jig, jr)
    !! the block groups along one axis
    integer, intent(in)  :: m, ng
    integer, intent(out) :: jg(:), jig(:), jr(:)
    integer              :: ig, j, len1, mper, ngm1
    mper = m/ng
    do ig = 1, ng
        jg(ig) = 1 + (ig - 1)*mper
    end do
    jg(ng + 1) = m + 1
    ngm1 = ng - 1
    len1 = ngm1*mper
    do j = 1, len1
        jig(j) = 1 + (j - 1)/mper
    end do
    len1 = len1 + 1
    do j = len1, m
        jig(j) = ng
    end do
    do ig = 1, ngm1
        jr(ig) = int(0.5_wp + (ig - 0.5_wp)*mper)
    end do
    jr(ng) = int(0.5_wp*(1 + ngm1*mper + m))
end subroutine gset

subroutine cinit(cc)
    real(wp), intent(out) :: cc(:)
    real(wp)              :: argx, argy, x, y
    integer               :: i, ioff, iyoff, jx, jy
    do jy = 1, my
        y = (jy - 1)*dy
        argy = 16.0_wp*y*y*(ay - y)*(ay - y)
        iyoff = mxns*(jy - 1)
        do jx = 1, mx
            x = (jx - 1)*dx
            argx = 16.0_wp*x*x*(ax - x)*(ax - x)
            ioff = iyoff + ns*(jx - 1)
            do i = 1, ns
                cc(ioff + i) = 10.0_wp + i*argx*argy
            end do
        end do
    end do
end subroutine cinit

subroutine outweb(t, c, ns, mx, my, lun)
    real(wp), intent(in) :: t
    integer, intent(in)  :: ns, mx, my, lun
    real(wp), intent(in) :: c(ns, mx, my)
    integer              :: i, jx, jy
    write (lun, 99001) t
99001 format(/80('-')/30x, 'At time t = ', d16.8/80('-'))
    do i = 1, ns
        write (lun, 99002) i
99002   format(' the species c(', i2, ') values are:')
        do jy = my, 1, -1
            write (lun, 99003) (c(i, jx, jy), jx=1, mx)
99003       format(6(1x, g12.6))
        end do
        write (lun, 99004)
99004   format(80('-'), /)
    end do
end subroutine outweb

subroutine fweb(me, t, cc, cdot)
    !! the right-hand side; also saves the interaction rates
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, cc(:)
    real(wp), intent(out)            :: cdot(:)
    real(wp)                         :: dcxli, dcxui, dcyli, dcyui, x, y
    integer                          :: i, ic, ici, idxl, idxu, idyl, idyu, iyoff, jx, jy
    do jy = 1, my
        y = (jy - 1)*dy
        iyoff = mxns*(jy - 1)
        idyu = mxns
        if (jy == my) idyu = -mxns
        idyl = mxns
        if (jy == 1) idyl = -mxns
        do jx = 1, mx
            x = (jx - 1)*dx
            ic = iyoff + ns*(jx - 1) + 1
            ! Get interaction rates at one point (x,y).
            call webr(x, y, cc(ic:ic + ns - 1), rates(ic:ic + ns - 1))
            idxu = ns
            if (jx == mx) idxu = -ns
            idxl = ns
            if (jx == 1) idxl = -ns
            do i = 1, ns
                ici = ic + i - 1
                ! Do differencing in y.
                dcyli = cc(ici) - cc(ici - idyl)
                dcyui = cc(ici + idyu) - cc(ici)
                ! Do differencing in x.
                dcxli = cc(ici) - cc(ici - idxl)
                dcxui = cc(ici + idxu) - cc(ici)
                ! Collect terms and load cdot elements.
                cdot(ici) = coy(i)*(dcyui - dcyli) + cox(i)*(dcxui - dcxli) + rates(ici)
            end do
        end do
    end do
end subroutine fweb

subroutine webr(x, y, c, rate)
    !! the interaction rates at one point
    real(wp), intent(in)  :: x, y, c(:)
    real(wp), intent(out) :: rate(:)
    real(wp)              :: fac
    integer               :: i
    rate = 0.0_wp
    do i = 1, ns
        call daxpy(ns, c(i), acoef(:, i), 1, rate, 1)
    end do
    fac = 1.0_wp + alph*x*y
    do i = 1, ns
        rate(i) = c(i)*(bcoef(i)*fac + rate(i))
    end do
end subroutine webr

subroutine jacbg(me, t, cc, ccsv, rewt, f0, f1, hl0, jok, bd, ipbd, ier)
    !! the block-diagonal preconditioner: difference quotients of the
    !! interaction rates, at one point per block group, then LU
    !! decompositions of the blocks
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t
    real(wp), intent(inout)          :: cc(:)
    real(wp), intent(in)             :: ccsv(:), rewt(:), f0(:)
    real(wp), intent(inout)          :: f1(:)
    real(wp), intent(in)             :: hl0
    integer, intent(in)              :: jok
    real(wp), intent(inout)          :: bd(:)
    integer, intent(inout)           :: ipbd(:)
    integer, intent(out)             :: ier
    real(wp)                         :: fac, r, r0
    integer                          :: i, ibd, idiag, if0, if00, ig, igx, igy, iip, j, jj, jx, jy, n
    n = size(cc)
    ier = 0
    ! Make mp calls to fbg to approximate each diagonal block of the
    ! Jacobian. Here rates contains the base value; r0 is a minimum
    ! increment factor for the difference quotient.
    fac = dvnorm(n, f0, rewt)
    r0 = 1000.0_wp*abs(hl0)*uround*n*fac
    if (r0 == 0.0_wp) r0 = 1.0_wp
    ibd = 0
    do igy = 1, ngy
        jy = jyr(igy)
        if00 = (jy - 1)*mxmp
        do igx = 1, ngx
            jx = jxr(igx)
            if0 = if00 + (jx - 1)*mp
            do j = 1, mp
                jj = if0 + j
                r = max(srur*abs(cc(jj)), r0/rewt(jj))
                cc(jj) = cc(jj) + r
                fac = -hl0/r
                call fbg(cc, jx, jy, f1)
                do i = 1, mp
                    bd(ibd + i) = (f1(i) - rates(if0 + i))*fac
                end do
                cc(jj) = ccsv(jj)
                ibd = ibd + mp
            end do
        end do
    end do
    ! Add the identity matrix and do LU decompositions on the blocks.
    ibd = 1
    iip = 1
    do ig = 1, ngrp
        idiag = ibd
        do i = 1, mp
            bd(idiag) = bd(idiag) + 1.0_wp
            idiag = idiag + (mp + 1)
        end do
        call dgefa(bd(ibd:ibd + mpsq - 1), mp, mp, ipbd(iip:iip + mp - 1), ier)
        if (ier /= 0) exit
        ibd = ibd + mpsq
        iip = iip + mp
    end do
end subroutine jacbg

subroutine fbg(cc, jx, jy, cdot)
    !! the interaction rates at the point (jx,jy)
    real(wp), intent(in)    :: cc(:)
    integer, intent(in)     :: jx, jy
    real(wp), intent(inout) :: cdot(:)
    integer                 :: iblok, ic
    real(wp)                :: x, y
    iblok = jx + (jy - 1)*mx
    y = (jy - 1)*dy
    x = (jx - 1)*dx
    ic = ns*(iblok - 1) + 1
    call webr(x, y, cc(ic:ic + ns - 1), cdot(1:ns))
end subroutine fbg

subroutine solsbg(me, t, cc, f0, wk, hl0, bd, ipbd, v, lr, ier)
    !! solve with the preconditioners: Gauss-Seidel iterations (left), the
    !! block-diagonal matrix (right), or both
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, cc(:), f0(:)
    real(wp), intent(inout)          :: wk(:)
    real(wp), intent(in)             :: hl0
    real(wp), intent(inout)          :: bd(:)
    integer, intent(inout)           :: ipbd(:)
    real(wp), intent(inout)          :: v(:)
    integer, intent(in)              :: lr
    integer, intent(out)             :: ier
    integer                          :: ibd, ig0, igm1, igx, igy, iip, iv, jx, jy
    ier = 0
    if (lr == 0 .or. lr == 1 .or. lr == 3) call gs(size(v), hl0, v, wk)
    if (lr == 0 .or. lr == 2 .or. lr == 3) then
        iv = 1
        do jy = 1, meshy
            igy = jigy(jy)
            ig0 = (igy - 1)*ngx
            do jx = 1, meshx
                igx = jigx(jx)
                igm1 = igx - 1 + ig0
                ibd = 1 + igm1*mpsq
                iip = 1 + igm1*mp
                call dgesl(bd(ibd:ibd + mpsq - 1), mp, mp, ipbd(iip:iip + mp - 1), v(iv:iv + mp - 1), 0)
                iv = iv + mp
            end do
        end do
    end if
end subroutine solsbg

subroutine gs(n, hl0, z, x)
    !! itmax Gauss-Seidel iterations for the diffusion terms: z is the
    !! right-hand side, then the solution; x is work space
    integer, intent(in)     :: n
    real(wp), intent(in)    :: hl0
    real(wp), intent(inout) :: z(n), x(n)
    real(wp)                :: beta(20), beta2(20), cof1(20), gamma(20), gamma2(20)
    real(wp)                :: elamda
    integer                 :: i, ic, ici, iter, iyoff, jx, jy
    !-----------------------------------------------------------------------
    ! Write matrix as P = D - L - U.
    ! Load local arrays beta, beta2, gamma, gamma2, and cof1.
    !-----------------------------------------------------------------------
    do i = 1 , ns
        elamda = 1.0_wp/(1.0_wp+2.0_wp*hl0*(cox(i)+coy(i)))
        beta(i) = hl0*cox(i)*elamda
        beta2(i) = 2.0_wp*beta(i)
        gamma(i) = hl0*coy(i)*elamda
        gamma2(i) = 2.0_wp*gamma(i)
        cof1(i) = elamda
    end do
    !-----------------------------------------------------------------------
    ! Begin iteration loop.
    ! Load array x with (D-inverse)*z for first iteration.
    !-----------------------------------------------------------------------
    iter = 1
    !
    do jy = 1 , my
        iyoff = mxns*(jy-1)
        do jx = 1 , mx
            ic = iyoff + ns*(jx-1)
            do i = 1 , ns
                ici = ic + i
                x(ici) = cof1(i)*z(ici)
                z(ici) = 0.0_wp
            end do
        end do
    end do
    do
        !-----------------------------------------------------------------------
        ! Calculate (I - (D-inverse)*L)-inverse * x.
        !-----------------------------------------------------------------------
        jy = 1
        do jx = 2 , mx - 1
            ic = ns*(jx-1)
            do i = 1 , ns
                ici = ic + i
                x(ici) = x(ici) + beta(i)*x(ici-ns)
            end do
        end do
        jx = mx
        ic = ns*(jx-1)
        do i = 1 , ns
            ici = ic + i
            x(ici) = x(ici) + beta2(i)*x(ici-ns)
        end do
        do jy = 2 , my - 1
            iyoff = mxns*(jy-1)
            jx = 1
            ic = iyoff
            do i = 1 , ns
                ici = ic + i
                x(ici) = x(ici) + gamma(i)*x(ici-mxns)
            end do
            do jx = 2 , mx - 1
                ic = iyoff + ns*(jx-1)
                do i = 1 , ns
                    ici = ic + i
                    x(ici) = (x(ici)+beta(i)*x(ici-ns)) + gamma(i)        &
                           & *x(ici-mxns)
                end do
            end do
            jx = mx
            ic = iyoff + ns*(jx-1)
            do i = 1 , ns
                ici = ic + i
                x(ici) = (x(ici)+beta2(i)*x(ici-ns)) + gamma(i)          &
                       & *x(ici-mxns)
            end do
        end do
        jy = my
        iyoff = mxns*(jy-1)
        jx = 1
        ic = iyoff
        do i = 1 , ns
            ici = ic + i
            x(ici) = x(ici) + gamma2(i)*x(ici-mxns)
        end do
        do jx = 2 , mx - 1
            ic = iyoff + ns*(jx-1)
            do i = 1 , ns
                ici = ic + i
                x(ici) = (x(ici)+beta(i)*x(ici-ns)) + gamma2(i)          &
                       & *x(ici-mxns)
            end do
        end do
        jx = mx
        ic = iyoff + ns*(jx-1)
        do i = 1 , ns
            ici = ic + i
            x(ici) = (x(ici)+beta2(i)*x(ici-ns)) + gamma2(i)*x(ici-mxns)
        end do
        !-----------------------------------------------------------------------
        ! Add increment x to z.
        !-----------------------------------------------------------------------
        do i = 1 , n
            z(i) = z(i) + x(i)
        end do
        !
        if ( iter>=itmax ) exit
        !-----------------------------------------------------------------------
        ! Calculate (D-inverse)*U*x.
        !-----------------------------------------------------------------------
        iter = iter + 1
        jy = 1
        jx = 1
        ic = ns*(jx-1)
        do i = 1 , ns
            ici = ic + i
            x(ici) = beta2(i)*x(ici+ns) + gamma2(i)*x(ici+mxns)
        end do
        do jx = 2 , mx - 1
            ic = ns*(jx-1)
            do i = 1 , ns
                ici = ic + i
                x(ici) = beta(i)*x(ici+ns) + gamma2(i)*x(ici+mxns)
            end do
        end do
        jx = mx
        ic = ns*(jx-1)
        do i = 1 , ns
            ici = ic + i
            x(ici) = gamma2(i)*x(ici+mxns)
        end do
        do jy = 2 , my - 1
            iyoff = mxns*(jy-1)
            jx = 1
            ic = iyoff
            do i = 1 , ns
                ici = ic + i
                x(ici) = beta2(i)*x(ici+ns) + gamma(i)*x(ici+mxns)
            end do
            do jx = 2 , mx - 1
                ic = iyoff + ns*(jx-1)
                do i = 1 , ns
                    ici = ic + i
                    x(ici) = beta(i)*x(ici+ns) + gamma(i)*x(ici+mxns)
                end do
            end do
            jx = mx
            ic = iyoff + ns*(jx-1)
            do i = 1 , ns
                ici = ic + i
                x(ici) = gamma(i)*x(ici+mxns)
            end do
        end do
        jy = my
        iyoff = mxns*(jy-1)
        jx = 1
        ic = iyoff
        do i = 1 , ns
            ici = ic + i
            x(ici) = beta2(i)*x(ici+ns)
        end do
        do jx = 2 , mx - 1
            ic = iyoff + ns*(jx-1)
            do i = 1 , ns
                ici = ic + i
                x(ici) = beta(i)*x(ici+ns)
            end do
        end do
        jx = mx
        ic = iyoff + ns*(jx-1)
        do i = 1 , ns
            ici = ic + i
            x(ici) = 0.0_wp
        end do
    end do
end subroutine gs

end program lsodpk
