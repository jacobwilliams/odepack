!>
!! Demonstration program for the DLSODKR package.
!! This is the version of 27 April 2005.
!!
!! This version is in double precision.
!!
!! An ODE system is generated from the following 2-species diurnal
!! kinetics advection-diffusion PDE system in 2 space dimensions:
!!```text
!! dc(i)/dt = Kh*(d/dx)**2 c(i) + V*dc(i)/dx + (d/dz)(Kv(z)*dc(i)/dz)
!!                 + Ri(c1,c2,t)      for i = 1,2,   where
!!   R1(c1,c2,t) = -q1*c1*c3 - q2*c1*c2 + 2*q3(t)*c3 + q4(t)*c2 ,
!!   R2(c1,c2,t) =  q1*c1*c3 - q2*c1*c2 - q4(t)*c2 ,
!!   Kv(z) = Kv0*exp(z/5) ,
!!```
!! Kh, V, Kv0, q1, q2, and c3 are constants, and q3(t) and q4(t)
!! vary diurnally.  The species are oxygen singlet and ozone.
!! The problem is posed on the square
!!```text
!!   0 .le. x .le. 20,    30 .le. z .le. 50   (all in km),
!!```
!! with homogeneous Neumann boundary conditions, and for time t in
!!```text
!!   0 .le. t .le. 86400 sec (1 day).
!!```
!! The PDE system is treated by central differences on a uniform
!! 10 x 10 mesh, with simple polynomial initial profiles.
!!
!! The problem is solved with DLSODKR, with the BDF/GMRES method and
!! the block-diagonal part of the Jacobian as a left preconditioner.
!! At intervals of 7200 sec (2 hrs), output includes sample values
!! of c1, c2, and c2tot = total of all c2 values.
!!
!! Roots of the function g = d(c2tot)/dt are found, i.e. the points at
!! which the total c2 (ozone) is stationary.
!!
!! Note: The preconditioner routines call LINPACK routines DGEFA, DGESL,
!! and the BLAS routines DCOPY and DSCAL.
!!
!! This version uses the odepack module (the object-oriented interface),
!! with lsodkr_solver; its output is that of the original demo.
!! The preconditioner uses the library's LINPACK routines DGEFA and DGESL
!! and the BLAS routine DAXPY (module odepack_linalg), and DVNORM (module
!! odepack_norms). In the original, the interaction rates computed by f
!! were kept in the second half of an array of length 2*neq passed as y;
!! here they are kept in the array rates.
!-----------------------------------------------------------------------
program lsodkr
use odepack
use odepack_linalg, only: dcopy, dscal, dgefa, dgesl
implicit none

real(wp), parameter :: dkh = 4.0e-6_wp, vel = 0.001_wp, dkv0 = 1.0e-8_wp, halfda = 4.32e4_wp, &
                       pi = 3.1415926535898_wp, twohr = 7200.0_wp, rtol = 1.0e-5_wp, floor = 100.0_wp
integer, parameter  :: mf = 22, jpre = 1
integer, parameter  :: mx = 10, mz = 10, mm = mx*mz, neq = 2*mx*mz

! the problem parameters; q3 and q4 are set by fdem (and q4 by gdem), at
! the t of their last call
real(wp) :: q1, q2, q3, q4, a3, a4, om, c3, dz, hdco, vdco, haco

type(lsodkr_solver) :: s
type(ode_stats)     :: st
real(wp)            :: atol, avdim, c2tot, cx, cz, dx, t, tout, x, z
real(wp)            :: y(2, mx, mz), yv(neq)
integer             :: iout, jroot(1), jx, jz, istat

! The problem parameters.
q1 = 1.63e-16_wp
q2 = 4.66e-16_wp
a3 = 22.62_wp
a4 = 7.601_wp
om = pi/halfda
c3 = 3.7e16_wp
dx = 20.0_wp/(mx - 1.0_wp)
dz = 20.0_wp/(mz - 1.0_wp)
hdco = dkh/dx**2
haco = vel/(2.0_wp*dx)
vdco = (1.0_wp/dz**2)*dkv0
atol = rtol*floor
! The initial profiles.
do jz = 1, mz
    z = 30.0_wp + (jz - 1.0_wp)*dz
    cz = (0.1_wp*(z - 40.0_wp))**2
    cz = 1.0_wp - cz + 0.5_wp*cz**2
    do jx = 1, mx
        x = (jx - 1.0_wp)*dx
        cx = (0.1_wp*(x - 10.0_wp))**2
        cx = 1.0_wp - cx + 0.5_wp*cx**2
        y(1, jx, jz) = 1.0e6_wp*cx*cz
        y(2, jx, jz) = 1.0e12_wp*cx*cz
    end do
end do
call s%initialize(neq, fdem, jacbd, solbd, method=mf/10, krylov=mod(mf, 10), preconditioning=jpre, &
                  lwp=8*mm, liwp=neq)
call s%set_tolerances(rtol, atol)
call s%set_roots(1, gdem)
call s%start(0.0_wp, reshape(y, [neq]))
t = 0.0_wp
tout = 0.0_wp

! Write heading, problem parameters, solution parameters.
write (*, 99001) mx, mz, mf, rtol, atol
99001 format('Demonstration program for DLSODKR package'// &
             '2D diurnal kinetics-transport PDE system with 2 species'/ &
             'Spatial mesh is', i3, ' by', i3/'Method flag is mf =', i3, &
             '   Tolerances are rtol =', d8.1, '   atol =', d8.1/ &
             'Left preconditioner uses block-diagonal part of Jacobian' &
             /'Root function finds stationary points of total ozone,'/ &
             '  i.e. roots of (d/dt)(sum of c2 over all mesh points)'/)

! Loop over output points, print sample solution values.
outer: do iout = 1, 13
    do
        call s%integrate(tout, yv, istat)
        y = reshape(yv, shape(y))
        st = s%stats()
        t = s%t()
        jroot = s%roots()
        write (*, 99002) t, st%steps, st%last_order, st%last_step
99002   format(/' t =', d10.3, 4x, 'no. steps =', i5, '   order =', i2, &
               '   stepsize =', d10.3)
        call c2sum(y, c2tot)
        write (*, 99003) y(1, 1, 1), y(1, 5, 5), y(1, 10, 10), y(2, 1, 1), y(2, 5, 5), y(2, 10, 10)
99003   format('   c1 (bot.left/middle/top rt.) =', &
               3d12.3/'   c2 (bot.left/middle/top rt.) =', 3d12.3)
        write (*, 99004) c2tot, jroot
99004   format('   total c2 =', d15.6, '   jroot =', &
               i2, ' (1 = root found, 0 = no root)')
        if (istat < 0) then
            write (*, 99005) istat
99005       format('DLSODKR returned istate = ', i3)
            exit outer
        end if
        if (istat == ODE_ROOT) cycle   ! (on to the same tout)
        tout = tout + twohr
        exit
    end do
end do outer

! Print final statistics.
st = s%stats()
avdim = real(st%linear_iterations, wp)/real(st%nonlinear_iterations, wp)
write (*, 99006) st%real_work, st%integer_work, st%steps, st%functional_steps, st%f_evaluations, &
    st%g_evaluations, st%jacobian_evaluations, st%jacobian_data_evaluations, st%psol_calls, &
    st%nonlinear_iterations, st%linear_iterations, avdim, st%nonlinear_failures, st%linear_failures
99006 format(//' Final statistics:'/' rwork size =', i5, 5x, &
             ' iwork size =', i4/' number of steps        =', i5, 5x, &
             'no. fnal. iter. steps  =', i5/' number of f evals.     =', &
             i5, 5x, 'number of g evals.     =', &
             i5/' number of prec. evals. =', i5, 5x, &
             'number of Jac. evals.  =', i5/' number of prec. solves =', &
             i5/' number of nonl. iters. =', i5, 5x, &
             'number of lin. iters.  =', &
             i5/' average Krylov subspace dimension (nli/nni)  =', &
             f8.4/' number of conv. failures:  nonlinear =', i3, &
             '  linear =', i3)

contains

subroutine fdem(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: ydot(:)
    call fdem_blocks(t, y, ydot)
end subroutine fdem

subroutine fdem_blocks(t, y, ydot)
    real(wp), intent(in)  :: t, y(2, mm)
    real(wp), intent(out) :: ydot(2, mm)
    real(wp)              :: c1, c1dn, c1lt, c1rt, c1up, c2, c2dn, c2lt, c2rt, c2up, czdn, czup, horad1, horad2, &
                             hord1, hord2, qq1, qq2, qq3, qq4, rkin1, rkin2, s, vertd1, vertd2, zdn, zup
    integer               :: iblok, iblok0, idn, ileft, iright, iup, jx, jz
    ! Set diurnal rate coefficients.
    s = sin(om*t)
    if (s > 0.0_wp) then
        q3 = exp(-a3/s)
        q4 = exp(-a4/s)
    else
        q3 = 0.0_wp
        q4 = 0.0_wp
    end if
    ! Loop over all grid points.
    do jz = 1, mz
        zdn = 30.0_wp + (jz - 1.5_wp)*dz
        zup = zdn + dz
        czdn = vdco*exp(0.2_wp*zdn)
        czup = vdco*exp(0.2_wp*zup)
        iblok0 = (jz - 1)*mx
        idn = -mx
        if (jz == 1) idn = mx
        iup = mx
        if (jz == mz) iup = -mx
        do jx = 1, mx
            iblok = iblok0 + jx
            c1 = y(1, iblok)
            c2 = y(2, iblok)
            ! Set kinetic rate terms.
            qq1 = q1*c1*c3
            qq2 = q2*c1*c2
            qq3 = q3*c3
            qq4 = q4*c2
            rkin1 = -qq1 - qq2 + 2.0_wp*qq3 + qq4
            rkin2 = qq1 - qq2 - qq4
            ! Set vertical diffusion terms.
            c1dn = y(1, iblok + idn)
            c2dn = y(2, iblok + idn)
            c1up = y(1, iblok + iup)
            c2up = y(2, iblok + iup)
            vertd1 = czup*(c1up - c1) - czdn*(c1 - c1dn)
            vertd2 = czup*(c2up - c2) - czdn*(c2 - c2dn)
            ! Set horizontal diffusion and advection terms.
            ileft = -1
            if (jx == 1) ileft = 1
            iright = 1
            if (jx == mx) iright = -1
            c1lt = y(1, iblok + ileft)
            c2lt = y(2, iblok + ileft)
            c1rt = y(1, iblok + iright)
            c2rt = y(2, iblok + iright)
            hord1 = hdco*(c1rt - 2.0_wp*c1 + c1lt)
            hord2 = hdco*(c2rt - 2.0_wp*c2 + c2lt)
            horad1 = haco*(c1rt - c1lt)
            horad2 = haco*(c2rt - c2lt)
            ! Load all terms into ydot.
            ydot(1, iblok) = vertd1 + hord1 + horad1 + rkin1
            ydot(2, iblok) = vertd2 + hord2 + horad2 + rkin2
        end do
    end do
end subroutine fdem_blocks

subroutine gdem(me, t, y, gout)
    !! the root function: the sum of the rates of c2
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:)
    real(wp), intent(out)            :: gout(:)
    call gdem_blocks(t, y, gout(1))
end subroutine gdem

subroutine gdem_blocks(t, y, gout)
    real(wp), intent(in)  :: t, y(2, mm)
    real(wp), intent(out) :: gout
    real(wp)              :: c1, c2, c2dn, c2dot, c2lt, c2rt, c2up, czdn, czup, horad2, hord2, qq1, qq2, qq4, &
                             rkin2, s, sum, vertd2, zdn, zup
    integer               :: iblok, iblok0, idn, ileft, iright, iup, jx, jz
    ! This routine computes the rates for c2 and adds them.
    ! Set diurnal rate coefficient q4.
    s = sin(om*t)
    if (s > 0.0_wp) then
        q4 = exp(-a4/s)
    else
        q4 = 0.0_wp
    end if
    sum = 0.0_wp
    ! Loop over all grid points.
    do jz = 1, mz
        zdn = 30.0_wp + (jz - 1.5_wp)*dz
        zup = zdn + dz
        czdn = vdco*exp(0.2_wp*zdn)
        czup = vdco*exp(0.2_wp*zup)
        iblok0 = (jz - 1)*mx
        idn = -mx
        if (jz == 1) idn = mx
        iup = mx
        if (jz == mz) iup = -mx
        do jx = 1, mx
            iblok = iblok0 + jx
            c1 = y(1, iblok)
            c2 = y(2, iblok)
            ! Set kinetic rate term for c2.
            qq1 = q1*c1*c3
            qq2 = q2*c1*c2
            qq4 = q4*c2
            rkin2 = qq1 - qq2 - qq4
            ! Set vertical diffusion terms for c2.
            c2dn = y(2, iblok + idn)
            c2up = y(2, iblok + iup)
            vertd2 = czup*(c2up - c2) - czdn*(c2 - c2dn)
            ! Set horizontal diffusion and advection terms for c2.
            ileft = -1
            if (jx == 1) ileft = 1
            iright = 1
            if (jx == mx) iright = -1
            c2lt = y(2, iblok + ileft)
            c2rt = y(2, iblok + iright)
            hord2 = hdco*(c2rt - 2.0_wp*c2 + c2lt)
            horad2 = haco*(c2rt - c2lt)
            ! Load all terms into c2dot and sum.
            c2dot = vertd2 + hord2 + horad2 + rkin2
            sum = sum + c2dot
        end do
    end do
    gout = sum
end subroutine gdem_blocks

subroutine jacbd(me, t, y, ysv, rewt, f0, f1, hl0, jok, bd, ipbd, ier)
    !! the block-diagonal preconditioner (the 2 by 2 diagonal blocks of the
    !! Jacobian); bd also keeps a copy of the blocks, reused when jok = 1
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t
    real(wp), intent(inout)          :: y(:)
    real(wp), intent(in)             :: ysv(:), rewt(:), f0(:)
    real(wp), intent(inout)          :: f1(:)
    real(wp), intent(in)             :: hl0
    integer, intent(in)              :: jok
    real(wp), intent(inout)          :: bd(:)
    integer, intent(inout)           :: ipbd(:)
    integer, intent(out)             :: ier
    call jacbd_blocks(y, hl0, jok, bd, ipbd, ier)
end subroutine jacbd

subroutine jacbd_blocks(y, hl0, jok, bd, ipbd, ier)
    real(wp), intent(in)    :: y(2, mm), hl0
    integer, intent(in)     :: jok
    real(wp), intent(inout) :: bd(2, 2, 2*mm)
    integer, intent(inout)  :: ipbd(2, mm)
    integer, intent(out)    :: ier
    real(wp)                :: c1, c2, czdn, czup, diag, temp, zdn, zup
    integer                 :: iblok, iblok0, jx, jz, lenbd
    lenbd = 4*mm
    ier = 0
    if (jok == 1) then
        ! Copy the saved block-diagonal approximate Jacobian into bd.
        call dcopy(lenbd, bd(1, 1, mm + 1), 1, bd, 1)
    else
        ! Compute and save the diagonal Jacobian blocks
        ! (using the q3 and q4 values computed on the last f call).
        do jz = 1, mz
            zdn = 30.0_wp + (jz - 1.5_wp)*dz
            zup = zdn + dz
            czdn = vdco*exp(0.2_wp*zdn)
            czup = vdco*exp(0.2_wp*zup)
            diag = -(czdn + czup + 2.0_wp*hdco)
            iblok0 = (jz - 1)*mx
            do jx = 1, mx
                iblok = iblok0 + jx
                c1 = y(1, iblok)
                c2 = y(2, iblok)
                bd(1, 1, iblok) = (-q1*c3 - q2*c2) + diag
                bd(1, 2, iblok) = -q2*c1 + q4
                bd(2, 1, iblok) = q1*c3 - q2*c2
                bd(2, 2, iblok) = (-q2*c1 - q4) + diag
            end do
        end do
        call dcopy(lenbd, bd, 1, bd(1, 1, mm + 1), 1)
    end if
    ! Scale by -hl0, add the identity matrix and LU-decompose the blocks.
    temp = -hl0
    call dscal(lenbd, temp, bd, 1)
    do iblok = 1, mm
        bd(1, 1, iblok) = bd(1, 1, iblok) + 1.0_wp
        bd(2, 2, iblok) = bd(2, 2, iblok) + 1.0_wp
        call dgefa(bd(1, 1, iblok), 2, 2, ipbd(1, iblok), ier)
        if (ier /= 0) return
    end do
end subroutine jacbd_blocks

subroutine solbd(me, t, y, f0, wk, hl0, bd, ipbd, v, lr, ier)
    !! solve the block-diagonal system P x = v, with the LU factors in bd
    !! and the pivots in ipbd; x is returned in v
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in)             :: t, y(:), f0(:)
    real(wp), intent(inout)          :: wk(:)
    real(wp), intent(in)             :: hl0
    real(wp), intent(inout)          :: bd(:)
    integer, intent(inout)           :: ipbd(:)
    real(wp), intent(inout)          :: v(:)
    integer, intent(in)              :: lr
    integer, intent(out)             :: ier
    ier = 0
    call solbd_blocks(bd, ipbd, v)
end subroutine solbd

subroutine solbd_blocks(bd, ipbd, v)
    real(wp), intent(inout) :: bd(2, 2, 2*mm), v(2, mm)
    integer, intent(inout)  :: ipbd(2, mm)
    integer                 :: i
    do i = 1, mm
        call dgesl(bd(1, 1, i), 2, 2, ipbd(1, i), v(1, i), 0)
    end do
end subroutine solbd_blocks

subroutine c2sum(y, c2tot)
    !! the sum of the c2 values
    real(wp), intent(in)  :: y(2, mx, mz)
    real(wp), intent(out) :: c2tot
    integer               :: jx, jz
    real(wp)              :: sum
    sum = 0.0_wp
    do jz = 1, mz
        do jx = 1, mx
            sum = sum + y(2, jx, jz)
        end do
    end do
    c2tot = sum
end subroutine c2sum

end program lsodkr
