!> Code that the drivers (DLSODE, DLSODA/DLSODAR, DLSODES/DLSODIS,
!! DLSODI/DLSOIBT, DLSODPK/DLSODKR) share: the stop tests before and after
!! a step, the RTOL/ATOL check, the first-call setup, the initial step
!! size, the error weights, and parts of the returns.
!!
!! These routines print no messages: a driver's messages differ a little
!! from those of the others, so the routines return what happened (for an
!! error, its number in the messages, such as `STOP_TCRIT_BEHIND_TCUR`
!! = 24) and the driver prints its own message.
module odepack_driver_common
use odepack_kinds, only: wp
use odepack_state, only: odepack_class
use odepack_norms, only: dewset, dmnorm, dvnorm
use odepack_core, only: dintdy
implicit none
private

public :: stop_before_step
public :: stop_after_step
public :: initial_step_size
public :: invert_ewt
public :: update_ewt
public :: largest_error_component
public :: load_y_from_yh
public :: zero_yh_beyond_order
public :: common_outputs
public :: check_tolerances
public :: start_counters
public :: start_with_h0

! what the stop tests tell the driver to do
integer, parameter, public :: STOP_CONTINUE = 0           !! go on: take a step
integer, parameter, public :: STOP_AT_TN = 1              !! return y(TN) (T = TCRIT if TCRIT was hit)
integer, parameter, public :: STOP_AT_TOUT = 2            !! return y(TOUT), interpolated: Y and T are set
integer, parameter, public :: STOP_TOUT_BEHIND_TCUR = 23  !! error: ITASK = 3 and TOUT is behind TCUR - HU
integer, parameter, public :: STOP_TCRIT_BEHIND_TCUR = 24 !! error: ITASK = 4 or 5 and TCRIT is behind TCUR
integer, parameter, public :: STOP_TCRIT_BEHIND_TOUT = 25 !! error: ITASK = 4 or 5 and TCRIT is behind TOUT
integer, parameter, public :: STOP_DINTDY_FAILED = 27     !! error: DINTDY failed

contains

!*****************************************************************************
!> Block D of the drivers: for a continuation call (ISTATE = 2 or 3), check
!! the stop conditions before taking a step.  With ITASK = 4 or 5, if TCRIT
!! is not hit, H is cut so that the next step does not pass TCRIT (then
!! `h_cut` is .true., and the driver sets JSTART as it does).
integer function stop_before_step(me, Itask, Tout, Rwork, Y, T, tcrit, ihit, tp, h_cut, at_tn_if_itask5) &
    result(action)
    class(odepack_class), intent(inout) :: me              !! the solver state
    integer, intent(in)                 :: Itask           !! the task (1 to 5)
    real(wp), intent(in)                :: Tout            !! the next output point
    real(wp), intent(in)                :: Rwork(*)        !! the real work array (TCRIT in RWORK(1), YH at LYH)
    real(wp), intent(inout)             :: Y(*)            !! on output, y(TOUT) if it was interpolated
    real(wp), intent(inout)             :: T               !! on output, TOUT if y(TOUT) was interpolated
    real(wp), intent(inout)             :: tcrit           !! the critical point, from RWORK(1) with ITASK = 4 or 5
    logical, intent(inout)              :: ihit            !! whether TCRIT was hit (ITASK = 4 or 5)
    real(wp), intent(out)               :: tp              !! TCUR - HU (scaled), for the message of `STOP_TOUT_BEHIND_TCUR`
    logical, intent(out)                :: h_cut           !! H was cut so as not to pass TCRIT
    logical, intent(in)                 :: at_tn_if_itask5 !! with ITASK = 5, return y(TN) unless TCRIT is behind TCUR
                                                           !! (DLSODAR and DLSODKR: y(TN) was not returned because of a root)
    integer  :: iflag
    real(wp) :: hmx, tnext

    action = STOP_CONTINUE
    h_cut = .false.
    tp = 0.0_wp
    select case (Itask)
    case (2)
        return
    case (3)
        tp = me%dls1%tn - me%dls1%hu*(1.0_wp+100.0_wp*me%dls1%uround)
        if ( (tp-Tout)*me%dls1%h>0.0_wp ) then
            action = STOP_TOUT_BEHIND_TCUR
        elseif ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
            action = STOP_AT_TN
        end if
        return
    case (4)
        tcrit = Rwork(1)
        if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
            action = STOP_TCRIT_BEHIND_TCUR
            return
        end if
        if ( (tcrit-Tout)*me%dls1%h<0.0_wp ) then
            action = STOP_TCRIT_BEHIND_TOUT
            return
        end if
        if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) then
            action = interpolate()
            return
        end if
    case (5)
        tcrit = Rwork(1)
        if ( (me%dls1%tn-tcrit)*me%dls1%h>0.0_wp ) then
            action = STOP_TCRIT_BEHIND_TCUR
            return
        end if
    case default
        if ( (me%dls1%tn-Tout)*me%dls1%h>=0.0_wp ) action = interpolate()
        return
    end select
    ! ITASK = 4 or 5
    hmx = abs(me%dls1%tn) + abs(me%dls1%h)
    ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
    if ( Itask==5 .and. at_tn_if_itask5 ) then
        action = STOP_AT_TN
        return
    end if
    if ( ihit ) then
        action = STOP_AT_TN
        return
    end if
    tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
    if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
        me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
        h_cut = .true.
    end if

contains

    integer function interpolate() result(act)
        !! y(TOUT) by interpolation, and T = TOUT
        call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
        if ( iflag/=0 ) then
            act = STOP_DINTDY_FAILED
        else
            T = Tout
            act = STOP_AT_TOUT
        end if
    end function interpolate

end function stop_before_step

!*****************************************************************************
!> Block F of the drivers: after a successful step, test for the stop
!! conditions.  `STOP_CONTINUE` means another step is to be taken; with
!! ITASK = 4, H may have been cut so as not to pass TCRIT (and then
!! JSTART = -2, unless it is negative).
integer function stop_after_step(me, Itask, Tout, Rwork, Y, T, tcrit, ihit) result(action)
    class(odepack_class), intent(inout) :: me       !! the solver state
    integer, intent(in)                 :: Itask    !! the task (1 to 5)
    real(wp), intent(in)                :: Tout     !! the next output point
    real(wp), intent(in)                :: Rwork(*) !! the real work array (YH at LYH)
    real(wp), intent(inout)             :: Y(*)     !! on output, y(TOUT) if it was interpolated
    real(wp), intent(inout)             :: T        !! on output, TOUT if y(TOUT) was interpolated
    real(wp), intent(in)                :: tcrit    !! the critical point (ITASK = 4 or 5)
    logical, intent(inout)              :: ihit     !! whether TCRIT was hit (ITASK = 4 or 5)
    integer                             :: iflag
    real(wp)                            :: hmx, tnext

    select case (Itask)
    case (2)
        action = STOP_AT_TN
    case (3)
        ! jump to exit if TOUT was reached
        if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) then
            action = STOP_CONTINUE
        else
            action = STOP_AT_TN
        end if
    case (4)
        ! see if TOUT or TCRIT was reached; adjust H if necessary
        if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) then
            hmx = abs(me%dls1%tn) + abs(me%dls1%h)
            ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
            if ( ihit ) then
                action = STOP_AT_TN
            else
                tnext = me%dls1%tn + me%dls1%h*(1.0_wp+4.0_wp*me%dls1%uround)
                if ( (tnext-tcrit)*me%dls1%h>0.0_wp ) then
                    me%dls1%h = (tcrit-me%dls1%tn)*(1.0_wp-4.0_wp*me%dls1%uround)
                    if ( me%dls1%jstart>=0 ) me%dls1%jstart = -2
                end if
                action = STOP_CONTINUE
            end if
        else
            call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
            T = Tout
            action = STOP_AT_TOUT
        end if
    case (5)
        ! see if TCRIT was reached
        hmx = abs(me%dls1%tn) + abs(me%dls1%h)
        ihit = abs(me%dls1%tn-tcrit)<=100.0_wp*me%dls1%uround*hmx
        action = STOP_AT_TN
    case default
        ! ITASK = 1: if TOUT has been reached, interpolate
        if ( (me%dls1%tn-Tout)*me%dls1%h<0.0_wp ) then
            action = STOP_CONTINUE
        else
            call dintdy(me,Tout,0,Rwork(me%dls1%lyh),me%dls1%nyh,Y,iflag)
            T = Tout
            action = STOP_AT_TOUT
        end if
    end select
end function stop_after_step

!*****************************************************************************
!> The step size H0 to be attempted on the first step, unless the user has
!! supplied a value for this.  First check that TOUT - T differs
!! significantly from zero (if not, return .false.).  A scalar tolerance
!! quantity TOL is computed, as MAX(RTOL(I)) if this is positive, or
!! MAX(ATOL(I)/ABS(Y(I))) otherwise, adjusted so as to be between
!! 100*UROUND and 1.0E-3.  Then the computed value H0 is given by
!!
!!$$ H0^{-2} = \frac{1}{\mathrm{TOL}\, w_0^2} + \mathrm{TOL}\, \| f \|^2 $$
!!
!! where \( w_0 = \max(|T|, |TOUT|) \), f is the initial value of f, and the
!! norm is the weighted RMS norm (the max-norm in DLSODA), with the weights
!! EWT.  The sign of H0 is inferred from the initial values of TOUT and T.
logical function initial_step_size(me, Itol, Rtol, Atol, Y, T, Tout, f0, ewt, max_norm, h0) result(ok)
    class(odepack_class), intent(in) :: me       !! the solver state
    integer, intent(in)              :: Itol     !! whether RTOL and ATOL are scalars or arrays (1 to 4)
    real(wp), intent(in)             :: Rtol(*)  !! the relative tolerance (scalar or array)
    real(wp), intent(in)             :: Atol(*)  !! the absolute tolerance (scalar or array)
    real(wp), intent(in)             :: Y(*)     !! the initial values of y
    real(wp), intent(in)             :: T        !! the initial value of t
    real(wp), intent(in)             :: Tout     !! the first output point
    real(wp), intent(in)             :: f0(*)    !! the initial value of f (or of dy/dt)
    real(wp), intent(in)             :: ewt(*)   !! the inverted error weights
    logical, intent(in)              :: max_norm !! use the max-norm (DLSODA), not the RMS norm
    real(wp), intent(out)            :: h0       !! the initial step size (not yet bounded by HMAX)
    integer                          :: i
    real(wp)                         :: atoli, ayi, sum, tdist, tol, w0

    h0 = 0.0_wp
    tdist = abs(Tout-T)
    w0 = max(abs(T),abs(Tout))
    ok = tdist>=2.0_wp*me%dls1%uround*w0
    if ( .not.ok ) return
    tol = Rtol(1)
    if ( Itol>2 ) then
        do i = 1, me%dls1%n
            tol = max(tol,Rtol(i))
        end do
    end if
    if ( tol<=0.0_wp ) then
        atoli = Atol(1)
        do i = 1, me%dls1%n
            if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
            ayi = abs(Y(i))
            if ( ayi/=0.0_wp ) tol = max(tol,atoli/ayi)
        end do
    end if
    tol = max(tol,100.0_wp*me%dls1%uround)
    tol = min(tol,0.001_wp)
    if ( max_norm ) then
        sum = dmnorm(me%dls1%n,f0,ewt)
    else
        sum = dvnorm(me%dls1%n,f0,ewt)
    end if
    sum = 1.0_wp/(tol*w0*w0) + tol*sum**2
    h0 = 1.0_wp/sqrt(sum)
    h0 = min(h0,tdist)
    h0 = sign(h0,Tout-T)
end function initial_step_size

!*****************************************************************************
!> Invert the error weights EWT in place.  Returns 0, or the index of the
!! first weight that is .le. 0 (the weights before it are inverted, the
!! others not).
integer function invert_ewt(n, ewt) result(ibad)
    integer, intent(in)     :: n      !! the number of equations
    real(wp), intent(inout) :: ewt(n) !! the error weights; on output, their reciprocals
    integer                 :: i
    ibad = 0
    do i = 1, n
        if ( ewt(i)<=0.0_wp ) then
            ibad = i
            return
        end if
        ewt(i) = 1.0_wp/ewt(i)
    end do
end function invert_ewt

!*****************************************************************************
!> Set the error weights EWT from y(TN) (in YH) and invert them (before a
!! step, not at the start of the problem).  Returns 0, or the index of the
!! first weight that is .le. 0.
integer function update_ewt(me, Itol, Rtol, Atol, Rwork) result(ibad)
    class(odepack_class), intent(in) :: me       !! the solver state
    integer, intent(in)              :: Itol     !! whether RTOL and ATOL are scalars or arrays (1 to 4)
    real(wp), intent(in)             :: Rtol(*)  !! the relative tolerance (scalar or array)
    real(wp), intent(in)             :: Atol(*)  !! the absolute tolerance (scalar or array)
    real(wp), intent(inout)          :: Rwork(*) !! the real work array (YH at LYH, EWT at LEWT)
    call dewset(me%dls1%n,Itol,Rtol,Atol,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
    ibad = invert_ewt(me%dls1%n,Rwork(me%dls1%lewt))
end function update_ewt

!*****************************************************************************
!> The index of the component with the largest weighted local error,
!! |ACOR(i)*EWT(i)| (the first one, if there are several).
integer function largest_error_component(me, Rwork) result(imxer)
    class(odepack_class), intent(in) :: me       !! the solver state
    real(wp), intent(in)             :: Rwork(*) !! the real work array (ACOR at LACOR, EWT at LEWT)
    integer                          :: i
    real(wp)                         :: big, size
    big = 0.0_wp
    imxer = 1
    do i = 1, me%dls1%n
        size = abs(Rwork(i+me%dls1%lacor-1)*Rwork(i+me%dls1%lewt-1))
        if ( big<size ) then
            big = size
            imxer = i
        end if
    end do
end function largest_error_component

!*****************************************************************************
!> Load y(TN) from the first column of YH into Y.
subroutine load_y_from_yh(me, Rwork, Y)
    class(odepack_class), intent(in) :: me       !! the solver state
    real(wp), intent(in)             :: Rwork(*) !! the real work array (YH at LYH)
    real(wp), intent(inout)          :: Y(*)     !! on output, y(TN)
    integer                          :: i
    do i = 1, me%dls1%n
        Y(i) = Rwork(i+me%dls1%lyh-1)
    end do
end subroutine load_y_from_yh

!*****************************************************************************
!> With ISTATE = 3: if NEQ was reduced, zero the part of YH beyond the
!! current order (columns L+1 to MAXORD+1), to avoid undefined references.
subroutine zero_yh_beyond_order(me, Rwork)
    class(odepack_class), intent(in) :: me       !! the solver state
    real(wp), intent(inout)          :: Rwork(*) !! the real work array (YH at LYH)
    integer                          :: i, i1, i2
    if ( me%dls1%n/=me%dls1%nyh ) then
        i1 = me%dls1%lyh + me%dls1%l*me%dls1%nyh
        i2 = me%dls1%lyh + (me%dls1%maxord+1)*me%dls1%nyh - 1
        if ( i1<=i2 ) then
            do i = i1, i2
                Rwork(i) = 0.0_wp
            end do
        end if
    end if
end subroutine zero_yh_beyond_order

!*****************************************************************************
!> The optional outputs that all the drivers return: HU, HCUR, TCUR in
!! RWORK(11:13), and NST, NFE, NJE, NQU, NQCUR in IWORK(11:15).
subroutine common_outputs(me, Rwork, Iwork)
    class(odepack_class), intent(in) :: me       !! the solver state
    real(wp), intent(inout)          :: Rwork(*) !! the real work array
    integer, intent(inout)           :: Iwork(*) !! the integer work array
    Rwork(11) = me%dls1%hu
    Rwork(12) = me%dls1%h
    Rwork(13) = me%dls1%tn
    Iwork(11) = me%dls1%nst
    Iwork(12) = me%dls1%nfe
    Iwork(13) = me%dls1%nje
    Iwork(14) = me%dls1%nqu
    Iwork(15) = me%dls1%nq
end subroutine common_outputs

!*****************************************************************************
!> Check RTOL and ATOL for legality: no component may be negative.
!! Returns 0 if they are legal, 19 if RTOL(IBAD) < 0, or 20 if
!! ATOL(IBAD) < 0 (the error numbers of the drivers' messages).
integer function check_tolerances(n, Itol, Rtol, Atol, ibad, tolbad) result(ierr)
    integer, intent(in)   :: n       !! the number of equations
    integer, intent(in)   :: Itol    !! whether RTOL and ATOL are scalars or arrays (1 to 4)
    real(wp), intent(in)  :: Rtol(*) !! the relative tolerance (scalar or array)
    real(wp), intent(in)  :: Atol(*) !! the absolute tolerance (scalar or array)
    integer, intent(out)  :: ibad    !! the index of the negative component (N+1 if none)
    real(wp), intent(out) :: tolbad  !! the negative value (if any)
    real(wp)              :: atoli, rtoli
    ierr = 0
    tolbad = 0.0_wp
    rtoli = Rtol(1)
    atoli = Atol(1)
    do ibad = 1, n
        if ( Itol>=3 ) rtoli = Rtol(ibad)
        if ( Itol==2 .or. Itol==4 ) atoli = Atol(ibad)
        if ( rtoli<0.0_wp ) then
            ierr = 19
            tolbad = rtoli
            return
        elseif ( atoli<0.0_wp ) then
            ierr = 20
            tolbad = atoli
            return
        end if
    end do
end function check_tolerances

!*****************************************************************************
!> On the first call: start the step counters and the corrector
!! parameters that all the drivers set the same way (JSTART = 0).
subroutine start_counters(me)
    class(odepack_class), intent(inout) :: me  !! the solver state
    me%dls1%jstart = 0
    me%dls1%nhnil = 0
    me%dls1%nst = 0
    me%dls1%nje = 0
    me%dls1%nslast = 0
    me%dls1%hu = 0.0_wp
    me%dls1%nqu = 0
    me%dls1%ccmax = 0.3_wp
    me%dls1%maxcor = 3
    me%dls1%msbp = 20
    me%dls1%mxncf = 10
end subroutine start_counters

!*****************************************************************************
!> On the first call: bound H0 by HMAX, load H with H0, and scale
!! YH(*,2) by H0.
subroutine start_with_h0(me, h0, yh2)
    class(odepack_class), intent(inout) :: me     !! the solver state
    real(wp), intent(inout)             :: h0     !! the initial step size; on output, bounded by HMAX
    real(wp), intent(inout)             :: yh2(*) !! the second column of YH (the first derivative)
    integer                             :: i
    real(wp)                            :: rh
    rh = abs(h0)*me%dls1%hmxi
    if ( rh>1.0_wp ) h0 = h0/rh
    me%dls1%h = h0
    do i = 1, me%dls1%n
        yh2(i) = h0*yh2(i)
    end do
end subroutine start_with_h0

end module odepack_driver_common
