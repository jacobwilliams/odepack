!> Interfaces of the internal procedure arguments (PJAC, SLVS) of the step
!! routines; also re-exports those of the user routines (odepack_callbacks).
!!
!! The drivers (the original calling sequences) declare their procedure
!! arguments with the interfaces of the user routines, and the step
!! routines theirs (PJAC, SLVS) with the interfaces here.
module odepack_interfaces
use odepack_kinds, only: wp
use odepack_state, only: odepack_class
use odepack_callbacks
implicit none
private

public :: ode_f, ode_jac, lsodes_jac
public :: ode_res, lsodi_adda, lsodi_jac, lsoibt_adda, lsoibt_jac, lsodis_adda, lsodis_jac
public :: ode_g
public :: lsodpk_jac, lsodkr_jac, krylov_psol
public :: pjac_explicit, pjac_implicit, slvs_any

abstract interface

    !> PJAC of DSTODE and DSTODA: DPREPJ, DPRJS, DPRJA
    subroutine pjac_explicit(me, neq, y, yh, nyh, ewt, ftem, savf, wm, iwm)
        import :: wp, odepack_class
        implicit none
        class(odepack_class), intent(inout) :: me  !! the solver state
        integer :: neq(*)                          !! the problem size array, passed on to the user routines
        real(wp), intent(inout) :: y(*)            !! work space (the predicted y on entry;
                                                   !! the perturbed y for the difference quotients)
        integer, intent(in) :: nyh                 !! the leading dimension of YH
        real(wp), intent(in) :: yh(nyh,*)          !! the Nordsieck history array
        real(wp), intent(in) :: ewt(*)             !! the error weights
        real(wp), intent(inout) :: ftem(*)         !! work space, for f
        real(wp), intent(in) :: savf(*)            !! f at the predicted y
        real(wp), intent(inout) :: wm(*)           !! real work space for the matrix and its factors
        integer :: iwm(*)                          !! integer work space for the linear system
    end subroutine pjac_explicit

    !> PJAC of DSTODI: DPREPJI, DPJIBT, DPRJIS
    subroutine pjac_implicit(me, neq, y, yh, nyh, ewt, rtem, savr, s, wm, iwm)
        import :: wp, odepack_class
        implicit none
        class(odepack_class), intent(inout) :: me  !! the solver state
        integer :: neq(*)                          !! the problem size array, passed on to the user routines
        real(wp), intent(inout) :: y(*)            !! work space (the predicted y on entry;
                                                   !! the perturbed y for the difference quotients)
        integer, intent(in) :: nyh                 !! the leading dimension of YH
        real(wp), intent(in) :: yh(nyh,*)          !! the Nordsieck history array
        real(wp), intent(in) :: ewt(*)             !! the error weights
        real(wp), intent(inout) :: rtem(*)         !! work space, for the residual
        real(wp) :: savr(*)                        !! the residual at the predicted y and s
        real(wp) :: s(*)                           !! the predicted dy/dt
        real(wp), intent(inout) :: wm(*)           !! real work space for the matrix and its factors
        integer :: iwm(*)                          !! integer work space for the linear system
    end subroutine pjac_implicit

    !> SLVS of the step routines: DSOLSY, DSOLSS, DSLSBT
    subroutine slvs_any(me, wm, iwm, x, tem)
        import :: wp, odepack_class
        implicit none
        class(odepack_class), intent(inout) :: me  !! the solver state
        real(wp), intent(inout) :: wm(*)           !! real work space, with the factored matrix
        integer, intent(inout) :: iwm(*)           !! integer work space for the linear system
        real(wp), intent(inout) :: x(*)            !! on input, the right-hand side; on output,
                                                   !! the solution
        real(wp), intent(in) :: tem(*)             !! work space (used by DSOLSS only)
    end subroutine slvs_any

end interface


end module odepack_interfaces
