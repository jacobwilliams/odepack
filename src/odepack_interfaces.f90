!> Interfaces of the internal procedure arguments (PJAC, SLVS) of the step
!! routines; also re-exports those of the user routines (odepack_callbacks).
!!
!! The drivers (the original calling sequences) still declare the user
!! routines `external`, so these interfaces are not imposed on user code:
!! they are used inside the library, where the routines are called.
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
    subroutine pjac_explicit(me, neq, y, yh, nyh, ewt, ftem, savf, wm, iwm, f, jac)
        import :: wp, odepack_class
        implicit none
        class(odepack_class), intent(inout) :: me
        integer :: neq(*)
        real(wp), intent(inout) :: y(*)
        integer, intent(in) :: nyh
        real(wp), intent(in) :: yh(nyh,*)
        real(wp), intent(in) :: ewt(*)
        real(wp), intent(inout) :: ftem(*)
        real(wp), intent(in) :: savf(*)
        real(wp), intent(inout) :: wm(*)
        integer :: iwm(*)
        external :: f, jac
    end subroutine pjac_explicit

    !> PJAC of DSTODI: DPREPJI, DPJIBT, DPRJIS
    subroutine pjac_implicit(me, neq, y, yh, nyh, ewt, rtem, savr, s, wm, iwm, res, jac, adda)
        import :: wp, odepack_class
        implicit none
        class(odepack_class), intent(inout) :: me
        integer :: neq(*)
        real(wp), intent(inout) :: y(*)
        integer, intent(in) :: nyh
        real(wp), intent(in) :: yh(nyh,*)
        real(wp), intent(in) :: ewt(*)
        real(wp), intent(inout) :: rtem(*)
        real(wp) :: savr(*)
        real(wp) :: s(*)
        real(wp), intent(inout) :: wm(*)
        integer :: iwm(*)
        external :: res, jac, adda
    end subroutine pjac_implicit

    !> SLVS of the step routines: DSOLSY, DSOLSS, DSLSBT
    subroutine slvs_any(me, wm, iwm, x, tem)
        import :: wp, odepack_class
        implicit none
        class(odepack_class), intent(inout) :: me
        real(wp), intent(inout) :: wm(*)
        integer, intent(inout) :: iwm(*)
        real(wp), intent(inout) :: x(*)
        real(wp), intent(in) :: tem(*)
    end subroutine slvs_any

end interface


end module odepack_interfaces
