!> Interfaces of the user-supplied routines of the original calling sequences
!! (F, JAC, RES, ADDA, G, PSOL).
!!
!! The drivers declare their procedure arguments with these interfaces, and
!! the library calls the routines through procedure pointers of the same
!! interfaces (the type-bound procedures of odepack_class).
module odepack_callbacks
use odepack_kinds, only: wp
implicit none
private

public :: ode_f, ode_jac, lsodes_jac
public :: ode_res, lsodi_adda, lsodi_jac, lsoibt_adda, lsoibt_jac, lsodis_adda, lsodis_jac
public :: ode_g, lsodpk_jac, lsodkr_jac, krylov_psol

abstract interface

    !> F: dy/dt = f(t,y) (DLSODE, DLSODA, DLSODAR, DLSODES, DLSODPK, DLSODKR)
    subroutine ode_f(neq, t, y, ydot)
        import :: wp
        implicit none
        integer :: neq(*)
        real(wp) :: t, y(*), ydot(*)
    end subroutine ode_f

    !> JAC: full or banded df/dy (DLSODE, DLSODA, DLSODAR)
    subroutine ode_jac(neq, t, y, ml, mu, pd, nrowpd)
        import :: wp
        implicit none
        integer :: neq(*), ml, mu, nrowpd
        real(wp) :: t, y(*), pd(nrowpd,*)
    end subroutine ode_jac

    !> JAC: column j of df/dy (DLSODES)
    subroutine lsodes_jac(neq, t, y, j, ian, jan, pdj)
        import :: wp
        implicit none
        integer :: neq(*), j, ian(*), jan(*)
        real(wp) :: t, y(*), pdj(*)
    end subroutine lsodes_jac

    !> RES: r = g(t,y) - A(t,y)*s (DLSODI, DLSOIBT, DLSODIS)
    subroutine ode_res(neq, t, y, s, r, ires)
        import :: wp
        implicit none
        integer :: neq(*), ires
        real(wp) :: t, y(*), s(*), r(*)
    end subroutine ode_res

    !> ADDA: add A to the full or banded matrix P (DLSODI)
    subroutine lsodi_adda(neq, t, y, ml, mu, p, nrowp)
        import :: wp
        implicit none
        integer :: neq(*), ml, mu, nrowp
        real(wp) :: t, y(*), p(nrowp,*)
    end subroutine lsodi_adda

    !> JAC: full or banded dr/dy (DLSODI)
    subroutine lsodi_jac(neq, t, y, s, ml, mu, p, nrowp)
        import :: wp
        implicit none
        integer :: neq(*), ml, mu, nrowp
        real(wp) :: t, y(*), s(*), p(nrowp,*)
    end subroutine lsodi_jac

    !> ADDA: add A to the block tridiagonal matrix P (DLSOIBT)
    subroutine lsoibt_adda(neq, t, y, mb, nb, pa, pb, pc)
        import :: wp
        implicit none
        integer :: neq(*), mb, nb
        real(wp) :: t, y(*), pa(mb,mb,nb), pb(mb,mb,nb), pc(mb,mb,nb)
    end subroutine lsoibt_adda

    !> JAC: block tridiagonal dr/dy (DLSOIBT)
    subroutine lsoibt_jac(neq, t, y, s, mb, nb, pa, pb, pc)
        import :: wp
        implicit none
        integer :: neq(*), mb, nb
        real(wp) :: t, y(*), s(*), pa(mb,mb,nb), pb(mb,mb,nb), pc(mb,mb,nb)
    end subroutine lsoibt_jac

    !> ADDA: add column j of A (DLSODIS)
    subroutine lsodis_adda(neq, t, y, j, ia, ja, p)
        import :: wp
        implicit none
        integer :: neq(*), j, ia(*), ja(*)
        real(wp) :: t, y(*), p(*)
    end subroutine lsodis_adda

    !> JAC: column j of dr/dy (DLSODIS)
    subroutine lsodis_jac(neq, t, y, s, j, ia, ja, pdj)
        import :: wp
        implicit none
        integer :: neq(*), j, ia(*), ja(*)
        real(wp) :: t, y(*), s(*), pdj(*)
    end subroutine lsodis_jac

    !> G: root functions (DLSODAR, DLSODKR)
    subroutine ode_g(neq, t, y, ng, gout)
        import :: wp
        implicit none
        integer :: neq(*), ng
        real(wp) :: t, y(*), gout(*)
    end subroutine ode_g

    !> JAC: preconditioner setup (DLSODPK)
    subroutine lsodpk_jac(f, neq, t, y, ysv, rewt, fty, v, hl0, wpre, iwp, ier)
        import :: wp, ode_f
        implicit none
        procedure(ode_f) :: f
        integer :: neq(*), iwp(*), ier
        real(wp) :: t, y(*), ysv(*), rewt(*), fty(*), v(*), hl0, wpre(*)
    end subroutine lsodpk_jac

    !> JAC: preconditioner setup, with the JOK flag (DLSODKR)
    subroutine lsodkr_jac(f, neq, t, y, ysv, rewt, fty, v, hl0, jok, wpre, iwp, ier)
        import :: wp, ode_f
        implicit none
        procedure(ode_f) :: f
        integer :: neq(*), jok, iwp(*), ier
        real(wp) :: t, y(*), ysv(*), rewt(*), fty(*), v(*), hl0, wpre(*)
    end subroutine lsodkr_jac

    !> PSOL: preconditioner solve (DLSODPK, DLSODKR)
    subroutine krylov_psol(neq, t, y, fty, wk, hl0, wpre, iwp, b, lr, ier)
        import :: wp
        implicit none
        integer :: neq(*), iwp(*), lr, ier
        real(wp) :: t, y(*), fty(*), wk(*), hl0, wpre(*), b(*)
    end subroutine krylov_psol

end interface

end module odepack_callbacks
