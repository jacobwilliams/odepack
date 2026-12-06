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
        integer :: neq(*)       !! the number of equations (NEQ(1)), or the array given to the driver
        real(wp) :: t           !! the independent variable
        real(wp) :: y(*)        !! the dependent variables (length NEQ)
        real(wp) :: ydot(*)     !! the derivatives f(t,y) (length NEQ)
    end subroutine ode_f

    !> JAC: full or banded df/dy (DLSODE, DLSODA, DLSODAR)
    subroutine ode_jac(neq, t, y, ml, mu, pd, nrowpd)
        import :: wp
        implicit none
        integer :: neq(*)           !! the number of equations (NEQ(1)), or the array given to the driver
        real(wp) :: t               !! the independent variable
        real(wp) :: y(*)            !! the dependent variables (length NEQ)
        integer :: ml               !! the lower half-bandwidth (banded Jacobian)
        integer :: mu               !! the upper half-bandwidth (banded Jacobian)
        real(wp) :: pd(nrowpd,*)    !! df/dy: pd(i,j) = df(i)/dy(j) (full), or pd(i-j+mu+1,j)
                                    !! (banded); zero on entry
        integer :: nrowpd           !! the leading dimension of PD
    end subroutine ode_jac

    !> JAC: column j of df/dy (DLSODES)
    subroutine lsodes_jac(neq, t, y, j, ian, jan, pdj)
        import :: wp
        implicit none
        integer :: neq(*)       !! the number of equations (NEQ(1)), or the array given to the driver
        real(wp) :: t           !! the independent variable
        real(wp) :: y(*)        !! the dependent variables (length NEQ)
        integer :: j            !! the column of df/dy wanted
        integer :: ian(*)       !! the structure descriptor (column starts in JAN)
        integer :: jan(*)       !! the structure descriptor (row indices)
        real(wp) :: pdj(*)      !! column J of df/dy: pdj(i) = df(i)/dy(j) (zero on entry)
    end subroutine lsodes_jac

    !> RES: r = g(t,y) - A(t,y)*s (DLSODI, DLSOIBT, DLSODIS)
    subroutine ode_res(neq, t, y, s, r, ires)
        import :: wp
        implicit none
        integer :: neq(*)       !! the number of equations (NEQ(1)), or the array given to the driver
        real(wp) :: t           !! the independent variable
        real(wp) :: y(*)        !! the dependent variables (length NEQ)
        real(wp) :: s(*)        !! an approximation to dy/dt (length NEQ)
        real(wp) :: r(*)        !! the residual g(t,y) - A(t,y)*s (length NEQ)
        integer :: ires         !! on input, 1 (the full residual is needed) or -1 (only for
                                !! dr/dy: terms that do not depend on y may be left out); on
                                !! output, unchanged, or 2 (return to the caller at once), or 3 (an
                                !! error condition, such as an illegal y)
    end subroutine ode_res

    !> ADDA: add A to the full or banded matrix P (DLSODI)
    subroutine lsodi_adda(neq, t, y, ml, mu, p, nrowp)
        import :: wp
        implicit none
        integer :: neq(*)       !! the number of equations (NEQ(1)), or the array given to the driver
        real(wp) :: t           !! the independent variable
        real(wp) :: y(*)        !! the dependent variables (length NEQ)
        integer :: ml           !! the lower half-bandwidth (banded matrices)
        integer :: mu           !! the upper half-bandwidth (banded matrices)
        real(wp) :: p(nrowp,*)  !! the matrix to which A(t,y) is added: p(i,j) + a(i,j) (full), or
                                !! p(i-j+mu+1,j) + a(i,j) (banded)
        integer :: nrowp        !! the leading dimension of P
    end subroutine lsodi_adda

    !> JAC: full or banded dr/dy (DLSODI)
    subroutine lsodi_jac(neq, t, y, s, ml, mu, p, nrowp)
        import :: wp
        implicit none
        integer :: neq(*)       !! the number of equations (NEQ(1)), or the array given to the driver
        real(wp) :: t           !! the independent variable
        real(wp) :: y(*)        !! the dependent variables (length NEQ)
        real(wp) :: s(*)        !! an approximation to dy/dt (length NEQ)
        integer :: ml           !! the lower half-bandwidth (banded matrices)
        integer :: mu           !! the upper half-bandwidth (banded matrices)
        real(wp) :: p(nrowp,*)  !! dr/dy, full, or banded as in ADDA (zero on entry)
        integer :: nrowp        !! the leading dimension of P
    end subroutine lsodi_jac

    !> ADDA: add A to the block tridiagonal matrix P (DLSOIBT)
    subroutine lsoibt_adda(neq, t, y, mb, nb, pa, pb, pc)
        import :: wp
        implicit none
        integer :: neq(*)           !! the number of equations (NEQ(1)), or the array given to the driver
        real(wp) :: t               !! the independent variable
        real(wp) :: y(*)            !! the dependent variables (length NEQ)
        integer :: mb               !! the order of the blocks
        integer :: nb               !! the number of blocks in the main diagonal
        real(wp) :: pa(mb,mb,nb)    !! the diagonal blocks, to which those of A are added
        real(wp) :: pb(mb,mb,nb)    !! the superdiagonal blocks, to which those of A are added
        real(wp) :: pc(mb,mb,nb)    !! the subdiagonal blocks, to which those of A are added
    end subroutine lsoibt_adda

    !> JAC: block tridiagonal dr/dy (DLSOIBT)
    subroutine lsoibt_jac(neq, t, y, s, mb, nb, pa, pb, pc)
        import :: wp
        implicit none
        integer :: neq(*)           !! the number of equations (NEQ(1)), or the array given to the driver
        real(wp) :: t               !! the independent variable
        real(wp) :: y(*)            !! the dependent variables (length NEQ)
        real(wp) :: s(*)            !! an approximation to dy/dt (length NEQ)
        integer :: mb               !! the order of the blocks
        integer :: nb               !! the number of blocks in the main diagonal
        real(wp) :: pa(mb,mb,nb)    !! the diagonal blocks of dr/dy (zero on entry)
        real(wp) :: pb(mb,mb,nb)    !! the superdiagonal blocks of dr/dy (zero on entry)
        real(wp) :: pc(mb,mb,nb)    !! the subdiagonal blocks of dr/dy (zero on entry)
    end subroutine lsoibt_jac

    !> ADDA: add column j of A (DLSODIS)
    subroutine lsodis_adda(neq, t, y, j, ia, ja, p)
        import :: wp
        implicit none
        integer :: neq(*)       !! the number of equations (NEQ(1)), or the array given to the driver
        real(wp) :: t           !! the independent variable
        real(wp) :: y(*)        !! the dependent variables (length NEQ)
        integer :: j            !! the column of A to add
        integer :: ia(*)        !! the structure descriptor (column starts in JA)
        integer :: ja(*)        !! the structure descriptor (row indices)
        real(wp) :: p(*)        !! column J of the matrix, to which column J of A is added:
                                !! p(i) + a(i,j)
    end subroutine lsodis_adda

    !> JAC: column j of dr/dy (DLSODIS)
    subroutine lsodis_jac(neq, t, y, s, j, ia, ja, pdj)
        import :: wp
        implicit none
        integer :: neq(*)       !! the number of equations (NEQ(1)), or the array given to the driver
        real(wp) :: t           !! the independent variable
        real(wp) :: y(*)        !! the dependent variables (length NEQ)
        real(wp) :: s(*)        !! an approximation to dy/dt (length NEQ)
        integer :: j            !! the column of dr/dy wanted
        integer :: ia(*)        !! the structure descriptor (column starts in JA)
        integer :: ja(*)        !! the structure descriptor (row indices)
        real(wp) :: pdj(*)      !! column J of dr/dy: pdj(i) = dr(i)/dy(j) (zero on entry)
    end subroutine lsodis_jac

    !> G: root functions (DLSODAR, DLSODKR)
    subroutine ode_g(neq, t, y, ng, gout)
        import :: wp
        implicit none
        integer :: neq(*)       !! the number of equations (NEQ(1)), or the array given to the driver
        real(wp) :: t           !! the independent variable
        real(wp) :: y(*)        !! the dependent variables (length NEQ)
        integer :: ng           !! the number of constraint functions
        real(wp) :: gout(*)     !! the values of the functions g(i)(t,y) (length NG)
    end subroutine ode_g

    !> JAC: preconditioner setup (DLSODPK)
    subroutine lsodpk_jac(f, neq, t, y, ysv, rewt, fty, v, hl0, wpre, iwp, ier)
        import :: wp, ode_f
        implicit none
        procedure(ode_f) :: f   !! the right-hand side routine (for difference quotients)
        integer :: neq(*)       !! the number of equations (NEQ(1)), or the array given to the driver
        real(wp) :: t           !! the independent variable
        real(wp) :: y(*)        !! the current value of y (length NEQ)
        real(wp) :: ysv(*)      !! also the current value of y (length NEQ)
        real(wp) :: rewt(*)     !! the reciprocal error weights (length NEQ)
        real(wp) :: fty(*)      !! the current value of f(t,y) (length NEQ)
        real(wp) :: v(*)        !! work space (length NEQ)
        real(wp) :: hl0         !! the scalar in I - hl0*df/dy
        real(wp) :: wpre(*)     !! the preconditioner data (WP, of length LWP)
        integer :: iwp(*)       !! the integer preconditioner data (of length LIWP)
        integer :: ier          !! 0 if successful; nonzero if not (a smaller step is tried)
    end subroutine lsodpk_jac

    !> JAC: preconditioner setup, with the JOK flag (DLSODKR)
    subroutine lsodkr_jac(f, neq, t, y, ysv, rewt, fty, v, hl0, jok, wpre, iwp, ier)
        import :: wp, ode_f
        implicit none
        procedure(ode_f) :: f   !! the right-hand side routine (for difference quotients)
        integer :: neq(*)       !! the number of equations (NEQ(1)), or the array given to the driver
        real(wp) :: t           !! the independent variable
        real(wp) :: y(*)        !! the current value of y (length NEQ)
        real(wp) :: ysv(*)      !! also the current value of y (length NEQ)
        real(wp) :: rewt(*)     !! the reciprocal error weights (length NEQ)
        real(wp) :: fty(*)      !! the current value of f(t,y) (length NEQ)
        real(wp) :: v(*)        !! work space (length NEQ)
        real(wp) :: hl0         !! the scalar in I - hl0*df/dy
        integer :: jok          !! -1 if JAC must compute the Jacobian elements used in the
                                !! preconditioners; 1 if it may use saved values, with the current
                                !! HL0, instead
        real(wp) :: wpre(*)     !! the preconditioner data (WP, of length LWP)
        integer :: iwp(*)       !! the integer preconditioner data (of length LIWP)
        integer :: ier          !! 0 if successful; nonzero if not (a smaller step is tried)
    end subroutine lsodkr_jac

    !> PSOL: preconditioner solve (DLSODPK, DLSODKR)
    subroutine krylov_psol(neq, t, y, fty, wk, hl0, wpre, iwp, b, lr, ier)
        import :: wp
        implicit none
        integer :: neq(*)       !! the number of equations (NEQ(1)), or the array given to the driver
        real(wp) :: t           !! the independent variable
        real(wp) :: y(*)        !! the current value of y (length NEQ)
        real(wp) :: fty(*)      !! the current value of f(t,y) (length NEQ)
        real(wp) :: wk(*)       !! work space (length NEQ)
        real(wp) :: hl0         !! the current value of the scalar in the linear system
        real(wp) :: wpre(*)     !! the preconditioner data from JAC (WP)
        integer :: iwp(*)       !! the integer preconditioner data from JAC
        real(wp) :: b(*)        !! on input, the right-hand side; on output, the solution
        integer :: lr           !! which matrix: P1 (1), P2 (2), P (3: PCG, PCGS), or
                                !! identity - hl0*df/dy (0, MF = 29)
        integer :: ier          !! 0 if successful; > 0 for a recoverable error (the step is
                                !! retried); < 0 for an unrecoverable one (the solver stops)
    end subroutine krylov_psol

end interface

end module odepack_callbacks
