!> Interfaces of the user-supplied routines and of the internal procedure
!! arguments (PJAC, SLVS) of the step routines.
!!
!! The drivers (the original calling sequences) still declare the user
!! routines `external`, so these interfaces are not imposed on user code:
!! they are used inside the library, where the routines are called.
module odepack_interfaces
use odepack_state, only: odepack_class
implicit none
integer,parameter :: dp=kind(0.0d0)
private

public :: ode_f, ode_jac, lsodes_jac
public :: ode_res, lsodi_adda, lsodi_jac, lsoibt_adda, lsoibt_jac, lsodis_adda, lsodis_jac
public :: ode_g
public :: lsodpk_jac, lsodkr_jac, krylov_psol
public :: pjac_explicit, pjac_implicit, slvs_any
public :: call_f, call_res

abstract interface

   !> F: dy/dt = f(t,y) (DLSODE, DLSODA, DLSODAR, DLSODES, DLSODPK, DLSODKR)
   subroutine ode_f(neq, t, y, ydot)
      import :: dp
      implicit none
      integer :: neq(*)
      real(kind=dp) :: t, y(*), ydot(*)
   end subroutine ode_f

   !> JAC: full or banded df/dy (DLSODE, DLSODA, DLSODAR)
   subroutine ode_jac(neq, t, y, ml, mu, pd, nrowpd)
      import :: dp
      implicit none
      integer :: neq(*), ml, mu, nrowpd
      real(kind=dp) :: t, y(*), pd(nrowpd,*)
   end subroutine ode_jac

   !> JAC: column j of df/dy (DLSODES)
   subroutine lsodes_jac(neq, t, y, j, ian, jan, pdj)
      import :: dp
      implicit none
      integer :: neq(*), j, ian(*), jan(*)
      real(kind=dp) :: t, y(*), pdj(*)
   end subroutine lsodes_jac

   !> RES: r = g(t,y) - A(t,y)*s (DLSODI, DLSOIBT, DLSODIS)
   subroutine ode_res(neq, t, y, s, r, ires)
      import :: dp
      implicit none
      integer :: neq(*), ires
      real(kind=dp) :: t, y(*), s(*), r(*)
   end subroutine ode_res

   !> ADDA: add A to the full or banded matrix P (DLSODI)
   subroutine lsodi_adda(neq, t, y, ml, mu, p, nrowp)
      import :: dp
      implicit none
      integer :: neq(*), ml, mu, nrowp
      real(kind=dp) :: t, y(*), p(nrowp,*)
   end subroutine lsodi_adda

   !> JAC: full or banded dr/dy (DLSODI)
   subroutine lsodi_jac(neq, t, y, s, ml, mu, p, nrowp)
      import :: dp
      implicit none
      integer :: neq(*), ml, mu, nrowp
      real(kind=dp) :: t, y(*), s(*), p(nrowp,*)
   end subroutine lsodi_jac

   !> ADDA: add A to the block tridiagonal matrix P (DLSOIBT)
   subroutine lsoibt_adda(neq, t, y, mb, nb, pa, pb, pc)
      import :: dp
      implicit none
      integer :: neq(*), mb, nb
      real(kind=dp) :: t, y(*), pa(*), pb(*), pc(*)
   end subroutine lsoibt_adda

   !> JAC: block tridiagonal dr/dy (DLSOIBT)
   subroutine lsoibt_jac(neq, t, y, s, mb, nb, pa, pb, pc)
      import :: dp
      implicit none
      integer :: neq(*), mb, nb
      real(kind=dp) :: t, y(*), s(*), pa(*), pb(*), pc(*)
   end subroutine lsoibt_jac

   !> ADDA: add column j of A (DLSODIS)
   subroutine lsodis_adda(neq, t, y, j, ia, ja, p)
      import :: dp
      implicit none
      integer :: neq(*), j, ia(*), ja(*)
      real(kind=dp) :: t, y(*), p(*)
   end subroutine lsodis_adda

   !> JAC: column j of dr/dy (DLSODIS)
   subroutine lsodis_jac(neq, t, y, s, j, ia, ja, pdj)
      import :: dp
      implicit none
      integer :: neq(*), j, ia(*), ja(*)
      real(kind=dp) :: t, y(*), s(*), pdj(*)
   end subroutine lsodis_jac

   !> G: root functions (DLSODAR, DLSODKR)
   subroutine ode_g(neq, t, y, ng, gout)
      import :: dp
      implicit none
      integer :: neq(*), ng
      real(kind=dp) :: t, y(*), gout(*)
   end subroutine ode_g

   !> JAC: preconditioner setup (DLSODPK)
   subroutine lsodpk_jac(f, neq, t, y, ysv, rewt, fty, v, hl0, wp, iwp, ier)
      import :: dp
      implicit none
      external :: f
      integer :: neq(*), iwp(*), ier
      real(kind=dp) :: t, y(*), ysv(*), rewt(*), fty(*), v(*), hl0, wp(*)
   end subroutine lsodpk_jac

   !> JAC: preconditioner setup, with the JOK flag (DLSODKR)
   subroutine lsodkr_jac(f, neq, t, y, ysv, rewt, fty, v, hl0, jok, wp, iwp, ier)
      import :: dp
      implicit none
      external :: f
      integer :: neq(*), jok, iwp(*), ier
      real(kind=dp) :: t, y(*), ysv(*), rewt(*), fty(*), v(*), hl0, wp(*)
   end subroutine lsodkr_jac

   !> PSOL: preconditioner solve (DLSODPK, DLSODKR)
   subroutine krylov_psol(neq, t, y, fty, wk, hl0, wp, iwp, b, lr, ier)
      import :: dp
      implicit none
      integer :: neq(*), iwp(*), lr, ier
      real(kind=dp) :: t, y(*), fty(*), wk(*), hl0, wp(*), b(*)
   end subroutine krylov_psol

   !> PJAC of DSTODE and DSTODA: DPREPJ, DPRJS, DPRJA
   subroutine pjac_explicit(me, neq, y, yh, nyh, ewt, ftem, savf, wm, iwm, f, jac)
      import :: dp, odepack_class
      implicit none
      class(odepack_class), intent(inout) :: me
      integer :: neq(*)
      real(kind=dp), intent(inout) :: y(*)
      integer, intent(in) :: nyh
      real(kind=dp), intent(in) :: yh(nyh,*)
      real(kind=dp) :: ewt(*)
      real(kind=dp), intent(inout) :: ftem(*)
      real(kind=dp) :: savf(*)
      real(kind=dp), intent(inout) :: wm(*)
      integer :: iwm(*)
      external :: f, jac
   end subroutine pjac_explicit

   !> PJAC of DSTODI: DPREPJI, DPJIBT, DPRJIS
   subroutine pjac_implicit(me, neq, y, yh, nyh, ewt, rtem, savr, s, wm, iwm, res, jac, adda)
      import :: dp, odepack_class
      implicit none
      class(odepack_class), intent(inout) :: me
      integer :: neq(*)
      real(kind=dp), intent(inout) :: y(*)
      integer, intent(in) :: nyh
      real(kind=dp), intent(in) :: yh(nyh,*)
      real(kind=dp), intent(in) :: ewt(*)
      real(kind=dp), intent(inout) :: rtem(*)
      real(kind=dp) :: savr(*)
      real(kind=dp) :: s(*)
      real(kind=dp), intent(inout) :: wm(*)
      integer :: iwm(*)
      external :: res, jac, adda
   end subroutine pjac_implicit

   !> SLVS of the step routines: DSOLSY, DSOLSS, DSLSBT
   subroutine slvs_any(me, wm, iwm, x, tem)
      import :: dp, odepack_class
      implicit none
      class(odepack_class), intent(inout) :: me
      real(kind=dp), intent(inout) :: wm(*)
      integer :: iwm(*)
      real(kind=dp), intent(inout) :: x(*)
      real(kind=dp) :: tem(*)
   end subroutine slvs_any

end interface

contains

!> Call F through its interface (for the drivers, which declare F external).
subroutine call_f(f, neq, t, y, ydot)
   procedure(ode_f) :: f
   integer :: neq(*)
   real(kind=dp) :: t, y(*), ydot(*)
   call f(neq, t, y, ydot)
end subroutine call_f

!> Call RES through its interface (for the drivers, which declare RES external).
subroutine call_res(res, neq, t, y, s, r, ires)
   procedure(ode_res) :: res
   integer :: neq(*), ires
   real(kind=dp) :: t, y(*), s(*), r(*)
   call res(neq, t, y, s, r, ires)
end subroutine call_res

end module odepack_interfaces
