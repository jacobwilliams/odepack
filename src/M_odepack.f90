!> The ODEPACK library with its original calling sequences.
!!
!! The drivers (DLSODE, ..., DLSODKR), DINTDY and the DSRC* routines here work
!! on one built-in solver, as the original code did with its COMMON blocks:
!! one integration at a time (use DSRC* to switch between problems).
!! For several independent integrations, use type odepack_solver, which has
!! the same drivers as type-bound procedures (call s%dlsode(...)).
module M_odepack
use odepack_kinds, only: wp
use odepack_callbacks, only: ode_f, ode_jac, lsodes_jac, ode_res, lsodi_adda, lsodi_jac, lsoibt_adda, &
                             lsoibt_jac, lsodis_adda, lsodis_jac, ode_g, lsodpk_jac, lsodkr_jac, krylov_psol
use odepack_linalg, only: daxpy, dcopy, dgefa, dgesl, dscal
use odepack_sparse, only: adjlr, cdrv, cntnzu, jgroup, odrv
use odepack_state, only: odepack_class, state_dsrcom => dsrcom, state_dsrcma => dsrcma, state_dsrcar => dsrcar, &
                         state_dsrcms => dsrcms, state_dsrcpk => dsrcpk, state_dsrckr => dsrckr
use odepack_norms, only: dewset, dmnorm, dvnorm
use odepack_core, only: core_dintdy => dintdy, daigbt, dainvg, dcfode, dlhin
use odepack_drivers, only: odepack_solver
implicit none
private

public :: odepack_class, odepack_solver
!> the interfaces of the user routines (F, JAC, RES, ADDA, G, PSOL)
public :: ode_f, ode_jac, lsodes_jac, ode_res, lsodi_adda, lsodi_jac, lsoibt_adda, lsoibt_jac, &
          lsodis_adda, lsodis_jac, ode_g, lsodpk_jac, lsodkr_jac, krylov_psol
public :: dlsode
public :: dlsoda
public :: dlsodar
public :: dlsodes
public :: dlsodi
public :: dlsoibt
public :: dlsodis
public :: dlsodpk
public :: dlsodkr
public :: dintdy
public :: dsrcom
public :: dsrcma
public :: dsrcar
public :: dsrcms
public :: dsrcpk
public :: dsrckr
public :: sparse_iwork
public :: dewset
public :: dvnorm
public :: dmnorm
public :: adjlr
public :: cdrv
public :: cntnzu
public :: daigbt
public :: dainvg
public :: dcfode
public :: dlhin
public :: jgroup
public :: odrv
public :: daxpy
public :: xsetun
public :: xsetf
public :: dscal
public :: dcopy
public :: xerrwd
public :: dgefa
public :: dgesl

!> the solver used by the routines with the original calling sequences
type(odepack_solver), save :: legacy

contains

!-----------------------------------------------------------------------
!> DLSODE with the original calling sequence, on the built-in solver.
subroutine dlsode(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,mf)
    procedure(ode_f) :: f
    procedure(ode_jac) :: jac
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: mf
    integer :: neq(*), iwork(liw)
    real(wp) :: y(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call legacy%dlsode(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,mf)
end subroutine dlsode

!-----------------------------------------------------------------------
!> DLSODA with the original calling sequence, on the built-in solver.
subroutine dlsoda(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,jt)
    procedure(ode_f) :: f
    procedure(ode_jac) :: jac
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: jt
    integer :: neq(*), iwork(liw)
    real(wp) :: y(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call legacy%dlsoda(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,jt)
end subroutine dlsoda

!-----------------------------------------------------------------------
!> DLSODAR with the original calling sequence, on the built-in solver.
subroutine dlsodar(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,jt,g,ng,jroot)
    procedure(ode_f) :: f
    procedure(ode_jac) :: jac
    procedure(ode_g) :: g
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: jt
    integer, intent(in) :: ng
    integer :: neq(*), iwork(liw)
    integer, intent(inout) :: jroot(*)
    real(wp) :: y(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call legacy%dlsodar(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,jt,g,ng,jroot)
end subroutine dlsodar

!-----------------------------------------------------------------------
!> DLSODES with the original calling sequence, on the built-in solver.
subroutine dlsodes(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,mf)
    procedure(ode_f) :: f
    procedure(lsodes_jac) :: jac
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: mf
    integer :: neq(*)
    integer, intent(inout) :: iwork(liw)
    real(wp) :: y(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call legacy%dlsodes(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,mf)
end subroutine dlsodes

!-----------------------------------------------------------------------
!> DLSODI with the original calling sequence, on the built-in solver.
subroutine dlsodi(res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
    procedure(ode_res) :: res
    procedure(lsodi_adda) :: adda
    procedure(lsodi_jac) :: jac
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: mf
    integer :: neq(*), iwork(liw)
    real(wp) :: y(*), ydoti(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call legacy%dlsodi(res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine dlsodi

!-----------------------------------------------------------------------
!> DLSOIBT with the original calling sequence, on the built-in solver.
subroutine dlsoibt(res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
    procedure(ode_res) :: res
    procedure(lsoibt_adda) :: adda
    procedure(lsoibt_jac) :: jac
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: mf
    integer :: neq(*), iwork(liw)
    real(wp) :: y(*), ydoti(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call legacy%dlsoibt(res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine dlsoibt

!-----------------------------------------------------------------------
!> DLSODIS with the original calling sequence, on the built-in solver.
subroutine dlsodis(res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
    procedure(ode_res) :: res
    procedure(lsodis_adda) :: adda
    procedure(lsodis_jac) :: jac
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: mf
    integer :: neq(*)
    integer, intent(inout) :: iwork(liw)
    real(wp) :: y(*), ydoti(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call legacy%dlsodis(res,adda,jac,neq,y,ydoti,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,mf)
end subroutine dlsodis

!-----------------------------------------------------------------------
!> DLSODPK with the original calling sequence, on the built-in solver.
subroutine dlsodpk(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,psol,mf)
    procedure(ode_f) :: f
    procedure(lsodpk_jac) :: jac
    procedure(krylov_psol) :: psol
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: mf
    integer :: neq(*), iwork(liw)
    real(wp) :: y(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call legacy%dlsodpk(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,psol,mf)
end subroutine dlsodpk

!-----------------------------------------------------------------------
!> DLSODKR with the original calling sequence, on the built-in solver.
subroutine dlsodkr(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,psol,mf,g,ng,jroot)
    procedure(ode_f) :: f
    procedure(lsodkr_jac) :: jac
    procedure(krylov_psol) :: psol
    procedure(ode_g) :: g
    integer, intent(in) :: itol
    integer, intent(in) :: itask
    integer, intent(inout) :: istate
    integer, intent(in) :: iopt
    integer, intent(in) :: lrw
    integer, intent(in) :: liw
    integer, intent(in) :: mf
    integer, intent(in) :: ng
    integer :: neq(*), iwork(liw)
    integer, intent(inout) :: jroot(*)
    real(wp) :: y(*), t, rwork(lrw)
    real(wp), intent(in) :: tout
    real(wp), intent(in) :: rtol(*)
    real(wp), intent(in) :: atol(*)
    call legacy%dlsodkr(f,neq,y,t,tout,itol,rtol,atol,itask,istate,iopt,rwork,lrw,iwork,liw,jac,psol,mf,g,ng,jroot)
end subroutine dlsodkr

!-----------------------------------------------------------------------
!> DINTDY on the built-in solver: derivatives of order K at T from YH.
subroutine dintdy(t,k,yh,nyh,dky,iflag)
    real(wp), intent(in) :: t
    integer, intent(in) :: k
    integer, intent(in) :: nyh
    real(wp), intent(in) :: yh(nyh,*)
    real(wp), intent(inout) :: dky(*)
    integer, intent(inout) :: iflag
    call core_dintdy(legacy,t,k,yh,nyh,dky,iflag)
end subroutine dintdy

!-----------------------------------------------------------------------
!> DSRCOM: save (JOB = 1) or restore (JOB = 2) the state of the built-in solver.
subroutine dsrcom(rsav,isav,job)
    real(wp), intent(inout) :: rsav(*)
    integer, intent(inout) :: isav(*)
    integer, intent(in) :: job
    call state_dsrcom(legacy,rsav,isav,job)
end subroutine dsrcom

!-----------------------------------------------------------------------
!> DSRCMA: save (JOB = 1) or restore (JOB = 2) the state of the built-in solver.
subroutine dsrcma(rsav,isav,job)
    real(wp), intent(inout) :: rsav(*)
    integer, intent(inout) :: isav(*)
    integer, intent(in) :: job
    call state_dsrcma(legacy,rsav,isav,job)
end subroutine dsrcma

!-----------------------------------------------------------------------
!> DSRCAR: save (JOB = 1) or restore (JOB = 2) the state of the built-in solver.
subroutine dsrcar(rsav,isav,job)
    real(wp), intent(inout) :: rsav(*)
    integer, intent(inout) :: isav(*)
    integer, intent(in) :: job
    call state_dsrcar(legacy,rsav,isav,job)
end subroutine dsrcar

!-----------------------------------------------------------------------
!> DSRCMS: save (JOB = 1) or restore (JOB = 2) the state of the built-in solver.
subroutine dsrcms(rsav,isav,job)
    real(wp), intent(inout) :: rsav(*)
    integer, intent(inout) :: isav(*)
    integer, intent(in) :: job
    call state_dsrcms(legacy,rsav,isav,job)
end subroutine dsrcms

!-----------------------------------------------------------------------
!> XSETF: messages printed (MFLAG = 1, the default) or not (0), for the
!! built-in solver. (Each solver object has its own setting, mesflg.)
subroutine xsetf(mflag)
    integer, intent(in) :: mflag
    if (mflag == 0 .or. mflag == 1) legacy%mesflg = mflag
end subroutine xsetf

!-----------------------------------------------------------------------
!> XSETUN: the unit the messages of the built-in solver are printed on
!! (LUN > 0; default: the standard output).
subroutine xsetun(lun)
    integer, intent(in) :: lun
    if (lun > 0) legacy%lunit = lun
end subroutine xsetun

!-----------------------------------------------------------------------
!> XERRWD: a message, as the built-in solver writes them (it never stops
!! the program).
subroutine xerrwd(msg, nmes, nerr, level, ni, i1, i2, nr, r1, r2)
    character(len=*), intent(in) :: msg
    integer, intent(in) :: nmes, nerr, level, ni, i1, i2, nr
    real(wp), intent(in) :: r1, r2
    call legacy%xerrwd(msg, nmes, nerr, level, ni, i1, i2, nr, r1, r2)
end subroutine xerrwd

!-----------------------------------------------------------------------
!> The integer work space of the built-in solver's DLSODES or DLSODIS: what
!! the original code kept in RWORK(21:) (LRAT integers per real), where
!! IWORK(23) and IWORK(24) point to the structure descriptors IAN and JAN.
function sparse_iwork() result(iwk)
    integer, allocatable :: iwk(:)
    if (allocated(legacy%dlss%iwk)) then
        iwk = legacy%dlss%iwk
    else
        allocate (iwk(0))
    end if
end function sparse_iwork

!-----------------------------------------------------------------------
!> DSRCPK: save (JOB = 1) or restore (JOB = 2) the state of the built-in solver.
subroutine dsrcpk(rsav,isav,job)
    real(wp), intent(inout) :: rsav(*)
    integer, intent(inout) :: isav(*)
    integer, intent(in) :: job
    call state_dsrcpk(legacy,rsav,isav,job)
end subroutine dsrcpk

!-----------------------------------------------------------------------
!> DSRCKR: save (JOB = 1) or restore (JOB = 2) the state of the built-in solver.
subroutine dsrckr(rsav,isav,job)
    real(wp), intent(inout) :: rsav(*)
    integer, intent(inout) :: isav(*)
    integer, intent(in) :: job
    call state_dsrckr(legacy,rsav,isav,job)
end subroutine dsrckr

end module M_odepack
