!> The internal state of the solvers (formerly COMMON blocks), and the
!! routines that save and restore it (DSRC*).
module odepack_state
use, intrinsic :: iso_fortran_env, only: output_unit
use odepack_kinds, only: wp
use odepack_callbacks
implicit none
private
type dls002
    real(wp) :: stifr = 0.0_wp
    integer  :: newt = 0, nsfi = 0, nslj = 0, njev = 0
end type dls002

type dlss01
    real(wp) :: con0 = 0.0_wp, conmin = 0.0_wp, ccmxj = 0.0_wp, psmall = 0.0_wp, rbig = 0.0_wp, seth = 0.0_wp
    integer  :: iplost = 0, iesp = 0, istatc = 0, iys = 0, iba = 0, ibian = 0, ibjan = 0, ibjgp = 0, ipian = 0, ipjan = 0, &
                ipjgp = 0, ipigp = 0, ipr = 0, ipc = 0, ipic = 0, ipisp = 0, iprsp = 0
    integer  :: ipa = 0, lenyh = 0, lenyhm = 0, lenwk = 0, lreq = 0, lrat = 0, lrest = 0, lwmin = 0, moss = 0, msbj = 0, &
                nslj = 0, ngp = 0, nlu = 0, nnz = 0, nsp = 0, nzl = 0, nzu = 0
    !> The integer work space of the sparse solvers (DLSODES, DLSODIS): their
    !! IWK, which the original code kept in RWORK(LWM:) (LRAT integers per
    !! real). It has the same layout: integer k of the original's view of
    !! RWORK(LWM:) is iwk(k).
    integer, allocatable :: iwk(:)
    integer, allocatable :: iwk_sav(:)   !! (a copy saved by DSRCMS)
end type dlss01

type dlsa01
    real(wp) :: tsw = 0.0_wp, cm1(12) = 0.0_wp, cm2(5) = 0.0_wp, pdest = 0.0_wp, pdlast = 0.0_wp, ratio = 0.0_wp, pdnorm = 0.0_wp
    integer  :: insufr = 0, insufi = 0, ixpr = 0, icount = 0, irflag = 0, jtyp = 0, mused = 0, mxordn = 0, mxords = 0
end type dlsa01

type dlsr01
    real(wp) :: alpha = 0.0_wp, x2 = 0.0_wp, t0 = 0.0_wp, tlast = 0.0_wp, toutc = 0.0_wp
    integer  :: lg0 = 0, lg1 = 0, lgx = 0, imax = 0, last = 0, irfnd = 0, itaskc = 0, ngc = 0, nge = 0
end type dlsr01

type dlpk01
    real(wp) :: delt = 0.0_wp, epcon = 0.0_wp, sqrtn = 0.0_wp, rsqrtn = 0.0_wp
    integer  :: jpre = 0, jacflg = 0, locwp = 0, lociwp = 0, lsavx = 0, kmp = 0, maxl = 0, mnewt = 0, nni = 0, nli = 0, &
                nps = 0, ncfn = 0, ncfl = 0
end type dlpk01

type dls001
    real(wp) :: conit = 0.0_wp, crate = 0.0_wp, el(13) = 0.0_wp, elco(13,12) = 0.0_wp, hold = 0.0_wp, rmax = 0.0_wp, tesco(3, &
                                                                                                                           12) = &
                0.0_wp, ccmax = 0.0_wp, el0 = 0.0_wp, h = 0.0_wp, hmin = 0.0_wp, hmxi = 0.0_wp, hu = 0.0_wp, rc = 0.0_wp, &
                tn = 0.0_wp, uround = 0.0_wp
    integer  :: init = 0, mxstep = 0, mxhnil = 0, nhnil = 0, nslast = 0, nyh = 0, ialth = 0, ipup = 0, lmax = 0, meo = 0
    integer  :: nqnyh = 0, nslp = 0, icf = 0, ierpj = 0, iersl = 0, jcur = 0, jstart = 0, kflag = 0, l = 0, lyh = 0
    integer  :: lewt = 0, lacor = 0, lsavf = 0, lwm = 0, liwm = 0, meth = 0, miter = 0, maxord = 0, maxcor = 0, msbp = 0
    integer  :: mxncf = 0, n = 0, nq = 0, nst = 0, nfe = 0, nje = 0, nqu = 0
end type dls001


!> The state of one integration: the former COMMON blocks, default-initialized
!! to zero (as the static COMMON storage was). Each solver has its own.
type, public :: odepack_class
    type(dls001) :: dls1 !! common to all solvers (DLS001)
    type(dls002) :: dls  !! DLSODKR (DLS002)
    type(dlss01) :: dlss !! sparse solvers (DLSS01)
    type(dlsa01) :: dlsa !! method switching (DLSA01)
    type(dlsr01) :: dlsr !! root finding (DLSR01)
    type(dlpk01) :: dlpk !! Krylov solvers (DLPK01)
    ! The messages (formerly printed by XERRWD, with the global settings of
    ! XSETF and XSETUN, in IXSAV):
    integer                       :: mesflg = 1          !! print the messages (1) or not (0)
    integer                       :: lunit = output_unit !! the unit they are printed on
    character(len=:), allocatable :: message_log         !! the messages since clear_messages
        ! The user routines with the original interfaces (stored by the
        ! original calling sequences, odepack_legacy), called by the call_<interface>
        ! procedures below; the solver types of the odepack module override
        ! those, to call their own routines.
    procedure(ode_f), pointer, nopass       :: user_ode_f => null()
    procedure(ode_jac), pointer, nopass     :: user_ode_jac => null()
    procedure(lsodes_jac), pointer, nopass  :: user_lsodes_jac => null()
    procedure(ode_res), pointer, nopass     :: user_ode_res => null()
    procedure(lsodi_adda), pointer, nopass  :: user_lsodi_adda => null()
    procedure(lsodi_jac), pointer, nopass   :: user_lsodi_jac => null()
    procedure(lsoibt_adda), pointer, nopass :: user_lsoibt_adda => null()
    procedure(lsoibt_jac), pointer, nopass  :: user_lsoibt_jac => null()
    procedure(lsodis_adda), pointer, nopass :: user_lsodis_adda => null()
    procedure(lsodis_jac), pointer, nopass  :: user_lsodis_jac => null()
    procedure(ode_g), pointer, nopass       :: user_ode_g => null()
    procedure(lsodpk_jac), pointer, nopass  :: user_lsodpk_jac => null()
    procedure(lsodkr_jac), pointer, nopass  :: user_lsodkr_jac => null()
    procedure(krylov_psol), pointer, nopass :: user_krylov_psol => null()
contains
    procedure :: xerrwd
    procedure :: clear_messages
    ! The calls of the user routines, made by the core (with the arguments
    ! of the original interfaces, without the routine): by default they call
    ! the stored routine (user_<interface>); the solver types of the odepack
    ! module override them, to call the user's routines with the solver.
    procedure :: call_ode_f
    procedure :: call_ode_jac
    procedure :: call_lsodes_jac
    procedure :: call_ode_res
    procedure :: call_lsodi_adda
    procedure :: call_lsodi_jac
    procedure :: call_lsoibt_adda
    procedure :: call_lsoibt_jac
    procedure :: call_lsodis_adda
    procedure :: call_lsodis_jac
    procedure :: call_ode_g
    procedure :: call_lsodpk_jac
    procedure :: call_lsodkr_jac
    procedure :: call_krylov_psol
end type odepack_class

private :: return_dls1_real
private :: return_dls1_int
private :: set_dls1_real
private :: set_dls1_int

public :: dsrcar
public :: dsrckr
public :: dsrcma
public :: dsrcms
public :: dsrcom
public :: dsrcpk
public :: take_iwk, give_iwk, trim_iwk
contains
!> The real variables of DLS001, in one array (for DSRCOM and the others).
recursive function return_dls1_real(me)
    class(odepack_class), intent(inout) :: me   !! the solver state
    real(wp),allocatable                :: return_dls1_real(:)

    return_dls1_real = [ me%dls1%conit, me%dls1%crate, me%dls1%el(:), me%dls1%elco(:,:), me%dls1%hold, &
                       & me%dls1%rmax, me%dls1%tesco(:,:), me%dls1%ccmax, me%dls1%el0, me%dls1%h, me%dls1%hmin, &
                       & me%dls1%hmxi, me%dls1%hu, me%dls1%rc, me%dls1%tn, me%dls1%uround ]

end function return_dls1_real

!> The integer variables of DLS001, in one array (for DSRCOM and the others).
recursive function return_dls1_int(me)
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer,allocatable                 :: return_dls1_int(:)

    return_dls1_int = [ me%dls1%init, me%dls1%mxstep, me%dls1%mxhnil, me%dls1%nhnil, me%dls1%nslast, me%dls1%nyh, me%dls1%ialth, &
                      & me%dls1%ipup, me%dls1%lmax, me%dls1%meo, me%dls1%nqnyh, me%dls1%nslp, me%dls1%icf, me%dls1%ierpj, &
                      & me%dls1%iersl, me%dls1%jcur, me%dls1%jstart, me%dls1%kflag, me%dls1%l, me%dls1%lyh, me%dls1%lewt, &
                      & me%dls1%lacor, me%dls1%lsavf, me%dls1%lwm, me%dls1%liwm, me%dls1%meth, me%dls1%miter, me%dls1%maxord, &
                      & me%dls1%maxcor, me%dls1%msbp, me%dls1%mxncf, me%dls1%n, me%dls1%nq, me%dls1%nst, me%dls1%nfe, &
                      & me%dls1%nje, me%dls1%nqu ]

end function return_dls1_int

!> Restore the real variables of DLS001 from one array.
recursive subroutine set_dls1_real(me,r)
    class(odepack_class), intent(inout) :: me     !! the solver state
    real(wp),intent(in)                 :: r(218) !! the real variables of DLS001, as return_dls1_real gives them
    me%dls1%conit        =  r(1)
    me%dls1%crate        =  r(2)
    me%dls1%el           =  r(3:15)
    me%dls1%elco         =  reshape(r(16:16+156-1),[13,12])
    me%dls1%hold         =  r(172)
    me%dls1%rmax         =  r(173)
    me%dls1%tesco        =  reshape(r(174:174+36-1),[3,12])
    me%dls1%ccmax        =  r(210)
    me%dls1%el0          =  r(211)
    me%dls1%h            =  r(212)
    me%dls1%hmin         =  r(213)
    me%dls1%hmxi         =  r(214)
    me%dls1%hu           =  r(215)
    me%dls1%rc           =  r(216)
    me%dls1%tn           =  r(217)
    me%dls1%uround       =  r(218)

end subroutine set_dls1_real

!> Restore the integer variables of DLS001 from one array.
recursive subroutine set_dls1_int(me,int)
    class(odepack_class), intent(inout) :: me      !! the solver state
    integer,intent(in)                  :: int(37) !! the integer variables of DLS001, as return_dls1_int gives them
    me%dls1%init    =  int(1)
    me%dls1%mxstep  =  int(2)
    me%dls1%mxhnil  =  int(3)
    me%dls1%nhnil   =  int(4)
    me%dls1%nslast  =  int(5)
    me%dls1%nyh     =  int(6)
    me%dls1%ialth   =  int(7)
    me%dls1%ipup    =  int(8)
    me%dls1%lmax    =  int(9)
    me%dls1%meo     =  int(10)
    me%dls1%nqnyh   =  int(11)
    me%dls1%nslp    =  int(12)
    me%dls1%icf     =  int(13)
    me%dls1%ierpj   =  int(14)
    me%dls1%iersl   =  int(15)
    me%dls1%jcur    =  int(16)
    me%dls1%jstart  =  int(17)
    me%dls1%kflag   =  int(18)
    me%dls1%l       =  int(19)
    me%dls1%lyh     =  int(20)
    me%dls1%lewt    =  int(21)
    me%dls1%lacor   =  int(22)
    me%dls1%lsavf   =  int(23)
    me%dls1%lwm     =  int(24)
    me%dls1%liwm    =  int(25)
    me%dls1%meth    =  int(26)
    me%dls1%miter   =  int(27)
    me%dls1%maxord  =  int(28)
    me%dls1%maxcor  =  int(29)
    me%dls1%msbp    =  int(30)
    me%dls1%mxncf   =  int(31)
    me%dls1%n       =  int(32)
    me%dls1%nq      =  int(33)
    me%dls1%nst     =  int(34)
    me%dls1%nfe     =  int(35)
    me%dls1%nje     =  int(36)
    me%dls1%nqu     =  int(37)

end subroutine set_dls1_int

!-----------------------------------------------------------------------
!>
!! This routine saves or restores (depending on JOB) the contents of
!! the Common blocks DLS001, type(dlsa01)::DLSA, DLSR01, which are used
!! internally by one or more ODEPACK solvers.
!!
recursive subroutine dsrcar(me,Rsav,Isav,Job)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer,parameter                   ::  LENRLS = 218, LENILS = 37
    !
    real(wp),intent(inout) :: Rsav(*) !! real array of length 245 or more.
    integer,intent(inout)  :: Isav(*) !! integer array of length 55 or more.
    integer,intent(in)     :: Job     !! flag indicating to save or restore the Common blocks:
                                      !!
                                      !!        JOB  = 1 if Common is to be saved (written to RSAV/ISAV)
                                      !!        JOB  = 2 if Common is to be restored (read from RSAV/ISAV)
                                      !!
                                      !! A call with JOB = 2 presumes a prior call with JOB = 1.
    !
    integer :: ioff
    !
    select case (Job)
    case (1)

        Rsav(1:LENRLS) = return_dls1_real(me)

        Rsav(LENRLS+1) = me%dlsa%tsw
        Rsav(LENRLS+2:LENRLS+13) = me%dlsa%cm1(1:12)
        Rsav(LENRLS+14:LENRLS+18) = me%dlsa%cm2(1:5)
        Rsav(LENRLS+19) = me%dlsa%pdest
        Rsav(LENRLS+20) = me%dlsa%pdlast
        Rsav(LENRLS+21) = me%dlsa%ratio
        Rsav(LENRLS+22) = me%dlsa%pdnorm

        Isav(1:LENILS) = return_dls1_int(me)

        Isav(LENILS+1) = me%dlsa%insufr
        Isav(LENILS+2) = me%dlsa%insufi
        Isav(LENILS+3) = me%dlsa%ixpr
        Isav(LENILS+4) = me%dlsa%icount
        Isav(LENILS+5) = me%dlsa%irflag
        Isav(LENILS+6) = me%dlsa%jtyp
        Isav(LENILS+7) = me%dlsa%mused
        Isav(LENILS+8) = me%dlsa%mxordn
        Isav(LENILS+9) = me%dlsa%mxords

        ioff = LENRLS + 22
        Rsav(ioff+1) = me%dlsr%alpha
        Rsav(ioff+2) = me%dlsr%x2
        Rsav(ioff+3) = me%dlsr%t0
        Rsav(ioff+4) = me%dlsr%tlast
        Rsav(ioff+5) = me%dlsr%toutc

        ioff = LENILS + 9
        Isav(ioff+1) = me%dlsr%lg0
        Isav(ioff+2) = me%dlsr%lg1
        Isav(ioff+3) = me%dlsr%lgx
        Isav(ioff+4) = me%dlsr%imax
        Isav(ioff+5) = me%dlsr%last
        Isav(ioff+6) = me%dlsr%irfnd
        Isav(ioff+7) = me%dlsr%itaskc
        Isav(ioff+8) = me%dlsr%ngc
        Isav(ioff+9) = me%dlsr%nge

    case (2)

        call set_dls1_real(me,Rsav(1:LENRLS))

        me%dlsa%tsw = Rsav(LENRLS+1)
        me%dlsa%cm1(1:12) = Rsav(LENRLS+2:LENRLS+13)
        me%dlsa%cm2(1:5) = Rsav(LENRLS+14:LENRLS+18)
        me%dlsa%pdest = Rsav(LENRLS+19)
        me%dlsa%pdlast = Rsav(LENRLS+20)
        me%dlsa%ratio = Rsav(LENRLS+21)
        me%dlsa%pdnorm = Rsav(LENRLS+22)

        me%dlsa%insufr = Isav(LENILS+1)
        me%dlsa%insufi = Isav(LENILS+2)
        me%dlsa%ixpr = Isav(LENILS+3)
        me%dlsa%icount = Isav(LENILS+4)
        me%dlsa%irflag = Isav(LENILS+5)
        me%dlsa%jtyp = Isav(LENILS+6)
        me%dlsa%mused = Isav(LENILS+7)
        me%dlsa%mxordn = Isav(LENILS+8)
        me%dlsa%mxords = Isav(LENILS+9)

        ioff = LENRLS + 22
        me%dlsr%alpha = Rsav(ioff+1)
        me%dlsr%x2 = Rsav(ioff+2)
        me%dlsr%t0 = Rsav(ioff+3)
        me%dlsr%tlast = Rsav(ioff+4)
        me%dlsr%toutc = Rsav(ioff+5)

        ioff = LENILS + 9
        me%dlsr%lg0 = Isav(ioff+1)
        me%dlsr%lg1 = Isav(ioff+2)
        me%dlsr%lgx = Isav(ioff+3)
        me%dlsr%imax = Isav(ioff+4)
        me%dlsr%last = Isav(ioff+5)
        me%dlsr%irfnd = Isav(ioff+6)
        me%dlsr%itaskc = Isav(ioff+7)
        me%dlsr%ngc = Isav(ioff+8)
        me%dlsr%nge = Isav(ioff+9)

        call set_dls1_int(me,Isav(1:LENILS))

    case default

        write(*,*)'<ERROR>*dsrcar* unknown value for JOB=',job
        stop 1

    end select

end subroutine dsrcar

!-----------------------------------------------------------------------
!>
!! This routine saves or restores (depending on JOB) the contents of
!! the Common blocks DLS001, DLSR01, DLPK01, which
!! are used internally by the DLSODKR solver.
!!
recursive subroutine dsrckr(me,Rsav,Isav,Job)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer, parameter                  ::  LENRLS = 218, LENILS = 37
    !
    real(wp),intent(inout) :: Rsav(*) !! real array of length 228 or more.
    integer,intent(inout)  :: Isav(*) !! integer array of length 63 or more.
    integer,intent(in)     :: Job     !! flag indicating to save or restore the Common blocks:
                                      !!
                                      !!        JOB  = 1 if Common is to be saved (written to RSAV/ISAV)
                                      !!        JOB  = 2 if Common is to be restored (read from RSAV/ISAV)
                                      !!
                                      !! A call with JOB = 2 presumes a prior call with JOB = 1.
    !
    integer :: ioff
    !
    select case (Job)
    case (1)
        Rsav(1:LENRLS) = return_dls1_real(me)

        Rsav(LENRLS+1) = me%dls%stifr

        Rsav(LENRLS+1+1) = me%dlsr%alpha
        Rsav(LENRLS+2+1) = me%dlsr%x2
        Rsav(LENRLS+3+1) = me%dlsr%t0
        Rsav(LENRLS+4+1) = me%dlsr%tlast
        Rsav(LENRLS+5+1) = me%dlsr%toutc

        Rsav(LENRLS+5+2) = me%dlpk%delt
        Rsav(LENRLS+5+3) = me%dlpk%epcon
        Rsav(LENRLS+5+4) = me%dlpk%sqrtn
        Rsav(LENRLS+5+5) = me%dlpk%rsqrtn

        Isav(1:LENILS) = return_dls1_int(me)

        Isav(LENILS+1) = me%dls%newt
        Isav(LENILS+2) = me%dls%nsfi
        Isav(LENILS+3) = me%dls%nslj
        Isav(LENILS+4) = me%dls%njev
        ioff = LENILS + 2

        Isav(ioff+1) = me%dlsr%lg0
        Isav(ioff+2) = me%dlsr%lg1
        Isav(ioff+3) = me%dlsr%lgx
        Isav(ioff+4) = me%dlsr%imax
        Isav(ioff+5) = me%dlsr%last
        Isav(ioff+6) = me%dlsr%irfnd
        Isav(ioff+7) = me%dlsr%itaskc
        Isav(ioff+8) = me%dlsr%ngc
        Isav(ioff+9) = me%dlsr%nge

        ioff = ioff + 9

        Isav(ioff+1) = me%dlpk%jpre
        Isav(ioff+2) = me%dlpk%jacflg
        Isav(ioff+3) = me%dlpk%locwp
        Isav(ioff+4) = me%dlpk%lociwp
        Isav(ioff+5) = me%dlpk%lsavx
        Isav(ioff+6) = me%dlpk%kmp
        Isav(ioff+7) = me%dlpk%maxl
        Isav(ioff+8) = me%dlpk%mnewt
        Isav(ioff+9) = me%dlpk%nni
        Isav(ioff+10) = me%dlpk%nli
        Isav(ioff+11) = me%dlpk%nps
        Isav(ioff+12) = me%dlpk%ncfn
        Isav(ioff+13) = me%dlpk%ncfl

    case (2)
        call set_dls1_real(me,Rsav(1:LENRLS))

        me%dls%stifr = Rsav(LENRLS+1)

        me%dlsr%alpha  =  Rsav(LENRLS+1+1)
        me%dlsr%x2     =  Rsav(LENRLS+2+1)
        me%dlsr%t0     =  Rsav(LENRLS+3+1)
        me%dlsr%tlast  =  Rsav(LENRLS+4+1)
        me%dlsr%toutc  =  Rsav(LENRLS+5+1)

        me%dlpk%delt    =  Rsav(LENRLS+5+2)
        me%dlpk%epcon   =  Rsav(LENRLS+5+3)
        me%dlpk%sqrtn   =  Rsav(LENRLS+5+4)
        me%dlpk%rsqrtn  =  Rsav(LENRLS+5+5)

        call set_dls1_int(me,Isav(1:LENILS))

        me%dls%newt = Isav(LENILS+1)
        me%dls%nsfi = Isav(LENILS+2)
        me%dls%nslj = Isav(LENILS+3)
        me%dls%njev = Isav(LENILS+4)

        ioff = LENILS + 2

        me%dlsr%lg0     =  Isav(ioff+1)
        me%dlsr%lg1     =  Isav(ioff+2)
        me%dlsr%lgx     =  Isav(ioff+3)
        me%dlsr%imax    =  Isav(ioff+4)
        me%dlsr%last    =  Isav(ioff+5)
        me%dlsr%irfnd   =  Isav(ioff+6)
        me%dlsr%itaskc  =  Isav(ioff+7)
        me%dlsr%ngc     =  Isav(ioff+8)
        me%dlsr%nge     =  Isav(ioff+9)

        ioff = ioff + 9

        me%dlpk%jpre    =  Isav(ioff+1)
        me%dlpk%jacflg  =  Isav(ioff+2)
        me%dlpk%locwp   =  Isav(ioff+3)
        me%dlpk%lociwp  =  Isav(ioff+4)
        me%dlpk%lsavx   =  Isav(ioff+5)
        me%dlpk%kmp     =  Isav(ioff+6)
        me%dlpk%maxl    =  Isav(ioff+7)
        me%dlpk%mnewt   =  Isav(ioff+8)
        me%dlpk%nni     =  Isav(ioff+9)
        me%dlpk%nli     =  Isav(ioff+10)
        me%dlpk%nps     =  Isav(ioff+11)
        me%dlpk%ncfn    =  Isav(ioff+12)
        me%dlpk%ncfl    =  Isav(ioff+13)

    case default

        write (*,*) '<ERROR>*dsrckr* unknown value for JOB=', Job
        stop 1

    endselect

end subroutine dsrckr

!-----------------------------------------------------------------------
!>
!! This routine saves or restores (depending on JOB) the contents of
!! the Common blocks DLS001, type(DLSA01)::DLSA, which are used
!! internally by one or more ODEPACK solvers.
!!
recursive subroutine dsrcma(me,Rsav,Isav,Job)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer,parameter                   ::  LENRLS = 218 , LENILS = 37
    !
    real(wp),intent(inout) :: Rsav(*) !! real array of length 240 or more.
    integer,intent(inout)  :: Isav(*) !! integer array of length 46 or more.
    integer,intent(in)     :: Job     !! flag indicating to save or restore the Common blocks:
                                      !!
                                      !!        JOB  = 1 if Common is to be saved (written to RSAV/ISAV)
                                      !!        JOB  = 2 if Common is to be restored (read from RSAV/ISAV)
                                      !!
                                      !! A call with JOB = 2 presumes a prior call with JOB = 1.
    !
    select case (Job)
    case (1)

        Rsav(1:LENRLS) = return_dls1_real(me)

        Rsav(LENRLS+1)             =  me%dlsa%tsw
        Rsav(LENRLS+2:LENRLS+13)   =  me%dlsa%cm1(1:12)
        Rsav(LENRLS+14:LENRLS+18)  =  me%dlsa%cm2(1:5)
        Rsav(LENRLS+19)            =  me%dlsa%pdest
        Rsav(LENRLS+20)            =  me%dlsa%pdlast
        Rsav(LENRLS+21)            =  me%dlsa%ratio
        Rsav(LENRLS+22)            =  me%dlsa%pdnorm

        Isav(1:LENILS) = return_dls1_int(me)

        Isav(LENILS+1) = me%dlsa%insufr
        Isav(LENILS+2) = me%dlsa%insufi
        Isav(LENILS+3) = me%dlsa%ixpr
        Isav(LENILS+4) = me%dlsa%icount
        Isav(LENILS+5) = me%dlsa%irflag
        Isav(LENILS+6) = me%dlsa%jtyp
        Isav(LENILS+7) = me%dlsa%mused
        Isav(LENILS+8) = me%dlsa%mxordn
        Isav(LENILS+9) = me%dlsa%mxords

    case (2)

        call set_dls1_real(me,Rsav(1:LENRLS))

        me%dlsa%tsw        =  Rsav(LENRLS+1)
        me%dlsa%cm1(1:12)  =  Rsav(LENRLS+2:LENRLS+13)
        me%dlsa%cm2(1:5)   =  Rsav(LENRLS+14:LENRLS+18)
        me%dlsa%pdest      =  Rsav(LENRLS+19)
        me%dlsa%pdlast     =  Rsav(LENRLS+20)
        me%dlsa%ratio      =  Rsav(LENRLS+21)
        me%dlsa%pdnorm     =  Rsav(LENRLS+22)

        call set_dls1_int(me,Isav(1:LENILS))

        me%dlsa%insufr  =  Isav(LENILS+1)
        me%dlsa%insufi  =  Isav(LENILS+2)
        me%dlsa%ixpr    =  Isav(LENILS+3)
        me%dlsa%icount  =  Isav(LENILS+4)
        me%dlsa%irflag  =  Isav(LENILS+5)
        me%dlsa%jtyp    =  Isav(LENILS+6)
        me%dlsa%mused   =  Isav(LENILS+7)
        me%dlsa%mxordn  =  Isav(LENILS+8)
        me%dlsa%mxords  =  Isav(LENILS+9)

    case default

        write (*,*) '<ERROR>*dsrcma* unknown value for JOB=' , Job
        stop 1

    endselect

end subroutine dsrcma

!-----------------------------------------------------------------------
!>
!! This routine saves or restores (depending on JOB) the contents of
!! the Common blocks DLS001, DLSS01, which are used
!! internally by one or more ODEPACK solvers.
!!
recursive subroutine dsrcms (me,rsav, isav, job)
    class(odepack_class), intent(inout) :: me      !! the solver state
    real(wp),intent(inout)              :: Rsav(*) !! real array of length 224 or more.
    integer,intent(inout)               :: Isav(*) !! integer array of length 71 or more.
    integer,intent(in)                  :: Job     !! flag indicating to save or restore the Common blocks:
                                                   !!
                                                   !!        JOB  = 1 if Common is to be saved (written to RSAV/ISAV)
                                                   !!        JOB  = 2 if Common is to be restored (read from RSAV/ISAV)
                                                   !!
                                                   !! A call with JOB = 2 presumes a prior call with JOB = 1.

    integer,parameter ::  lenils = 37, lenrls = 218

    select case (job)

    case (1)

        rsav(1:lenrls) = return_dls1_real(me)

        rsav( 1 + lenrls) = me%dlss%con0
        rsav( 2 + lenrls) = me%dlss%conmin
        rsav( 3 + lenrls) = me%dlss%ccmxj
        rsav( 4 + lenrls) = me%dlss%psmall
        rsav( 5 + lenrls) = me%dlss%rbig
        rsav( 6 + lenrls) = me%dlss%seth

        isav(1:lenils) = return_dls1_int(me)

        isav( 1 + lenils) = me%dlss%iplost
        isav( 2 + lenils) = me%dlss%iesp
        ! (the integer work space, which the original kept in RWORK)
        if (allocated(me%dlss%iwk)) then
            me%dlss%iwk_sav = me%dlss%iwk
        else if (allocated(me%dlss%iwk_sav)) then
            deallocate (me%dlss%iwk_sav)
        end if
        isav( 3 + lenils) = me%dlss%istatc
        isav( 4 + lenils) = me%dlss%iys
        isav( 5 + lenils) = me%dlss%iba
        isav( 6 + lenils) = me%dlss%ibian
        isav( 7 + lenils) = me%dlss%ibjan
        isav( 8 + lenils) = me%dlss%ibjgp
        isav( 9 + lenils) = me%dlss%ipian
        isav(10 + lenils) = me%dlss%ipjan
        isav(11 + lenils) = me%dlss%ipjgp
        isav(12 + lenils) = me%dlss%ipigp
        isav(13 + lenils) = me%dlss%ipr
        isav(14 + lenils) = me%dlss%ipc
        isav(15 + lenils) = me%dlss%ipic
        isav(16 + lenils) = me%dlss%ipisp
        isav(17 + lenils) = me%dlss%iprsp
        isav(18 + lenils) = me%dlss%ipa
        isav(19 + lenils) = me%dlss%lenyh
        isav(20 + lenils) = me%dlss%lenyhm
        isav(21 + lenils) = me%dlss%lenwk
        isav(22 + lenils) = me%dlss%lreq
        isav(23 + lenils) = me%dlss%lrat
        isav(24 + lenils) = me%dlss%lrest
        isav(25 + lenils) = me%dlss%lwmin
        isav(26 + lenils) = me%dlss%moss
        isav(27 + lenils) = me%dlss%msbj
        isav(28 + lenils) = me%dlss%nslj
        isav(29 + lenils) = me%dlss%ngp
        isav(30 + lenils) = me%dlss%nlu
        isav(31 + lenils) = me%dlss%nnz
        isav(32 + lenils) = me%dlss%nsp
        isav(33 + lenils) = me%dlss%nzl
        isav(34 + lenils) = me%dlss%nzu

    case (2)
        call set_dls1_real(me,rsav(1:lenrls))

        me%dlss%con0    =  rsav( 1 + lenrls)
        me%dlss%conmin  =  rsav( 2 + lenrls)
        me%dlss%ccmxj   =  rsav( 3 + lenrls)
        me%dlss%psmall  =  rsav( 4 + lenrls)
        me%dlss%rbig    =  rsav( 5 + lenrls)
        me%dlss%seth    =  rsav( 6 + lenrls)

        call set_dls1_int(me,isav(1:lenils))

        me%dlss%iplost  =  isav( 1 + lenils)
        me%dlss%iesp    =  isav( 2 + lenils)
        me%dlss%istatc  =  isav( 3 + lenils)
        me%dlss%iys     =  isav( 4 + lenils)
        me%dlss%iba     =  isav( 5 + lenils)
        me%dlss%ibian   =  isav( 6 + lenils)
        me%dlss%ibjan   =  isav( 7 + lenils)
        me%dlss%ibjgp   =  isav( 8 + lenils)
        me%dlss%ipian   =  isav( 9 + lenils)
        me%dlss%ipjan   =  isav(10 + lenils)
        me%dlss%ipjgp   =  isav(11 + lenils)
        me%dlss%ipigp   =  isav(12 + lenils)
        me%dlss%ipr     =  isav(13 + lenils)
        me%dlss%ipc     =  isav(14 + lenils)
        me%dlss%ipic    =  isav(15 + lenils)
        me%dlss%ipisp   =  isav(16 + lenils)
        me%dlss%iprsp   =  isav(17 + lenils)
        me%dlss%ipa     =  isav(18 + lenils)
        me%dlss%lenyh   =  isav(19 + lenils)
        me%dlss%lenyhm  =  isav(20 + lenils)
        me%dlss%lenwk   =  isav(21 + lenils)
        me%dlss%lreq    =  isav(22 + lenils)
        me%dlss%lrat    =  isav(23 + lenils)
        me%dlss%lrest   =  isav(24 + lenils)
        me%dlss%lwmin   =  isav(25 + lenils)
        me%dlss%moss    =  isav(26 + lenils)
        me%dlss%msbj    =  isav(27 + lenils)
        me%dlss%nslj    =  isav(28 + lenils)
        me%dlss%ngp     =  isav(29 + lenils)
        me%dlss%nlu     =  isav(30 + lenils)
        me%dlss%nnz     =  isav(31 + lenils)
        me%dlss%nsp     =  isav(32 + lenils)
        me%dlss%nzl     =  isav(33 + lenils)
        me%dlss%nzu     =  isav(34 + lenils)
        if (allocated(me%dlss%iwk_sav)) then
            me%dlss%iwk = me%dlss%iwk_sav
        else if (allocated(me%dlss%iwk)) then
            deallocate (me%dlss%iwk)
        end if
    case default

        write(*,*)'<ERROR>*dsrcms* unknown value for JOB=',job
        stop 1

    end select
end subroutine dsrcms

!-----------------------------------------------------------------------
!>
!! Save/restore ODEPACK COMMON blocks.
!!
!!### DESCRIPTION
!!  This routine saves or restores (depending on JOB) the contents of
!!  the internal types used to store the current state
!!  by one (or more) of the ODEPACK solvers.
!!
!-----------------------------------------------------------------------
! ### BEGIN PROLOGUE  DSRCOM
! ### SUBSIDIARY
! ### PURPOSE  Save/restore ODEPACK COMMON blocks.
! ### TYPE      DOUBLE PRECISION (SSRCOM-S, DSRCOM-D)
! ### AUTHOR  Hindmarsh, Alan C., (LLNL)
! ### DESCRIPTION
! ### SEE ALSO  DLSODE
! ### ROUTINES CALLED  (NONE)
! ### COMMON BLOCKS    DLS001
! ### REVISION HISTORY  (YYMMDD)
!     19791129  DATE WRITTEN
!     19890501  Modified prologue to SLATEC/LDOC format.  (FNF)
!     19890503  Minor cosmetic changes.  (FNF)
!     19921116  Deleted treatment of block /EH0001/.  (ACH)
!     19930801  Reduced Common block length by 2.  (ACH)
!     19930809  Renamed to allow single/double precision versions. (ACH)
!     20010418  Reduced Common block length by 209+12. (ACH)
!     20031105  Restored 'own' variables to Common block /DLS001/, to
!               enable interrupt/restart feature. (ACH)
!     20031112  Added SAVE statement for data-loaded constants.
! ### END PROLOGUE  DSRCOM
recursive subroutine dsrcom (me,rsav, isav, job)
    class(odepack_class), intent(inout) :: me      !! the solver state
    real(wp), intent(inout)             :: Rsav(*) !! real array of length 218 or more.
    integer, intent(inout)              :: Isav(*) !! integer array of length 37 or more.
    integer,intent(in)                  :: Job     !! flag indicating to save or restore the COMMON blocks:
                                                   !!
                                                   !!        JOB  = 1 if COMMON is to be saved (written to RSAV/ISAV)
                                                   !!        JOB  = 2 if COMMON is to be restored (read from RSAV/ISAV)
                                                   !!
                                                   !! A call with JOB = 2 presumes a prior call with JOB = 1.

    integer,parameter :: lenils = 37, lenrls = 218

    select case (job)

    case (1)

        rsav(1:lenrls) = return_dls1_real(me)
        isav(1:lenils) = return_dls1_int(me)

    case (2)

        call set_dls1_real(me,rsav(1:lenrls))
        call set_dls1_int(me,isav(1:lenils))

    case default

        write(*,*)'<ERROR>*dsrcom* unknown JOB value=',job
        stop 1

    end select
end subroutine dsrcom

!-----------------------------------------------------------------------
!>
!! This routine saves or restores (depending on JOB) the contents of
!! the internal types used internally by the DLSODPK solver.
!!
recursive subroutine dsrcpk (me,rsav, isav, job)

    class(odepack_class), intent(inout) :: me      !! the solver state
    real(wp), intent(inout)             :: Rsav(*) !! real array of length 222 or more.
    integer, intent(inout)              :: Isav(*) !! integer array of length 50 or more.
    integer,intent(in)                  :: Job     !! flag indicating to save or restore the Common blocks:
                                                   !!
                                                   !!        JOB  = 1 if Common is to be saved (written to RSAV/ISAV)
                                                   !!        JOB  = 2 if Common is to be restored (read from RSAV/ISAV)
                                                   !!
                                                   !! A call with JOB = 2 presumes a prior call with JOB = 1.

    integer,parameter :: lenils = 37, lenrls = 218

    select case (job)
    case (1)

        rsav(1:lenrls) = return_dls1_real(me)

        rsav(lenrls+1)   =  me%dlpk%delt
        rsav(lenrls+2)   =  me%dlpk%epcon
        rsav(lenrls+3)   =  me%dlpk%sqrtn
        rsav(lenrls+4)   =  me%dlpk%rsqrtn

        isav(1:lenils) = return_dls1_int(me)

        isav(lenils+1)   =  me%dlpk%jpre
        isav(lenils+2)   =  me%dlpk%jacflg
        isav(lenils+3)   =  me%dlpk%locwp
        isav(lenils+4)   =  me%dlpk%lociwp
        isav(lenils+5)   =  me%dlpk%lsavx
        isav(lenils+6)   =  me%dlpk%kmp
        isav(lenils+7)   =  me%dlpk%maxl
        isav(lenils+8)   =  me%dlpk%mnewt
        isav(lenils+9)   =  me%dlpk%nni
        isav(lenils+10)  =  me%dlpk%nli
        isav(lenils+11)  =  me%dlpk%nps
        isav(lenils+12)  =  me%dlpk%ncfn
        isav(lenils+13)  =  me%dlpk%ncfl

    case (2)

        call set_dls1_real(me,rsav(1:lenrls))

        me%dlpk%delt    =  rsav(lenrls+1)
        me%dlpk%epcon   =  rsav(lenrls+2)
        me%dlpk%sqrtn   =  rsav(lenrls+3)
        me%dlpk%rsqrtn  =  rsav(lenrls+4)

        call set_dls1_int(me,isav(1:lenils))

        me%dlpk%jpre    =  isav(lenils+1)
        me%dlpk%jacflg  =  isav(lenils+2)
        me%dlpk%locwp   =  isav(lenils+3)
        me%dlpk%lociwp  =  isav(lenils+4)
        me%dlpk%lsavx   =  isav(lenils+5)
        me%dlpk%kmp     =  isav(lenils+6)
        me%dlpk%maxl    =  isav(lenils+7)
        me%dlpk%mnewt   =  isav(lenils+8)
        me%dlpk%nni     =  isav(lenils+9)
        me%dlpk%nli     =  isav(lenils+10)
        me%dlpk%nps     =  isav(lenils+11)
        me%dlpk%ncfn    =  isav(lenils+12)
        me%dlpk%ncfl    =  isav(lenils+13)

    case default

        write (*,*) '<ERROR>*dsrcpk* unknown value for JOB=', Job
        stop 1

    end select

end subroutine dsrcpk


!-----------------------------------------------------------------------
!> Call the user routine with interface ode_f (by default: the stored routine, user_<interface>).
recursive subroutine call_ode_f(me, neq, t, y, ydot)
    class(odepack_class), intent(inout) :: me     !! the solver state
    integer                             :: neq(*) !! the number of equations, in neq(1) (an array: it may carry
                                                  !! user data)
    real(wp)                  :: t       !! the value of the independent variable
    real(wp)                  :: y(*)    !! the current values of the dependent variables
    real(wp)                  :: ydot(*) !! on return, dy/dt = f(t,y)
    procedure(ode_f), pointer :: routine
    routine => me%user_ode_f   ! (gfortran: not called through the component)
    call routine(neq, t, y, ydot)
end subroutine call_ode_f

!-----------------------------------------------------------------------
!> Call the user routine with interface ode_jac (by default: the stored routine, user_<interface>).
recursive subroutine call_ode_jac(me, neq, t, y, ml, mu, pd, nrowpd)
    class(odepack_class), intent(inout) :: me     !! the solver state
    integer                             :: neq(*) !! the number of equations, in neq(1) (an array: it may carry
                                                  !! user data)
    integer  :: ml           !! the lower half-bandwidth (a banded matrix)
    integer  :: mu           !! the upper half-bandwidth (a banded matrix)
    integer  :: nrowpd       !! the leading dimension of pd
    real(wp) :: t            !! the value of the independent variable
    real(wp) :: y(*)         !! the current values of the dependent variables
    real(wp) :: pd(nrowpd,*) !! on return, the Jacobian df/dy, full or banded (it is zero on
                             !! entry)
    procedure(ode_jac), pointer :: routine
    routine => me%user_ode_jac   ! (gfortran: not called through the component)
    call routine(neq, t, y, ml, mu, pd, nrowpd)
end subroutine call_ode_jac

!-----------------------------------------------------------------------
!> Call the user routine with interface lsodes_jac (by default: the stored routine, user_<interface>).
recursive subroutine call_lsodes_jac(me, neq, t, y, j, ian, jan, pdj)
    class(odepack_class), intent(inout) :: me     !! the solver state
    integer                             :: neq(*) !! the number of equations, in neq(1) (an array: it may carry
                                                  !! user data)
    integer                        :: j      !! the column of df/dy wanted
    integer                        :: ian(*) !! the structure of df/dy: the start of each column in jan
    integer                        :: jan(*) !! the structure of df/dy: the row indices of the nonzeros
    real(wp)                       :: t      !! the value of the independent variable
    real(wp)                       :: y(*)   !! the current values of the dependent variables
    real(wp)                       :: pdj(*) !! on return, column j of df/dy (it is zero on entry)
    procedure(lsodes_jac), pointer :: routine
    routine => me%user_lsodes_jac   ! (gfortran: not called through the component)
    call routine(neq, t, y, j, ian, jan, pdj)
end subroutine call_lsodes_jac

!-----------------------------------------------------------------------
!> Call the user routine with interface ode_res (by default: the stored routine, user_<interface>).
recursive subroutine call_ode_res(me, neq, t, y, s, r, ires)
    class(odepack_class), intent(inout) :: me     !! the solver state
    integer                             :: neq(*) !! the number of equations, in neq(1) (an array: it may carry
                                                  !! user data)
    integer :: ires                            !! on input, 1 (the full residual is needed) or -1 (only for
                                               !! dr/dy); on output, unchanged, or 2 (return now) or 3 (an
                                               !! error, such as an illegal y: a smaller step is tried)
    real(wp)                    :: t    !! the value of the independent variable
    real(wp)                    :: y(*) !! the current values of the dependent variables
    real(wp)                    :: s(*) !! the vector s in r = g(t,y) - A(t,y)*s
    real(wp)                    :: r(*) !! on return, the residual r = g(t,y) - A(t,y)*s
    procedure(ode_res), pointer :: routine
    routine => me%user_ode_res   ! (gfortran: not called through the component)
    call routine(neq, t, y, s, r, ires)
end subroutine call_ode_res

!-----------------------------------------------------------------------
!> Call the user routine with interface lsodi_adda (by default: the stored routine, user_<interface>).
recursive subroutine call_lsodi_adda(me, neq, t, y, ml, mu, p, nrowp)
    class(odepack_class), intent(inout) :: me     !! the solver state
    integer                             :: neq(*) !! the number of equations, in neq(1) (an array: it may carry
                                                  !! user data)
    integer                        :: ml         !! the lower half-bandwidth (a banded matrix)
    integer                        :: mu         !! the upper half-bandwidth (a banded matrix)
    integer                        :: nrowp      !! the leading dimension of p
    real(wp)                       :: t          !! the value of the independent variable
    real(wp)                       :: y(*)       !! the current values of the dependent variables
    real(wp)                       :: p(nrowp,*) !! the matrix, full or banded, to which A(t,y) is added
    procedure(lsodi_adda), pointer :: routine
    routine => me%user_lsodi_adda   ! (gfortran: not called through the component)
    call routine(neq, t, y, ml, mu, p, nrowp)
end subroutine call_lsodi_adda

!-----------------------------------------------------------------------
!> Call the user routine with interface lsodi_jac (by default: the stored routine, user_<interface>).
recursive subroutine call_lsodi_jac(me, neq, t, y, s, ml, mu, p, nrowp)
    class(odepack_class), intent(inout) :: me     !! the solver state
    integer                             :: neq(*) !! the number of equations, in neq(1) (an array: it may carry
                                                  !! user data)
    integer                       :: ml         !! the lower half-bandwidth (a banded matrix)
    integer                       :: mu         !! the upper half-bandwidth (a banded matrix)
    integer                       :: nrowp      !! the leading dimension of p
    real(wp)                      :: t          !! the value of the independent variable
    real(wp)                      :: y(*)       !! the current values of the dependent variables
    real(wp)                      :: s(*)       !! the vector s in r = g(t,y) - A(t,y)*s
    real(wp)                      :: p(nrowp,*) !! on return, dr/dy, full or banded (it is zero on entry)
    procedure(lsodi_jac), pointer :: routine
    routine => me%user_lsodi_jac   ! (gfortran: not called through the component)
    call routine(neq, t, y, s, ml, mu, p, nrowp)
end subroutine call_lsodi_jac

!-----------------------------------------------------------------------
!> Call the user routine with interface lsoibt_adda (by default: the stored routine, user_<interface>).
recursive subroutine call_lsoibt_adda(me, neq, t, y, mb, nb, pa, pb, pc)
    class(odepack_class), intent(inout) :: me     !! the solver state
    integer                             :: neq(*) !! the number of equations, in neq(1) (an array: it may carry
                                                  !! user data)
    integer                         :: mb    !! the order of the blocks
    integer                         :: nb    !! the number of block rows
    real(wp)                        :: t     !! the value of the independent variable
    real(wp)                        :: y(*)  !! the current values of the dependent variables
    real(wp)                        :: pa(*) !! the diagonal blocks, to which those of A(t,y) are added
    real(wp)                        :: pb(*) !! the superdiagonal blocks, to which those of A(t,y) are added
    real(wp)                        :: pc(*) !! the subdiagonal blocks, to which those of A(t,y) are added
    procedure(lsoibt_adda), pointer :: routine
    routine => me%user_lsoibt_adda   ! (gfortran: not called through the component)
    call routine(neq, t, y, mb, nb, pa, pb, pc)
end subroutine call_lsoibt_adda

!-----------------------------------------------------------------------
!> Call the user routine with interface lsoibt_jac (by default: the stored routine, user_<interface>).
recursive subroutine call_lsoibt_jac(me, neq, t, y, s, mb, nb, pa, pb, pc)
    class(odepack_class), intent(inout) :: me     !! the solver state
    integer                             :: neq(*) !! the number of equations, in neq(1) (an array: it may carry
                                                  !! user data)
    integer                        :: mb    !! the order of the blocks
    integer                        :: nb    !! the number of block rows
    real(wp)                       :: t     !! the value of the independent variable
    real(wp)                       :: y(*)  !! the current values of the dependent variables
    real(wp)                       :: s(*)  !! the vector s in r = g(t,y) - A(t,y)*s
    real(wp)                       :: pa(*) !! on return, the diagonal blocks of dr/dy (zero on entry)
    real(wp)                       :: pb(*) !! on return, the superdiagonal blocks of dr/dy (zero on entry)
    real(wp)                       :: pc(*) !! on return, the subdiagonal blocks of dr/dy (zero on entry)
    procedure(lsoibt_jac), pointer :: routine
    routine => me%user_lsoibt_jac   ! (gfortran: not called through the component)
    call routine(neq, t, y, s, mb, nb, pa, pb, pc)
end subroutine call_lsoibt_jac

!-----------------------------------------------------------------------
!> Call the user routine with interface lsodis_adda (by default: the stored routine, user_<interface>).
recursive subroutine call_lsodis_adda(me, neq, t, y, j, ia, ja, p)
    class(odepack_class), intent(inout) :: me     !! the solver state
    integer                             :: neq(*) !! the number of equations, in neq(1) (an array: it may carry
                                                  !! user data)
    integer                         :: j     !! the column of A wanted
    integer                         :: ia(*) !! the structure of the matrix: the start of each column in ja
    integer                         :: ja(*) !! the structure of the matrix: the row indices of the nonzeros
    real(wp)                        :: t     !! the value of the independent variable
    real(wp)                        :: y(*)  !! the current values of the dependent variables
    real(wp)                        :: p(*)  !! column j of the matrix, to which column j of A(t,y) is added
    procedure(lsodis_adda), pointer :: routine
    routine => me%user_lsodis_adda   ! (gfortran: not called through the component)
    call routine(neq, t, y, j, ia, ja, p)
end subroutine call_lsodis_adda

!-----------------------------------------------------------------------
!> Call the user routine with interface lsodis_jac (by default: the stored routine, user_<interface>).
recursive subroutine call_lsodis_jac(me, neq, t, y, s, j, ia, ja, pdj)
    class(odepack_class), intent(inout) :: me     !! the solver state
    integer                             :: neq(*) !! the number of equations, in neq(1) (an array: it may carry
                                                  !! user data)
    integer                        :: j      !! the column of dr/dy wanted
    integer                        :: ia(*)  !! the structure of the matrix: the start of each column in ja
    integer                        :: ja(*)  !! the structure of the matrix: the row indices of the nonzeros
    real(wp)                       :: t      !! the value of the independent variable
    real(wp)                       :: y(*)   !! the current values of the dependent variables
    real(wp)                       :: s(*)   !! the vector s in r = g(t,y) - A(t,y)*s
    real(wp)                       :: pdj(*) !! on return, column j of dr/dy (it is zero on entry)
    procedure(lsodis_jac), pointer :: routine
    routine => me%user_lsodis_jac   ! (gfortran: not called through the component)
    call routine(neq, t, y, s, j, ia, ja, pdj)
end subroutine call_lsodis_jac

!-----------------------------------------------------------------------
!> Call the user routine with interface ode_g (by default: the stored routine, user_<interface>).
recursive subroutine call_ode_g(me, neq, t, y, ng, gout)
    class(odepack_class), intent(inout) :: me     !! the solver state
    integer                             :: neq(*) !! the number of equations, in neq(1) (an array: it may carry
                                                  !! user data)
    integer                   :: ng      !! the number of root functions
    real(wp)                  :: t       !! the value of the independent variable
    real(wp)                  :: y(*)    !! the current values of the dependent variables
    real(wp)                  :: gout(*) !! on return, the values of the root functions g(t,y)
    procedure(ode_g), pointer :: routine
    routine => me%user_ode_g   ! (gfortran: not called through the component)
    call routine(neq, t, y, ng, gout)
end subroutine call_ode_g

!-----------------------------------------------------------------------
!> Call the user routine with interface lsodpk_jac (by default: the stored routine, user_<interface>).
recursive subroutine call_lsodpk_jac(me, neq, t, y, ysv, rewt, fty, v, hl0, wpre, iwp, ier)
    class(odepack_class), intent(inout) :: me     !! the solver state
    integer                             :: neq(*) !! the number of equations, in neq(1) (an array: it may carry
                                                  !! user data)
    integer :: iwp(*) !! the integer work space of the preconditioner
    integer :: ier    !! on return, 0 if successful, nonzero if not (a smaller step is
                      !! then tried)
    real(wp)                       :: t       !! the value of the independent variable
    real(wp)                       :: y(*)    !! the current values of the dependent variables
    real(wp)                       :: ysv(*)  !! also the current value of y
    real(wp)                       :: rewt(*) !! the reciprocal error weights
    real(wp)                       :: fty(*)  !! the current value of f(t,y)
    real(wp)                       :: v(*)    !! work space of length NEQ
    real(wp)                       :: hl0     !! the current value of the scalar in identity - HL0 * (df/dy)
    real(wp)                       :: wpre(*) !! the real work space of the preconditioner (WP)
    procedure(lsodpk_jac), pointer :: routine
    routine => me%user_lsodpk_jac   ! (gfortran: not called through the component)
    call routine(me%user_ode_f, neq, t, y, ysv, rewt, fty, v, hl0, wpre, iwp, ier)
end subroutine call_lsodpk_jac

!-----------------------------------------------------------------------
!> Call the user routine with interface lsodkr_jac (by default: the stored routine, user_<interface>).
recursive subroutine call_lsodkr_jac(me, neq, t, y, ysv, rewt, fty, v, hl0, jok, wpre, iwp, ier)
    class(odepack_class), intent(inout) :: me     !! the solver state
    integer                             :: neq(*) !! the number of equations, in neq(1) (an array: it may carry
                                                  !! user data)
    integer :: jok                             !! 1, the saved Jacobian data may be used; -1, they
                                               !! must be evaluated again
    integer :: iwp(*) !! the integer work space of the preconditioner
    integer :: ier    !! on return, 0 if successful, nonzero if not (a smaller step is
                      !! then tried)
    real(wp)                       :: t       !! the value of the independent variable
    real(wp)                       :: y(*)    !! the current values of the dependent variables
    real(wp)                       :: ysv(*)  !! also the current value of y
    real(wp)                       :: rewt(*) !! the reciprocal error weights
    real(wp)                       :: fty(*)  !! the current value of f(t,y)
    real(wp)                       :: v(*)    !! work space of length NEQ
    real(wp)                       :: hl0     !! the current value of the scalar in identity - HL0 * (df/dy)
    real(wp)                       :: wpre(*) !! the real work space of the preconditioner (WP)
    procedure(lsodkr_jac), pointer :: routine
    routine => me%user_lsodkr_jac   ! (gfortran: not called through the component)
    call routine(me%user_ode_f, neq, t, y, ysv, rewt, fty, v, hl0, jok, wpre, iwp, ier)
end subroutine call_lsodkr_jac

!-----------------------------------------------------------------------
!> Call the user routine with interface krylov_psol (by default: the stored routine, user_<interface>).
recursive subroutine call_krylov_psol(me, neq, t, y, fty, wk, hl0, wpre, iwp, b, lr, ier)
    class(odepack_class), intent(inout) :: me     !! the solver state
    integer                             :: neq(*) !! the number of equations, in neq(1) (an array: it may carry
                                                  !! user data)
    integer :: iwp(*) !! the integer work space of the preconditioner
    integer :: lr     !! which preconditioner: P1 (1), P2 (2), P (3: PCG and PCGS),
                      !! or none (0: no Krylov iteration)
    integer :: ier                             !! on return, 0 if successful, > 0 for a recoverable error (the
                                               !! step is retried), < 0 for an unrecoverable one (the
                                               !! integration stops)
    real(wp) :: t       !! the value of the independent variable
    real(wp) :: y(*)    !! the current values of the dependent variables
    real(wp) :: fty(*)  !! the current value of f(t,y)
    real(wp) :: wk(*)   !! work space of length NEQ
    real(wp) :: hl0     !! the current value of the scalar in identity - HL0 * (df/dy)
    real(wp) :: wpre(*) !! the real work space of the preconditioner (WP)
    real(wp) :: b(*)    !! on input, the right-hand side vector; on return, the solution
                        !! of P x = b
    procedure(krylov_psol), pointer :: routine
    routine => me%user_krylov_psol   ! (gfortran: not called through the component)
    call routine(neq, t, y, fty, wk, hl0, wpre, iwp, b, lr, ier)
end subroutine call_krylov_psol

!-----------------------------------------------------------------------
!> The integer work space of the sparse solvers, with at least n elements
!! (the contents kept, new elements 0), moved out of the solver state for a
!! call (as an argument next to me, it must not stay in me). give_iwk puts
!! it back.
subroutine take_iwk(me, n, iwk)
    class(odepack_class), intent(inout) :: me     !! the solver state
    integer, intent(in)                 :: n      !! the least number of elements
    integer, allocatable, intent(out)   :: iwk(:) !! the integer work space
    integer, allocatable                :: tmp(:)
    if (.not. allocated(me%dlss%iwk)) allocate (me%dlss%iwk(0))
    if (size(me%dlss%iwk) < n) then
        allocate (tmp(n), source=0)
        tmp(1:size(me%dlss%iwk)) = me%dlss%iwk
        call move_alloc(tmp, me%dlss%iwk)
    end if
    call move_alloc(me%dlss%iwk, iwk)
end subroutine take_iwk

!-----------------------------------------------------------------------
!> Shrink the integer work space to n elements (after the preprocessing,
!! which needs all the space there is, the rest of the solution needs only
!! LRAT*LENWK).
subroutine trim_iwk(me, n)
    class(odepack_class), intent(inout) :: me !! the solver state
    integer, intent(in)                 :: n  !! the number of elements to keep
    integer, allocatable                :: tmp(:)
    if (.not. allocated(me%dlss%iwk)) return
    if (size(me%dlss%iwk) <= n) return
    tmp = me%dlss%iwk(1:n)
    call move_alloc(tmp, me%dlss%iwk)
end subroutine trim_iwk

!-----------------------------------------------------------------------
!> Put the integer work space back (after take_iwk).
subroutine give_iwk(me, iwk)
    class(odepack_class), intent(inout) :: me     !! the solver state
    integer, allocatable, intent(inout) :: iwk(:) !! the integer work space (deallocated on return)
    call move_alloc(iwk, me%dlss%iwk)
end subroutine give_iwk

!-----------------------------------------------------------------------
!> Record a message (and print it, if mesflg /= 0): the text of Msg,
!! followed by the integer values I1, I2 (Ni of them) and the real values R1,
!! R2 (Nr of them), as XERRWD printed them. (The program is never stopped:
!! with Level = 2, XERRWD stopped it.)
recursive subroutine xerrwd(me, Msg, Nmes, Nerr, Level, Ni, I1, I2, Nr, R1, R2)
    class(odepack_class), intent(inout) :: me    !! the solver state
    character(len=*), intent(in)        :: Msg   !! the message
    integer, intent(in)                 :: Nmes  !! (the length of the message: unused)
    integer, intent(in)                 :: Nerr  !! (the error number: unused)
    integer, intent(in)                 :: Level !! 0, a warning; 1, an error; 2, a fatal error
    integer, intent(in)                 :: Ni    !! the number of integers (0, 1, 2)
    integer, intent(in)                 :: I1    !! the first integer value
    integer, intent(in)                 :: I2    !! the second integer value
    integer, intent(in)                 :: Nr    !! the number of reals (0, 1, 2)
    real(wp), intent(in)                :: R1    !! the first real value
    real(wp), intent(in)                :: R2    !! the second real value
    character(len=100)                  :: line
    call add(' '//Msg)
    if (Ni == 1) then
        write (line, "(6x,'In above message,  I1 =',i10)") I1
        call add(trim(line))
    end if
    if (Ni == 2) then
        write (line, "(6x,'In above message,  I1 =',i10,3x,'I2 =',i10)") I1, I2
        call add(trim(line))
    end if
    if (Nr == 1) then
        write (line, "(6x,'In above message,  R1 =',d21.13)") R1
        call add(trim(line))
    end if
    if (Nr == 2) then
        write (line, "(6x,'In above,  R1 =',d21.13,3x,'R2 =',d21.13)") R1, R2
        call add(trim(line))
    end if
contains
    subroutine add(text)
        !! Record one line of a message (and print it, if MESFLG .ne. 0).
        character(len=*), intent(in) :: text   !! a line of the message
        if (me%mesflg /= 0) write (me%lunit, '(a)') text
        if (allocated(me%message_log)) then
            if (len(me%message_log) > 0) then
                me%message_log = me%message_log//new_line('a')//trim(text)
                return
            end if
        end if
        me%message_log = trim(text)
    end subroutine add
end subroutine xerrwd

!-----------------------------------------------------------------------
!> Forget the messages recorded so far.
subroutine clear_messages(me)
    class(odepack_class), intent(inout) :: me   !! the solver state
    me%message_log = ''
end subroutine clear_messages

end module odepack_state
