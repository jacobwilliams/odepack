!> The internal state of the solvers (formerly COMMON blocks), and the
!! routines that save and restore it (DSRC*).
module odepack_state
implicit none
integer,parameter :: dp=kind(0.0d0)
private
type dls002
   real(kind=dp) :: stifr
   integer       :: newt, nsfi, nslj, njev
end type dls002
type(dls002),public,save :: dls

type dlss01
   real(kind=dp) :: con0, conmin, ccmxj, psmall, rbig, seth
   integer       :: iplost, iesp, istatc, iys, iba, ibian, ibjan, ibjgp, ipian, ipjan, ipjgp, ipigp, ipr, ipc, ipic, ipisp, iprsp
   integer       :: ipa, lenyh, lenyhm, lenwk, lreq, lrat, lrest, lwmin, moss, msbj, nslj, ngp, nlu, nnz, nsp, nzl, nzu
end type dlss01
type(dlss01),public,save :: dlss

type dlsa01
   real(kind=dp) :: tsw, cm1(12), cm2(5), pdest, pdlast, ratio, pdnorm
   integer       :: insufr, insufi, ixpr, icount, irflag, jtyp, mused, mxordn, mxords
end type dlsa01
type(dlsa01),public,save :: dlsa

type dlsr01
   real(kind=dp) :: alpha, x2, t0, tlast, toutc
   integer       :: lg0, lg1, lgx, imax, last, irfnd, itaskc, ngc, nge
end type dlsr01
type(dlsr01),public,save :: dlsr

type dlpk01
   real(kind=dp) :: delt, epcon, sqrtn, rsqrtn
   integer       :: jpre, jacflg, locwp, lociwp, lsavx, kmp, maxl, mnewt, nni, nli, nps, ncfn, ncfl
   end type dlpk01
type(dlpk01),public,save :: dlpk

type dls001
   real(kind=dp) :: conit, crate, el(13), elco(13,12), hold, rmax, tesco(3,12), ccmax, el0, h, hmin, hmxi, hu, rc, tn, uround
   integer       :: init,   mxstep,  mxhnil,  nhnil,  nslast,  nyh,   ialth,   ipup,    lmax,    meo
   integer       :: nqnyh,  nslp,    icf,     ierpj,  iersl,   jcur,  jstart,  kflag,   l,       lyh
   integer       :: lewt,   lacor,   lsavf,   lwm,    liwm,    meth,  miter,   maxord,  maxcor,  msbp
   integer       :: mxncf,  n,       nq,      nst,    nfe,     nje,   nqu
end type dls001
type(dls001),public,save :: dls1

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
contains
function return_dls1_real()
real(kind=dp),allocatable :: return_dls1_real(:)

   return_dls1_real=[ dls1%conit, dls1%crate, dls1%el(:), dls1%elco(:,:), dls1%hold, &
                    & dls1%rmax, dls1%tesco(:,:), dls1%ccmax, dls1%el0, dls1%h, dls1%hmin, &
                    & dls1%hmxi, dls1%hu, dls1%rc, dls1%tn, dls1%uround ]

end function return_dls1_real

function return_dls1_int()
integer,allocatable :: return_dls1_int(:)

   return_dls1_int=[ dls1%init, dls1%mxstep, dls1%mxhnil, dls1%nhnil, dls1%nslast, dls1%nyh, dls1%ialth, &
                   & dls1%ipup, dls1%lmax, dls1%meo, dls1%nqnyh, dls1%nslp, dls1%icf, dls1%ierpj, &
                   & dls1%iersl, dls1%jcur, dls1%jstart, dls1%kflag, dls1%l, dls1%lyh, dls1%lewt, &
                   & dls1%lacor, dls1%lsavf, dls1%lwm, dls1%liwm, dls1%meth, dls1%miter, dls1%maxord, &
                   & dls1%maxcor, dls1%msbp, dls1%mxncf, dls1%n, dls1%nq, dls1%nst, dls1%nfe, &
                   & dls1%nje, dls1%nqu ]

end function return_dls1_int

subroutine set_dls1_real(r)
real(kind=dp),intent(in) :: r(218)
   dls1%conit        =  r(1)
   dls1%crate        =  r(2)
   dls1%el           =  r(3:15)
   dls1%elco         =  reshape(r(16:16+156-1),[13,12])
   dls1%hold         =  r(172)
   dls1%rmax         =  r(173)
   dls1%tesco        =  reshape(r(174:174+36-1),[3,12])
   dls1%ccmax        =  r(210)
   dls1%el0          =  r(211)
   dls1%h            =  r(212)
   dls1%hmin         =  r(213)
   dls1%hmxi         =  r(214)
   dls1%hu           =  r(215)
   dls1%rc           =  r(216)
   dls1%tn           =  r(217)
   dls1%uround       =  r(218)

end subroutine set_dls1_real

subroutine set_dls1_int(int)
integer,intent(in) :: int(37)
   dls1%init    =  int(1)
   dls1%mxstep  =  int(2)
   dls1%mxhnil  =  int(3)
   dls1%nhnil   =  int(4)
   dls1%nslast  =  int(5)
   dls1%nyh     =  int(6)
   dls1%ialth   =  int(7)
   dls1%ipup    =  int(8)
   dls1%lmax    =  int(9)
   dls1%meo     =  int(10)
   dls1%nqnyh   =  int(11)
   dls1%nslp    =  int(12)
   dls1%icf     =  int(13)
   dls1%ierpj   =  int(14)
   dls1%iersl   =  int(15)
   dls1%jcur    =  int(16)
   dls1%jstart  =  int(17)
   dls1%kflag   =  int(18)
   dls1%l       =  int(19)
   dls1%lyh     =  int(20)
   dls1%lewt    =  int(21)
   dls1%lacor   =  int(22)
   dls1%lsavf   =  int(23)
   dls1%lwm     =  int(24)
   dls1%liwm    =  int(25)
   dls1%meth    =  int(26)
   dls1%miter   =  int(27)
   dls1%maxord  =  int(28)
   dls1%maxcor  =  int(29)
   dls1%msbp    =  int(30)
   dls1%mxncf   =  int(31)
   dls1%n       =  int(32)
   dls1%nq      =  int(33)
   dls1%nst     =  int(34)
   dls1%nfe     =  int(35)
   dls1%nje     =  int(36)
   dls1%nqu     =  int(37)

end subroutine set_dls1_int

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine saves or restores (depending on JOB) the contents of
!! the Common blocks DLS001, type(dlsa01)::DLSA, DLSR01, which are used
!! internally by one or more ODEPACK solvers.
!!
!! RSAV
!!
!! : real array of length 245 or more.
!!
!! ISAV
!!
!! : integer array of length 55 or more.
!!
!! JOB
!!
!! : flag indicating to save or restore the Common blocks:
!!
!!        JOB  = 1 if Common is to be saved (written to RSAV/ISAV)
!!        JOB  = 2 if Common is to be restored (read from RSAV/ISAV)
!!
!!  A call with JOB = 2 presumes a prior call with JOB = 1.
!!
!-----------------------------------------------------------------------
subroutine dsrcar(Rsav,Isav,Job)
!
integer,parameter  ::  LENRLS = 218, LENILS = 37
!
real(kind=dp),intent(inout) :: Rsav(*)
integer,intent(inout)       :: Isav(*)
integer,intent(in)          :: Job
!
integer :: ioff
!
   select case(Job)
   case(1)

      Rsav(1:LENRLS) = return_dls1_real()

      Rsav(LENRLS+1) = dlsa%tsw
      Rsav(LENRLS+2:LENRLS+13) = dlsa%cm1(1:12)
      Rsav(LENRLS+14:LENRLS+18) = dlsa%cm2(1:5)
      Rsav(LENRLS+19) = dlsa%pdest
      Rsav(LENRLS+20) = dlsa%pdlast
      Rsav(LENRLS+21) = dlsa%ratio
      Rsav(LENRLS+22) = dlsa%pdnorm

      Isav(1:LENILS) = return_dls1_int()

      Isav(LENILS+1) = dlsa%insufr
      Isav(LENILS+2) = dlsa%insufi
      Isav(LENILS+3) = dlsa%ixpr
      Isav(LENILS+4) = dlsa%icount
      Isav(LENILS+5) = dlsa%irflag
      Isav(LENILS+6) = dlsa%jtyp
      Isav(LENILS+7) = dlsa%mused
      Isav(LENILS+8) = dlsa%mxordn
      Isav(LENILS+9) = dlsa%mxords

      ioff = LENRLS + 22
      Rsav(ioff+1) = dlsr%alpha
      Rsav(ioff+2) = dlsr%x2
      Rsav(ioff+3) = dlsr%t0
      Rsav(ioff+4) = dlsr%tlast
      Rsav(ioff+5) = dlsr%toutc

      ioff = LENILS + 9
      Isav(ioff+1) = dlsr%lg0
      Isav(ioff+2) = dlsr%lg1
      Isav(ioff+3) = dlsr%lgx
      Isav(ioff+4) = dlsr%imax
      Isav(ioff+5) = dlsr%last
      Isav(ioff+6) = dlsr%irfnd
      Isav(ioff+7) = dlsr%itaskc
      Isav(ioff+8) = dlsr%ngc
      Isav(ioff+9) = dlsr%nge

   case(2)

      call set_dls1_real(Rsav(1:LENRLS))

      dlsa%tsw = Rsav(LENRLS+1)
      dlsa%cm1(1:12) = Rsav(LENRLS+2:LENRLS+13)
      dlsa%cm2(1:5) = Rsav(LENRLS+14:LENRLS+18)
      dlsa%pdest = Rsav(LENRLS+19)
      dlsa%pdlast = Rsav(LENRLS+20)
      dlsa%ratio = Rsav(LENRLS+21)
      dlsa%pdnorm = Rsav(LENRLS+22)

      dlsa%insufr = Isav(LENILS+1)
      dlsa%insufi = Isav(LENILS+2)
      dlsa%ixpr = Isav(LENILS+3)
      dlsa%icount = Isav(LENILS+4)
      dlsa%irflag = Isav(LENILS+5)
      dlsa%jtyp = Isav(LENILS+6)
      dlsa%mused = Isav(LENILS+7)
      dlsa%mxordn = Isav(LENILS+8)
      dlsa%mxords = Isav(LENILS+9)

      ioff = LENRLS + 22
      dlsr%alpha = Rsav(ioff+1)
      dlsr%x2 = Rsav(ioff+2)
      dlsr%t0 = Rsav(ioff+3)
      dlsr%tlast = Rsav(ioff+4)
      dlsr%toutc = Rsav(ioff+5)

      ioff = LENILS + 9
      dlsr%lg0 = Isav(ioff+1)
      dlsr%lg1 = Isav(ioff+2)
      dlsr%lgx = Isav(ioff+3)
      dlsr%imax = Isav(ioff+4)
      dlsr%last = Isav(ioff+5)
      dlsr%irfnd = Isav(ioff+6)
      dlsr%itaskc = Isav(ioff+7)
      dlsr%ngc = Isav(ioff+8)
      dlsr%nge = Isav(ioff+9)

      call set_dls1_int(Isav(1:LENILS))

   case default

      write(*,*)'<ERROR>*dsrcar* unknown value for JOB=',job
      stop 1

   end select

end subroutine dsrcar

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine saves or restores (depending on JOB) the contents of
!! the Common blocks DLS001, DLSR01, DLPK01, which
!! are used internally by the DLSODKR solver.
!!
!! RSAV
!!
!! : real array of length 228 or more.
!!
!! ISAV
!!
!! : integer array of length 63 or more.
!!
!! JOB
!!
!! : flag indicating to save or restore the Common blocks:
!!
!!        JOB  = 1 if Common is to be saved (written to RSAV/ISAV)
!!        JOB  = 2 if Common is to be restored (read from RSAV/ISAV)
!!
!! A call with JOB = 2 presumes a prior call with JOB = 1.
!!
!-----------------------------------------------------------------------
subroutine dsrckr(Rsav,Isav,Job)
!
integer, parameter  ::  LENRLS = 218, LENILS = 37
!
real(kind=dp),intent(inout) :: Rsav(*)
integer,intent(inout)       :: Isav(*)
integer,intent(in)          :: Job
!
integer :: ioff
!
select case (Job)
case (1)
   Rsav(1:LENRLS) = return_dls1_real()

   Rsav(LENRLS+1) = dls%stifr

   Rsav(LENRLS+1+1) = dlsr%alpha
   Rsav(LENRLS+2+1) = dlsr%x2
   Rsav(LENRLS+3+1) = dlsr%t0
   Rsav(LENRLS+4+1) = dlsr%tlast
   Rsav(LENRLS+5+1) = dlsr%toutc

   Rsav(LENRLS+5+2) = dlpk%delt
   Rsav(LENRLS+5+3) = dlpk%epcon
   Rsav(LENRLS+5+4) = dlpk%sqrtn
   Rsav(LENRLS+5+5) = dlpk%rsqrtn

   Isav(1:LENILS) = return_dls1_int()

   Isav(LENILS+1) = dls%newt
   Isav(LENILS+2) = dls%nsfi
   Isav(LENILS+3) = dls%nslj
   Isav(LENILS+4) = dls%njev
   ioff = LENILS + 2

   Isav(ioff+1) = dlsr%lg0
   Isav(ioff+2) = dlsr%lg1
   Isav(ioff+3) = dlsr%lgx
   Isav(ioff+4) = dlsr%imax
   Isav(ioff+5) = dlsr%last
   Isav(ioff+6) = dlsr%irfnd
   Isav(ioff+7) = dlsr%itaskc
   Isav(ioff+8) = dlsr%ngc
   Isav(ioff+9) = dlsr%nge

   ioff = ioff + 9

   Isav(ioff+1) = dlpk%jpre
   Isav(ioff+2) = dlpk%jacflg
   Isav(ioff+3) = dlpk%locwp
   Isav(ioff+4) = dlpk%lociwp
   Isav(ioff+5) = dlpk%lsavx
   Isav(ioff+6) = dlpk%kmp
   Isav(ioff+7) = dlpk%maxl
   Isav(ioff+8) = dlpk%mnewt
   Isav(ioff+9) = dlpk%nni
   Isav(ioff+10) = dlpk%nli
   Isav(ioff+11) = dlpk%nps
   Isav(ioff+12) = dlpk%ncfn
   Isav(ioff+13) = dlpk%ncfl

case (2)
   call set_dls1_real(Rsav(1:LENRLS))

   dls%stifr = Rsav(LENRLS+1)

   dlsr%alpha  =  Rsav(LENRLS+1+1)
   dlsr%x2     =  Rsav(LENRLS+2+1)
   dlsr%t0     =  Rsav(LENRLS+3+1)
   dlsr%tlast  =  Rsav(LENRLS+4+1)
   dlsr%toutc  =  Rsav(LENRLS+5+1)

   dlpk%delt    =  Rsav(LENRLS+5+2)
   dlpk%epcon   =  Rsav(LENRLS+5+3)
   dlpk%sqrtn   =  Rsav(LENRLS+5+4)
   dlpk%rsqrtn  =  Rsav(LENRLS+5+5)

   call set_dls1_int(Isav(1:LENILS))

   dls%newt = Isav(LENILS+1)
   dls%nsfi = Isav(LENILS+2)
   dls%nslj = Isav(LENILS+3)
   dls%njev = Isav(LENILS+4)

   ioff = LENILS + 2

   dlsr%lg0     =  Isav(ioff+1)
   dlsr%lg1     =  Isav(ioff+2)
   dlsr%lgx     =  Isav(ioff+3)
   dlsr%imax    =  Isav(ioff+4)
   dlsr%last    =  Isav(ioff+5)
   dlsr%irfnd   =  Isav(ioff+6)
   dlsr%itaskc  =  Isav(ioff+7)
   dlsr%ngc     =  Isav(ioff+8)
   dlsr%nge     =  Isav(ioff+9)

   ioff = ioff + 9

   dlpk%jpre    =  Isav(ioff+1)
   dlpk%jacflg  =  Isav(ioff+2)
   dlpk%locwp   =  Isav(ioff+3)
   dlpk%lociwp  =  Isav(ioff+4)
   dlpk%lsavx   =  Isav(ioff+5)
   dlpk%kmp     =  Isav(ioff+6)
   dlpk%maxl    =  Isav(ioff+7)
   dlpk%mnewt   =  Isav(ioff+8)
   dlpk%nni     =  Isav(ioff+9)
   dlpk%nli     =  Isav(ioff+10)
   dlpk%nps     =  Isav(ioff+11)
   dlpk%ncfn    =  Isav(ioff+12)
   dlpk%ncfl    =  Isav(ioff+13)

case default

   write (*,*) '<ERROR>*dsrckr* unknown value for JOB=', Job
   stop 1

endselect

end subroutine dsrckr

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine saves or restores (depending on JOB) the contents of
!! the Common blocks DLS001, type(DLSA01)::DLSA, which are used
!! internally by one or more ODEPACK solvers.
!!
!! RSAV
!!
!! : real array of length 240 or more.
!!
!! ISAV
!!
!! : integer array of length 46 or more.
!!
!! JOB
!!
!! : flag indicating to save or restore the Common blocks:
!!
!!        JOB  = 1 if Common is to be saved (written to RSAV/ISAV)
!!        JOB  = 2 if Common is to be restored (read from RSAV/ISAV)
!!        A call with JOB = 2 presumes a prior call with JOB = 1.
!-----------------------------------------------------------------------
subroutine dsrcma(Rsav,Isav,Job)
!
integer,parameter  ::  LENRLS = 218 , LENILS = 37
!
real(kind=dp),intent(inout) :: Rsav(*)
integer,intent(inout)       :: Isav(*)
integer,intent(in)          :: Job
!
select case (Job)
case (1)

   Rsav(1:LENRLS) = return_dls1_real()

   Rsav(LENRLS+1)             =  dlsa%tsw
   Rsav(LENRLS+2:LENRLS+13)   =  dlsa%cm1(1:12)
   Rsav(LENRLS+14:LENRLS+18)  =  dlsa%cm2(1:5)
   Rsav(LENRLS+19)            =  dlsa%pdest
   Rsav(LENRLS+20)            =  dlsa%pdlast
   Rsav(LENRLS+21)            =  dlsa%ratio
   Rsav(LENRLS+22)            =  dlsa%pdnorm

   Isav(1:LENILS) = return_dls1_int()

   Isav(LENILS+1) = dlsa%insufr
   Isav(LENILS+2) = dlsa%insufi
   Isav(LENILS+3) = dlsa%ixpr
   Isav(LENILS+4) = dlsa%icount
   Isav(LENILS+5) = dlsa%irflag
   Isav(LENILS+6) = dlsa%jtyp
   Isav(LENILS+7) = dlsa%mused
   Isav(LENILS+8) = dlsa%mxordn
   Isav(LENILS+9) = dlsa%mxords

case (2)

   call set_dls1_real(Rsav(1:LENRLS))

   dlsa%tsw        =  Rsav(LENRLS+1)
   dlsa%cm1(1:12)  =  Rsav(LENRLS+2:LENRLS+13)
   dlsa%cm2(1:5)   =  Rsav(LENRLS+14:LENRLS+18)
   dlsa%pdest      =  Rsav(LENRLS+19)
   dlsa%pdlast     =  Rsav(LENRLS+20)
   dlsa%ratio      =  Rsav(LENRLS+21)
   dlsa%pdnorm     =  Rsav(LENRLS+22)

   call set_dls1_int(Isav(1:LENILS))

   dlsa%insufr  =  Isav(LENILS+1)
   dlsa%insufi  =  Isav(LENILS+2)
   dlsa%ixpr    =  Isav(LENILS+3)
   dlsa%icount  =  Isav(LENILS+4)
   dlsa%irflag  =  Isav(LENILS+5)
   dlsa%jtyp    =  Isav(LENILS+6)
   dlsa%mused   =  Isav(LENILS+7)
   dlsa%mxordn  =  Isav(LENILS+8)
   dlsa%mxords  =  Isav(LENILS+9)

case default

   write (*,*) '<ERROR>*dsrcma* unknown value for JOB=' , Job
   stop 1

endselect

end subroutine dsrcma

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine saves or restores (depending on JOB) the contents of
!! the Common blocks DLS001, DLSS01, which are used
!! internally by one or more ODEPACK solvers.
!!
!! RSAV
!!
!! : real array of length 224 or more.
!!
!! ISAV
!!
!! : integer array of length 71 or more.
!!
!! JOB
!!
!! : flag indicating to save or restore the Common blocks:
!!
!!        JOB  = 1 if Common is to be saved (written to RSAV/ISAV)
!!        JOB  = 2 if Common is to be restored (read from RSAV/ISAV)
!!        A call with JOB = 2 presumes a prior call with JOB = 1.
!-----------------------------------------------------------------------
subroutine dsrcms (rsav, isav, job)
real(kind=dp),intent(inout) :: Rsav(*)
integer,intent(inout)       :: Isav(*)
integer,intent(in)          :: Job

integer,parameter ::  lenils=37, lenrls=218

   select case(job)

   case(1)

      rsav(1:lenrls) = return_dls1_real()

      rsav( 1 + lenrls) = dlss%con0
      rsav( 2 + lenrls) = dlss%conmin
      rsav( 3 + lenrls) = dlss%ccmxj
      rsav( 4 + lenrls) = dlss%psmall
      rsav( 5 + lenrls) = dlss%rbig
      rsav( 6 + lenrls) = dlss%seth

      isav(1:lenils) = return_dls1_int()

      isav( 1 + lenils) = dlss%iplost
      isav( 2 + lenils) = dlss%iesp
      isav( 3 + lenils) = dlss%istatc
      isav( 4 + lenils) = dlss%iys
      isav( 5 + lenils) = dlss%iba
      isav( 6 + lenils) = dlss%ibian
      isav( 7 + lenils) = dlss%ibjan
      isav( 8 + lenils) = dlss%ibjgp
      isav( 9 + lenils) = dlss%ipian
      isav(10 + lenils) = dlss%ipjan
      isav(11 + lenils) = dlss%ipjgp
      isav(12 + lenils) = dlss%ipigp
      isav(13 + lenils) = dlss%ipr
      isav(14 + lenils) = dlss%ipc
      isav(15 + lenils) = dlss%ipic
      isav(16 + lenils) = dlss%ipisp
      isav(17 + lenils) = dlss%iprsp
      isav(18 + lenils) = dlss%ipa
      isav(19 + lenils) = dlss%lenyh
      isav(20 + lenils) = dlss%lenyhm
      isav(21 + lenils) = dlss%lenwk
      isav(22 + lenils) = dlss%lreq
      isav(23 + lenils) = dlss%lrat
      isav(24 + lenils) = dlss%lrest
      isav(25 + lenils) = dlss%lwmin
      isav(26 + lenils) = dlss%moss
      isav(27 + lenils) = dlss%msbj
      isav(28 + lenils) = dlss%nslj
      isav(29 + lenils) = dlss%ngp
      isav(30 + lenils) = dlss%nlu
      isav(31 + lenils) = dlss%nnz
      isav(32 + lenils) = dlss%nsp
      isav(33 + lenils) = dlss%nzl
      isav(34 + lenils) = dlss%nzu

   case(2)
      call set_dls1_real(rsav(1:lenrls))

      dlss%con0    =  rsav( 1 + lenrls)
      dlss%conmin  =  rsav( 2 + lenrls)
      dlss%ccmxj   =  rsav( 3 + lenrls)
      dlss%psmall  =  rsav( 4 + lenrls)
      dlss%rbig    =  rsav( 5 + lenrls)
      dlss%seth    =  rsav( 6 + lenrls)

      call set_dls1_int(isav(1:lenils))

      dlss%iplost  =  isav( 1 + lenils)
      dlss%iesp    =  isav( 2 + lenils)
      dlss%istatc  =  isav( 3 + lenils)
      dlss%iys     =  isav( 4 + lenils)
      dlss%iba     =  isav( 5 + lenils)
      dlss%ibian   =  isav( 6 + lenils)
      dlss%ibjan   =  isav( 7 + lenils)
      dlss%ibjgp   =  isav( 8 + lenils)
      dlss%ipian   =  isav( 9 + lenils)
      dlss%ipjan   =  isav(10 + lenils)
      dlss%ipjgp   =  isav(11 + lenils)
      dlss%ipigp   =  isav(12 + lenils)
      dlss%ipr     =  isav(13 + lenils)
      dlss%ipc     =  isav(14 + lenils)
      dlss%ipic    =  isav(15 + lenils)
      dlss%ipisp   =  isav(16 + lenils)
      dlss%iprsp   =  isav(17 + lenils)
      dlss%ipa     =  isav(18 + lenils)
      dlss%lenyh   =  isav(19 + lenils)
      dlss%lenyhm  =  isav(20 + lenils)
      dlss%lenwk   =  isav(21 + lenils)
      dlss%lreq    =  isav(22 + lenils)
      dlss%lrat    =  isav(23 + lenils)
      dlss%lrest   =  isav(24 + lenils)
      dlss%lwmin   =  isav(25 + lenils)
      dlss%moss    =  isav(26 + lenils)
      dlss%msbj    =  isav(27 + lenils)
      dlss%nslj    =  isav(28 + lenils)
      dlss%ngp     =  isav(29 + lenils)
      dlss%nlu     =  isav(30 + lenils)
      dlss%nnz     =  isav(31 + lenils)
      dlss%nsp     =  isav(32 + lenils)
      dlss%nzl     =  isav(33 + lenils)
      dlss%nzu     =  isav(34 + lenils)
   case default

      write(*,*)'<ERROR>*dsrcms* unknown value for JOB=',job
      stop 1

   end select
end subroutine dsrcms

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!! dsrcom(3f) - [M_odepack] Save/restore ODEPACK COMMON blocks.
!!
!!### DESCRIPTION
!!  This routine saves or restores (depending on JOB) the contents of
!!  the internal types used to store the current state
!!  by one (or more) of the ODEPACK solvers.
!!
!!### VALUES
!!
!!  RSAV
!!
!!  : real array of length 218 or more.
!!
!!  ISAV
!!
!!  : integer array of length 37 or more.
!!
!!  JOB
!!
!!  : flag indicating to save or restore the COMMON blocks:
!!              JOB  = 1 if COMMON is to be saved (written to RSAV/ISAV)
!!              JOB  = 2 if COMMON is to be restored (read from RSAV/ISAV)
!!  A call with JOB = 2 presumes a prior call with JOB = 1.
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
!-----------------------------------------------------------------------
subroutine dsrcom (rsav, isav, job)
real(kind=dp)      :: Rsav(*)
integer            :: Isav(*)
integer,intent(in) :: Job

integer,parameter :: lenils=37, lenrls=218

   select case(job)

   case(1)

     rsav(1:lenrls)=return_dls1_real()
     isav(1:lenils)=return_dls1_int()

   case(2)

     call set_dls1_real(rsav(1:lenrls))
     call set_dls1_int(isav(1:lenils))

   case default

      write(*,*)'<ERROR>*dsrcom* unknown JOB value=',job
      stop 1

   end select
end subroutine dsrcom

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine saves or restores (depending on JOB) the contents of
!! the internal types used internally by the DLSODPK solver.
!!
!! RSAV
!!
!! : real array of length 222 or more.
!!
!! ISAV
!!
!! : integer array of length 50 or more.
!!
!! JOB
!!
!! : flag indicating to save or restore the Common blocks:
!!
!!        JOB  = 1 if Common is to be saved (written to RSAV/ISAV)
!!        JOB  = 2 if Common is to be restored (read from RSAV/ISAV)
!!        A call with JOB = 2 presumes a prior call with JOB = 1.
!!
!-----------------------------------------------------------------------
subroutine dsrcpk (rsav, isav, job)

real(kind=dp)      :: Rsav(*)
integer            :: Isav(*)
integer,intent(in) :: Job

integer,parameter :: lenils=37, lenrls=218

select case(job)
case(1)

      rsav(1:lenrls) = return_dls1_real()

      rsav(lenrls+1)   =  dlpk%delt
      rsav(lenrls+2)   =  dlpk%epcon
      rsav(lenrls+3)   =  dlpk%sqrtn
      rsav(lenrls+4)   =  dlpk%rsqrtn

      isav(1:lenils) = return_dls1_int()

      isav(lenils+1)   =  dlpk%jpre
      isav(lenils+2)   =  dlpk%jacflg
      isav(lenils+3)   =  dlpk%locwp
      isav(lenils+4)   =  dlpk%lociwp
      isav(lenils+5)   =  dlpk%lsavx
      isav(lenils+6)   =  dlpk%kmp
      isav(lenils+7)   =  dlpk%maxl
      isav(lenils+8)   =  dlpk%mnewt
      isav(lenils+9)   =  dlpk%nni
      isav(lenils+10)  =  dlpk%nli
      isav(lenils+11)  =  dlpk%nps
      isav(lenils+12)  =  dlpk%ncfn
      isav(lenils+13)  =  dlpk%ncfl

case(2)

      call set_dls1_real(rsav(1:lenrls))

      dlpk%delt    =  rsav(lenrls+1)
      dlpk%epcon   =  rsav(lenrls+2)
      dlpk%sqrtn   =  rsav(lenrls+3)
      dlpk%rsqrtn  =  rsav(lenrls+4)

      call set_dls1_int(isav(1:lenils))

      dlpk%jpre    =  isav(lenils+1)
      dlpk%jacflg  =  isav(lenils+2)
      dlpk%locwp   =  isav(lenils+3)
      dlpk%lociwp  =  isav(lenils+4)
      dlpk%lsavx   =  isav(lenils+5)
      dlpk%kmp     =  isav(lenils+6)
      dlpk%maxl    =  isav(lenils+7)
      dlpk%mnewt   =  isav(lenils+8)
      dlpk%nni     =  isav(lenils+9)
      dlpk%nli     =  isav(lenils+10)
      dlpk%nps     =  isav(lenils+11)
      dlpk%ncfn    =  isav(lenils+12)
      dlpk%ncfl    =  isav(lenils+13)

case default

   write (*,*) '<ERROR>*dsrcpk* unknown value for JOB=', Job
   stop 1

end select

end subroutine dsrcpk

end module odepack_state
