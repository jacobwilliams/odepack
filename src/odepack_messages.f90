!> The ODEPACK error message handler (XERRWD) and its settings.
module odepack_messages
use odepack_kinds, only: wp
implicit none
private
public :: xerrwd
public :: xsetf
public :: xsetun
contains
!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### Name
!! ixsav(3f) - [M_odesave::matrix] Save and recall error message control parameters.
!!
!!### Synopsis
!!    function ixsav(Ipar,Ivalue,Iset)
!!    integer            :: ixsav
!!
!!    integer,intent(in) :: Ipar
!!    integer,intent(in) :: Ivalue
!!    logical,intent(in) :: Iset
!!
!!### Description
!!   IXSAV always recalls the _current_ value of one of two error message
!!   control flags.
!!
!!   It also can set new values to return for subsequent queries if
!!   Iset=.true.
!!
!!   This is a modification of the SLATEC library routine J4SAVE.
!!
!!### Saved local variables..
!!
!!   LUNIT
!!
!!   :   Logical unit number for messages.
!!
!!   MESFLG
!!
!!   :   Print control flag..
!!
!!           1 means print all messages (the default).
!!           0 means no message printing.
!!
!!### Options
!!
!!   IPAR
!!
!!   :   Parameter indicator (1 for LUNIT, 2 for MESFLG).
!!
!!   IVALUE
!!
!!   :   The value to be set for the parameter, if ISET = .TRUE.
!!
!!   ISET
!!
!!   :   Logical flag to indicate whether to read or write.
!!       If ISET = .TRUE., the parameter will be given
!!       the value IVALUE.  If ISET = .FALSE., the parameter
!!       will be unchanged, and IVALUE is a dummy argument.
!!
!!### Returns
!!
!!   IXSAV
!!   : The (old) value of the parameter.
!!
! -----------------------------------------------------------------------
! ### SUBSIDIARY
! ### PURPOSE  Save and recall error message control parameters.
! ### CATEGORY  R3C
! ### TYPE      ALL (IXSAV-A)
! ### AUTHOR  Hindmarsh, Alan C., (LLNL)
! ### DESCRIPTION
! ### SEE ALSO  XERRWD, XERRWV
! ### REVISION HISTORY  (YYMMDD)
!     19921118   DATE WRITTEN
!     19930329   Modified prologue to SLATEC format. (FNF)
!     19930922   Minor cosmetic changes. (FNF)
!     20220125   Changed to use ISO_FORTRAN_ENV (JSU)
!
!  Subroutines called by IXSAV.. None
!  Function routine called by IXSAV.. None
! -----------------------------------------------------------------------
recursive function ixsav(Ipar,Ivalue,Iset)
    use,intrinsic :: iso_fortran_env, only : stdin => input_unit, &
                                             stdout => output_unit, &
                                             stderr => error_unit

    integer            :: ixsav

    integer,intent(in) :: Ipar
    integer,intent(in) :: Ivalue
    logical,intent(in) :: Iset

    integer,save :: lunit = stdout
    integer,save :: mesflg = 1

    select case (Ipar)

    case (1) ! lunit
        ixsav = lunit
        if ( Iset ) lunit = Ivalue

    case (2) ! mesflg
        ixsav = mesflg
        if ( Iset ) mesflg = Ivalue

    case default
        stop '*ixsav* unknown value for Ipar'

    end select

end function ixsav

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
! ### NAME
!! xerrwd(3f) - [M_odepack::Matrix] Write error message with values.
!!
! ### SYNOPSIS
!!      subroutine xerrwd(Msg,Nmes,Nerr,Level,Ni,I1,I2,Nr,R1,R2)
!!
!!      character(len=*),intent(in) :: Msg
!!      integer                     :: Nmes
!!      integer                     :: Nerr
!!      integer,intent(in)          :: Level
!!      integer,intent(in)          :: Ni
!!      integer,intent(in)          :: I1
!!      integer,intent(in)          :: I2
!!      integer,intent(in)          :: Nr
!!      real(kind=dp),intent(in)    :: R1
!!      real(kind=dp),intent(in)    :: R2
!!
!!### DESCRIPTION
!!
!!  Subroutines XERRWD, XSETF, XSETUN, and the function routine IXSAV,
!!  as given here, constitute a simplified version of the SLATEC error
!!  handling package.
!!
!!### OPTIONS
!!  All arguments are input arguments.
!!
!!   MSG
!!
!!   :   The message (character array).
!!
!!   NMES
!!
!!   :   The length of MSG (number of characters).
!!
!!   NERR
!!
!!   :   The error number (not used).
!!
!!   LEVEL
!!
!!   :   The error level..
!!            0 or 1 means recoverable (control returns to caller).
!!            2 means fatal (run is aborted--see note below).
!!
!!   NI
!!
!!   :   Number of integers (0, 1, or 2) to be printed with message.
!!
!!   I1,I2
!!
!!   :   Integers to be printed, depending on NI.
!!
!!   NR
!!
!!   :   Number of reals (0, 1, or 2) to be printed with message.
!!
!!   R1,R2
!!
!!   :   Reals to be printed, depending on NR.
!!
!!   Note..  this routine is machine-dependent and specialized for use
!!   in limited context, in the following ways..
!!
!!   1. The argument MSG is assumed to be of type CHARACTER, and
!!      the message is printed with a format of (1X,A).
!!   2. The message is assumed to take only one line.
!!      Multi-line messages are generated by repeated calls.
!!   3. If LEVEL = 2, control passes to the statement   STOP
!!      to abort the run.  This statement may be machine-dependent.
!!   4. R1 and R2 are assumed to be in double precision and are printed
!!      in D21.13 format.
!!
! ### SUBSIDIARY
! ### CATEGORY  R3C
! ### TYPE      DOUBLE PRECISION (XERRWV-S, XERRWD-D)
! ### AUTHOR  Hindmarsh, Alan C., (LLNL)
! ### ROUTINES CALLED  IXSAV
! ### REVISION HISTORY  (YYMMDD)
!     19920831  DATE WRITTEN
!     19921118  Replaced MFLGSV/LUNSAV by IXSAV. (ACH)
!     19930329  Modified prologue to SLATEC format. (FNF)
!     19930407  Changed MSG from CHARACTER*1 array to variable. (FNF)
!     19930922  Minor cosmetic change. (FNF)
!
! *Internal Notes:
!
!  For a different default logical unit number, IXSAV (or a subsidiary
!  routine that it calls) will need to be modified.
!  For a different run-abort command, change the STOP statement
! -----------------------------------------------------------------------
!  Subroutines called by XERRWD.. None
!  Function routine called by XERRWD.. IXSAV
! -----------------------------------------------------------------------
!
recursive subroutine xerrwd(Msg,Nmes,Nerr,Level,Ni,I1,I2,Nr,R1,R2)

    character(len=*),intent(in) :: Msg
    integer                     :: Nmes
    integer                     :: Nerr
    integer,intent(in)          :: Level
    integer,intent(in)          :: Ni
    integer,intent(in)          :: I1
    integer,intent(in)          :: I2
    integer,intent(in)          :: Nr
    real(wp),intent(in)    :: R1
    real(wp),intent(in)    :: R2

    integer :: lunit , mesflg

    !   Get LUN (logical unit number) and message print flag.
    lunit = ixsav(1,0,.false.)
    mesflg = ixsav(2,0,.false.)

    if ( mesflg/=0 ) then
        !  Write the message.
        write (lunit,'(1x,a)') Msg
        if ( Ni==1 ) write (lunit,"(6x,'In above message,  I1 =',i10)") I1
        if ( Ni==2 ) write (lunit,"(6x,'In above message,  I1 =',i10,3x,'I2 =',i10)") I1 , I2
        if ( Nr==1 ) write (lunit,"(6x,'In above message,  R1 =',d21.13)") R1
        if ( Nr==2 ) write (lunit,"(6x,'In above,  R1 =',d21.13,3x,'R2 =',d21.13)") R1 , R2
    endif

    !  Abort the run if LEVEL = 2.
    if ( Level==2 ) stop

end subroutine xerrwd

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!!   xsetf(3f) - [M_odepack::matrix] Reset the error print control flag.
!!
!!### SYNOPSIS
!!    subroutine xsetf (mflag)
!!    integer mflag
!!
!!### DESCRIPTION
!!   XSETF sets the error print control flag to MFLAG:
!!### OPTIONS
!!
!!   MFLAG
!!
!!   : MFLAG=1 means print all messages (the default).
!!
!!   MFLAG=0 means no printing.
!!
! ### BEGIN PROLOGUE  XSETF
! ### CATEGORY  R3A
! ### TYPE      ALL (XSETF-A)
! ### KEYWORDS  ERROR CONTROL
! ### AUTHOR  Hindmarsh, Alan C., (LLNL)
! ### DESCRIPTION
! ### SEE ALSO  XERRWD, XERRWV
! ### REFERENCES  (NONE)
! ### ROUTINES CALLED  IXSAV
! ### REVISION HISTORY  (YYMMDD)
!     19921118  DATE WRITTEN
!     19930329  Added SLATEC format prologue. (FNF)
!     19930407  Corrected SEE ALSO section. (FNF)
!     19930922  Made user-callable, and other cosmetic changes. (FNF)
!
!  Subroutines called by XSETF.. None
!  Function routine called by XSETF.. IXSAV

recursive subroutine xsetf (mflag)
    integer mflag, junk
    !!
    if (mflag .eq. 0 .or. mflag .eq. 1) junk = ixsav (2,mflag,.true.)
end subroutine xsetf

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### Name
!!   xsetun(3f) - [M_odepack::matrix] Reset the logical unit number for error messages.
!!
!!### Synopsis
!!    subroutine xsetun (lun)
!!    integer,intent(in) :: lun
!!
!!### Description
!!   XSETUN sets the logical unit number for error messages to LUN.
!!
!!### Options
!!
!!   LUN
!!
!!   :   logical unit number used for error messages
!!
!-------------------------------------------------------------------------
! ### CATEGORY  R3B
! ### TYPE      ALL (XSETUN-A)
! ### KEYWORDS  ERROR CONTROL
! ### DESCRIPTION
! ### AUTHOR  Hindmarsh, Alan C., (LLNL)
! ### SEE ALSO  XERRWD, XERRWV
! ### REFERENCES  (NONE)
! ### ROUTINES CALLED  IXSAV
! ### REVISION HISTORY  (YYMMDD)
!     19921118  DATE WRITTEN
!     19930329  Added SLATEC format prologue. (FNF)
!     19930407  Corrected SEE ALSO section. (FNF)
!     19930922  Made user-callable, and other cosmetic changes. (FNF)
!-------------------------------------------------------------------------
!  Subroutines called by XSETUN.. None
!  Function routine called by XSETUN ... IXSAV
!-------------------------------------------------------------------------

recursive subroutine xsetun (lun)

    integer,intent(in) :: lun

    integer :: junk

    if (lun > 0) junk = ixsav ( 1, lun, .true. )

end subroutine xsetun

end module odepack_messages
