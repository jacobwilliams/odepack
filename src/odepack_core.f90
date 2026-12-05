!> The integrator core: step routines, Jacobian and linear-system routines,
!! interpolation, root finding, sparse preprocessing.
module odepack_core
use odepack_kinds, only: wp
use odepack_interfaces
use odepack_linalg
use odepack_messages
use odepack_sparse
use odepack_state
use odepack_norms
use odepack_krylov
implicit none
private
public :: daigbt
public :: dainvg
public :: dainvgs
public :: dcfode
public :: dintdy
public :: diprep
public :: diprepi
public :: dlhin
public :: dpjibt
public :: dprep
public :: dprepi
public :: dprepj
public :: dprepji
public :: dprja
public :: dprjis
public :: dprjs
public :: drchek
public :: dslsbt
public :: dsolss
public :: dsolsy
public :: dstoda
public :: dstode
public :: dstodi
public :: dstodpk
public :: dstoka
contains
!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This subroutine computes the initial value
!! of the vector YDOT satisfying
!!
!!      A * YDOT = g(t,y)
!!
!! when A is nonsingular.  It is called by DLSOIBT for
!! initialization only, when ISTATE = 0 .
!! DAIGBT returns an error flag IER:
!!
!!     IER  =  0  means DAIGBT was successful.
!!     IER .ge. 2 means RES returned an error flag IRES = IER.
!!     IER .lt. 0 means the A matrix was found to have a singular
!!                diagonal block (hence YDOT could not be solved for).
!!
!-----------------------------------------------------------------------
recursive subroutine daigbt(me,res,adda,Neq,T,Y,Ydot,Mb,Nb,Pw,Ipvt,Ier)
    class(odepack_class), intent(inout) :: me   !! the solver state
    !
    procedure(ode_res) :: res
    procedure(lsoibt_adda) :: adda
    integer               :: Neq(*)
    real(wp)         :: T
    real(wp)         :: Y(*)
    real(wp)         :: Ydot(*)
    integer,intent(inout) :: Mb
    integer,intent(inout) :: Nb
    real(wp)         :: Pw(*)
    integer, intent(inout) :: Ipvt(*)
    integer,intent(inout) :: Ier

    integer :: i , lblox , lenpw , lpb , lpc
    !
    lblox = Mb*Mb*Nb
    lpb = 1 + lblox
    lpc = lpb + lblox
    lenpw = 3*lblox

    do i = 1 , lenpw
        Pw(i) = 0.0_wp
    enddo

    Ier = 1
    call me%call_ode_res(res, Neq,T,Y,Pw,Ydot,Ier)
    if ( Ier>1 ) return
    call me%call_lsoibt_adda(adda, Neq,T,Y,Mb,Nb,Pw(1),Pw(lpb),Pw(lpc))
    call ddecbt(Mb,Nb,Pw,Pw(lpb),Pw(lpc),Ipvt,Ier)
    if ( Ier==0 ) then
        call dsolbt(Mb,Nb,Pw,Pw(lpb),Pw(lpc),Ydot,Ipvt)
        return
    endif

    Ier = -Ier
end subroutine daigbt

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This subroutine computes the initial value
!! of the vector YDOT satisfying
!!
!!      A * YDOT = g(t,y)
!!
!! when A is nonsingular.  It is called by DLSODI for
!! initialization only, when ISTATE = 0 .
!! DAINVG returns an error flag IER:
!!
!!     IER  =  0  means DAINVG was successful.
!!     IER .ge. 2 means RES returned an error flag IRES = IER.
!!     IER .lt. 0 means the a-matrix was found to be singular.
!!
!-----------------------------------------------------------------------
recursive subroutine dainvg(me,res,adda,Neq,T,Y,Ydot,Miter,Ml,Mu,Pw,Ipvt,Ier)
    class(odepack_class), intent(inout) :: me   !! the solver state
    !
    procedure(ode_res) :: res
    procedure(lsodi_adda) :: adda
    integer , intent(inout) :: Neq(*)   !! (NEQ(1) is the number of equations)
    real(wp) :: T
    real(wp) :: Y(*)
    real(wp) :: Ydot(*)
    integer,intent(inout) :: Miter
    integer,intent(inout) :: Ml
    integer,intent(inout) :: Mu
    real(wp) :: Pw(*)
    integer, intent(inout) :: Ipvt(*)
    integer , intent(inout) :: Ier

    integer :: i , lenpw , mlp1 , nrowpw
    !
    if ( Miter>=4 ) then
        !
        !  Band matrix case -----------------------------------------------------
        !
        nrowpw = 2*Ml + Mu + 1
        lenpw = Neq(1)*nrowpw
        do i = 1 , lenpw
            Pw(i) = 0.0_wp
        enddo
        !
        Ier = 1
        call me%call_ode_res(res, Neq,T,Y,Pw,Ydot,Ier)
        if ( Ier>1 ) return
        !
        mlp1 = Ml + 1
        call me%call_lsodi_adda(adda, Neq,T,Y,Ml,Mu,Pw(mlp1),nrowpw)
        call dgbfa(Pw,nrowpw,Neq(1),Ml,Mu,Ipvt,Ier)
        if ( Ier==0 ) then
            call dgbsl(Pw,nrowpw,Neq(1),Ml,Mu,Ipvt,Ydot,0)
            return
        endif
    else
        !
        !  Full matrix case -----------------------------------------------------
        !
        lenpw = Neq(1)*Neq(1)
        do i = 1 , lenpw
            Pw(i) = 0.0_wp
        enddo
        !
        Ier = 1
        call me%call_ode_res(res, Neq,T,Y,Pw,Ydot,Ier)
        if ( Ier>1 ) return
        !
        call me%call_lsodi_adda(adda, Neq,T,Y,0,0,Pw,Neq(1))
        call dgefa(Pw,Neq(1),Neq(1),Ipvt,Ier)
        if ( Ier==0 ) then
            call dgesl(Pw,Neq(1),Neq(1),Ipvt,Ydot,0)
            return
        else
            Ier = -Ier
            return
        endif
    endif
    Ier = -Ier
end subroutine dainvg

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This subroutine computes the initial value of the vector YDOT
!! satisfying
!!
!!      A * YDOT = g(t,y)
!!
!! when A is nonsingular.  It is called by DLSODIS for initialization
!! only, when ISTATE = 0.  The matrix A is subjected to LU
!! decomposition in CDRV.  Then the system A*YDOT = g(t,y) is solved
!! in CDRV.
!!
!! In addition to variables described previously, communication
!! with DAINVGS uses the following:
!!
!! Y
!!
!! : array of initial values.
!!
!! WK
!!
!! : real work space for matrices.  On output it contains A and
!!   its LU decomposition.  The LU decomposition is not entirely
!!   sparse unless the structure of the matrix A is identical to
!!   the structure of the Jacobian matrix dr/dy.
!!   Storage of matrix elements starts at WK(3).
!!   WK(1) = SQRT(UROUND), not used here.
!!
!! IWK
!!
!! : integer work space for matrix-related data, assumed to
!!   be equivalenced to WK.  In addition, WK(IPRSP) and WK(IPISP)
!!   are assumed to have identical locations.
!!
!! TEM
!!
!! : vector of work space of length N (ACOR in DSTODI).
!!
!! YDOT
!!
!! : output vector containing the initial dy/dt. YDOT(i) contains
!!   dy(i)/dt when the matrix A is non-singular.
!!
!! IER
!!
!! : output error flag with the following values and meanings:
!!       = 0  if DAINVGS was successful.
!!       = 1  if the A-matrix was found to be singular.
!!       = 2  if RES returned an error flag IRES = IER = 2.
!!       = 3  if RES returned an error flag IRES = IER = 3.
!!       = 4  if insufficient storage for CDRV (should not occur here).
!!       = 5  if other error found in CDRV (should not occur here).
!-----------------------------------------------------------------------
recursive subroutine dainvgs(me,Neq,T,Y,Wk,Iwk,Tem,Ydot,Ier,res,adda)
    implicit none
    class(odepack_class), intent(inout) :: me   !! the solver state

    integer                     :: Neq(*)   !! (NEQ(1) is the number of equations)
    real(wp)               :: T
    real(wp)               :: Y(*)
    real(wp)               :: Wk(*)
    integer                     :: Iwk(*)
    real(wp),intent(inout) :: Tem(*)
    real(wp)               :: Ydot(*)
    integer, intent(inout)     :: Ier
    procedure(ode_res) :: res
    procedure(lsodis_adda) :: adda

    integer :: i, imul, j, k, kmax, kmin

    do i = 1, me%dlss%nnz
        Wk(me%dlss%iba+i) = 0.0_wp
    enddo

    Ier = 1
    call me%call_ode_res(res, Neq,T,Y,Wk(me%dlss%ipa),Ydot,Ier)
    if ( Ier>1 ) then
        return
    endif

    kmin = Iwk(me%dlss%ipian)

    do j = 1, Neq(1)
        kmax = Iwk(me%dlss%ipian+j) - 1

        do k = kmin, kmax
            i = Iwk(me%dlss%ibjan+k)
            Tem(i) = 0.0_wp
        enddo

        call me%call_lsodis_adda(adda, Neq,T,Y,j,Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),Tem)

        do k = kmin, kmax
            i = Iwk(me%dlss%ibjan+k)
            Wk(me%dlss%iba+k) = Tem(i)
        enddo

        kmin = kmax + 1
    enddo

    me%dlss%nlu = me%dlss%nlu + 1
    Ier = 0

    do i = 1, Neq(1)
        Tem(i) = 0.0_wp
    enddo

    ! Numerical factorization of matrix A. ---------------------------------
    call cdrv(Neq(1),Iwk(me%dlss%ipr),Iwk(me%dlss%ipc),Iwk(me%dlss%ipic),Iwk(me%dlss%ipian), &
            & Iwk(me%dlss%ipjan),Wk(me%dlss%ipa),Tem,Tem,me%dlss%nsp, &
            & Iwk(me%dlss%ipisp),Wk(me%dlss%iprsp),me%dlss%iesp,2,me%dlss%iys)

    if ( me%dlss%iys==0 ) then
        !
        ! Solution of the linear system. ---------------------------------------
        call cdrv(Neq(1),Iwk(me%dlss%ipr),Iwk(me%dlss%ipc),Iwk(me%dlss%ipic),Iwk(me%dlss%ipian), &
                & Iwk(me%dlss%ipjan),Wk(me%dlss%ipa),Ydot,Ydot,me%dlss%nsp,        &
                & Iwk(me%dlss%ipisp),Wk(me%dlss%iprsp),me%dlss%iesp,4,me%dlss%iys)
        if ( me%dlss%iys/=0 ) Ier = 5

    else
        imul = (me%dlss%iys-1)/Neq(1)
        Ier = 5
        if ( imul==8 ) Ier = 1
        if ( imul==10 ) Ier = 4
    endif

end subroutine dainvgs

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!!   dcfode(3f) - [M_odepack] Set ODE integrator coefficients.
!!
!!### SYNOPSIS
!!         subroutine dcfode (meth, elco, tesco)
!!         integer          :: meth
!!         double precision :: elco(13,12)
!!         double precision :: tesco(3,12)
!!
!!### DESCRIPTION
!!   DCFODE is called by the integrator routine to set coefficients
!!   needed there.
!!
!!   DCFODE is called once at the beginning of the problem,
!!   and is not called again unless and until METH is changed.
!!
!!### OPTIONS
!!
!!   METH
!!
!!   : The coefficients for the current method, as
!!   given by the value of METH, are set for all orders and saved.
!!   The maximum order assumed here is 12 if METH = 1 and 5 if METH = 2.
!!   (A smaller value of the maximum order is also allowed.)
!!
!!   ELCO
!!
!!   : The ELCO array contains the basic method coefficients.
!!   The coefficients el(i), 1 .le. i .le. nq+1, for the method of
!!   order nq are stored in ELCO(i,nq).  They are given by a genetrating
!!   polynomial, i.e.,
!!       l(x) = el(1) + el(2)*x + ... + el(nq+1)*x**nq.
!!   For the implicit Adams methods, l(x) is given by
!!       dl/dx = (x+1)*(x+2)*...*(x+nq-1)/factorial(nq-1),    l(-1) = 0.
!!   For the BDF methods, l(x) is given by
!!       l(x) = (x+1)*(x+2)* ... *(x+nq)/K,
!!   where
!!       K = factorial(nq)*(1 + 1/2 + ... + 1/nq).
!!
!!   TESCO
!!
!!   : The TESCO array contains test constants used for the
!!   local error test and the selection of step size and/or order.
!!   At order nq, TESCO(k,nq) is used for the selection of step
!!   size at order nq - 1 if k = 1, at order nq if k = 2, and at order
!!   nq + 1 if k = 3.
!!
! ### BEGIN PROLOGUE  DCFODE
! ### SUBSIDIARY
! ### PURPOSE  Set ODE integrator coefficients.
! ### TYPE      DOUBLE PRECISION (SCFODE-S, DCFODE-D)
! ### AUTHOR  Hindmarsh, Alan C., (LLNL)
! ### DESCRIPTION
! ### SEE ALSO  DLSODE
! ### ROUTINES CALLED  (NONE)
! ### REVISION HISTORY  (YYMMDD)
!     791129  DATE WRITTEN
!     890501  Modified prologue to SLATEC/LDOC format.  (FNF)
!     890503  Minor cosmetic changes.  (FNF)
!     930809  Renamed to allow single/double precision versions. (ACH)
! ### END PROLOGUE  DCFODE
!-----------------------------------------------------------------------
recursive subroutine dcfode (meth, elco, tesco)
    integer,intent(in)          :: meth
    real(wp),intent(inout) :: elco(13,12)
    real(wp),intent(out)   :: tesco(3,12)

    integer          :: i, ib, nq, nqm1, nqp1
    real(wp) :: agamq, fnq, fnqm1, pc(12), pint, ragq, rqfac, rq1fac, tsign, xpin

    select case (meth)
    case (1)
        elco(1,1) = 1.0_wp
        elco(2,1) = 1.0_wp
        tesco(1,1) = 0.0_wp
        tesco(2,1) = 2.0_wp
        tesco(1,2) = 1.0_wp
        tesco(3,12) = 0.0_wp
        pc(1) = 1.0_wp
        rqfac = 1.0_wp
        do nq = 2,12
            !-----------------------------------------------------------------------
            ! The PC array will contain the coefficients of the polynomial
            !     p(x) = (x+1)*(x+2)*...*(x+nq-1).
            ! Initially, p(x) = 1.
            !-----------------------------------------------------------------------
            rq1fac = rqfac
            rqfac = rqfac/nq
            nqm1 = nq - 1
            fnqm1 = nqm1
            nqp1 = nq + 1
            ! Form coefficients of p(x)*(x+nq-1). ----------------------------------
            pc(nq) = 0.0_wp
            do ib = 1,nqm1
                i = nqp1 - ib
                pc(i) = pc(i-1) + fnqm1*pc(i)
            enddo
            pc(1) = fnqm1*pc(1)
            ! Compute integral, -1 to 0, of p(x) and x*p(x). -----------------------
            pint = pc(1)
            xpin = pc(1)/2.0_wp
            tsign = 1.0_wp
            do i = 2,nq
                tsign = -tsign
                pint = pint + tsign*pc(i)/i
                xpin = xpin + tsign*pc(i)/(i+1)
            enddo
            ! Store coefficients in ELCO and TESCO. --------------------------------
            elco(1,nq) = pint*rq1fac
            elco(2,nq) = 1.0_wp
            do i = 2,nq
                elco(i+1,nq) = rq1fac*pc(i)/i
            enddo
            agamq = rqfac*xpin
            ragq = 1.0_wp/agamq
            tesco(2,nq) = ragq
            if (nq .lt. 12) tesco(1,nqp1) = ragq*rqfac/nqp1
            tesco(3,nqm1) = ragq
        enddo

    case (2)
        pc(1) = 1.0_wp
        rq1fac = 1.0_wp
        do nq = 1,5
            !-----------------------------------------------------------------------
            ! The PC array will contain the coefficients of the polynomial
            !     p(x) = (x+1)*(x+2)*...*(x+nq).
            ! Initially, p(x) = 1.
            !-----------------------------------------------------------------------
            fnq = nq
            nqp1 = nq + 1
            ! Form coefficients of p(x)*(x+nq). ------------------------------------
            pc(nqp1) = 0.0_wp
            do ib = 1,nq
                i = nq + 2 - ib
                pc(i) = pc(i-1) + fnq*pc(i)
            enddo
            pc(1) = fnq*pc(1)
            ! Store coefficients in ELCO and TESCO. --------------------------------
            do i = 1,nqp1
                elco(i,nq) = pc(i)/pc(2)
            enddo
            elco(2,nq) = 1.0_wp
            tesco(1,nq) = rq1fac
            tesco(2,nq) = nqp1/elco(1,nq)
            tesco(3,nq) = (nq+2)/elco(1,nq)
            rq1fac = rq1fac/fnq
        enddo
    case default
        stop '*dcfode* unknown value for meth'
    end select
end subroutine dcfode

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!! ddecbt(3f) -[M_odepack] Block-tridiagonal matrix decomposition routine.
!!
!!### DESCRIPTION
!! The input matrix contains three blocks of elements in each block-row,
!! including blocks in the (1,3) and (N,N-2) block positions.
!! DDECBT uses block Gauss elimination and Subroutines DGEFA and DGESL
!! for solution of blocks.  Partial pivoting is done within
!! block-rows only.
!!
!! Note: this version uses LINPACK routines DGEFA/DGESL instead of
!! of dec/sol for solution of blocks, and it uses the BLAS routine DDOT
!! for dot product calculations.
!!
!!### INPUT
!!
!! M
!!
!! : order of each block.
!!
!! N
!!
!! : number of blocks in each direction of the matrix.
!!   N must be 4 or more.  The complete matrix has order M*N.
!!
!! A
!!
!! : M by M by N array containing diagonal blocks.
!!   A(i,j,k) contains the (i,j) element of the k-th block.
!!
!! B
!!
!! : M by M by N array containing the super-diagonal blocks
!!   (in B(*,*,k) for k = 1,...,N-1) and the block in the (N,N-2)
!!   block position (in B(*,*,N)).
!!
!! C
!!
!! : M by M by N array containing the subdiagonal blocks
!!   (in C(*,*,k) for k = 2,3,...,N) and the block in the
!!   (1,3) block position (in C(*,*,1)).
!!
!! IP
!!
!! : integer array of length M*N for working storage.
!!
!!### OUTPUT
!!
!! A,B,C
!!
!! : M by M by N arrays containing the block-LU decomposition
!!   of the input matrix.
!!
!! IP
!!
!! : M by N array of pivot information.  IP(*,k) contains
!!   information for the k-th digonal block.
!!
!! IER
!!
!! : 0  if no trouble occurred, or
!!       = -1 if the input value of M or N was illegal, or
!!       = k  if a singular matrix was found in the k-th diagonal block.
!!
!! Use DSOLBT to solve the associated linear system.
!!
!! External routines required: DGEFA and DGESL (from LINPACK) and
!! DDOT (from the BLAS, or Basic Linear Algebra package).
!-----------------------------------------------------------------------
!  Written by A. C. Hindmarsh.
!  Latest revision:  November 10, 1983 (ACH)
!  Reference:  UCID-30150
!              Solution of Block-Tridiagonal Systems of Linear
!              Algebraic Equations
!              A.C. Hindmarsh
!              February 1977
!-----------------------------------------------------------------------
recursive subroutine ddecbt(M,N,A,B,C,Ip,Ier)
    !
    integer, intent(in) :: M
    integer,intent(in)          :: N
    real(wp),intent(inout) :: A(M,M,N)
    real(wp),intent(inout) :: B(M,M,N)
    real(wp),intent(inout) :: C(M,M,N)
    integer, intent(inout) :: Ip(M,N)
    integer, intent(inout)      :: Ier
    !
    real(wp) :: dpp
    integer :: i , j , k , km1 , nm1 , nm2
    !
    if ( M<1 .or. N<4 ) then
        Ier = -1
        return
    else
        nm1 = N - 1
        nm2 = N - 2
        ! Process the first block-row. -----------------------------------------
        call dgefa(A,M,M,Ip,Ier)
        k = 1
        if ( Ier==0 ) then
            do j = 1 , M
                call dgesl(A,M,M,Ip,B(1,j,1),0)
                call dgesl(A,M,M,Ip,C(1,j,1),0)
            enddo
            ! Adjust B(*,*,2). -----------------------------------------------------
            do j = 1 , M
                do i = 1 , M
                    dpp = ddot(M,C(i,1,2),M,C(1,j,1),1)
                    B(i,j,2) = B(i,j,2) - dpp
                enddo
            enddo
            ! Main loop.  Process block-rows 2 to N-1. -----------------------------
            do k = 2 , nm1
                km1 = k - 1
                do j = 1 , M
                    do i = 1 , M
                        dpp = ddot(M,C(i,1,k),M,B(1,j,km1),1)
                        A(i,j,k) = A(i,j,k) - dpp
                    enddo
                enddo
                call dgefa(A(1,1,k),M,M,Ip(1,k),Ier)
                if ( Ier/=0 ) then
                    Ier = k
                    return
                endif
                do j = 1 , M
                    call dgesl(A(1,1,k),M,M,Ip(1,k),B(1,j,k),0)
                enddo
            enddo
            ! Process last block-row and return. -----------------------------------
            do j = 1 , M
                do i = 1 , M
                    dpp = ddot(M,B(i,1,N),M,B(1,j,nm2),1)
                    C(i,j,N) = C(i,j,N) - dpp
                enddo
            enddo
            do j = 1 , M
                do i = 1 , M
                    dpp = ddot(M,C(i,1,N),M,B(1,j,nm1),1)
                    A(i,j,N) = A(i,j,N) - dpp
                enddo
            enddo
            call dgefa(A(1,1,N),M,M,Ip(1,N),Ier)
            k = N
            if ( Ier==0 ) return
        endif
    endif
    ! Error returns. -------------------------------------------------------
    Ier = k
end subroutine ddecbt

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!
!!### DESCRIPTION
!!  DINTDY computes interpolated values of the K-th derivative of the
!!  dependent variable vector y, and stores it in DKY.  This routine
!!  is called within the package with K = 0 and T = TOUT, but may
!!  also be called by the user for any K up to the current order.
!!  (See detailed instructions in the usage documentation.)
!!
!!  The computed values in DKY are gotten by interpolation using the
!!  Nordsieck history array YH.  This array corresponds uniquely to a
!!  vector-valued polynomial of degree NQCUR or less, and DKY is set
!!  to the K-th derivative of this polynomial at T.
!!  The formula for DKY is:
!!```text
!!               q
!!   DKY(i)  =  sum  c(j,K) * (T - tn)**(j-K) * h**(-j) * YH(i,j+1)
!!              j=K
!!```
!!  where  c(j,K) = j*(j-1)*...*(j-K+1), q = NQCUR, tn = TCUR, h = HCUR.
!!
!!  The quantities  nq = NQCUR, l = nq+1, N = NEQ, tn, and h are
!!  communicated by COMMON.  The above sum is done in reverse order.
!!  IFLAG is returned negative if either K or T is out of bounds.
!!
! ### SUBSIDIARY
! ### PURPOSE  Interpolate solution derivatives.
! ### TYPE      DOUBLE PRECISION (SINTDY-S, DINTDY-D)
! ### AUTHOR  Hindmarsh, Alan C., (LLNL)
! ### SEE ALSO  DLSODE
! ### ROUTINES CALLED  XERRWD
! ### COMMON BLOCKS    DLS001
! ### REVISION HISTORY  (YYMMDD)
!     19791129  DATE WRITTEN
!     19890501  Modified prologue to SLATEC/LDOC format.  (FNF)
!     19890503  Minor cosmetic changes.  (FNF)
!     19930809  Renamed to allow single/double precision versions. (ACH)
!     20010418  Reduced size of Common block /DLS001/. (ACH)
!     20031105  Restored 'own' variables to Common block /DLS001/, to
!               enable interrupt/restart feature. (ACH)
!     20050427  Corrected roundoff decrement in TP. (ACH)
!-----------------------------------------------------------------------
recursive subroutine dintdy(me,T,K,Yh,Nyh,Dky,Iflag)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    real(wp), intent(in) :: T
    integer, intent(in) :: K
    integer,intent(in)          :: Nyh
    real(wp),intent(in)    :: Yh(Nyh,*)
    real(wp),intent(inout) :: Dky(*)
    integer,intent(out)         :: Iflag
    !
    real(wp)     :: c , r , s , tp
    integer           :: i , ic , j , jb , jb2 , jj , jj1 , jp1
    character(len=80) :: msg
       !
    Iflag = 0
    if ( K<0 .or. K>me%dls1%nq ) then
        msg = 'DINTDY-  K (=I1) illegal      '
        call xerrwd(msg,30,51,0,1,K,0,0,0.0_wp,0.0_wp)
        Iflag = -1
        return
    endif
    tp = me%dls1%tn - me%dls1%hu - 100.0_wp*me%dls1%uround*sign(abs(me%dls1%tn)+abs(me%dls1%hu),me%dls1%hu)
    if ( (T-tp)*(T-me%dls1%tn)>0.0_wp ) then
        msg = 'DINTDY-  T (=R1) illegal      '
        call xerrwd(msg,30,52,0,0,0,0,1,T,0.0_wp)
        msg = '      T not in interval TCUR - HU (= R1) to TCUR (=R2)      '
        call xerrwd(msg,60,52,0,0,0,0,2,tp,me%dls1%tn)
        Iflag = -2
        return
    endif
    !
    s = (T-me%dls1%tn)/me%dls1%h
    ic = 1

    if ( K/=0 ) then
        jj1 = me%dls1%l - K
        do jj = jj1 , me%dls1%nq
            ic = ic*jj
        enddo
    endif

    c = ic

    do i = 1 , me%dls1%n
        Dky(i) = c*Yh(i,me%dls1%l)
    enddo

    if ( K/=me%dls1%nq ) then
        jb2 = me%dls1%nq - K
        do jb = 1 , jb2
            j = me%dls1%nq - jb
            jp1 = j + 1
            ic = 1
            if ( K/=0 ) then
                jj1 = jp1 - K
                do jj = jj1 , j
                    ic = ic*jj
                enddo
            endif
            c = ic
            do i = 1 , me%dls1%n
                Dky(i) = c*Yh(i,jp1) + s*Dky(i)
            enddo
        enddo
        if ( K==0 ) return
    endif

    r = me%dls1%h**(-K)

    do i = 1 , me%dls1%n
        Dky(i) = r*Dky(i)
    enddo

end subroutine dintdy

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine serves as an interface between the driver and
!! Subroutine DPREP.  It is called only if MITER is 1 or 2.
!! Tasks performed here are:
!!
!!  * call DPREP,
!!  * reset the required WM segment length LENWK,
!!  * move YH back to its final location (following WM in RWORK),
!!  * reset pointers for YH, SAVF, EWT, and ACOR, and
!!  * move EWT to its new position if ISTATE = 1.
!!
!! IPFLAG is an output error indication flag.  IPFLAG = 0 if there was
!! no trouble, and IPFLAG is the value of the DPREP error flag IPPER
!! if there was trouble in Subroutine DPREP.
!-----------------------------------------------------------------------
recursive subroutine diprep(me,Neq,Y,Rwork,Lrw,Ia,Ja,Ipflag,f,jac)
    use, intrinsic :: iso_c_binding, only: c_loc, c_f_pointer

    class(odepack_class), intent(inout) :: me   !! the solver state
    integer                     :: Neq(*)
    real(wp)               :: Y(*)
    integer,intent(in)          :: Lrw
    real(wp),intent(inout),target :: Rwork(Lrw)
    integer, pointer :: iwm(:)   !! the integer view of RWORK(LWM:), where the sparse
                                 !! solver keeps its integer data (LRAT integers per real)
    integer, intent(in) :: Ia(*)
    integer, intent(in) :: Ja(*)
    integer,intent(inout)       :: Ipflag
    external                    :: f
    external                    :: jac

    integer :: i, imax, lewtn, lyhd, lyhn

    !integer :: Iwork2(size(Rwork)*2) !SCRATCH SPACE

    Ipflag = 0
    ! ===============================================
    ! subroutine dprep (neq, y, yh, savf, ewt, ftem, ia, ja, wk, iwk, ipper, f, jac)
    ! integer          :: neq(*)
    ! double precision :: y(*)
    ! double precision :: yh(*)
    ! double precision :: savf(*)
    ! double precision :: ewt(*)
    ! double precision :: ftem(*)
    ! integer          :: ia(*)
    ! integer          :: ja(*)
    ! double precision :: wk(*)
    ! integer          :: iwk(*)
    ! integer          :: ipper
    ! external         :: f
    ! external         :: jac
    ! ===============================================
    !  Call DPREP to do matrix preprocessing operations. --------------------
    call c_f_pointer(c_loc(Rwork(me%dls1%lwm)), iwm, [me%dlss%lrat*(Lrw-me%dls1%lwm+1)])
    call dprep(me,Neq,Y, &
             & Rwork(me%dls1%lyh),Rwork(me%dls1%lsavf),Rwork(me%dls1%lewt), Rwork(me%dls1%lacor), &
             & Ia,Ja, &
             & Rwork(me%dls1%lwm), &
             & iwm, &
             & Ipflag, &
             & f,jac)

    me%dlss%lenwk = max(me%dlss%lreq,me%dlss%lwmin)
    if ( Ipflag<0 ) return
    !  If DPREP was successful, move YH to end of required space for WM. ----
    lyhn = me%dls1%lwm + me%dlss%lenwk
    if ( lyhn>me%dls1%lyh ) return
    lyhd = me%dls1%lyh - lyhn
    if ( lyhd/=0 ) then
        imax = lyhn - 1 + me%dlss%lenyhm
        do i = lyhn , imax
            Rwork(i) = Rwork(i+lyhd)
        enddo
        me%dls1%lyh = lyhn
    endif
    !  Reset pointers for SAVF, EWT, and ACOR. ------------------------------
    me%dls1%lsavf = me%dls1%lyh + me%dlss%lenyh
    lewtn = me%dls1%lsavf + me%dls1%n
    me%dls1%lacor = lewtn + me%dls1%n
    if ( me%dlss%istatc/=3 ) then
        !  If ISTATE = 1, move EWT (left) to its new position. ------------------
        if ( lewtn>me%dls1%lewt ) return
        do i = 1 , me%dls1%n
            Rwork(i+lewtn-1) = Rwork(i+me%dls1%lewt-1)
        enddo
    endif
    me%dls1%lewt = lewtn
end subroutine diprep

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine serves as an interface between the driver and
!! Subroutine DPREPI.  Tasks performed here are:
!!
!!  * call DPREPI,
!!  * reset the required WM segment length LENWK,
!!  * move YH back to its final location (following WM in RWORK),
!!  * reset pointers for YH, SAVR, EWT, and ACOR, and
!!  * move EWT to its new position if ISTATE = 0 or 1.
!!
!! IPFLAG is an output error indication flag.  IPFLAG = 0 if there was
!! no trouble, and IPFLAG is the value of the DPREPI error flag IPPER
!! if there was trouble in Subroutine DPREPI.
!-----------------------------------------------------------------------
recursive subroutine diprepi(me,Neq,Y,S,Rwork,Lrw,Ia,Ja,Ic,Jc,Ipflag,res,jac,adda)
    use, intrinsic :: iso_c_binding, only: c_loc, c_f_pointer
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer                        :: Neq(*)
    real(wp)                  :: Y(*)
    real(wp)                  :: S(*)
    integer, intent(in)           :: Lrw
    real(wp), intent(inout), target :: Rwork(Lrw)
    integer, pointer :: iwm(:)   !! the integer view of RWORK(LWM:), where the sparse
                                 !! solver keeps its integer data (LRAT integers per real)
    integer, intent(in) :: Ia(*)
    integer, intent(in) :: Ja(*)
    integer, intent(in) :: Ic(*)
    integer, intent(in) :: Jc(*)
    integer,intent(inout)          :: Ipflag
    external :: res
    external :: jac
    external :: adda

    integer :: i, imax, lewtn, lyhd, lyhn

    Ipflag = 0

    !  Call DPREPI to do matrix preprocessing operations. -------------------
    call c_f_pointer(c_loc(Rwork(me%dls1%lwm)), iwm, [me%dlss%lrat*(Lrw-me%dls1%lwm+1)])
    call dprepi(me,Neq,Y,S,Rwork(me%dls1%lyh),Rwork(me%dls1%lsavf),Rwork(me%dls1%lewt), &
              & Rwork(me%dls1%lacor),Ia,Ja,Ic,Jc,Rwork(me%dls1%lwm),iwm, &
              & Ipflag,res,jac,adda)

    me%dlss%lenwk = max(me%dlss%lreq,me%dlss%lwmin)
    if ( Ipflag < 0 ) return

    !  If DPREPI was successful, move YH to end of required space for WM. ---
    lyhn = me%dls1%lwm + me%dlss%lenwk
    if ( lyhn > me%dls1%lyh ) return
    lyhd = me%dls1%lyh - lyhn

    if ( lyhd /= 0 ) then
        imax = lyhn - 1 + me%dlss%lenyhm
        do i = lyhn, imax
            Rwork(i) = Rwork(i+lyhd)
        enddo
        me%dls1%lyh = lyhn
    endif

    !  Reset pointers for SAVR, EWT, and ACOR. ------------------------------
    me%dls1%lsavf = me%dls1%lyh + me%dlss%lenyh
    lewtn = me%dls1%lsavf + me%dls1%n
    me%dls1%lacor = lewtn + me%dls1%n

    if ( me%dlss%istatc /= 3 ) then
        !  If ISTATE = 1, move EWT (left) to its new position. ------------------
        if ( lewtn>me%dls1%lewt ) return
        do i = 1, me%dls1%n
            Rwork(i+lewtn-1) = Rwork(i+me%dls1%lewt-1)
        enddo
    endif

    me%dls1%lewt = lewtn

end subroutine diprepi

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### Name
!!   dlhin(3f) - [M_odepack] compute step size H0 to be attempted on
!!   the first step, when the user supplied value is absent
!!
!!### Synopsis
!!
!!        subroutine dlhin(Neq,N,T0,Y0,Ydot,f,Tout,Uround,Ewt,Itol,Atol,Y,Temp,H0,Niter,Ier)
!!
!!        integer                     :: Neq(*)
!!        integer                     :: N
!!        real(kind=dp),intent(in)    :: T0
!!        real(kind=dp)               :: Y0(*)
!!        real(kind=dp),intent(in)    :: Ydot(*)
!!        external                    :: f
!!        real(kind=dp),intent(in)    :: Tout
!!        real(kind=dp),intent(in)    :: Uround
!!        real(kind=dp)               :: Ewt(*)
!!        integer,intent(in)          :: Itol
!!        real(kind=dp),intent(in)    :: Atol(*)
!!        real(kind=dp)               :: Y(*)
!!        real(kind=dp)               :: Temp(*)
!!        real(kind=dp),intent(inout) :: H0
!!        integer, intent(out)        :: Niter
!!        integer, intent(out)        :: Ier
!!
!!### Description
!!
!! This routine computes the step size, H0, to be attempted on the
!! first step, when the user has not supplied a value for this.
!!
!! First we check that TOUT - T0 differs significantly from zero.  Then
!! an iteration is done to approximate the initial second derivative
!! and this is used to define H from WRMS-norm(H**2 * yddot / 2) = 1.
!! A bias factor of 1/2 is applied to the resulting h.
!! The sign of H0 is inferred from the initial values of TOUT and T0.
!!
!! Communication with DLHIN is done with the following variables:
!!
!! Call DLHIN(NEQ,N,T0,Y0,YDOT,F,TOUT,UROUND,EWT,ITOL,ATOL,Y,TEMP &
!! & H0,NITER,IER
!!
!! Subroutines called by DLHIN: F
!! Function routines called by DLHIN: DVNORM
!!
!!### INPUT OPTIONS
!!
!! NEQ
!!
!! : NEQ array of solver, passed to F.
!!
!! N
!!
!! : size of ODE system, input.
!!
!! T0
!!
!! : initial value of independent variable, input.
!!
!! Y0
!!
!! : vector of initial conditions, input.
!!
!! YDOT
!!
!! : vector of initial first derivatives, input.
!!
!! F
!!
!! : name of subroutine for right-hand side f(t,y), input.
!!
!! TOUT
!!
!! : first output value of independent variable
!!
!! UROUND
!!
!! : machine unit roundoff
!!
!! EWT, ITOL, ATOL
!!
!! : error weights and tolerance parameters
!! as described in the driver routine, input.
!!
!! Y, TEMP
!!
!! : work arrays of length N.
!!
!!### RETURNS
!!
!! H0
!!
!! : step size to be attempted, output.
!!
!! NITER
!!
!! : number of iterations (and of f evaluations) to compute H0,
!! output.
!!
!! IER
!!
!! : the error flag, returned with the value
!!       IER = 0  if no trouble occurred, or
!!       IER = -1 if TOUT and t0 are considered too close to proceed.
!-----------------------------------------------------------------------
recursive subroutine dlhin(me,Neq,N,T0,Y0,Ydot,f,Tout,Uround,Ewt,Itol,Atol,Y,Temp,H0,Niter,Ier)
    class(odepack_class), intent(inout) :: me   !! the solver state

    real(wp),parameter :: HALF = 0.50_wp , TWO = 2.0_wp , HUN = 100.0_wp , PT1 = 0.1_wp
    !
    integer                     :: Neq(*)
    integer, intent(in) :: N
    real(wp),intent(in)    :: T0
    real(wp), intent(in) :: Y0(*)
    real(wp),intent(in)    :: Ydot(*)
    procedure(ode_f) :: f
    real(wp),intent(in)    :: Tout
    real(wp),intent(in)    :: Uround
    real(wp), intent(in) :: Ewt(*)
    integer,intent(in)          :: Itol
    real(wp),intent(in)    :: Atol(*)
    real(wp)               :: Y(*)
    real(wp)               :: Temp(*)
    real(wp),intent(inout) :: H0
    integer, intent(out)        :: Niter
    integer, intent(out)        :: Ier

    real(wp) :: afi, atoli, delyi, hg, hlb, hnew, hrat, hub, t1, tdist, tround, yddnrm
    integer       :: i, iter

    Niter = 0
    tdist = abs(Tout-T0)
    tround = Uround*max(abs(T0),abs(Tout))
    if ( tdist < TWO*tround ) then
        !  Error return for TOUT - T0 too small. --------------------------------
        Ier = -1
        return
    else
        !
        !  Set a lower bound on H based on the roundoff level in T0 and TOUT. ---
        hlb = HUN*tround
        !  Set an upper bound on H based on TOUT-T0 and the initial Y and YDOT. -
        hub = PT1*tdist
        atoli = Atol(1)
        do i = 1 , N
            if ( Itol == 2 .or. Itol == 4 ) atoli = Atol(i)
            delyi = PT1*abs(Y0(i)) + atoli
            afi = abs(Ydot(i))
            if ( afi*hub > delyi ) hub = delyi/afi
        enddo
        !
        !  Set initial guess for H as geometric mean of upper and lower bounds. -
        iter = 0
        hg = sqrt(hlb*hub)
        !  If the bounds have crossed, exit with the mean value. ----------------
        if ( hub<hlb ) then
            H0 = hg
        else
            do
                !
                !  Looping point for iteration. -----------------------------------------
                !  Estimate the second derivative as a difference quotient in f. --------
                t1 = T0 + hg
                do i = 1 , N
                    Y(i) = Y0(i) + hg*Ydot(i)
                enddo
                call me%call_ode_f(f, Neq,t1,Y,Temp)
                do i = 1 , N
                    Temp(i) = (Temp(i)-Ydot(i))/hg
                enddo
                yddnrm = dvnorm(N,Temp,Ewt)
                !  Get the corresponding new value of H. --------------------------------
                if ( yddnrm*hub*hub>TWO ) then
                    hnew = sqrt(TWO/yddnrm)
                else
                    hnew = sqrt(hg*hub)
                endif
                iter = iter + 1
                !-----------------------------------------------------------------------
                !  Test the stopping conditions.
                !  Stop if the new and previous H values differ by a factor of .lt. 2.
                !  Stop if four iterations have been done.  Also, stop with previous H
                !  if hnew/hg .gt. 2 after first iteration, as this probably means that
                !  the second derivative value is bad because of cancellation error.
                !-----------------------------------------------------------------------
                if ( iter>=4 ) exit
                hrat = hnew/hg
                if ( (hrat>HALF) .and. (hrat<TWO) ) exit
                if ( (iter>=2) .and. (hnew>TWO*hg) ) then
                    hnew = hg
                    exit
                endif
                hg = hnew
            enddo
            !
            !  Iteration done.  Apply bounds, bias factor, and sign. ----------------
            H0 = hnew*HALF
            if ( H0<hlb ) H0 = hlb
            if ( H0>hub ) H0 = hub
        endif
    endif
    H0 = sign(H0,Tout-T0)
    !  Restore Y array from Y0, then exit. ----------------------------------
    Y(1:N) = Y0(1:N)
    Niter = iter
    Ier = 0
end subroutine dlhin

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! DPJIBT is called by DSTODI to compute and process the matrix
!! P = A - H*EL(1)*J, where J is an approximation to the Jacobian dr/dy,
!! and r = g(t,y) - A(t,y)*s.
!!
!! Here J is computed by the user-supplied
!! routine JAC if MITER = 1, or by finite differencing if MITER = 2.
!!
!! J is stored in WM, rescaled, and ADDA is called to generate P.
!!
!! P is then subjected to LU decomposition by DDECBT in preparation
!! for later solution of linear systems with P as coefficient matrix.
!!
!! In addition to variables described previously, communication
!! with DPJIBT uses the following:
!!
!! Y
!!
!! : array containing predicted values on entry.
!!
!! RTEM
!!
!! : work array of length N (ACOR in DSTODI).
!!
!! SAVR
!!
!! : array used for output only.  On output it contains the
!! residual evaluated at current values of t and y.
!!
!! S
!!
!! : array containing predicted values of dy/dt (SAVF in DSTODI).
!!
!! WM
!!
!! : real work space for matrices.  On output it contains the
!! LU decomposition of P.
!! Storage of matrix elements starts at WM(3).
!! WM also contains the following matrix-related data:
!! WM(1) = SQRT(UROUND), used in numerical Jacobian increments.
!!
!! IWM
!!
!! : integer work space containing pivot information, starting at
!! IWM(21).  IWM also contains block structure parameters
!! MB = IWM(1) and NB = IWM(2).
!! EL0
!!
!! : EL(1) (input).
!!
!! IERPJ
!!
!! : output error flag.
!!         = 0 if no trouble occurred,
!!         = 1 if the P matrix was found to be unfactorable,
!!         = IRES (= 2 or 3) if RES returned IRES = 2 or 3.
!!
!! JCUR
!!
!! : output flag = 1 to indicate that the Jacobian matrix
!! (or approximation) is now current.
!!
!! This routine also uses the Common variables EL0, H, TN, UROUND,
!! MITER, N, NFE, and NJE.
!-----------------------------------------------------------------------
recursive subroutine dpjibt(me,Neq,Y,Yh,Nyh,Ewt,Rtem,Savr,S,Wm,Iwm,res,jac,adda)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer, dimension(*) :: Neq
    real(wp),intent(inout), dimension(*) :: Y
    integer,intent(in) :: Nyh
    real(wp),intent(in), dimension(Nyh,*) :: Yh
    real(wp),intent(in), dimension(*) :: Ewt
    real(wp),intent(inout), dimension(*) :: Rtem
    real(wp),dimension(*) :: Savr
    real(wp),dimension(*) :: S
    real(wp),intent(inout), dimension(*) :: Wm
    integer, dimension(*) :: Iwm
    procedure(ode_res) :: res
    procedure(lsoibt_jac) :: jac
    procedure(lsoibt_adda) :: adda
    !
    real(wp) :: con, fac, hl0, r, srur
    integer :: i, ier, iia, iib, iic, ipa, ipb, ipc, ires, j, j1, j2, k, k1, lblox, lenp, lpb, lpc, mb, mbsq, mwid, nb
    !
    me%dls1%nje = me%dls1%nje + 1
    hl0 = me%dls1%h*me%dls1%el0
    me%dls1%ierpj = 0
    me%dls1%jcur = 1
    mb = Iwm(1)
    nb = Iwm(2)
    mbsq = mb*mb
    lblox = mbsq*nb
    lpb = 3 + lblox
    lpc = lpb + lblox
    lenp = 3*lblox
    if ( me%dls1%miter==2 ) then
        !
        !  If MITER = 2, make 3*MB + 1 calls to RES to approximate J. -----------
        ires = -1
        call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Savr,ires)
        me%dls1%nfe = me%dls1%nfe + 1
        if ( ires>1 ) then
            !  Error return for IRES = 2 or IRES = 3 return from RES. ---------------
            me%dls1%ierpj = ires
            return
        else
            mwid = 3*mb
            srur = Wm(1)
            do i = 1, lenp
                Wm(2+i) = 0.0_wp
            enddo
            do k = 1, 3
                do j = 1, mb
                    !          Increment Y(I) for group of column indices, and call RES. ----
                    j1 = j + (k-1)*mb
                    do i = j1, me%dls1%n, mwid
                        r = max(srur*abs(Y(i)),0.01_wp/Ewt(i))
                        Y(i) = Y(i) + r
                    enddo
                    call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Rtem,ires)
                    me%dls1%nfe = me%dls1%nfe + 1
                    if ( ires>1 ) then
                        me%dls1%ierpj = ires
                        return
                    else
                        do i = 1, me%dls1%n
                            Rtem(i) = Rtem(i) - Savr(i)
                        enddo
                        k1 = k
                        do i = j1, me%dls1%n, mwid
                            !            Get Jacobian elements in column I (block-column K1). -------
                            Y(i) = Yh(i,1)
                            r = max(srur*abs(Y(i)),0.01_wp/Ewt(i))
                            fac = -hl0/r
                            !            Compute and load elements PA(*,J,K1). ----------------------
                            iia = i - j
                            ipa = 2 + (j-1)*mb + (k1-1)*mbsq
                            do j2 = 1, mb
                                Wm(ipa+j2) = Rtem(iia+j2)*fac
                            enddo
                            if ( k1>1 ) then
                                !            Compute and load elements PB(*,J,K1-1). --------------------
                                iib = iia - mb
                                ipb = ipa + lblox - mbsq
                                do j2 = 1, mb
                                    Wm(ipb+j2) = Rtem(iib+j2)*fac
                                enddo
                            endif
                            if ( k1<nb ) then
                                !            Compute and load elements PC(*,J,K1+1). --------------------
                                iic = iia + mb
                                ipc = ipa + 2*lblox + mbsq
                                do j2 = 1, mb
                                    Wm(ipc+j2) = Rtem(iic+j2)*fac
                                enddo
                            endif
                            if ( k1==3 ) then
                                !            Compute and load elements PC(*,J,1). -----------------------
                                ipc = ipa - 2*mbsq + 2*lblox
                                do j2 = 1, mb
                                    Wm(ipc+j2) = Rtem(j2)*fac
                                enddo
                            endif
                            if ( k1==nb-2 ) then
                                !            Compute and load elements PB(*,J,NB). ----------------------
                                iib = me%dls1%n - mb
                                ipb = ipa + 2*mbsq + lblox
                                do j2 = 1, mb
                                    Wm(ipb+j2) = Rtem(iib+j2)*fac
                                enddo
                            endif
                            k1 = k1 + 3
                        enddo
                    endif
                enddo
            enddo
            !  RES call for first corrector iteration. ------------------------------
            ires = 1
            call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Savr,ires)
            me%dls1%nfe = me%dls1%nfe + 1
            if ( ires>1 ) then
                me%dls1%ierpj = ires
                return
            endif
        endif
    else
        !  If MITER = 1, call RES, then JAC, and multiply by scalar. ------------
        ires = 1
        call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Savr,ires)
        me%dls1%nfe = me%dls1%nfe + 1
        if ( ires>1 ) then
            me%dls1%ierpj = ires
            return
        else
            do i = 1, lenp
                Wm(i+2) = 0.0_wp
            enddo
            call me%call_lsoibt_jac(jac, Neq,me%dls1%tn,Y,S,mb,nb,Wm(3),Wm(lpb),Wm(lpc))
            con = -hl0
            do i = 1, lenp
                Wm(i+2) = Wm(i+2)*con
            enddo
        endif
    endif
    !  Add matrix A. --------------------------------------------------------
    call me%call_lsoibt_adda(adda, Neq,me%dls1%tn,Y,mb,nb,Wm(3),Wm(lpb),Wm(lpc))
    !  Do LU decomposition on P. --------------------------------------------
    call ddecbt(mb,nb,Wm(3),Wm(lpb),Wm(lpc),Iwm(21),ier)
    if ( ier/=0 ) me%dls1%ierpj = 1

end subroutine dpjibt

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! DPKSET is called by DSTODPK to interface with the user-supplied
!! routine JAC, to compute and process relevant parts of
!! the matrix P = I - H*EL(1)*J, where J is the Jacobian df/dy,
!! as need for preconditioning matrix operations later.
!!
!! In addition to variables described previously, communication
!! with DPKSET uses the following:
!!
!! Y
!!
!! : array containing predicted values on entry.
!!
!! YSV
!!
!! : array containing predicted y, to be saved (YH1 in DSTODPK).
!!
!! FTEM
!!
!! : work array of length N (ACOR in DSTODPK).
!!
!! SAVF
!!
!! : array containing f evaluated at predicted y.
!!
!! WM
!!
!! : real work space for matrices.
!! Space for preconditioning data starts at WM(LOCWP).
!!
!! IWM
!!
!! : integer work space.
!! Space for preconditioning data starts at IWM(LOCIWP).
!!
!! IERPJ
!!
!! : output error flag,  = 0 if no trouble, .gt. 0 if
!! JAC returned an error flag.
!!
!! JCUR
!!
!! : output flag = 1 to indicate that the Jacobian matrix
!! (or approximation) is now current.
!!
!! This routine also uses Common variables EL0, H, TN, IERPJ, JCUR, NJE.
!-----------------------------------------------------------------------
recursive subroutine dpkset(me,Neq,Y,Ysv,Ewt,Ftem,Savf,Wm,Iwm,f,jac)

    class(odepack_class), intent(inout) :: me   !! the solver state
    integer       :: Neq(*)
    real(wp) :: Y(*)
    real(wp) :: Ysv(*)
    real(wp) :: Ewt(*)
    real(wp) :: Ftem(*)
    real(wp) :: Savf(*)
    real(wp) :: Wm(*)
    integer       :: Iwm(*)
    external :: f
    procedure(lsodpk_jac) :: jac

    real(wp) :: hl0
    integer       :: ier

    me%dls1%ierpj = 0
    me%dls1%jcur = 1
    hl0 = me%dls1%el0*me%dls1%h
    call me%call_lsodpk_jac(jac, f,Neq,me%dls1%tn,Y,Ysv,Ewt,Savf,Ftem,hl0,Wm(me%dlpk%locwp),Iwm(me%dlpk%lociwp),ier)
    me%dls1%nje = me%dls1%nje + 1

    if ( ier /= 0 ) then
        me%dls1%ierpj = 1
    endif

end subroutine dpkset

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine performs preprocessing related to the sparse linear
!! systems that must be solved if MITER = 1 or 2.
!!
!! The operations that are performed here are:
!!
!!  * compute sparseness structure of Jacobian according to MOSS,
!!  * compute grouping of column indices (MITER = 2),
!!  * compute a new ordering of rows and columns of the matrix,
!!  * reorder JA corresponding to the new ordering,
!!  * perform a symbolic LU factorization of the matrix, and
!!  * set pointers for segments of the IWK/WK array.
!!
!! In addition to variables described previously, DPREP uses the
!! following for communication:
!!
!! YH
!!
!! : the history array.  Only the first column, containing the
!! current Y vector, is used.  Used only if MOSS .ne. 0.
!!
!! SAVF
!!
!! : a work array of length NEQ, used only if MOSS .ne. 0.
!!
!! EWT
!!
!! : array of length NEQ containing (inverted) error weights.
!! Used only if MOSS = 2 or if ISTATE = MOSS = 1.
!!
!! FTEM
!!
!! : a work array of length NEQ, identical to ACOR in the driver,
!! used only if MOSS = 2.
!!
!! WK
!!
!! : a real work array of length LENWK, identical to WM in
!! the driver.
!!
!! IWK
!!
!! : integer work array, assumed to occupy the same space as WK.
!!
!! LENWK
!!
!! : the length of the work arrays WK and IWK.
!!
!! ISTATC
!!
!! : a copy of the driver input argument ISTATE (= 1 on the
!! first call, = 3 on a continuation call).
!!
!! IYS
!!
!! : flag value from ODRV or CDRV.
!!
!! IPPER
!!
!! : output error flag with the following values and meanings:
!!          0  no error.
!!         -1  insufficient storage for internal structure pointers.
!!         -2  insufficient storage for JGROUP.
!!         -3  insufficient storage for ODRV.
!!         -4  other error flag from ODRV (should never occur).
!!         -5  insufficient storage for CDRV.
!!         -6  other error flag from CDRV.
!-----------------------------------------------------------------------
recursive subroutine dprep(me,Neq,Y,Yh,Savf,Ewt,Ftem,Ia,Ja,Wk,Iwk,Ipper,f,jac)
    implicit none
    class(odepack_class), intent(inout) :: me   !! the solver state

    integer                      :: Neq(*)
    real(wp),intent(inout)  :: Y(*)
    real(wp),intent(in)     :: Yh(*)
    real(wp),intent(inout)  :: Savf(*)
    real(wp),intent(in)     :: Ewt(*)
    real(wp)                :: Ftem(*)
    integer,intent(in)           :: Ia(*)
    integer,intent(in)           :: Ja(*)
    real(wp), intent(inout) :: Wk(*)
    integer,intent(inout)        :: Iwk(*)
    integer,intent(out)          :: Ipper
    procedure(ode_f) :: f
    procedure(lsodes_jac) :: jac

    real(wp) :: erwt, fac
    integer :: i, ibr, ier, ipil, ipiu, iptt1, iptt2, ldif, lenigp, liwk, maxg, np1, nzsut

    me%dlss%ibian = me%dlss%lrat*2
    me%dlss%ipian = me%dlss%ibian + 1
    np1 = me%dls1%n + 1
    me%dlss%ipjan = me%dlss%ipian + np1
    me%dlss%ibjan = me%dlss%ipjan - 1
    liwk = me%dlss%lenwk*me%dlss%lrat
    if ( me%dlss%ipjan+me%dls1%n-1>liwk ) then
        call wrapup400()
        return
    endif
    !  The structure of the Jacobian (IAN/JAN) comes from IA/JA (MOSS = 0),
    !  from NEQ calls to JAC (MOSS = 1), or from NEQ+1 calls to F (MOSS = 2).
    if ( me%dlss%moss/=0 ) then
        if ( me%dlss%istatc/=3 ) then
            !  ISTATE = 1 and MOSS .ne. 0.  Perturb Y for structure determination.
            do i = 1, me%dls1%n
                erwt = 1.0_wp/Ewt(i)
                fac = 1.0_wp + 1.0_wp/(i+1.0_wp)
                Y(i) = Y(i) + fac*sign(erwt,Y(i))
            enddo
        endif
        if ( me%dlss%istatc==3 .or. (me%dlss%moss/=1 .and. me%dlss%moss/=2) ) then
            !  ISTATE = 3 and MOSS .ne. 0.  Load Y from YH(*,1).
            do i = 1, me%dls1%n
                Y(i) = Yh(i)
            enddo
        endif
    endif
    select case (me%dlss%moss)
    case (1)
        if ( .not.structure_from_jac() ) return
    case (2)
        if ( .not.structure_from_f() ) return
    case default
        if ( .not.structure_from_ia_ja() ) return
    endselect
    if ( me%dlss%moss/=0 .and. me%dlss%istatc==1 ) then
        !  If ISTATE = 1 and MOSS .ne. 0, restore Y from YH. --------------------
        do i = 1, me%dls1%n
            Y(i) = Yh(i)
        enddo
    endif
    me%dlss%nnz = Iwk(me%dlss%ipian+me%dls1%n) - 1
    lenigp = 0
    me%dlss%ipigp = me%dlss%ipjan + me%dlss%nnz
    if ( me%dls1%miter==2 ) then
        !
        !  Compute grouping of column indices (MITER = 2). ----------------------
        maxg = np1
        me%dlss%ipjgp = me%dlss%ipjan + me%dlss%nnz
        me%dlss%ibjgp = me%dlss%ipjgp - 1
        me%dlss%ipigp = me%dlss%ipjgp + me%dls1%n
        iptt1 = me%dlss%ipigp + np1
        iptt2 = iptt1 + me%dls1%n
        me%dlss%lreq = iptt2 + me%dls1%n - 1
        if ( me%dlss%lreq>liwk ) then
            call wrapup500()
            return
        endif
        call jgroup(me%dls1%n,Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),maxg,me%dlss%ngp,Iwk(me%dlss%ipigp),Iwk(me%dlss%ipjgp), &
                    Iwk(iptt1),Iwk(iptt2),ier)
        if ( ier/=0 ) then
            call wrapup500()
            return
        endif
        lenigp = me%dlss%ngp + 1
    endif
    !
    !  Compute new ordering of rows/columns of Jacobian. --------------------
    me%dlss%ipr = me%dlss%ipigp + lenigp
    me%dlss%ipc = me%dlss%ipr
    me%dlss%ipic = me%dlss%ipc + me%dls1%n
    me%dlss%ipisp = me%dlss%ipic + me%dls1%n
    me%dlss%iprsp = (me%dlss%ipisp-2)/me%dlss%lrat + 2
    me%dlss%iesp = me%dlss%lenwk + 1 - me%dlss%iprsp
    if ( me%dlss%iesp<0 ) then
        call wrapup600()
        return
    endif
    ibr = me%dlss%ipr - 1
    do i = 1, me%dls1%n
        Iwk(ibr+i) = i
    enddo
    me%dlss%nsp = liwk + 1 - me%dlss%ipisp
    call odrv(me%dls1%n,Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),Wk,Iwk(me%dlss%ipr),Iwk(me%dlss%ipic),me%dlss%nsp, &
              Iwk(me%dlss%ipisp),1,me%dlss%iys)
    if ( me%dlss%iys==11*me%dls1%n+1 ) then
        !
        Ipper = -4
        return
    else
        if ( me%dlss%iys/=0 ) then
            call wrapup600()
            return
        endif
        !
        !  Reorder JAN and do symbolic LU factorization of matrix. --------------
        me%dlss%ipa = me%dlss%lenwk + 1 - me%dlss%nnz
        me%dlss%nsp = me%dlss%ipa - me%dlss%iprsp
        me%dlss%lreq = max(12*me%dls1%n/me%dlss%lrat,6*me%dls1%n/me%dlss%lrat+2*me%dls1%n+me%dlss%nnz) + 3
        me%dlss%lreq = me%dlss%lreq + me%dlss%iprsp - 1 + me%dlss%nnz
        if ( me%dlss%lreq>me%dlss%lenwk ) then
            call wrapup700()
            return
        endif
        me%dlss%iba = me%dlss%ipa - 1
        do i = 1, me%dlss%nnz
            Wk(me%dlss%iba+i) = 0.0_wp
        enddo
        me%dlss%ipisp = me%dlss%lrat*(me%dlss%iprsp-1) + 1

        call cdrv(me%dls1%n,Iwk(me%dlss%ipr),Iwk(me%dlss%ipc),Iwk(me%dlss%ipic), &
                & Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),Wk(me%dlss%ipa),Wk(me%dlss%ipa), &
                & Wk(me%dlss%ipa),me%dlss%nsp,Iwk(me%dlss%ipisp),Wk(me%dlss%iprsp),me%dlss%iesp,5,me%dlss%iys)

        me%dlss%lreq = me%dlss%lenwk - me%dlss%iesp
        if ( me%dlss%iys==10*me%dls1%n+1 ) then
            call wrapup700()
            return
        endif
        if ( me%dlss%iys/=0 ) then
            !
            Ipper = -6
            me%dlss%lreq = me%dlss%lenwk
            return
        else
            ipil = me%dlss%ipisp
            ipiu = ipil + 2*me%dls1%n + 1
            me%dlss%nzu = Iwk(ipil+me%dls1%n) - Iwk(ipil)
            me%dlss%nzl = Iwk(ipiu+me%dls1%n) - Iwk(ipiu)
            if ( me%dlss%lrat<=1 ) then
                call adjlr(me%dls1%n,Iwk(me%dlss%ipisp),ldif)
                me%dlss%lreq = me%dlss%lreq + ldif
            endif
            if ( me%dlss%lrat==2 .and. me%dlss%nnz==me%dls1%n ) me%dlss%lreq = me%dlss%lreq + 1
            me%dlss%nsp = me%dlss%nsp + me%dlss%lreq - me%dlss%lenwk
            me%dlss%ipa = me%dlss%lreq + 1 - me%dlss%nnz
            me%dlss%iba = me%dlss%ipa - 1
            Ipper = 0
            return
        endif
    endif

contains

    logical function structure_from_ia_ja() result(ok)
        !! MOSS = 0: the structure given by IA/JA, with diagonal entries added
        !! where missing
        integer :: i, j, jfound, k, kmax, kmin, knew
        ok = .false.
        knew = me%dlss%ipjan
        kmin = Ia(1)
        Iwk(me%dlss%ipian) = 1
        do j = 1, me%dls1%n
            jfound = 0
            kmax = Ia(j+1) - 1
            if ( kmin<=kmax ) then
                do k = kmin, kmax
                    i = Ja(k)
                    if ( i==j ) jfound = 1
                    if ( knew>liwk ) then
                        call wrapup400()
                        return
                    endif
                    Iwk(knew) = i
                    knew = knew + 1
                enddo
            endif
            if ( jfound/=1 ) then
                if ( knew>liwk ) then
                    call wrapup400()
                    return
                endif
                Iwk(knew) = j
                knew = knew + 1
            endif
            Iwk(me%dlss%ipian+j) = knew + 1 - me%dlss%ipjan
            kmin = kmax + 1
        enddo
        ok = .true.
    end function structure_from_ia_ja

    logical function structure_from_jac() result(ok)
        !! MOSS = 1: the structure from NEQ calls to JAC (the elements larger
        !! than SETH), with the diagonal
        integer :: i, j, k
        ok = .false.
        call me%call_ode_f(f, Neq,me%dls1%tn,Y,Savf)
        k = me%dlss%ipjan
        Iwk(me%dlss%ipian) = 1
        do j = 1, me%dls1%n
            if ( k>liwk ) then
                call wrapup400()
                return
            endif
            Iwk(k) = j
            k = k + 1
            do i = 1, me%dls1%n
                Savf(i) = 0.0_wp
            enddo
            call me%call_lsodes_jac(jac, Neq,me%dls1%tn,Y,j,Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),Savf)
            do i = 1, me%dls1%n
                if ( abs(Savf(i))>me%dlss%seth ) then
                    if ( i/=j ) then
                        if ( k>liwk ) then
                            call wrapup400()
                            return
                        endif
                        Iwk(k) = i
                        k = k + 1
                    endif
                endif
            enddo
            Iwk(me%dlss%ipian+j) = k + 1 - me%dlss%ipjan
        enddo
        ok = .true.
    end function structure_from_jac

    logical function structure_from_f() result(ok)
        !! MOSS = 2: the structure from NEQ+1 calls to F (the difference
        !! quotients larger than SETH), with the diagonal
        integer :: i, j, k
        real(wp) :: dq, dyj, erwt, yj
        ok = .false.
        k = me%dlss%ipjan
        Iwk(me%dlss%ipian) = 1
        call me%call_ode_f(f, Neq,me%dls1%tn,Y,Savf)
        do j = 1, me%dls1%n
            if ( k>liwk ) then
                call wrapup400()
                return
            endif
            Iwk(k) = j
            k = k + 1
            yj = Y(j)
            erwt = 1.0_wp/Ewt(j)
            dyj = sign(erwt,yj)
            Y(j) = yj + dyj
            call me%call_ode_f(f, Neq,me%dls1%tn,Y,Ftem)
            Y(j) = yj
            do i = 1, me%dls1%n
                dq = (Ftem(i)-Savf(i))/dyj
                if ( abs(dq)>me%dlss%seth ) then
                    if ( i/=j ) then
                        if ( k>liwk ) then
                            call wrapup400()
                            return
                        endif
                        Iwk(k) = i
                        k = k + 1
                    endif
                endif
            enddo
            Iwk(me%dlss%ipian+j) = k + 1 - me%dlss%ipjan
        enddo
        ok = .true.
    end function structure_from_f

    recursive subroutine wrapup400()
        Ipper = -1
        me%dlss%lreq = 2 + (2*me%dls1%n+1)/me%dlss%lrat
        me%dlss%lreq = max(me%dlss%lenwk+1,me%dlss%lreq)
    end subroutine wrapup400

    recursive subroutine wrapup500()
        Ipper = -2
        me%dlss%lreq = (me%dlss%lreq-1)/me%dlss%lrat + 1
    end subroutine wrapup500

    recursive subroutine wrapup600()
        Ipper = -3
        call cntnzu(me%dls1%n,Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),nzsut)
        me%dlss%lreq = me%dlss%lenwk - me%dlss%iesp + (3*me%dls1%n+4*nzsut-1)/me%dlss%lrat + 1
    end subroutine wrapup600

    recursive subroutine wrapup700()
        Ipper = -5
    end subroutine wrapup700

end subroutine dprep

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine performs preprocessing related to the sparse linear
!! systems that must be solved.
!!
!! The operations that are performed here are:
!!
!!  * compute sparseness structure of the iteration matrix
!!      P = A - con*J  according to MOSS,
!!  * compute grouping of column indices (MITER = 2),
!!  * compute a new ordering of rows and columns of the matrix,
!!  * reorder JA corresponding to the new ordering,
!!  * perform a symbolic LU factorization of the matrix, and
!!  * set pointers for segments of the IWK/WK array.
!!
!! In addition to variables described previously, DPREPI uses the
!! following for communication:
!!
!! YH
!!
!! : the history array.  Only the first column, containing the
!! current Y vector, is used.  Used only if MOSS .ne. 0.
!!
!! S
!!
!! : array of length NEQ, identical to YDOTI in the driver, used
!! only if MOSS .ne. 0.
!!
!! SAVR
!!
!! : a work array of length NEQ, used only if MOSS .ne. 0.
!!
!! EWT
!!
!! : array of length NEQ containing (inverted) error weights.
!! Used only if MOSS = 2 or 4 or if ISTATE = MOSS = 1.
!!
!! RTEM
!!
!! : a work array of length NEQ, identical to ACOR in the driver,
!! used only if MOSS = 2 or 4.
!!
!! WK
!!
!! : a real work array of length LENWK, identical to WM in
!! the driver.
!!
!! IWK
!!
!! : integer work array, assumed to occupy the same space as WK.
!!
!! LENWK
!!
!! : the length of the work arrays WK and IWK.
!!
!! ISTATC
!!
!! : a copy of the driver input argument ISTATE (= 1 on the
!! first call, = 3 on a continuation call).
!!
!! IYS
!!
!! : flag value from ODRV or CDRV.
!!
!! IPPER
!!
!! : output error flag, with the following values and meanings:
!!        =   0  no error.
!!        =  -1  insufficient storage for internal structure pointers.
!!        =  -2  insufficient storage for JGROUP.
!!        =  -3  insufficient storage for ODRV.
!!        =  -4  other error flag from ODRV (should never occur).
!!        =  -5  insufficient storage for CDRV.
!!        =  -6  other error flag from CDRV.
!!        =  -7  if the RES routine returned error flag IRES = IER = 2.
!!        =  -8  if the RES routine returned error flag IRES = IER = 3.
!-----------------------------------------------------------------------
recursive subroutine dprepi(me,Neq,Y,S,Yh,Savr,Ewt,Rtem,Ia,Ja,Ic,Jc,Wk,Iwk,Ipper,res,jac,adda)
    implicit none
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer                     :: Neq(*)
    real(wp),intent(inout) :: Y(*)
    real(wp)               :: S(*)
    real(wp),intent(in)    :: Yh(*)
    real(wp),intent(inout) :: Savr(*)
    real(wp),intent(in)    :: Ewt(*)
    real(wp),intent(inout) :: Rtem(*)
    integer,intent(in)          :: Ia(*)
    integer,intent(in)          :: Ja(*)
    integer,intent(in)          :: Ic(*)
    integer,intent(in)          :: Jc(*)
    real(wp),intent(inout) :: Wk(*)
    integer,intent(inout)       :: Iwk(*)
    integer,intent(out)         :: Ipper
    procedure(ode_res) :: res
    procedure(lsodis_jac) :: jac
    procedure(lsodis_adda) :: adda

    real(wp) :: erwt, fac
    integer :: i, ibr, ier, ipil, ipiu, iptt1, iptt2, ldif, lenigp, lenwk1, liwk, maxg, np1, nzsut, status
    ! the results of the structure determination:
    integer, parameter :: ok = 0          !! done
    integer, parameter :: full = 1        !! not enough storage (IPPER = -1)
    integer, parameter :: res_error = 2   !! RES returned IER > 1 (IPPER = -IER - 5)

    me%dlss%ibian = me%dlss%lrat*2
    me%dlss%ipian = me%dlss%ibian + 1
    np1 = me%dls1%n + 1
    me%dlss%ipjan = me%dlss%ipian + np1
    me%dlss%ibjan = me%dlss%ipjan - 1
    lenwk1 = me%dlss%lenwk - me%dls1%n
    liwk = me%dlss%lenwk*me%dlss%lrat
    if ( me%dlss%moss==0 ) liwk = liwk - me%dls1%n
    if ( me%dlss%moss==1 .or. me%dlss%moss==2 ) liwk = lenwk1*me%dlss%lrat
    if ( me%dlss%ipjan+me%dls1%n-1>liwk ) then
        call not_enough_storage()
        return
    endif
    !  The structure (IAN/JAN) of the iteration matrix comes from IA/JA and
    !  IC/JC (MOSS = 0), from JAC and ADDA (MOSS = 1), from RES and ADDA
    !  (MOSS = 2), from IA/JA and JAC (MOSS = 3), or from IA/JA and RES
    !  (MOSS = 4).
    if ( me%dlss%moss/=0 ) then
        if ( me%dlss%istatc/=3 ) then
            !  ISTATE = 1 and MOSS .ne. 0.  Perturb Y for structure determination.
            !  Initialize S with random nonzero elements for structure determination.
            do i = 1, me%dls1%n
                erwt = 1.0_wp/Ewt(i)
                fac = 1.0_wp + 1.0_wp/(i+1.0_wp)
                Y(i) = Y(i) + fac*sign(erwt,Y(i))
                S(i) = 1.0_wp + fac*erwt
            enddo
        endif
        if ( me%dlss%istatc==3 .or. me%dlss%moss<1 .or. me%dlss%moss>4 ) then
            !  ISTATE = 3 and MOSS .ne. 0. Load Y from YH(*,1) and S from YH(*,2).
            do i = 1, me%dls1%n
                Y(i) = Yh(i)
                S(i) = Yh(me%dls1%n+i)
            enddo
        endif
    endif
    select case (me%dlss%moss)
    case (1)
        status = structure_from_jac_adda()
    case (2)
        status = structure_from_res_adda()
    case (3)
        status = structure_from_ia_ja_jac()
    case (4)
        status = structure_from_ia_ja_res()
    case default
        status = structure_from_ia_ja_ic_jc()
    endselect
    select case (status)
    case (full)
        call not_enough_storage()
        return
    case (res_error)
        Ipper = -ier - 5
        me%dlss%lreq = 2 + (2*me%dls1%n+1)/me%dlss%lrat
        return
    endselect

    !  If ISTATE = 0 or 1 and MOSS .ne. 0, restore Y from YH.
    if ( me%dlss%moss/=0 .and. me%dlss%istatc/=3 ) then
        do i = 1, me%dls1%n
            Y(i) = Yh(i)
        enddo
    endif
    me%dlss%nnz = Iwk(me%dlss%ipian+me%dls1%n) - 1
    Ipper = 0
    me%dlss%ngp = 0
    lenigp = 0
    me%dlss%ipigp = me%dlss%ipjan + me%dlss%nnz
    if ( me%dls1%miter==2 ) then
        !  Compute grouping of column indices (MITER = 2).
        maxg = np1
        me%dlss%ipjgp = me%dlss%ipjan + me%dlss%nnz
        me%dlss%ibjgp = me%dlss%ipjgp - 1
        me%dlss%ipigp = me%dlss%ipjgp + me%dls1%n
        iptt1 = me%dlss%ipigp + np1
        iptt2 = iptt1 + me%dls1%n
        me%dlss%lreq = iptt2 + me%dls1%n - 1
        if ( me%dlss%lreq>liwk ) then
            call not_enough_storage_for_jgroup()
            return
        endif
        call jgroup(me%dls1%n,Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),maxg,me%dlss%ngp,Iwk(me%dlss%ipigp),Iwk(me%dlss%ipjgp), &
                    Iwk(iptt1),Iwk(iptt2),ier)
        if ( ier/=0 ) then
            call not_enough_storage_for_jgroup()
            return
        endif
        lenigp = me%dlss%ngp + 1
    endif
    !  Compute new ordering of rows/columns of Jacobian.
    me%dlss%ipr = me%dlss%ipigp + lenigp
    me%dlss%ipc = me%dlss%ipr
    me%dlss%ipic = me%dlss%ipc + me%dls1%n
    me%dlss%ipisp = me%dlss%ipic + me%dls1%n
    me%dlss%iprsp = (me%dlss%ipisp-2)/me%dlss%lrat + 2
    me%dlss%iesp = me%dlss%lenwk + 1 - me%dlss%iprsp
    if ( me%dlss%iesp<0 ) then
        call not_enough_storage_for_odrv()
        return
    endif
    ibr = me%dlss%ipr - 1
    do i = 1, me%dls1%n
        Iwk(ibr+i) = i
    enddo
    me%dlss%nsp = liwk + 1 - me%dlss%ipisp
    call odrv(me%dls1%n,Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),Wk,Iwk(me%dlss%ipr),Iwk(me%dlss%ipic),me%dlss%nsp, &
              Iwk(me%dlss%ipisp),1,me%dlss%iys)
    if ( me%dlss%iys==11*me%dls1%n+1 ) then
        Ipper = -4
        return
    endif
    if ( me%dlss%iys/=0 ) then
        call not_enough_storage_for_odrv()
        return
    endif
    !  Reorder JAN and do symbolic LU factorization of matrix.
    me%dlss%ipa = me%dlss%lenwk + 1 - me%dlss%nnz
    me%dlss%nsp = me%dlss%ipa - me%dlss%iprsp
    me%dlss%lreq = max(12*me%dls1%n/me%dlss%lrat,6*me%dls1%n/me%dlss%lrat+2*me%dls1%n+me%dlss%nnz) + 3
    me%dlss%lreq = me%dlss%lreq + me%dlss%iprsp - 1 + me%dlss%nnz
    if ( me%dlss%lreq>me%dlss%lenwk ) then
        Ipper = -5
        return
    endif
    me%dlss%iba = me%dlss%ipa - 1
    do i = 1, me%dlss%nnz
        Wk(me%dlss%iba+i) = 0.0_wp
    enddo
    me%dlss%ipisp = me%dlss%lrat*(me%dlss%iprsp-1) + 1
    call cdrv(me%dls1%n,Iwk(me%dlss%ipr),Iwk(me%dlss%ipc),Iwk(me%dlss%ipic),Iwk(me%dlss%ipian), &
            & Iwk(me%dlss%ipjan),Wk(me%dlss%ipa),Wk(me%dlss%ipa), &
            & Wk(me%dlss%ipa),me%dlss%nsp,Iwk(me%dlss%ipisp),Wk(me%dlss%iprsp),me%dlss%iesp,5,me%dlss%iys)
    me%dlss%lreq = me%dlss%lenwk - me%dlss%iesp
    if ( me%dlss%iys==10*me%dls1%n+1 ) then
        Ipper = -5
        return
    endif
    if ( me%dlss%iys/=0 ) then
        Ipper = -6
        me%dlss%lreq = me%dlss%lenwk
        return
    endif
    ipil = me%dlss%ipisp
    ipiu = ipil + 2*me%dls1%n + 1
    me%dlss%nzu = Iwk(ipil+me%dls1%n) - Iwk(ipil)
    me%dlss%nzl = Iwk(ipiu+me%dls1%n) - Iwk(ipiu)
    if ( me%dlss%lrat<=1 ) then
        call adjlr(me%dls1%n,Iwk(me%dlss%ipisp),ldif)
        me%dlss%lreq = me%dlss%lreq + ldif
    endif
    if ( me%dlss%lrat==2 .and. me%dlss%nnz==me%dls1%n ) me%dlss%lreq = me%dlss%lreq + 1
    me%dlss%nsp = me%dlss%nsp + me%dlss%lreq - me%dlss%lenwk
    me%dlss%ipa = me%dlss%lreq + 1 - me%dlss%nnz
    me%dlss%iba = me%dlss%ipa - 1
    Ipper = 0

contains

    subroutine not_enough_storage()
        !! IPPER = -1: not enough storage for the structure (LREQ is a
        !! lower bound for what is needed)
        Ipper = -1
        me%dlss%lreq = 2 + (2*me%dls1%n+1)/me%dlss%lrat
        me%dlss%lreq = max(me%dlss%lenwk+1,me%dlss%lreq)
    end subroutine not_enough_storage

    subroutine not_enough_storage_for_jgroup()
        !! IPPER = -2: not enough storage for the column grouping (JGROUP)
        Ipper = -2
        me%dlss%lreq = (me%dlss%lreq-1)/me%dlss%lrat + 1
    end subroutine not_enough_storage_for_jgroup

    subroutine not_enough_storage_for_odrv()
        !! IPPER = -3: not enough storage for the reordering (ODRV)
        Ipper = -3
        call cntnzu(me%dls1%n,Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),nzsut)
        me%dlss%lreq = me%dlss%lenwk - me%dlss%iesp + (3*me%dls1%n+4*nzsut-1)/me%dlss%lrat + 1
    end subroutine not_enough_storage_for_odrv

    integer function structure_from_ia_ja_ic_jc() result(status)
        !! MOSS = 0: the union of the structures of A (IA/JA) and dr/dy (IC/JC)
        integer :: i, j, k, kamax, kamin, kcmax, kcmin, knew
        status = full
        knew = me%dlss%ipjan
        kamin = Ia(1)
        kcmin = Ic(1)
        Iwk(me%dlss%ipian) = 1
        do j = 1, me%dls1%n
            do i = 1, me%dls1%n
                Iwk(liwk+i) = 0
            enddo
            kamax = Ia(j+1) - 1
            if ( kamin<=kamax ) then
                do k = kamin, kamax
                    i = Ja(k)
                    Iwk(liwk+i) = 1
                    if ( knew>liwk ) return
                    Iwk(knew) = i
                    knew = knew + 1
                enddo
            endif
            kamin = kamax + 1
            kcmax = Ic(j+1) - 1
            if ( kcmin<=kcmax ) then
                do k = kcmin, kcmax
                    i = Jc(k)
                    if ( Iwk(liwk+i)==0 ) then
                        if ( knew>liwk ) return
                        Iwk(knew) = i
                        knew = knew + 1
                    endif
                enddo
            endif
            Iwk(me%dlss%ipian+j) = knew + 1 - me%dlss%ipjan
            kcmin = kcmax + 1
        enddo
        status = ok
    end function structure_from_ia_ja_ic_jc

    integer function structure_from_jac_adda() result(status)
        !! MOSS = 1: the structure from the user-supplied JAC and ADDA.
        !! A dummy call to RES allows the user to create temporaries for JAC.
        integer :: i, j, k, ljfo
        ier = 1
        call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Savr,ier)
        if ( ier>1 ) then
            status = res_error
            return
        endif
        status = full
        do i = 1, me%dls1%n
            Savr(i) = 0.0_wp
            Wk(lenwk1+i) = 0.0_wp
        enddo
        k = me%dlss%ipjan
        Iwk(me%dlss%ipian) = 1
        do j = 1, me%dls1%n
            call me%call_lsodis_adda(adda, Neq,me%dls1%tn,Y,j,Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),Wk(lenwk1+1))
            call me%call_lsodis_jac(jac, Neq,me%dls1%tn,Y,S,j,Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),Savr)
            do i = 1, me%dls1%n
                ljfo = lenwk1 + i
                if ( Wk(ljfo)==0.0_wp ) then
                    if ( Savr(i)==0.0_wp ) cycle
                    Savr(i) = 0.0_wp
                else
                    Wk(ljfo) = 0.0_wp
                    Savr(i) = 0.0_wp
                endif
                if ( k>liwk ) return
                Iwk(k) = i
                k = k + 1
            enddo
            Iwk(me%dlss%ipian+j) = k + 1 - me%dlss%ipjan
        enddo
        status = ok
    end function structure_from_jac_adda

    integer function structure_from_res_adda() result(status)
        !! MOSS = 2: the structure from N + 1 calls to RES, and ADDA
        integer :: i, j, k, ljfo
        real(wp) :: erwt, yj
        do i = 1, me%dls1%n
            Wk(lenwk1+i) = 0.0_wp
        enddo
        k = me%dlss%ipjan
        Iwk(me%dlss%ipian) = 1
        ier = -1
        if ( me%dls1%miter==1 ) ier = 1
        call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Savr,ier)
        if ( ier>1 ) then
            status = res_error
            return
        endif
        do j = 1, me%dls1%n
            call me%call_lsodis_adda(adda, Neq,me%dls1%tn,Y,j,Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),Wk(lenwk1+1))
            yj = Y(j)
            erwt = 1.0_wp/Ewt(j)
            Y(j) = yj + sign(erwt,yj)
            call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Rtem,ier)
            if ( ier>1 ) then
                status = res_error   ! (bug 3: the original returned without IPPER)
                return
            endif
            Y(j) = yj
            do i = 1, me%dls1%n
                ljfo = lenwk1 + i
                if ( Wk(ljfo)/=0.0_wp ) then
                    Wk(ljfo) = 0.0_wp
                elseif ( Rtem(i)==Savr(i) ) then
                    cycle
                endif
                if ( k>liwk ) then
                    status = full
                    return
                endif
                Iwk(k) = i
                k = k + 1
            enddo
            Iwk(me%dlss%ipian+j) = k + 1 - me%dlss%ipjan
        enddo
        status = ok
    end function structure_from_res_adda

    integer function structure_from_ia_ja_jac() result(status)
        !! MOSS = 3: the structure of A from IA/JA, and of dr/dy from JAC.
        !! A dummy call to RES allows the user to create temporaries for JAC.
        integer :: i, j, k, kamax, kamin, knew
        ier = 1
        call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Savr,ier)
        if ( ier>1 ) then
            status = res_error
            return
        endif
        status = full
        do i = 1, me%dls1%n
            Savr(i) = 0.0_wp
        enddo
        knew = me%dlss%ipjan
        kamin = Ia(1)
        Iwk(me%dlss%ipian) = 1
        do j = 1, me%dls1%n
            call me%call_lsodis_jac(jac, Neq,me%dls1%tn,Y,S,j,Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),Savr)
            kamax = Ia(j+1) - 1
            if ( kamin<=kamax ) then
                do k = kamin, kamax
                    i = Ja(k)
                    Savr(i) = 0.0_wp
                    if ( knew>liwk ) return
                    Iwk(knew) = i
                    knew = knew + 1
                enddo
            endif
            kamin = kamax + 1
            do i = 1, me%dls1%n
                if ( Savr(i)/=0.0_wp ) then
                    Savr(i) = 0.0_wp
                    if ( knew>liwk ) return
                    Iwk(knew) = i
                    knew = knew + 1
                endif
            enddo
            Iwk(me%dlss%ipian+j) = knew + 1 - me%dlss%ipjan
        enddo
        status = ok
    end function structure_from_ia_ja_jac

    integer function structure_from_ia_ja_res() result(status)
        !! MOSS = 4: the structure of A from IA/JA, and of dr/dy from N + 1
        !! calls to RES
        integer :: i, j, k, kamax, kamin, knew
        real(wp) :: erwt, yj
        knew = me%dlss%ipjan
        kamin = Ia(1)
        Iwk(me%dlss%ipian) = 1
        ier = -1
        if ( me%dls1%miter==1 ) ier = 1
        call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Savr,ier)
        if ( ier>1 ) then
            status = res_error
            return
        endif
        do j = 1, me%dls1%n
            yj = Y(j)
            erwt = 1.0_wp/Ewt(j)
            Y(j) = yj + sign(erwt,yj)
            call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Rtem,ier)
            if ( ier>1 ) then
                status = res_error   ! (bug 3: the original returned without IPPER)
                return
            endif
            Y(j) = yj
            kamax = Ia(j+1) - 1
            if ( kamin<=kamax ) then
                do k = kamin, kamax
                    i = Ja(k)
                    Rtem(i) = Savr(i)
                    if ( knew>liwk ) then
                        status = full
                        return
                    endif
                    Iwk(knew) = i
                    knew = knew + 1
                enddo
            endif
            kamin = kamax + 1
            do i = 1, me%dls1%n
                if ( Rtem(i)/=Savr(i) ) then
                    if ( knew>liwk ) then
                        status = full
                        return
                    endif
                    Iwk(knew) = i
                    knew = knew + 1
                endif
            enddo
            Iwk(me%dlss%ipian+j) = knew + 1 - me%dlss%ipjan
        enddo
        status = ok
    end function structure_from_ia_ja_res

end subroutine dprepi

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!!    dprepj(3f) - [M_odepack] Compute and process Newton iteration matrix.
!!
!!### DESCRIPTION
!!  DPREPJ is called by DSTODE to compute and process the matrix
!!  P = I - h*el(1)*J , where J is an approximation to the Jacobian.
!!
!!  Here J is computed by the user-supplied routine JAC if
!!  MITER = 1 or 4, or by finite differencing if MITER = 2, 3, or 5.
!!
!!  If MITER = 3, a diagonal approximation to J is used.
!!
!!  J is stored in WM and replaced by P.  If MITER .ne. 3, P is then
!!  subjected to LU decomposition in preparation for later solution
!!  of linear systems with P as coefficient matrix.  This is done
!!  by DGEFA if MITER = 1 or 2, and by DGBFA if MITER = 4 or 5.
!!
!!  In addition to variables described in DSTODE and DLSODE prologues,
!!  communication with DPREPJ uses the following:
!!
!!  Y
!!
!!  : array containing predicted values on entry.
!!
!!  FTEM
!!
!!  : work array of length N (ACOR in DSTODE).
!!
!!  SAVF
!!
!!  : array containing f evaluated at predicted y.
!!
!!  WM
!!
!!  : real work space for matrices.  On output it contains the
!!    inverse diagonal matrix if MITER = 3 and the LU decomposition
!!    of P if MITER is 1, 2 , 4, or 5.
!!    Storage of matrix elements starts at WM(3).
!!    WM also contains the following matrix-related data:
!!    WM(1) = SQRT(UROUND), used in numerical Jacobian increments.
!!    WM(2) = H*EL0, saved for later use if MITER = 3.
!!
!!  IWM
!!
!!  : integer work space containing pivot information, starting at
!!    IWM(21), if MITER is 1, 2, 4, or 5.  IWM also contains band
!!    parameters ML = IWM(1) and MU = IWM(2) if MITER is 4 or 5.
!!
!!  EL0
!!
!!  : EL(1) (input).
!!
!!  IERPJ
!!
!!  : output error flag,  = 0 if no trouble, .gt. 0 if
!!    P matrix found to be singular.
!!
!!  JCUR
!!
!!  : output flag = 1 to indicate that the Jacobian matrix
!!    (or approximation) is now current.
!!
!!  This routine also uses the COMMON variables EL0, H, TN, UROUND,
!!  MITER, N, NFE, and NJE.
!!
! ### BEGIN PROLOGUE  DPREPJ
! ### SUBSIDIARY
! ### TYPE      DOUBLE PRECISION (SPREPJ-S, DPREPJ-D)
! ### AUTHOR  Hindmarsh, Alan C., (LLNL)
! ### SEE ALSO  DLSODE
! ### ROUTINES CALLED  DGBFA, DGEFA, DVNORM
! ### COMMON BLOCKS    DLS001
! ### REVISION HISTORY  (YYMMDD)
!     19791129  DATE WRITTEN
!     19890501  Modified prologue to SLATEC/LDOC format.  (FNF)
!     19890504  Minor cosmetic changes.  (FNF)
!     19930809  Renamed to allow single/double precision versions. (ACH)
!     19010418  Reduced size of Common block /DLS001/. (ACH)
!     19031105  Restored 'own' variables to Common block /DLS001/, to
!               enable interrupt/restart feature. (ACH)
! ### END PROLOGUE  DPREPJ
! **End
!-----------------------------------------------------------------------
recursive subroutine dprepj(me,Neq,Y,Yh,Nyh,Ewt,Ftem,Savf,Wm,Iwm,f,jac)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer                     :: Neq(*)
    real(wp),intent(inout) :: Y(*)
    integer, intent(in)         :: Nyh
    real(wp),intent(in)    :: Yh(Nyh,*)
    real(wp), intent(in) :: Ewt(*)
    real(wp),intent(inout) :: Ftem(*)
    real(wp), intent(in) :: Savf(*)
    real(wp),intent(inout) :: Wm(*)
    integer :: Iwm(*)
    procedure(ode_f) :: f
    procedure(ode_jac) :: jac
    !
    real(wp) :: con, di, fac, hl0, r, r0, srur, yi, yj, yjj
    integer :: i, i1, i2, ier, ii, j, j1, jj, lenp, mba, mband, meb1, meband, ml, ml3, mu, np1
    !
    me%dls1%nje = me%dls1%nje + 1
    me%dls1%ierpj = 0
    me%dls1%jcur = 1
    hl0 = me%dls1%h*me%dls1%el0
    select case (me%dls1%miter)
    case (2)
        !  If MITER = 2, make N calls to F to approximate J. --------------------
        fac = dvnorm(me%dls1%n,Savf,Ewt)
        r0 = 1000.0_wp*abs(me%dls1%h)*me%dls1%uround*me%dls1%n*fac
        if ( r0==0.0_wp ) r0 = 1.0_wp
        srur = Wm(1)
        j1 = 2
        do j = 1 , me%dls1%n
            yj = Y(j)
            r = max(srur*abs(yj),r0/Ewt(j))
            Y(j) = Y(j) + r
            fac = -hl0/r
            call me%call_ode_f(f, Neq,me%dls1%tn,Y,Ftem)
            do i = 1 , me%dls1%n
                Wm(i+j1) = (Ftem(i)-Savf(i))*fac
            enddo
            Y(j) = yj
            j1 = j1 + me%dls1%n
        enddo
        me%dls1%nfe = me%dls1%nfe + me%dls1%n
    case (3)
        !  If MITER = 3, construct a diagonal approximation to J and P. ---------
        Wm(2) = hl0
        r = me%dls1%el0*0.1_wp
        do i = 1 , me%dls1%n
            Y(i) = Y(i) + r*(me%dls1%h*Savf(i)-Yh(i,2))
        enddo
        call me%call_ode_f(f, Neq,me%dls1%tn,Y,Wm(3))
        me%dls1%nfe = me%dls1%nfe + 1
        do i = 1 , me%dls1%n
            r0 = me%dls1%h*Savf(i) - Yh(i,2)
            di = 0.1_wp*r0 - me%dls1%h*(Wm(i+2)-Savf(i))
            Wm(i+2) = 1.0_wp
            if ( abs(r0)>=me%dls1%uround/Ewt(i) ) then
                if ( abs(di)==0.0_wp ) then
                    me%dls1%ierpj = 1
                    return
                else
                    Wm(i+2) = 0.1_wp*r0/di
                endif
            endif
        enddo
        return
    case (4)
        !  If MITER = 4, call JAC and multiply by scalar. -----------------------
        ml = Iwm(1)
        mu = Iwm(2)
        ml3 = ml + 3
        mband = ml + mu + 1
        meband = mband + ml
        lenp = meband*me%dls1%n
        do i = 1 , lenp
            Wm(i+2) = 0.0_wp
        enddo
        call me%call_ode_jac(jac, Neq,me%dls1%tn,Y,ml,mu,Wm(ml3),meband)
        con = -hl0
        do i = 1 , lenp
            Wm(i+2) = Wm(i+2)*con
        enddo
        call wrapup()
        return
    case (5)
        !  If MITER = 5, make MBAND calls to F to approximate J. ----------------
        ml = Iwm(1)
        mu = Iwm(2)
        mband = ml + mu + 1
        mba = min(mband,me%dls1%n)
        meband = mband + ml
        meb1 = meband - 1
        srur = Wm(1)
        fac = dvnorm(me%dls1%n,Savf,Ewt)
        r0 = 1000.0_wp*abs(me%dls1%h)*me%dls1%uround*me%dls1%n*fac
        if ( r0==0.0_wp ) r0 = 1.0_wp
        do j = 1 , mba
            do i = j , me%dls1%n , mband
                yi = Y(i)
                r = max(srur*abs(yi),r0/Ewt(i))
                Y(i) = Y(i) + r
            enddo
            call me%call_ode_f(f, Neq,me%dls1%tn,Y,Ftem)
            do jj = j , me%dls1%n , mband
                Y(jj) = Yh(jj,1)
                yjj = Y(jj)
                r = max(srur*abs(yjj),r0/Ewt(jj))
                fac = -hl0/r
                i1 = max(jj-mu,1)
                i2 = min(jj+ml,me%dls1%n)
                ii = jj*meb1 - ml + 2
                do i = i1 , i2
                    Wm(ii+i) = (Ftem(i)-Savf(i))*fac
                enddo
            enddo
        enddo
        me%dls1%nfe = me%dls1%nfe + mba
        call wrapup()
        return
    case default
        !  If MITER = 1, call JAC and multiply by scalar. -----------------------
        lenp = me%dls1%n*me%dls1%n
        do i = 1 , lenp
            Wm(i+2) = 0.0_wp
        enddo
        call me%call_ode_jac(jac, Neq,me%dls1%tn,Y,0,0,Wm(3),me%dls1%n)
        con = -hl0
        do i = 1 , lenp
            Wm(i+2) = Wm(i+2)*con
        enddo
    endselect
    !  Add identity matrix. -------------------------------------------------
    j = 3
    np1 = me%dls1%n + 1
    do i = 1 , me%dls1%n
        Wm(j) = Wm(j) + 1.0_wp
        j = j + np1
    enddo
    !  Do LU decomposition on P. --------------------------------------------
    call dgefa(Wm(3),me%dls1%n,me%dls1%n,Iwm(21),ier)
    if ( ier/=0 ) me%dls1%ierpj = 1

contains

    recursive subroutine wrapup()
        !  Add identity matrix. -------------------------------------------------
        ii = mband + 2
        do i = 1 , me%dls1%n
            Wm(ii) = Wm(ii) + 1.0_wp
            ii = ii + meband
        enddo
        !  Do LU decomposition of P. --------------------------------------------
        call dgbfa(Wm(3),meband,me%dls1%n,ml,mu,Iwm(21),ier)
        if ( ier/=0 ) me%dls1%ierpj = 1
    end subroutine wrapup

end subroutine dprepj

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! DPREPJI is called by DSTODI to compute and process the matrix
!! P = A - H*EL(1)*J, where J is an approximation to the Jacobian dr/dy,
!! where r = g(t,y) - A(t,y)*s.
!!
!! Here J is computed by the user-supplied
!! routine JAC if MITER = 1 or 4, or by finite differencing if MITER =
!! 2 or 5.
!!
!! J is stored in WM, rescaled, and ADDA is called to generate
!! P.
!!
!! P is then subjected to LU decomposition in preparation
!! for later solution of linear systems with P as coefficient
!! matrix.  This is done by DGEFA if MITER = 1 or 2, and by
!! DGBFA if MITER = 4 or 5.
!!
!! In addition to variables described previously, communication
!! with DPREPJI uses the following:
!!
!! Y
!!
!! : array containing predicted values on entry.
!!
!! RTEM
!!
!! : work array of length N (ACOR in DSTODI).
!!
!! SAVR
!!
!! : array used for output only.  On output it contains the
!! residual evaluated at current values of t and y.
!!
!! S
!!
!! : array containing predicted values of dy/dt (SAVF in DSTODI).
!!
!! WM
!!
!! : real work space for matrices.  On output it contains the
!! LU decomposition of P.
!! Storage of matrix elements starts at WM(3).
!! WM also contains the following matrix-related data:
!! WM(1) = SQRT(UROUND), used in numerical Jacobian increments.
!!
!! IWM
!!
!! : integer work space containing pivot information, starting at
!! IWM(21).  IWM also contains the band parameters
!! ML = IWM(1) and MU = IWM(2) if MITER is 4 or 5.
!!
!! EL0
!!
!! : el(1) (input).
!!
!! IERPJ
!!
!! : output error flag.

!!         = 0 if no trouble occurred,
!!         = 1 if the P matrix was found to be singular,
!!         = IRES (= 2 or 3) if RES returned IRES = 2 or 3.
!!
!! JCUR
!!
!! : output flag = 1 to indicate that the Jacobian matrix
!! (or approximation) is now current.
!!
!! This routine also uses the Common variables EL0, H, TN, UROUND,
!! MITER, N, NFE, and NJE.
!-----------------------------------------------------------------------
recursive subroutine dprepji(me,Neq,Y,Yh,Nyh,Ewt,Rtem,Savr,S,Wm,Iwm,res,jac,adda)

    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer  :: Neq(*)
    real(wp),intent(inout) :: Y(*)
    integer,intent(in)          :: Nyh
    real(wp),intent(in)    :: Yh(Nyh,*)
    real(wp),intent(in)    :: Ewt(*)
    real(wp),intent(inout) :: Rtem(*)
    real(wp)               :: Savr(*)
    real(wp)               :: S(*)
    real(wp),intent(inout) :: Wm(*)
    integer :: Iwm(*)

    procedure(lsodi_adda) :: adda
    procedure(lsodi_jac) :: jac
    procedure(ode_res) :: res
    !
    real(wp) :: con, fac, hl0, r, srur, yi, yj, yjj
    integer :: i, i1, i2, ier, ii, ires, j, j1, jj, lenp, mba, mband, meb1, meband, ml, ml3, mu
    !
    me%dls1%nje = me%dls1%nje + 1
    hl0 = me%dls1%h*me%dls1%el0
    me%dls1%ierpj = 0
    me%dls1%jcur = 1
    select case (me%dls1%miter)
    case (2)
        !  If MITER = 2, make N + 1 calls to RES to approximate J. --------------
        ires = -1
        call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Savr,ires)
        me%dls1%nfe = me%dls1%nfe + 1
        if ( ires>1 ) then
            !  Error return for IRES = 2 or IRES = 3 return from RES. ---------------
            me%dls1%ierpj = ires
            return
        else
            srur = Wm(1)
            j1 = 2
            do j = 1, me%dls1%n
                yj = Y(j)
                r = max(srur*abs(yj),0.01_wp/Ewt(j))
                Y(j) = Y(j) + r
                fac = -hl0/r
                call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Rtem,ires)
                me%dls1%nfe = me%dls1%nfe + 1
                if ( ires>1 ) then
                    me%dls1%ierpj = ires
                    return
                else
                    do i = 1, me%dls1%n
                        Wm(i+j1) = (Rtem(i)-Savr(i))*fac
                    enddo
                    Y(j) = yj
                    j1 = j1 + me%dls1%n
                endif
            enddo
            ires = 1
            call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Savr,ires)
            me%dls1%nfe = me%dls1%nfe + 1
            if ( ires>1 ) then
                me%dls1%ierpj = ires
                return
            endif
        endif
    case (3)
        !  Dummy section for MITER = 3
        return
    case (4)
        !  If MITER = 4, call RES, then JAC, and multiply by scalar. ------------
        ires = 1
        call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Savr,ires)
        me%dls1%nfe = me%dls1%nfe + 1
        if ( ires>1 ) then
            me%dls1%ierpj = ires
            return
        else
            ml = Iwm(1)
            mu = Iwm(2)
            ml3 = ml + 3
            mband = ml + mu + 1
            meband = mband + ml
            lenp = meband*me%dls1%n
            do i = 1, lenp
                Wm(i+2) = 0.0_wp
            enddo
            call me%call_lsodi_jac(jac, Neq,me%dls1%tn,Y,S,ml,mu,Wm(ml3),meband)
            con = -hl0
            do i = 1, lenp
                Wm(i+2) = Wm(i+2)*con
            enddo
            call wrapup()
            return
        endif
    case (5)
        !  If MITER = 5, make ML + MU + 2 calls to RES to approximate J. --------
        ires = -1
        call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Savr,ires)
        me%dls1%nfe = me%dls1%nfe + 1
        if ( ires>1 ) then
            me%dls1%ierpj = ires
            return
        else
            ml = Iwm(1)
            mu = Iwm(2)
            ml3 = ml + 3
            mband = ml + mu + 1
            mba = min(mband,me%dls1%n)
            meband = mband + ml
            meb1 = meband - 1
            srur = Wm(1)
            do j = 1, mba
                do i = j, me%dls1%n, mband
                    yi = Y(i)
                    r = max(srur*abs(yi),0.01_wp/Ewt(i))
                    Y(i) = Y(i) + r
                enddo
                call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Rtem,ires)
                me%dls1%nfe = me%dls1%nfe + 1
                if ( ires>1 ) then
                    me%dls1%ierpj = ires
                    return
                else
                    do jj = j, me%dls1%n, mband
                        Y(jj) = Yh(jj,1)
                        yjj = Y(jj)
                        r = max(srur*abs(yjj),0.01_wp/Ewt(jj))
                        fac = -hl0/r
                        i1 = max(jj-mu,1)
                        i2 = min(jj+ml,me%dls1%n)
                        ii = jj*meb1 - ml + 2
                        do i = i1, i2
                            Wm(ii+i) = (Rtem(i)-Savr(i))*fac
                        enddo
                    enddo
                endif
            enddo
            ires = 1
            call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Savr,ires)
            me%dls1%nfe = me%dls1%nfe + 1
            if ( ires<=1 ) then
                call wrapup()
                return
            endif
            me%dls1%ierpj = ires
            return
        endif
    case default
        !  If MITER = 1, call RES, then JAC, and multiply by scalar. ------------
        ires = 1
        call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Savr,ires)
        me%dls1%nfe = me%dls1%nfe + 1

        if ( ires>1 ) then
            me%dls1%ierpj = ires
            return
        else
            lenp = me%dls1%n*me%dls1%n
            do i = 1, lenp
                Wm(i+2) = 0.0_wp
            enddo
            call me%call_lsodi_jac(jac, Neq,me%dls1%tn,Y,S,0,0,Wm(3),me%dls1%n)
            con = -hl0
            do i = 1, lenp
                Wm(i+2) = Wm(i+2)*con
            enddo
        endif

    endselect
    !  Add matrix A. --------------------------------------------------------
    call me%call_lsodi_adda(adda, Neq,me%dls1%tn,Y,0,0,Wm(3),me%dls1%n)
    !  Do LU decomposition on P. --------------------------------------------
    call dgefa(Wm(3),me%dls1%n,me%dls1%n,Iwm(21),ier)
    if ( ier/=0 ) me%dls1%ierpj = 1

contains

    recursive subroutine wrapup()
        !  Add matrix A. --------------------------------------------------------
        call me%call_lsodi_adda(adda, Neq,me%dls1%tn,Y,ml,mu,Wm(ml3),meband)
        !  Do LU decomposition of P. --------------------------------------------
        call dgbfa(Wm(3),meband,me%dls1%n,ml,mu,Iwm(21),ier)
        if ( ier/=0 ) me%dls1%ierpj = 1
    end subroutine wrapup

end subroutine dprepji

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! DPRJA is called by DSTODA to compute and process the matrix
!! P = I - H*EL(1)*J, where J is an approximation to the Jacobian.
!!
!! Here J is computed by the user-supplied routine JAC if
!! MITER = 1 or 4 or by finite differencing if MITER = 2 or 5.
!!
!! J, scaled by -H*EL(1), is stored in WM.  Then the norm of J (the
!! matrix norm consistent with the weighted max-norm on vectors given
!! by DMNORM) is computed, and J is overwritten by P.
!!
!! P is then
!! subjected to LU decomposition in preparation for later solution
!! of linear systems with P as coefficient matrix.  This is done
!! by DGEFA if MITER = 1 or 2, and by DGBFA if MITER = 4 or 5.
!!
!! In addition to variables described previously, communication
!! with DPRJA uses the following:
!!
!! Y
!!
!! : array containing predicted values on entry.
!!
!! FTEM
!!
!! : work array of length N (ACOR in DSTODA).
!!
!! SAVF
!!
!! : array containing f evaluated at predicted y.
!!
!! WM
!!
!! : real work space for matrices.  On output it contains the
!! LU decomposition of P.
!! Storage of matrix elements starts at WM(3).
!! WM also contains the following matrix-related data:
!! WM(1) = SQRT(UROUND), used in numerical Jacobian increments.
!!
!! IWM
!!
!! : integer work space containing pivot information, starting at
!! IWM(21).   IWM also contains the band parameters
!! ML = IWM(1) and MU = IWM(2) if MITER is 4 or 5.
!!
!! EL0
!!
!! : EL(1) (input).
!!
!! PDNORM
!!
!! : norm of Jacobian matrix. (Output).
!!
!! IERPJ
!!
!! : output error flag,  = 0 if no trouble, .gt. 0 if
!! P matrix found to be singular.
!!
!! JCUR
!!
!! : output flag = 1 to indicate that the Jacobian matrix
!! (or approximation) is now current.
!!
!! This routine also uses the Common variables EL0, H, TN, UROUND,
!! MITER, N, NFE, and NJE.
!-----------------------------------------------------------------------
recursive subroutine dprja(me,Neq,Y,Yh,Nyh,Ewt,Ftem,Savf,Wm,Iwm,f,jac)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer, dimension(*) :: Neq
    real(wp), intent(inout), dimension(*) :: Y
    integer, intent(in) :: Nyh
    real(wp), intent(in), dimension(Nyh,*) :: Yh
    real(wp), dimension(*), intent(in) :: Ewt
    real(wp), intent(inout), dimension(*) :: Ftem
    real(wp), dimension(*), intent(in) :: Savf
    real(wp), intent(inout), dimension(*) :: Wm
    integer, dimension(*) :: Iwm
    procedure(ode_f) :: f
    procedure(ode_jac) :: jac
    !
    real(wp) :: con, fac, hl0, r, r0, srur, yi, yj, yjj
    integer :: i, i1, i2, ier, ii, j, j1, jj, lenp, mba, mband, meb1, meband, ml, ml3, mu, np1
    !
    me%dls1%nje = me%dls1%nje + 1
    me%dls1%ierpj = 0
    me%dls1%jcur = 1
    hl0 = me%dls1%h*me%dls1%el0
    select case (me%dls1%miter)
    case (2)
        !  If MITER = 2, make N calls to F to approximate J. --------------------
        fac = dmnorm(me%dls1%n,Savf,Ewt)
        r0 = 1000.0_wp*abs(me%dls1%h)*me%dls1%uround*me%dls1%n*fac
        if ( r0==0.0_wp ) r0 = 1.0_wp
        srur = Wm(1)
        j1 = 2
        do j = 1, me%dls1%n
            yj = Y(j)
            r = max(srur*abs(yj),r0/Ewt(j))
            Y(j) = Y(j) + r
            fac = -hl0/r
            call me%call_ode_f(f, Neq,me%dls1%tn,Y,Ftem)
            do i = 1, me%dls1%n
                Wm(i+j1) = (Ftem(i)-Savf(i))*fac
            enddo
            Y(j) = yj
            j1 = j1 + me%dls1%n
        enddo
        me%dls1%nfe = me%dls1%nfe + me%dls1%n
    case (3)
        !  Dummy block only, since MITER is never 3 in this routine. ------------
        return
    case (4)
        !  If MITER = 4, call JAC and multiply by scalar. -----------------------
        ml = Iwm(1)
        mu = Iwm(2)
        ml3 = ml + 3
        mband = ml + mu + 1
        meband = mband + ml
        lenp = meband*me%dls1%n
        do i = 1, lenp
            Wm(i+2) = 0.0_wp
        enddo
        call me%call_ode_jac(jac, Neq,me%dls1%tn,Y,ml,mu,Wm(ml3),meband)
        con = -hl0
        do i = 1, lenp
            Wm(i+2) = Wm(i+2)*con
        enddo
        call wrapup()
        return
    case (5)
        !  If MITER = 5, make MBAND calls to F to approximate J. ----------------
        ml = Iwm(1)
        mu = Iwm(2)
        mband = ml + mu + 1
        mba = min(mband,me%dls1%n)
        meband = mband + ml
        meb1 = meband - 1
        srur = Wm(1)
        fac = dmnorm(me%dls1%n,Savf,Ewt)
        r0 = 1000.0_wp*abs(me%dls1%h)*me%dls1%uround*me%dls1%n*fac
        if ( r0==0.0_wp ) r0 = 1.0_wp
        do j = 1, mba
            do i = j, me%dls1%n, mband
                yi = Y(i)
                r = max(srur*abs(yi),r0/Ewt(i))
                Y(i) = Y(i) + r
            enddo
            call me%call_ode_f(f, Neq,me%dls1%tn,Y,Ftem)
            do jj = j, me%dls1%n, mband
                Y(jj) = Yh(jj,1)
                yjj = Y(jj)
                r = max(srur*abs(yjj),r0/Ewt(jj))
                fac = -hl0/r
                i1 = max(jj-mu,1)
                i2 = min(jj+ml,me%dls1%n)
                ii = jj*meb1 - ml + 2
                do i = i1, i2
                    Wm(ii+i) = (Ftem(i)-Savf(i))*fac
                enddo
            enddo
        enddo
        me%dls1%nfe = me%dls1%nfe + mba
        call wrapup()
        return
    case default
        !  If MITER = 1, call JAC and multiply by scalar. -----------------------
        lenp = me%dls1%n*me%dls1%n
        do i = 1, lenp
            Wm(i+2) = 0.0_wp
        enddo
        call me%call_ode_jac(jac, Neq,me%dls1%tn,Y,0,0,Wm(3),me%dls1%n)
        con = -hl0
        do i = 1, lenp
            Wm(i+2) = Wm(i+2)*con
        enddo
    endselect
    !  Compute norm of Jacobian. --------------------------------------------
    me%dlsa%pdnorm = dfnorm(me%dls1%n,Wm(3),Ewt)/abs(hl0)
    !  Add identity matrix. -------------------------------------------------
    j = 3
    np1 = me%dls1%n + 1
    do i = 1, me%dls1%n
        Wm(j) = Wm(j) + 1.0_wp
        j = j + np1
    enddo
    !  Do LU decomposition on P. --------------------------------------------
    call dgefa(Wm(3),me%dls1%n,me%dls1%n,Iwm(21),ier)
    if ( ier/=0 ) me%dls1%ierpj = 1
    return

contains

    recursive subroutine wrapup()

        !  Compute norm of Jacobian. --------------------------------------------
        me%dlsa%pdnorm = dbnorm(me%dls1%n,Wm(ml+3),meband,ml,mu,Ewt)/abs(hl0)
        !  Add identity matrix. -------------------------------------------------
        ii = mband + 2

        do i = 1, me%dls1%n
            Wm(ii) = Wm(ii) + 1.0_wp
            ii = ii + meband
        enddo

        !  Do LU decomposition of P. --------------------------------------------
        call dgbfa(Wm(3),meband,me%dls1%n,ml,mu,Iwm(21),ier)

        if ( ier/=0 ) me%dls1%ierpj = 1

    end subroutine wrapup

end subroutine dprja

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! DPRJIS is called to compute and process the matrix
!! P = A - H*EL(1)*J, where J is an approximation to the Jacobian dr/dy,
!! where r = g(t,y) - A(t,y)*s.
!!
!! J is computed by columns, either by
!! the user-supplied routine JAC if MITER = 1, or by finite differencing
!! if MITER = 2.
!!
!! J is stored in WK, rescaled, and ADDA is called to
!! generate P.
!!
!! The matrix P is subjected to LU decomposition in CDRV.
!! P and its LU decomposition are stored separately in WK.
!!
!! In addition to variables described previously, communication
!! with DPRJIS uses the following:
!!
!! Y
!!
!! : array containing predicted values on entry.
!!
!! RTEM
!!
!! : work array of length N (ACOR in DSTODI).
!!
!! SAVR
!!
!! : array containing r evaluated at predicted y. On output it
!! contains the residual evaluated at current values of t and y.
!!
!! S
!!
!! : array containing predicted values of dy/dt (SAVF in DSTODI).
!!
!! WK
!!
!! : real work space for matrices.  On output it contains P and
!! its sparse LU decomposition.  Storage of matrix elements
!! starts at WK(3).
!! WK also contains the following matrix-related data.
!! WK(1) = SQRT(UROUND), used in numerical Jacobian increments.
!!
!! IWK
!!
!! : integer work space for matrix-related data, assumed to be
!! equivalenced to WK.  In addition,  WK(IPRSP) and IWK(IPISP)
!! are assumed to have identical locations.
!!
!! EL0
!!
!! : EL(1) (input).
!!
!! IERPJ
!!
!! : output error flag (in COMMON).
!!         =  0 if no error.
!!         =  1 if zero pivot found in CDRV.
!!         = IRES (= 2 or 3) if RES returned IRES = 2 or 3.
!!         = -1 if insufficient storage for CDRV (should not occur).
!!         = -2 if other error found in CDRV (should not occur here).
!!
!! JCUR
!!
!! : output flag = 1 to indicate that the Jacobian matrix
!! (or approximation) is now current.
!!
!! This routine also uses other variables in global structures.
!-----------------------------------------------------------------------
recursive subroutine dprjis(me,Neq,Y,Yh,Nyh,Ewt,Rtem,Savr,S,Wk,Iwk,res,jac,adda)

    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer, dimension(*) :: Neq
    real(wp), intent(inout), dimension(*) :: Y
    integer, intent(in) :: Nyh
    real(wp), intent(in), dimension(Nyh,*) :: Yh
    real(wp), intent(in), dimension(*) :: Ewt
    real(wp), intent(inout), dimension(*) :: Rtem
    real(wp), dimension(*) :: Savr
    real(wp), dimension(*) :: S
    real(wp), intent(inout), dimension(*) :: Wk
    integer, dimension(*) :: Iwk
    procedure(ode_res) :: res
    procedure(lsodis_jac) :: jac
    procedure(lsodis_adda) :: adda
    !
    real(wp) :: con, fac, hl0, r, srur

    integer :: i, imul, ires, j, jj, jmax, jmin, k, kmax, kmin, ng
    !
    hl0 = me%dls1%h*me%dls1%el0
    con = -hl0
    me%dls1%jcur = 1
    me%dls1%nje = me%dls1%nje + 1
    if ( me%dls1%miter==2 ) then
        !
        !  If MITER = 2, make NGP + 1 calls to RES to approximate J and P. ------
        ires = -1
        call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Savr,ires)
        me%dls1%nfe = me%dls1%nfe + 1
        if ( ires>1 ) then
            !  Error return for IRES = 2 or IRES = 3 return from RES. ---------------
            me%dls1%ierpj = ires
            return
        else
            srur = Wk(1)
            jmin = Iwk(me%dlss%ipigp)
            do ng = 1, me%dlss%ngp
                jmax = Iwk(me%dlss%ipigp+ng) - 1
                do j = jmin, jmax
                    jj = Iwk(me%dlss%ibjgp+j)
                    r = max(srur*abs(Y(jj)),0.01_wp/Ewt(jj))
                    Y(jj) = Y(jj) + r
                enddo
                call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Rtem,ires)
                me%dls1%nfe = me%dls1%nfe + 1
                if ( ires>1 ) then
                    me%dls1%ierpj = ires
                    return
                else
                    do j = jmin, jmax
                        jj = Iwk(me%dlss%ibjgp+j)
                        Y(jj) = Yh(jj,1)
                        r = max(srur*abs(Y(jj)),0.01_wp/Ewt(jj))
                        fac = -hl0/r
                        kmin = Iwk(me%dlss%ibian+jj)
                        kmax = Iwk(me%dlss%ibian+jj+1) - 1
                        do k = kmin, kmax
                            i = Iwk(me%dlss%ibjan+k)
                            Rtem(i) = (Rtem(i)-Savr(i))*fac
                        enddo
                        call me%call_lsodis_adda(adda, Neq,me%dls1%tn,Y,jj,Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),Rtem)
                        do k = kmin, kmax
                            i = Iwk(me%dlss%ibjan+k)
                            Wk(me%dlss%iba+k) = Rtem(i)
                        enddo
                    enddo
                    jmin = jmax + 1
                endif
            enddo
            ires = 1
            call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Savr,ires)
            me%dls1%nfe = me%dls1%nfe + 1
            if ( ires>1 ) then
                me%dls1%ierpj = ires
                return
            endif
        endif
    else
        !
        !  If MITER = 1, call RES, then call JAC and ADDA for each column. ------
        ires = 1
        call me%call_ode_res(res, Neq,me%dls1%tn,Y,S,Savr,ires)
        me%dls1%nfe = me%dls1%nfe + 1
        if ( ires>1 ) then
            me%dls1%ierpj = ires
            return
        else
            kmin = Iwk(me%dlss%ipian)
            do j = 1, me%dls1%n
                kmax = Iwk(me%dlss%ipian+j) - 1
                do i = 1, me%dls1%n
                    Rtem(i) = 0.0_wp
                enddo
                call me%call_lsodis_jac(jac, Neq,me%dls1%tn,Y,S,j,Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),Rtem)
                do i = 1, me%dls1%n
                    Rtem(i) = Rtem(i)*con
                enddo
                call me%call_lsodis_adda(adda, Neq,me%dls1%tn,Y,j,Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),Rtem)
                do k = kmin, kmax
                    i = Iwk(me%dlss%ibjan+k)
                    Wk(me%dlss%iba+k) = Rtem(i)
                enddo
                kmin = kmax + 1
            enddo
        endif
    endif
    !
    !  Do numerical factorization of P matrix. ------------------------------
    me%dlss%nlu = me%dlss%nlu + 1
    me%dls1%ierpj = 0
    do i = 1, me%dls1%n
        Rtem(i) = 0.0_wp
    enddo
    call cdrv(me%dls1%n,Iwk(me%dlss%ipr),Iwk(me%dlss%ipc),Iwk(me%dlss%ipic), &
            & Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),Wk(me%dlss%ipa),Rtem,Rtem,me%dlss%nsp, &
            & Iwk(me%dlss%ipisp),Wk(me%dlss%iprsp),me%dlss%iesp,2,me%dlss%iys)
    if ( me%dlss%iys==0 ) return
    imul = (me%dlss%iys-1)/me%dls1%n
    me%dls1%ierpj = -2
    if ( imul==8 ) me%dls1%ierpj = 1
    if ( imul==10 ) me%dls1%ierpj = -1

end subroutine dprjis

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! DPRJS is called to compute and process the matrix
!! P = I - H*EL(1)*J, where J is an approximation to the Jacobian.
!! J is computed by columns, either by the user-supplied routine JAC
!! if MITER = 1, or by finite differencing if MITER = 2.
!!
!! Alternatively, if MITER = 3, a diagonal approximation to J is used.
!!
!! if MITER = 1 or 2, and if the existing value of the Jacobian
!! (as contained in P) is considered acceptable, then a new value of
!! P is reconstructed from the old value.
!!
!! In any case, when MITER
!! is 1 or 2, the P matrix is subjected to LU decomposition in CDRV.
!!
!! P and its LU decomposition are stored (separately) in WK.
!!
!! In addition to variables described previously, communication
!! with DPRJS uses the following:
!!
!! Y
!!
!! : array containing predicted values on entry.
!!
!! FTEM
!!
!! : work array of length N (ACOR in DSTODE).
!!
!! SAVF
!!
!! : array containing f evaluated at predicted y.
!!
!! WK
!!
!! : real work space for matrices.  On output it contains the
!! inverse diagonal matrix if MITER = 3, and P and its sparse
!! LU decomposition if MITER is 1 or 2.
!! Storage of matrix elements starts at WK(3).
!! WK also contains the following matrix-related data:
!! WK(1) = SQRT(UROUND), used in numerical Jacobian increments.
!! WK(2) = H*EL0, saved for later use if MITER = 3.
!!
!! IWK
!!
!! : integer work space for matrix-related data, assumed to
!! be equivalenced to WK.  In addition, WK(IPRSP) and IWK(IPISP)
!! are assumed to have identical locations.
!!
!! EL0
!!
!! : EL(1) (input).
!!
!! IERPJ
!!
!! : output error flag (in Common).
!!       = 0 if no error.
!!       = 1  if zero pivot found in CDRV.
!!       = 2  if a singular matrix arose with MITER = 3.
!!       = -1 if insufficient storage for CDRV (should not occur here).
!!       = -2 if other error found in CDRV (should not occur here).
!!
!! JCUR
!!
!! : output flag showing status of (approximate) Jacobian matrix:
!!       = 1 to indicate that the Jacobian is now current, or
!!       = 0 to indicate that a saved value was used.
!! This routine also uses other variables in Common.
!-----------------------------------------------------------------------
recursive subroutine dprjs(me,Neq,Y,Yh,Nyh,Ewt,Ftem,Savf,Wk,Iwk,f,jac)

    class(odepack_class), intent(inout) :: me   !! the solver state
    integer                       :: Neq(*)
    real(wp),intent(inout)   :: Y(*)
    integer,intent(in)            :: Nyh
    real(wp),intent(in)      :: Yh(Nyh,*)
    real(wp), intent(in) :: Ewt(*)
    real(wp),intent(inout)   :: Ftem(*)
    real(wp), intent(in) :: Savf(*)
    real(wp),intent(inout)   :: Wk(*)
    integer                       :: Iwk(*)
    procedure(ode_f) :: f
    procedure(lsodes_jac) :: jac

    real(wp) :: con, di, fac, hl0, pij, r, r0, rcon, rcont, srur
    integer :: i, imul, j, jj, jmax, jmin, jok, k, kmax, kmin, ng

    hl0 = me%dls1%h*me%dls1%el0
    con = -hl0
    if ( me%dls1%miter==3 ) then
        !
        !  If MITER = 3, construct a diagonal approximation to J and P. ---------
        me%dls1%jcur = 1
        me%dls1%nje = me%dls1%nje + 1
        Wk(2) = hl0
        me%dls1%ierpj = 0
        r = me%dls1%el0*0.1_wp
        do i = 1, me%dls1%n
            Y(i) = Y(i) + r*(me%dls1%h*Savf(i)-Yh(i,2))
        enddo
        call me%call_ode_f(f, Neq,me%dls1%tn,Y,Wk(3))
        me%dls1%nfe = me%dls1%nfe + 1
        do i = 1, me%dls1%n
            r0 = me%dls1%h*Savf(i) - Yh(i,2)
            di = 0.1_wp*r0 - me%dls1%h*(Wk(i+2)-Savf(i))
            Wk(i+2) = 1.0_wp
            if ( abs(r0)>=me%dls1%uround/Ewt(i) ) then
                if ( abs(di)==0.0_wp ) then
                    me%dls1%ierpj = 2
                    return
                else
                    Wk(i+2) = 0.1_wp*r0/di
                endif
            endif
        enddo
        return
    else
        !  See whether J should be reevaluated (JOK = 0) or not (JOK = 1). ------
        jok = 1
        if ( me%dls1%nst==0 .or. me%dls1%nst>=me%dlss%nslj+me%dlss%msbj ) jok = 0
        if ( me%dls1%icf==1 .and. abs(me%dls1%rc-1.0_wp)<me%dlss%ccmxj ) jok = 0
        if ( me%dls1%icf==2 ) jok = 0
        if ( jok==1 ) then
            !
            !  If JOK = 1, reconstruct new P from old P. ----------------------------
            me%dls1%jcur = 0
            rcon = con/me%dlss%con0
            rcont = abs(con)/me%dlss%conmin
            if ( rcont<=me%dlss%rbig .or. me%dlss%iplost/=1 ) then
                kmin = Iwk(me%dlss%ipian)
                do j = 1, me%dls1%n
                    kmax = Iwk(me%dlss%ipian+j) - 1
                    do k = kmin, kmax
                        i = Iwk(me%dlss%ibjan+k)
                        pij = Wk(me%dlss%iba+k)
                        if ( i==j ) then
                            pij = pij - 1.0_wp
                            if ( abs(pij)<me%dlss%psmall ) then
                                me%dlss%iplost = 1
                                me%dlss%conmin = min(abs(me%dlss%con0),me%dlss%conmin)
                            endif
                        endif
                        pij = pij*rcon
                        if ( i==j ) pij = pij + 1.0_wp
                        Wk(me%dlss%iba+k) = pij
                    enddo
                    kmin = kmax + 1
                enddo
                call wrapup()
                return
            endif
        endif
        !
        !  MITER = 1 or 2, and the Jacobian is to be reevaluated. ---------------
        me%dls1%jcur = 1
        me%dls1%nje = me%dls1%nje + 1
        me%dlss%nslj = me%dls1%nst
        me%dlss%iplost = 0
        me%dlss%conmin = abs(con)
        if ( me%dls1%miter==2 ) then
            !
            !  If MITER = 2, make NGP calls to F to approximate J and P. ------------
            fac = dvnorm(me%dls1%n,Savf,Ewt)
            r0 = 1000.0_wp*abs(me%dls1%h)*me%dls1%uround*me%dls1%n*fac
            if ( r0==0.0_wp ) r0 = 1.0_wp
            srur = Wk(1)
            jmin = Iwk(me%dlss%ipigp)
            do ng = 1, me%dlss%ngp
                jmax = Iwk(me%dlss%ipigp+ng) - 1
                do j = jmin, jmax
                    jj = Iwk(me%dlss%ibjgp+j)
                    r = max(srur*abs(Y(jj)),r0/Ewt(jj))
                    Y(jj) = Y(jj) + r
                enddo
                call me%call_ode_f(f, Neq,me%dls1%tn,Y,Ftem)
                do j = jmin, jmax
                    jj = Iwk(me%dlss%ibjgp+j)
                    Y(jj) = Yh(jj,1)
                    r = max(srur*abs(Y(jj)),r0/Ewt(jj))
                    fac = -hl0/r
                    kmin = Iwk(me%dlss%ibian+jj)
                    kmax = Iwk(me%dlss%ibian+jj+1) - 1
                    do k = kmin, kmax
                        i = Iwk(me%dlss%ibjan+k)
                        Wk(me%dlss%iba+k) = (Ftem(i)-Savf(i))*fac
                        if ( i==jj ) Wk(me%dlss%iba+k) = Wk(me%dlss%iba+k) + 1.0_wp
                    enddo
                enddo
                jmin = jmax + 1
            enddo
            me%dls1%nfe = me%dls1%nfe + me%dlss%ngp
        else
            !
            !  If MITER = 1, call JAC, multiply by scalar, and add identity. --------
            kmin = Iwk(me%dlss%ipian)
            do j = 1, me%dls1%n
                kmax = Iwk(me%dlss%ipian+j) - 1
                do i = 1, me%dls1%n
                    Ftem(i) = 0.0_wp
                enddo
                call me%call_lsodes_jac(jac, Neq,me%dls1%tn,Y,j,Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),Ftem)
                do k = kmin, kmax
                    i = Iwk(me%dlss%ibjan+k)
                    Wk(me%dlss%iba+k) = Ftem(i)*con
                    if ( i==j ) Wk(me%dlss%iba+k) = Wk(me%dlss%iba+k) + 1.0_wp
                enddo
                kmin = kmax + 1
            enddo
        endif
    endif

    call wrapup()

contains

    recursive subroutine wrapup()
        !
        !  Do numerical factorization of P matrix. ------------------------------
        me%dlss%nlu = me%dlss%nlu + 1
        me%dlss%con0 = con
        me%dls1%ierpj = 0

        do i = 1, me%dls1%n
            Ftem(i) = 0.0_wp
        enddo

        call cdrv(me%dls1%n,Iwk(me%dlss%ipr),Iwk(me%dlss%ipc),Iwk(me%dlss%ipic), &
                & Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan),Wk(me%dlss%ipa),Ftem,Ftem,me%dlss%nsp, &
                & Iwk(me%dlss%ipisp),Wk(me%dlss%iprsp),me%dlss%iesp,2,me%dlss%iys)

        if ( me%dlss%iys==0 ) return
        imul = (me%dlss%iys-1)/me%dls1%n
        me%dls1%ierpj = -2
        if ( imul==8 ) me%dls1%ierpj = 1
        if ( imul==10 ) me%dls1%ierpj = -1

    end subroutine wrapup

end subroutine dprjs

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine checks for the presence of a root in the vicinity of
!! the current T, in a manner depending on the input flag JOB.  It calls
!! Subroutine DROOTS to locate the root as precisely as possible.
!!
!! In addition to variables described previously, DRCHEK
!! uses the following for communication:
!!
!! JOB
!!
!! : integer flag indicating type of call:
!!
!!  JOB | Description
!!  --- | ----------------------------------------------------------
!!   1  | means the problem is being initialized, and DRCHEK
!!      | is to look for a root at or very near the initial T.
!!      !
!!   2  | means a continuation call to the solver was just
!!      | made, and DRCHEK is to check for a root in the
!!      | relevant part of the step dlsr taken.
!!      !
!!   3  | means a successful step was just taken, and DRCHEK
!!      | is to look for a root in the interval of the step.
!!
!! G0
!!
!! : array of length NG, containing the value of g at T = T0.
!! G0 is input for JOB .ge. 2, and output in all cases.
!!
!! G1,GX
!!
!! : arrays of length NG for work space.
!!
!! IRT
!!
!! : completion flag:
!!
!!  IRT | Description
!!  --- | ----------------------------------------------------------
!!   0  | means no root was found.
!!  -1  | means JOB = 1 and a root was found too near to T.
!!   1  | means a legitimate root was found (JOB = 2 or 3).
!!
!! On return, T0 is the root location, and Y is the
!! corresponding solution vector.
!!
!! T0
!!
!! : value of T at one endpoint of interval of interest.  Only
!! roots beyond T0 in the direction of integration are sought.
!!
!! T0 is input if JOB .ge. 2, and output in all cases.
!!
!! T0 is updated by DRCHEK, whether a root is found or not.
!!
!! TLAST
!!
!! : dlsr value of T returned by the solver (input only).
!!
!! TOUTC
!!
!! : copy of TOUT (input only).
!!
!! IRFND
!!
!! : input flag showing whether the dlsr step taken had a root.
!! IRFND = 1 if it did, = 0 if not.
!!
!! ITASKC
!!
!! : copy of ITASK (input only).
!!
!! NGC
!!
!! : copy of NG (input only).
!-----------------------------------------------------------------------
recursive subroutine drchek(me,Job,g_sub,Neq,Y,Yh,Nyh,G0,G1,Gx,Jroot,Irt)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer, intent(in) :: Job
    procedure(ode_g) :: g_sub
    integer             :: Neq(*)
    real(wp)       :: Y(*)
    integer,intent(in)  :: Nyh
    real(wp), intent(in) :: Yh(Nyh,*)
    real(wp)       :: G0(*)
    real(wp)       :: G1(*)
    real(wp)       :: Gx(*)
    integer, intent(inout) :: Jroot(*)
    integer,intent(out) :: Irt

    real(wp)       :: hming, t1, temp1, temp2, x
    integer             :: i, iflag, jflag
    logical             :: zroot

    Irt = 0
    do i = 1, me%dlsr%ngc
        Jroot(i) = 0
    enddo
    hming = (abs(me%dls1%tn)+abs(me%dls1%h))*me%dls1%uround*100.0_wp

    select case (Job)
    case (2)

        if ( me%dlsr%irfnd/=0 ) then
            !  If a root was found on the previous step, evaluate G0 = g(T0). -------
            call dintdy(me,me%dlsr%t0,0,Yh,Nyh,Y,iflag)
            call me%call_ode_g(g_sub, Neq,me%dlsr%t0,Y,me%dlsr%ngc,G0)
            me%dlsr%nge = me%dlsr%nge + 1
            zroot = .false.
            do i = 1, me%dlsr%ngc
                if ( abs(G0(i))<=0.0_wp ) zroot = .true.
            enddo
            if ( zroot ) then
                !  g has a zero at T0.  Look at g at T + (small increment). -------------
                temp1 = sign(hming,me%dls1%h)
                me%dlsr%t0 = me%dlsr%t0 + temp1
                if ( (me%dlsr%t0-me%dls1%tn)*me%dls1%h<0.0_wp ) then
                    call dintdy(me,me%dlsr%t0,0,Yh,Nyh,Y,iflag)
                else
                    temp2 = temp1/me%dls1%h
                    do i = 1, me%dls1%n
                        Y(i) = Y(i) + temp2*Yh(i,2)
                    enddo
                endif
                call me%call_ode_g(g_sub, Neq,me%dlsr%t0,Y,me%dlsr%ngc,G0)
                me%dlsr%nge = me%dlsr%nge + 1
                zroot = .false.
                do i = 1, me%dlsr%ngc
                    if ( abs(G0(i))<=0.0_wp ) then
                        Jroot(i) = 1
                        zroot = .true.
                    endif
                enddo
                if ( zroot ) then
                    !  g has a zero at T0 and also close to T0.  Return root. ---------------
                    Irt = 1
                    return
                endif
            endif
        endif
        !  G0 has no zero components.  Proceed to check relevant interval. ------
        if ( me%dls1%tn==me%dlsr%tlast ) then
            return
        endif
    case (3)
    case default
        !
        !  Evaluate g at initial T, and check for zero values. ------------------
        me%dlsr%t0 = me%dls1%tn
        call me%call_ode_g(g_sub, Neq,me%dlsr%t0,Y,me%dlsr%ngc,G0)
        me%dlsr%nge = 1
        zroot = .false.
        do i = 1, me%dlsr%ngc
            if ( abs(G0(i))<=0.0_wp ) zroot = .true.
        enddo
        if ( zroot ) then
            !  g has a zero at T.  Look at g at T + (small increment). --------------
            temp2 = max(hming/abs(me%dls1%h),0.1_wp)
            temp1 = temp2*me%dls1%h
            me%dlsr%t0 = me%dlsr%t0 + temp1
            do i = 1, me%dls1%n
                Y(i) = Y(i) + temp2*Yh(i,2)
            enddo
            call me%call_ode_g(g_sub, Neq,me%dlsr%t0,Y,me%dlsr%ngc,G0)
            me%dlsr%nge = me%dlsr%nge + 1
            zroot = .false.
            do i = 1, me%dlsr%ngc
                if ( abs(G0(i))<=0.0_wp ) zroot = .true.
            enddo
            if ( zroot ) then
                !  g has a zero at T and also close to T.  Take error return. -----------
                Irt = -1
                return
            endif
        endif

        return
    endselect
    !
    !  Set T1 to TN or TOUTC, whichever comes first, and get g at T1. -------
    if ( me%dlsr%itaskc/=2 .and. me%dlsr%itaskc/=3 .and. me%dlsr%itaskc/=5 .and. &
         (me%dlsr%toutc-me%dls1%tn)*me%dls1%h<0.0_wp ) then
        ! TOUT is inside the last step: check for roots up to TOUT only
        t1 = me%dlsr%toutc
        if ( (t1-me%dlsr%t0)*me%dls1%h<=0.0_wp ) then
            return
        endif
        call dintdy(me,t1,0,Yh,Nyh,Y,iflag)
    else
        t1 = me%dls1%tn
        do i = 1, me%dls1%n
            Y(i) = Yh(i,1)
        enddo
    endif
    call me%call_ode_g(g_sub, Neq,t1,Y,me%dlsr%ngc,G1)
    me%dlsr%nge = me%dlsr%nge + 1
    !  Call DROOTS to search for root in interval from T0 to T1. ------------
    jflag = 0
    do
        call droots(me,me%dlsr%ngc,hming,jflag,me%dlsr%t0,t1,G0,G1,Gx,x,Jroot)
        if ( jflag>1 ) then
            me%dlsr%t0 = x
            !X!call dcopy(dlsr%ngc,Gx,1,G0,1)
            G0(1:me%dlsr%ngc) = Gx(1:me%dlsr%ngc)!X!
            if ( jflag/=4 ) exit
            return
        else
            call dintdy(me,x,0,Yh,Nyh,Y,iflag)
            call me%call_ode_g(g_sub, Neq,x,Y,me%dlsr%ngc,Gx)
            me%dlsr%nge = me%dlsr%nge + 1
        endif
    enddo
    !  Found a root.  Interpolate to X and return. --------------------------
    call dintdy(me,x,0,Yh,Nyh,Y,iflag)
    Irt = 1

end subroutine drchek

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This subroutine finds the leftmost root of a set of arbitrary
!! functions gi(x) (i = 1,...,NG) in an interval (X0,X1).  Only roots
!! of odd multiplicity (i.e. changes of sign of the gi) are found.
!! Here the sign of X1 - X0 is arbitrary, but is constant for a given
!! problem, and -leftmost- means nearest to X0.
!! The values of the vector-valued function g(x) = (gi, i=1...NG)
!! are communicated through the call sequence of DROOTS.
!! The method used is the Illinois algorithm.
!!
!! #### Reference:
!! Kathie L. Hiebert and Lawrence F. Shampine, Implicitly Defined
!! Output Points for Solutions of ODEs, Sandia Report SAND80-0180,
!! February 1980.
!!
!!### Description of parameters.
!!
!! NG
!!
!! : number of functions gi, or the number of components of
!! the vector valued function g(x).  Input only.
!!
!! HMIN
!!
!! : resolution parameter in X.  Input only.  When a root is
!! found, it is located only to within an error of HMIN in X.
!! Typically, HMIN should be set to something on the order of
!!               100 * UROUND * MAX(ABS(X0),ABS(X1)),
!! where UROUND is the unit roundoff of the machine.
!!
!! JFLAG
!!
!! : integer flag for input and output communication.
!!
!! On input, set JFLAG = 0 on the first call for the problem,
!! and leave it unchanged until the problem is completed.
!! (The problem is completed when JFLAG .ge. 2 on return.)
!!
!!### On output
!! JFLAG
!!
!! :JFLAG has the following values and meanings:
!!
!!          JFLAG = 1 means DROOTS needs a value of g(x).  Set GX = g(X)
!!                    and call DROOTS again.
!!          JFLAG = 2 means a root has been found.  The root is
!!                    at X, and GX contains g(X).  (Actually, X is the
!!                    rightmost approximation to the root on an interval
!!                    (X0,X1) of size HMIN or less.)
!!          JFLAG = 3 means X = X1 is a root, with one or more of the gi
!!                    being zero at X1 and no sign changes in (X0,X1).
!!                    GX contains g(X) on output.
!!          JFLAG = 4 means no roots (of odd multiplicity) were
!!                    found in (X0,X1) (no sign changes).
!!
!! X0,X1
!!
!! : endpoints of the interval where roots are sought.
!! X1 and X0 are input when JFLAG = 0 (first call), and
!! must be left unchanged between calls until the problem is
!! completed.  X0 and X1 must be distinct, but X1 - X0 may be
!! of either sign.  However, the notion of -left- and -right-
!! will be used to mean nearer to X0 or X1, respectively.
!! When JFLAG .ge. 2 on return, X0 and X1 are output, and
!! are the endpoints of the relevant interval.
!!
!! G0,G1
!!
!! : arrays of length NG containing the vectors g(X0) and g(X1),
!! respectively.  When JFLAG = 0, G0 and G1 are input and
!! none of the G0(i) should be zero.
!! When JFLAG .ge. 2 on return, G0 and G1 are output.
!!
!! GX
!!
!! : array of length NG containing g(X).  GX is input
!! when JFLAG = 1, and output when JFLAG .ge. 2.
!!
!! X
!!
!! : independent variable value.  Output only.
!! When JFLAG = 1 on output, X is the point at which g(x)
!! is to be evaluated and loaded into GX.
!!
!!          When JFLAG = 2 or 3, X is the root.
!!
!!          When JFLAG = 4, X is the right endpoint of the interval, X1.
!!
!! JROOT
!!
!! : integer array of length NG.  Output only.
!! When JFLAG = 2 or 3, JROOT indicates which components
!! of g(x) have a root at X.  JROOT(i) is 1 if the i-th
!! component has a root, and JROOT(i) = 0 otherwise.
!-----------------------------------------------------------------------
recursive subroutine droots(me,Ng,Hmin,Jflag,X0,X1,G0,G1,Gx,X,Jroot)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer, intent(in) :: Ng
    real(wp),intent(in)     :: Hmin
    integer,intent(inout)        :: Jflag
    real(wp),intent(inout)  :: X0
    real(wp),intent(inout)  :: X1
    real(wp), intent(inout) :: G0(Ng)
    real(wp), intent(inout) :: G1(Ng)
    real(wp), intent(inout) :: Gx(Ng)
    real(wp),intent(out)    :: X
    integer,intent(out)          :: Jroot(Ng)
    !
    real(wp) :: fracint , fracsub , t2 , tmax
    integer :: i , imxold , nxlast
    logical :: sgnchg , xroot , zroot
    !
    real(wp) , parameter :: five = 5.0_wp , half = 0.5_wp , tenth = 0.1_wp , zero = 0.0_wp
    !
    if ( Jflag==1 ) then
        !  Check to see in which interval g changes sign. -----------------------
        imxold = me%dlsr%imax
        me%dlsr%imax = 0
        tmax = zero
        zroot = .false.
        do i = 1 , Ng
            if ( abs(Gx(i))<=zero ) then
                zroot = .true.
                !  Neither G0(i) nor GX(i) can be zero at this point. -------------------
            elseif ( sign(1.0_wp,G0(i))/=sign(1.0_wp,Gx(i)) ) then
                t2 = abs(Gx(i)/(Gx(i)-G0(i)))
                if ( t2>tmax ) then
                    tmax = t2
                    me%dlsr%imax = i
                endif
            endif
        enddo
        if ( me%dlsr%imax>0 ) then
            sgnchg = .true.
        else
            sgnchg = .false.
            me%dlsr%imax = imxold
        endif
        nxlast = me%dlsr%last
        if ( sgnchg ) then
            !  Sign change between X0 and X2, so replace X1 with X2. ----------------
            X1 = me%dlsr%x2
            !X!call dcopy(Ng,Gx,1,G1,1)
            G1(1:Ng) = Gx(1:Ng)!X!
            me%dlsr%last = 1
            xroot = .false.
        elseif ( .not.zroot ) then
            !  No sign change between X0 and X2.  Replace X0 with X2. ---------------
            !X!call dcopy(Ng,Gx,1,G0,1)
            G0(1:Ng) = Gx(1:Ng)!X!
            X0 = me%dlsr%x2
            me%dlsr%last = 0
            xroot = .false.
        else
            !  Zero value at X2 and no sign change in (X0,X2), so X2 is a root. -----
            X1 = me%dlsr%x2
            !X!call dcopy(Ng,Gx,1,G1,1)
            G1(1:Ng) = Gx(1:Ng)!X!
            xroot = .true.
        endif
        if ( abs(X1-X0)<=Hmin ) xroot = .true.
    else
        !  JFLAG .ne. 1.  Check for change in sign of g or zero at X1. ----------
        me%dlsr%imax = 0
        tmax = zero
        zroot = .false.
        do i = 1 , Ng
            if ( abs(G1(i))<=zero ) then
                zroot = .true.
                !  At this point, G0(i) has been checked and cannot be zero. ------------
            elseif ( sign(1.0_wp,G0(i))/=sign(1.0_wp,G1(i)) ) then
                t2 = abs(G1(i)/(G1(i)-G0(i)))
                if ( t2>tmax ) then
                    tmax = t2
                    me%dlsr%imax = i
                endif
            endif
        enddo
        if ( me%dlsr%imax>0 ) then
            sgnchg = .true.
        else
            sgnchg = .false.
        endif
        if ( .not.sgnchg ) then
            !
            !  No sign change in the interval.  Check for zero at right endpoint. ---
            if ( zroot ) then
                !
                !  Zero value at X1 and no sign change in (X0,X1).  Return JFLAG = 3. ---
                X = X1
                !X!call dcopy(Ng,G1,1,Gx,1)
                Gx(1:Ng) = G1(1:Ng)!X!
                do i = 1 , Ng
                    Jroot(i) = 0
                    if ( abs(G1(i))<=zero ) Jroot(i) = 1
                enddo
                Jflag = 3
                return
            endif
            !
            !  No sign changes in this interval.  Set X = X1, return JFLAG = 4. -----
            !X!call dcopy(Ng,G1,1,Gx,1)
            Gx(1:Ng) = G1(1:Ng)!X!
            X = X1
            Jflag = 4
            return
        else
            !  There is a sign change.  Find the first root in the interval. --------
            xroot = .false.
            nxlast = 0
            me%dlsr%last = 1
        endif
    endif
    !
    !  Repeat until the first root in the interval is found.  Loop point. ---
    if ( xroot ) then
        !
        !  Return with X1 as the root.  Set JROOT.  Set X = X1 and GX = G1. -----
        Jflag = 2
        X = X1
        !X!call dcopy(Ng,G1,1,Gx,1)
        Gx(1:Ng) = G1(1:Ng)!X!
        do i = 1 , Ng
            Jroot(i) = 0
            if ( abs(G1(i))>zero ) then
                if ( sign(1.0_wp,G0(i))/=sign(1.0_wp,G1(i)) ) Jroot(i) = 1
            else
                Jroot(i) = 1
            endif
        enddo
    else
        if ( nxlast/=me%dlsr%last ) then
            me%dlsr%alpha = 1.0_wp
        elseif ( me%dlsr%last==0 ) then
            me%dlsr%alpha = 2.0_wp*me%dlsr%alpha
        else
            me%dlsr%alpha = 0.5_wp*me%dlsr%alpha
        endif
        me%dlsr%x2 = X1 - (X1-X0)*G1(me%dlsr%imax)/(G1(me%dlsr%imax)-me%dlsr%alpha*G0(me%dlsr%imax))
        !  If X2 is too close to X0 or X1, adjust it inward, by a fractional ----
        !  distance that is between 0.1 and 0.5. --------------------------------
        if ( abs(me%dlsr%x2-X0)<half*Hmin ) then
            fracint = abs(X1-X0)/Hmin
            fracsub = tenth
            if ( fracint<=five ) fracsub = half/fracint
            me%dlsr%x2 = X0 + fracsub*(X1-X0)
        endif
        if ( abs(X1-me%dlsr%x2)<half*Hmin ) then
            fracint = abs(X1-X0)/Hmin
            fracsub = tenth
            if ( fracint<=five ) fracsub = half/fracint
            me%dlsr%x2 = X1 - fracsub*(X1-X0)
        endif
        Jflag = 1
        X = me%dlsr%x2
        !  Return to the calling routine to get a value of GX = g(X). -----------
    endif
end subroutine droots

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! DSETPK is called by DSTOKA to interface with the user-supplied
!! routine JAC, to compute and process relevant parts of
!! the matrix P = I - H*EL(1)*J, where J is the Jacobian df/dy,
!! as need for preconditioning matrix operations later.
!!
!! In addition to variables described previously, communication
!! with DSETPK uses the following:
!!
!! Y
!!
!! : array containing predicted values on entry.
!!
!! YSV
!!
!! : array containing predicted y, to be saved (YH1 in DSTOKA).
!!
!! FTEM
!!
!! : work array of length N (ACOR in DSTOKA).
!!
!! SAVF
!!
!! : array containing f evaluated at predicted y.
!!
!! JOK
!!
!! : input flag showing whether it was judged that Jacobian matrix
!! data need not be recomputed (JOK = 1) or needs to be (JOK = -1).
!!
!! WM
!!
!! : real work space for matrices.
!! Space for preconditioning data starts at WM(LOCWP).
!!
!! IWM
!!
!! : integer work space.
!! Space for preconditioning data starts at IWM(LOCIWP).
!!
!! IERPJ
!!
!! : output error flag,  = 0 if no trouble, .gt. 0 if
!! JAC returned an error flag.
!!
!! JCUR
!!
!! : output flag to indicate whether the matrix data involved
!! is now current (JCUR = 1) or not (JCUR = 0).
!!
!! This routine also uses Common variables EL0, H, TN, IERPJ, JCUR, NJE.
!-----------------------------------------------------------------------
recursive subroutine dsetpk(me,Neq,Y,Ysv,Ewt,Ftem,Savf,Jok,Wm,Iwm,f,jac)

    class(odepack_class), intent(inout) :: me   !! the solver state
    integer       :: Neq(*)
    real(wp) :: Y(*)
    real(wp) :: Ysv(*)
    real(wp) :: Ewt(*)
    real(wp) :: Ftem(*)
    real(wp) :: Savf(*)
    integer       :: Jok
    real(wp) :: Wm(*)
    integer       :: Iwm(*)
    external :: f
    procedure(lsodkr_jac) :: jac

    real(wp) :: hl0
    integer       :: ier

    me%dls1%ierpj = 0
    me%dls1%jcur = 0

    if ( Jok==-1 ) me%dls1%jcur = 1

    hl0 = me%dls1%el0*me%dls1%h
    call me%call_lsodkr_jac(jac, f,Neq,me%dls1%tn,Y,Ysv,Ewt,Savf,Ftem,hl0,Jok,Wm(me%dlpk%locwp),Iwm(me%dlpk%lociwp),ier)
    me%dls1%nje = me%dls1%nje + 1

    if ( ier==0 ) return

    me%dls1%ierpj = 1

end subroutine dsetpk

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine acts as an interface between the core integrator
!! routine and the DSOLBT routine for the solution of the linear system
!! arising from chord iteration.
!! Communication with DSLSBT uses the following variables:
!!
!! WM
!!
!! : real work space containing the LU decomposition,
!! starting at WM(3).
!!
!! IWM
!!
!! : integer work space containing pivot information, starting at
!! IWM(21).  IWM also contains block structure parameters
!! MB = IWM(1) and NB = IWM(2).
!!
!! X
!!
!! : the right-hand side vector on input, and the solution vector
!! on output, of length N.
!!
!! TEM
!!
!! : vector of work space of length N, not used in this version.
!-----------------------------------------------------------------------
recursive subroutine dslsbt(me,Wm,Iwm,X,Tem)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    real(wp),intent(inout) :: Wm(*)
    integer, intent(inout) :: Iwm(*)
    real(wp),intent(inout) :: X(*)
    real(wp), intent(in) :: Tem(*)
    !
    integer :: lblox, lpb, lpc, mb, nb
    !
    mb = Iwm(1)
    nb = Iwm(2)
    lblox = mb*mb*nb
    lpb = 3 + lblox
    lpc = lpb + lblox
    call dsolbt(mb,nb,Wm(3),Wm(lpb),Wm(lpc),X,Iwm(21))

end subroutine dslsbt

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! Solution of block-tridiagonal linear system.
!! Coefficient matrix must have been previously processed by DDECBT.
!! M, N, A,B,C, and IP  must not have been changed since call to DDECBT.
!! Written by A. C. Hindmarsh.
!!### Input
!!
!! M
!!
!! : order of each block.
!!
!! N
!!
!! : number of blocks in each direction of matrix.
!!
!! A,B,C
!!
!! : M by M by N arrays containing block LU decomposition
!! of coefficient matrix from DDECBT.
!!
!! IP
!!
!! : M by N integer array of pivot information from DDECBT.
!!
!! Y
!!
!! : array of length M*N containg the right-hand side vector
!! (treated as an M by N array here).
!!
!!### Output
!!
!! Y
!!
!! : solution vector, of length M*N.
!!
!! External routines required: DGESL (LINPACK) and DDOT (BLAS).
!-----------------------------------------------------------------------
recursive subroutine dsolbt(M,N,A,B,C,Y,Ip)
    !
    integer, intent(in) :: M
    integer,intent(in)          :: N
    real(wp), intent(in) :: A(M,M,N)
    real(wp), intent(in) :: B(M,M,N)
    real(wp), intent(in) :: C(M,M,N)
    real(wp),intent(inout) :: Y(M,N)
    integer, intent(in) :: Ip(M,N)
    !
    real(wp) :: dpr
    integer :: i , k , kb , km1 , kp1 , nm1 , nm2
    !
    nm1 = N - 1
    nm2 = N - 2
    ! Forward solution sweep. ----------------------------------------------
    call dgesl(A,M,M,Ip,Y,0)

    do k = 2 , nm1
        km1 = k - 1
        do i = 1 , M
            dpr = ddot(M,C(i,1,k),M,Y(1,km1),1)
            Y(i,k) = Y(i,k) - dpr
        enddo
        call dgesl(A(1,1,k),M,M,Ip(1,k),Y(1,k),0)
    enddo

    do i = 1 , M
        dpr = ddot(M,C(i,1,N),M,Y(1,nm1),1) + ddot(M,B(i,1,N),M,Y(1,nm2),1)
        Y(i,N) = Y(i,N) - dpr
    enddo

    call dgesl(A(1,1,N),M,M,Ip(1,N),Y(1,N),0)

    ! Backward solution sweep. ---------------------------------------------
    do kb = 1 , nm1
        k = N - kb
        kp1 = k + 1
        do i = 1 , M
            dpr = ddot(M,B(i,1,k),M,Y(1,kp1),1)
            Y(i,k) = Y(i,k) - dpr
        enddo
    enddo

    do i = 1 , M
        dpr = ddot(M,C(i,1,1),M,Y(1,3),1)
        Y(i,1) = Y(i,1) - dpr
    enddo

end subroutine dsolbt

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine interfaces to one of DSPIOM, DSPIGMR, DPCG, DPCGS, or
!! DUSOL, for the solution of the linear system arising from a Newton
!! iteration.  It is called if MITER .ne. 0.
!! In addition to variables described elsewhere,
!! communication with DSOLPK uses the following variables:
!!
!! WM
!!
!! : real work space containing data for the algorithm
!! (Krylov basis vectors, Hessenberg matrix, etc.)
!! IWM
!! : integer work space containing data for the algorithm
!!
!! X
!!
!! : the right-hand side vector on input, and the solution vector
!! on output, of length N.
!!
!! IERSL
!!
!! : output flag (in Common):
!!       ERSL =  0 means no trouble occurred.
!!       ERSL =  1 means the iterative method failed to converge.
!!                 If the preconditioner is out of date, the step
!!                 is repeated with a new preconditioner.
!!                 Otherwise, the stepsize is reduced (forcing a
!!                 new evaluation of the preconditioner) and the
!!                 step is repeated.
!!       ERSL = -1 means there was a nonrecoverable error in the
!!                 iterative solver, and an error exit occurs.
!!
!! This routine also uses the Common variables TN, EL0, H, N, MITER,
!! DELT, EPCON, SQRTN, RSQRTN, MAXL, KMP, MNEWT, NNI, NLI, NPS, NCFL,
!! LOCWP, LOCIWP.
!-----------------------------------------------------------------------
recursive subroutine dsolpk(me,Neq,Y,Savf,X,Ewt,Wm,Iwm,f,psol)

    class(odepack_class), intent(inout) :: me   !! the solver state
    integer        :: Neq(*)
    real(wp)  :: Y(*)
    real(wp)  :: Savf(*)
    real(wp)  :: X(*)
    real(wp), intent(inout) :: Ewt(*)
    real(wp)  :: Wm(*)
    integer        :: Iwm(*)
    external       :: f
    external       :: psol

    real(wp) :: delta, hl0
    integer :: iflag, lb, ldl, lgmr, lhes, liom, lp, lpcg, lq, lr, lv, lw, lwk, lz, maxlp1, npsl

    me%dls1%iersl = 0
    hl0 = me%dls1%h*me%dls1%el0
    delta = me%dlpk%delt*me%dlpk%epcon
    select case (me%dls1%miter)
    case (2)
        !-----------------------------------------------------------------------
        !  Use the SPIGMR algorithm to solve the linear system P*x = -f.
        !-----------------------------------------------------------------------
        maxlp1 = me%dlpk%maxl + 1
        lv = 1
        lb = lv + me%dls1%n*me%dlpk%maxl
        lhes = lb + me%dls1%n + 1
        lq = lhes + me%dlpk%maxl*maxlp1
        lwk = lq + 2*me%dlpk%maxl
        ldl = lwk + min(1,me%dlpk%maxl-me%dlpk%kmp)*me%dls1%n
        !X!call dcopy(dls1%n,X,1,Wm(lb),1)
        Wm(lb:lb+me%dls1%n-1) = X(1:me%dls1%n)!X!
        call dscal(me%dls1%n,me%dlpk%rsqrtn,Ewt,1)
        call dspigmr(me,Neq,me%dls1%tn,Y,Savf,Wm(lb),Ewt,me%dls1%n,me%dlpk%maxl,maxlp1, &
                   & me%dlpk%kmp,delta,hl0,me%dlpk%jpre,me%dlpk%mnewt,f,psol,npsl,X,   &
                   & Wm(lv),Wm(lhes),Wm(lq),lgmr,Wm(me%dlpk%locwp),Iwm(me%dlpk%lociwp),Wm(lwk),Wm(ldl),iflag)
        me%dlpk%nni = me%dlpk%nni + 1
        me%dlpk%nli = me%dlpk%nli + lgmr
        me%dlpk%nps = me%dlpk%nps + npsl
        call dscal(me%dls1%n,me%dlpk%sqrtn,Ewt,1)
        if ( iflag/=0 ) me%dlpk%ncfl = me%dlpk%ncfl + 1
        if ( iflag>=2 ) me%dls1%iersl = 1
        if ( iflag<0 ) me%dls1%iersl = -1
    case (3)
        !-----------------------------------------------------------------------
        !  Use DPCG to solve the linear system P*x = -f
        !-----------------------------------------------------------------------
        lr = 1
        lp = lr + me%dls1%n
        lw = lp + me%dls1%n
        lz = lw + me%dls1%n
        lwk = lz + me%dls1%n
        !X!call dcopy(dls1%n,X,1,Wm(lr),1)
        Wm(lr:lr+me%dls1%n-1) = X(1:me%dls1%n)!X!
        call dpcg(me,Neq,me%dls1%tn,Y,Savf,Wm(lr),Ewt,me%dls1%n,me%dlpk%maxl,delta,hl0, &
                & me%dlpk%jpre,me%dlpk%mnewt,f,psol,npsl,X,Wm(lp),Wm(lw),Wm(lz), &
                & lpcg,Wm(me%dlpk%locwp),Iwm(me%dlpk%lociwp),Wm(lwk),iflag)
        me%dlpk%nni = me%dlpk%nni + 1
        me%dlpk%nli = me%dlpk%nli + lpcg
        me%dlpk%nps = me%dlpk%nps + npsl
        if ( iflag/=0 ) me%dlpk%ncfl = me%dlpk%ncfl + 1
        if ( iflag>=2 ) me%dls1%iersl = 1
        if ( iflag<0 ) me%dls1%iersl = -1
    case (4)
        !-----------------------------------------------------------------------
        !  Use DPCGS to solve the linear system P*x = -f
        !-----------------------------------------------------------------------
        lr = 1
        lp = lr + me%dls1%n
        lw = lp + me%dls1%n
        lz = lw + me%dls1%n
        lwk = lz + me%dls1%n
        !X!call dcopy(dls1%n,X,1,Wm(lr),1)
        Wm(lr:lr+me%dls1%n-1) = X(1:me%dls1%n)!X!
        call dpcgs(me,Neq,me%dls1%tn,Y,Savf,Wm(lr),Ewt,me%dls1%n,me%dlpk%maxl,delta,hl0, &
                 & me%dlpk%jpre,me%dlpk%mnewt,f,psol,npsl,X,Wm(lp),Wm(lw),Wm(lz),&
                 & lpcg,Wm(me%dlpk%locwp),Iwm(me%dlpk%lociwp),Wm(lwk),iflag)
        me%dlpk%nni = me%dlpk%nni + 1
        me%dlpk%nli = me%dlpk%nli + lpcg
        me%dlpk%nps = me%dlpk%nps + npsl
        if ( iflag/=0 ) me%dlpk%ncfl = me%dlpk%ncfl + 1
        if ( iflag>=2 ) me%dls1%iersl = 1
        if ( iflag<0 ) me%dls1%iersl = -1
    case (5,6,7,8,9)
        !-----------------------------------------------------------------------
        !  Use DUSOL, which interfaces to PSOL, to solve the linear system
        !  (no Krylov iteration).
        !-----------------------------------------------------------------------
        lb = 1
        lwk = lb + me%dls1%n
        !X!call dcopy(dls1%n,X,1,Wm(lb),1)
        Wm(lb:lb+me%dls1%n-1) = X(1:me%dls1%n)!X!
        call dusol(me,Neq,me%dls1%tn,Y,Savf,Wm(lb),Ewt,me%dls1%n,delta,hl0,me%dlpk%mnewt, &
                  &psol,npsl,X,Wm(me%dlpk%locwp),Iwm(me%dlpk%lociwp),Wm(lwk),iflag)
        me%dlpk%nni = me%dlpk%nni + 1
        me%dlpk%nps = me%dlpk%nps + npsl
        if ( iflag/=0 ) me%dlpk%ncfl = me%dlpk%ncfl + 1
        if ( iflag==3 ) me%dls1%iersl = 1
        if ( iflag<0 ) me%dls1%iersl = -1
    case default
        !-----------------------------------------------------------------------
        !  Use the SPIOM algorithm to solve the linear system P*x = -f.
        !-----------------------------------------------------------------------
        lv = 1
        lb = lv + me%dls1%n*me%dlpk%maxl
        lhes = lb + me%dls1%n
        lwk = lhes + me%dlpk%maxl*me%dlpk%maxl
        !X!call dcopy(dls1%n,X,1,Wm(lb),1)
        Wm(lb:lb+me%dls1%n-1) = X(1:me%dls1%n)!X!
        call dscal(me%dls1%n,me%dlpk%rsqrtn,Ewt,1)
        call dspiom(me,Neq,me%dls1%tn,Y,Savf,Wm(lb),Ewt,me%dls1%n,me%dlpk%maxl,me%dlpk%kmp, &
                  & delta,hl0,me%dlpk%jpre,me%dlpk%mnewt,f,psol,npsl,X,Wm(lv),       &
                  & Wm(lhes),Iwm,liom,Wm(me%dlpk%locwp),Iwm(me%dlpk%lociwp),Wm(lwk),iflag)
        me%dlpk%nni = me%dlpk%nni + 1
        me%dlpk%nli = me%dlpk%nli + liom
        me%dlpk%nps = me%dlpk%nps + npsl
        call dscal(me%dls1%n,me%dlpk%sqrtn,Ewt,1)
        if ( iflag/=0 ) me%dlpk%ncfl = me%dlpk%ncfl + 1
        if ( iflag>=2 ) me%dls1%iersl = 1
        if ( iflag<0 ) me%dls1%iersl = -1

    endselect

end subroutine dsolpk

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine manages the solution of the linear system arising from
!! a chord iteration.  It is called if MITER .ne. 0.
!!
!! If MITER is 1 or 2, it calls CDRV to accomplish this.
!!
!! If MITER = 3 it updates the coefficient H*EL0 in the diagonal
!! matrix, and then computes the solution.
!! communication with DSOLSS uses the following variables:
!!
!! WK
!!
!! : real work space containing the inverse diagonal matrix if
!! MITER = 3 and the LU decomposition of the matrix otherwise.
!! Storage of matrix elements starts at WK(3).
!! WK also contains the following matrix-related data:
!!
!!         WK(1) = SQRT(UROUND) (not used here),
!!         WK(2) = HL0, the previous value of H*EL0, used if MITER = 3.
!!
!! IWK
!!
!! : integer work space for matrix-related data, assumed to
!! be equivalenced to WK.  In addition, WK(IPRSP) and IWK(IPISP)
!! are assumed to have identical locations.
!!
!! X
!!
!! : the right-hand side vector on input, and the solution vector
!! on output, of length N.
!!
!! TEM
!!
!! : vector of work space of length N, not used in this version.
!!
!! IERSL
!!
!! : output flag (in Common).
!!
!!            IERSL = 0  if no trouble occurred.
!!            IERSL = -1 if CDRV returned an error flag (MITER = 1 or 2).
!!                       This should never occur and is considered fatal.
!!            IERSL = 1  if a singular matrix arose with MITER = 3.
!!
!-----------------------------------------------------------------------
! This routine also uses other variables in global structures
!-----------------------------------------------------------------------
recursive subroutine dsolss(me,Wk,Iwk,X,Tem)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    real(wp),intent(inout) :: Wk(*)
    integer, intent(inout) :: Iwk(*)
    real(wp),intent(inout) :: X(*)
    real(wp), intent(in) :: Tem(*)
    !
    real(wp) :: di, hl0, phl0, r
    integer :: i
       !
    me%dls1%iersl = 0
    select case (me%dls1%miter)
    case (3)
        !
        phl0 = Wk(2)
        hl0 = me%dls1%h*me%dls1%el0
        Wk(2) = hl0
        if ( hl0/=phl0 ) then
            r = hl0/phl0
            do i = 1, me%dls1%n
                di = 1.0_wp - r*(1.0_wp-1.0_wp/Wk(i+2))
                if ( abs(di)==0.0_wp ) then
                    me%dls1%iersl = 1
                    return
                else
                    Wk(i+2) = 1.0_wp/di
                endif
            enddo
        endif
    case default
        call cdrv(me%dls1%n,Iwk(me%dlss%ipr),Iwk(me%dlss%ipc),Iwk(me%dlss%ipic),Iwk(me%dlss%ipian),Iwk(me%dlss%ipjan), &
                  Wk(me%dlss%ipa),X,X,me%dlss%nsp,&
                & Iwk(me%dlss%ipisp),Wk(me%dlss%iprsp),me%dlss%iesp,4,me%dls1%iersl)
        if ( me%dls1%iersl/=0 ) me%dls1%iersl = -1
        return
    endselect

    do i = 1, me%dls1%n
        X(i) = Wk(i+2)*X(i)
    enddo

end subroutine dsolss

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### DESCRIPTION
!!
!!  This routine manages the solution of the linear system arising from
!!  a chord iteration.  It is called if MITER .ne. 0.
!!
!!  If MITER is 1 or 2, it calls DGESL to accomplish this.
!!
!!  If MITER = 3 it updates the coefficient h*EL0 in the diagonal
!!  matrix, and then computes the solution.
!!
!!  If MITER is 4 or 5, it calls DGBSL.
!!
!!### OPTIONS
!!
!!  Communication with DSOLSY uses the following variables:
!!
!!  WM
!!
!!  : real work space containing the inverse diagonal matrix if
!!  MITER = 3 and the LU decomposition of the matrix otherwise.
!!  Storage of matrix elements starts at WM(3).
!!  WM also contains the following matrix-related data:
!!
!!          WM(1) = SQRT(UROUND) (not used here),
!!          WM(2) = HL0, the previous value of h*EL0, used if MITER = 3.
!!
!!  IWM
!!
!!  : integer work space containing pivot information, starting at
!!  IWM(21), if MITER is 1, 2, 4, or 5.
!!
!!  IWM also contains band parameters ML = IWM(1)
!!  and MU = IWM(2) if MITER is 4 or 5.
!!
!!  X
!!
!!  : the right-hand side vector on input, and the solution vector
!!  on output, of length N.
!!
!!  TEM
!!
!!  : vector of work space of length N, not used in this version.
!!
!!  IERSL
!!
!!  : output flag (in COMMON).  IERSL = 0 if no trouble occurred.
!!
!!  IERSL
!!
!!  : 1 if a singular matrix arose with MITER = 3.
!!
!-----------------------------------------------------------------------
! ### SUBSIDIARY
! ### PURPOSE  ODEPACK linear system solver.
! ### TYPE      DOUBLE PRECISION (SSOLSY-S, DSOLSY-D)
! ### AUTHOR  Hindmarsh, Alan C., (LLNL)
! ### SEE ALSO  DLSODE
! ### ROUTINES CALLED  DGBSL, DGESL
! ### COMMON BLOCKS    DLS001
! ### REVISION HISTORY  (YYMMDD)
!     19791129  DATE WRITTEN
!     19890501  Modified prologue to SLATEC/LDOC format.  (FNF)
!     19890503  Minor cosmetic changes.  (FNF)
!     19930809  Renamed to allow single/double precision versions. (ACH)
!     20010418  Reduced size of Common block /DLS001/. (ACH)
!     20031105  Restored 'own' variables to Common block /DLS001/, to
!             enable interrupt/restart feature. (ACH)
! ### END PROLOGUE  DSOLSY
!-----------------------------------------------------------------------
!  This routine also uses the COMMON variables EL0, H, MITER, and N.
!-----------------------------------------------------------------------
recursive subroutine dsolsy(me,Wm,Iwm,X,Tem)

    class(odepack_class), intent(inout) :: me   !! the solver state
    real(wp),intent(inout) :: Wm(*)
    integer, intent(inout) :: Iwm(*)
    real(wp),intent(inout) :: X(*)
    real(wp), intent(in) :: Tem(*)

    real(wp) :: di, hl0, phl0, r
    integer :: i, meband, ml, mu

    me%dls1%iersl = 0
    select case (me%dls1%miter)
    case (3)
        phl0 = Wm(2)
        hl0 = me%dls1%h*me%dls1%el0
        Wm(2) = hl0
        if ( hl0/=phl0 ) then
            r = hl0/phl0
            do i = 1, me%dls1%n
                di = 1.0_wp - r*(1.0_wp-1.0_wp/Wm(i+2))
                if ( abs(di)==0.0_wp ) then
                    me%dls1%iersl = 1
                    return
                else
                    Wm(i+2) = 1.0_wp/di
                endif
            enddo
        endif
        do i = 1, me%dls1%n
            X(i) = Wm(i+2)*X(i)
        enddo
    case (4,5)
        ml = Iwm(1)
        mu = Iwm(2)
        meband = 2*ml + mu + 1
        call dgbsl(Wm(3),meband,me%dls1%n,ml,mu,Iwm(21),X,0)
    case default
        call dgesl(Wm(3),me%dls1%n,me%dls1%n,Iwm(21),X,0)
    endselect
end subroutine dsolsy

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! DSTODA performs one step of the integration of an initial value
!! problem for a system of ordinary differential equations.
!!
!! Note: DSTODA is independent of the value of the iteration method
!! indicator MITER, when this is .ne. 0, and hence is independent
!! of the type of chord method used, or the Jacobian structure.
!!
!! Communication with DSTODA is done with the following variables:
!!
!! Y
!!
!! : an array of length .ge. N used as the Y argument in
!! all calls to F and JAC.
!!
!! NEQ
!!
!! : integer array containing problem size in NEQ(1), and
!! passed as the NEQ argument in all calls to F and JAC.
!!
!! YH
!!
!! : an NYH by LMAX array containing the dependent variables
!! and their approximate scaled derivatives, where
!! LMAX = MAXORD + 1.  YH(i,j+1) contains the approximate
!! j-th derivative of y(i), scaled by H**j/factorial(j)
!! (j = 0,1,...,NQ).  On entry for the first step, the first
!! two columns of YH must be set from the initial values.
!!
!! NYH
!!
!! : a constant integer .ge. N, the first dimension of YH.
!!
!! YH1
!!
!! : a one-dimensional array occupying the same space as YH.
!!
!! EWT
!!
!! : an array of length N containing multiplicative weights
!! for local error measurements.  Local errors in y(i) are
!! compared to 1.0/EWT(i) in various error tests.
!!
!! SAVF
!!
!! : an array of working storage, of length N.
!!
!! ACOR
!!
!! : a work array of length N, used for the accumulated
!! corrections.  On a successful return, ACOR(i) contains
!! the estimated one-step local error in y(i).
!!
!! WM,IWM
!!
!! : real and integer work arrays associated with matrix
!! operations in chord iteration (MITER .ne. 0).
!!
!! PJAC
!!
!! : name of routine to evaluate and preprocess Jacobian matrix
!! and P = I - H*EL0*Jac, if a chord method is being used.
!! It also returns an estimate of norm(Jac) in PDNORM.
!!
!! SLVS
!!
!! : name of routine to solve linear system in chord iteration.
!!
!! CCMAX
!!
!! : maximum relative change in H*EL0 before PJAC is called.
!!
!! H
!!
!! : the step size to be attempted on the next step.
!! H is altered by the error control algorithm during the
!! problem.  H can be either positive or negative, but its
!! sign must remain constant throughout the problem.
!!
!! HMIN
!!
!! : the minimum absolute value of the step size H to be used.
!!
!! HMXI
!!
!! : inverse of the maximum absolute value of H to be used.
!! HMXI = 0.0 is allowed and corresponds to an infinite HMAX.
!! HMIN and HMXI may be changed at any time, but will not
!! take effect until the next change of H is considered.
!!
!! TN
!!
!! : the independent variable. TN is updated on each step taken.
!!
!! JSTART
!!
!! : an integer used for input only, with the following
!! values and meanings:
!!               0  perform the first step.
!!           .gt.0  take a new step continuing from the last.
!!              -1  take the next step with a new value of H,
!!                    N, METH, MITER, and/or matrix parameters.
!!              -2  take the next step with a new value of H,
!!                    but with other inputs unchanged.
!!          On return, JSTART is set to 1 to facilitate continuation.
!!
!! KFLAG
!!
!! : a completion code with the following meanings:
!!               0  the step was succesful.
!!              -1  the requested error could not be achieved.
!!              -2  corrector convergence could not be achieved.
!!              -3  fatal error in PJAC or SLVS.
!! A return with KFLAG = -1 or -2 means either
!! ABS(H) = HMIN or 10 consecutive failures occurred.
!! On a return with KFLAG negative, the values of TN and
!! the YH array are as of the beginning of the last
!! step, and H is the last step size attempted.
!!
!! MAXORD
!!
!! : the maximum order of integration method to be allowed.
!!
!! MAXCOR
!!
!! : the maximum number of corrector iterations allowed.
!!
!! MSBP
!!
!! : maximum number of steps between PJAC calls (MITER .gt. 0).
!!
!! MXNCF
!!
!! : maximum number of convergence failures allowed.
!!
!! METH
!!
!! : current method.
!!          METH = 1 means Adams method (nonstiff)
!!          METH = 2 means BDF method (stiff)
!!          METH may be reset by DSTODA.
!!
!! MITER
!!
!! : corrector iteration method.
!! MITER = 0 means functional iteration.
!! MITER = JT .gt. 0 means a chord iteration corresponding
!! to Jacobian type JT.  (The DLSODA/DLSODAR argument JT is
!! communicated here as JTYP, but is not used in DSTODA
!! except to load MITER following a method switch.)
!! MITER may be reset by DSTODA.
!!
!! N
!!
!! : the number of first-order differential equations.
!-----------------------------------------------------------------------
recursive subroutine dstoda(me,Neq,Y,Yh,Nyh,Yh1,Ewt,Savf,Acor,Wm,Iwm,f,jac,pjac,slvs)
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer                      :: Neq(*)
    real(wp),intent(inout)  :: Y(*)
    integer                      :: Nyh
    real(wp),intent(inout)  :: Yh(Nyh,*)
    real(wp),intent(inout)  :: Yh1(*)
    real(wp)                :: Ewt(*)
    real(wp),intent(inout)  :: Savf(*)
    real(wp),intent(inout)  :: Acor(*)
    real(wp)                :: Wm(*)
    integer                      :: Iwm(*)
    procedure(ode_f) :: f
    external :: jac
    procedure(pjac_explicit) :: pjac
    procedure(slvs_any) :: slvs

    real(wp) :: dcon, ddn, del, delp, dsm, dup, exdn, exup, pdh, pnorm, r, rate, rh, rhdn, rhup, rm, told
    integer  :: i, iredo, j, m, ncf, newq
    logical  :: converged  !! the corrector converged
    logical  :: failed     !! the corrector failed (or PJAC or SLVS did)
    !> stability limits of the Adams methods (orders 1 to 12)
    real(wp),parameter :: sm1(12) =&
                        & [0.5_wp, 0.575_wp, 0.55_wp, 0.45_wp, 0.35_wp, 0.25_wp, 0.20_wp, 0.15_wp, 0.10_wp, 0.075_wp, 0.050_wp, &
                           0.025_wp]

    me%dls1%kflag = 0
    told = me%dls1%tn
    ncf = 0
    me%dls1%ierpj = 0
    me%dls1%iersl = 0
    me%dls1%jcur = 0
    me%dls1%icf = 0
    delp = 0.0_wp

    if ( me%dls1%jstart>0 ) then
        ! a new step, continuing from the last one
    elseif ( me%dls1%jstart==-1 ) then
        !-----------------------------------------------------------------------
        !  Preliminaries needed when JSTART = -1.
        !  IPUP is set to MITER to force a matrix update.
        !  If an order increase is about to be considered (IALTH = 1),
        !  IALTH is reset to 2 to postpone consideration one more step.
        !  If the caller has changed METH, DCFODE is called to reset
        !  the coefficients of the method.
        !  If H is to be changed, YH must be rescaled.
        !  If H or METH is being changed, IALTH is reset to L = NQ + 1
        !  to prevent further changes in H for that many steps.
        !-----------------------------------------------------------------------
        me%dls1%ipup = me%dls1%miter
        me%dls1%lmax = me%dls1%maxord + 1
        if ( me%dls1%ialth==1 ) me%dls1%ialth = 2
        if ( me%dls1%meth/=me%dlsa%mused ) then
            call dcfode(me%dls1%meth,me%dls1%elco,me%dls1%tesco)
            me%dls1%ialth = me%dls1%l
            call set_coefficients()
        endif
        call new_h_from_caller()
    elseif ( me%dls1%jstart==-2 ) then
        call new_h_from_caller()
    else
        !-----------------------------------------------------------------------
        !  On the first call, the order is set to 1, and other variables are
        !  initialized.  RMAX is the maximum ratio by which H can be increased
        !  in a single step.  It is initially 1.E4 to compensate for the small
        !  initial H, but then is normally equal to 10.  If a failure
        !  occurs (in corrector convergence or error test), RMAX is set to 2
        !  for the next increase.
        !  DCFODE is called to get the needed coefficients for both methods.
        !-----------------------------------------------------------------------
        me%dls1%lmax = me%dls1%maxord + 1
        me%dls1%nq = 1
        me%dls1%l = 2
        me%dls1%ialth = 2
        me%dls1%rmax = 10000.0_wp
        me%dls1%rc = 0.0_wp
        me%dls1%el0 = 1.0_wp
        me%dls1%crate = 0.7_wp
        me%dls1%hold = me%dls1%h
        me%dls1%nslp = 0
        me%dls1%ipup = me%dls1%miter
        me%dlsa%icount = 20
        me%dlsa%irflag = 0
        me%dlsa%pdest = 0.0_wp
        me%dlsa%pdlast = 0.0_wp
        me%dlsa%ratio = 5.0_wp
        call dcfode(2,me%dls1%elco,me%dls1%tesco)
        do i = 1, 5
            me%dlsa%cm2(i) = me%dls1%tesco(2,i)*me%dls1%elco(i+1,i)
        enddo
        call dcfode(1,me%dls1%elco,me%dls1%tesco)
        do i = 1, 12
            me%dlsa%cm1(i) = me%dls1%tesco(2,i)*me%dls1%elco(i+1,i)
        enddo
        call set_coefficients()
    endif

    ATTEMPT: do   ! attempt a step with the current H and order
        !-----------------------------------------------------------------------
        !  This section computes the predicted values by effectively
        !  multiplying the YH array by the Pascal triangle matrix.
        !  RC is the ratio of new to old values of the coefficient  H*EL(1).
        !  When RC differs from 1 by more than CCMAX, IPUP is set to MITER
        !  to force PJAC to be called, if a Jacobian is involved.
        !  In any case, PJAC is called at least every MSBP steps.
        !-----------------------------------------------------------------------
        if ( abs(me%dls1%rc-1.0_wp)>me%dls1%ccmax ) me%dls1%ipup = me%dls1%miter
        if ( me%dls1%nst>=me%dls1%nslp+me%dls1%msbp ) me%dls1%ipup = me%dls1%miter
        me%dls1%tn = me%dls1%tn + me%dls1%h
        call predict(+1)
        pnorm = dmnorm(me%dls1%n,Yh1,Ewt)

        CORRECTOR: do
            !-----------------------------------------------------------------------
            !  Up to MAXCOR corrector iterations are taken.  A convergence test is
            !  made on the RMS-norm of each correction, weighted by the error
            !  weight vector EWT.  The sum of the corrections is accumulated in the
            !  vector ACOR(i).  The YH array is not altered in the corrector loop.
            !-----------------------------------------------------------------------
            m = 0
            rate = 0.0_wp
            del = 0.0_wp
            do i = 1, me%dls1%n
                Y(i) = Yh(i,1)
            enddo
            call me%call_ode_f(f, Neq,me%dls1%tn,Y,Savf)
            me%dls1%nfe = me%dls1%nfe + 1
            converged = .false.
            failed = .false.
            !-----------------------------------------------------------------------
            !  If indicated, the matrix P = I - h*el(1)*J is reevaluated and
            !  preprocessed before starting the corrector iteration.  IPUP is set
            !  to 0 as an indicator that this has been done.
            !-----------------------------------------------------------------------
            if ( me%dls1%ipup>0 ) then
                call pjac(me,Neq,Y,Yh,Nyh,Ewt,Acor,Savf,Wm,Iwm,f,jac)
                me%dls1%ipup = 0
                me%dls1%rc = 1.0_wp
                me%dls1%nslp = me%dls1%nst
                me%dls1%crate = 0.7_wp
                failed = me%dls1%ierpj/=0
            endif
            if ( .not.failed ) then
                do i = 1, me%dls1%n
                    Acor(i) = 0.0_wp
                enddo
                ITERATION: do
                    if ( me%dls1%miter/=0 ) then
                        !-----------------------------------------------------------------------
                        !  In the case of the chord method, compute the corrector error,
                        !  and solve the linear system with that as right-hand side and
                        !  P as coefficient matrix.
                        !-----------------------------------------------------------------------
                        do i = 1, me%dls1%n
                            Y(i) = me%dls1%h*Savf(i) - (Yh(i,2)+Acor(i))
                        enddo
                        call slvs(me,Wm,Iwm,Y,Savf)
                        if ( me%dls1%iersl<0 ) then
                            failed = .true.
                            exit ITERATION
                        endif
                        if ( me%dls1%iersl>0 ) exit ITERATION
                        del = dmnorm(me%dls1%n,Y,Ewt)
                        do i = 1, me%dls1%n
                            Acor(i) = Acor(i) + Y(i)
                            Y(i) = Yh(i,1) + me%dls1%el(1)*Acor(i)
                        enddo
                    else
                        !-----------------------------------------------------------------------
                        !  In the case of functional iteration, update Y directly from
                        !  the result of the last function evaluation.
                        !-----------------------------------------------------------------------
                        do i = 1, me%dls1%n
                            Savf(i) = me%dls1%h*Savf(i) - Yh(i,2)
                            Y(i) = Savf(i) - Acor(i)
                        enddo
                        del = dmnorm(me%dls1%n,Y,Ewt)
                        do i = 1, me%dls1%n
                            Y(i) = Yh(i,1) + me%dls1%el(1)*Savf(i)
                            Acor(i) = Savf(i)
                        enddo
                    endif
                    !-----------------------------------------------------------------------
                    !  Test for convergence.  If M .gt. 0, an estimate of the convergence
                    !  rate constant is stored in CRATE, and this is used in the test.
                    !
                    !  We first check for a change of iterates that is the size of
                    !  roundoff error.  If this occurs, the iteration has converged, and a
                    !  new rate estimate is not formed.
                    !  In all other cases, force at least two iterations to estimate a
                    !  local Lipschitz constant estimate for Adams methods.
                    !  On convergence, form PDEST = local maximum Lipschitz constant
                    !  estimate.  PDLAST is the most recent nonzero estimate.
                    !-----------------------------------------------------------------------
                    if ( del<=100.0_wp*pnorm*me%dls1%uround ) then
                        converged = .true.
                        exit ITERATION
                    endif
                    if ( m/=0 .or. me%dls1%meth/=1 ) then
                        if ( m/=0 ) then
                            rm = 1024.0_wp
                            if ( del<=1024.0_wp*delp ) rm = del/delp
                            rate = max(rate,rm)
                            me%dls1%crate = max(0.2_wp*me%dls1%crate,rm)
                        endif
                        dcon = del*min(1.0_wp,1.5_wp*me%dls1%crate)/(me%dls1%tesco(2,me%dls1%nq)*me%dls1%conit)
                        if ( dcon<=1.0_wp ) then
                            me%dlsa%pdest = max(me%dlsa%pdest,rate/abs(me%dls1%h*me%dls1%el(1)))
                            if ( me%dlsa%pdest/=0.0_wp ) me%dlsa%pdlast = me%dlsa%pdest
                            converged = .true.
                            exit ITERATION
                        endif
                    endif
                    !-----------------------------------------------------------------------
                    !  The corrector iteration failed to converge.
                    !  If MITER .ne. 0 and the Jacobian is out of date, PJAC is called for
                    !  the next try.  Otherwise the YH array is retracted to its values
                    !  before prediction, and H is reduced, if possible.  If H cannot be
                    !  reduced or MXNCF failures have occurred, exit with KFLAG = -2.
                    !-----------------------------------------------------------------------
                    m = m + 1
                    if ( m==me%dls1%maxcor ) exit ITERATION
                    if ( .not.(m<2 .or. del<=2.0_wp*delp) ) exit ITERATION
                    delp = del
                    call me%call_ode_f(f, Neq,me%dls1%tn,Y,Savf)
                    me%dls1%nfe = me%dls1%nfe + 1
                enddo ITERATION
                if ( converged ) exit CORRECTOR
                ! with an old Jacobian, try again with a new one
                if ( .not.failed .and. me%dls1%miter/=0 .and. me%dls1%jcur/=1 ) then
                    me%dls1%icf = 1
                    me%dls1%ipup = me%dls1%miter
                    cycle CORRECTOR
                endif
            endif
            me%dls1%icf = 2
            ncf = ncf + 1
            me%dls1%rmax = 2.0_wp
            me%dls1%tn = told
            call predict(-1)
            if ( me%dls1%ierpj<0 .or. me%dls1%iersl<0 ) then
                me%dls1%kflag = -3
                exit ATTEMPT
            elseif ( abs(me%dls1%h)<=me%dls1%hmin*1.00001_wp ) then
                me%dls1%kflag = -2
                exit ATTEMPT
            elseif ( ncf==me%dls1%mxncf ) then
                me%dls1%kflag = -2
                exit ATTEMPT
            endif
            rh = 0.25_wp
            me%dls1%ipup = me%dls1%miter
            iredo = 1
            rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
            call rescale()
            cycle ATTEMPT
        enddo CORRECTOR

        !-----------------------------------------------------------------------
        !  The corrector has converged.  JCUR is set to 0
        !  to signal that the Jacobian involved may need updating later.
        !  The local error test is made.
        !-----------------------------------------------------------------------
        me%dls1%jcur = 0
        if ( m==0 ) dsm = del/me%dls1%tesco(2,me%dls1%nq)
        if ( m>0 ) dsm = dmnorm(me%dls1%n,Acor,Ewt)/me%dls1%tesco(2,me%dls1%nq)
        if ( dsm>1.0_wp ) then
            !-----------------------------------------------------------------------
            !  The error test failed.  KFLAG keeps track of multiple failures.
            !  Restore TN and the YH array to their previous values, and prepare
            !  to try the step again.  Compute the optimum step size for this or
            !  one lower order.  After 2 or more failures, H is forced to decrease
            !  by a factor of 0.2 or less.
            !-----------------------------------------------------------------------
            me%dls1%kflag = me%dls1%kflag - 1
            me%dls1%tn = told
            call predict(-1)
            me%dls1%rmax = 2.0_wp
            if ( abs(me%dls1%h)<=me%dls1%hmin*1.00001_wp ) then
                me%dls1%kflag = -1
                exit ATTEMPT
            elseif ( me%dls1%kflag<=-3 ) then
                !-----------------------------------------------------------------------
                !  Control reaches this section if 3 or more consecutive failures
                !  have occurred.  It is assumed that the elements of the YH array
                !  have accumulated errors of the wrong order.  The order is reduced
                !  by one, if possible.  Then H is reduced by a factor of 0.1 and
                !  the step is retried.  After a total of 7 consecutive failures,
                !  an exit is taken with KFLAG = -1.
                !  (In fact: the order is set to 1, and the exit is after 10.)
                !-----------------------------------------------------------------------
                if ( me%dls1%kflag==-10 ) then
                    me%dls1%kflag = -1
                    exit ATTEMPT
                endif
                rh = 0.1_wp
                rh = max(me%dls1%hmin/abs(me%dls1%h),rh)
                me%dls1%h = me%dls1%h*rh
                do i = 1, me%dls1%n
                    Y(i) = Yh(i,1)
                enddo
                call me%call_ode_f(f, Neq,me%dls1%tn,Y,Savf)
                me%dls1%nfe = me%dls1%nfe + 1
                do i = 1, me%dls1%n
                    Yh(i,2) = me%dls1%h*Savf(i)
                enddo
                me%dls1%ipup = me%dls1%miter
                me%dls1%ialth = 5
                if ( me%dls1%nq/=1 ) then
                    me%dls1%nq = 1
                    me%dls1%l = 2
                    call set_coefficients()
                endif
                cycle ATTEMPT
            endif
            iredo = 2
            rhup = 0.0_wp
        else
            !-----------------------------------------------------------------------
            !  After a successful step, update the YH array.
            !  Decrease ICOUNT by 1, and if it is -1, consider switching methods.
            !  If a method switch is made, reset various parameters,
            !  rescale the YH array, and exit.  If there is no switch,
            !  consider changing H if IALTH = 1.  Otherwise decrease IALTH by 1.
            !  If IALTH is then 1 and NQ .lt. MAXORD, then ACOR is saved for
            !  use in a possible order increase on the next step.
            !  If a change in H is considered, an increase or decrease in order
            !  by one is considered also.  A change in H is made only if it is by a
            !  factor of at least 1.1.  If not, IALTH is set to 3 to prevent
            !  testing for that many steps.
            !-----------------------------------------------------------------------
            me%dls1%kflag = 0
            iredo = 0
            me%dls1%nst = me%dls1%nst + 1
            me%dls1%hu = me%dls1%h
            me%dls1%nqu = me%dls1%nq
            me%dlsa%mused = me%dls1%meth
            do j = 1, me%dls1%l
                do i = 1, me%dls1%n
                    Yh(i,j) = Yh(i,j) + me%dls1%el(j)*Acor(i)
                enddo
            enddo
            me%dlsa%icount = me%dlsa%icount - 1
            if ( me%dlsa%icount<0 ) then
                if ( switch_method() ) then
                    rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
                    call rescale()
                    me%dls1%rmax = 10.0_wp   ! (IREDO = 0)
                    call finish()
                    return
                endif
            endif
            me%dls1%ialth = me%dls1%ialth - 1
            if ( me%dls1%ialth/=0 ) then
                if ( me%dls1%ialth<=1 ) then
                    if ( me%dls1%l/=me%dls1%lmax ) then
                        do i = 1, me%dls1%n
                            Yh(i,me%dls1%lmax) = Acor(i)
                        enddo
                    endif
                endif
                call finish()
                return
            endif
            ! RHUP is computed for an order increase, if allowed
            rhup = 0.0_wp
            if ( me%dls1%l/=me%dls1%lmax ) then
                do i = 1, me%dls1%n
                    Savf(i) = Acor(i) - Yh(i,me%dls1%lmax)
                enddo
                dup = dmnorm(me%dls1%n,Savf,Ewt)/me%dls1%tesco(3,me%dls1%nq)
                exup = 1.0_wp/(me%dls1%l+1)
                rhup = 1.0_wp/(1.4_wp*dup**exup+0.0000014_wp)
            endif
        endif

        !-----------------------------------------------------------------------
        !  Regardless of the success or failure of the step, factors
        !  RHDN, RHSM, and RHUP are computed, by which H could be multiplied
        !  at order NQ - 1, order NQ, or order NQ + 1, respectively.
        !  In the case of failure, RHUP = 0.0 to avoid an order increase.
        !  The largest of these is determined and the new order chosen
        !  accordingly.  If the order is to be increased, we compute one
        !  additional scaled derivative.
        !-----------------------------------------------------------------------
        if ( .not.new_order_and_step() ) then
            call finish()
            return
        endif
        if ( iredo==0 ) then   ! (after a successful step)
            me%dls1%rmax = 10.0_wp
            call finish()
            return
        endif
    enddo ATTEMPT

    ! failure exit (KFLAG < 0)
    me%dls1%hold = me%dls1%h
    me%dls1%jstart = 1

contains

    subroutine set_coefficients()
        !! set the EL vector and related constants for the order NQ
        !! (whenever NQ is changed, or at the start of the problem)
        integer :: i
        do i = 1, me%dls1%l
            me%dls1%el(i) = me%dls1%elco(i,me%dls1%nq)
        enddo
        me%dls1%nqnyh = me%dls1%nq*Nyh
        me%dls1%rc = me%dls1%rc*me%dls1%el(1)/me%dls1%el0
        me%dls1%el0 = me%dls1%el(1)
        me%dls1%conit = 0.5_wp/(me%dls1%nq+2)
    end subroutine set_coefficients

    subroutine new_h_from_caller()
        !! the caller has changed H: rescale YH to it
        if ( me%dls1%h/=me%dls1%hold ) then
            rh = me%dls1%h/me%dls1%hold
            me%dls1%h = me%dls1%hold
            iredo = 3
            call rescale()
        endif
    end subroutine new_h_from_caller

    subroutine rescale()
        !! If H is being changed, the H ratio RH is checked against RMAX, HMIN,
        !! and HMXI, and the YH array is rescaled.  IALTH is set to L = NQ + 1
        !! to prevent a change of H for that many steps, unless forced by a
        !! convergence or error test failure.
        !! In addition, for the Adams method (METH = 1), RH is limited so that
        !! H*PDLAST stays within the stability region; then IRFLAG = 1.
        integer :: i, j
        rh = min(rh,me%dls1%rmax)
        rh = rh/max(1.0_wp,abs(me%dls1%h)*me%dls1%hmxi*rh)
        if ( me%dls1%meth/=2 ) then
            me%dlsa%irflag = 0
            pdh = max(abs(me%dls1%h)*me%dlsa%pdlast,0.000001_wp)
            if ( rh*pdh*1.00001_wp>=sm1(me%dls1%nq) ) then
                rh = sm1(me%dls1%nq)/pdh
                me%dlsa%irflag = 1
            endif
        endif
        r = 1.0_wp
        do j = 2, me%dls1%l
            r = r*rh
            do i = 1, me%dls1%n
                Yh(i,j) = Yh(i,j)*r
            enddo
        enddo
        me%dls1%h = me%dls1%h*rh
        me%dls1%rc = me%dls1%rc*rh
        me%dls1%ialth = me%dls1%l
    end subroutine rescale

    subroutine predict(sgn)
        !! multiply YH by the Pascal triangle matrix (sgn = +1: predict),
        !! or by its inverse (sgn = -1: undo the prediction)
        integer, intent(in) :: sgn
        integer :: i, i1, jb
        i1 = me%dls1%nqnyh + 1
        do jb = 1, me%dls1%nq
            i1 = i1 - Nyh
            if ( sgn>0 ) then
                do i = i1, me%dls1%nqnyh
                    Yh1(i) = Yh1(i) + Yh1(i+Nyh)
                enddo
            else
                do i = i1, me%dls1%nqnyh
                    Yh1(i) = Yh1(i) - Yh1(i+Nyh)
                enddo
            endif
        enddo
    end subroutine predict

    logical function switch_method() result(switch)
        !! Consider switching methods (every 20 steps).  If a switch is made,
        !! set the new method, order and RH (YH still to be rescaled).
        !!
        !! Nonstiff (Adams) to stiff (BDF): RH1 is the ratio of new to old H
        !! for the current (Adams) method at order NQ (limited by stability,
        !! with PDLAST), and RH2 for BDF at order min(NQ, MXORDS).  Switch if
        !! RH2 .ge. RATIO*RH1, or if the step size was limited by stability
        !! (IRFLAG = 1) and the error is near roundoff.
        !! Stiff (BDF) to nonstiff (Adams): the same, with the roles exchanged
        !! (switch if RH1*RATIO .ge. 5*RH2), only if the error is above roundoff.
        real(wp) :: alpha, dm1, dm2, exm1, exm2, exsm, rh1, rh1it, rh2
        integer :: lm1, lm1p1, lm2, lm2p1, nqm1, nqm2
        switch = .false.
        if ( me%dls1%meth==2 ) then
            ! the current method is BDF: consider switching to Adams
            exsm = 1.0_wp/me%dls1%l
            if ( me%dlsa%mxordn>=me%dls1%nq ) then
                dm1 = dsm*(me%dlsa%cm2(me%dls1%nq)/me%dlsa%cm1(me%dls1%nq))
                rh1 = 1.0_wp/(1.2_wp*dm1**exsm+0.0000012_wp)
                nqm1 = me%dls1%nq
                exm1 = exsm
            else
                nqm1 = me%dlsa%mxordn
                lm1 = me%dlsa%mxordn + 1
                exm1 = 1.0_wp/lm1
                lm1p1 = lm1 + 1
                dm1 = dmnorm(me%dls1%n,Yh(1,lm1p1),Ewt)/me%dlsa%cm1(me%dlsa%mxordn)
                rh1 = 1.0_wp/(1.2_wp*dm1**exm1+0.0000012_wp)
            endif
            rh1it = 2.0_wp*rh1
            pdh = me%dlsa%pdnorm*abs(me%dls1%h)
            if ( pdh*rh1>0.00001_wp ) rh1it = sm1(nqm1)/pdh
            rh1 = min(rh1,rh1it)
            rh2 = 1.0_wp/(1.2_wp*dsm**exsm+0.0000012_wp)
            if ( rh1*me%dlsa%ratio>=5.0_wp*rh2 ) then
                alpha = max(0.001_wp,rh1)
                dm1 = (alpha**exm1)*dm1
                if ( dm1>1000.0_wp*me%dls1%uround*pnorm ) then
                    rh = rh1
                    me%dlsa%icount = 20
                    me%dls1%meth = 1
                    me%dls1%miter = 0
                    me%dlsa%pdlast = 0.0_wp
                    me%dls1%nq = nqm1
                    me%dls1%l = me%dls1%nq + 1
                    switch = .true.
                endif
            endif
        elseif ( me%dls1%nq<=5 ) then
            ! the current method is Adams: consider switching to BDF
            if ( dsm>100.0_wp*pnorm*me%dls1%uround .and. me%dlsa%pdest/=0.0_wp ) then
                exsm = 1.0_wp/me%dls1%l
                rh1 = 1.0_wp/(1.2_wp*dsm**exsm+0.0000012_wp)
                rh1it = 2.0_wp*rh1
                pdh = me%dlsa%pdlast*abs(me%dls1%h)
                if ( pdh*rh1>0.00001_wp ) rh1it = sm1(me%dls1%nq)/pdh
                rh1 = min(rh1,rh1it)
                if ( me%dls1%nq<=me%dlsa%mxords ) then
                    dm2 = dsm*(me%dlsa%cm1(me%dls1%nq)/me%dlsa%cm2(me%dls1%nq))
                    rh2 = 1.0_wp/(1.2_wp*dm2**exsm+0.0000012_wp)
                    nqm2 = me%dls1%nq
                else
                    nqm2 = me%dlsa%mxords
                    lm2 = me%dlsa%mxords + 1
                    exm2 = 1.0_wp/lm2
                    lm2p1 = lm2 + 1
                    dm2 = dmnorm(me%dls1%n,Yh(1,lm2p1),Ewt)/me%dlsa%cm2(me%dlsa%mxords)
                    rh2 = 1.0_wp/(1.2_wp*dm2**exm2+0.0000012_wp)
                endif
                if ( rh2<me%dlsa%ratio*rh1 ) return
            else
                if ( me%dlsa%irflag==0 ) return
                rh2 = 2.0_wp
                nqm2 = min(me%dls1%nq,me%dlsa%mxords)
            endif
            rh = rh2
            me%dlsa%icount = 20
            me%dls1%meth = 2
            me%dls1%miter = me%dlsa%jtyp
            me%dlsa%pdlast = 0.0_wp
            me%dls1%nq = nqm2
            me%dls1%l = me%dls1%nq + 1
            switch = .true.
        endif
    end function switch_method

    logical function new_order_and_step() result(retry)
        !! Choose the new order and step size from RHSM, RHUP, RHDN (for the
        !! Adams method, limited by stability).  Returns .false. if H is not
        !! to be changed (the step is finished), and .true. if YH was rescaled
        !! to a new H (and maybe order); then the step is retried after a
        !! failure (IREDO /= 0).
        real(wp) :: exsm, rhsm
        integer :: i
        logical :: stability_limited
        exsm = 1.0_wp/me%dls1%l
        rhsm = 1.0_wp/(1.2_wp*dsm**exsm+0.0000012_wp)
        rhdn = 0.0_wp
        if ( me%dls1%nq/=1 ) then
            ddn = dmnorm(me%dls1%n,Yh(1,me%dls1%l),Ewt)/me%dls1%tesco(1,me%dls1%nq)
            exdn = 1.0_wp/me%dls1%nq
            rhdn = 1.0_wp/(1.3_wp*ddn**exdn+0.0000013_wp)
        endif
        ! if METH = 1, limit RH according to the stability region also
        if ( me%dls1%meth/=2 ) then
            pdh = max(abs(me%dls1%h)*me%dlsa%pdlast,0.000001_wp)
            if ( me%dls1%l<me%dls1%lmax ) rhup = min(rhup,sm1(me%dls1%l)/pdh)
            rhsm = min(rhsm,sm1(me%dls1%nq)/pdh)
            if ( me%dls1%nq>1 ) rhdn = min(rhdn,sm1(me%dls1%nq-1)/pdh)
            me%dlsa%pdest = 0.0_wp
        endif
        if ( rhsm>=rhup .and. rhsm>=rhdn ) then
            ! the same order
            newq = me%dls1%nq
            rh = rhsm
        elseif ( .not.(rhsm>=rhup) .and. rhup>rhdn ) then
            ! one order higher: only if H can be increased by at least 1.1
            newq = me%dls1%l
            rh = rhup
            if ( rh<1.1_wp ) then
                me%dls1%ialth = 3
                retry = .false.
                return
            endif
            r = me%dls1%el(me%dls1%l)/me%dls1%l
            do i = 1, me%dls1%n
                Yh(i,newq+1) = Acor(i)*r
            enddo
            call new_order()
            retry = .true.
            return
        else
            ! one order lower
            newq = me%dls1%nq - 1
            rh = rhdn
            if ( me%dls1%kflag<0 .and. rh>1.0_wp ) rh = 1.0_wp
        endif
        ! (same order, or one lower:) after a success, change H only if by a
        ! factor of at least 1.1, unless H is limited by stability (METH = 1);
        ! after two failures, by at most 0.2
        stability_limited = .false.
        if ( me%dls1%meth/=2 ) then
            if ( rh*pdh*1.00001_wp>=sm1(newq) ) stability_limited = .true.
        endif
        if ( .not.stability_limited ) then
            if ( me%dls1%kflag==0 .and. rh<1.1_wp ) then
                me%dls1%ialth = 3
                retry = .false.
                return
            endif
        endif
        if ( me%dls1%kflag<=-2 ) rh = min(rh,0.2_wp)
        if ( newq==me%dls1%nq ) then
            rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
            call rescale()
        else
            call new_order()
        endif
        retry = .true.
    end function new_order_and_step

    subroutine new_order()
        !! change to the order NEWQ, and rescale YH for the new H
        me%dls1%nq = newq
        me%dls1%l = me%dls1%nq + 1
        call set_coefficients()
        rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
        call rescale()
    end subroutine new_order

    subroutine finish()
        !! successful return: ACOR is scaled by 1/TESCO(2,NQU) for the
        !! error estimate
        integer :: i
        r = 1.0_wp/me%dls1%tesco(2,me%dls1%nqu)
        do i = 1, me%dls1%n
            Acor(i) = Acor(i)*r
        enddo
        me%dls1%hold = me%dls1%h
        me%dls1%jstart = 1
    end subroutine finish

end subroutine dstoda

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!!   dstode(3f) - [M_odepack] Performs one step of an ODEPACK integration.
!!### SYNOPSIS
!!
!!    subroutine dstode(Neq,Y,Yh,Nyh,Yh1,Ewt,Savf,Acor,Wm,Iwm,f,jac,pjac,slvs)
!!
!!     integer,parameter :: dp=kind(0.0d0)
!!     integer                     :: Neq(*)
!!     real(kind=dp),intent(inout) :: Y(*)
!!     integer                     :: Nyh
!!     real(kind=dp),intent(inout) :: Yh(Nyh,*)
!!     real(kind=dp),intent(inout) :: Yh1(*)
!!     real(kind=dp)               :: Ewt(*)
!!     real(kind=dp),intent(inout) :: Savf(*)
!!     real(kind=dp),intent(inout) :: Acor(*)
!!     real(kind=dp)               :: Wm(*)
!!     integer                     :: Iwm(*)
!!     external f
!!     external jac
!!     external pjac
!!     external slvs

!!### DESCRIPTION
!!
!!  DSTODE performs one step of the integration of an initial value
!!  problem for a system of ordinary differential equations.
!!
!!  Note:  DSTODE is independent of the value of the iteration method
!!  indicator dls1%MITER, when this is .ne. 0, and hence is independent
!!  of the type of chord method used, or the Jacobian structure.
!!
!!  Communication with DSTODE is done with the following variables:
!!
!!  NEQ
!!
!!  : integer array containing problem size in NEQ(1), and
!!  passed as the NEQ argument in all calls to F and JAC.
!!
!!  Y
!!
!!  : an array of length .ge. dls1%N used as the Y argument in
!!  all calls to F and JAC.
!!
!!  YH
!!
!!  : an NYH by LMAX array containing the dependent variables
!!  and their approximate scaled derivatives, where
!!  LMAX = dls1%MAXORD + 1.  YH(i,j+1) contains the approximate
!!  j-th derivative of y(i), scaled by dls1%h**j/factorial(j)
!!  (j = 0,1,...,NQ).  on entry for the first step, the first
!!  two columns of YH must be set from the initial values.
!!
!!  NYH
!!
!!  : a constant integer .ge. dls1%N, the first dimension of YH.
!!
!!  YH1
!!
!!  : a one-dimensional array occupying the same space as YH.
!!
!!  EWT
!!
!!  : an array of length dls1%N containing multiplicative weights
!!  for local error measurements.  Local errors in Y(i) are
!!  compared to 1.0/EWT(i) in various error tests.
!!
!!  SAVF
!!
!!  : an array of working storage, of length dls1%N.
!!  Also used for input of YH(*,dls1%MAXORD+2) when dls1%JSTART = -1
!!  and dls1%MAXORD .lt. the current order NQ.
!!
!!  ACOR
!!
!!  : a work array of length dls1%N, used for the accumulated
!!  corrections.  On a successful return, ACOR(i) contains
!!  the estimated one-step local error in Y(i).
!!
!!  WM,IWM
!!
!!  : real and integer work arrays associated with matrix
!!  operations in chord iteration (dls1%MITER .ne. 0).
!!
!!  PJAC
!!
!!  : name of routine to evaluate and preprocess Jacobian matrix
!!  and P = I - dls1%h*el0*JAC, if a chord method is being used.
!!
!!  SLVS
!!
!!  : name of routine to solve linear system in chord iteration.
!!
!!### GLOBAL VARIABLES
!!
!!  dls1%CCMAX
!!
!!  : maximum relative change in dls1%h*el0 before PJAC is called.
!!
!!  dls1%H
!!
!!  : the step size to be attempted on the next step.
!!  dls1%H is altered by the error control algorithm during the
!!  problem.  dls1%H can be either positive or negative, but its
!!  sign must remain constant throughout the problem.
!!
!!  dls1%HMIN
!!
!!  : the minimum absolute value of the step size dls1%h to be used.
!!
!!  dls1%HMXI
!!
!!  : inverse of the maximum absolute value of dls1%h to be used.
!!  dls1%HMXI = 0.0 is allowed and corresponds to an infinite hmax.
!!  dls1%HMIN and dls1%HMXI may be changed at any time, but will not
!!  take effect until the next change of dls1%h is considered.
!!
!!  dls1%TN
!!
!!  : the independent variable. dls1%TN is updated on each step taken.
!!
!!  dls1%JSTART
!!
!!  : an integer used for input only, with the following
!!  values and meanings:
!!            0  perform the first step.
!!        .gt.0  take a new step continuing from the last.
!!           -1  take the next step with a new value of dls1%H, dls1%MAXORD,
!!               dls1%N, dls1%METH, dls1%MITER, and/or matrix parameters.
!!           -2  take the next step with a new value of dls1%H,
!!               but with other inputs unchanged.
!!  On return, dls1%JSTART is set to 1 to facilitate continuation.
!!
!!  dls1%KFLAG
!!
!!  : a completion code with the following meanings:
!!            0  the step was succesful.
!!           -1  the requested error could not be achieved.
!!           -2  corrector convergence could not be achieved.
!!           -3  fatal error in PJAC or SLVS.
!!  A return with dls1%KFLAG = -1 or -2 means either
!!  abs(dls1%H) = dls1%HMIN or 10 consecutive failures occurred.
!!  On a return with dls1%KFLAG negative, the values of dls1%TN and
!!  the YH array are as of the beginning of the last
!!  step, and dls1%H is the last step size attempted.
!!
!!  dls1%MAXORD
!!
!!  : the maximum order of integration method to be allowed.
!!
!!  dls1%MAXCOR
!!
!!  : the maximum number of corrector iterations allowed.
!!
!!  dls1%MSBP
!!
!!  : maximum number of steps between PJAC calls (dls1%MITER .gt. 0).
!!
!!  dls1%MXNCF
!!
!!  : maximum number of convergence failures allowed.
!!
!!  dls1%METH/dls1%MITER
!!
!!  : the method flags.  See description in driver.
!!
!!  dls1%N
!!
!!  : the number of first-order differential equations.
!!
!!  The values of dls1%CCMAX, dls1%H, dls1%HMIN, dls1%HMXI, dls1%TN, dls1%JSTART, dls1%KFLAG, dls1%MAXORD,
!!  dls1%MAXCOR, dls1%MSBP, dls1%MXNCF, dls1%METH, dls1%MITER, and dls1%N are communicated via a global compound variable (DLS1)
!!
!-----------------------------------------------------------------------
! ### BEGIN PROLOGUE  DSTODE
! ### SUBSIDIARY
! ### PURPOSE  Performs one step of an ODEPACK integration.
! ### TYPE      DOUBLE PRECISION (SSTODE-S, DSTODE-D)
! ### AUTHOR  Hindmarsh, Alan C., (LLNL)
! ### SEE ALSO  DLSODE
! ### ROUTINES CALLED  DCFODE, DVNORM
! ### COMMON BLOCKS    DLS001
! ### REVISION HISTORY  (YYMMDD)
!     19791129  DATE WRITTEN
!     19890501  Modified prologue to SLATEC/LDOC format.  (FNF)
!     19890503  Minor cosmetic changes.  (FNF)
!     19930809  Renamed to allow single/double precision versions. (ACH)
!     20010418  Reduced size of Common block /DLS001/. (ACH)
!     20031105  Restored 'own' variables to Common block /DLS001/, to
!               enable interrupt/restart feature. (ACH)
! ### END PROLOGUE  DSTODE
! **End
!-----------------------------------------------------------------------
recursive subroutine dstode(me,Neq,Y,Yh,Nyh,Yh1,Ewt,Savf,Acor,Wm,Iwm,f,jac,pjac,slvs)
    implicit none
    class(odepack_class), intent(inout) :: me   !! the solver state

    integer                     :: Neq(*)
    real(wp),intent(inout) :: Y(*)
    integer                     :: Nyh
    real(wp),intent(inout) :: Yh(Nyh,*)
    real(wp),intent(inout) :: Yh1(*)
    real(wp)               :: Ewt(*)
    real(wp),intent(inout) :: Savf(*)
    real(wp),intent(inout) :: Acor(*)
    real(wp)               :: Wm(*)
    integer                     :: Iwm(*)
    procedure(ode_f) :: f
    external :: jac
    procedure(pjac_explicit) :: pjac
    procedure(slvs_any) :: slvs

    real(wp) :: dcon, ddn, del, delp, dsm, dup, exdn, exup, r, rh, rhdn, rhup, told
    integer  :: i, iredo, j, m, ncf, newq
    logical  :: converged  !! the corrector converged
    logical  :: failed     !! the corrector failed (or PJAC or SLVS did)

    me%dls1%kflag = 0
    told = me%dls1%tn
    ncf = 0
    me%dls1%ierpj = 0
    me%dls1%iersl = 0
    me%dls1%jcur = 0
    me%dls1%icf = 0
    delp = 0.0_wp

    if ( me%dls1%jstart>0 ) then
        ! a new step, continuing from the last one
    elseif ( me%dls1%jstart==-1 ) then
        !-----------------------------------------------------------------------
        !  Preliminaries needed when JSTART = -1.
        !  IPUP is set to MITER to force a matrix update.
        !  If an order increase is about to be considered (IALTH = 1),
        !  IALTH is reset to 2 to postpone consideration one more step.
        !  If the caller has changed METH, DCFODE is called to reset
        !  the coefficients of the method.
        !  If the caller has changed MAXORD to a value less than the current
        !  order NQ, NQ is reduced to MAXORD, and a new H chosen accordingly.
        !  If H is to be changed, YH must be rescaled.
        !  If H or METH is being changed, IALTH is reset to L = NQ + 1
        !  to prevent further changes in H for that many steps.
        !-----------------------------------------------------------------------
        me%dls1%ipup = me%dls1%miter
        me%dls1%lmax = me%dls1%maxord + 1
        if ( me%dls1%ialth==1 ) me%dls1%ialth = 2
        if ( me%dls1%meth/=me%dls1%meo ) then
            call dcfode(me%dls1%meth,me%dls1%elco,me%dls1%tesco)
            me%dls1%meo = me%dls1%meth
            if ( me%dls1%nq<=me%dls1%maxord ) then
                me%dls1%ialth = me%dls1%l
                call set_coefficients()
            endif
        endif
        if ( me%dls1%nq<=me%dls1%maxord ) then
            call new_h_from_caller()
        else
            ! reduce the order to MAXORD
            me%dls1%nq = me%dls1%maxord
            me%dls1%l = me%dls1%lmax
            call set_coefficients()
            ddn = dvnorm(me%dls1%n,Savf,Ewt)/me%dls1%tesco(1,me%dls1%l)
            exdn = 1.0_wp/me%dls1%l
            rhdn = 1.0_wp/(1.3_wp*ddn**exdn+0.0000013_wp)
            rh = min(rhdn,1.0_wp)
            iredo = 3
            if ( me%dls1%h==me%dls1%hold ) then
                rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
            else
                rh = min(rh,abs(me%dls1%h/me%dls1%hold))
                me%dls1%h = me%dls1%hold
            endif
            call rescale()
        endif
    elseif ( me%dls1%jstart==-2 ) then
        call new_h_from_caller()
    else
        ! the first step (JSTART = 0)
        !-----------------------------------------------------------------------
        !  On the first call, the order is set to 1, and other variables are
        !  initialized.  RMAX is the maximum ratio by which H can be increased
        !  in a single step.  It is initially 1.E4 to compensate for the small
        !  initial H, but then is normally equal to 10.  If a failure
        !  occurs (in corrector convergence or error test), RMAX is set to 2
        !  for the next increase.
        !-----------------------------------------------------------------------
        me%dls1%lmax = me%dls1%maxord + 1
        me%dls1%nq = 1
        me%dls1%l = 2
        me%dls1%ialth = 2
        me%dls1%rmax = 10000.0_wp
        me%dls1%rc = 0.0_wp
        me%dls1%el0 = 1.0_wp
        me%dls1%crate = 0.7_wp
        me%dls1%hold = me%dls1%h
        me%dls1%meo = me%dls1%meth
        me%dls1%nslp = 0
        me%dls1%ipup = me%dls1%miter
        call dcfode(me%dls1%meth,me%dls1%elco,me%dls1%tesco)
        call set_coefficients()
    endif

    ATTEMPT: do   ! attempt a step with the current H and order
        !-----------------------------------------------------------------------
        !  This section computes the predicted values by effectively
        !  multiplying the YH array by the Pascal Triangle matrix.
        !  RC is the ratio of new to old values of the coefficient  H*EL(1).
        !  When RC differs from 1 by more than CCMAX, IPUP is set to MITER
        !  to force PJAC to be called, if a Jacobian is involved.
        !  In any case, PJAC is called at least every MSBP steps.
        !-----------------------------------------------------------------------
        if ( abs(me%dls1%rc-1.0_wp)>me%dls1%ccmax ) me%dls1%ipup = me%dls1%miter
        if ( me%dls1%nst>=me%dls1%nslp+me%dls1%msbp ) me%dls1%ipup = me%dls1%miter
        me%dls1%tn = me%dls1%tn + me%dls1%h
        call predict(+1)

        CORRECTOR: do
            !-----------------------------------------------------------------------
            !  Up to MAXCOR corrector iterations are taken.  A convergence test is
            !  made on the R.M.S. norm of each correction, weighted by the error
            !  weight vector EWT.  The sum of the corrections is accumulated in the
            !  vector ACOR(i).  The YH array is not altered in the corrector loop.
            !-----------------------------------------------------------------------
            m = 0
            do i = 1, me%dls1%n
                Y(i) = Yh(i,1)
            enddo
            call me%call_ode_f(f, Neq,me%dls1%tn,Y,Savf)
            me%dls1%nfe = me%dls1%nfe + 1
            converged = .false.
            failed = .false.
            !-----------------------------------------------------------------------
            !  If indicated, the matrix P = I - h*el(1)*J is reevaluated and
            !  preprocessed before starting the corrector iteration.  IPUP is set
            !  to 0 as an indicator that this has been done.
            !-----------------------------------------------------------------------
            if ( me%dls1%ipup>0 ) then
                call pjac(me,Neq,Y,Yh,Nyh,Ewt,Acor,Savf,Wm,Iwm,f,jac)
                me%dls1%ipup = 0
                me%dls1%rc = 1.0_wp
                me%dls1%nslp = me%dls1%nst
                me%dls1%crate = 0.7_wp
                failed = me%dls1%ierpj/=0
            endif
            if ( .not.failed ) then
                do i = 1, me%dls1%n
                    Acor(i) = 0.0_wp
                enddo
                ITERATION: do
                    if ( me%dls1%miter/=0 ) then
                        !-----------------------------------------------------------------------
                        !  In the case of the chord method, compute the corrector error,
                        !  and solve the linear system with that as right-hand side and
                        !  P as coefficient matrix.
                        !-----------------------------------------------------------------------
                        do i = 1, me%dls1%n
                            Y(i) = me%dls1%h*Savf(i) - (Yh(i,2)+Acor(i))
                        enddo
                        call slvs(me,Wm,Iwm,Y,Savf)
                        if ( me%dls1%iersl<0 ) then
                            failed = .true.
                            exit ITERATION
                        endif
                        if ( me%dls1%iersl>0 ) exit ITERATION
                        del = dvnorm(me%dls1%n,Y,Ewt)
                        do i = 1, me%dls1%n
                            Acor(i) = Acor(i) + Y(i)
                            Y(i) = Yh(i,1) + me%dls1%el(1)*Acor(i)
                        enddo
                    else
                        !-----------------------------------------------------------------------
                        !  In the case of functional iteration, update Y directly from
                        !  the result of the last function evaluation.
                        !-----------------------------------------------------------------------
                        do i = 1, me%dls1%n
                            Savf(i) = me%dls1%h*Savf(i) - Yh(i,2)
                            Y(i) = Savf(i) - Acor(i)
                        enddo
                        del = dvnorm(me%dls1%n,Y,Ewt)
                        do i = 1, me%dls1%n
                            Y(i) = Yh(i,1) + me%dls1%el(1)*Savf(i)
                            Acor(i) = Savf(i)
                        enddo
                    endif
                    !-----------------------------------------------------------------------
                    !  Test for convergence.  If M.gt.0, an estimate of the convergence
                    !  rate constant is stored in CRATE, and this is used in the test.
                    !-----------------------------------------------------------------------
                    if ( m/=0 ) me%dls1%crate = max(0.2_wp*me%dls1%crate,del/delp)
                    dcon = del*min(1.0_wp,1.5_wp*me%dls1%crate)/(me%dls1%tesco(2,me%dls1%nq)*me%dls1%conit)
                    if ( dcon<=1.0_wp ) then
                        converged = .true.
                        exit ITERATION
                    endif
                    m = m + 1
                    if ( m==me%dls1%maxcor ) exit ITERATION
                    if ( .not.(m<2 .or. del<=2.0_wp*delp) ) exit ITERATION
                    delp = del
                    call me%call_ode_f(f, Neq,me%dls1%tn,Y,Savf)
                    me%dls1%nfe = me%dls1%nfe + 1
                enddo ITERATION
                if ( converged ) exit CORRECTOR
                ! the corrector did not converge: with an old Jacobian, try again
                ! with a new one
                if ( .not.failed .and. me%dls1%miter/=0 .and. me%dls1%jcur/=1 ) then
                    me%dls1%icf = 1
                    me%dls1%ipup = me%dls1%miter
                    cycle CORRECTOR
                endif
            endif
            !-----------------------------------------------------------------------
            !  The corrector iteration failed to converge.
            !  If MITER .ne. 0 and the Jacobian is out of date, PJAC is called for
            !  the next try.  Otherwise the YH array is retracted to its values
            !  before prediction, and H is reduced, if possible.  If H cannot be
            !  reduced or MXNCF failures have occurred, exit with KFLAG = -2.
            !-----------------------------------------------------------------------
            me%dls1%icf = 2
            ncf = ncf + 1
            me%dls1%rmax = 2.0_wp
            me%dls1%tn = told
            call predict(-1)
            if ( me%dls1%ierpj<0 .or. me%dls1%iersl<0 ) then
                me%dls1%kflag = -3
                exit ATTEMPT
            elseif ( abs(me%dls1%h)<=me%dls1%hmin*1.00001_wp ) then
                me%dls1%kflag = -2
                exit ATTEMPT
            elseif ( ncf==me%dls1%mxncf ) then
                me%dls1%kflag = -2
                exit ATTEMPT
            endif
            rh = 0.25_wp
            me%dls1%ipup = me%dls1%miter
            iredo = 1
            rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
            call rescale()
            cycle ATTEMPT
        enddo CORRECTOR

        !-----------------------------------------------------------------------
        !  The corrector has converged.  JCUR is set to 0
        !  to signal that the Jacobian involved may need updating later.
        !  The local error test is made.
        !-----------------------------------------------------------------------
        me%dls1%jcur = 0
        if ( m==0 ) dsm = del/me%dls1%tesco(2,me%dls1%nq)
        if ( m>0 ) dsm = dvnorm(me%dls1%n,Acor,Ewt)/me%dls1%tesco(2,me%dls1%nq)
        if ( dsm>1.0_wp ) then
            !-----------------------------------------------------------------------
            !  The error test failed.  KFLAG keeps track of multiple failures.
            !  Restore TN and the YH array to their previous values, and prepare
            !  to try the step again.  Compute the optimum step size for this or
            !  one lower order.  After 2 or more failures, H is forced to decrease
            !  by a factor of 0.2 or less.
            !-----------------------------------------------------------------------
            me%dls1%kflag = me%dls1%kflag - 1
            me%dls1%tn = told
            call predict(-1)
            me%dls1%rmax = 2.0_wp
            if ( abs(me%dls1%h)<=me%dls1%hmin*1.00001_wp ) then
                me%dls1%kflag = -1
                exit ATTEMPT
            elseif ( me%dls1%kflag<=-3 ) then
                !-----------------------------------------------------------------------
                !  Control reaches this section if 3 or more failures have occured.
                !  If 10 failures have occurred, exit with KFLAG = -1.
                !  It is assumed that the derivatives that have accumulated in the
                !  YH array have errors of the wrong order.  Hence the first
                !  derivative is recomputed, and the order is set to 1.  Then
                !  H is reduced by a factor of 10, and the step is retried,
                !  until it succeeds or H reaches HMIN.
                !-----------------------------------------------------------------------
                if ( me%dls1%kflag==-10 ) then
                    me%dls1%kflag = -1
                    exit ATTEMPT
                endif
                rh = 0.1_wp
                rh = max(me%dls1%hmin/abs(me%dls1%h),rh)
                me%dls1%h = me%dls1%h*rh
                do i = 1, me%dls1%n
                    Y(i) = Yh(i,1)
                enddo
                call me%call_ode_f(f, Neq,me%dls1%tn,Y,Savf)
                me%dls1%nfe = me%dls1%nfe + 1
                do i = 1, me%dls1%n
                    Yh(i,2) = me%dls1%h*Savf(i)
                enddo
                me%dls1%ipup = me%dls1%miter
                me%dls1%ialth = 5
                if ( me%dls1%nq/=1 ) then
                    me%dls1%nq = 1
                    me%dls1%l = 2
                    call set_coefficients()
                endif
                cycle ATTEMPT
            endif
            iredo = 2
            rhup = 0.0_wp
        else
            !-----------------------------------------------------------------------
            !  After a successful step, update the YH array.
            !  Consider changing H if IALTH = 1.  Otherwise decrease IALTH by 1.
            !  If IALTH is then 1 and NQ .lt. MAXORD, then ACOR is saved for
            !  use in a possible order increase on the next step.
            !  If a change in H is considered, an increase or decrease in order
            !  by one is considered also.  A change in H is made only if it is by a
            !  factor of at least 1.1.  If not, IALTH is set to 3 to prevent
            !  testing for that many steps.
            !-----------------------------------------------------------------------
            me%dls1%kflag = 0
            iredo = 0
            me%dls1%nst = me%dls1%nst + 1
            me%dls1%hu = me%dls1%h
            me%dls1%nqu = me%dls1%nq
            do j = 1, me%dls1%l
                do i = 1, me%dls1%n
                    Yh(i,j) = Yh(i,j) + me%dls1%el(j)*Acor(i)
                enddo
            enddo
            me%dls1%ialth = me%dls1%ialth - 1
            if ( me%dls1%ialth/=0 ) then
                if ( me%dls1%ialth<=1 ) then
                    if ( me%dls1%l/=me%dls1%lmax ) then
                        do i = 1, me%dls1%n
                            Yh(i,me%dls1%lmax) = Acor(i)
                        enddo
                    endif
                endif
                call finish()
                return
            endif
            ! RHUP is computed for an order increase, if allowed
            rhup = 0.0_wp
            if ( me%dls1%l/=me%dls1%lmax ) then
                do i = 1, me%dls1%n
                    Savf(i) = Acor(i) - Yh(i,me%dls1%lmax)
                enddo
                dup = dvnorm(me%dls1%n,Savf,Ewt)/me%dls1%tesco(3,me%dls1%nq)
                exup = 1.0_wp/(me%dls1%l+1)
                rhup = 1.0_wp/(1.4_wp*dup**exup+0.0000014_wp)
            endif
        endif

        !-----------------------------------------------------------------------
        !  Regardless of the success or failure of the step, factors
        !  RHDN, RHSM, and RHUP are computed, by which H could be multiplied
        !  at order NQ - 1, order NQ, or order NQ + 1, respectively.
        !  The largest of these is determined and the new order chosen
        !  accordingly.  If the order is to be increased, we compute one
        !  additional scaled derivative.
        !-----------------------------------------------------------------------
        if ( .not.new_order_and_step() ) then
            call finish()
            return
        endif
        if ( iredo==0 ) then   ! (after a successful step)
            me%dls1%rmax = 10.0_wp
            call finish()
            return
        endif
    enddo ATTEMPT

    ! failure exit (KFLAG < 0)
    me%dls1%hold = me%dls1%h
    me%dls1%jstart = 1

contains

    subroutine set_coefficients()
        !! set the EL vector and related constants for the order NQ
        !! (whenever NQ is changed, or at the start of the problem)
        integer :: i
        do i = 1, me%dls1%l
            me%dls1%el(i) = me%dls1%elco(i,me%dls1%nq)
        enddo
        me%dls1%nqnyh = me%dls1%nq*Nyh
        me%dls1%rc = me%dls1%rc*me%dls1%el(1)/me%dls1%el0
        me%dls1%el0 = me%dls1%el(1)
        me%dls1%conit = 0.5_wp/(me%dls1%nq+2)
    end subroutine set_coefficients

    subroutine new_h_from_caller()
        !! the caller has changed H: rescale YH to it
        if ( me%dls1%h/=me%dls1%hold ) then
            rh = me%dls1%h/me%dls1%hold
            me%dls1%h = me%dls1%hold
            iredo = 3
            call rescale()
        endif
    end subroutine new_h_from_caller

    subroutine rescale()
        !! If H is being changed, the H ratio RH is checked against
        !! RMAX, HMIN, and HMXI, and the YH array rescaled.  IALTH is set to
        !! L = NQ + 1 to prevent a change of H for that many steps, unless
        !! forced by a convergence or error test failure.
        integer :: i, j
        rh = min(rh,me%dls1%rmax)
        rh = rh/max(1.0_wp,abs(me%dls1%h)*me%dls1%hmxi*rh)
        r = 1.0_wp
        do j = 2, me%dls1%l
            r = r*rh
            do i = 1, me%dls1%n
                Yh(i,j) = Yh(i,j)*r
            enddo
        enddo
        me%dls1%h = me%dls1%h*rh
        me%dls1%rc = me%dls1%rc*rh
        me%dls1%ialth = me%dls1%l
    end subroutine rescale

    subroutine predict(sgn)
        !! multiply YH by the Pascal triangle matrix (sgn = +1: predict),
        !! or by its inverse (sgn = -1: undo the prediction)
        integer, intent(in) :: sgn
        integer :: i, i1, jb
        i1 = me%dls1%nqnyh + 1
        do jb = 1, me%dls1%nq
            i1 = i1 - Nyh
            if ( sgn>0 ) then
                do i = i1, me%dls1%nqnyh
                    Yh1(i) = Yh1(i) + Yh1(i+Nyh)
                enddo
            else
                do i = i1, me%dls1%nqnyh
                    Yh1(i) = Yh1(i) - Yh1(i+Nyh)
                enddo
            endif
        enddo
    end subroutine predict

    logical function new_order_and_step() result(retry)
        !! Choose the new order and step size from RHSM, RHUP, RHDN.
        !! Returns .false. if H is not to be changed (the step is finished),
        !! and .true. if YH was rescaled to a new H (and maybe order);
        !! then the step is retried after a failure (IREDO /= 0).
        real(wp) :: exsm, rhsm
        integer :: i
        exsm = 1.0_wp/me%dls1%l
        rhsm = 1.0_wp/(1.2_wp*dsm**exsm+0.0000012_wp)
        rhdn = 0.0_wp
        if ( me%dls1%nq/=1 ) then
            ddn = dvnorm(me%dls1%n,Yh(1,me%dls1%l),Ewt)/me%dls1%tesco(1,me%dls1%nq)
            exdn = 1.0_wp/me%dls1%nq
            rhdn = 1.0_wp/(1.3_wp*ddn**exdn+0.0000013_wp)
        endif
        if ( rhsm>=rhup .and. rhsm>=rhdn ) then
            ! the same order
            newq = me%dls1%nq
            rh = rhsm
        elseif ( .not.(rhsm>=rhup) .and. rhup>rhdn ) then
            ! one order higher: only if H can be increased by at least 1.1
            newq = me%dls1%l
            rh = rhup
            if ( rh<1.1_wp ) then
                me%dls1%ialth = 3
                retry = .false.
                return
            endif
            r = me%dls1%el(me%dls1%l)/me%dls1%l
            do i = 1, me%dls1%n
                Yh(i,newq+1) = Acor(i)*r
            enddo
            call new_order()
            retry = .true.
            return
        else
            ! one order lower
            newq = me%dls1%nq - 1
            rh = rhdn
            if ( me%dls1%kflag<0 .and. rh>1.0_wp ) rh = 1.0_wp
        endif
        ! (same order, or one lower:) change H only if by a factor of at least
        ! 1.1 after a success; after two failures, by at most 0.2
        if ( (me%dls1%kflag==0) .and. (rh<1.1_wp) ) then
            me%dls1%ialth = 3
            retry = .false.
            return
        endif
        if ( me%dls1%kflag<=-2 ) rh = min(rh,0.2_wp)
        if ( newq==me%dls1%nq ) then
            rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
            call rescale()
        else
            call new_order()
        endif
        retry = .true.
    end function new_order_and_step

    subroutine new_order()
        !! change to the order NEWQ, and rescale YH for the new H
        me%dls1%nq = newq
        me%dls1%l = me%dls1%nq + 1
        call set_coefficients()
        rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
        call rescale()
    end subroutine new_order

    subroutine finish()
        !! successful return: ACOR is scaled by 1/TESCO(2,NQU) for the
        !! error estimate
        integer :: i
        r = 1.0_wp/me%dls1%tesco(2,me%dls1%nqu)
        do i = 1, me%dls1%n
            Acor(i) = Acor(i)*r
        enddo
        me%dls1%hold = me%dls1%h
        me%dls1%jstart = 1
    end subroutine finish

end subroutine dstode

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! DSTODI performs one step of the integration of an initial value
!! problem for a system of Ordinary Differential Equations.
!!
!! Note: DSTODI is independent of the value of the iteration method
!! indicator MITER, and hence is independent
!! of the type of chord method used, or the Jacobian structure.
!!
!! Communication with DSTODI is done with the following variables:
!!
!! NEQ
!!
!! : integer array containing problem size in NEQ(1), and
!! passed as the NEQ argument in all calls to RES, ADDA,
!! and JAC.
!!
!! Y
!!
!! : an array of length .ge. N used as the Y argument in
!! all calls to RES, JAC, and ADDA.
!!
!! NEQ
!!
!! : integer array containing problem size in NEQ(1), and
!! passed as the NEQ argument in all calls tO RES, G, ADDA,
!! and JAC.
!!
!! YH
!!
!! : an NYH by LMAX array containing the dependent variables
!! and their approximate scaled derivatives, where
!!
!! LMAX
!!
!! : MAXORD + 1.  YH(i,j+1) contains the approximate
!! j-th derivative of y(i), scaled by H**j/factorial(j)
!! (j = 0,1,...,NQ).  On entry for the first step, the first
!! two columns of YH must be set from the initial values.
!!
!! NYH
!!
!! : a constant integer .ge. N, the first dimension of YH.
!!
!! YH1
!!
!! : a one-dimensional array occupying the same space as YH.
!!
!! EWT
!!
!! : an array of length N containing multiplicative weights
!! for local error measurements.  Local errors in y(i) are
!! compared to 1.0/EWT(i) in various error tests.
!!
!! SAVF
!!
!! : an array of working storage, of length N. also used for
!! input of YH(*,MAXORD+2) when JSTART = -1 and MAXORD is less
!! than the current order NQ.
!! Same as YDOTI in the driver.
!!
!! SAVR
!!
!! : an array of working storage, of length N.
!!
!! ACOR
!!
!! : a work array of length N used for the accumulated
!! corrections. On a succesful return, ACOR(i) contains
!! the estimated one-step local error in y(i).
!!
!! WM,IWM
!!
!! : real and integer work arrays associated with matrix
!! operations in chord iteration.
!!
!! PJAC
!!
!! : name of routine to evaluate and preprocess Jacobian matrix.
!!
!! SLVS
!!
!! : name of routine to solve linear system in chord iteration.
!!
!! CCMAX
!!
!! : maximum relative change in H*EL0 before PJAC is called.
!!
!! H
!!
!! : the step size to be attempted on the next step.
!! H is altered by the error control algorithm during the
!! problem.  H can be either positive or negative, but its
!! sign must remain constant throughout the problem.
!!
!! HMIN
!!
!! : the minimum absolute value of the step size H to be used.
!!
!! HMXI
!!
!! : inverse of the maximum absolute value of H to be used.
!! HMXI = 0.0 is allowed and corresponds to an infinite HMAX.
!! HMIN and HMXI may be changed at any time, but will not
!! take effect until the next change of H is considered.
!!
!! TN
!!
!! : the independent variable. TN is updated on each step taken.
!!
!! JSTART
!!
!! : an integer used for input only, with the following
!! values and meanings:
!!
!!               0  perform the first step.
!!           .gt.0  take a new step continuing from the last.
!!              -1  take the next step with a new value of H, MAXORD,
!!                  N, METH, MITER, and/or matrix parameters.
!!              -2  take the next step with a new value of H,
!!                  but with other inputs unchanged.
!!                  On return, JSTART is set to 1 to facilitate continuation.
!!
!! KFLAG
!!
!! : a completion code with the following meanings:
!!
!!               0  the step was succesful.
!!              -1  the requested error could not be achieved.
!!              -2  corrector convergence could not be achieved.
!!              -3  RES ordered immediate return.
!!              -4  error condition from RES could not be avoided.
!!              -5  fatal error in PJAC or SLVS.
!!
!! A return with KFLAG = -1, -2, or -4 means either
!!
!! ABS(H)
!!
!! : HMIN or 10 consecutive failures occurred.
!!
!! On a return with KFLAG negative, the values of TN and
!! the YH array are as of the beginning of the last
!! step, and H is the last step size attempted.
!!
!! MAXORD
!!
!! : the maximum order of integration method to be allowed.
!!
!! MAXCOR
!!
!! : the maximum number of corrector iterations allowed.
!!
!! MSBP
!!
!! : maximum number of steps between PJAC calls.
!!
!! MXNCF
!!
!! : maximum number of convergence failures allowed.
!! METH/MITER = the method flags.  See description in driver.
!!
!! N
!!
!! : the number of first-order differential equations.
!-----------------------------------------------------------------------
recursive subroutine dstodi(me,Neq,Y,Yh,Nyh,Yh1,Ewt,Savf,Savr,Acor,Wm,Iwm,res,adda,jac,pjac,slvs)
    implicit none
    class(odepack_class), intent(inout) :: me   !! the solver state

    integer, dimension(*) :: Neq
    real(wp), dimension(*) :: Y
    integer :: Nyh
    real(wp), intent(inout), dimension(Nyh,*) :: Yh
    real(wp), intent(inout), dimension(*) :: Yh1
    real(wp), dimension(*) :: Ewt
    real(wp), dimension(*) :: Savf
    real(wp), dimension(*) :: Savr
    real(wp), intent(inout), dimension(*) :: Acor
    real(wp), dimension(*) :: Wm
    integer, dimension(*) :: Iwm
    procedure(ode_res) :: res
    external :: adda
    external :: jac
    procedure(pjac_implicit) :: pjac
    procedure(slvs_any) :: slvs

    real(wp) :: dcon, ddn, del, delp, dsm, dup, el1h, eljh, exdn, exup, r, rh, rhdn, rhup, told
    integer  :: i, iredo, ires, j, m, ncf, newq
    integer  :: outcome   !! of a corrector attempt: one of the following
    integer, parameter :: converged = 0   !! the corrector converged
    integer, parameter :: fail_700 = 1    !! convergence failure (counted in NCF)
    integer, parameter :: fail_800 = 2    !! failure in RES, PJAC or SLVS (not counted)

    me%dls1%kflag = 0
    told = me%dls1%tn
    ncf = 0
    me%dls1%ierpj = 0
    me%dls1%iersl = 0
    me%dls1%jcur = 0
    me%dls1%icf = 0
    delp = 0.0_wp
    ires = 1   ! (tested after a failure also when RES was not called: see bug 2 in MODERNIZATION.md)

    if ( me%dls1%jstart>0 ) then
        ! a new step, continuing from the last one
    elseif ( me%dls1%jstart==-1 ) then
        !-----------------------------------------------------------------------
        !  Preliminaries needed when JSTART = -1.
        !  IPUP is set to MITER to force a matrix update.
        !  If an order increase is about to be considered (IALTH = 1),
        !  IALTH is reset to 2 to postpone consideration one more step.
        !  If the caller has changed METH, DCFODE is called to reset
        !  the coefficients of the method.
        !  If the caller has changed MAXORD to a value less than the current
        !  order NQ, NQ is reduced to MAXORD, and a new H chosen accordingly.
        !  If H is to be changed, YH must be rescaled.
        !  If H or METH is being changed, IALTH is reset to L = NQ + 1
        !  to prevent further changes in H for that many steps.
        !-----------------------------------------------------------------------
        me%dls1%ipup = me%dls1%miter
        me%dls1%lmax = me%dls1%maxord + 1
        if ( me%dls1%ialth==1 ) me%dls1%ialth = 2
        if ( me%dls1%meth/=me%dls1%meo ) then
            call dcfode(me%dls1%meth,me%dls1%elco,me%dls1%tesco)
            me%dls1%meo = me%dls1%meth
            if ( me%dls1%nq<=me%dls1%maxord ) then
                me%dls1%ialth = me%dls1%l
                call set_coefficients()
            endif
        endif
        if ( me%dls1%nq<=me%dls1%maxord ) then
            call new_h_from_caller()
        else
            ! reduce the order to MAXORD
            me%dls1%nq = me%dls1%maxord
            me%dls1%l = me%dls1%lmax
            call set_coefficients()
            ddn = dvnorm(me%dls1%n,Savf,Ewt)/me%dls1%tesco(1,me%dls1%l)
            exdn = 1.0_wp/me%dls1%l
            rhdn = 1.0_wp/(1.3_wp*ddn**exdn+0.0000013_wp)
            rh = min(rhdn,1.0_wp)
            iredo = 3
            if ( me%dls1%h==me%dls1%hold ) then
                rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
            else
                rh = min(rh,abs(me%dls1%h/me%dls1%hold))
                me%dls1%h = me%dls1%hold
            endif
            call rescale()
        endif
    elseif ( me%dls1%jstart==-2 ) then
        call new_h_from_caller()
    else
        !-----------------------------------------------------------------------
        !  On the first call, the order is set to 1, and other variables are
        !  initialized.  RMAX is the maximum ratio by which H can be increased
        !  in a single step.  It is initially 1.E4 to compensate for the small
        !  initial H, but then is normally equal to 10.  If a failure
        !  occurs (in corrector convergence or error test), RMAX is set to 2
        !  for the next increase.
        !-----------------------------------------------------------------------
        me%dls1%lmax = me%dls1%maxord + 1
        me%dls1%nq = 1
        me%dls1%l = 2
        me%dls1%ialth = 2
        me%dls1%rmax = 10000.0_wp
        me%dls1%rc = 0.0_wp
        me%dls1%el0 = 1.0_wp
        me%dls1%crate = 0.7_wp
        me%dls1%hold = me%dls1%h
        me%dls1%meo = me%dls1%meth
        me%dls1%nslp = 0
        me%dls1%ipup = me%dls1%miter
        call dcfode(me%dls1%meth,me%dls1%elco,me%dls1%tesco)
        call set_coefficients()
    endif

    ATTEMPT: do   ! attempt a step with the current H and order
        !-----------------------------------------------------------------------
        !  This section computes the predicted values by effectively
        !  multiplying the YH array by the Pascal Triangle matrix.
        !  RC is the ratio of new to old values of the coefficient  H*EL(1).
        !  When RC differs from 1 by more than CCMAX, IPUP is set to MITER
        !  to force PJAC to be called.
        !  In any case, PJAC is called at least every MSBP steps.
        !-----------------------------------------------------------------------
        if ( abs(me%dls1%rc-1.0_wp)>me%dls1%ccmax ) me%dls1%ipup = me%dls1%miter
        if ( me%dls1%nst>=me%dls1%nslp+me%dls1%msbp ) me%dls1%ipup = me%dls1%miter
        me%dls1%tn = me%dls1%tn + me%dls1%h
        call predict(+1)

        CORRECTOR: do
            !-----------------------------------------------------------------------
            !  Up to MAXCOR corrector iterations are taken.  A convergence test is
            !  made on the RMS-norm of each correction, using bounds on the
            !  error weight vector EWT.  The sum of the corrections is accumulated
            !  in ACOR(i).  The YH array is not altered in the corrector loop.
            !-----------------------------------------------------------------------
            m = 0
            do i = 1, me%dls1%n
                Savf(i) = Yh(i,2)/me%dls1%h
                Y(i) = Yh(i,1)
            enddo
            outcome = converged
            if ( me%dls1%ipup>0 ) then
                !-----------------------------------------------------------------------
                !  If indicated, the matrix P = A - H*EL(1)*dr/dy is reevaluated and
                !  preprocessed before starting the corrector iteration.  IPUP is set
                !  to 0 as an indicator that this has been done.  (PJAC also
                !  computes the residual, in SAVR.)
                !-----------------------------------------------------------------------
                call pjac(me,Neq,Y,Yh,Nyh,Ewt,Acor,Savr,Savf,Wm,Iwm,res,jac,adda)
                me%dls1%ipup = 0
                me%dls1%rc = 1.0_wp
                me%dls1%nslp = me%dls1%nst
                me%dls1%crate = 0.7_wp
                if ( me%dls1%ierpj<0 ) then
                    outcome = fail_800
                elseif ( me%dls1%ierpj>0 ) then
                    ires = me%dls1%ierpj
                    select case (ires)
                    case (1,3)
                        outcome = fail_700
                    case (2)
                        outcome = fail_800
                    case default
                        call residual(res)
                    endselect
                endif
            else
                call residual(res)
            endif

            if ( outcome==converged ) then
                do i = 1, me%dls1%n
                    Acor(i) = 0.0_wp
                enddo
                ITERATION: do
                    call slvs(me,Wm,Iwm,Savr,Savf)
                    if ( me%dls1%iersl<0 ) then
                        outcome = fail_700
                        exit ITERATION
                    endif
                    if ( me%dls1%iersl<=0 ) then
                        el1h = me%dls1%el(1)*me%dls1%h
                        del = dvnorm(me%dls1%n,Savr,Ewt)*abs(me%dls1%h)
                        do i = 1, me%dls1%n
                            Acor(i) = Acor(i) + Savr(i)
                            Savf(i) = Acor(i) + Yh(i,2)/me%dls1%h
                            Y(i) = Yh(i,1) + el1h*Acor(i)
                        enddo
                        !-----------------------------------------------------------------------
                        !  Test for convergence.  If M .gt. 0, an estimate of the convergence
                        !  rate constant is stored in CRATE, and this is used in the test.
                        !-----------------------------------------------------------------------
                        if ( m/=0 ) me%dls1%crate = max(0.2_wp*me%dls1%crate,del/delp)
                        dcon = del*min(1.0_wp,1.5_wp*me%dls1%crate)/(me%dls1%tesco(2,me%dls1%nq)*me%dls1%conit)
                        if ( dcon<=1.0_wp ) exit CORRECTOR   ! (converged)
                        m = m + 1
                        if ( m/=me%dls1%maxcor ) then
                            if ( m<2 .or. del<=2.0_wp*delp ) then
                                delp = del
                                call residual(res)
                                if ( abs(ires)==1 ) cycle ITERATION
                                if ( abs(ires)==2 ) exit ITERATION   ! (FAIL_800)
                                outcome = converged   ! (otherwise: as for a convergence failure)
                            endif
                        endif
                    endif
                    ! the corrector failed to converge: with an old matrix P, try
                    ! again with a new one
                    me%dls1%icf = 1
                    if ( me%dls1%jcur==1 ) then
                        outcome = fail_700
                        exit ITERATION
                    endif
                    me%dls1%ipup = me%dls1%miter
                    cycle CORRECTOR
                enddo ITERATION
            endif

            !-----------------------------------------------------------------------
            !  The correction has failed to converge (FAIL_700) or RES, PJAC or SLVS
            !  has signalled an error (FAIL_800).  The YH array is retracted to its
            !  values before prediction.  If IRES = 2 or IRES = 3, or if PJAC or
            !  SLVS failed fatally, exit.  Otherwise, reduce H and try again, if
            !  possible; if H cannot be reduced or MXNCF failures have occurred,
            !  exit with KFLAG = -2.
            !-----------------------------------------------------------------------
            if ( outcome==fail_700 ) then
                me%dls1%icf = 2
                ncf = ncf + 1
                me%dls1%rmax = 2.0_wp
            endif
            me%dls1%tn = told
            call predict(-1)
            if ( ires==2 ) then
                me%dls1%kflag = -1 - ires
            elseif ( me%dls1%ierpj<0 .or. me%dls1%iersl<0 ) then
                me%dls1%kflag = -5
            elseif ( .not.(abs(me%dls1%h)<=me%dls1%hmin*1.00001_wp) .and. ncf/=me%dls1%mxncf ) then
                rh = 0.25_wp
                me%dls1%ipup = me%dls1%miter
                iredo = 1
                rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
                call rescale()
                cycle ATTEMPT
            elseif ( ires==3 ) then
                me%dls1%kflag = -1 - ires
            else
                me%dls1%kflag = -2
            endif
            exit ATTEMPT
        enddo CORRECTOR

        !-----------------------------------------------------------------------
        !  The corrector has converged.  JCUR is set to 0
        !  to signal that the Jacobian involved may need updating later.
        !  The local error test is made.
        !-----------------------------------------------------------------------
        me%dls1%jcur = 0
        if ( m==0 ) dsm = del/me%dls1%tesco(2,me%dls1%nq)
        if ( m>0 ) dsm = abs(me%dls1%h)*dvnorm(me%dls1%n,Acor,Ewt)/me%dls1%tesco(2,me%dls1%nq)
        if ( dsm>1.0_wp ) then
            !-----------------------------------------------------------------------
            !  The error test failed.  KFLAG keeps track of multiple failures.
            !  Restore TN and the YH array to their previous values, and prepare
            !  to try the step again.  Compute the optimum step size for this or
            !  one lower order.  After 2 or more failures, H is forced to decrease
            !  by a factor of 0.1 or less.  After 7 failures, exit with
            !  KFLAG = -1.
            !-----------------------------------------------------------------------
            me%dls1%kflag = me%dls1%kflag - 1
            me%dls1%tn = told
            call predict(-1)
            me%dls1%rmax = 2.0_wp
            if ( abs(me%dls1%h)<=me%dls1%hmin*1.00001_wp ) then
                me%dls1%kflag = -1
                exit ATTEMPT
            elseif ( me%dls1%kflag<=-7 ) then
                me%dls1%kflag = -1
                exit ATTEMPT
            endif
            iredo = 2
            rhup = 0.0_wp
        else
            !-----------------------------------------------------------------------
            !  After a successful step, update the YH array.
            !  Consider changing H if IALTH = 1.  Otherwise decrease IALTH by 1.
            !  If IALTH is then 1 and NQ .lt. MAXORD, then ACOR is saved for
            !  use in a possible order increase on the next step.
            !  If a change in H is considered, an increase or decrease in order
            !  by one is considered also.  A change in H is made only if it is by a
            !  factor of at least 1.1.  If not, IALTH is set to 3 to prevent
            !  testing for that many steps.
            !-----------------------------------------------------------------------
            me%dls1%kflag = 0
            iredo = 0
            me%dls1%nst = me%dls1%nst + 1
            me%dls1%hu = me%dls1%h
            me%dls1%nqu = me%dls1%nq
            do j = 1, me%dls1%l
                eljh = me%dls1%el(j)*me%dls1%h
                do i = 1, me%dls1%n
                    Yh(i,j) = Yh(i,j) + eljh*Acor(i)
                enddo
            enddo
            me%dls1%ialth = me%dls1%ialth - 1
            if ( me%dls1%ialth/=0 ) then
                if ( me%dls1%ialth<=1 ) then
                    if ( me%dls1%l/=me%dls1%lmax ) then
                        do i = 1, me%dls1%n
                            Yh(i,me%dls1%lmax) = Acor(i)
                        enddo
                    endif
                endif
                call finish()
                return
            endif
            ! RHUP is computed for an order increase, if allowed
            rhup = 0.0_wp
            if ( me%dls1%l/=me%dls1%lmax ) then
                do i = 1, me%dls1%n
                    Savf(i) = Acor(i) - Yh(i,me%dls1%lmax)
                enddo
                dup = abs(me%dls1%h)*dvnorm(me%dls1%n,Savf,Ewt)/me%dls1%tesco(3,me%dls1%nq)
                exup = 1.0_wp/(me%dls1%l+1)
                rhup = 1.0_wp/(1.4_wp*dup**exup+0.0000014_wp)
            endif
        endif

        !-----------------------------------------------------------------------
        !  Regardless of the success or failure of the step, factors
        !  RHDN, RHSM, and RHUP are computed, by which H could be multiplied
        !  at order NQ - 1, order NQ, or order NQ + 1, respectively.
        !  The largest of these is determined and the new order chosen
        !  accordingly.  If the order is to be increased, we compute one
        !  additional scaled derivative.
        !-----------------------------------------------------------------------
        if ( .not.new_order_and_step() ) then
            call finish()
            return
        endif
        if ( iredo==0 ) then   ! (after a successful step)
            me%dls1%rmax = 10.0_wp
            call finish()
            return
        endif
    enddo ATTEMPT

    ! failure exit (KFLAG < 0)
    me%dls1%hold = me%dls1%h
    me%dls1%jstart = 1

contains

    subroutine residual(res)
        !! compute the residual in SAVR (one RES call); IRES = 2 is an
        !! error (FAIL_800), IRES = 3 a convergence failure (FAIL_700)
        procedure(ode_res) :: res   !! (passed: gfortran does not use the host's
                                    !! interface of a dummy procedure here)
        ires = 1
        call me%call_ode_res(res, Neq,me%dls1%tn,Y,Savf,Savr,ires)
        me%dls1%nfe = me%dls1%nfe + 1
        select case (abs(ires))
        case (2)
            outcome = fail_800
        case (3)
            outcome = fail_700
        case default
            outcome = converged
        endselect
    end subroutine residual

    subroutine set_coefficients()
        !! set the EL vector and related constants for the order NQ
        !! (whenever NQ is changed, or at the start of the problem)
        integer :: i
        do i = 1, me%dls1%l
            me%dls1%el(i) = me%dls1%elco(i,me%dls1%nq)
        enddo
        me%dls1%nqnyh = me%dls1%nq*Nyh
        me%dls1%rc = me%dls1%rc*me%dls1%el(1)/me%dls1%el0
        me%dls1%el0 = me%dls1%el(1)
        me%dls1%conit = 0.5_wp/(me%dls1%nq+2)
    end subroutine set_coefficients

    subroutine new_h_from_caller()
        !! the caller has changed H: rescale YH to it
        if ( me%dls1%h/=me%dls1%hold ) then
            rh = me%dls1%h/me%dls1%hold
            me%dls1%h = me%dls1%hold
            iredo = 3
            call rescale()
        endif
    end subroutine new_h_from_caller

    subroutine rescale()
        !! If H is being changed, the H ratio RH is checked against
        !! RMAX, HMIN, and HMXI, and the YH array rescaled.  IALTH is set to
        !! L = NQ + 1 to prevent a change of H for that many steps, unless
        !! forced by a convergence or error test failure.
        integer :: i, j
        rh = min(rh,me%dls1%rmax)
        rh = rh/max(1.0_wp,abs(me%dls1%h)*me%dls1%hmxi*rh)
        r = 1.0_wp
        do j = 2, me%dls1%l
            r = r*rh
            do i = 1, me%dls1%n
                Yh(i,j) = Yh(i,j)*r
            enddo
        enddo
        me%dls1%h = me%dls1%h*rh
        me%dls1%rc = me%dls1%rc*rh
        me%dls1%ialth = me%dls1%l
    end subroutine rescale

    subroutine predict(sgn)
        !! multiply YH by the Pascal triangle matrix (sgn = +1: predict),
        !! or by its inverse (sgn = -1: undo the prediction)
        integer, intent(in) :: sgn
        integer :: i, i1, jb
        i1 = me%dls1%nqnyh + 1
        do jb = 1, me%dls1%nq
            i1 = i1 - Nyh
            if ( sgn>0 ) then
                do i = i1, me%dls1%nqnyh
                    Yh1(i) = Yh1(i) + Yh1(i+Nyh)
                enddo
            else
                do i = i1, me%dls1%nqnyh
                    Yh1(i) = Yh1(i) - Yh1(i+Nyh)
                enddo
            endif
        enddo
    end subroutine predict

    logical function new_order_and_step() result(retry)
        !! Choose the new order and step size from RHSM, RHUP, RHDN.
        !! Returns .false. if H is not to be changed (the step is finished),
        !! and .true. if YH was rescaled to a new H (and maybe order);
        !! then the step is retried after a failure (IREDO /= 0).
        real(wp) :: exsm, rhsm
        integer :: i
        exsm = 1.0_wp/me%dls1%l
        rhsm = 1.0_wp/(1.2_wp*dsm**exsm+0.0000012_wp)
        rhdn = 0.0_wp
        if ( me%dls1%nq/=1 ) then
            ddn = dvnorm(me%dls1%n,Yh(1,me%dls1%l),Ewt)/me%dls1%tesco(1,me%dls1%nq)
            exdn = 1.0_wp/me%dls1%nq
            rhdn = 1.0_wp/(1.3_wp*ddn**exdn+0.0000013_wp)
        endif
        if ( rhsm>=rhup .and. rhsm>=rhdn ) then
            ! the same order
            newq = me%dls1%nq
            rh = rhsm
        elseif ( .not.(rhsm>=rhup) .and. rhup>rhdn ) then
            ! one order higher: only if H can be increased by at least 1.1
            newq = me%dls1%l
            rh = rhup
            if ( rh<1.1_wp ) then
                me%dls1%ialth = 3
                retry = .false.
                return
            endif
            r = me%dls1%h*me%dls1%el(me%dls1%l)/me%dls1%l
            do i = 1, me%dls1%n
                Yh(i,newq+1) = Acor(i)*r
            enddo
            call new_order()
            retry = .true.
            return
        else
            ! one order lower
            newq = me%dls1%nq - 1
            rh = rhdn
            if ( me%dls1%kflag<0 .and. rh>1.0_wp ) rh = 1.0_wp
        endif
        ! (same order, or one lower:) change H only if by a factor of at least
        ! 1.1 after a success; after two failures, by at most 0.1
        if ( (me%dls1%kflag==0) .and. (rh<1.1_wp) ) then
            me%dls1%ialth = 3
            retry = .false.
            return
        endif
        if ( me%dls1%kflag<=-2 ) rh = min(rh,0.1_wp)
        if ( newq==me%dls1%nq ) then
            rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
            call rescale()
        else
            call new_order()
        endif
        retry = .true.
    end function new_order_and_step

    subroutine new_order()
        !! change to the order NEWQ, and rescale YH for the new H
        me%dls1%nq = newq
        me%dls1%l = me%dls1%nq + 1
        call set_coefficients()
        rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
        call rescale()
    end subroutine new_order

    subroutine finish()
        !! successful return: ACOR is scaled by H/TESCO(2,NQU) for the
        !! error estimate
        integer :: i
        r = me%dls1%h/me%dls1%tesco(2,me%dls1%nqu)
        do i = 1, me%dls1%n
            Acor(i) = Acor(i)*r
        enddo
        me%dls1%hold = me%dls1%h
        me%dls1%jstart = 1
    end subroutine finish

end subroutine dstodi

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! DSTODPK performs one step of the integration of an initial value
!! problem for a system of Ordinary Differential Equations.
!!
!! The following changes were made to generate Subroutine DSTODPK
!! from Subroutine DSTODE:
!!
!! 1. The array SAVX was added to the call sequence.
!! 2. PJAC and SLVS were replaced by PSOL in the call sequence.
!! 3. The Common block /DLPK01/ was added for communication.
!! 4. The test constant EPCON is loaded into Common below statement
!!    numbers 125 and 155, and used below statement 400.
!! 5. The Newton iteration counter MNEWT is set below 220 and 400.
!! 6. The call to PJAC was replaced with a call to DPKSET (fixed name),
!!    with a longer call sequence, called depending on JACFLG.
!! 7. The corrector residual is stored in SAVX (not Y) at 360,
!!    and the solution vector is in SAVX in the 380 loop.
!! 8. SLVS was renamed DSOLPK and includes NEQ, SAVX, EWT, F, and JAC.
!!    SAVX was added because DSOLPK now needs Y and SAVF undisturbed.
!! 9. The nonlinear convergence failure count NCFN is set at 430.
!!
!! Note: DSTODPK is independent of the value of the iteration method
!! indicator MITER, when this is .ne. 0, and hence is independent
!! of the type of chord method used, or the Jacobian structure.
!!
!! Communication with DSTODPK is done with the following variables:
!!
!! NEQ
!!
!! : integer array containing problem size in NEQ(1), and
!! passed as the NEQ argument in all calls to F and JAC.
!!
!! Y
!!
!! : an array of length .ge. N used as the Y argument in
!! all calls to F and JAC.
!!
!! YH
!!
!! : an NYH by LMAX array containing the dependent variables
!! and their approximate scaled derivatives, where
!! LMAX = MAXORD + 1.  YH(i,j+1) contains the approximate
!! j-th derivative of y(i), scaled by H**j/factorial(j)
!! (j = 0,1,...,NQ).  On entry for the first step, the first
!! two columns of YH must be set from the initial values.
!!
!! NYH
!!
!! : a constant integer .ge. N, the first dimension of YH.
!!
!! YH1
!!
!! : a one-dimensional array occupying the same space as YH.
!!
!! EWT
!!
!! : an array of length N containing multiplicative weights
!! for local error measurements.  Local errors in y(i) are
!! compared to 1.0/EWT(i) in various error tests.
!!
!! SAVF
!!
!! : an array of working storage, of length N.
!! Also used for input of YH(*,MAXORD+2) when JSTART = -1
!! and MAXORD .lt. the current order NQ.
!!
!! SAVX
!!
!! : an array of working storage, of length N.
!!
!! ACOR
!!
!! : a work array of length N, used for the accumulated
!! corrections.  On a successful return, ACOR(i) contains
!! the estimated one-step local error in y(i).
!!
!! WM,IWM
!!
!! : real and integer work arrays associated with matrix
!! operations in chord iteration (MITER .ne. 0).
!!
!! CCMAX
!!
!! : maximum relative change in H*EL0 before DPKSET is called.
!!
!! H
!!
!! : the step size to be attempted on the next step.
!! H is altered by the error control algorithm during the
!! problem.  H can be either positive or negative, but its
!! sign must remain constant throughout the problem.
!!
!! HMIN
!!
!! : the minimum absolute value of the step size H to be used.
!!
!! HMXI
!!
!! : inverse of the maximum absolute value of H to be used.
!! HMXI = 0.0 is allowed and corresponds to an infinite HMAX.
!! HMIN and HMXI may be changed at any time, but will not
!! take effect until the next change of H is considered.
!!
!! TN
!!
!! : the independent variable. TN is updated on each step taken.
!!
!! JSTART
!!
!! : an integer used for input only, with the following
!! values and meanings:
!!
!!              0  perform the first step.
!!          .gt.0  take a new step continuing from the last.
!!             -1  take the next step with a new value of H, MAXORD,
!!                 N, METH, MITER, and/or matrix parameters.
!!             -2  take the next step with a new value of H,
!!                 but with other inputs unchanged.
!!
!! On return, JSTART is set to 1 to facilitate continuation.
!!
!! KFLAG
!!
!! : a completion code with the following meanings:
!!
!!              0  the step was succesful.
!!             -1  the requested error could not be achieved.
!!             -2  corrector convergence could not be achieved.
!!             -3  fatal error in DPKSET or DSOLPK.
!!
!! A return with KFLAG = -1 or -2 means either
!! ABS(H) = HMIN or 10 consecutive failures occurred.
!! On a return with KFLAG negative, the values of TN and
!! the YH array are as of the beginning of the last
!! step, and H is the last step size attempted.
!!
!! MAXORD
!!
!! : the maximum order of integration method to be allowed.
!!
!! MAXCOR
!!
!! : the maximum number of corrector iterations allowed.
!!
!! MSBP
!!
!! : maximum number of steps between DPKSET calls (MITER .gt. 0).
!!
!! MXNCF
!!
!! : maximum number of convergence failures allowed.
!!
!! METH/MITER
!!
!! : the method flags.  See description in driver.
!!
!! N
!!
!! : the number of first-order differential equations.
!-----------------------------------------------------------------------
recursive subroutine dstodpk(me,Neq,Y,Yh,Nyh,Yh1,Ewt,Savf,Savx,Acor,Wm,Iwm,f,jac,psol)

    class(odepack_class), intent(inout) :: me   !! the solver state
    integer, dimension(*) :: Neq
    real(wp), dimension(*) :: Y
    integer, intent(in) :: Nyh
    real(wp), intent(inout), dimension(Nyh,*) :: Yh
    real(wp), intent(inout), dimension(*) :: Yh1
    real(wp), dimension(*) :: Ewt
    real(wp), intent(inout), dimension(*) :: Savf
    real(wp), intent(inout), dimension(*) :: Savx
    real(wp), intent(inout), dimension(*) :: Acor
    real(wp), dimension(*) :: Wm
    integer, dimension(*) :: Iwm
    procedure(ode_f) :: f
    external :: jac
    external :: psol

    real(wp) :: dcon, ddn, del, delp, dsm, dup, exdn, exup, r, rh, rhdn, rhup, told
    integer  :: i, iredo, j, m, ncf, newq
    logical  :: converged  !! the corrector converged
    logical  :: failed     !! the corrector failed (or PJAC or SLVS did)

    me%dls1%kflag = 0
    told = me%dls1%tn
    ncf = 0
    me%dls1%ierpj = 0
    me%dls1%iersl = 0
    me%dls1%jcur = 0
    me%dls1%icf = 0
    delp = 0.0_wp

    if ( me%dls1%jstart>0 ) then
        ! a new step, continuing from the last one
    elseif ( me%dls1%jstart==-1 ) then
        !-----------------------------------------------------------------------
        !  Preliminaries needed when JSTART = -1.
        !  IPUP is set to MITER to force a matrix update.
        !  If an order increase is about to be considered (IALTH = 1),
        !  IALTH is reset to 2 to postpone consideration one more step.
        !  If the caller has changed METH, DCFODE is called to reset
        !  the coefficients of the method.
        !  If the caller has changed MAXORD to a value less than the current
        !  order NQ, NQ is reduced to MAXORD, and a new H chosen accordingly.
        !  If H is to be changed, YH must be rescaled.
        !  If H or METH is being changed, IALTH is reset to L = NQ + 1
        !  to prevent further changes in H for that many steps.
        !-----------------------------------------------------------------------
        me%dls1%ipup = me%dls1%miter
        me%dls1%lmax = me%dls1%maxord + 1
        if ( me%dls1%ialth==1 ) me%dls1%ialth = 2
        if ( me%dls1%meth/=me%dls1%meo ) then
            call dcfode(me%dls1%meth,me%dls1%elco,me%dls1%tesco)
            me%dls1%meo = me%dls1%meth
            if ( me%dls1%nq<=me%dls1%maxord ) then
                me%dls1%ialth = me%dls1%l
                call set_coefficients()
            endif
        endif
        if ( me%dls1%nq<=me%dls1%maxord ) then
            call new_h_from_caller()
        else
            ! reduce the order to MAXORD
            me%dls1%nq = me%dls1%maxord
            me%dls1%l = me%dls1%lmax
            call set_coefficients()
            ddn = dvnorm(me%dls1%n,Savf,Ewt)/me%dls1%tesco(1,me%dls1%l)
            exdn = 1.0_wp/me%dls1%l
            rhdn = 1.0_wp/(1.3_wp*ddn**exdn+0.0000013_wp)
            rh = min(rhdn,1.0_wp)
            iredo = 3
            if ( me%dls1%h==me%dls1%hold ) then
                rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
            else
                rh = min(rh,abs(me%dls1%h/me%dls1%hold))
                me%dls1%h = me%dls1%hold
            endif
            call rescale()
        endif
    elseif ( me%dls1%jstart==-2 ) then
        call new_h_from_caller()
    else
        ! the first step (JSTART = 0)
        !-----------------------------------------------------------------------
        !  On the first call, the order is set to 1, and other variables are
        !  initialized.  RMAX is the maximum ratio by which H can be increased
        !  in a single step.  It is initially 1.E4 to compensate for the small
        !  initial H, but then is normally equal to 10.  If a failure
        !  occurs (in corrector convergence or error test), RMAX is set to 2
        !  for the next increase.
        !-----------------------------------------------------------------------
        me%dls1%lmax = me%dls1%maxord + 1
        me%dls1%nq = 1
        me%dls1%l = 2
        me%dls1%ialth = 2
        me%dls1%rmax = 10000.0_wp
        me%dls1%rc = 0.0_wp
        me%dls1%el0 = 1.0_wp
        me%dls1%crate = 0.7_wp
        me%dls1%hold = me%dls1%h
        me%dls1%meo = me%dls1%meth
        me%dls1%nslp = 0
        me%dls1%ipup = me%dls1%miter
        call dcfode(me%dls1%meth,me%dls1%elco,me%dls1%tesco)
        call set_coefficients()
    endif

    ATTEMPT: do   ! attempt a step with the current H and order
        !-----------------------------------------------------------------------
        !  This section computes the predicted values by effectively
        !  multiplying the YH array by the Pascal Triangle matrix.
        !  If preconditioning data is used (JACFLG /= 0): RC is the ratio of new
        !  to old values of the coefficient  H*EL(1).  When RC differs from 1 by
        !  more than CCMAX, IPUP is set to MITER to force the preconditioner
        !  setup (DPKSET) to be called.  In any case, it is called at least
        !  every MSBP steps.
        !-----------------------------------------------------------------------
        if ( me%dlpk%jacflg/=0 ) then
            if ( abs(me%dls1%rc-1.0_wp)>me%dls1%ccmax ) me%dls1%ipup = me%dls1%miter
            if ( me%dls1%nst>=me%dls1%nslp+me%dls1%msbp ) me%dls1%ipup = me%dls1%miter
        else
            me%dls1%ipup = 0
            me%dls1%crate = 0.7_wp
        endif
        me%dls1%tn = me%dls1%tn + me%dls1%h
        call predict(+1)

        CORRECTOR: do
            !-----------------------------------------------------------------------
            !  Up to MAXCOR corrector iterations are taken.  A convergence test is
            !  made on the R.M.S. norm of each correction, weighted by the error
            !  weight vector EWT.  The sum of the corrections is accumulated in the
            !  vector ACOR(i).  The YH array is not altered in the corrector loop.
            !-----------------------------------------------------------------------
            m = 0
            me%dlpk%mnewt = 0
            do i = 1, me%dls1%n
                Y(i) = Yh(i,1)
            enddo
            call me%call_ode_f(f, Neq,me%dls1%tn,Y,Savf)
            me%dls1%nfe = me%dls1%nfe + 1
            converged = .false.
            failed = .false.
            !-----------------------------------------------------------------------
            !  If indicated, DPKSET is called to update any matrix data needed,
            !  before starting the corrector iteration.  IPUP is set to 0 as an
            !  indicator that this has been done.
            !-----------------------------------------------------------------------
            if ( me%dls1%ipup>0 ) then
                call dpkset(me,Neq,Y,Yh1,Ewt,Acor,Savf,Wm,Iwm,f,jac)
                me%dls1%ipup = 0
                me%dls1%rc = 1.0_wp
                me%dls1%nslp = me%dls1%nst
                me%dls1%crate = 0.7_wp
                failed = me%dls1%ierpj/=0
            endif
            if ( .not.failed ) then
                do i = 1, me%dls1%n
                    Acor(i) = 0.0_wp
                enddo
                ITERATION: do
                    if ( me%dls1%miter/=0 ) then
                        !-----------------------------------------------------------------------
                        !  In the case of the Newton method, compute the corrector error,
                        !  and solve the linear system with that as right-hand side and
                        !  A as coefficient matrix.  The correction is in SAVX.
                        !-----------------------------------------------------------------------
                        do i = 1, me%dls1%n
                            Savx(i) = me%dls1%h*Savf(i) - (Yh(i,2)+Acor(i))
                        enddo
                        call dsolpk(me,Neq,Y,Savf,Savx,Ewt,Wm,Iwm,f,psol)
                        if ( me%dls1%iersl<0 ) then
                            failed = .true.
                            exit ITERATION
                        endif
                        if ( me%dls1%iersl>0 ) exit ITERATION
                        del = dvnorm(me%dls1%n,Savx,Ewt)
                        do i = 1, me%dls1%n
                            Acor(i) = Acor(i) + Savx(i)
                            Y(i) = Yh(i,1) + me%dls1%el(1)*Acor(i)
                        enddo
                    else
                        !-----------------------------------------------------------------------
                        !  In the case of functional iteration, update Y directly from
                        !  the result of the last function evaluation.
                        !-----------------------------------------------------------------------
                        do i = 1, me%dls1%n
                            Savf(i) = me%dls1%h*Savf(i) - Yh(i,2)
                            Y(i) = Savf(i) - Acor(i)
                        enddo
                        del = dvnorm(me%dls1%n,Y,Ewt)
                        do i = 1, me%dls1%n
                            Y(i) = Yh(i,1) + me%dls1%el(1)*Savf(i)
                            Acor(i) = Savf(i)
                        enddo
                    endif
                    !-----------------------------------------------------------------------
                    !  Test for convergence.  If M.gt.0, an estimate of the convergence
                    !  rate constant is stored in CRATE, and this is used in the test.
                    !-----------------------------------------------------------------------
                    if ( m/=0 ) me%dls1%crate = max(0.2_wp*me%dls1%crate,del/delp)
                    dcon = del*min(1.0_wp,1.5_wp*me%dls1%crate)/me%dlpk%epcon
                    if ( dcon<=1.0_wp ) then
                        converged = .true.
                        exit ITERATION
                    endif
                    m = m + 1
                    if ( m==me%dls1%maxcor ) exit ITERATION
                    if ( .not.(m<2 .or. del<=2.0_wp*delp) ) exit ITERATION
                    me%dlpk%mnewt = m
                    delp = del
                    call me%call_ode_f(f, Neq,me%dls1%tn,Y,Savf)
                    me%dls1%nfe = me%dls1%nfe + 1
                enddo ITERATION
                if ( converged ) exit CORRECTOR
                ! the corrector did not converge: with old preconditioner data, try
                ! again with new data
                if ( .not.failed .and. me%dls1%miter/=0 .and. me%dls1%jcur/=1 .and. me%dlpk%jacflg/=0 ) then
                    me%dls1%icf = 1
                    me%dls1%ipup = me%dls1%miter
                    cycle CORRECTOR
                endif
            endif
            !-----------------------------------------------------------------------
            !  The corrector iteration failed to converge.
            !  If MITER .ne. 0 and the Jacobian is out of date, PJAC is called for
            !  the next try.  Otherwise the YH array is retracted to its values
            !  before prediction, and H is reduced, if possible.  If H cannot be
            !  reduced or MXNCF failures have occurred, exit with KFLAG = -2.
            !  (H is reduced by a factor of 2 here.)
            !-----------------------------------------------------------------------
            me%dls1%icf = 2
            ncf = ncf + 1
            me%dlpk%ncfn = me%dlpk%ncfn + 1
            me%dls1%rmax = 2.0_wp
            me%dls1%tn = told
            call predict(-1)
            if ( me%dls1%ierpj<0 .or. me%dls1%iersl<0 ) then
                me%dls1%kflag = -3
                exit ATTEMPT
            elseif ( abs(me%dls1%h)<=me%dls1%hmin*1.00001_wp ) then
                me%dls1%kflag = -2
                exit ATTEMPT
            elseif ( ncf==me%dls1%mxncf ) then
                me%dls1%kflag = -2
                exit ATTEMPT
            endif
            rh = 0.5_wp
            me%dls1%ipup = me%dls1%miter
            iredo = 1
            rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
            call rescale()
            cycle ATTEMPT
        enddo CORRECTOR

        !-----------------------------------------------------------------------
        !  The corrector has converged.  JCUR is set to 0
        !  to signal that the Jacobian involved may need updating later.
        !  The local error test is made.
        !-----------------------------------------------------------------------
        me%dls1%jcur = 0
        if ( m==0 ) dsm = del/me%dls1%tesco(2,me%dls1%nq)
        if ( m>0 ) dsm = dvnorm(me%dls1%n,Acor,Ewt)/me%dls1%tesco(2,me%dls1%nq)
        if ( dsm>1.0_wp ) then
            !-----------------------------------------------------------------------
            !  The error test failed.  KFLAG keeps track of multiple failures.
            !  Restore TN and the YH array to their previous values, and prepare
            !  to try the step again.  Compute the optimum step size for this or
            !  one lower order.  After 2 or more failures, H is forced to decrease
            !  by a factor of 0.2 or less.
            !-----------------------------------------------------------------------
            me%dls1%kflag = me%dls1%kflag - 1
            me%dls1%tn = told
            call predict(-1)
            me%dls1%rmax = 2.0_wp
            if ( abs(me%dls1%h)<=me%dls1%hmin*1.00001_wp ) then
                me%dls1%kflag = -1
                exit ATTEMPT
            elseif ( me%dls1%kflag<=-3 ) then
                !-----------------------------------------------------------------------
                !  Control reaches this section if 3 or more failures have occured.
                !  If 10 failures have occurred, exit with KFLAG = -1.
                !  It is assumed that the derivatives that have accumulated in the
                !  YH array have errors of the wrong order.  Hence the first
                !  derivative is recomputed, and the order is set to 1.  Then
                !  H is reduced by a factor of 10, and the step is retried,
                !  until it succeeds or H reaches HMIN.
                !-----------------------------------------------------------------------
                if ( me%dls1%kflag==-10 ) then
                    me%dls1%kflag = -1
                    exit ATTEMPT
                endif
                rh = 0.1_wp
                rh = max(me%dls1%hmin/abs(me%dls1%h),rh)
                me%dls1%h = me%dls1%h*rh
                do i = 1, me%dls1%n
                    Y(i) = Yh(i,1)
                enddo
                call me%call_ode_f(f, Neq,me%dls1%tn,Y,Savf)
                me%dls1%nfe = me%dls1%nfe + 1
                do i = 1, me%dls1%n
                    Yh(i,2) = me%dls1%h*Savf(i)
                enddo
                me%dls1%ipup = me%dls1%miter
                me%dls1%ialth = 5
                if ( me%dls1%nq/=1 ) then
                    me%dls1%nq = 1
                    me%dls1%l = 2
                    call set_coefficients()
                endif
                cycle ATTEMPT
            endif
            iredo = 2
            rhup = 0.0_wp
        else
            !-----------------------------------------------------------------------
            !  After a successful step, update the YH array.
            !  Consider changing H if IALTH = 1.  Otherwise decrease IALTH by 1.
            !  If IALTH is then 1 and NQ .lt. MAXORD, then ACOR is saved for
            !  use in a possible order increase on the next step.
            !  If a change in H is considered, an increase or decrease in order
            !  by one is considered also.  A change in H is made only if it is by a
            !  factor of at least 1.1.  If not, IALTH is set to 3 to prevent
            !  testing for that many steps.
            !-----------------------------------------------------------------------
            me%dls1%kflag = 0
            iredo = 0
            me%dls1%nst = me%dls1%nst + 1
            me%dls1%hu = me%dls1%h
            me%dls1%nqu = me%dls1%nq
            do j = 1, me%dls1%l
                do i = 1, me%dls1%n
                    Yh(i,j) = Yh(i,j) + me%dls1%el(j)*Acor(i)
                enddo
            enddo
            me%dls1%ialth = me%dls1%ialth - 1
            if ( me%dls1%ialth/=0 ) then
                if ( me%dls1%ialth<=1 ) then
                    if ( me%dls1%l/=me%dls1%lmax ) then
                        do i = 1, me%dls1%n
                            Yh(i,me%dls1%lmax) = Acor(i)
                        enddo
                    endif
                endif
                call finish()
                return
            endif
            ! RHUP is computed for an order increase, if allowed
            rhup = 0.0_wp
            if ( me%dls1%l/=me%dls1%lmax ) then
                do i = 1, me%dls1%n
                    Savf(i) = Acor(i) - Yh(i,me%dls1%lmax)
                enddo
                dup = dvnorm(me%dls1%n,Savf,Ewt)/me%dls1%tesco(3,me%dls1%nq)
                exup = 1.0_wp/(me%dls1%l+1)
                rhup = 1.0_wp/(1.4_wp*dup**exup+0.0000014_wp)
            endif
        endif

        !-----------------------------------------------------------------------
        !  Regardless of the success or failure of the step, factors
        !  RHDN, RHSM, and RHUP are computed, by which H could be multiplied
        !  at order NQ - 1, order NQ, or order NQ + 1, respectively.
        !  The largest of these is determined and the new order chosen
        !  accordingly.  If the order is to be increased, we compute one
        !  additional scaled derivative.
        !-----------------------------------------------------------------------
        if ( .not.new_order_and_step() ) then
            call finish()
            return
        endif
        if ( iredo==0 ) then   ! (after a successful step)
            me%dls1%rmax = 10.0_wp
            call finish()
            return
        endif
    enddo ATTEMPT

    ! failure exit (KFLAG < 0)
    me%dls1%hold = me%dls1%h
    me%dls1%jstart = 1

contains

    subroutine set_coefficients()
        !! set the EL vector and related constants for the order NQ
        !! (whenever NQ is changed, or at the start of the problem)
        integer :: i
        do i = 1, me%dls1%l
            me%dls1%el(i) = me%dls1%elco(i,me%dls1%nq)
        enddo
        me%dls1%nqnyh = me%dls1%nq*Nyh
        me%dls1%rc = me%dls1%rc*me%dls1%el(1)/me%dls1%el0
        me%dls1%el0 = me%dls1%el(1)
        me%dls1%conit = 0.5_wp/(me%dls1%nq+2)
        me%dlpk%epcon = me%dls1%conit*me%dls1%tesco(2,me%dls1%nq)
    end subroutine set_coefficients

    subroutine new_h_from_caller()
        !! the caller has changed H: rescale YH to it
        if ( me%dls1%h/=me%dls1%hold ) then
            rh = me%dls1%h/me%dls1%hold
            me%dls1%h = me%dls1%hold
            iredo = 3
            call rescale()
        endif
    end subroutine new_h_from_caller

    subroutine rescale()
        !! If H is being changed, the H ratio RH is checked against
        !! RMAX, HMIN, and HMXI, and the YH array rescaled.  IALTH is set to
        !! L = NQ + 1 to prevent a change of H for that many steps, unless
        !! forced by a convergence or error test failure.
        integer :: i, j
        rh = min(rh,me%dls1%rmax)
        rh = rh/max(1.0_wp,abs(me%dls1%h)*me%dls1%hmxi*rh)
        r = 1.0_wp
        do j = 2, me%dls1%l
            r = r*rh
            do i = 1, me%dls1%n
                Yh(i,j) = Yh(i,j)*r
            enddo
        enddo
        me%dls1%h = me%dls1%h*rh
        me%dls1%rc = me%dls1%rc*rh
        me%dls1%ialth = me%dls1%l
    end subroutine rescale

    subroutine predict(sgn)
        !! multiply YH by the Pascal triangle matrix (sgn = +1: predict),
        !! or by its inverse (sgn = -1: undo the prediction)
        integer, intent(in) :: sgn
        integer :: i, i1, jb
        i1 = me%dls1%nqnyh + 1
        do jb = 1, me%dls1%nq
            i1 = i1 - Nyh
            if ( sgn>0 ) then
                do i = i1, me%dls1%nqnyh
                    Yh1(i) = Yh1(i) + Yh1(i+Nyh)
                enddo
            else
                do i = i1, me%dls1%nqnyh
                    Yh1(i) = Yh1(i) - Yh1(i+Nyh)
                enddo
            endif
        enddo
    end subroutine predict

    logical function new_order_and_step() result(retry)
        !! Choose the new order and step size from RHSM, RHUP, RHDN.
        !! Returns .false. if H is not to be changed (the step is finished),
        !! and .true. if YH was rescaled to a new H (and maybe order);
        !! then the step is retried after a failure (IREDO /= 0).
        real(wp) :: exsm, rhsm
        integer :: i
        exsm = 1.0_wp/me%dls1%l
        rhsm = 1.0_wp/(1.2_wp*dsm**exsm+0.0000012_wp)
        rhdn = 0.0_wp
        if ( me%dls1%nq/=1 ) then
            ddn = dvnorm(me%dls1%n,Yh(1,me%dls1%l),Ewt)/me%dls1%tesco(1,me%dls1%nq)
            exdn = 1.0_wp/me%dls1%nq
            rhdn = 1.0_wp/(1.3_wp*ddn**exdn+0.0000013_wp)
        endif
        if ( rhsm>=rhup .and. rhsm>=rhdn ) then
            ! the same order
            newq = me%dls1%nq
            rh = rhsm
        elseif ( .not.(rhsm>=rhup) .and. rhup>rhdn ) then
            ! one order higher: only if H can be increased by at least 1.1
            newq = me%dls1%l
            rh = rhup
            if ( rh<1.1_wp ) then
                me%dls1%ialth = 3
                retry = .false.
                return
            endif
            r = me%dls1%el(me%dls1%l)/me%dls1%l
            do i = 1, me%dls1%n
                Yh(i,newq+1) = Acor(i)*r
            enddo
            call new_order()
            retry = .true.
            return
        else
            ! one order lower
            newq = me%dls1%nq - 1
            rh = rhdn
            if ( me%dls1%kflag<0 .and. rh>1.0_wp ) rh = 1.0_wp
        endif
        ! (same order, or one lower:) change H only if by a factor of at least
        ! 1.1 after a success; after two failures, by at most 0.2
        if ( (me%dls1%kflag==0) .and. (rh<1.1_wp) ) then
            me%dls1%ialth = 3
            retry = .false.
            return
        endif
        if ( me%dls1%kflag<=-2 ) rh = min(rh,0.2_wp)
        if ( newq==me%dls1%nq ) then
            rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
            call rescale()
        else
            call new_order()
        endif
        retry = .true.
    end function new_order_and_step

    subroutine new_order()
        !! change to the order NEWQ, and rescale YH for the new H
        me%dls1%nq = newq
        me%dls1%l = me%dls1%nq + 1
        call set_coefficients()
        rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
        call rescale()
    end subroutine new_order

    subroutine finish()
        !! successful return: ACOR is scaled by 1/TESCO(2,NQU) for the
        !! error estimate
        integer :: i
        r = 1.0_wp/me%dls1%tesco(2,me%dls1%nqu)
        do i = 1, me%dls1%n
            Acor(i) = Acor(i)*r
        enddo
        me%dls1%hold = me%dls1%h
        me%dls1%jstart = 1
    end subroutine finish

end subroutine dstodpk

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! DSTOKA performs one step of the integration of an initial value
!! problem for a system of Ordinary Differential Equations.
!!
!! This routine was derived from Subroutine DSTODPK in the DLSODPK
!! package by the addition of automatic functional/Newton iteration
!! switching and logic for re-use of Jacobian data.
!!
!! Note: DSTOKA is independent of the value of the iteration method
!! indicator MITER, when this is .ne. 0, and hence is independent
!! of the type of chord method used, or the Jacobian structure.
!!
!! Communication with DSTOKA is done with the following variables:
!!
!! NEQ
!!
!! : integer array containing problem size in NEQ(1), and
!! passed as the NEQ argument in all calls to F and JAC.
!!
!! Y
!!
!! : an array of length .ge. N used as the Y argument in
!! all calls to F and JAC.
!!
!! YH
!!
!! : an NYH by LMAX array containing the dependent variables
!! and their approximate scaled derivatives, where
!! LMAX = MAXORD + 1.  YH(i,j+1) contains the approximate
!! j-th derivative of y(i), scaled by H**j/factorial(j)
!! (j = 0,1,...,NQ).  On entry for the first step, the first
!! two columns of YH must be set from the initial values.
!!
!! NYH
!!
!! : a constant integer .ge. N, the first dimension of YH.
!!
!! YH1
!!
!! : a one-dimensional array occupying the same space as YH.
!!
!! EWT
!!
!! : an array of length N containing multiplicative weights
!! for local error measurements.  Local errors in y(i) are
!! compared to 1.0/EWT(i) in various error tests.
!!
!! SAVF
!!
!! : an array of working storage, of length N.
!! Also used for input of YH(*,MAXORD+2) when JSTART = -1
!! and MAXORD .lt. the current order NQ.
!!
!! SAVX
!!
!! : an array of working storage, of length N.
!!
!! ACOR
!!
!! : a work array of length N, used for the accumulated
!! corrections.  On a successful return, ACOR(i) contains
!! the estimated one-step local error in y(i).
!!
!! WM,IWM
!!
!! : real and integer work arrays associated with matrix
!! operations in chord iteration (MITER .ne. 0).
!!
!! CCMAX
!!
!! : maximum relative change in H*EL0 before DSETPK is called.
!!
!! H
!!
!! : the step size to be attempted on the next step.
!! H is altered by the error control algorithm during the
!! problem.  H can be either positive or negative, but its
!! sign must remain constant throughout the problem.
!!
!! HMIN
!!
!! : the minimum absolute value of the step size H to be used.
!!
!! HMXI
!!
!! : inverse of the maximum absolute value of H to be used.
!!
!!
!! HMXI = 0.0 is allowed and corresponds to an infinite HMAX.
!!
!!
!! HMIN and HMXI may be changed at any time, but will not
!! take effect until the next change of H is considered.
!!
!! TN
!!
!! : the independent variable. TN is updated on each step taken.
!!
!! JSTART
!!
!! : an integer used for input only, with the following
!! values and meanings:
!!
!!               0  perform the first step.
!!           .gt.0  take a new step continuing from the last.
!!              -1  take the next step with a new value of H, MAXORD,
!!                  N, METH, MITER, and/or matrix parameters.
!!              -2  take the next step with a new value of H,
!!                  but with other inputs unchanged.
!!
!! On return, JSTART is set to 1 to facilitate continuation.
!!
!! KFLAG
!!
!! : a completion code with the following meanings:
!!
!!                0  the step was succesful.
!!               -1  the requested error could not be achieved.
!!               -2  corrector convergence could not be achieved.
!!               -3  fatal error in DSETPK or DSOLPK.
!!
!! A return with KFLAG = -1 or -2 means either
!! ABS(H) = HMIN or 10 consecutive failures occurred.
!! On a return with KFLAG negative, the values of TN and
!! the YH array are as of the beginning of the last
!! step, and H is the last step size attempted.
!!
!! MAXORD
!!
!! : the maximum order of integration method to be allowed.
!!
!! MAXCOR
!!
!! : the maximum number of corrector iterations allowed.
!!
!! MSBP
!!
!! : maximum number of steps between DSETPK calls (MITER .gt. 0).
!!
!! MXNCF
!!
!! : maximum number of convergence failures allowed.
!! METH/MITER = the method flags.  See description in driver.
!!
!! N
!!
!! : the number of first-order differential equations.
!-----------------------------------------------------------------------
recursive subroutine dstoka(me,Neq,Y,Yh,Nyh,Yh1,Ewt,Savf,Savx,Acor,Wm,Iwm,f,jac,psol)

    class(odepack_class), intent(inout) :: me   !! the solver state
    integer, dimension(*) :: Neq
    real(wp), dimension(*) :: Y
    integer, intent(in) :: Nyh
    real(wp), intent(inout), dimension(Nyh,*) :: Yh
    real(wp), intent(inout), dimension(*) :: Yh1
    real(wp), dimension(*) :: Ewt
    real(wp), intent(inout), dimension(*) :: Savf
    real(wp), intent(inout), dimension(*) :: Savx
    real(wp), intent(inout), dimension(*) :: Acor
    real(wp), dimension(*) :: Wm
    integer, dimension(*) :: Iwm
    procedure(ode_f) :: f
    external :: jac
    external :: psol

    real(wp) :: dcon, ddn, del, delp, dfnrm, drc, dsm, dup, exdn, exup, r, rh, rhdn, rhup, roc, stiff, told
    integer  :: i, iredo, j, jok, m, ncf, newq, nslow
    logical  :: converged  !! the corrector converged
    logical  :: failed     !! the corrector failed (or PJAC or SLVS did)

    me%dls1%kflag = 0
    told = me%dls1%tn
    ncf = 0
    me%dls1%ierpj = 0
    me%dls1%iersl = 0
    me%dls1%jcur = 0
    me%dls1%icf = 0
    delp = 0.0_wp

    if ( me%dls1%jstart>0 ) then
        ! a new step, continuing from the last one
    elseif ( me%dls1%jstart==-1 ) then
        !-----------------------------------------------------------------------
        !  Preliminaries needed when JSTART = -1.
        !  IPUP is set to MITER to force a matrix update.
        !  If an order increase is about to be considered (IALTH = 1),
        !  IALTH is reset to 2 to postpone consideration one more step.
        !  If the caller has changed METH, DCFODE is called to reset
        !  the coefficients of the method.
        !  If the caller has changed MAXORD to a value less than the current
        !  order NQ, NQ is reduced to MAXORD, and a new H chosen accordingly.
        !  If H is to be changed, YH must be rescaled.
        !  If H or METH is being changed, IALTH is reset to L = NQ + 1
        !  to prevent further changes in H for that many steps.
        !-----------------------------------------------------------------------
        me%dls1%ipup = me%dls1%miter
        me%dls1%lmax = me%dls1%maxord + 1
        if ( me%dls1%ialth==1 ) me%dls1%ialth = 2
        if ( me%dls1%meth/=me%dls1%meo ) then
            call dcfode(me%dls1%meth,me%dls1%elco,me%dls1%tesco)
            me%dls1%meo = me%dls1%meth
            if ( me%dls1%nq<=me%dls1%maxord ) then
                me%dls1%ialth = me%dls1%l
                call set_coefficients()
            endif
        endif
        if ( me%dls1%nq<=me%dls1%maxord ) then
            call new_h_from_caller()
        else
            ! reduce the order to MAXORD
            me%dls1%nq = me%dls1%maxord
            me%dls1%l = me%dls1%lmax
            call set_coefficients()
            ddn = dvnorm(me%dls1%n,Savf,Ewt)/me%dls1%tesco(1,me%dls1%l)
            exdn = 1.0_wp/me%dls1%l
            rhdn = 1.0_wp/(1.3_wp*ddn**exdn+0.0000013_wp)
            rh = min(rhdn,1.0_wp)
            iredo = 3
            if ( me%dls1%h==me%dls1%hold ) then
                rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
            else
                rh = min(rh,abs(me%dls1%h/me%dls1%hold))
                me%dls1%h = me%dls1%hold
            endif
            call rescale()
        endif
    elseif ( me%dls1%jstart==-2 ) then
        call new_h_from_caller()
    else
        ! the first step (JSTART = 0)
        !-----------------------------------------------------------------------
        !  On the first call, the order is set to 1, and other variables are
        !  initialized.  RMAX is the maximum ratio by which H can be increased
        !  in a single step.  It is initially 1.E4 to compensate for the small
        !  initial H, but then is normally equal to 10.  If a failure
        !  occurs (in corrector convergence or error test), RMAX is set to 2
        !  for the next increase.
        !-----------------------------------------------------------------------
        me%dls1%lmax = me%dls1%maxord + 1
        me%dls1%nq = 1
        me%dls1%l = 2
        me%dls1%ialth = 2
        me%dls1%rmax = 10000.0_wp
        me%dls1%rc = 0.0_wp
        me%dls1%el0 = 1.0_wp
        me%dls1%crate = 0.7_wp
        me%dls1%hold = me%dls1%h
        me%dls1%meo = me%dls1%meth
        me%dls1%nslp = 0
        me%dls%nslj = 0
        me%dls1%ipup = 0
        me%dls%newt = 0
        me%dls%stifr = 0.0_wp
        call dcfode(me%dls1%meth,me%dls1%elco,me%dls1%tesco)
        call set_coefficients()
    endif

    ATTEMPT: do   ! attempt a step with the current H and order
        !-----------------------------------------------------------------------
        !  This section computes the predicted values by effectively
        !  multiplying the YH array by the Pascal Triangle matrix.
        !  The flag IPUP is set according to whether matrix data is involved
        !  (NEWT .gt. 0 .and. JACFLG .ne. 0) or not, to trigger a call to DSETPK.
        !  IPUP is set to MITER when RC differs from 1 by more than CCMAX,
        !  and at least every MSBP steps, when JACFLG = 1.
        !  RC is the ratio of new to old values of the coefficient  H*EL(1).
        !-----------------------------------------------------------------------
        if ( me%dls%newt==0 .or. me%dlpk%jacflg==0 ) then
            drc = 0.0_wp
            me%dls1%ipup = 0
            me%dls1%crate = 0.7_wp
        else
            drc = abs(me%dls1%rc-1.0_wp)
            if ( drc>me%dls1%ccmax ) me%dls1%ipup = me%dls1%miter
            if ( me%dls1%nst>=me%dls1%nslp+me%dls1%msbp ) me%dls1%ipup = me%dls1%miter
        endif
        me%dls1%tn = me%dls1%tn + me%dls1%h
        call predict(+1)

        CORRECTOR: do
            !-----------------------------------------------------------------------
            !  Up to MAXCOR corrector iterations are taken.  A convergence test is
            !  made on the R.M.S. norm of each correction, weighted by the error
            !  weight vector EWT.  The sum of the corrections is accumulated in the
            !  vector ACOR(i).  The YH array is not altered in the corrector loop.
            !  Within the corrector loop, an estimated rate of convergence (ROC)
            !  and a stiffness ratio estimate (STIFF) are kept.  Corresponding
            !  global estimates are kept as CRATE and STIFR.
            !-----------------------------------------------------------------------
            m = 0
            me%dlpk%mnewt = 0
            stiff = 0.0_wp
            roc = 0.05_wp
            nslow = 0
            do i = 1, me%dls1%n
                Y(i) = Yh(i,1)
            enddo
            call me%call_ode_f(f, Neq,me%dls1%tn,Y,Savf)
            me%dls1%nfe = me%dls1%nfe + 1
            converged = .false.
            failed = .false.
            !-----------------------------------------------------------------------
            !  If indicated, DSETPK is called to update any matrix data needed,
            !  before starting the corrector iteration.
            !  JOK is set to indicate if the matrix data need not be recomputed.
            !  IPUP is set to 0 as an indicator that the matrix data is up to date.
            !-----------------------------------------------------------------------
            if ( me%dls%newt/=0 .and. me%dls1%ipup>0 ) then
                jok = 1
                if ( me%dls1%nst==0 .or. me%dls1%nst>me%dls%nslj+50 ) jok = -1
                if ( me%dls1%icf==1 .and. drc<0.2_wp ) jok = -1
                if ( me%dls1%icf==2 ) jok = -1
                if ( jok==-1 ) then
                    me%dls%nslj = me%dls1%nst
                    me%dls%njev = me%dls%njev + 1
                endif
                call dsetpk(me,Neq,Y,Yh1,Ewt,Acor,Savf,jok,Wm,Iwm,f,jac)
                me%dls1%ipup = 0
                me%dls1%rc = 1.0_wp
                drc = 0.0_wp
                me%dls1%nslp = me%dls1%nst
                me%dls1%crate = 0.7_wp
                failed = me%dls1%ierpj/=0
            endif
            if ( .not.failed ) then
                do i = 1, me%dls1%n
                    Acor(i) = 0.0_wp
                enddo
                ITERATION: do
                    if ( me%dls%newt/=0 ) then
                        !-----------------------------------------------------------------------
                        !  In the case of the Newton method, compute the corrector error,
                        !  and solve the linear system with that as right-hand side and
                        !  A as coefficient matrix.  The correction is in SAVX.
                        !  STIFF is set to the ratio of the norms of the residual and the
                        !  correction vector.
                        !-----------------------------------------------------------------------
                        do i = 1, me%dls1%n
                            Savx(i) = me%dls1%h*Savf(i) - (Yh(i,2)+Acor(i))
                        enddo
                        dfnrm = dvnorm(me%dls1%n,Savx,Ewt)
                        call dsolpk(me,Neq,Y,Savf,Savx,Ewt,Wm,Iwm,f,psol)
                        if ( me%dls1%iersl<0 ) then
                            failed = .true.
                            exit ITERATION
                        endif
                        if ( me%dls1%iersl>0 ) exit ITERATION
                        del = dvnorm(me%dls1%n,Savx,Ewt)
                        if ( del>1.0e-8_wp ) stiff = max(stiff,dfnrm/del)
                        do i = 1, me%dls1%n
                            Acor(i) = Acor(i) + Savx(i)
                            Y(i) = Yh(i,1) + me%dls1%el(1)*Acor(i)
                        enddo
                    else
                        !-----------------------------------------------------------------------
                        !  In the case of functional iteration, update Y directly from
                        !  the result of the last function evaluation, and STIFF is set
                        !  to 1.0.
                        !-----------------------------------------------------------------------
                        do i = 1, me%dls1%n
                            Savf(i) = me%dls1%h*Savf(i) - Yh(i,2)
                            Y(i) = Savf(i) - Acor(i)
                        enddo
                        del = dvnorm(me%dls1%n,Y,Ewt)
                        do i = 1, me%dls1%n
                            Y(i) = Yh(i,1) + me%dls1%el(1)*Savf(i)
                            Acor(i) = Savf(i)
                        enddo
                        stiff = 1.0_wp
                    endif
                    !-----------------------------------------------------------------------
                    !  Test for convergence.  If M .gt. 0, an estimate of the convergence
                    !  rate constant is made for the iteration switch, and is also used
                    !  in the convergence test.   If the iteration seems to be diverging or
                    !  converging at a slow rate (.gt. 0.8 more than once), it is stopped.
                    !-----------------------------------------------------------------------
                    if ( m/=0 ) then
                        roc = max(0.05_wp,del/delp)
                        me%dls1%crate = max(0.2_wp*me%dls1%crate,roc)
                    endif
                    dcon = del*min(1.0_wp,1.5_wp*me%dls1%crate)/me%dlpk%epcon
                    if ( dcon<=1.0_wp ) then
                        converged = .true.
                        exit ITERATION
                    endif
                    m = m + 1
                    if ( m==me%dls1%maxcor ) exit ITERATION
                    if ( .not.(m<2 .or. del<=2.0_wp*delp) ) exit ITERATION
                    if ( .not.(roc<=10.0_wp) ) exit ITERATION
                    if ( roc>0.8_wp ) nslow = nslow + 1
                    if ( .not.(nslow<2) ) exit ITERATION
                    me%dlpk%mnewt = m
                    delp = del
                    call me%call_ode_f(f, Neq,me%dls1%tn,Y,Savf)
                    me%dls1%nfe = me%dls1%nfe + 1
                enddo ITERATION
                if ( converged ) exit CORRECTOR
                ! the corrector did not converge: with functional iteration, switch
                ! to Newton iteration (except on the first step); with old
                ! preconditioner data, try again with new data
                if ( .not.failed ) then
                    me%dls1%icf = 1
                    if ( me%dls%newt==0 ) then
                        if ( me%dls1%nst/=0 .and. me%dls1%miter/=0 ) then
                            me%dls%newt = me%dls1%miter
                            me%dls%stifr = 1023.0_wp
                            me%dls1%ipup = me%dls1%miter
                            cycle CORRECTOR
                        endif
                    elseif ( me%dls1%jcur/=1 .and. me%dlpk%jacflg/=0 ) then
                        me%dls1%ipup = me%dls1%miter
                        cycle CORRECTOR
                    endif
                endif
            endif
            !-----------------------------------------------------------------------
            !  The corrector iteration failed to converge.
            !  If MITER .ne. 0 and the Jacobian is out of date, PJAC is called for
            !  the next try.  Otherwise the YH array is retracted to its values
            !  before prediction, and H is reduced, if possible.  If H cannot be
            !  reduced or MXNCF failures have occurred, exit with KFLAG = -2.
            !  (H is reduced by a factor of 2 here.)
            !-----------------------------------------------------------------------
            me%dls1%icf = 2
            ncf = ncf + 1
            me%dlpk%ncfn = me%dlpk%ncfn + 1
            me%dls1%rmax = 2.0_wp
            me%dls1%tn = told
            call predict(-1)
            if ( me%dls1%ierpj<0 .or. me%dls1%iersl<0 ) then
                me%dls1%kflag = -3
                exit ATTEMPT
            elseif ( abs(me%dls1%h)<=me%dls1%hmin*1.00001_wp ) then
                me%dls1%kflag = -2
                exit ATTEMPT
            elseif ( ncf==me%dls1%mxncf ) then
                me%dls1%kflag = -2
                exit ATTEMPT
            endif
            rh = 0.5_wp
            me%dls1%ipup = me%dls1%miter
            iredo = 1
            rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
            call rescale()
            cycle ATTEMPT
        enddo CORRECTOR

        !-----------------------------------------------------------------------
        !  The corrector has converged.  JCUR is set to 0
        !  to signal that the Jacobian involved may need updating later.
        !  The stiffness ratio STIFR is updated using the latest STIFF value.
        !  The local error test is made.
        !-----------------------------------------------------------------------
        me%dls1%jcur = 0
        if ( me%dls%newt>0 ) me%dls%stifr = 0.5_wp*(me%dls%stifr+stiff)
        if ( m==0 ) dsm = del/me%dls1%tesco(2,me%dls1%nq)
        if ( m>0 ) dsm = dvnorm(me%dls1%n,Acor,Ewt)/me%dls1%tesco(2,me%dls1%nq)
        if ( dsm>1.0_wp ) then
            !-----------------------------------------------------------------------
            !  The error test failed.  KFLAG keeps track of multiple failures.
            !  Restore TN and the YH array to their previous values, and prepare
            !  to try the step again.  Compute the optimum step size for this or
            !  one lower order.  After 2 or more failures, H is forced to decrease
            !  by a factor of 0.2 or less.
            !-----------------------------------------------------------------------
            me%dls1%kflag = me%dls1%kflag - 1
            me%dls1%tn = told
            call predict(-1)
            me%dls1%rmax = 2.0_wp
            if ( abs(me%dls1%h)<=me%dls1%hmin*1.00001_wp ) then
                me%dls1%kflag = -1
                exit ATTEMPT
            elseif ( me%dls1%kflag<=-3 ) then
                !-----------------------------------------------------------------------
                !  Control reaches this section if 3 or more failures have occured.
                !  If 10 failures have occurred, exit with KFLAG = -1.
                !  It is assumed that the derivatives that have accumulated in the
                !  YH array have errors of the wrong order.  Hence the first
                !  derivative is recomputed, and the order is set to 1.  Then
                !  H is reduced by a factor of 10, and the step is retried,
                !  until it succeeds or H reaches HMIN.
                !-----------------------------------------------------------------------
                if ( me%dls1%kflag==-10 ) then
                    me%dls1%kflag = -1
                    exit ATTEMPT
                endif
                rh = 0.1_wp
                rh = max(me%dls1%hmin/abs(me%dls1%h),rh)
                me%dls1%h = me%dls1%h*rh
                do i = 1, me%dls1%n
                    Y(i) = Yh(i,1)
                enddo
                call me%call_ode_f(f, Neq,me%dls1%tn,Y,Savf)
                me%dls1%nfe = me%dls1%nfe + 1
                do i = 1, me%dls1%n
                    Yh(i,2) = me%dls1%h*Savf(i)
                enddo
                me%dls1%ipup = me%dls1%miter
                me%dls1%ialth = 5
                if ( me%dls1%nq/=1 ) then
                    me%dls1%nq = 1
                    me%dls1%l = 2
                    call set_coefficients()
                endif
                cycle ATTEMPT
            endif
            iredo = 2
            rhup = 0.0_wp
        else
            !-----------------------------------------------------------------------
            !  After a successful step, update the YH array.
            !  Consider changing H if IALTH = 1.  Otherwise decrease IALTH by 1.
            !  If IALTH is then 1 and NQ .lt. MAXORD, then ACOR is saved for
            !  use in a possible order increase on the next step.
            !  If a change in H is considered, an increase or decrease in order
            !  by one is considered also.  A change in H is made only if it is by a
            !  factor of at least 1.1.  If not, IALTH is set to 3 to prevent
            !  testing for that many steps.
            !-----------------------------------------------------------------------
            me%dls1%kflag = 0
            iredo = 0
            me%dls1%nst = me%dls1%nst + 1
            ! if Newton iteration is being done and STIFR is less than 1.5,
            ! switch to functional iteration
            if ( me%dls%newt==0 ) me%dls%nsfi = me%dls%nsfi + 1
            if ( me%dls%newt>0 .and. me%dls%stifr<1.5_wp ) me%dls%newt = 0
            me%dls1%hu = me%dls1%h
            me%dls1%nqu = me%dls1%nq
            do j = 1, me%dls1%l
                do i = 1, me%dls1%n
                    Yh(i,j) = Yh(i,j) + me%dls1%el(j)*Acor(i)
                enddo
            enddo
            me%dls1%ialth = me%dls1%ialth - 1
            if ( me%dls1%ialth/=0 ) then
                if ( me%dls1%ialth<=1 ) then
                    if ( me%dls1%l/=me%dls1%lmax ) then
                        do i = 1, me%dls1%n
                            Yh(i,me%dls1%lmax) = Acor(i)
                        enddo
                    endif
                endif
                call finish()
                return
            endif
            ! RHUP is computed for an order increase, if allowed
            rhup = 0.0_wp
            if ( me%dls1%l/=me%dls1%lmax ) then
                do i = 1, me%dls1%n
                    Savf(i) = Acor(i) - Yh(i,me%dls1%lmax)
                enddo
                dup = dvnorm(me%dls1%n,Savf,Ewt)/me%dls1%tesco(3,me%dls1%nq)
                exup = 1.0_wp/(me%dls1%l+1)
                rhup = 1.0_wp/(1.4_wp*dup**exup+0.0000014_wp)
            endif
        endif

        !-----------------------------------------------------------------------
        !  Regardless of the success or failure of the step, factors
        !  RHDN, RHSM, and RHUP are computed, by which H could be multiplied
        !  at order NQ - 1, order NQ, or order NQ + 1, respectively.
        !  The largest of these is determined and the new order chosen
        !  accordingly.  If the order is to be increased, we compute one
        !  additional scaled derivative.
        !-----------------------------------------------------------------------
        if ( .not.new_order_and_step() ) then
            call finish()
            return
        endif
        if ( iredo==0 ) then   ! (after a successful step)
            me%dls1%rmax = 10.0_wp
            call finish()
            return
        endif
    enddo ATTEMPT

    ! failure exit (KFLAG < 0)
    me%dls1%hold = me%dls1%h
    me%dls1%jstart = 1

contains

    subroutine set_coefficients()
        !! set the EL vector and related constants for the order NQ
        !! (whenever NQ is changed, or at the start of the problem)
        integer :: i
        do i = 1, me%dls1%l
            me%dls1%el(i) = me%dls1%elco(i,me%dls1%nq)
        enddo
        me%dls1%nqnyh = me%dls1%nq*Nyh
        me%dls1%rc = me%dls1%rc*me%dls1%el(1)/me%dls1%el0
        me%dls1%el0 = me%dls1%el(1)
        me%dls1%conit = 0.5_wp/(me%dls1%nq+2)
        me%dlpk%epcon = me%dls1%conit*me%dls1%tesco(2,me%dls1%nq)
    end subroutine set_coefficients

    subroutine new_h_from_caller()
        !! the caller has changed H: rescale YH to it
        if ( me%dls1%h/=me%dls1%hold ) then
            rh = me%dls1%h/me%dls1%hold
            me%dls1%h = me%dls1%hold
            iredo = 3
            call rescale()
        endif
    end subroutine new_h_from_caller

    subroutine rescale()
        !! If H is being changed, the H ratio RH is checked against
        !! RMAX, HMIN, and HMXI, and the YH array rescaled.  IALTH is set to
        !! L = NQ + 1 to prevent a change of H for that many steps, unless
        !! forced by a convergence or error test failure.
        integer :: i, j
        rh = min(rh,me%dls1%rmax)
        rh = rh/max(1.0_wp,abs(me%dls1%h)*me%dls1%hmxi*rh)
        r = 1.0_wp
        do j = 2, me%dls1%l
            r = r*rh
            do i = 1, me%dls1%n
                Yh(i,j) = Yh(i,j)*r
            enddo
        enddo
        me%dls1%h = me%dls1%h*rh
        me%dls1%rc = me%dls1%rc*rh
        me%dls1%ialth = me%dls1%l
    end subroutine rescale

    subroutine predict(sgn)
        !! multiply YH by the Pascal triangle matrix (sgn = +1: predict),
        !! or by its inverse (sgn = -1: undo the prediction)
        integer, intent(in) :: sgn
        integer :: i, i1, jb
        i1 = me%dls1%nqnyh + 1
        do jb = 1, me%dls1%nq
            i1 = i1 - Nyh
            if ( sgn>0 ) then
                do i = i1, me%dls1%nqnyh
                    Yh1(i) = Yh1(i) + Yh1(i+Nyh)
                enddo
            else
                do i = i1, me%dls1%nqnyh
                    Yh1(i) = Yh1(i) - Yh1(i+Nyh)
                enddo
            endif
        enddo
    end subroutine predict

    logical function new_order_and_step() result(retry)
        !! Choose the new order and step size from RHSM, RHUP, RHDN.
        !! Returns .false. if H is not to be changed (the step is finished),
        !! and .true. if YH was rescaled to a new H (and maybe order);
        !! then the step is retried after a failure (IREDO /= 0).
        real(wp) :: exsm, rhsm
        integer :: i
        exsm = 1.0_wp/me%dls1%l
        rhsm = 1.0_wp/(1.2_wp*dsm**exsm+0.0000012_wp)
        rhdn = 0.0_wp
        if ( me%dls1%nq/=1 ) then
            ddn = dvnorm(me%dls1%n,Yh(1,me%dls1%l),Ewt)/me%dls1%tesco(1,me%dls1%nq)
            exdn = 1.0_wp/me%dls1%nq
            rhdn = 1.0_wp/(1.3_wp*ddn**exdn+0.0000013_wp)
        endif
        if ( rhsm>=rhup .and. rhsm>=rhdn ) then
            ! the same order
            newq = me%dls1%nq
            rh = rhsm
        elseif ( .not.(rhsm>=rhup) .and. rhup>rhdn ) then
            ! one order higher: only if H can be increased by at least 1.1
            newq = me%dls1%l
            rh = rhup
            if ( rh<1.1_wp ) then
                me%dls1%ialth = 3
                retry = .false.
                return
            endif
            r = me%dls1%el(me%dls1%l)/me%dls1%l
            do i = 1, me%dls1%n
                Yh(i,newq+1) = Acor(i)*r
            enddo
            call new_order()
            retry = .true.
            return
        else
            ! one order lower
            newq = me%dls1%nq - 1
            rh = rhdn
            if ( me%dls1%kflag<0 .and. rh>1.0_wp ) rh = 1.0_wp
        endif
        ! (same order, or one lower:) change H only if by a factor of at least
        ! 1.1 after a success; after two failures, by at most 0.2
        if ( (me%dls1%kflag==0) .and. (rh<1.1_wp) ) then
            me%dls1%ialth = 3
            retry = .false.
            return
        endif
        if ( me%dls1%kflag<=-2 ) rh = min(rh,0.2_wp)
        if ( newq==me%dls1%nq ) then
            rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
            call rescale()
        else
            call new_order()
        endif
        retry = .true.
    end function new_order_and_step

    subroutine new_order()
        !! change to the order NEWQ, and rescale YH for the new H
        me%dls1%nq = newq
        me%dls1%l = me%dls1%nq + 1
        call set_coefficients()
        rh = max(rh,me%dls1%hmin/abs(me%dls1%h))
        call rescale()
    end subroutine new_order

    subroutine finish()
        !! successful return: ACOR is scaled by 1/TESCO(2,NQU) for the
        !! error estimate
        integer :: i
        r = 1.0_wp/me%dls1%tesco(2,me%dls1%nqu)
        do i = 1, me%dls1%n
            Acor(i) = Acor(i)*r
        enddo
        me%dls1%hold = me%dls1%h
        me%dls1%jstart = 1
    end subroutine finish

end subroutine dstoka

end module odepack_core
