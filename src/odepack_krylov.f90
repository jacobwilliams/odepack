!> The Krylov linear solvers used by DLSODPK and DLSODKR.
module odepack_krylov
use odepack_kinds, only: wp
use odepack_interfaces
use odepack_state
use odepack_norms
use odepack_linalg
implicit none
private
public :: dpcg
public :: dpcgs
public :: dspigmr
public :: dspiom
public :: dusol
contains
!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine computes the product
!!
!!              w = (I - hl0*df/dy)*p
!!
!! This is computed by a call to F and a difference quotient.
!!
!!### On entry
!!
!!   NEQ
!!
!!   : problem size, passed to F and PSOL (NEQ(1) = N).
!!
!!   Y
!!
!!   : array containing current dependent variable vector.
!!
!!   SAVF
!!
!!   : array containing current value of f(t,y).
!!
!!   P
!!
!!   : real array of length N.
!!
!!   WGHT
!!
!!   : array of length N containing scale factors.
!!   1/WGHT(i) are the diagonal elements of the matrix D.
!!
!!   WK
!!
!!   : work array of length N.
!!
!!### On return
!!
!!   W
!!
!!   : array of length N containing desired
!!   matrix-vector product.
!!
!! In addition, this routine uses the Common variables TN, N, NFE.
!
!-----------------------------------------------------------------------
recursive subroutine datp(me,Neq,Y,Savf,P,Wght,Hl0,Wk,f,W)

    class(odepack_class), intent(inout) :: me   !! the solver state
    integer                     :: Neq(*)
    real(wp)               :: Y(*)
    real(wp),intent(in)    :: Savf(*)
    real(wp), intent(in) :: P(*)
    real(wp), intent(in) :: Wght(*)
    real(wp),intent(in)    :: Hl0
    real(wp)               :: Wk(*)
    procedure(ode_f) :: f
    real(wp),intent(inout) :: W(*)

    real(wp) :: fac, pnrm, rpnrm
    integer :: i

    pnrm = dvnorm(me%dls1%n,P,Wght)
    rpnrm = 1.0_wp/pnrm
    !X!call dcopy(dls1%n,Y,1,W,1)
    W(1:me%dls1%n) = Y(1:me%dls1%n)!X!

    do i = 1, me%dls1%n
        Y(i) = W(i) + P(i)*rpnrm
    enddo

    call me%call_ode_f(f, Neq,me%dls1%tn,Y,Wk)

    me%dls1%nfe = me%dls1%nfe + 1
    !X!call dcopy(dls1%n,W,1,Y,1)
    Y(1:me%dls1%n) = W(1:me%dls1%n)!X!
    fac = Hl0*pnrm

    do i = 1, me%dls1%n
        W(i) = P(i) - fac*(Wk(i)-Savf(i))
    enddo

end subroutine datp

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine computes the product
!!
!!      (D-inverse)*(P1-inverse)*(I - hl0*df/dy)*(P2-inverse)*(D*v)
!!
!! where D is a diagonal scaling matrix, and P1 and P2 are the
!! left and right preconditioning matrices, respectively.
!!
!! v is assumed to have WRMS norm equal to 1.
!! The product is stored in z.  This is computed by a
!! difference quotient, a call to F, and two calls to PSOL.
!!
!!### On entry
!!
!! NEQ
!!
!! : problem size, passed to F and PSOL (NEQ(1) = N).
!!
!! Y
!!
!! : array containing current dependent variable vector.
!!
!! SAVF
!!
!! : array containing current value of f(t,y).
!!
!! V
!!
!! : real array of length N (can be the same array as Z).
!!
!! WGHT
!!
!! : array of length N containing scale factors.
!! 1/WGHT(i) are the diagonal elements of the matrix D.
!!
!! FTEM
!!
!! : work array of length N.
!!
!! VTEM
!!
!! : work array of length N used to store the
!! unscaled version of V.
!!
!! WP
!!
!! : real work array used by preconditioner PSOL.
!!
!! IWP
!!
!! : integer work array used by preconditioner PSOL.
!!
!! HL0
!!
!! : current value of (step size h) * (coefficient l0).
!!
!! JPRE
!!
!! : preconditioner type flag.
!!
!!### On return
!!
!! Z
!!
!! : array of length N containing desired scaled
!! matrix-vector product.
!!
!! IER
!!
!! : error flag from PSOL.
!!
!! NPSL
!!
!! : the number of calls to PSOL.
!!
!! In addition, this routine uses the Common variables TN, N, NFE.
!-----------------------------------------------------------------------
recursive subroutine datv(me,Neq,Y,Savf,V,Wght,Ftem,f,psol,Z,Vtem,wpre,Iwp,Hl0,Jpre,Ier,Npsl)

    class(odepack_class), intent(inout) :: me   !! the solver state
    integer                     :: Neq(*)
    real(wp)               :: Y(*)
    real(wp)               :: Savf(*)
    real(wp),intent(in)    :: V(*)
    real(wp),intent(in)    :: Wght(*)
    real(wp)               :: Ftem(*)
    procedure(ode_f) :: f
    procedure(krylov_psol) :: psol
    real(wp),intent(inout) :: Z(*)
    real(wp),intent(inout) :: Vtem(*)
    real(wp),intent(inout) :: wpre(*)
    integer                     :: Iwp(*)
    real(wp)               :: Hl0
    integer, intent(inout)      :: Jpre
    integer, intent(inout)      :: Ier
    integer, intent(inout)      :: Npsl

    real(wp) :: fac, rnorm, tempn
    integer :: i

    !  Set VTEM = D * V.
    do i = 1, me%dls1%n
        Vtem(i) = V(i)/Wght(i)
    enddo

    Ier = 0

    if ( Jpre>=2 ) then

        !  JPRE = 2 or 3.  Apply inverse of right preconditioner to VTEM.
        call me%call_krylov_psol(psol, Neq,me%dls1%tn,Y,Savf,Ftem,Hl0,wpre,Iwp,Vtem,2,Ier)
        Npsl = Npsl + 1

        if ( Ier/=0 ) return

        !  Calculate L-2 norm of (D-inverse) * VTEM.
        do i = 1, me%dls1%n
            Z(i) = Vtem(i)*Wght(i)
        enddo

        tempn = dnrm2(me%dls1%n,Z,1)
        rnorm = 1.0_wp/tempn

        !  Save Y in Z and increment Y by VTEM/norm.
        !X!call dcopy(dls1%n,Y,1,Z,1)
        Z(1:me%dls1%n) = Y(1:me%dls1%n)!X!

        do i = 1, me%dls1%n
            Y(i) = Z(i) + Vtem(i)*rnorm
        enddo

        fac = Hl0*tempn
    else

        !  JPRE = 0 or 1.  Save Y in Z and increment Y by VTEM.
        !X!call dcopy(dls1%n,Y,1,Z,1)
        Z(1:me%dls1%n) = Y(1:me%dls1%n)!X!

        do i = 1, me%dls1%n
            Y(i) = Z(i) + Vtem(i)
        enddo

        fac = Hl0
    endif

    !  For all JPRE, call F with incremented Y argument, and restore Y.
    call me%call_ode_f(f, Neq,me%dls1%tn,Y,Ftem)
    me%dls1%nfe = me%dls1%nfe + 1
    !X!call dcopy(dls1%n,Z,1,Y,1)
    Y(1:me%dls1%n) = Z(1:me%dls1%n)!X!

    !  Set Z = (identity - hl0*Jacobian) * VTEM, using difference quotient.
    do i = 1, me%dls1%n
        Z(i) = Ftem(i) - Savf(i)
    enddo
    do i = 1, me%dls1%n
        Z(i) = Vtem(i) - fac*Z(i)
    enddo

    !  Apply inverse of left preconditioner to Z, if nontrivial.
    if ( Jpre/=0 .and. Jpre/=2 ) then
        call me%call_krylov_psol(psol, Neq,me%dls1%tn,Y,Savf,Ftem,Hl0,wpre,Iwp,Z,1,Ier)
        Npsl = Npsl + 1
        if ( Ier/=0 ) return
    endif

    !  Apply D-inverse to Z and return.
    do i = 1, me%dls1%n
        Z(i) = Z(i)*Wght(i)
    enddo

end subroutine datv

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine orthogonalizes the vector VNEW against the previous
!! KMP vectors in the V array.  It uses a modified Gram-Schmidt
!! orthogonalization procedure with conditional reorthogonalization.
!! This is the version of 28 may 1986.
!!
!!### On entry
!!
!! VNEW
!!
!! : the vector of length N containing a scaled product
!! of the Jacobian and the vector V(*,LL).
!!
!! V
!!
!! : the N x l array containing the previous LL
!! orthogonal vectors v(*,1) to v(*,LL).
!!
!! HES
!!
!! : an LL x LL upper Hessenberg matrix containing,
!! in HES(i,k), k.lt.LL, scaled inner products of
!! A*V(*,k) and V(*,i).
!!
!! LDHES
!!
!! : the leading dimension of the HES array.
!!
!! N
!!
!! : the order of the matrix A, and the length of VNEW.
!!
!! LL
!!
!! : the current order of the matrix HES.
!!
!! KMP
!!
!! : the number of previous vectors the new vector VNEW
!! must be made orthogonal to (KMP .le. MAXL).
!!
!!
!!### On return
!!
!! VNEW
!!
!! : the new vector orthogonal to V(*,i0) to V(*,LL),
!! where i0 = MAX(1, LL-KMP+1).
!!
!! HES
!!
!! : upper Hessenberg matrix with column LL filled in with
!! scaled inner products of A*V(*,LL) and V(*,i).
!!
!! SNORMW
!!
!! : L-2 norm of VNEW.
!!
!-----------------------------------------------------------------------
recursive subroutine dorthog(Vnew,V,Hes,N,Ll,Ldhes,Kmp,Snormw)

    real(wp), intent(inout) :: Vnew(*)
    integer, intent(in) :: N
    real(wp), intent(in) :: V(N,*)
    integer,intent(in)          :: Ldhes
    real(wp),intent(inout) :: Hes(Ldhes,*)
    integer,intent(in)          :: Ll
    integer,intent(in)          :: Kmp
    real(wp),intent(inout) :: Snormw

    real(wp) :: arg, sumdsq, tem, vnrm
    integer       :: i, i0

    !  Get norm of unaltered VNEW for later use. ----------------------------
    vnrm = dnrm2(N,Vnew,1)
    !-----------------------------------------------------------------------
    !  Do modified Gram-Schmidt on VNEW = A*v(LL).
    !  Scaled inner products give new column of HES.
    !  Projections of earlier vectors are subtracted from VNEW.
    !-----------------------------------------------------------------------
    i0 = max(1,Ll-Kmp+1)
    do i = i0 , Ll
        Hes(i,Ll) = ddot(N,V(1,i),1,Vnew,1)
        tem = -Hes(i,Ll)
        call daxpy(N,tem,V(1,i),1,Vnew,1)
    enddo
    !-----------------------------------------------------------------------
    !  Compute SNORMW = norm of VNEW.
    !  If VNEW is small compared to its input value (in norm), then
    !  reorthogonalize VNEW to V(*,1) through V(*,LL).
    !  Correct if relative correction exceeds 1000*(unit roundoff).
    !  finally, correct SNORMW using the dot products involved.
    !-----------------------------------------------------------------------
    Snormw = dnrm2(N,Vnew,1)
    if ( vnrm+0.001_wp*Snormw/=vnrm ) return
    sumdsq = 0.0_wp
    do i = i0 , Ll
        tem = -ddot(N,V(1,i),1,Vnew,1)
        if ( Hes(i,Ll)+0.001_wp*tem/=Hes(i,Ll) ) then
            Hes(i,Ll) = Hes(i,Ll) - tem
            call daxpy(N,tem,V(1,i),1,Vnew,1)
            sumdsq = sumdsq + tem**2
        endif
    enddo
    if ( sumdsq==0.0_wp ) return
    arg = max(0.0_wp,Snormw**2-sumdsq)
    Snormw = sqrt(arg)

end subroutine dorthog

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### DESCRIPTION
!!   This routine is a modification of the LINPACK routine DGEFA and
!!   performs an LU decomposition of an upper Hessenberg matrix A.
!!   There are two options available:
!!
!!          (1)  performing a fresh factorization
!!          (2)  updating the LU factors by adding a row and a
!!               column to the matrix A.
!!
!!   DHEFA factors an upper Hessenberg matrix by elimination.
!!
!!### ON ENTRY
!!
!!   A
!!
!!   : the matrix to be factored.
!!
!!   LDA
!!
!!   : the leading dimension of the array  A .
!!
!!   N
!!
!!   : the order of the matrix  A .
!!
!!   JOB
!!
!!       JOB = 1    means that a fresh factorization of the
!!                  matrix A is desired.
!!       JOB .ge. 2 means that the current factorization of A
!!                  will be updated by the addition of a row
!!                  and a column.
!!
!!### ON RETURN
!!
!!   A
!!
!!   : an upper triangular matrix and the multipliers
!!     which were used to obtain it.
!!
!!     The factorization can be written  A = L*U  where
!!     L is a product of permutation and unit lower
!!     triangular matrices and U is upper triangular.
!!
!!   IPVT
!!
!!   : an integer vector of pivot indices.
!!
!!   INFO
!!
!!            = 0  normal value.
!!            = k  if  U(k,k) .eq. 0.0 .  This is not an error
!!                 condition for this subroutine, but it does
!!                 indicate that DHESL will divide by zero if called.
!!
!-----------------------------------------------------------------------
!      Modification of LINPACK, by Peter Brown, LLNL.
!      Written 7/20/83.  This version dated 6/20/2001.
!
!      BLAS called: DAXPY, IDAMAX
!-----------------------------------------------------------------------
recursive subroutine dhefa(A,Lda,N,Ipvt,Info,Job)
    !
    integer , intent(in)          :: Lda
    real(wp) , intent(inout) :: A(Lda,*)
    integer , intent(in)          :: N
    integer , intent(inout)       :: Ipvt(*)
    integer , intent(out)         :: Info
    integer , intent(in)          :: Job
    !
    integer :: j , k , km1 , kp1 , l , nm1
    real(wp) :: t
    !
    if ( Job>1 ) then
        !
        !  The old factorization of A will be updated.  A row and a column
        !  has been added to the matrix A.
        !  N-1 is now the old order of the matrix.
        !
        nm1 = N - 1
        !
        !  Perform row interchanges on the elements of the new column, and
        !  perform elimination operations on the elements using the multipliers.
        !
        if ( nm1>1 ) then
            do k = 2 , nm1
                km1 = k - 1
                l = Ipvt(km1)
                t = A(l,N)
                if ( l/=km1 ) then
                    A(l,N) = A(km1,N)
                    A(km1,N) = t
                endif
                A(k,N) = A(k,N) + A(k,km1)*t
            enddo
        endif
        !
        !  Complete update of factorization by decomposing last 2x2 block.
        !
        Info = 0
        !
        !         Find L = pivot index
        !
        l = idamax(2,A(nm1,nm1),1) + nm1 - 1
        Ipvt(nm1) = l
        !
        !         Zero pivot implies this column already triangularized
        !
        if ( A(l,nm1)==0.0_wp ) then
            Info = nm1
        else
            !
            !            Interchange if necessary
            !
            if ( l/=nm1 ) then
                t = A(l,nm1)
                A(l,nm1) = A(nm1,nm1)
                A(nm1,nm1) = t
            endif
            !
            !            Compute multipliers
            !
            t = -1.0_wp/A(nm1,nm1)
            A(N,nm1) = A(N,nm1)*t
            !
            !            Row elimination with column indexing
            !
            t = A(l,N)
            if ( l/=nm1 ) then
                A(l,N) = A(nm1,N)
                A(nm1,N) = t
            endif
            A(N,N) = A(N,N) + t*A(N,nm1)
        endif
        Ipvt(N) = N
        if ( A(N,N)==0.0_wp ) Info = N
    else
        !
        !  A new facorization is desired.  This is essentially the LINPACK
        !  code with the exception that we know there is only one nonzero
        !  element below the main diagonal.
        !
        !      Gaussian elimination with partial pivoting
        !
        Info = 0
        nm1 = N - 1
        if ( nm1>=1 ) then
            do k = 1 , nm1
                kp1 = k + 1
                !
                !         Find L = pivot index
                !
                l = idamax(2,A(k,k),1) + k - 1
                Ipvt(k) = l
                !
                !         Zero pivot implies this column already triangularized
                !
                if ( A(l,k)==0.0_wp ) then
                    Info = k
                else
                    !
                    !            Interchange if necessary
                    !
                    if ( l/=k ) then
                        t = A(l,k)
                        A(l,k) = A(k,k)
                        A(k,k) = t
                    endif
                    !
                    !            Compute multipliers
                    !
                    t = -1.0_wp/A(k,k)
                    A(k+1,k) = A(k+1,k)*t
                    !
                    !            Row elimination with column indexing
                    !
                    do j = kp1 , N
                        t = A(l,j)
                        if ( l/=k ) then
                            A(l,j) = A(k,j)
                            A(k,j) = t
                        endif
                        call daxpy(N-k,t,A(k+1,k),1,A(k+1,j),1)
                    enddo
                endif
            enddo
        endif
        Ipvt(N) = N
        if ( A(N,N)==0.0_wp ) Info = N
        return
    endif
end subroutine dhefa

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!   This is essentially the LINPACK routine DGESL except for changes
!!   due to the fact that A is an upper Hessenberg matrix.
!!
!!   DHESL solves the real system A * x = b
!!   using the factors computed by DHEFA.
!!
!!### On entry
!!
!!        A       DOUBLE PRECISION(LDA, N)
!!                the output from DHEFA.
!!
!!        LDA     INTEGER
!!                the leading dimension of the array  A .
!!
!!        N       INTEGER
!!                the order of the matrix  A .
!!
!!        IPVT    INTEGER(N)
!!                the pivot vector from DHEFA.
!!
!!        B       DOUBLE PRECISION(N)
!!                the right hand side vector.
!!
!!### On return
!!
!!        B       the solution vector  x .
!!
!-----------------------------------------------------------------------
!    Modification of LINPACK, by Peter Brown, LLNL.
!    Written 7/20/83.  This version dated 6/20/01.
!
!    BLAS called: DAXPY
!-----------------------------------------------------------------------
recursive subroutine dhesl(A,Lda,N,Ipvt,B)
    !
    integer,intent(in)           :: Lda
    real(wp), intent(in) :: A(Lda,*)
    integer,intent(in)           :: N
    integer,intent(in)           :: Ipvt(*)
    real(wp),intent(inout)  :: B(*)
    !
    integer :: k , kb , l , nm1
    real(wp) :: t
    !
    !
    nm1 = N - 1
    !
    !         Solve  A * x = b
    !         First solve  L*y = b
    !
    if ( nm1>=1 ) then
        do k = 1 , nm1
            l = Ipvt(k)
            t = B(l)
            if ( l/=k ) then
                B(l) = B(k)
                B(k) = t
            endif
            B(k+1) = B(k+1) + t*A(k+1,k)
        enddo
    endif
    !
    !         Now solve  U*x = y
    !
    do kb = 1 , N
        k = N + 1 - kb
        B(k) = B(k)/A(k,k)
        t = -B(k)
        call daxpy(k-1,t,A(1,k),1,B(1),1)
    enddo
end subroutine dhesl

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!   This routine performs a QR decomposition of an upper
!!   Hessenberg matrix A.  There are two options available:
!!
!!          (1)  performing a fresh decomposition
!!          (2)  updating the QR factors by adding a row and a
!!               column to the matrix A.
!!
!!   DHEQR decomposes an upper Hessenberg matrix by using Givens
!!   rotations.
!!
!!### On entry
!!
!!        A       DOUBLE PRECISION(LDA, N)
!!                the matrix to be decomposed.
!!
!!        LDA     INTEGER
!!                the leading dimension of the array  A .
!!
!!        N       INTEGER
!!                A is an (N+1) by N Hessenberg matrix.
!!
!!        IJOB    INTEGER
!!                = 1     means that a fresh decomposition of the
!!                        matrix A is desired.
!!                .ge. 2  means that the current decomposition of A
!!                        will be updated by the addition of a row
!!                        and a column.
!!### On return
!!
!!        A       the upper triangular matrix R.
!!                The factorization can be written Q*A = R, where
!!                Q is a product of Givens rotations and R is upper
!!                triangular.
!!
!!        Q       DOUBLE PRECISION(2*N)
!!                the factors c and s of each Givens rotation used
!!                in decomposing A.
!!
!!        INFO    INTEGER
!!                = 0  normal value.
!!                = k  if  A(k,k) .eq. 0.0 .  This is not an error
!!                     condition for this subroutine, but it does
!!                     indicate that DHELS will divide by zero
!!                     if called.
!!
!-----------------------------------------------------------------------
!    Modification of LINPACK, by Peter Brown, LLNL.
!    Written 1/13/86.  This version dated 6/20/01.
!-----------------------------------------------------------------------
recursive subroutine dheqr(A,Lda,N,Q,Info,Ijob)
    !
    integer,intent(in)          :: Lda
    real(wp),intent(inout) :: A(Lda,*)
    integer,intent(in)          :: N
    real(wp),intent(inout) :: Q(*)
    integer,intent(out)         :: Info
    integer,intent(in)          :: Ijob
    !
    real(wp) :: c , s , t , t1 , t2
    integer :: i , iq , j , k , km1 , kp1 , nm1
    !
    if ( Ijob>1 ) then
        !
        !  The old factorization of A will be updated.  A row and a column
        !  has been added to the matrix A.
        !  N by N-1 is now the old size of the matrix.
        !
        nm1 = N - 1
        !
        !  Multiply the new column by the N previous Givens rotations.
        !
        do k = 1 , nm1
            i = 2*(k-1) + 1
            t1 = A(k,N)
            t2 = A(k+1,N)
            c = Q(i)
            s = Q(i+1)
            A(k,N) = c*t1 - s*t2
            A(k+1,N) = s*t1 + c*t2
        enddo
        !
        !  Complete update of decomposition by forming last Givens rotation,
        !  and multiplying it times the column vector (A(N,N), A(N+1,N)).
        !
        Info = 0
        t1 = A(N,N)
        t2 = A(N+1,N)
        if ( t2==0.0_wp ) then
            c = 1.0_wp
            s = 0.0_wp
        elseif ( abs(t2)<abs(t1) ) then
            t = t2/t1
            c = 1.0_wp/sqrt(1.0_wp+t*t)
            s = -c*t
        else
            t = t1/t2
            s = -1.0_wp/sqrt(1.0_wp+t*t)
            c = -s*t
        endif
        iq = 2*N - 1
        Q(iq) = c
        Q(iq+1) = s
        A(N,N) = c*t1 - s*t2
        if ( A(N,N)==0.0_wp ) Info = N
    else
        !
        !  A new facorization is desired.
        !
        !      QR decomposition without pivoting
        !
        Info = 0
        do k = 1 , N
            km1 = k - 1
            kp1 = k + 1
            !
            !            Compute kth column of R.
            !            First, multiply the kth column of A by the previous
            !            k-1 Givens rotations.
            !
            if ( km1>=1 ) then
                do j = 1 , km1
                    i = 2*(j-1) + 1
                    t1 = A(j,k)
                    t2 = A(j+1,k)
                    c = Q(i)
                    s = Q(i+1)
                    A(j,k) = c*t1 - s*t2
                    A(j+1,k) = s*t1 + c*t2
                enddo
            endif
            !
            !            Compute Givens components c and s
            !
            iq = 2*km1 + 1
            t1 = A(k,k)
            t2 = A(kp1,k)
            if ( t2==0.0_wp ) then
                c = 1.0_wp
                s = 0.0_wp
            elseif ( abs(t2)<abs(t1) ) then
                t = t2/t1
                c = 1.0_wp/sqrt(1.0_wp+t*t)
                s = -c*t
            else
                t = t1/t2
                s = -1.0_wp/sqrt(1.0_wp+t*t)
                c = -s*t
            endif
            Q(iq) = c
            Q(iq+1) = s
            A(k,k) = c*t1 - s*t2
            if ( A(k,k)==0.0_wp ) Info = k
        enddo
        return
    endif
end subroutine dheqr

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This is part of the LINPACK routine DGESL with changes
!! due to the fact that A is an upper Hessenberg matrix.
!!
!! DHELS solves the least squares problem
!!
!!           min (b-A*x, b-A*x)
!!
!!     using the factors computed by DHEQR.
!!
!!### On entry
!!
!!        A       DOUBLE PRECISION(LDA, N)
!!                the output from DHEQR which contains the upper
!!                triangular factor R in the QR decomposition of A.
!!
!!        LDA     INTEGER
!!                the leading dimension of the array  A .
!!
!!        N       INTEGER
!!                A is originally an (N+1) by N matrix.
!!
!!        Q       DOUBLE PRECISION(2*N)
!!                The coefficients of the N givens rotations
!!                used in the QR factorization of A.
!!
!!        B       DOUBLE PRECISION(N+1)
!!                the right hand side vector.
!!
!!### On return
!!
!!        B       the solution vector  x .
!!
!-----------------------------------------------------------------------
!    Modification of LINPACK, by Peter Brown, LLNL.
!    Written 1/13/86.  This version dated 6/20/01.
!
!    BLAS called: DAXPY
!-----------------------------------------------------------------------

recursive subroutine dhels(A,Lda,N,Q,B)
    !
    integer,intent(in)          :: Lda
    real(wp), intent(in) :: A(Lda,*)
    integer,intent(in)          :: N
    real(wp),intent(in)    :: Q(*)
    real(wp),intent(inout) :: B(*)
    !
    real(wp) :: c , s , t , t1 , t2
    integer :: iq , k , kb , kp1
    !
    !         Minimize (b-A*x, b-A*x)
    !         First form Q*b.
    !
    do k = 1 , N
        kp1 = k + 1
        iq = 2*(k-1) + 1
        c = Q(iq)
        s = Q(iq+1)
        t1 = B(k)
        t2 = B(kp1)
        B(k) = c*t1 - s*t2
        B(kp1) = s*t1 + c*t2
    enddo
    !
    !         Now solve  R*x = Q*b.
    !
    do kb = 1 , N
        k = N + 1 - kb
        B(k) = B(k)/A(k,k)
        t = -B(k)
        call daxpy(k-1,t,A(1,k),1,B(1),1)
    enddo
end subroutine dhels

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine solves the linear system A * x = b using a scaled
!! preconditioned version of the Incomplete Orthogonalization Method.
!! An initial guess of x = 0 is assumed.
!!
!!### On entry
!!
!! NEQ
!!
!! : problem size, passed to F and PSOL (NEQ(1) = N).
!!
!! TN
!!
!! : current value of t.
!!
!! Y
!!
!! : array containing current dependent variable vector.
!!
!! SAVF
!!
!! : array containing current value of f(t,y).
!!
!! B
!!
!! : the right hand side of the system A*x = b.
!! B is also used as work space when computing the
!! final approximation.
!! (B is the same as V(*,MAXL+1) in the call to DSPIOM.)
!!
!! WGHT
!!
!! : array of length N containing scale factors.
!! 1/WGHT(i) are the diagonal elements of the diagonal
!! scaling matrix D.
!!
!! N
!!
!! : the order of the matrix A, and the lengths
!! of the vectors Y, SAVF, B, WGHT, and X.
!!
!! MAXL
!!
!! : the maximum allowable order of the matrix HES.
!!
!! KMP
!!
!! : the number of previous vectors the new vector VNEW
!! must be made orthogonal to.  KMP .le. MAXL.
!!
!! DELTA
!!
!! : tolerance on residuals b - A*x in weighted RMS-norm.
!!
!! HL0
!!
!! : current value of (step size h) * (coefficient l0).
!!
!! JPRE
!!
!! : preconditioner type flag.
!!
!! MNEWT
!!
!! : Newton iteration counter (.ge. 0).
!!
!! WK
!!
!! : real work array of length N used by DATV and PSOL.
!!
!! WP
!!
!! : real work array used by preconditioner PSOL.
!!
!! IWP
!!
!! : integer work array used by preconditioner PSOL.
!!
!!### On return
!!
!! X
!!
!! : the final computed approximation to the solution
!! of the system A*x = b.
!!
!! V
!!
!! : the N by (LIOM+1) array containing the LIOM
!! orthogonal vectors V(*,1) to V(*,LIOM).
!!
!! HES
!!
!! : the LU factorization of the LIOM by LIOM upper
!! Hessenberg matrix whose entries are the
!! scaled inner products of A*V(*,k) and V(*,i).
!!
!! IPVT
!!
!! : an integer array containg pivoting information.
!! It is loaded in DHEFA and used in DHESL.
!!
!! LIOM
!!
!! : the number of iterations performed, and current
!! order of the upper Hessenberg matrix HES.
!!
!! NPSL
!!
!! : the number of calls to PSOL.
!!
!! IFLAG
!!
!! : integer error flag:
!!
!!                0 means convergence in LIOM iterations, LIOM.le.MAXL.
!!                1 means the convergence test did not pass in MAXL
!!                  iterations, but the residual norm is .lt. 1,
!!                  or .lt. norm(b) if MNEWT = 0, and so X is computed.
!!                2 means the convergence test did not pass in MAXL
!!                  iterations, residual .gt. 1, and X is undefined.
!!                3 means there was a recoverable error in PSOL
!!                  caused by the preconditioner being out of date.
!!               -1 means there was a nonrecoverable error in PSOL.
!!
!-----------------------------------------------------------------------
recursive subroutine dspiom(me,Neq,Tn,Y,Savf,B,Wght,N,Maxl,Kmp,Delta,Hl0,Jpre,Mnewt,f,psol,Npsl,X,V,Hes,Ipvt,Liom,wpre,Iwp,Wk,Iflag)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer , dimension(*) :: Neq
    real(wp) :: Tn
    real(wp) , dimension(*) :: Y
    real(wp) , dimension(*) :: Savf
    real(wp) , intent(inout) , dimension(*) :: B
    real(wp) , dimension(*), intent(in) :: Wght
    integer, intent(in) :: N
    integer, intent(in) :: Maxl
    integer, intent(in) :: Kmp
    real(wp) , intent(inout) :: Delta
    real(wp) :: Hl0
    integer, intent(inout) :: Jpre
    integer , intent(in) :: Mnewt
    external :: f
    !
    real(wp) :: bnrm , bnrm0 , prod , rho , snormw , tem
    real(wp) , intent(inout) , dimension(Maxl,Maxl) :: Hes
    integer :: i , ier , info , j , k , ll , lm1
    integer , intent(out) :: Iflag , Liom , Npsl
    integer , dimension(*) :: Iwp
    integer , dimension(*), intent(inout) :: Ipvt
    real(wp) , dimension(N,*) :: V
    real(wp) , dimension(*) :: Wk , wpre , X
    procedure(krylov_psol) :: psol
       !
    Iflag = 0
    Liom = 0
    Npsl = 0
    !-----------------------------------------------------------------------
    !  The initial residual is the vector b.  Apply scaling to b, and test
    !  for an immediate return with X = 0 or X = b.
    !-----------------------------------------------------------------------
    do i = 1 , N
        V(i,1) = B(i)*Wght(i)
    enddo
    bnrm0 = dnrm2(N,V,1)
    bnrm = bnrm0
    IFDELTA: if ( bnrm0>Delta ) then
        !  Apply inverse of left preconditioner to vector b. --------------------
        ier = 0
        if ( Jpre/=0 .and. Jpre/=2 ) then
            call me%call_krylov_psol(psol, Neq,Tn,Y,Savf,Wk,Hl0,wpre,Iwp,B,1,ier)
            Npsl = 1
            if ( ier/=0 ) then
                !  This block handles error returns forced by routine PSOL.
                if ( ier<0 ) Iflag = -1
                if ( ier>0 ) Iflag = 3
                return
            endif
            !  Calculate norm of scaled vector V(*,1) and normalize it. -------------
            do i = 1 , N
                V(i,1) = B(i)*Wght(i)
            enddo
            bnrm = dnrm2(N,V,1)
            Delta = Delta*(bnrm/bnrm0)
        endif
        tem = 1.0_wp/bnrm
        call dscal(N,tem,V(1,1),1)
        !  Zero out the HES array. ----------------------------------------------
        do j = 1 , Maxl
            do i = 1 , Maxl
                Hes(i,j) = 0.0_wp
            enddo
        enddo
        !-----------------------------------------------------------------------
        !  Main loop on LL = l to compute the vectors V(*,2) to V(*,MAXL).
        !  The running product PROD is needed for the convergence test.
        !-----------------------------------------------------------------------
        prod = 1.0_wp
        do ll = 1 , Maxl
            Liom = ll
            !-----------------------------------------------------------------------
            !  Call routine DATV to compute VNEW = Abar*v(l), where Abar is
            !  the matrix A with scaling and inverse preconditioner factors applied.
            !  Call routine DORTHOG to orthogonalize the new vector vnew = V(*,l+1).
            !  Call routine DHEFA to update the factors of HES.
            !-----------------------------------------------------------------------
            call datv(me,Neq,Y,Savf,V(1,ll),Wght,X,f,psol,V(1,ll+1),Wk,wpre,Iwp,Hl0,Jpre,ier,Npsl)
            if ( ier/=0 ) then
                !  This block handles error returns forced by routine PSOL.
                if ( ier<0 ) Iflag = -1
                if ( ier>0 ) Iflag = 3
                return
            endif
            call dorthog(V(1,ll+1),V,Hes,N,ll,Maxl,Kmp,snormw)
            call dhefa(Hes,Maxl,ll,Ipvt,info,ll)
            lm1 = ll - 1
            if ( ll>1) then
                if (Ipvt(lm1)==lm1 ) prod = prod*Hes(ll,lm1)
            endif
            if ( info/=ll ) then
                !-----------------------------------------------------------------------
                !  Update RHO, the estimate of the norm of the residual b - A*x(l).
                !  test for convergence.  If passed, compute approximation x(l).
                !  If failed and l .lt. MAXL, then continue iterating.
                !-----------------------------------------------------------------------
                rho = bnrm*snormw*abs(prod/Hes(ll,ll))
                if ( rho<=Delta ) then
                    call approximate()
                    return
                endif
                if ( ll==Maxl ) exit
            else
                !-----------------------------------------------------------------------
                !  The last pivot in HES was found to be zero.
                !  If vnew = 0 or l = MAXL, take an error return with IFLAG = 2.
                !  otherwise, continue the iteration without a convergence test.
                !-----------------------------------------------------------------------
                if ( snormw==0.0_wp ) exit IFDELTA
                if ( ll==Maxl ) exit IFDELTA
            endif
            !  If l .lt. MAXL, store HES(l+1,l) and normalize the vector v(*,l+1).
            Hes(ll+1,ll) = snormw
            tem = 1.0_wp/snormw
            call dscal(N,tem,V(1,ll+1),1)
        enddo
        !-----------------------------------------------------------------------
        !  l has reached MAXL without passing the convergence test:
        !  If RHO is not too large, compute a solution anyway and return with
        !  IFLAG = 1.  Otherwise return with IFLAG = 2.
        !-----------------------------------------------------------------------
        if ( rho<=1.0_wp ) then
            Iflag = 1
            call approximate()
            return
        elseif ( rho<=bnrm .and. Mnewt==0 ) then
            Iflag = 1
            call approximate()
            return
        endif
    elseif ( Mnewt>0 ) then
        do i = 1 , N
            X(i) = 0.0_wp
        enddo
        return
    else
        !X!call dcopy(N,B,1,X,1)
        X(1:N) = B(1:N)!X!
        return
    endif IFDELTA

    Iflag = 2

contains

    recursive subroutine approximate()
        !-----------------------------------------------------------------------
        !  Compute the approximation x(l) to the solution.
        !  Since the vector X was used as work space, and the initial guess
        !  of the Newton correction is zero, X must be reset to zero.
        !-----------------------------------------------------------------------
        integer :: ll
        ll = Liom
        do k = 1 , ll
            B(k) = 0.0_wp
        enddo
        B(1) = bnrm
        call dhesl(Hes,Maxl,ll,Ipvt,B)
        do k = 1 , N
            X(k) = 0.0_wp
        enddo
        do i = 1 , ll
            call daxpy(N,B(i),V(1,i),1,X,1)
        enddo
        do i = 1 , N
            X(i) = X(i)/Wght(i)
        enddo
        if ( Jpre<=1 ) return
        call me%call_krylov_psol(psol, Neq,Tn,Y,Savf,Wk,Hl0,wpre,Iwp,X,2,ier)
        Npsl = Npsl + 1
        if ( ier==0 ) return
        !-----------------------------------------------------------------------
        !  This block handles error returns forced by routine PSOL.
        !-----------------------------------------------------------------------
        if ( ier<0 ) Iflag = -1
        if ( ier>0 ) Iflag = 3

    end subroutine approximate

end subroutine dspiom

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine solves the linear system A * x = b using a scaled
!! preconditioned version of the Generalized Minimal Residual method.
!! An initial guess of x = 0 is assumed.
!!
!!### On entry
!!
!! NEQ
!!
!! : problem size, passed to F and PSOL (NEQ(1) = N).
!!
!! TN
!!
!! : current value of t.
!!
!! Y
!!
!! : array containing current dependent variable vector.
!!
!! SAVF
!!
!! : array containing current value of f(t,y).
!!
!! B
!!
!! : the right hand side of the system A*x = b.
!!
!! B is also used as work space when computing
!!
!! the final approximation.
!! (B is the same as V(*,MAXL+1) in the call to DSPIGMR.)
!!
!! WGHT
!!
!! : the vector of length N containing the nonzero
!! elements of the diagonal scaling matrix.
!!
!! N
!!
!! : the order of the matrix A, and the lengths
!! of the vectors WGHT, B and X.
!!
!! MAXL
!!
!! : the maximum allowable order of the matrix HES.
!!
!! MAXLP1
!!
!! : MAXLP1 = MAXL + 1, used for dynamic dimensioning of HES.
!!
!! KMP
!!
!! : the number of previous vectors the new vector VNEW
!! must be made orthogonal to.  KMP .le. MAXL.
!!
!! DELTA
!!
!! : tolerance on residuals b - A*x in weighted RMS-norm.
!!
!! HL0
!!
!! : current value of (step size h) * (coefficient l0).
!!
!! JPRE
!!
!! : preconditioner type flag.
!!
!! MNEWT
!!
!! : Newton iteration counter (.ge. 0).
!!
!! WK
!!
!! : real work array used by routine DATV and PSOL.
!!
!! DL
!!
!! : real work array used for calculation of the residual
!! norm RHO when the method is incomplete (KMP .lt. MAXL).
!! Not needed or referenced in complete case (KMP = MAXL).
!!
!! WP
!!
!! : real work array used by preconditioner PSOL.
!!
!! IWP
!!
!! : integer work array used by preconditioner PSOL.
!!
!!### On return
!!
!! X
!!
!! : the final computed approximation to the solution
!! of the system A*x = b.
!!
!! LGMR
!!
!! : the number of iterations performed and
!! the current order of the upper Hessenberg
!! matrix HES.
!!
!! NPSL
!!
!! : the number of calls to PSOL.
!!
!! V
!!
!! : the N by (LGMR+1) array containing the LGMR
!! orthogonal vectors V(*,1) to V(*,LGMR).
!!
!! HES
!!
!! : the upper triangular factor of the QR decomposition
!! of the (LGMR+1) by lgmr upper Hessenberg matrix whose
!! entries are the scaled inner-products of A*V(*,i)
!! and V(*,k).
!!
!! Q
!!
!! : real array of length 2*MAXL containing the components
!! of the Givens rotations used in the QR decomposition
!! of HES.  It is loaded in DHEQR and used in DHELS.
!!
!! IFLAG
!!
!! : integer error flag:
!!
!!  value | description
!!  ----- | -----------------------------------------------------
!!      0 | means convergence in LGMR iterations, LGMR .le. MAXL.
!!      1 | means the convergence test did not pass in MAXL
!!        | iterations, but the residual norm is .lt. 1,
!!        | or .lt. norm(b) if MNEWT = 0, and so x is computed.
!!      2 | means the convergence test did not pass in MAXL
!!        | iterations, residual .gt. 1, and X is undefined.
!!      3 | means there was a recoverable error in PSOL
!!        | caused by the preconditioner being out of date.
!!     -1 | means there was a nonrecoverable error in PSOL.
!!
!-----------------------------------------------------------------------
recursive subroutine dspigmr(me,Neq,Tn,Y,Savf,B,Wght,N,Maxl,Maxlp1,Kmp,Delta,Hl0,Jpre,Mnewt,f,psol,Npsl,X,V,Hes,Q,Lgmr,wpre,Iwp, &
                             Wk,Dl,Iflag)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer                     :: Neq(*)
    real(wp)               :: Tn
    real(wp)               :: Y(*)
    real(wp)               :: Savf(*)
    real(wp),intent(inout) :: B(*)
    real(wp), intent(in) :: Wght(*)
    integer, intent(in) :: N
    integer,intent(in)          :: Maxl
    integer, intent(in) :: Maxlp1
    integer, intent(in) :: Kmp
    real(wp),intent(inout) :: Delta
    real(wp)               :: Hl0
    integer, intent(inout) :: Jpre
    integer,intent(in)          :: Mnewt
    external :: f
    procedure(krylov_psol) :: psol
    integer,intent(out)         :: Npsl
    real(wp),intent(inout) :: X(*)
    real(wp),intent(inout) :: V(N,*)
    real(wp), intent(inout) :: Hes(Maxlp1,*)
    real(wp),intent(inout) :: Q(*)
    integer,intent(out)         :: Lgmr
    real(wp),intent(inout) :: wpre(*)
    integer                     :: Iwp(*)
    real(wp),intent(inout) :: Wk(*)
    real(wp),intent(inout) :: Dl(*)
    integer,intent(out)         :: Iflag
    !
    real(wp) :: bnrm , bnrm0 , c , dlnrm , prod , rho , s , snormw , tem
    integer :: i , i2 , ier , info , ip1 , j , k , ll , llp1
    !
    Iflag = 0
    Lgmr = 0
    Npsl = 0
    !-----------------------------------------------------------------------
    !  The initial residual is the vector b.  Apply scaling to b, and test
    !  for an immediate return with X = 0 or X = b.
    !-----------------------------------------------------------------------
    do i = 1 , N
        V(i,1) = B(i)*Wght(i)
    enddo

    bnrm0 = dnrm2(N,V,1)
    bnrm = bnrm0

    if ( bnrm0>Delta ) then
        !  Apply inverse of left preconditioner to vector b. --------------------
        ier = 0
        if ( Jpre/=0 .and. Jpre/=2 ) then
            call me%call_krylov_psol(psol, Neq,Tn,Y,Savf,Wk,Hl0,wpre,Iwp,B,1,ier)
            Npsl = 1
            if ( ier/=0 ) then
                !-----------------------------------------------------------------------
                !  This block handles error returns forced by routine PSOL.
                !-----------------------------------------------------------------------
                if ( ier<0 ) Iflag = -1
                if ( ier>0 ) Iflag = 3
                return
            endif
            !  Calculate norm of scaled vector V(*,1) and normalize it. -------------
            do i = 1 , N
                V(i,1) = B(i)*Wght(i)
            enddo
            bnrm = dnrm2(N,V,1)
            Delta = Delta*(bnrm/bnrm0)
        endif
        tem = 1.0_wp/bnrm
        call dscal(N,tem,V(1,1),1)
        !  Zero out the HES array. ----------------------------------------------
        do j = 1 , Maxl
            do i = 1 , Maxlp1
                Hes(i,j) = 0.0_wp
            enddo
        enddo
        !-----------------------------------------------------------------------
        !  Main loop to compute the vectors V(*,2) to V(*,MAXL).
        !  The running product PROD is needed for the convergence test.
        !-----------------------------------------------------------------------
        prod = 1.0_wp
        do ll = 1 , Maxl
            Lgmr = ll
            !-----------------------------------------------------------------------
            !  Call routine DATV to compute VNEW = Abar*v(ll), where Abar is
            !  the matrix A with scaling and inverse preconditioner factors applied.
            !  Call routine DORTHOG to orthogonalize the new vector VNEW = V(*,LL+1).
            !  Call routine DHEQR to update the factors of HES.
            !-----------------------------------------------------------------------
            call datv(me,Neq,Y,Savf,V(1,ll),Wght,X,f,psol,V(1,ll+1),Wk,wpre,Iwp,Hl0,Jpre,ier,Npsl)
            if ( ier/=0 ) then
                  !-----------------------------------------------------------------------
                  !  This block handles error returns forced by routine PSOL.
                  !-----------------------------------------------------------------------
                if ( ier<0 ) Iflag = -1
                if ( ier>0 ) Iflag = 3
                return
            endif
            call dorthog(V(1,ll+1),V,Hes,N,ll,Maxlp1,Kmp,snormw)
            Hes(ll+1,ll) = snormw
            call dheqr(Hes,Maxlp1,ll,Q,info,ll)
            if ( info==ll ) then
                Iflag = 2
                return
            endif
            !-----------------------------------------------------------------------
            !  Update RHO, the estimate of the norm of the residual b - A*xl.
            !  If KMP .lt. MAXL, then the vectors V(*,1),...,V(*,LL+1) are not
            !  necessarily orthogonal for LL .gt. KMP.  The vector DL must then
            !  be computed, and its norm used in the calculation of RHO.
            !-----------------------------------------------------------------------
            prod = prod*Q(2*ll)
            rho = abs(prod*bnrm)
            if ( (ll>Kmp) .and. (Kmp<Maxl) ) then
                if ( ll==Kmp+1 ) then
                    !X!call dcopy(N,V(1,1),1,Dl,1)
                    Dl(1:N) = V(1:N,1)!X!
                    do i = 1 , Kmp
                        ip1 = i + 1
                        i2 = i*2
                        s = Q(i2)
                        c = Q(i2-1)
                        do k = 1 , N
                            Dl(k) = s*Dl(k) + c*V(k,ip1)
                        enddo
                    enddo
                endif
                s = Q(2*ll)
                c = Q(2*ll-1)/snormw
                llp1 = ll + 1
                do k = 1 , N
                    Dl(k) = s*Dl(k) + c*V(k,llp1)
                enddo
                dlnrm = dnrm2(N,Dl,1)
                rho = rho*dlnrm
            endif
            !-----------------------------------------------------------------------
            !  Test for convergence.  If passed, compute approximation xl.
            !  if failed and LL .lt. MAXL, then continue iterating.
            !-----------------------------------------------------------------------
            if ( rho<=Delta ) then
                call approximate()
                return
            endif
            if ( ll==Maxl ) exit
            !-----------------------------------------------------------------------
            !  Rescale so that the norm of V(1,LL+1) is one.
            !-----------------------------------------------------------------------
            tem = 1.0_wp/snormw
            call dscal(N,tem,V(1,ll+1),1)
        enddo
        if ( rho<=1.0_wp ) then
            Iflag = 1
            call approximate()
            return
        elseif ( rho<=bnrm .and. Mnewt==0 ) then
            Iflag = 1
            call approximate()
            return
        endif
    elseif ( Mnewt>0 ) then
        do i = 1 , N
            X(i) = 0.0_wp
        enddo
        return
    else
        !X!call dcopy(N,B,1,X,1)
        X(1:N) = B(1:N)!X!
        return
    endif

    Iflag = 2

contains

    recursive subroutine approximate
        !-----------------------------------------------------------------------
        !  Compute the approximation xl to the solution.
        !  Since the vector X was used as work space, and the initial guess
        !  of the Newton correction is zero, X must be reset to zero.
        !-----------------------------------------------------------------------
        integer :: ll
        ll = Lgmr
        llp1 = ll + 1
        do k = 1 , llp1
            B(k) = 0.0_wp
        enddo
        B(1) = bnrm
        call dhels(Hes,Maxlp1,ll,Q,B)
        do k = 1 , N
            X(k) = 0.0_wp
        enddo
        do i = 1 , ll
            call daxpy(N,B(i),V(1,i),1,X,1)
        enddo
        do i = 1 , N
            X(i) = X(i)/Wght(i)
        enddo
        if ( Jpre<=1 ) return
        call me%call_krylov_psol(psol, Neq,Tn,Y,Savf,Wk,Hl0,wpre,Iwp,X,2,ier)
        Npsl = Npsl + 1
        if ( ier/=0 ) then
                 !-----------------------------------------------------------------------
                 !  This block handles error returns forced by routine PSOL.
                 !-----------------------------------------------------------------------
            if ( ier<0 ) Iflag = -1
            if ( ier>0 ) Iflag = 3
            return
        endif
    end subroutine approximate

end subroutine dspigmr

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine computes the solution to the system A*x = b using a
!! preconditioned version of the Conjugate Gradient algorithm.
!! It is assumed here that the matrix A and the preconditioner
!! matrix M are symmetric positive definite or nearly so.
!!
!!### On entry
!!
!! NEQ
!!
!! : problem size, passed to F and PSOL (NEQ(1) = N).
!!
!! TN
!!
!! : current value of t.
!!
!! Y
!!
!! : array containing current dependent variable vector.
!!
!! SAVF
!!
!! : array containing current value of f(t,y).
!!
!! R
!!
!! : the right hand side of the system A*x = b.
!!
!! WGHT
!!
!! : array of length N containing scale factors.
!! 1/WGHT(i) are the diagonal elements of the diagonal
!! scaling matrix D.
!!
!! N
!!
!! : the order of the matrix A, and the lengths
!! of the vectors Y, SAVF, R, WGHT, P, W, Z, WK, and X.
!!
!! MAXL
!!
!! : the maximum allowable number of iterates.
!!
!! DELTA
!!
!! : tolerance on residuals b - A*x in weighted RMS-norm.
!!
!! HL0
!!
!! : current value of (step size h) * (coefficient l0).
!!
!! JPRE
!!
!! : preconditioner type flag.
!!
!! MNEWT
!!
!! : Newton iteration counter (.ge. 0).
!!
!! WK
!!
!! : real work array used by routine DATP.
!!
!! WP
!!
!! : real work array used by preconditioner PSOL.
!!
!! IWP
!!
!! : integer work array used by preconditioner PSOL.
!!
!!#### On return
!!
!! X
!!
!! : the final computed approximation to the solution
!! of the system A*x = b.
!!
!! LPCG
!!
!! : the number of iterations performed, and current
!! order of the upper Hessenberg matrix HES.
!!
!! NPSL
!!
!! : the number of calls to PSOL.
!!
!! IFLAG
!!
!! : integer error flag:
!!
!!                0 means convergence in LPCG iterations, LPCG .le. MAXL.
!!                1 means the convergence test did not pass in MAXL
!!                  iterations, but the residual norm is .lt. 1,
!!                  or .lt. norm(b) if MNEWT = 0, and so X is computed.
!!                2 means the convergence test did not pass in MAXL
!!                  iterations, residual .gt. 1, and X is undefined.
!!                3 means there was a recoverable error in PSOL
!!                  caused by the preconditioner being out of date.
!!                4 means there was a zero denominator in the algorithm.
!!                  The system matrix or preconditioner matrix is not
!!                  sufficiently close to being symmetric pos. definite.
!!               -1 means there was a nonrecoverable error in PSOL.
!!
!-----------------------------------------------------------------------
recursive subroutine dpcg(me,Neq,Tn,Y,Savf,R,Wght,N,Maxl,Delta,Hl0,Jpre,Mnewt,f,psol,Npsl,X,P,W,Z,Lpcg,wpre,Iwp,Wk,Iflag)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer                      :: Neq(*)
    real(wp)                :: Tn
    real(wp)                :: Y(*)
    real(wp)                :: Savf(*)
    real(wp), intent(inout) :: R(*)
    real(wp), intent(in) :: Wght(*)
    integer, intent(in) :: N
    integer,intent(in)           :: Maxl
    real(wp),intent(in)     :: Delta
    real(wp)                :: Hl0
    integer,intent(in)           :: Jpre
    integer,intent(in)           :: Mnewt
    external :: f
    procedure(krylov_psol) :: psol
    integer,intent(out)          :: Npsl
    real(wp),intent(inout)  :: X(*)
    real(wp),intent(inout)  :: P(*)
    real(wp),intent(inout)  :: W(*)
    real(wp),intent(inout)  :: Z(*)
    integer,intent(out)          :: Lpcg
    real(wp),intent(inout)  :: wpre(*)
    integer                      :: Iwp(*)
    real(wp),intent(inout)  :: Wk(*)
    integer,intent(out)          :: Iflag
    !
    real(wp) :: alpha , beta , bnrm , ptw , rnrm , ztr , ztr0
    integer :: i , ier
       !
    Iflag = 0
    Npsl = 0
    Lpcg = 0
    do i = 1 , N
        X(i) = 0.0_wp
    enddo
    bnrm = dvnorm(N,R,Wght)
    !  Test for immediate return with X = 0 or X = b. -----------------------
    if ( bnrm>Delta ) then
        !
        ztr = 0.0_wp
    else
        if ( Mnewt>0 ) return
        !X!call dcopy(N,R,1,X,1)
        X(1:N) = R(1:N)!X!
        return
    endif
    !  Loop point for PCG iterations. ---------------------------------------
    INFINITE: do
        Lpcg = Lpcg + 1
        !X!call dcopy(N,R,1,Z,1)
        Z(1:N) = R(1:N)!X!
        ier = 0
        if ( Jpre/=0 ) then
            call me%call_krylov_psol(psol, Neq,Tn,Y,Savf,Wk,Hl0,wpre,Iwp,Z,3,ier)
            Npsl = Npsl + 1
            if ( ier/=0 ) then
                !-----------------------------------------------------------------------
                !  This block handles error returns from PSOL.
                !-----------------------------------------------------------------------
                if ( ier<0 ) Iflag = -1
                if ( ier>0 ) Iflag = 3
                return
            endif
        endif
        ztr0 = ztr
        ztr = ddot(N,Z,1,R,1)
        if ( Lpcg==1 ) then
            !X!call dcopy(N,Z,1,P,1)
            P(1:N) = Z(1:N)!X!
        elseif ( ztr0==0.0_wp ) then
            !-----------------------------------------------------------------------
            !  This block handles division by zero errors.
            !-----------------------------------------------------------------------
            Iflag = 4
            return
        else
            beta = ztr/ztr0
            do i = 1 , N
                P(i) = Z(i) + beta*P(i)
            enddo
        endif
        !-----------------------------------------------------------------------
        !   Call DATP to compute A*p and return the answer in W.
        !-----------------------------------------------------------------------
        call datp(me,Neq,Y,Savf,P,Wght,Hl0,Wk,f,W)
        !
        ptw = ddot(N,P,1,W,1)
        if ( ptw==0.0_wp ) then
            Iflag = 4
            exit INFINITE
        else
            alpha = ztr/ptw
            call daxpy(N,alpha,P,1,X,1)
            alpha = -alpha
            call daxpy(N,alpha,W,1,R,1)
            rnrm = dvnorm(N,R,Wght)
            if ( rnrm<=Delta ) return
            if ( Lpcg<Maxl ) cycle INFINITE
            Iflag = 2
            if ( rnrm<=1.0_wp ) Iflag = 1
            if ( rnrm<=bnrm .and. Mnewt==0 ) Iflag = 1
            exit INFINITE
        endif
    enddo INFINITE
end subroutine dpcg

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine computes the solution to the system A*x = b using a
!! scaled preconditioned version of the Conjugate Gradient algorithm.
!!
!! It is assumed here that the scaled matrix D**-1 * A * D and the
!! scaled preconditioner D**-1 * M * D are close to being
!! symmetric positive definite.
!!
!!### On entry
!!
!! NEQ
!!
!! : problem size, passed to F and PSOL (NEQ(1) = N).
!!
!! TN
!!
!! : current value of t.
!!
!! Y
!!
!! : array containing current dependent variable vector.
!!
!! SAVF
!!
!! : array containing current value of f(t,y).
!!
!! R
!!
!! : the right hand side of the system A*x = b.
!!
!! WGHT
!!
!! : array of length N containing scale factors.
!! 1/WGHT(i) are the diagonal elements of the diagonal
!! scaling matrix D.
!!
!! N
!!
!! : the order of the matrix A, and the lengths
!! of the vectors Y, SAVF, R, WGHT, P, W, Z, WK, and X.
!!
!! MAXL
!!
!! : the maximum allowable number of iterates.
!!
!! DELTA
!!
!! : tolerance on residuals b - A*x in weighted RMS-norm.
!!
!! HL0
!!
!! : current value of (step size h) * (coefficient l0).
!!
!! JPRE
!!
!! : preconditioner type flag.
!!
!! MNEWT
!!
!! : Newton iteration counter (.ge. 0).
!!
!! WK
!!
!! : real work array used by routine DATP.
!!
!! WP
!!
!! : real work array used by preconditioner PSOL.
!!
!! IWP
!!
!! : integer work array used by preconditioner PSOL.
!!
!!### On return
!!
!! X
!!
!! : the final computed approximation to the solution
!! of the system A*x = b.
!!
!! LPCG
!!
!! : the number of iterations performed, and current
!! order of the upper Hessenberg matrix HES.
!!
!! NPSL
!!
!! : the number of calls to PSOL.
!!
!! IFLAG
!!
!! : integer error flag:
!!
!!                0 means convergence in LPCG iterations, LPCG .le. MAXL.
!!                1 means the convergence test did not pass in MAXL
!!                  iterations, but the residual norm is .lt. 1,
!!                  or .lt. norm(b) if MNEWT = 0, and so X is computed.
!!                2 means the convergence test did not pass in MAXL
!!                  iterations, residual .gt. 1, and X is undefined.
!!                3 means there was a recoverable error in PSOL
!!                  caused by the preconditioner being out of date.
!!                4 means there was a zero denominator in the algorithm.
!!                  the scaled matrix or scaled preconditioner is not
!!                  sufficiently close to being symmetric pos. definite.
!!               -1 means there was a nonrecoverable error in PSOL.
!!
!-----------------------------------------------------------------------
recursive subroutine dpcgs(me,Neq,Tn,Y,Savf,R,Wght,N,Maxl,Delta,Hl0,Jpre,Mnewt,f,psol,Npsl,X,P,W,Z,Lpcg,wpre,Iwp,Wk,Iflag)
    !
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer , dimension(*) :: Neq
    real(wp) :: Tn
    real(wp) , dimension(*) :: Y
    real(wp) , dimension(*) :: Savf
    real(wp) , dimension(*), intent(inout) :: R
    real(wp) , dimension(*), intent(in) :: Wght
    integer, intent(in) :: N
    integer , intent(in) :: Maxl
    real(wp) , intent(in) :: Delta
    real(wp) :: Hl0
    integer , intent(in) :: Jpre
    integer , intent(in) :: Mnewt
    external :: f
    !
    real(wp) :: alpha , beta , bnrm , ptw , rnrm , ztr , ztr0
    integer :: i , ier
    integer , intent(out) :: Iflag , Lpcg , Npsl
    integer , dimension(*) :: Iwp
    real(wp) , intent(inout) , dimension(*) :: P , W , Wk , wpre , X , Z
    !
    procedure(krylov_psol) :: psol
       !
    Iflag = 0
    Npsl = 0
    Lpcg = 0
    do i = 1 , N
        X(i) = 0.0_wp
    enddo
    bnrm = dvnorm(N,R,Wght)
    !  Test for immediate return with X = 0 or X = b. -----------------------
    if ( bnrm>Delta ) then
        !
        ztr = 0.0_wp
    else
        if ( Mnewt>0 ) return
        !X!call dcopy(N,R,1,X,1)
        X(1:N) = R(1:N) !X!
        X(1:N) = R(1:N)
        return
    endif
    !  Loop point for PCG iterations. ---------------------------------------
    INFINITE: do
        Lpcg = Lpcg + 1
        !X!call dcopy(N,R,1,Z,1)
        Z(1:N) = R(1:N) !X!
        ier = 0
        if ( Jpre/=0 ) then
            call me%call_krylov_psol(psol, Neq,Tn,Y,Savf,Wk,Hl0,wpre,Iwp,Z,3,ier)
            Npsl = Npsl + 1
            if ( ier/=0 ) then
                  !-----------------------------------------------------------------------
                  !  This block handles error returns from PSOL.
                  !-----------------------------------------------------------------------
                if ( ier<0 ) Iflag = -1
                if ( ier>0 ) Iflag = 3
                return
            endif
        endif
        ztr0 = ztr
        ztr = 0.0_wp
        do i = 1 , N
            ztr = ztr + Z(i)*R(i)*Wght(i)**2
        enddo
        if ( Lpcg/=1 ) then
            if ( ztr0==0.0_wp ) then
                !-----------------------------------------------------------------------
                !  This block handles division by zero errors.
                !-----------------------------------------------------------------------
                Iflag = 4
                return
            endif
            beta = ztr/ztr0
            do i = 1 , N
                P(i) = Z(i) + beta*P(i)
            enddo
        else
            !X!call dcopy(N,Z,1,P,1)
            P(1:N) = Z(1:N) !X!
        endif
        !-----------------------------------------------------------------------
        !   Call DATP to compute A*p and return the answer in W.
        !-----------------------------------------------------------------------
        call datp(me,Neq,Y,Savf,P,Wght,Hl0,Wk,f,W)
        !
        ptw = 0.0_wp
        do i = 1 , N
            ptw = ptw + P(i)*W(i)*Wght(i)**2
        enddo
        if ( ptw==0.0_wp ) then
            !-----------------------------------------------------------------------
            !  This block handles division by zero errors.
            !-----------------------------------------------------------------------
            Iflag = 4
            return
        endif
        alpha = ztr/ptw
        call daxpy(N,alpha,P,1,X,1)
        alpha = -alpha
        call daxpy(N,alpha,W,1,R,1)
        rnrm = dvnorm(N,R,Wght)
        if ( rnrm<=Delta ) return
        if ( Lpcg>=Maxl ) exit INFINITE
    enddo INFINITE
    Iflag = 2
    if ( rnrm<=1.0_wp ) Iflag = 1
    if ( rnrm<=bnrm .and. Mnewt==0 ) Iflag = 1
end subroutine dpcgs

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This routine solves the linear system A * x = b using only a call
!! to the user-supplied routine PSOL (no Krylov iteration).
!! If the norm of the right-hand side vector b is smaller than DELTA,
!! the vector X returned is X = b (if MNEWT = 0) or X = 0 otherwise.
!! PSOL is called with an LR argument of 0.
!!
!!### On entry
!!
!! NEQ
!!
!! : problem size, passed to F and PSOL (NEQ(1) = N).
!!
!! TN
!!
!! : current value of t.
!!
!! Y
!!
!! : array containing current dependent variable vector.
!!
!! SAVF
!!
!! : array containing current value of f(t,y).
!!
!! B
!!
!! : the right hand side of the system A*x = b.
!!
!! WGHT
!!
!! : the vector of length N containing the nonzero
!! elements of the diagonal scaling matrix.
!!
!! N
!!
!! : the order of the matrix A, and the lengths
!! of the vectors WGHT, B and X.
!!
!! DELTA
!!
!! : tolerance on residuals b - A*x in weighted RMS-norm.
!!
!! HL0
!!
!! : current value of (step size h) * (coefficient l0).
!!
!! MNEWT
!!
!! : Newton iteration counter (.ge. 0).
!!
!! WK
!!
!! : real work array used by PSOL.
!!
!! WP
!!
!! : real work array used by preconditioner PSOL.
!!
!! IWP
!!
!! : integer work array used by preconditioner PSOL.
!!
!!### On return
!!
!! X
!!
!! : the final computed approximation to the solution
!! of the system A*x = b.
!!
!! NPSL
!!
!! : the number of calls to PSOL.
!!
!! IFLAG
!!
!! : integer error flag:
!!
!!                0 means no trouble occurred.
!!                3 means there was a recoverable error in PSOL
!!                  caused by the preconditioner being out of date.
!!               -1 means there was a nonrecoverable error in PSOL.
!!
!-----------------------------------------------------------------------
recursive subroutine dusol(me,Neq,Tn,Y,Savf,B,Wght,N,Delta,Hl0,Mnewt,psol,Npsl,X,wpre,Iwp,Wk,Iflag)
    class(odepack_class), intent(inout) :: me   !! the solver state
    !
    integer , dimension(*) :: Neq
    real(wp) :: Tn
    real(wp) , dimension(*) :: Y
    real(wp) , dimension(*) :: Savf
    real(wp) , dimension(*) :: B
    real(wp) , dimension(*), intent(in) :: Wght
    integer, intent(in) :: N
    real(wp) , intent(in) :: Delta
    real(wp) :: Hl0
    integer , intent(in) :: Mnewt
    procedure(krylov_psol) :: psol
    !
    real(wp) :: bnrm
    integer :: i , ier
    integer , intent(out) :: Iflag , Npsl
    integer , dimension(*) :: Iwp
    real(wp) , dimension(*) :: Wk, wpre
    real(wp) , dimension(*), intent(inout) :: X
       !
    Iflag = 0
    Npsl = 0
    !-----------------------------------------------------------------------
    !  Test for an immediate return with X = 0 or X = b.
    !-----------------------------------------------------------------------
    bnrm = dvnorm(N,B,Wght)
    if ( bnrm>Delta ) then
        !  Make call to PSOL and copy result from B to X. -----------------------
        ier = 0
        call me%call_krylov_psol(psol, Neq,Tn,Y,Savf,Wk,Hl0,wpre,Iwp,B,0,ier)
        Npsl = 1
        if ( ier/=0 ) then
            !-----------------------------------------------------------------------
            !  This block handles error returns forced by routine PSOL.
            !-----------------------------------------------------------------------
            if ( ier<0 ) Iflag = -1
            if ( ier>0 ) Iflag = 3
            return
        endif
    elseif ( Mnewt>0 ) then
        do i = 1 , N
            X(i) = 0.0_wp
        enddo
        return
    else
        !X!call dcopy(N,B,1,X,1)
        X(1:N) = B(1:N)!X!
        return
    endif
    !X!call dcopy(N,B,1,X,1)
    X(1:N) = B(1:N)!X!
end subroutine dusol

end module odepack_krylov
