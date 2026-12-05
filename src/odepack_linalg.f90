!> The subset of BLAS and LINPACK used by ODEPACK.
module odepack_linalg
use odepack_kinds, only: wp
implicit none
private
public :: daxpy
public :: dcopy
public :: ddot
public :: dgbfa
public :: dgbsl
public :: dgefa
public :: dgesl
public :: dnrm2
public :: dscal
public :: idamax
contains
!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!!   daxpy(3f) - [M_odepack::matrix] Compute a constant times a vector plus a vector.
!!
!!### SYNOPSIS
!!    subroutine daxpy(N,Da,Dx,Incx,Dy,Incy)
!!    integer,intent(in)          :: N
!!    real(kind=dp),intent(in)    :: Da
!!    real(kind=dp),intent(in)    :: Dx(*)
!!    integer,intent(in)          :: Incx
!!    real(kind=dp),intent(inout) :: Dy(*)
!!    integer,intent(in)          :: Incy
!!
!!### DESCRIPTION
!!
!!   daxpy(3f) computes a constant times a vector plus a vector.
!!   It uses unrolled loops for increments equal to one.
!!
!!   Overwrite double precision DY with double precision DA*DX + DY.
!!   For I = 0 to N-1, replace  DY(LY+I*INCY) with
!!   DA*DX(LX+I*INCX) + DY(LY+I*INCY),
!!
!!   where LX = 1 if INCX .GE. 0, else LX = 1+(1-N)*INCX, and LY is
!!   defined in a similar way using INCY.
!!
!!### INPUT OPTIONS
!!
!!   N
!!
!!   :   number of elements in input vector(s)
!!
!!   DA
!!
!!   :   double precision scalar multiplier
!!
!!   DX
!!
!!   :   double precision vector with N elements
!!
!!   INCX
!!
!!   :   storage spacing between elements of DX
!!
!!   DY
!!
!!   :   double precision vector with N elements
!!
!!   INCY
!!
!!   :   storage spacing between elements of DY
!!
!!### RETURNS
!!   DY
!!
!!   :   double precision result (unchanged if N .LE. 0)
!!
!!### REFERENCES
!!####  B L A S  Subprogram
!!   C. L. Lawson, R. J. Hanson, D. R. Kincaid and F. T.
!!   Krogh, Basic linear algebra subprograms for Fortran
!!   usage, Algorithm No. 539, Transactions on Mathematical
!!   Software 5, 3 (September 1979), pp. 308-323.
!!
! ### BEGIN PROLOGUE  DAXPY
! ### CATEGORY  D1A7
! ### TYPE      DOUBLE PRECISION (SAXPY-S, DAXPY-D, CAXPY-C)
! ### KEYWORDS  BLAS, LINEAR ALGEBRA, TRIAD, VECTOR
! ### AUTHOR  Lawson, C. L., (JPL)
!             Hanson, R. J., (SNLA)
!             Kincaid, D. R., (U. of Texas)
!             Krogh, F. T., (JPL)
! ### ROUTINES CALLED  (NONE)
! ### REVISION HISTORY  (YYMMDD)
!     19791001  DATE WRITTEN
!     19890831  Modified array declarations.  (WRB)
!     19890831  REVISION DATE from Version 3.2
!     19891214  Prologue converted to Version 4.0 format.  (BAB)
!     19920310  Corrected definition of LX in DESCRIPTION.  (WRB)
!     19920501  Reformatted the REFERENCES section.  (WRB)

recursive subroutine daxpy(N,Da,Dx,Incx,Dy,Incy)
    !
    integer , intent(in)          :: N
    real(wp) , intent(in)    :: Da
    real(wp) , intent(in)    :: Dx(*)
    integer , intent(in)          :: Incx
    real(wp) , intent(inout) :: Dy(*)
    integer , intent(in)          :: Incy
    !
    integer :: i , ix , iy , m , mp1 , ns
    !
    if ( N<=0 .or. Da==0.0_wp ) return
    if ( Incx==Incy ) then
        if ( Incx<1 ) then
        elseif ( Incx==1 ) then
            !
            !      Code for both increments equal to 1.
            !
            !      Clean-up loop so remaining vector length is a multiple of 4.
            !
            m = mod(N,4)
            if ( m/=0 ) then
                do i = 1 , m
                    Dy(i) = Dy(i) + Da*Dx(i)
                enddo
                if ( N<4 ) return
            endif
            mp1 = m + 1
            do i = mp1 , N , 4
                Dy(i) = Dy(i) + Da*Dx(i)
                Dy(i+1) = Dy(i+1) + Da*Dx(i+1)
                Dy(i+2) = Dy(i+2) + Da*Dx(i+2)
                Dy(i+3) = Dy(i+3) + Da*Dx(i+3)
            enddo
            return
        else
            !
            !      Code for equal, positive, non-unit increments.
            !
            ns = N*Incx
            do i = 1 , ns , Incx
                Dy(i) = Da*Dx(i) + Dy(i)
            enddo
            return
        endif
    endif
    !
    !      Code for unequal or nonpositive increments.
    !
    ix = 1
    iy = 1
    if ( Incx<0 ) ix = (-N+1)*Incx + 1
    if ( Incy<0 ) iy = (-N+1)*Incy + 1
    do i = 1 , N
        Dy(iy) = Dy(iy) + Da*Dx(ix)
        ix = ix + Incx
        iy = iy + Incy
    enddo
end subroutine daxpy

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!!   dcopy(3f) - [M_odepack::matrix] copy a vector
!!
!!### SYNOPSIS
!!        subroutine dcopy(N,Dx,Incx,Dy,Incy)
!!
!!        integer,intent(in)        :: N
!!        real(kind=dp),intent(in)  :: Dx(*)
!!        integer,intent(in)        :: Incx
!!        real(kind=dp),intent(out) :: Dy(*)
!!        integer,intent(in)        :: Incy
!!
!!### DESCRIPTION
!!
!!   Copy double precision DX to double precision DY.
!!   For I = 0 to N-1, copy DX(LX+I*INCX) to DY(LY+I*INCY),
!!   where LX = 1 if INCX .GE. 0, else LX = 1+(1-N)*INCX, and LY is
!!   defined in a similar way using INCY.
!!
!!### INPUT OPTIONS
!!
!!   N
!!
!!   :   number of elements in input vector(s)
!!
!!   DX
!!
!!   :   double precision vector with N elements
!!
!!   INCX
!!
!!   :   storage spacing between elements of DX
!!
!!   DY
!!
!!   :   double precision vector with N elements
!!
!!   INCY
!!
!!   :   storage spacing between elements of DY
!!
!!### RETURNS
!!
!!   DY
!!
!!   :   copy of vector DX (unchanged if N .LE. 0)
!!
!!### REFERENCES
!!#### B L A S  Subprogram
!!    C. L. Lawson, R. J. Hanson, D. R. Kincaid and F. T.
!!    Krogh, Basic linear algebra subprograms for Fortran
!!    usage, Algorithm No. 539, Transactions on Mathematical
!!    Software 5, 3 (September 1979), pp. 308-323.
!!
! ### BEGIN PROLOGUE  DCOPY
! ### PURPOSE  Copy a vector.
! ### CATEGORY  D1A5
! ### TYPE      DOUBLE PRECISION (SCOPY-S, DCOPY-D, CCOPY-C, ICOPY-I)
! ### KEYWORDS  BLAS, COPY, LINEAR ALGEBRA, VECTOR
! ### AUTHOR  Lawson, C. L., (JPL)
!            Hanson, R. J., (SNLA)
!            Kincaid, D. R., (U. of Texas)
!            Krogh, F. T., (JPL)
! ### DESCRIPTION
! ### ROUTINES CALLED  (NONE)
! ### REVISION HISTORY  (YYMMDD)
!     19791001  DATE WRITTEN
!     19890831  Modified array declarations.  (WRB)
!     19890831  REVISION DATE from Version 3.2
!     19891214  Prologue converted to Version 4.0 format.  (BAB)
!     19920310  Corrected definition of LX in DESCRIPTION.  (WRB)
!     19920501  Reformatted the REFERENCES section.  (WRB)
! ### END PROLOGUE  DCOPY
recursive subroutine dcopy(N,Dx,Incx,Dy,Incy)
    !
    integer , intent(in) :: N
    real(wp) , intent(in) :: Dx(*)
    integer , intent(in) :: Incx
    real(wp) , intent(out) :: Dy(*)
    integer , intent(in) :: Incy
    !
    integer :: i , ix , iy , m , mp1 , ns
       !
    if ( N<=0 ) return
    if ( Incx==Incy ) then
        if ( Incx<1 ) then
        elseif ( Incx==1 ) then
            !
            !      Code for both increments equal to 1.
            !
            !      Clean-up loop so remaining vector length is a multiple of 7.
            !
            m = mod(N,7)
            if ( m/=0 ) then
                do i = 1 , m
                    Dy(i) = Dx(i)
                enddo
                if ( N<7 ) return
            endif
            mp1 = m + 1
            do i = mp1 , N , 7
                Dy(i) = Dx(i)
                Dy(i+1) = Dx(i+1)
                Dy(i+2) = Dx(i+2)
                Dy(i+3) = Dx(i+3)
                Dy(i+4) = Dx(i+4)
                Dy(i+5) = Dx(i+5)
                Dy(i+6) = Dx(i+6)
            enddo
            return
        else
            !
            !      Code for equal, positive, non-unit increments.
            !
            ns = N*Incx
            do i = 1 , ns , Incx
                Dy(i) = Dx(i)
            enddo
            return
        endif
    endif
    !
    !      Code for unequal or nonpositive increments.
    !
    ix = 1
    iy = 1
    if ( Incx<0 ) ix = (-N+1)*Incx + 1
    if ( Incy<0 ) iy = (-N+1)*Incy + 1
    do i = 1 , N
        Dy(iy) = Dx(ix)
        ix = ix + Incx
        iy = iy + Incy
    enddo

end subroutine dcopy

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!!   ddot(3f) - [M_odepack::matrix] Compute the inner product of two vectors.
!!
!!### DESCRIPTION
!!   Returns the dot product of double precision DX and DY.
!!   DDOT = sum for I = 0 to N-1 of  DX(LX+I*INCX) * DY(LY+I*INCY),
!!   where LX = 1 if INCX .GE. 0, else LX = 1+(1-N)*INCX, and LY is
!!   defined in a similar way using INCY.
!!
!!   Description of Parameters
!!
!!### INPUT
!!   N
!!
!!   :   number of elements in input vector(s)
!!
!!   DX
!!
!!   :   double precision vector with N elements
!!   INCX
!!
!!   :   storage spacing between elements of DX
!!
!!   DY
!!   :   double precision vector with N elements
!!
!!   INCY
!!   :   storage spacing between elements of DY
!!
!!### OUTPUT
!!
!!   DDOT
!!   :   double precision dot product (zero if N .LE. 0)
!!
!!### REFERENCES
!!#### B L A S  Subprogram
!!   C. L. Lawson, R. J. Hanson, D. R. Kincaid and F. T.
!!   Krogh, Basic linear algebra subprograms for Fortran
!!   usage, Algorithm No. 539, Transactions on Mathematical
!!   Software 5, 3 (September 1979), pp. 308-323.
!!
! ### BEGIN PROLOGUE  DDOT
! ### PURPOSE  Compute the inner product of two vectors.
! ### CATEGORY  D1A4
! ### TYPE      DOUBLE PRECISION (SDOT-S, DDOT-D, CDOTU-C)
! ### KEYWORDS  BLAS, INNER PRODUCT, LINEAR ALGEBRA, VECTOR
! ### AUTHOR  Lawson, C. L., (JPL)
!            Hanson, R. J., (SNLA)
!            Kincaid, D. R., (U. of Texas)
!            Krogh, F. T., (JPL)
! ### ROUTINES CALLED  (NONE)
! ### REVISION HISTORY  (YYMMDD)
!     19791001  DATE WRITTEN
!     19890831  Modified array declarations.  (WRB)
!     19890831  REVISION DATE from Version 3.2
!     19891214  Prologue converted to Version 4.0 format.  (BAB)
!     19920310  Corrected definition of LX in DESCRIPTION.  (WRB)
!     19920501  Reformatted the REFERENCES section.  (WRB)
! ### END PROLOGUE  DDOT

pure recursive function ddot(N,Dx,Incx,Dy,Incy)
    !
    real(wp)            :: ddot
    integer,intent(in)       :: N
    real(wp),intent(in) :: Dx(*)
    integer,intent(in)       :: Incx
    real(wp),intent(in) :: Dy(*)
    integer, intent(in)      :: Incy
    !
    integer :: i, ix, iy, m, mp1, ns
    !
    ddot = 0.0_wp
    if ( N<=0 ) return
    if ( Incx==Incy ) then
        if ( Incx<1 ) then
        elseif ( Incx==1 ) then
            !
            !      Code for both increments equal to 1.
            !
            !      Clean-up loop so remaining vector length is a multiple of 5.
            !
            m = mod(N,5)
            if ( m/=0 ) then
                do i = 1 , m
                    ddot = ddot + Dx(i)*Dy(i)
                enddo
                if ( N<5 ) return
            endif
            mp1 = m + 1
            do i = mp1 , N , 5
                ddot = ddot + Dx(i)*Dy(i) + Dx(i+1)*Dy(i+1) + Dx(i+2)*Dy(i+2) + Dx(i+3)*Dy(i+3) + Dx(i+4)*Dy(i+4)
            enddo
            return
        else
            !
            !      Code for equal, positive, non-unit increments.
            !
            ns = N*Incx
            do i = 1 , ns , Incx
                ddot = ddot + Dx(i)*Dy(i)
            enddo
            return
        endif
    endif
    !
    !      Code for unequal or nonpositive increments.
    !
    ix = 1
    iy = 1
    if ( Incx<0 ) ix = (-N+1)*Incx + 1
    if ( Incy<0 ) iy = (-N+1)*Incy + 1

    do i = 1 , N
        ddot = ddot + Dx(ix)*Dy(iy)
        ix = ix + Incx
        iy = iy + Incy
    enddo
end function ddot

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!!   dgbfa(3f) - [M_odepack::matrix] Factor a band matrix using Gaussian
!!   elimination.
!!
!!    subroutine dgbfa(Abd,Lda,N,Ml,Mu,Ipvt,Info)
!!    real(kind=dp),intent(inout) :: Abd(Lda,*)
!!    integer,intent(in)    :: Lda
!!    integer,intent(in)    :: N
!!    integer,intent(in)    :: Ml
!!    integer,intent(in)    :: Mu
!!    integer,intent(inout) :: Ipvt(*)
!!    integer,intent(out)   :: Info
!!
!!### DESCRIPTION
!!
!!   DGBFA factors a double precision band matrix by elimination.
!!
!!   DGBFA is usually called by DGBCO, but it can be called
!!   directly with a saving in time if  RCOND  is not needed.
!!
!!### On Entry
!!
!!   ABD
!!
!!   :   contains the matrix in band storage.  The columns
!!   of the matrix are stored in the columns of  ABD  and
!!   the diagonals of the matrix are stored in rows
!!   ML+1 through 2*ML+MU+1 of  ABD .
!!   See the comments below for details.
!!
!!   LDA
!!
!!   :   the leading dimension of the array  ABD .
!!   LDA must be .GE. 2*ML + MU + 1 .
!!
!!   N
!!
!!   :   the order of the original matrix.
!!
!!   ML
!!
!!   :   number of diagonals below the main diagonal.
!!   0 .LE. ML .LT.  N .
!!
!!   MU
!!
!!   :   number of diagonals above the main diagonal.
!!   0 .LE. MU .LT.  N .
!!   More efficient if  ML .LE. MU .
!!
!!### On Return
!!
!!   ABD
!!
!!   :   an upper triangular matrix in band storage and
!!   the multipliers which were used to obtain it.
!!   The factorization can be written  A = L*U  where
!!   L  is a product of permutation and unit lower
!!   triangular matrices and  U  is upper triangular.
!!
!!   IPVT
!!
!!   :   an integer vector of pivot indices.
!!
!!   INFO
!!
!!        = 0  normal value.
!!        = K  if  U(K,K) .EQ. 0.0 .  This is not an error
!!             condition for this subroutine, but it does
!!             indicate that DGBSL will divide by zero if
!!             called.  Use  RCOND  in DGBCO for a reliable
!!             indication of singularity.
!!
!!#### Band Storage
!!
!!   If  A  is a band matrix, the following program segment
!!   will set up the input.
!!
!!       ML = (band width below the diagonal)
!!       MU = (band width above the diagonal)
!!       M = ML + MU + 1
!!       DO J = 1, N
!!            I1 = MAX(1, J-MU)
!!            I2 = MIN(N, J+ML)
!!            DO I = I1, I2
!!                K = I - J + M
!!                ABD(K,J) = A(I,J)
!!            ENDDO
!!       ENDDO
!!
!!   This uses rows ML+1 through 2*ML+MU+1 of ABD.
!!   In addition, the first ML rows in ABD are used for
!!   elements generated during the triangularization.
!!   The total number of rows needed in ABD is 2*ML+MU+1.
!!   The ML+MU by ML+MU upper left triangle and the
!!   ML by ML lower right triangle are not referenced.
!!
!!### REFERENCES
!!   J. J. Dongarra, J. R. Bunch, C. B. Moler, and G. W.
!!   Stewart, LINPACK Users' Guide, SIAM, 1979.
!!
! ### CATEGORY  D2A2
! ### TYPE      DOUBLE PRECISION (SGBFA-S, DGBFA-D, CGBFA-C)
! ### KEYWORDS  BANDED, LINEAR ALGEBRA, LINPACK, MATRIX FACTORIZATION
! ### AUTHOR  Moler, C. B., (U. of New Mexico)
! ### ROUTINES CALLED  DAXPY, DSCAL, IDAMAX
! ### REVISION HISTORY  (YYMMDD)
!     19780814  DATE WRITTEN
!     19890531  Changed all specific intrinsics to generic.  (WRB)
!     19890831  Modified array declarations.  (WRB)
!     19890831  REVISION DATE from Version 3.2
!     19891214  Prologue converted to Version 4.0 format.  (BAB)
!     19900326  Removed duplicate information from DESCRIPTION section.
!               (WRB)
!     19920501  Reformatted the REFERENCES section.  (WRB)
!
recursive subroutine dgbfa(Abd,Lda,N,Ml,Mu,Ipvt,Info)
    !
    integer , intent(in) :: Lda
    real(wp) , intent(inout) :: Abd(Lda,*)
    integer , intent(in) :: N
    integer , intent(in) :: Ml
    integer , intent(in) :: Mu
    integer , intent(inout) :: Ipvt(*)
    integer , intent(out) :: Info
    !
    integer :: i , i0 , j , j0 , j1 , ju , jz , k , kp1 , l , lm , m , mm , nm1
    real(wp) :: t
    !
    m = Ml + Mu + 1
    Info = 0
    !
    !      ZERO INITIAL FILL-IN COLUMNS
    !
    j0 = Mu + 2
    j1 = min(N,m) - 1
    if ( j1>=j0 ) then
        do jz = j0 , j1
            i0 = m + 1 - jz
            do i = i0 , Ml
                Abd(i,jz) = 0.0_wp
            enddo
        enddo
    endif
    jz = j1
    ju = 0
    !
    !      GAUSSIAN ELIMINATION WITH PARTIAL PIVOTING
    !
    nm1 = N - 1
    if ( nm1>=1 ) then
        do k = 1 , nm1
            kp1 = k + 1
            !
            !         ZERO NEXT FILL-IN COLUMN
            !
            jz = jz + 1
            if ( jz<=N ) then
                if ( Ml>=1 ) then
                    do i = 1 , Ml
                        Abd(i,jz) = 0.0_wp
                    enddo
                endif
            endif
            !
            !         FIND L = PIVOT INDEX
            !
            lm = min(Ml,N-k)
            l = idamax(lm+1,Abd(m,k),1) + m - 1
            Ipvt(k) = l + k - m
            !
            !         ZERO PIVOT IMPLIES THIS COLUMN ALREADY TRIANGULARIZED
            !
            if ( Abd(l,k)==0.0_wp ) then
                Info = k
            else
                !
                !            INTERCHANGE IF NECESSARY
                !
                if ( l/=m ) then
                    t = Abd(l,k)
                    Abd(l,k) = Abd(m,k)
                    Abd(m,k) = t
                endif
                !
                !            COMPUTE MULTIPLIERS
                !
                t = -1.0_wp/Abd(m,k)
                call dscal(lm,t,Abd(m+1,k),1)
                !
                !            ROW ELIMINATION WITH COLUMN INDEXING
                !
                ju = min(max(ju,Mu+Ipvt(k)),N)
                mm = m
                if ( ju>=kp1 ) then
                    do j = kp1 , ju
                        l = l - 1
                        mm = mm - 1
                        t = Abd(l,j)
                        if ( l/=mm ) then
                            Abd(l,j) = Abd(mm,j)
                            Abd(mm,j) = t
                        endif
                        call daxpy(lm,t,Abd(m+1,k),1,Abd(mm+1,j),1)
                    enddo
                endif
            endif
        enddo
    endif
    Ipvt(N) = N
    if ( Abd(m,N)==0.0_wp ) Info = N
end subroutine dgbfa

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!!  dgbsl(3f) - [M_odepack::Matrix] Solve the real band system A*X=B or
!!              TRANS(A)*X=B using the factors computed by DGBCO(3f) or DGBFA().
!!### SYNOPSIS
!!         subroutine dgbsl(Abd,Lda,N,Ml,Mu,Ipvt,B,Job)
!!
!!         integer,intent(in)          :: Lda
!!         real(kind=dp)               :: Abd(Lda,*)
!!         integer,intent(in)          :: N
!!         integer,intent(in)          :: Ml
!!         integer,intent(in)          :: Mu
!!         integer,intent(in)          :: Ipvt(*)
!!         real(kind=dp),intent(inout) :: B(*)
!!         integer,intent(in)          :: Job
!!
!!### DESCRIPTION
!!
!!     DGBSL solves the double precision band system
!!
!!          A * X = B  or  TRANS(A) * X = B
!!
!!     using the factors computed by DGBCO or DGBFA.
!!
!!     To compute  INVERSE(A) * C  where  C  is a matrix
!!     with  P  columns
!!
!!           CALL DGBCO(ABD,LDA,N,ML,MU,IPVT,RCOND,Z)
!!           IF (RCOND is too small) GO TO ...
!!           DO J = 1, P
!!              CALL DGBSL(ABD,LDA,N,ML,MU,IPVT,C(1,J),0)
!!           ENDDO
!!
!!### Error Condition
!!
!!     A division by zero will occur if the input factor contains a
!!     zero on the diagonal.  Technically this indicates singularity
!!     but it is often caused by improper arguments or improper
!!     setting of LDA .  It will not occur if the subroutines are
!!     called correctly and if DGBCO has set RCOND .GT. 0.0
!!     or DGBFA has set INFO .EQ. 0 .
!!
!!### ON ENTRY
!!
!!   ABD
!!
!!   :   the output from DGBCO(3f) or DGBFA(3f).
!!
!!   LDA
!!
!!   :   the leading dimension of the array ABD .
!!
!!   N
!!
!!   :   the order of the original matrix.
!!
!!   ML
!!
!!   :   number of diagonals below the main diagonal.
!!
!!   MU
!!
!!   :   number of diagonals above the main diagonal.
!!
!!   IPVT
!!
!!   :   the pivot vector from DGBCO(3f) or DGBFA(3f).
!!
!!   B
!!
!!   :   the right hand side vector.
!!
!!   JOB
!!   :
!!        = 0         to solve  A*X = B ,
!!        = nonzero   to solve  TRANS(A)*X = B , where
!!                            TRANS(A)  is the transpose.
!!
!!### ON RETURN
!!
!!   B
!!
!!   :   the solution vector  X .
!!
!!### REFERENCES
!!   J. J. Dongarra, J. R. Bunch, C. B. Moler, and G. W.
!!   Stewart, LINPACK Users' Guide, SIAM, 1979.
!!
! ### PURPOSE  Solve the real band system A*X=B or TRANS(A)*X=B using
!             the factors computed by DGBCO or DGBFA.
! ### CATEGORY  D2A2
! ### TYPE      DOUBLE PRECISION (SGBSL-S, DGBSL-D, CGBSL-C)
! ### KEYWORDS  BANDED, LINEAR ALGEBRA, LINPACK, MATRIX, SOLVE
! ### AUTHOR  Moler, C. B., (U. of New Mexico)
! ### ROUTINES CALLED  DAXPY, DDOT
! ### REVISION HISTORY  (YYMMDD)
!     19780814  DATE WRITTEN
!     19890531  Changed all specific intrinsics to generic.  (WRB)
!     19890831  Modified array declarations.  (WRB)
!     19890831  REVISION DATE from Version 3.2
!     19891214  Prologue converted to Version 4.0 format.  (BAB)
!     19900326  Removed duplicate information from DESCRIPTION section.
!               (WRB)
!     19920501  Reformatted the REFERENCES section.  (WRB)
!
recursive subroutine dgbsl(Abd,Lda,N,Ml,Mu,Ipvt,B,Job)
    !
    integer,intent(in)          :: Lda
    real(wp)               :: Abd(Lda,*)
    integer,intent(in)          :: N
    integer,intent(in)          :: Ml
    integer,intent(in)          :: Mu
    integer,intent(in)          :: Ipvt(*)
    real(wp),intent(inout) :: B(*)
    integer,intent(in)          :: Job
    !
    integer :: k,kb,l,la,lb,lm,m,nm1
    real(wp) :: t
    !
    m = Mu + Ml + 1
    nm1 = N - 1
    if ( Job/=0 ) then
        !
        !         JOB = NONZERO, SOLVE  TRANS(A) * X = B
        !         FIRST SOLVE  TRANS(U)*Y = B
        !
        do k = 1 , N
            lm = min(k,m) - 1
            la = m - lm
            lb = k - lm
            t = ddot(lm,Abd(la,k),1,B(lb),1)
            B(k) = (B(k)-t)/Abd(m,k)
        enddo
        !
        !         NOW SOLVE TRANS(L)*X = Y
        !
        if ( Ml/=0 ) then
            if ( nm1>=1 ) then
                do kb = 1 , nm1
                    k = N - kb
                    lm = min(Ml,N-k)
                    B(k) = B(k) + ddot(lm,Abd(m+1,k),1,B(k+1),1)
                    l = Ipvt(k)
                    if ( l==k ) cycle
                    t = B(l)
                    B(l) = B(k)
                    B(k) = t
                enddo
            endif
        endif
    else
        !
        !         JOB = 0 , SOLVE  A * X = B
        !         FIRST SOLVE L*Y = B
        !
        if ( Ml/=0 ) then
            if ( nm1>=1 ) then
                do k = 1 , nm1
                    lm = min(Ml,N-k)
                    l = Ipvt(k)
                    t = B(l)
                    if ( l/=k ) then
                        B(l) = B(k)
                        B(k) = t
                    endif
                    call daxpy(lm,t,Abd(m+1,k),1,B(k+1),1)
                enddo
            endif
        endif
        !
        !         NOW SOLVE  U*X = Y
        !
        do kb = 1 , N
            k = N + 1 - kb
            B(k) = B(k)/Abd(m,k)
            lm = min(k,m) - 1
            la = m - lm
            lb = k - lm
            t = -B(k)
            call daxpy(lm,t,Abd(la,k),1,B(lb),1)
        enddo
    endif
end subroutine dgbsl

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
! ### NAME
!!   dgefa(3f) - [M_odepack::matrix] Factor a matrix using Gaussian elimination.
!!
!!      subroutine dgefa(A,Lda,N,Ipvt,Info)
!!      real(kind=dp),intent(inout) :: A(Lda,*)
!!      integer,intent(in)          :: Lda
!!      integer,intent(in)          :: N
!!      integer,intent(out)         :: Ipvt(*)
!!      integer,intent(out)         :: Info
!!
!!### DESCRIPTION
!!
!!   DGEFA factors a double precision matrix by Gaussian elimination.
!!
!!   DGEFA is usually called by DGECO, but it can be called
!!   directly with a saving in time if  RCOND  is not needed.
!!   (Time for DGECO) = (1 + 9/N)*(Time for DGEFA) .
!!
!!### OPTIONS
!!
!!   A
!!
!!   :   the matrix to be factored.
!!
!!   LDA
!!
!!   :   the leading dimension of the array  A .
!!
!!   N
!!
!!   :   the order of the matrix  A .
!!
!!### RETURNS
!!
!!   A
!!
!!   :   an upper triangular matrix and the multipliers
!!       which were used to obtain it.
!!       The factorization can be written  A = L*U  where
!!
!!   L
!!
!!   :   is a product of permutation and unit lower
!!       triangular matrices and  U  is upper triangular.
!!
!!   IPVT
!!
!!   :   an integer vector of pivot indices.
!!
!!   INFO
!!
!!   :
!!        = 0  normal value.
!!        = K  if  U(K,K) .EQ. 0.0 .  This is not an error
!!             condition for this subroutine, but it does
!!             indicate that DGESL or DGEDI will divide by zero
!!             if called.  Use  RCOND  in DGECO for a reliable
!!             indication of singularity.
!!
!!### REFERENCES
!!   J. J. Dongarra, J. R. Bunch, C. B. Moler, and G. W.
!!   Stewart, LINPACK Users' Guide, SIAM, 1979.
!!
! ### CATEGORY  D2A1
! ### TYPE      DOUBLE PRECISION (SGEFA-S, DGEFA-D, CGEFA-C)
! ### KEYWORDS  GENERAL MATRIX, LINEAR ALGEBRA, LINPACK,
!              MATRIX FACTORIZATION
! ### AUTHOR  Moler, C. B., (U. of New Mexico)
! ### ROUTINES CALLED  DAXPY, DSCAL, IDAMAX
! ### REVISION HISTORY  (YYMMDD)
!     19780814  DATE WRITTEN
!     19890831  Modified array declarations.  (WRB)
!     19890831  REVISION DATE from Version 3.2
!     19891214  Prologue converted to Version 4.0 format.  (BAB)
!     19900326  Removed duplicate information from DESCRIPTION section.
!             (WRB)
!     19920501  Reformatted the REFERENCES section.  (WRB)
!
recursive subroutine dgefa(A,Lda,N,Ipvt,Info)
    !
    integer,intent(in)          :: Lda
    real(wp),intent(inout) :: A(Lda,*)
    integer,intent(in)          :: N
    integer,intent(out)         :: Ipvt(*)
    integer,intent(out)         :: Info
    !
    integer :: j , k , kp1 , l , nm1
    real(wp) :: t
       !
       !      GAUSSIAN ELIMINATION WITH PARTIAL PIVOTING
       !
    Info = 0
    nm1 = N - 1
    if ( nm1>=1 ) then
        do k = 1 , nm1
            kp1 = k + 1
            !
            !         FIND L = PIVOT INDEX
            !
            l = idamax(N-k+1,A(k,k),1) + k - 1
            Ipvt(k) = l
            !
            !         ZERO PIVOT IMPLIES THIS COLUMN ALREADY TRIANGULARIZED
            !
            if ( A(l,k)==0.0_wp ) then
                Info = k
            else
                !
                !            INTERCHANGE IF NECESSARY
                !
                if ( l/=k ) then
                    t = A(l,k)
                    A(l,k) = A(k,k)
                    A(k,k) = t
                endif
                !
                !            COMPUTE MULTIPLIERS
                !
                t = -1.0_wp/A(k,k)
                call dscal(N-k,t,A(k+1,k),1)
                !
                !            ROW ELIMINATION WITH COLUMN INDEXING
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
end subroutine dgefa

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!!   dgesl(3f) - [M_odepack::matrix] Solve the real system A*X=B or TRANS(A)*X=B
!!               using the factors computed by DGECO or DGEFA.
!!### SYNOPSIS
!!    subroutine dgesl(A,Lda,N,Ipvt,B,Job)
!!    integer,intent(in)          :: Lda
!!    real(kind=dp)               :: A(Lda,*)
!!    integer,intent(in)          :: N
!!    integer,intent(in)          :: Ipvt(*)
!!    real(kind=dp),intent(inout) :: B(*)
!!    integer,intent(in)          :: Job
!!
!!### DESCRIPTION
!!
!!   DGESL solves the double precision system
!!
!!        A * X = B  or  TRANS(A) * X = B
!!
!!   using the factors computed by DGECO or DGEFA.
!!
!!#### Error Condition
!!
!!        A division by zero will occur if the input factor contains a
!!        zero on the diagonal.  Technically this indicates singularity
!!        but it is often caused by improper arguments or improper
!!        setting of LDA .  It will not occur if the subroutines are
!!        called correctly and if DGECO has set RCOND .GT. 0.0
!!        or DGEFA has set INFO .EQ. 0 .
!!
!!   To compute  INVERSE(A) * C  where  C  is a matrix
!!   with  P  columns
!!
!!           CALL DGECO(A,LDA,N,IPVT,RCOND,Z)
!!           IF (RCOND is too small) GO TO ...
!!           DO J = 1, P
!!              CALL DGESL(A,LDA,N,IPVT,C(1,J),0)
!!           ENDDO
!!
!!### ON ENTRY
!!
!!   A
!!
!!   :   the output from DGECO or DGEFA.
!!
!!   LDA
!!
!!   :   the leading dimension of the array  A .
!!
!!   N
!!
!!   :   the order of the matrix  A .
!!
!!   IPVT
!!
!!   :   the pivot vector from DGECO or DGEFA.
!!
!!   B
!!
!!   :   the right hand side vector.
!!
!!   JOB
!!   :
!!        = 0         to solve  A*X = B ,
!!        = nonzero   to solve  TRANS(A)*X = B  where
!!                    TRANS(A)  is the transpose.
!!
!!### ON RETURN
!!
!!   B
!!
!!   :   the solution vector  X .
!!
!!### REFERENCES
!!   J. J. Dongarra, J. R. Bunch, C. B. Moler, and G. W.
!!   Stewart, LINPACK Users' Guide, SIAM, 1979.
!!
!
! ### CATEGORY  D2A1
! ### TYPE      DOUBLE PRECISION (SGESL-S, DGESL-D, CGESL-C)
! ### KEYWORDS  LINEAR ALGEBRA, LINPACK, MATRIX, SOLVE
! ### AUTHOR  Moler, C. B., (U. of New Mexico)
! ### ROUTINES CALLED  DAXPY, DDOT
! ### REVISION HISTORY  (YYMMDD)
!     19780814  DATE WRITTEN
!     19890831  Modified array declarations.  (WRB)
!     19890831  REVISION DATE from Version 3.2
!     19891214  Prologue converted to Version 4.0 format.  (BAB)
!     19900326  Removed duplicate information from DESCRIPTION section.
!               (WRB)
!     19920501  Reformatted the REFERENCES section.  (WRB)
!
recursive subroutine dgesl(A,Lda,N,Ipvt,B,Job)
    !
    integer,intent(in)          :: Lda
    real(wp)               :: A(Lda,*)
    integer,intent(in)          :: N
    integer,intent(in)          :: Ipvt(*)
    real(wp),intent(inout) :: B(*)
    integer,intent(in)          :: Job
    !
    integer :: k , kb , l , nm1
    real(wp) :: t
    !
    nm1 = N - 1
    if ( Job==0 ) then
        !
        ! JOB = 0 , SOLVE  A * X = B
        ! FIRST SOLVE  L*Y = B
        !
        if ( nm1>=1 ) then
            do k = 1 , nm1
                l = Ipvt(k)
                t = B(l)
                if ( l/=k ) then
                    B(l) = B(k)
                    B(k) = t
                endif
                call daxpy(N-k,t,A(k+1,k),1,B(k+1),1)
            enddo
        endif
        !
        ! NOW SOLVE  U*X = Y
        !
        do kb = 1 , N
            k = N + 1 - kb
            B(k) = B(k)/A(k,k)
            t = -B(k)
            call daxpy(k-1,t,A(1,k),1,B(1),1)
        enddo
    else
        !
        ! JOB = NONZERO, SOLVE  TRANS(A) * X = B
        ! FIRST SOLVE  TRANS(U)*Y = B
        !
        do k = 1 , N
            t = ddot(k-1,A(1,k),1,B(1),1)
            B(k) = (B(k)-t)/A(k,k)
        enddo
        !
        ! NOW SOLVE TRANS(L)*X = Y
        !
        if ( nm1>=1 ) then
            do kb = 1 , nm1
                k = N - kb
                B(k) = B(k) + ddot(N-k,A(k+1,k),1,B(k+1),1)
                l = Ipvt(k)
                if ( l==k ) cycle
                t = B(l)
                B(l) = B(k)
                B(k) = t
            enddo
        endif
    endif
end subroutine dgesl

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!!   dnrm2(3f) - [M_odepack::matrix] Compute the Euclidean length (L2 norm) of a vector.
!!
!!### SYNOPSIS
!!      double precision function dnrm2(n,x,incx)
!!      integer,intent(in) :: incx,n
!!      double precision,intent(in) :: x(*)
!!
!!### DESCRIPTION
!!
!!   Euclidean norm of the N-vector stored in DX with storage
!!   increment INCX, so that
!!
!!        DNRM2 := sqrt( x'*x )
!!
!!### INPUT
!!
!!  N
!!  :   number of elements in input vector(s)
!!
!!  DX
!!  :   double precision vector with N elements
!>  dimensioned to at least ( 1 + ( N - 1 )*abs( INCX ) )
!!
!!  INCX
!!  :   storage spacing between elements of DX
!!
!!      + If INCX > 0, X(1+(i-1)*INCX) = x(i) for 1 <= i <= n
!!      + If INCX < 0, X(1-(n-i)*INCX) = x(i) for 1 <= i <= n
!!      + If INCX = 0, x isn't a vector so there is no need to call
!!        this subroutine.  If you call it anyway, it will count x(1)
!!        in the vector norm N times.
!!
!!### OUTPUT
!!
!!  DNRM2
!!  :   double precision result (zero if N .LE. 0)
!-----------------------------------------------------------------------------------------------------------------------------------
! ### REFERENCES
! #### B L A S  Subprogram
!    C. L. Lawson, R. J. Hanson, D. R. Kincaid and F. T.
!    Krogh, Basic linear algebra subprograms for Fortran
!    usage, Algorithm No. 539, Transactions on Mathematical
!    Software 5, 3 (September 1979), pp. 308-323.
!
! ### CATEGORY  D1A3B
! ### TYPE      DOUBLE PRECISION (SNRM2-S, DNRM2-D, SCNRM2-C)
! ### KEYWORDS  BLAS, EUCLIDEAN LENGTH, EUCLIDEAN NORM, L2,
!               LINEAR ALGEBRA, UNITARY, VECTOR
! ### AUTHOR  Lawson, C. L., (JPL)
!             Hanson, R. J., (SNLA)
!             Kincaid, D. R., (U. of Texas)
!             Krogh, F. T., (JPL)
! ### ROUTINES CALLED  (NONE)
! ### REVISION HISTORY  (YYMMDD)
!     19791001  DATE WRITTEN
!     19890531  Changed all specific intrinsics to generic.  (WRB)
!     19890831  Modified array declarations.  (WRB)
!     19890831  REVISION DATE from Version 3.2
!     19891214  Prologue converted to Version 4.0 format.  (BAB)
!     19920501  Reformatted the REFERENCES section.  (WRB)
!
!  Authors:
!  ========
!
!   author Edward Anderson, Lockheed Martin
!   date August 2016
!
!   ingroup single_blas_level1
!
!  Contributors:
!  ==================
!
!  Weslley Pereira, University of Colorado Denver, USA
!
!  Further Details:
!  =====================
!
!   Anderson E. (2017)
!   Algorithm 978: Safe Scaling in the Level 1 BLAS
!   ACM Trans Math Softw 44:1--28
!   https://doi.org/10.1145/3061665
!
!   Blue, James L. (1978)
!   A Portable Fortran Program to Find the Euclidean Norm of a Vector
!   ACM Trans Math Softw 4:15--23
!   https://doi.org/10.1145/355769.355771
!
!-----------------------------------------------------------------------------------------------------------------------------------
pure recursive function DNRM2( n, x, incx )
    real(wp) :: DNRM2
    !
    !  -- Reference BLAS level1 routine (version 3.9.1) --
    !  -- Reference BLAS is a software package provided by Univ. of Tennessee,    --
    !  -- Univ. of California Berkeley, Univ. of Colorado Denver and NAG Ltd..--
    !     March 2021
    !
    !  .. Constants ..
    real(wp), parameter :: zero = 0.0_wp
    real(wp), parameter :: one  = 1.0_wp
    real(wp), parameter :: maxN = huge(0.0_wp)
    !  ..
    !  .. Blue's ccaling constants ..
    real(wp), parameter :: tsml = real(radix(0.0_wp), wp)**ceiling( &
        (minexponent(0.0_wp) - 1) * 0.5_wp)
    real(wp), parameter :: tbig = real(radix(0.0_wp), wp)**floor( &
        (maxexponent(0.0_wp) - digits(0.0_wp) + 1) * 0.5_wp)
    real(wp), parameter :: ssml = real(radix(0.0_wp), wp)**( - floor( &
        (minexponent(0.0_wp) - 1) * 0.5_wp))
    real(wp), parameter :: sbig = real(radix(0.0_wp), wp)**( - ceiling( &
        (maxexponent(0.0_wp) - digits(0.0_wp) + 1) * 0.5_wp))
    !  ..
    !  .. Scalar Arguments ..
    integer,intent(in) :: incx, n
    !  ..
    !  .. Array Arguments ..
    real(wp),intent(in) :: x(*)
    !  ..
    !  .. Local Scalars ..
    integer :: i, ix
    logical :: notbig
    real(wp) :: abig, amed, asml, ax, scl, sumsq, ymax, ymin
    !
    !  Quick return if possible
    !
    DNRM2 = zero
    if ( n <= 0 ) return
    !
    scl = one
    sumsq = zero
    !
    !  Compute the sum of squares in 3 accumulators:
    !     abig -- sums of squares scaled down to avoid overflow
    !     asml -- sums of squares scaled up to avoid underflow
    !     amed -- sums of squares that do not require scaling
    !  The thresholds and multipliers are
    !     tbig -- values bigger than this are scaled down by sbig
    !     tsml -- values smaller than this are scaled up by ssml
    !
    notbig = .true.
    asml = zero
    amed = zero
    abig = zero
    ix = 1
    if ( incx < 0 ) ix = 1 - (n-1)*incx
    do i = 1, n
        ax = abs(x(ix))
        if (ax > tbig) then
            abig = abig + (ax*sbig)**2
            notbig = .false.
        else if (ax < tsml) then
            if (notbig) asml = asml + (ax*ssml)**2
        else
            amed = amed + ax**2
        end if
        ix = ix + incx
    end do
    !
    !  Combine abig and amed or amed and asml if more than one
    !  accumulator was used.
    !
    if (abig > zero) then
        !
        !     Combine abig and amed if abig > 0.
        !
        if ( (amed > zero) .or. (amed > maxN) .or. (amed /= amed) ) then
            abig = abig + (amed*sbig)*sbig
        end if
        scl = one / sbig
        sumsq = abig
    else if (asml > zero) then
        !
        !     Combine amed and asml if asml > 0.
        !
        if ( (amed > zero) .or. (amed > maxN) .or. (amed /= amed) ) then
            amed = sqrt(amed)
            asml = sqrt(asml) / ssml
            if (asml > amed) then
                ymin = amed
                ymax = asml
            else
                ymin = asml
                ymax = amed
            end if
            scl = one
            sumsq = ymax**2*( one + (ymin/ymax)**2 )
        else
            scl = one / ssml
            sumsq = asml
        end if
    else
        !
        !     Otherwise all values are mid-range
        !
        scl = one
        sumsq = amed
    end if
    DNRM2 = scl*sqrt( sumsq )
    return
end function
!-----------------------------------------------------------------------------------------------------------------------------------

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!!   dscal(3f) - [M_odepack::matrix] Multiply a vector by a constant.
!!
!!### SYNOPSIS
!!    subroutine dscal(N,Da,Dx,Incx)
!!    integer , intent(in) :: N
!!    real(kind=dp) , intent(in) :: Da
!!    real(kind=dp) , intent(inout) , dimension(*) :: Dx
!!    integer , intent(in) :: Incx
!!
!!### DESCRIPTION
!!
!!   Replace double precision DX by double precision DA*DX.
!!   For I = 0 to N-1, replace DX(IX+I*INCX) with  DA * DX(IX+I*INCX),
!!   where IX = 1 if INCX .GE. 0, else IX = 1+(1-N)*INCX.
!!
!!### OPTIONS
!!
!!   N
!!   :   number of elements in input vector(s)
!!
!!   DA
!!   :   double precision scale factor
!!
!!   DX
!!   :   double precision vector with N elements
!!
!!   INCX
!!   :   storage spacing between elements of DX
!!
!!### RETURNS
!!
!!   DX
!!   :   double precision result (unchanged if N.LE.0)
!!
!!### REFERENCES
!!#### B L A S  Subprogram
!!
!!   C. L. Lawson, R. J. Hanson, D. R. Kincaid and F. T.
!!   Krogh, Basic linear algebra subprograms for Fortran
!!   usage, Algorithm No. 539, Transactions on Mathematical
!!   Software 5, 3 (September 1979), pp. 308-323.
!!
! ### CATEGORY  D1A6
! ### TYPE      DOUBLE PRECISION (SSCAL-S, DSCAL-D, CSCAL-C)
! ### KEYWORDS  BLAS, LINEAR ALGEBRA, SCALE, VECTOR
! ### AUTHOR  Lawson, C. L., (JPL)
!             Hanson, R. J., (SNLA)
!             Kincaid, D. R., (U. of Texas)
!             Krogh, F. T., (JPL)
! ### ROUTINES CALLED  (NONE)
! ### REVISION HISTORY  (YYMMDD)
!     19791001  DATE WRITTEN
!     19890831  Modified array declarations.  (WRB)
!     19890831  REVISION DATE from Version 3.2
!     19891214  Prologue converted to Version 4.0 format.  (BAB)
!     19900821  Modified to correct problem with a negative increment.
!               (WRB)
!     19920501  Reformatted the REFERENCES section.  (WRB)
!
recursive subroutine dscal(N,Da,Dx,Incx)
    !
    integer,intent(in)          :: N
    real(wp),intent(in)    :: Da
    real(wp),intent(inout) :: Dx(*)
    integer,intent(in)          :: Incx
    !
    integer :: i , ix , m , mp1
    !
    if ( N<=0 ) return
    if ( Incx==1 ) then
        !
        !     Code for increment equal to 1.
        !
        !     Clean-up loop so remaining vector length is a multiple of 5.
        !
        m = mod(N,5)
        if ( m/=0 ) then
            do i = 1 , m
                Dx(i) = Da*Dx(i)
            enddo
            if ( N<5 ) return
        endif
        mp1 = m + 1
        do i = mp1 , N , 5
            Dx(i) = Da*Dx(i)
            Dx(i+1) = Da*Dx(i+1)
            Dx(i+2) = Da*Dx(i+2)
            Dx(i+3) = Da*Dx(i+3)
            Dx(i+4) = Da*Dx(i+4)
        enddo
    else
        !
        !     Code for increment not equal to 1.
        !
        ix = 1
        if ( Incx<0 ) ix = (-N+1)*Incx + 1
        do i = 1 , N
            Dx(ix) = Da*Dx(ix)
            ix = ix + Incx
        enddo
        return
    endif
end subroutine dscal

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!! idamax(3f) - [M_odepack::matrix] Find the smallest index of that
!! component of a vector having the maximum magnitude.
!!
!!### SYNOPSIS
!!    function idamax(n,dx,incx)
!!    integer                  :: idamax
!!    integer,intent(in)       :: n
!!    real(kind=dp),intent(in) :: dx(*)
!!    integer , intent(in)     :: incx
!!
!!### DESCRIPTION
!!
!!  Find smallest index of maximum magnitude of double precision DX.
!!  IDAMAX = first I, I = 1 to N, to maximize ABS(DX(IX+(I-1)*INCX)),
!!  where IX = 1 if INCX .GE. 0, else IX = 1+(1-N)*INCX.
!!
!!### OPTIONS
!!
!!   N
!!   :   number of elements in input vector(s)
!!
!!   DX
!!   :   double precision vector with N elements
!!
!!   INCX
!!   :   storage spacing between elements of DX
!!
!!### RETURNS
!!
!!   IDAMAX
!!   :   smallest index (zero if N .LE. 0)
!!
!!### REFERENCES
!!#### B L A S  Subprogram
!!
!!   C. L. Lawson, R. J. Hanson, D. R. Kincaid and F. T.
!!   Krogh, Basic linear algebra subprograms for Fortran
!!   usage, Algorithm No. 539, Transactions on Mathematical
!!   Software 5, 3 (September 1979), pp. 308-323.
!!
! ### CATEGORY  D1A2
! ### TYPE      DOUBLE PRECISION (ISAMAX-S, IDAMAX-D, ICAMAX-C)
! ### KEYWORDS  BLAS, LINEAR ALGEBRA, MAXIMUM COMPONENT, VECTOR
! ### AUTHOR  Lawson, C. L., (JPL)
!            Hanson, R. J., (SNLA)
!            Kincaid, D. R., (U. of Texas)
!            Krogh, F. T., (JPL)
! ### ROUTINES CALLED  (NONE)
! ### REVISION HISTORY  (YYMMDD)
!     19791001  DATE WRITTEN
!     19890531  Changed all specific intrinsics to generic.  (WRB)
!     19890531  REVISION DATE from Version 3.2
!     19891214  Prologue converted to Version 4.0 format.  (BAB)
!     19900821  Modified to correct problem with a negative increment.
!               (WRB)
!     19920501  Reformatted the REFERENCES section.  (WRB)
!
recursive function idamax(N,Dx,Incx)
    !
    integer                  :: idamax
    integer,intent(in)       :: N
    real(wp),intent(in) :: Dx(*)
    integer,intent(in)       :: Incx
    !
    real(wp)            :: dmax , xmag
    integer                  :: i , ix
    !
    idamax = 0
    if (n .le. 0) return
    idamax = 1
    if (n .eq. 1) return

    if (incx .ne. 1) then
        !
        !     Code for increments not equal to 1.
        !
        ix = 1
        if (incx .lt. 0) ix = (-n+1)*incx + 1
        dmax = abs(dx(ix))
        ix = ix + incx
        do i = 2,n
            xmag = abs(dx(ix))
            if (xmag .gt. dmax) then
                idamax = i
                dmax = xmag
            endif
            ix = ix + incx
        enddo
    else
        !
        !     Code for increments equal to 1.
        !
        dmax = abs(dx(1))
        do i = 2,n
            xmag = abs(dx(i))
            if (xmag .gt. dmax) then
                idamax = i
                dmax = xmag
            endif
        enddo
    endif

end function idamax

end module odepack_linalg
