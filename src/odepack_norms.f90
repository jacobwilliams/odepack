!> Weighted norms and error weights.
module odepack_norms
use odepack_kinds, only: wp
implicit none
private
public :: dbnorm
public :: dewset
public :: dfnorm
public :: dmnorm
public :: dvnorm
contains
!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!! dvnorm(3f) - [M_odepack] Weighted root-mean-square vector norm.
!!
!!### DESCRIPTION
!!  This function routine computes the weighted root-mean-square norm
!!  of the vector of length N contained in the array V, with weights
!!  contained in the array W of length N:
!!
!!        DVNORM = SQRT( (1/N) * SUM( V(i)*W(i) )**2 )
!!
!-----------------------------------------------------------------------
! ### SUBSIDIARY
! ### TYPE      real(kind=dp) (SVNORM-S, DVNORM-D)
! ### AUTHOR  Hindmarsh, Alan C., (LLNL)
! ### SEE ALSO  DLSODE
! ### ROUTINES CALLED  (NONE)
! ### REVISION HISTORY  (YYMMDD)
!     19791129  DATE WRITTEN
!     19890501  Modified prologue to SLATEC/LDOC format.  (FNF)
!     19890503  Minor cosmetic changes.  (FNF)
!     19930809  Renamed to allow single/real(kind=dp) versions. (ACH)
!-----------------------------------------------------------------------
pure recursive function dvnorm (n, v, w)
    integer,intent(in)       :: n
    real(wp),intent(in) :: v(n)
    real(wp),intent(in) :: w(n)
    real(wp)            :: dvnorm

    integer                  :: i
    real(wp)            :: sum

    sum = 0.0_wp
    do i = 1,n
        sum = sum + (v(i)*w(i))**2
    enddo
    dvnorm = sqrt(sum/n)

end function dvnorm

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This function routine computes the weighted max-norm
!! of the vector of length N contained in the array V, with weights
!! contained in the array w of length N:
!!   DMNORM = MAX(i=1,...,N) ABS(V(i))*W(i)
!-----------------------------------------------------------------------
pure recursive function dmnorm (n, v, w)
    integer,intent(in)       :: n
    real(wp),intent(in) :: v(n)
    real(wp),intent(in) :: w(n)
    real(wp) :: dmnorm

    integer       :: i
    real(wp) :: vm

    vm = 0.0_wp

    do i = 1,n
        vm = max(vm,abs(v(i))*w(i))
    enddo

    dmnorm = vm
end function dmnorm

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This function computes the norm of a full N by N matrix,
!! stored in the array A, that is consistent with the weighted max-norm
!! on vectors, with weights stored in the array W:
!!
!!     DFNORM = MAX(i=1,...,N) ( W(i) * Sum(j=1,...,N) ABS(a(i,j))/W(j) )
!-----------------------------------------------------------------------
pure recursive function dfnorm (n, a, w)
    integer,intent(in)       :: n
    real(wp),intent(in) :: a(n,n)
    real(wp),intent(in) :: w(n)
    real(wp)            :: dfnorm

    real(wp) an, sum
    integer i, j

    an = 0.0_wp
    do i = 1,n
        sum = 0.0_wp
        do j = 1,n
            sum = sum + abs(a(i,j))/w(j)
        enddo
        an = max(an,sum*w(i))
    enddo
    dfnorm = an
end function dfnorm

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!! This function computes the norm of a banded N by N matrix,
!! stored in the array A, that is consistent with the weighted max-norm
!! on vectors, with weights stored in the array W.
!! ML and MU are the lower and upper half-bandwidths of the matrix.
!! NRA is the first dimension of the A array, NRA .ge. ML+MU+1.
!! In terms of the matrix elements a(i,j), the norm is given by:
!!
!!     DBNORM = MAX(i=1,...,N) ( W(i) * Sum(j=1,...,N) ABS(a(i,j))/W(j) )
!!
!-----------------------------------------------------------------------
pure recursive function dbnorm (n, a, nra, ml, mu, w)
    integer,intent(in)       :: n
    integer,intent(in)       :: nra
    real(wp),intent(in) :: a(nra,n)
    integer,intent(in)       :: ml
    integer,intent(in)       :: mu
    real(wp),intent(in) :: w(n)
    real(wp)            :: dbnorm

    integer :: i, i1, jlo, jhi, j
    real(wp) :: an, sum

    an = 0.0_wp

    do i = 1,n
        sum = 0.0_wp
        i1 = i + mu + 1
        jlo = max(i-ml,1)
        jhi = min(i+mu,n)

        do j = jlo,jhi
            sum = sum + abs(a(i1-j,j))/w(j)
        enddo

        an = max(an,sum*w(i))
    enddo

    dbnorm = an

end function dbnorm

!----------------------------------------------------------------------------------------------------------------------------------!
!----------------------------------------------------------------------------------------------------------------------------------!
!()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()()!
!----------------------------------------------------------------------------------------------------------------------------------!
!>
!!### NAME
!!   dewset(3f) - [M_odepack] Set error weight vector.
!!
!!### SYNOPSIS
!!        subroutine dewset(N,Itol,Rtol,Atol,Ycur,Ewt)
!!        integer,intent(in)        :: N
!!        integer,intent(in)        :: Itol
!!        real(kind=dp),intent(in)  :: Rtol(*)
!!        real(kind=dp),intent(in)  :: Atol(*)
!!        real(kind=dp),intent(in)  :: Ycur(N)
!!        real(kind=dp),intent(out) :: Ewt(N)
!!
!!### DESCRIPTION
!!  This subroutine sets the error weight vector EWT according to
!!
!!       EWT(i) = RTOL(i)*ABS(YCUR(i)) + ATOL(i),  i = 1,...,N,
!!
!!  with the subscript on RTOL and/or ATOL possibly replaced by 1 above,
!!  depending on the value of ITOL.
!!
! ### SUBSIDIARY
! ### PURPOSE  Set error weight vector.
! ### TYPE      DOUBLE PRECISION (SEWSET-S, DEWSET-D)
! ### AUTHOR  Hindmarsh, Alan C., (LLNL)
! ### DESCRIPTION
! ### SEE ALSO  DLSODE
! ### ROUTINES CALLED  (NONE)
! ### REVISION HISTORY  (YYMMDD)
!     19791129  DATE WRITTEN
!     19890501  Modified prologue to SLATEC/LDOC format.  (FNF)
!     19890503  Minor cosmetic changes.  (FNF)
!     19930809  Renamed to allow single/double precision versions. (ACH)
!-----------------------------------------------------------------------
recursive subroutine dewset(N,Itol,Rtol,Atol,Ycur,Ewt)
    !
    integer,intent(in)        :: N
    integer,intent(in)        :: Itol
    real(wp),intent(in)  :: Rtol(*)
    real(wp),intent(in)  :: Atol(*)
    real(wp),intent(in)  :: Ycur(N)
    real(wp),intent(out) :: Ewt(N)
    !
    integer :: i
    !
    select case (Itol)
    case (2)
        do i = 1 , N
            Ewt(i) = Rtol(1)*abs(Ycur(i)) + Atol(i)
        enddo
    case (3)
        do i = 1 , N
            Ewt(i) = Rtol(i)*abs(Ycur(i)) + Atol(1)
        enddo
    case (4)
        do i = 1 , N
            Ewt(i) = Rtol(i)*abs(Ycur(i)) + Atol(i)
        enddo
    case default
        do i = 1 , N
            Ewt(i) = Rtol(1)*abs(Ycur(i)) + Atol(1)
        enddo
    endselect
end subroutine dewset

end module odepack_norms
