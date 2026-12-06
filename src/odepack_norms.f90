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

!-----------------------------------------------------------------------
!>
!! Weighted root-mean-square vector norm.
!!
!!### DESCRIPTION
!!  This function routine computes the weighted root-mean-square norm
!!  of the vector of length N contained in the array V, with weights
!!  contained in the array W of length N:
!!
!!$$ \mathrm{DVNORM} = \sqrt{\frac{1}{N} \sum_{i=1}^{N} \left( V(i)\,W(i) \right)^2} $$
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
pure recursive function dvnorm (n, v, w)
    integer,intent(in)       :: n     !! the length of the vectors
    real(wp),intent(in) :: v(n)  !! the vector
    real(wp),intent(in) :: w(n)  !! the weights
    real(wp)            :: dvnorm

    integer                  :: i
    real(wp)            :: sum

    sum = 0.0_wp
    do i = 1,n
        sum = sum + (v(i)*w(i))**2
    end do
    dvnorm = sqrt(sum/n)

end function dvnorm

!-----------------------------------------------------------------------
!>
!! This function routine computes the weighted max-norm
!! of the vector of length N contained in the array V, with weights
!! contained in the array w of length N:
!!$$ \mathrm{DMNORM} = \max_{i=1,\ldots,N} |V(i)|\,W(i) $$
pure recursive function dmnorm (n, v, w)
    integer,intent(in)       :: n     !! the length of the vectors
    real(wp),intent(in) :: v(n)  !! the vector
    real(wp),intent(in) :: w(n)  !! the weights
    real(wp) :: dmnorm

    integer       :: i
    real(wp) :: vm

    vm = 0.0_wp

    do i = 1,n
        vm = max(vm,abs(v(i))*w(i))
    end do

    dmnorm = vm
end function dmnorm

!-----------------------------------------------------------------------
!>
!! This function computes the norm of a full N by N matrix,
!! stored in the array A, that is consistent with the weighted max-norm
!! on vectors, with weights stored in the array W:
!!
!!$$ \mathrm{DFNORM} = \max_{i=1,\ldots,N} \left( W(i) \sum_{j=1}^{N} \frac{|a(i,j)|}{W(j)} \right) $$
pure recursive function dfnorm (n, a, w)
    integer,intent(in)       :: n       !! the order of the matrix
    real(wp),intent(in) :: a(n,n)  !! the matrix
    real(wp),intent(in) :: w(n)    !! the weights
    real(wp)            :: dfnorm

    real(wp) an, sum
    integer i, j

    an = 0.0_wp
    do i = 1,n
        sum = 0.0_wp
        do j = 1,n
            sum = sum + abs(a(i,j))/w(j)
        end do
        an = max(an,sum*w(i))
    end do
    dfnorm = an
end function dfnorm

!-----------------------------------------------------------------------
!>
!! This function computes the norm of a banded N by N matrix,
!! stored in the array A, that is consistent with the weighted max-norm
!! on vectors, with weights stored in the array W.
!! In terms of the matrix elements a(i,j), the norm is given by:
!!
!!$$ \mathrm{DBNORM} = \max_{i=1,\ldots,N} \left( W(i) \sum_{j=1}^{N} \frac{|a(i,j)|}{W(j)} \right) $$
!!
pure recursive function dbnorm (n, a, nra, ml, mu, w)
    integer,intent(in)       :: n         !! the order of the matrix
    integer,intent(in)       :: nra       !! the first dimension of the A array,
                                          !! \( \mathrm{NRA} \ge \mathrm{ML}+\mathrm{MU}+1 \)
    real(wp),intent(in) :: a(nra,n)  !! the matrix, in band form
    integer,intent(in)       :: ml        !! the lower half-bandwidth of the matrix
    integer,intent(in)       :: mu        !! the upper half-bandwidth of the matrix
    real(wp),intent(in) :: w(n)      !! the weights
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
        end do

        an = max(an,sum*w(i))
    end do

    dbnorm = an

end function dbnorm

!-----------------------------------------------------------------------
!>
!! Set error weight vector.
!!
!!### DESCRIPTION
!!  This subroutine sets the error weight vector EWT according to
!!
!!$$ \mathrm{EWT}(i) = \mathrm{RTOL}(i)\,|\mathrm{YCUR}(i)| + \mathrm{ATOL}(i), \quad i = 1,\ldots,N, $$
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
recursive subroutine dewset(N,Itol,Rtol,Atol,Ycur,Ewt)
    !
    integer,intent(in)        :: N        !! the number of equations
    integer,intent(in)        :: Itol     !! whether RTOL and ATOL are scalars or arrays: 1,
                                          !! both scalars; 2, ATOL an array; 3, RTOL an array;
                                          !! 4, both arrays
    real(wp),intent(in)  :: Rtol(*)  !! the relative tolerance (scalar or array)
    real(wp),intent(in)  :: Atol(*)  !! the absolute tolerance (scalar or array)
    real(wp),intent(in)  :: Ycur(N)  !! the current solution
    real(wp),intent(out) :: Ewt(N)   !! the error weights
    !
    integer :: i
    !
    select case (Itol)
    case (2)
        do i = 1 , N
            Ewt(i) = Rtol(1)*abs(Ycur(i)) + Atol(i)
        end do
    case (3)
        do i = 1 , N
            Ewt(i) = Rtol(i)*abs(Ycur(i)) + Atol(1)
        end do
    case (4)
        do i = 1 , N
            Ewt(i) = Rtol(i)*abs(Ycur(i)) + Atol(i)
        end do
    case default
        do i = 1 , N
            Ewt(i) = Rtol(1)*abs(Ycur(i)) + Atol(1)
        end do
    endselect
end subroutine dewset

end module odepack_norms
