!> The kinds used by ODEPACK.
!!
!! The real kind is selected at compile time:
!!
!! * default: `real64` (double precision, as the original DLSODE, ...)
!! * `-DREAL32`: `real32`
!! * `-DREAL128`: `real128`
!!
!! (For example: `fpm test --flag -DREAL128`.)
module odepack_kinds
use, intrinsic :: iso_fortran_env, only: real32, real64, real128
implicit none
private

#ifdef REAL32
integer, parameter, public :: wp = real32    !! the real kind
#elif REAL128
integer, parameter, public :: wp = real128   !! the real kind
#else
integer, parameter, public :: wp = real64    !! the real kind
#endif

!> The number of default integers in the storage of one real (LENRAT of
!! DLSODES and DLSODIS, LRATIO of CDRV): 1, 2 or 4. The sparse solvers lay
!! out their integer and real work space with it.
integer, parameter, public :: lenrat = max(1, storage_size(1.0_wp)/storage_size(1))

end module odepack_kinds
