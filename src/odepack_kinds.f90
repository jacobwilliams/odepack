!> The kinds used by ODEPACK.
module odepack_kinds
use, intrinsic :: iso_fortran_env, only: real64
implicit none
private
integer, parameter, public :: wp = real64   !! the real kind (double precision)
end module odepack_kinds
