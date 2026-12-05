!> The ODEPACK library, with the original calling sequences.
!!
!! This module only collects the public entities of the odepack_* modules.
!
! dcopy can be replaced with array syntax
! SPAG removes save attribute and type from f90 function declaration
! SPAG removes external attribute
! determine what can be private and public
! many equality tests for real values; could replace
! simplify checkpoint capability, maybe TRANSFER()
! look for SAVEs that should be parameters
! remaining GOTOs
! replace dnrm2 with intrinsic norm2(3f) ?
! in production probably would make matrix routines separate so could use alternate library of BLAS matrix procedures
! same arrays passed on single call all over the place
! NOTE: DLSODKR did not initialize JROOT and neither did lsodkr.f90 example
!
module M_odepack
use odepack_linalg
use odepack_messages
use odepack_sparse
use odepack_state
use odepack_norms
use odepack_krylov
use odepack_core
use odepack_drivers
implicit none
private
public :: dewset
public :: dintdy
public :: dsrcar
public :: dsrckr
public :: dsrcma
public :: dsrcms
public :: dsrcom
public :: dsrcpk
public :: dvnorm
public :: dmnorm
public :: dpjibt
public :: dprepj
public :: dprepji
public :: dsolss
public :: dprja
public :: dprjis
public :: dprjs
public :: dslsbt
public :: dsolsy
public :: adjlr
public :: cdrv
public :: cntnzu
public :: daigbt
public :: dainvg
public :: dcfode
public :: diprep
public :: diprepi
public :: dlhin
public :: drchek
public :: dstoda
public :: dstodpk
public :: dstoka
public :: jgroup
public :: odrv
public :: daxpy
public :: xsetun
public :: xsetf
public :: dscal
public :: dcopy
public :: xerrwd
public :: dgefa
public :: dgesl
public :: dlsodis
public :: dlsodi
public :: dlsoibt
public :: dlsodkr
public :: dlsodpk
public :: dlsode
public :: dlsoda
public :: dlsodes
public :: dlsodar
public :: dls
public :: dlss
public :: dlsa
public :: dlsr
public :: dlpk
public :: dls1
end module M_odepack
