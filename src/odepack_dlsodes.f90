!> DLSODE with sparse Jacobians
!! (the driver, with its original calling sequence; the solver state is its
!! first argument).
module odepack_dlsodes
use odepack_kinds, only: wp, lenrat
use odepack_interfaces
use odepack_linalg
use odepack_sparse
use odepack_state
use odepack_norms
use odepack_core
use odepack_driver_common
implicit none
private
public :: dlsodes
public :: dlsodes_common
public :: VARIANT_DLSODES, VARIANT_DLSODIS

integer, parameter :: VARIANT_DLSODES = 1   !! `dlsodes_common` as DLSODES: dy/dt = f(t,y)
integer, parameter :: VARIANT_DLSODIS = 2   !! `dlsodes_common` as DLSODIS: the implicit form A dy/dt = g(t,y)

contains

!-----------------------------------------------------------------------
!>
!!### Synopsis
!!
!! DLSODES solves the initial value problem for stiff or nonstiff
!! systems of first order ODEs,
!!$$ \frac{dy}{dt} = f(t,y), $$
!! or, in component form,
!!$$ \frac{dy_i}{dt} = f_i = f_i(t, y_1, y_2, \ldots, y_{\mathrm{NEQ}}), \quad i = 1, \ldots, \mathrm{NEQ}. $$
!! DLSODES is a variant of the DLSODE package, and is intended for
!! problems in which the Jacobian matrix df/dy has an arbitrary
!! sparse structure (when the problem is stiff).
!!
!!-----------------------------------------------------------------------
!! Summary of Usage.
!!
!! Communication between the user and the DLSODES package, for normal
!! situations, is summarized here.  This summary describes only a subset
!! of the full set of options available.  See the full description for
!! details, including optional communication, nonstandard options,
!! and instructions for special situations.  See also the example
!! problem (with program and output) following this summary.
!!
!! A. First provide a subroutine of the form:
!!```fortran
!!               SUBROUTINE F (NEQ, T, Y, YDOT)
!!               DOUBLE PRECISION T, Y(*), YDOT(*)
!!```
!! which supplies the vector function f by loading YDOT(i) with f(i).
!!
!! B. Next determine (or guess) whether or not the problem is stiff.
!! Stiffness occurs when the Jacobian matrix df/dy has an eigenvalue
!! whose real part is negative and large in magnitude, compared to the
!! reciprocal of the t span of interest.  If the problem is nonstiff,
!! use a method flag MF = 10.  If it is stiff, there are two standard
!! choices for the method flag, MF = 121 and MF = 222.  In both cases,
!! DLSODES requires the Jacobian matrix in some form, and it treats this
!! matrix in general sparse form, with sparsity structure determined
!! internally.  (For options where the user supplies the sparsity
!! structure, see the full description of MF below.)
!!
!! C. If the problem is stiff, you are encouraged to supply the Jacobian
!! directly (MF = 121), but if this is not feasible, DLSODES will
!! compute it internally by difference quotients (MF = 222).
!! If you are supplying the Jacobian, provide a subroutine of the form:
!!```fortran
!!      SUBROUTINE JAC (NEQ, T, Y, J, IAN, JAN, PDJ)
!!      DOUBLE PRECISION T, Y(*), IAN(*), JAN(*), PDJ(*)
!!```
!! Here NEQ, T, Y, and J are input arguments, and the JAC routine is to
!! load the array PDJ (of length NEQ) with the J-th column of df/dy.
!! I.e., load PDJ(i) with df(i)/dy(J) for all relevant values of i.
!! The arguments IAN and JAN should be ignored for normal situations.
!! DLSODES will call the JAC routine with J = 1,2,...,NEQ.
!! Only nonzero elements need be loaded.  Usually, a crude approximation
!! to df/dy, possibly with fewer nonzero elements, will suffice.
!!
!! D. Write a main program which calls Subroutine DLSODES once for
!! each point at which answers are desired.  This should also provide
!! for possible use of logical unit 6 for output of error messages by
!! DLSODES.  On the first call to DLSODES, supply arguments as follows:
!!
!! F
!!
!! : name of subroutine for right-hand side vector f.
!! This name must be declared External in calling program.
!!
!! NEQ
!!
!! : number of first order ODEs.
!!
!! Y
!!
!! : array of initial values, of length NEQ.
!!
!! T
!!
!! : the initial value of the independent variable t.
!!
!! TOUT
!!
!! : first point where output is desired (.ne. T).
!!
!! ITOL
!!
!! : 1 or 2 according as ATOL (below) is a scalar or array.
!!
!! RTOL
!!
!! : relative tolerance parameter (scalar).
!!
!! ATOL
!!
!! : absolute tolerance parameter (scalar or array).
!! The estimated local error in Y(i) will be controlled so as
!! to be roughly less (in magnitude) than
!!$$ \mathrm{EWT}(i) = \begin{cases}
!!   \mathrm{RTOL}\,|Y(i)| + \mathrm{ATOL} & \text{if ITOL = 1, or} \\
!!   \mathrm{RTOL}\,|Y(i)| + \mathrm{ATOL}(i) & \text{if ITOL = 2.}
!!   \end{cases} $$
!! Thus the local error test passes if, in each component,
!! either the absolute error is less than ATOL (or ATOL(i)),
!! or the relative error is less than RTOL.
!! Use RTOL = 0.0 for pure absolute error control, and
!! use ATOL = 0.0 (or ATOL(i) = 0.0) for pure relative error
!! control.  Caution: actual (global) errors may exceed these
!! local tolerances, so choose them conservatively.
!!
!! ITASK
!!
!! : 1 for normal computation of output values of Y at t = TOUT.
!!
!! ISTATE
!!
!! : integer flag (input and output).  Set ISTATE = 1.
!!
!! IOPT
!!
!! : 0 to indicate no optional inputs used.
!!
!! RWORK
!!
!! : real work array of length at least:
!!$$ \begin{cases}
!!   20 + 16\,\mathrm{NEQ} & \text{for MF = 10,} \\
!!   20 + \left(2 + \frac{1}{\mathrm{LENRAT}}\right)\mathrm{NNZ} + \left(11 + \frac{9}{\mathrm{LENRAT}}\right)\mathrm{NEQ} & \text{for MF = 121 or 222,}
!!   \end{cases} $$
!!  where:
!!
!!   argument | description
!!   -------- | ----------------------------------------------------
!!    NNZ     | the number of nonzero elements in the sparse
!!            | Jacobian (if this is unknown, use an estimate), and
!!    LENRAT  | the real to integer wordlength ratio (usually 1 in
!!            | single precision and 2 in double precision).
!!            |
!!
!!  In any case, the required size of RWORK cannot generally
!!  be predicted in advance if MF = 121 or 222, and the value
!!  above is a rough estimate of a crude lower bound.  Some
!!  experimentation with this size may be necessary.
!!  (When known, the correct required length is an optional
!!  output, available in IWORK(17).)
!!
!! LRW
!!
!! : declared length of RWORK (in user dimension).
!!
!! IWORK
!!
!! : integer work array of length at least 30.
!!
!! LIW
!!
!! : declared length of IWORK (in user dimension).
!!
!! JAC
!!
!! : name of subroutine for Jacobian matrix (MF = 121).
!! If used, this name must be declared External in calling
!! program.  If not used, pass a dummy name.
!!
!! MF
!!
!! : method flag.  Standard values are:
!!
!!       value  | description
!!       ------ | -------------------------------------------------------
!!          10  | for nonstiff (Adams) method, no Jacobian used
!!          121 | for stiff (BDF) method, user-supplied sparse Jacobian
!!          222 | for stiff method, internally generated sparse Jacobian
!!
!! Note that the main program must declare arrays Y, RWORK, IWORK,
!! and possibly ATOL.
!!
!! E. The output from the first call (or any call) is:
!!
!! Y
!!
!! : array of computed values of y(t) vector.
!!
!! T
!!
!! : corresponding value of independent variable (normally TOUT).
!!
!! ISTATE
!!
!! : the meaning of ISTATE values are as follows:
!!
!!   value  | description
!!   ------ | -------------------------------------------------------
!!        2 | if DLSODES was successful, negative otherwise.
!!       -1 | means excess work done on this call (perhaps wrong MF).
!!       -2 | means excess accuracy requested (tolerances too small).
!!       -3 | means illegal input detected (see printed message).
!!       -4 | means repeated error test failures (check all inputs).
!!       -5 | means repeated convergence failures (perhaps bad Jacobian
!!          | supplied or wrong choice of MF or tolerances).
!!       -6 | means error weight became zero during problem. (Solution
!!          | component i vanished, and ATOL or ATOL(i) = 0.)
!!       -7 | means a fatal error return flag came from sparse solver
!!          | CDRV by way of DPRJS or DSOLSS.  Should never happen.
!!
!! A return with ISTATE = -1, -4, or -5 may result from using
!! an inappropriate sparsity structure, one that is quite
!! different from the initial structure.  Consider calling
!! DLSODES again with ISTATE = 3 to force the structure to be
!! reevaluated.  See the full description of ISTATE below.
!!
!! F. To continue the integration after a successful return, simply
!! reset TOUT and call DLSODES again.  No other parameters need be reset.
!!
!!-----------------------------------------------------------------------
!! Example Problem.
!!
!! The following is a simple example problem, with the coding
!! needed for its solution by DLSODES.  The problem is from chemical
!! kinetics, and consists of the following 12 rate equations:
!!$$ \begin{aligned}
!!   \frac{dy_1}{dt} &= -\mathrm{rk}_1 y_1 \\
!!   \frac{dy_2}{dt} &= \mathrm{rk}_1 y_1 + \mathrm{rk}_{11} \mathrm{rk}_{14} y_4 + \mathrm{rk}_{19} \mathrm{rk}_{14} y_5 - \mathrm{rk}_3 y_2 y_3 - \mathrm{rk}_{15} y_2 y_{12} - \mathrm{rk}_2 y_2 \\
!!   \frac{dy_3}{dt} &= \mathrm{rk}_2 y_2 - \mathrm{rk}_5 y_3 - \mathrm{rk}_3 y_2 y_3 - \mathrm{rk}_7 y_{10} y_3 + \mathrm{rk}_{11} \mathrm{rk}_{14} y_4 + \mathrm{rk}_{12} \mathrm{rk}_{14} y_6 \\
!!   \frac{dy_4}{dt} &= \mathrm{rk}_3 y_2 y_3 - \mathrm{rk}_{11} \mathrm{rk}_{14} y_4 - \mathrm{rk}_4 y_4 \\
!!   \frac{dy_5}{dt} &= \mathrm{rk}_{15} y_2 y_{12} - \mathrm{rk}_{19} \mathrm{rk}_{14} y_5 - \mathrm{rk}_{16} y_5 \\
!!   \frac{dy_6}{dt} &= \mathrm{rk}_7 y_{10} y_3 - \mathrm{rk}_{12} \mathrm{rk}_{14} y_6 - \mathrm{rk}_8 y_6 \\
!!   \frac{dy_7}{dt} &= \mathrm{rk}_{17} y_{10} y_{12} - \mathrm{rk}_{20} \mathrm{rk}_{14} y_7 - \mathrm{rk}_{18} y_7 \\
!!   \frac{dy_8}{dt} &= \mathrm{rk}_9 y_{10} - \mathrm{rk}_{13} \mathrm{rk}_{14} y_8 - \mathrm{rk}_{10} y_8 \\
!!   \frac{dy_9}{dt} &= \mathrm{rk}_4 y_4 + \mathrm{rk}_{16} y_5 + \mathrm{rk}_8 y_6 + \mathrm{rk}_{18} y_7 \\
!!   \frac{dy_{10}}{dt} &= \mathrm{rk}_5 y_3 + \mathrm{rk}_{12} \mathrm{rk}_{14} y_6 + \mathrm{rk}_{20} \mathrm{rk}_{14} y_7 + \mathrm{rk}_{13} \mathrm{rk}_{14} y_8 - \mathrm{rk}_7 y_{10} y_3 - \mathrm{rk}_{17} y_{10} y_{12} - \mathrm{rk}_6 y_{10} - \mathrm{rk}_9 y_{10} \\
!!   \frac{dy_{11}}{dt} &= \mathrm{rk}_{10} y_8 \\
!!   \frac{dy_{12}}{dt} &= \mathrm{rk}_6 y_{10} + \mathrm{rk}_{19} \mathrm{rk}_{14} y_5 + \mathrm{rk}_{20} \mathrm{rk}_{14} y_7 - \mathrm{rk}_{15} y_2 y_{12} - \mathrm{rk}_{17} y_{10} y_{12}
!!   \end{aligned} $$
!! with
!!$$ \begin{aligned}
!!   \mathrm{rk}_1 &= \mathrm{rk}_5 = 0.1, \quad \mathrm{rk}_4 = \mathrm{rk}_8 = \mathrm{rk}_{16} = \mathrm{rk}_{18} = 2.5, \quad \mathrm{rk}_{10} = 5.0, \quad \mathrm{rk}_2 = \mathrm{rk}_6 = 10.0, \quad \mathrm{rk}_{14} = 30.0, \\
!!   \mathrm{rk}_3 &= \mathrm{rk}_7 = \mathrm{rk}_9 = \mathrm{rk}_{11} = \mathrm{rk}_{12} = \mathrm{rk}_{13} = \mathrm{rk}_{19} = \mathrm{rk}_{20} = 50.0, \quad \mathrm{rk}_{15} = \mathrm{rk}_{17} = 100.0.
!!   \end{aligned} $$
!!
!! The t interval is from 0 to 1000, and the initial conditions
!! are y1 = 1, y2 = y3 = ... = y12 = 0.  The problem is stiff.
!!
!! The following coding solves this problem with DLSODES, using MF = 121
!! and printing results at t = .1, 1., 10., 100., 1000.  It uses
!! ITOL = 1 and mixed relative/absolute tolerance controls.
!! During the run and at the end, statistical quantities of interest
!! are printed (see optional outputs in the full description below).
!!
!!```fortran
!!program dlsodes_ex
!!use odepack_legacy
!!implicit none
!!external fex
!!external jex
!!
!!integer,parameter  ::  dp=kind(0.0d0)
!!real(kind=dp)      ::  atol,rtol,t,tout
!!integer            ::  i,iopt,iout,istate,itask,itol,leniw,lenrw,  &
!!                       & mf,neq,nfe,nje,nlu,nnz,nnzlu,nst
!!integer,dimension(30)         ::  iwork
!!integer,save                  ::  liw,lrw
!!real(kind=dp),dimension(500)  ::  rwork
!!real(kind=dp),dimension(12)   ::  y
!!
!!data lrw/500/,liw/30/
!!
!!   neq = 12
!!   do i = 1,neq
!!      y(i) = 0.0D0
!!   end do
!!   y(1) = 1.0D0
!!   t = 0.0D0
!!   tout = 0.1D0
!!   itol = 1
!!   rtol = 1.0D-4
!!   atol = 1.0D-6
!!   itask = 1
!!   istate = 1
!!   iopt = 0
!!   mf = 121
!!   do iout = 1,5
!!      call dlsodes(fex,[neq],y,t,tout,itol,[rtol],[atol],itask,istate,iopt,&
!!                 & rwork,lrw,iwork,liw,jex,mf)
!!      write (6,99010) t,iwork(11),rwork(11),(y(i),i=1,neq)
!!   99010 format (//' At t =',d11.3,4x,' No. steps =',i5,4x,' Last step =', &
!!               & d11.3/'  Y array =  ',4D14.5/13x,4D14.5/13x,4D14.5)
!!      if ( istate<0 ) then
!!         write (6,99020) istate
!!   99020 format (///' Error halt.. ISTATE =',i3)
!!         stop 1
!!      else
!!         tout = tout*10.0D0
!!      end if
!!   end do
!!   lenrw = iwork(17)
!!   leniw = iwork(18)
!!   nst = iwork(11)
!!   nfe = iwork(12)
!!   nje = iwork(13)
!!   nlu = iwork(21)
!!   nnz = iwork(19)
!!   nnzlu = iwork(25) + iwork(26) + neq
!!   write (6,99030) lenrw,leniw,nst,nfe,nje,nlu,nnz,nnzlu
!!   99030 format (//' Required RWORK size =',i4,'   IWORK size =',          &
!!                &i4/' No. steps =',i4,'   No. f-s =',i4,'   No. J-s =',i4, &
!!                &'   No. LU-s =',i4/' No. of nonzeros in J =',i5,          &
!!                &'   No. of nonzeros in LU =',i5)
!!
!!end program dlsodes_ex
!!
!!subroutine fex(Neq,T,Y,Ydot)
!!implicit none
!!
!!integer,parameter :: dp=kind(0.0d0)
!!integer                                  ::  Neq
!!real(kind=dp)                            ::  T
!!real(kind=dp),intent(in),dimension(12)   ::  Y
!!real(kind=dp),intent(out),dimension(12)  ::  Ydot
!!
!!real(kind=dp),save :: rk1,rk10,rk11,rk12,rk13,rk14,rk15, &
!!                     & rk16,rk17,rk2,rk3,rk4,rk5,rk6,rk7 ,&
!!                     & rk8,rk9
!!real,save          :: rk18,rk19,rk20
!!
!!data rk1/0.1D0/,rk2/10.0D0/,rk3/50.0D0/,rk4/2.5D0/,rk5/0.1D0/,&
!!   & rk6/10.0D0/,rk7/50.0D0/,rk8/2.5D0/,rk9/50.0D0/,            &
!!   & rk10/5.0D0/,rk11/50.0D0/,rk12/50.0D0/,rk13/50.0D0/,        &
!!   & rk14/30.0D0/,rk15/100.0D0/,rk16/2.5D0/,rk17/100.0D0/,      &
!!   & rk18/2.5D0/,rk19/50.0D0/,rk20/50.0D0/
!!   Ydot(1) = -rk1*Y(1)
!!   Ydot(2) = rk1*Y(1) + rk11*rk14*Y(4) + rk19*rk14*Y(5) - rk3*Y(2)*Y(3)    &
!!           & - rk15*Y(2)*Y(12) - rk2*Y(2)
!!   Ydot(3) = rk2*Y(2) - rk5*Y(3) - rk3*Y(2)*Y(3) - rk7*Y(10)*Y(3)          &
!!           & + rk11*rk14*Y(4) + rk12*rk14*Y(6)
!!   Ydot(4) = rk3*Y(2)*Y(3) - rk11*rk14*Y(4) - rk4*Y(4)
!!   Ydot(5) = rk15*Y(2)*Y(12) - rk19*rk14*Y(5) - rk16*Y(5)
!!   Ydot(6) = rk7*Y(10)*Y(3) - rk12*rk14*Y(6) - rk8*Y(6)
!!   Ydot(7) = rk17*Y(10)*Y(12) - rk20*rk14*Y(7) - rk18*Y(7)
!!   Ydot(8) = rk9*Y(10) - rk13*rk14*Y(8) - rk10*Y(8)
!!   Ydot(9) = rk4*Y(4) + rk16*Y(5) + rk8*Y(6) + rk18*Y(7)
!!   Ydot(10) = rk5*Y(3) + rk12*rk14*Y(6) + rk20*rk14*Y(7) + rk13*rk14*Y(8)  &
!!            & - rk7*Y(10)*Y(3) - rk17*Y(10)*Y(12) - rk6*Y(10) - rk9*Y(10)
!!   Ydot(11) = rk10*Y(8)
!!   Ydot(12) = rk6*Y(10) + rk19*rk14*Y(5) + rk20*rk14*Y(7) - rk15*Y(2)*Y(12)&
!!            & - rk17*Y(10)*Y(12)
!!end subroutine fex
!!
!!subroutine jex(Neq,T,Y,J,Ia,Ja,Pdj)
!!implicit none
!!!
!!integer,parameter                        ::  dp=kind(0.0d0)
!!integer                                  ::  Neq
!!real(kind=dp)                            ::  T
!!real(kind=dp),intent(in),dimension(12)   ::  Y
!!integer,intent(in)                       ::  J
!!integer,dimension(*)                     ::  Ia
!!integer,dimension(*)                     ::  Ja
!!real(kind=dp),intent(out),dimension(12)  ::  Pdj
!!!
!!real(kind=dp),save :: rk1,rk10,rk11,rk12,rk13,rk14,rk15, &
!!                     & rk16,rk17,rk2,rk3,rk4,rk5,rk6,rk7 ,&
!!                     & rk8,rk9
!!real,save :: rk18,rk19,rk20
!!!
!!data rk1/0.1D0/,rk2/10.0D0/,rk3/50.0D0/,rk4/2.5D0/,rk5/0.1D0/,&
!!   & rk6/10.0D0/,rk7/50.0D0/,rk8/2.5D0/,rk9/50.0D0/,            &
!!   & rk10/5.0D0/,rk11/50.0D0/,rk12/50.0D0/,rk13/50.0D0/,        &
!!   & rk14/30.0D0/,rk15/100.0D0/,rk16/2.5D0/,rk17/100.0D0/,      &
!!   & rk18/2.5D0/,rk19/50.0D0/,rk20/50.0D0/
!!   select case (J)
!!   case (2)
!!      Pdj(2) = -rk3*Y(3) - rk15*Y(12) - rk2
!!      Pdj(3) = rk2 - rk3*Y(3)
!!      Pdj(4) = rk3*Y(3)
!!      Pdj(5) = rk15*Y(12)
!!      Pdj(12) = -rk15*Y(12)
!!   case (3)
!!      Pdj(2) = -rk3*Y(2)
!!      Pdj(3) = -rk5 - rk3*Y(2) - rk7*Y(10)
!!      Pdj(4) = rk3*Y(2)
!!      Pdj(6) = rk7*Y(10)
!!      Pdj(10) = rk5 - rk7*Y(10)
!!   case (4)
!!      Pdj(2) = rk11*rk14
!!      Pdj(3) = rk11*rk14
!!      Pdj(4) = -rk11*rk14 - rk4
!!      Pdj(9) = rk4
!!   case (5)
!!      Pdj(2) = rk19*rk14
!!      Pdj(5) = -rk19*rk14 - rk16
!!      Pdj(9) = rk16
!!      Pdj(12) = rk19*rk14
!!   case (6)
!!      Pdj(3) = rk12*rk14
!!      Pdj(6) = -rk12*rk14 - rk8
!!      Pdj(9) = rk8
!!      Pdj(10) = rk12*rk14
!!   case (7)
!!      Pdj(7) = -rk20*rk14 - rk18
!!      Pdj(9) = rk18
!!      Pdj(10) = rk20*rk14
!!      Pdj(12) = rk20*rk14
!!   case (8)
!!      Pdj(8) = -rk13*rk14 - rk10
!!      Pdj(10) = rk13*rk14
!!      Pdj(11) = rk10
!!   case (9)
!!   case (10)
!!      Pdj(3) = -rk7*Y(3)
!!      Pdj(6) = rk7*Y(3)
!!      Pdj(7) = rk17*Y(12)
!!      Pdj(8) = rk9
!!      Pdj(10) = -rk7*Y(3) - rk17*Y(12) - rk6 - rk9
!!      Pdj(12) = rk6 - rk17*Y(12)
!!   case (11)
!!   case (12)
!!      Pdj(2) = -rk15*Y(2)
!!      Pdj(5) = rk15*Y(2)
!!      Pdj(7) = rk17*Y(10)
!!      Pdj(10) = -rk17*Y(10)
!!      Pdj(12) = -rk15*Y(2) - rk17*Y(10)
!!   case default
!!      Pdj(1) = -rk1
!!      Pdj(2) = rk1
!!   endselect
!!
!!end subroutine jex
!!```
!!
!! The output of this program (on a Cray-1 in single precision)
!! is as follows:
!!```text
!! At t =  1.000e-01     No. steps =   12     Last step =  1.515e-02
!!  Y array =     9.90050e-01   6.28228e-03   3.65313e-03   7.51934e-07
!!                1.12167e-09   1.18458e-09   1.77291e-12   3.26476e-07
!!                5.46720e-08   9.99500e-06   4.48483e-08   2.76398e-06
!!
!!
!! At t =  1.000e+00     No. steps =   33     Last step =  7.880e-02
!!  Y array =     9.04837e-01   9.13105e-03   8.20622e-02   2.49177e-05
!!                1.85055e-06   1.96797e-06   1.46157e-07   2.39557e-05
!!                3.26306e-05   7.21621e-04   5.06433e-05   3.05010e-03
!!
!!
!! At t =  1.000e+01     No. steps =   48     Last step =  1.239e+00
!!  Y array =     3.67876e-01   3.68958e-03   3.65133e-01   4.48325e-05
!!                6.10798e-05   4.33148e-05   5.90211e-05   1.18449e-04
!!                3.15235e-03   3.56531e-03   4.15520e-03   2.48741e-01
!!
!!
!! At t =  1.000e+02     No. steps =   91     Last step =  3.764e+00
!!  Y array =     4.44981e-05   4.42666e-07   4.47273e-04  -3.53257e-11
!!                2.81577e-08  -9.67741e-11   2.77615e-07   1.45322e-07
!!                1.56230e-02   4.37394e-06   1.60104e-02   9.52246e-01
!!
!!
!! At t =  1.000e+03     No. steps =  111     Last step =  4.156e+02
!!  Y array =    -2.65492e-13   2.60539e-14  -8.59563e-12   6.29355e-14
!!               -1.78066e-13   5.71471e-13  -1.47561e-12   4.58078e-15
!!                1.56314e-02   1.37878e-13   1.60184e-02   9.52719e-01
!!
!!
!! Required RWORK size = 442   IWORK size =  30
!! No. steps = 111   No. f-s = 142   No. J-s =   2   No. LU-s =  20
!! No. of nonzeros in J =   44   No. of nonzeros in LU =   50
!!```
!!-----------------------------------------------------------------------
!!### Full Description of User Interface to DLSODES.
!!
!! The user interface to DLSODES consists of the following parts.
!!
!! 1.   The call sequence to Subroutine DLSODES, which is a driver
!!      routine for the solver.  This includes descriptions of both
!!      the call sequence arguments and of user-supplied routines.
!!      Following these descriptions is a description of
!!      optional inputs available through the call sequence, and then
!!      a description of optional outputs (in the work arrays).
!!
!! 2.   Descriptions of other routines in the DLSODES package that may be
!!      (optionally) called by the user.  These provide the ability to
!!      alter error message handling, save and restore the internal
!!      Common, and obtain specified derivatives of the solution y(t).
!!
!! 3.   Descriptions of Common blocks to be declared in overlay
!!      or similar environments, or to be saved when doing an interrupt
!!      of the problem and continued solution later.
!!
!! 4.   Description of two routines in the DLSODES package, either of
!!      which the user may replace with his/her own version, if desired.
!!      These relate to the measurement of errors.
!!
!!-----------------------------------------------------------------------
!!#### Part 1.  Call Sequence.
!!
!! The call sequence parameters used for input only are
!!      F, NEQ, TOUT, ITOL, RTOL, ATOL, ITASK, IOPT, LRW, LIW, JAC, MF,
!! and those used for both input and output are
!!      Y, T, ISTATE.
!!
!! The work arrays RWORK and IWORK are also used for conditional and
!! optional inputs and optional outputs.  (The term output here refers
!! to the return from Subroutine DLSODES to the user's calling program.)
!!
!! The legality of input parameters will be thoroughly checked on the
!! initial call for the problem, but not checked thereafter unless a
!! change in input parameters is flagged by ISTATE = 3 on input.
!!
!! The descriptions of the call arguments are as follows.
!!
!! F
!!
!! : the name of the user-supplied subroutine defining the
!! ODE system.  The system must be put in the first-order
!! form dy/dt = f(t,y), where f is a vector-valued function
!! of the scalar t and the vector y.  Subroutine F is to
!! compute the function f.  It is to have the form
!!```fortran
!!        SUBROUTINE F (NEQ, T, Y, YDOT)
!!        DOUBLE PRECISION T, Y(*), YDOT(*)
!!```
!! where NEQ, T, and Y are input, and the array YDOT = f(t,y)
!! is output.  Y and YDOT are arrays of length NEQ.
!! Subroutine F should not alter y(1),...,y(NEQ).
!! F must be declared External in the calling program.
!!
!! Subroutine F may access user-defined quantities in
!! NEQ(2),... and/or in Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in F) and/or Y has length exceeding NEQ(1).
!! See the descriptions of NEQ and Y below.
!!
!! If quantities computed in the F routine are needed
!! externally to DLSODES, an extra call to F should be made
!! for this purpose, for consistent and accurate results.
!! If only the derivative dy/dt is needed, use DINTDY instead.
!!
!! NEQ
!!
!! : the size of the ODE system (number of first order
!! ordinary differential equations).  Used only for input.
!! NEQ may be decreased, but not increased, during the problem.
!! If NEQ is decreased (with ISTATE = 3 on input), the
!! remaining components of Y should be left undisturbed, if
!! these are to be accessed in F and/or JAC.
!!
!! Normally, NEQ is a scalar, and it is generally referred to
!! as a scalar in this user interface description.  However,
!! NEQ may be an array, with NEQ(1) set to the system size.
!! (The DLSODES package accesses only NEQ(1).)  In either case,
!! this parameter is passed as the NEQ argument in all calls
!! to F and JAC.  Hence, if it is an array, locations
!! NEQ(2),... may be used to store other integer data and pass
!! it to F and/or JAC.  Subroutines F and/or JAC must include
!! NEQ in a Dimension statement in that case.
!!
!! Y
!!
!! : a real array for the vector of dependent variables, of
!! length NEQ or more.  Used for both input and output on the
!! first call (ISTATE = 1), and only for output on other calls.
!! on the first call, Y must contain the vector of initial
!! values.  On output, Y contains the computed solution vector,
!! evaluated at T.  If desired, the Y array may be used
!! for other purposes between calls to the solver.
!!
!! This array is passed as the Y argument in all calls to
!! F and JAC.  Hence its length may exceed NEQ, and locations
!! Y(NEQ+1),... may be used to store other real data and
!! pass it to F and/or JAC.  (The DLSODES package accesses only
!! Y(1),...,Y(NEQ).)
!!
!! T
!!
!! : the independent variable.  On input, T is used only on the
!! first call, as the initial point of the integration.
!! on output, after each call, T is the value at which a
!! computed solution Y is evaluated (usually the same as TOUT).
!! On an error return, T is the farthest point reached.
!!
!! TOUT
!!
!! : the next value of t at which a computed solution is desired.
!! Used only for input.
!!
!! When starting the problem (ISTATE = 1), TOUT may be equal
!! to T for one call, then should .ne. T for the next call.
!! For the initial T, an input value of TOUT .ne. T is used
!! in order to determine the direction of the integration
!! (i.e. the algebraic sign of the step sizes) and the rough
!! scale of the problem.  Integration in either direction
!! (forward or backward in t) is permitted.
!!
!! If ITASK = 2 or 5 (one-step modes), TOUT is ignored after
!! the first call (i.e. the first call with TOUT .ne. T).
!! Otherwise, TOUT is required on every call.
!!
!! If ITASK = 1, 3, or 4, the values of TOUT need not be
!! monotone, but a value of TOUT which backs up is limited
!! to the current internal T interval, whose endpoints are
!! TCUR - HU and TCUR (see optional outputs, below, for
!! TCUR and HU).
!!
!! ITOL
!!
!! : an indicator for the type of error control.  See
!! description below under ATOL.  Used only for input.
!!
!! RTOL
!!
!! : a relative error tolerance parameter, either a scalar or
!! an array of length NEQ.  See description below under ATOL.
!! Input only.
!!
!! ATOL
!!
!! : an absolute error tolerance parameter, either a scalar or
!! an array of length NEQ.  Input only.
!!
!! The input parameters ITOL, RTOL, and ATOL determine
!! the error control performed by the solver.  The solver will
!! control the vector E = (E(i)) of estimated local errors
!! in y, according to an inequality of the form
!!$$ \text{RMS-norm}\left(\frac{E(i)}{\mathrm{EWT}(i)}\right) \le 1, \quad \text{where} \quad \mathrm{EWT}(i) = \mathrm{RTOL}(i)\,|Y(i)| + \mathrm{ATOL}(i), $$
!! and the RMS-norm (root-mean-square norm) here is
!!$$ \text{RMS-norm}(v) = \sqrt{\frac{1}{\mathrm{NEQ}} \sum_{i=1}^{\mathrm{NEQ}} v_i^2} $$
!! Here EWT = (EWT(i))
!! is a vector of weights which must always be positive, and
!! the values of RTOL and ATOL should all be non-negative.
!! The following table gives the types (scalar/array) of
!! RTOL and ATOL, and the corresponding form of EWT(i).
!!
!!  ITOL |  RTOL  |    ATOL   |      EWT(i)
!!  ---- |------- |---------- |------------------------------
!!   1   | scalar |   scalar  |  RTOL\*ABS(Y(i)) + ATOL
!!   2   | scalar |   array   |  RTOL\*ABS(Y(i)) + ATOL(i)
!!   3   | array  |   scalar  |  RTOL(i)\*ABS(Y(i)) + ATOL
!!   4   | array  |   array   |  RTOL(i)\*ABS(Y(i)) + ATOL(i)
!!
!! When either of these parameters is a scalar, it need not
!! be dimensioned in the user's calling program.
!!
!! If none of the above choices (with ITOL, RTOL, and ATOL
!! fixed throughout the problem) is suitable, more general
!! error controls can be obtained by substituting
!! user-supplied routines for the setting of EWT and/or for
!! the norm calculation.  See Part 4 below.
!!
!! If global errors are to be estimated by making a repeated
!! run on the same problem with smaller tolerances, then all
!! components of RTOL and ATOL (i.e. of EWT) should be scaled
!! down uniformly.
!!
!! ITASK
!!
!! : an index specifying the task to be performed.
!! Input only.  ITASK has the following values and meanings.
!!
!!  value | description
!!  ----- | -------------------------------------------------------
!!     1  | means normal computation of output values of y(t) at
!!        | t = TOUT (by overshooting and interpolating).
!!     2  | means take one step only and return.
!!     3  | means stop at the first internal mesh point at or
!!        | beyond t = TOUT and return.
!!     4  | means normal computation of output values of y(t) at
!!        | t = TOUT but without overshooting t = TCRIT.
!!        | TCRIT must be input as RWORK(1).  TCRIT may be equal to
!!        | or beyond TOUT, but not behind it in the direction of
!!        | integration.  This option is useful if the problem
!!        | has a singularity at or beyond t = TCRIT.
!!     5  | means take one step, without passing TCRIT, and return.
!!        | TCRIT must be input as RWORK(1).
!!
!! Note:  If ITASK = 4 or 5 and the solver reaches TCRIT
!! (within roundoff), it will return T = TCRIT (exactly) to
!! indicate this (unless ITASK = 4 and TOUT comes before TCRIT,
!! in which case answers at t = TOUT are returned first).
!!
!! ISTATE
!!
!! : an index used for input and output to specify the
!! the state of the calculation.
!!
!! On input, the values of ISTATE are as follows.
!!
!!  value | description
!!  ----- | -------------------------------------------------------
!!      1 | means this is the first call for the problem
!!        | (initializations will be done).  See note below.
!!      2 | means this is not the first call, and the calculation
!!        | is to continue normally, with no change in any input
!!        | parameters except possibly TOUT and ITASK.
!!        | (If ITOL, RTOL, and/or ATOL are changed between calls
!!        | with ISTATE = 2, the new values will be used but not
!!        | tested for legality.)
!!      3 | means this is not the first call, and the
!!        | calculation is to continue normally, but with
!!        | a change in input parameters other than
!!        | TOUT and ITASK.  Changes are allowed in
!!        | NEQ, ITOL, RTOL, ATOL, IOPT, LRW, LIW, MF,
!!        | the conditional inputs IA and JA,
!!        | and any of the optional inputs except H0.
!!        | In particular, if MITER = 1 or 2, a call with ISTATE = 3
!!        | will cause the sparsity structure of the problem to be
!!        | recomputed (or reread from IA and JA if MOSS = 0).
!!
!! Note:  a preliminary call with TOUT = T is not counted
!! as a first call here, as no initialization or checking of
!! input is done.  (Such a call is sometimes useful for the
!! purpose of outputting the initial conditions.)
!! Thus the first call for which TOUT .ne. T requires
!! ISTATE = 1 on input.
!!
!! On output, ISTATE has the following values and meanings.
!!
!!  value | description
!!  ----- | -------------------------------------------------------
!!      1 | means nothing was done; TOUT = T and ISTATE = 1 on input.
!!      2 | means the integration was performed successfully.
!!     -1 | means an excessive amount of work (more than MXSTEP
!!        | steps) was done on this call, before completing the
!!        | requested task, but the integration was otherwise
!!        | successful as far as T.  (MXSTEP is an optional input
!!        | and is normally 500.)  To continue, the user may
!!        | simply reset ISTATE to a value .gt. 1 and call again
!!        | (the excess work step counter will be reset to 0).
!!        | In addition, the user may increase MXSTEP to avoid
!!        | this error return (see below on optional inputs).
!!     -2 | means too much accuracy was requested for the precision
!!        | of the machine being used.  This was detected before
!!        | completing the requested task, but the integration
!!        | was successful as far as T.  To continue, the tolerance
!!        | parameters must be reset, and ISTATE must be set
!!        | to 3.  The optional output TOLSF may be used for this
!!        | purpose.  (Note: If this condition is detected before
!!        | taking any steps, then an illegal input return
!!        | (ISTATE = -3) occurs instead.)
!!     -3 | means illegal input was detected, before taking any
!!        | integration steps.  See written message for details.
!!        | Note:  If the solver detects an infinite loop of calls
!!        | to the solver with illegal input, it will cause
!!        | the run to stop.
!!     -4 | means there were repeated error test failures on
!!        | one attempted step, before completing the requested
!!        | task, but the integration was successful as far as T.
!!        | The problem may have a singularity, or the input
!!        | may be inappropriate.
!!     -5 | means there were repeated convergence test failures on
!!        | one attempted step, before completing the requested
!!        | task, but the integration was successful as far as T.
!!        | This may be caused by an inaccurate Jacobian matrix,
!!        | if one is being used.
!!     -6 | means EWT(i) became zero for some i during the
!!        | integration.  Pure relative error control (ATOL(i)=0.0)
!!        | was requested on a variable which has now vanished.
!!        | The integration was successful as far as T.
!!     -7 | means a fatal error return flag came from the sparse
!!        | solver CDRV by way of DPRJS or DSOLSS (numerical
!!        | factorization or backsolve).  This should never happen.
!!        | The integration was successful as far as T.
!!
!! Note: an error return with ISTATE = -1, -4, or -5 and with
!! MITER = 1 or 2 may mean that the sparsity structure of the
!! problem has changed significantly since it was last
!! determined (or input).  In that case, one can attempt to
!! complete the integration by setting ISTATE = 3 on the next
!! call, so that a new structure determination is done.
!!
!! Note:  since the normal output value of ISTATE is 2,
!! it does not need to be reset for normal continuation.
!! Also, since a negative input value of ISTATE will be
!! regarded as illegal, a negative output value requires the
!! user to change it, and possibly other inputs, before
!! calling the solver again.
!!
!! IOPT
!!
!! : an integer flag to specify whether or not any optional
!! inputs are being used on this call.  Input only.
!! The optional inputs are listed separately below.
!!```text
!!          IOPT = 0 means no optional inputs are being used.
!!                   Default values will be used in all cases.
!!          IOPT = 1 means one or more optional inputs are being used.
!!```
!! RWORK
!!
!! : a work array used for a mixture of real (double precision)
!! and integer work space.
!! The length of RWORK (in real words) must be at least
!!$$ 20 + \mathrm{NYH}\,(\mathrm{MAXORD} + 1) + 3\,\mathrm{NEQ} + \mathrm{LWM}, $$
!! where
!!$$ \begin{aligned}
!!   \mathrm{NYH} &= \text{the initial value of NEQ,} \\
!!   \mathrm{MAXORD} &= 12 \text{ (if METH = 1) or 5 (if METH = 2), unless a smaller value is given as an optional input,} \\
!!   \mathrm{LWM} &= \begin{cases} 0 & \text{if MITER = 0,} \\
!!   2\,\mathrm{NNZ} + 2\,\mathrm{NEQ} + (\mathrm{NNZ} + 9\,\mathrm{NEQ})/\mathrm{LENRAT} & \text{if MITER = 1,} \\
!!   2\,\mathrm{NNZ} + 2\,\mathrm{NEQ} + (\mathrm{NNZ} + 10\,\mathrm{NEQ})/\mathrm{LENRAT} & \text{if MITER = 2,} \\
!!   \mathrm{NEQ} + 2 & \text{if MITER = 3.} \end{cases}
!!   \end{aligned} $$
!! In the above formulas,
!!```text
!!          NNZ    = number of nonzero elements in the Jacobian matrix.
!!          LENRAT = the real to integer wordlength ratio (usually 1 in
!!                   single precision and 2 in double precision).
!!          (See the MF description for METH and MITER.)
!!```
!! Thus if MAXORD has its default value and NEQ is constant,
!! the minimum length of RWORK is:
!!$$ \begin{cases}
!!   20 + 16\,\mathrm{NEQ} & \text{for MF = 10,} \\
!!   20 + 16\,\mathrm{NEQ} + \mathrm{LWM} & \text{for MF = 11, 111, 211, 12, 112, 212,} \\
!!   22 + 17\,\mathrm{NEQ} & \text{for MF = 13,} \\
!!   20 + 9\,\mathrm{NEQ} & \text{for MF = 20,} \\
!!   20 + 9\,\mathrm{NEQ} + \mathrm{LWM} & \text{for MF = 21, 121, 221, 22, 122, 222,} \\
!!   22 + 10\,\mathrm{NEQ} & \text{for MF = 23.}
!!   \end{cases} $$
!! If MITER = 1 or 2, the above formula for LWM is only a
!! crude lower bound.  The required length of RWORK cannot
!! be readily predicted in general, as it depends on the
!! sparsity structure of the problem.  Some experimentation
!! may be necessary.
!!
!! The first 20 words of RWORK are reserved for conditional
!! and optional inputs and optional outputs.
!!
!! The following word in RWORK is a conditional input:
!!```text
!!            RWORK(1) = TCRIT = critical value of t which the solver
!!                       is not to overshoot.  Required if ITASK is
!!                       4 or 5, and ignored otherwise.  (See ITASK.)
!!```
!! LRW
!!
!! : the length of the array RWORK, as declared by the user.
!!          (This will be checked by the solver.)
!!
!! IWORK  =
!!
!! : integer work array.  The length of IWORK must be at least
!!
!!       31 + NEQ + NNZ   if MOSS = 0 and MITER = 1 or 2, or
!!       30               otherwise.
!!
!! (NNZ is the number of nonzero elements in df/dy.)
!!
!! In DLSODES, IWORK is used only for conditional and
!! optional inputs and optional outputs.
!!
!! The following two blocks of words in IWORK are conditional
!! inputs, required if MOSS = 0 and MITER = 1 or 2, but not
!! otherwise (see the description of MF for MOSS).
!!
!!       IWORK(30+j) = IA(j)     (j=1,...,NEQ+1)
!!       IWORK(31+NEQ+k) = JA(k) (k=1,...,NNZ)
!!
!! The two arrays IA and JA describe the sparsity structure
!! to be assumed for the Jacobian matrix.  JA contains the row
!! indices where nonzero elements occur, reading in columnwise
!! order, and IA contains the starting locations in JA of the
!! descriptions of columns 1,...,NEQ, in that order, with
!! IA(1) = 1.  Thus, for each column index j = 1,...,NEQ, the
!! values of the row index i in column j where a nonzero
!! element may occur are given by
!!
!!$$ i = \mathrm{JA}(k), \quad \text{where} \quad \mathrm{IA}(j) \le k < \mathrm{IA}(j+1). $$
!!
!! If NNZ is the total number of nonzero locations assumed,
!! then the length of the JA array is NNZ, and IA(NEQ+1) must
!! be NNZ + 1.  Duplicate entries are not allowed.
!!
!! LIW
!!
!! : the length of the array IWORK, as declared by the user.
!!   (This will be checked by the solver.)
!!
!! Note:  The work arrays must not be altered between calls to DLSODES
!! for the same problem, except possibly for the conditional and
!! optional inputs, and except for the last 3\*NEQ words of RWORK.
!! The latter space is used for internal scratch space, and so is
!! available for use by the user outside DLSODES between calls, if
!! desired (but not for use by F or JAC).
!!
!! JAC
!!
!! : name of user-supplied routine (MITER = 1 or MOSS = 1) to
!! compute the Jacobian matrix, df/dy, as a function of
!! the scalar t and the vector y.  It is to have the form
!!```fortran
!!       SUBROUTINE JAC (NEQ, T, Y, J, IAN, JAN, PDJ)
!!       DOUBLE PRECISION T, Y(*), IAN(*), JAN(*), PDJ(*)
!!```
!! where NEQ, T, Y, J, IAN, and JAN are input, and the array
!! PDJ, of length NEQ, is to be loaded with column J
!! of the Jacobian on output.  Thus df(i)/dy(J) is to be
!! loaded into PDJ(i) for all relevant values of i.
!! Here T and Y have the same meaning as in Subroutine F,
!! and J is a column index (1 to NEQ).  IAN and JAN are
!! undefined in calls to JAC for structure determination
!! (MOSS = 1).  otherwise, IAN and JAN are structure
!! descriptors, as defined under optional outputs below, and
!! so can be used to determine the relevant row indices i, if
!! desired.
!!
!! JAC need not provide df/dy exactly.  A crude
!! approximation (possibly with greater sparsity) will do.
!!
!! In any case, PDJ is preset to zero by the solver,
!! so that only the nonzero elements need be loaded by JAC.
!! Calls to JAC are made with J = 1,...,NEQ, in that order, and
!! each such set of calls is preceded by a call to F with the
!! same arguments NEQ, T, and Y.  Thus to gain some efficiency,
!! intermediate quantities shared by both calculations may be
!! saved in a user Common block by F and not recomputed by JAC,
!! if desired.  JAC must not alter its input arguments.
!! JAC must be declared External in the calling program.
!!
!! Subroutine JAC may access user-defined quantities in
!! NEQ(2),... and/or in Y(NEQ(1)+1),... if NEQ is an array
!! (dimensioned in JAC) and/or Y has length exceeding NEQ(1).
!! See the descriptions of NEQ and Y above.
!!
!! MF
!!
!! : the method flag.  Used only for input.
!! MF has three decimal digits-- MOSS, METH, MITER--
!!$$ \mathrm{MF} = 100\,\mathrm{MOSS} + 10\,\mathrm{METH} + \mathrm{MITER}. $$
!! MOSS indicates the method to be used to obtain the sparsity
!! structure of the Jacobian matrix if MITER = 1 or 2:

!!            MOSS = 0 | means the user has supplied IA and JA
!!                     | (see descriptions under IWORK above).
!!            MOSS = 1 | means the user has supplied JAC (see below)
!!                     | and the structure will be obtained from NEQ
!!                     | initial calls to JAC.
!!            MOSS = 2 | means the structure will be obtained from NEQ+1
!!                     | initial calls to F.
!! METH indicates the basic linear multistep method:
!!            METH = 1 | means the implicit Adams method.
!!            METH = 2 | means the method based on Backward
!!                     | Differentiation Formulas (BDFs).
!! MITER indicates the corrector iteration method:
!!
!!   value     | description
!!   --------- | --------------------------------------------
!!   MITER = 0 | means functional iteration (no Jacobian matrix
!!             | is involved).
!!   MITER = 1 | means chord iteration with a user-supplied
!!             | sparse Jacobian, given by Subroutine JAC.
!!   MITER = 2 | means chord iteration with an internally
!!             | generated (difference quotient) sparse Jacobian
!!             | (using NGP extra calls to F per df/dy value,
!!             | where NGP is an optional output described below.)
!!   MITER = 3 | means chord iteration with an internally
!!             | generated diagonal Jacobian approximation
!!             | (using 1 extra call to F per df/dy evaluation).
!!
!! If MITER = 1 or MOSS = 1, the user must supply a Subroutine
!! JAC (the name is arbitrary) as described above under JAC.
!! Otherwise, a dummy argument can be used.
!!
!! The standard choices for MF are:
!!
!!   value        | description
!!   ------------ | --------------------------------------------
!!   MF = 10      | for a nonstiff problem,
!!   MF = 21 or 22| for a stiff problem with IA/JA supplied
!!                | (21 if JAC is supplied, 22 if not),
!!   MF = 121     | for a stiff problem with JAC supplied,
!!                | but not IA/JA,
!!   MF = 222     | for a stiff problem with neither IA/JA nor
!!                | JAC supplied.
!!
!! The sparseness structure can be changed during the
!! problem by making a call to DLSODES with ISTATE = 3.
!!-----------------------------------------------------------------------
!!#### Optional Inputs.
!!
!! The following is a list of the optional inputs provided for in the
!! call sequence.  (See also Part 2.)  For each such input variable,
!! this table lists its name as used in this documentation, its
!! location in the call sequence, its meaning, and the default value.
!! The use of any of these inputs requires IOPT = 1, and in that
!! case all of these inputs are examined.  A value of zero for any
!! of these optional inputs will cause the default value to be used.
!! Thus to use a subset of the optional inputs, simply preload
!! locations 5 to 10 in RWORK and IWORK to 0.0 and 0 respectively, and
!! then set those of interest to nonzero values.
!!
!!  Name  | Location |    Meaning and Default Value
!!  ----- | -------- | ----------------------------------------------------
!!  H0    | RWORK(5) | the step size to be attempted on the first step.
!!        |          | The default value is determined by the solver.
!!        |          |
!!  HMAX  | RWORK(6) | the maximum absolute step size allowed.
!!        |          | The default value is infinite.
!!        |          |
!!  HMIN  | RWORK(7) | the minimum absolute step size allowed.
!!        |          | The default value is 0.  (This lower bound is not
!!        |          | enforced on the final step before reaching TCRIT
!!        |          | when ITASK = 4 or 5.)
!!        |          |
!!  SETH  | RWORK(8) | the element threshhold for sparsity determination
!!        |          | when MOSS = 1 or 2.  If the absolute value of
!!        |          | an estimated Jacobian element is .le. SETH, it
!!        |          | will be assumed to be absent in the structure.
!!        |          | The default value of SETH is 0.
!!        |          |
!!  MAXORD| IWORK(5) | the maximum order to be allowed.  The default
!!        |          | value is 12 if METH = 1, and 5 if METH = 2.
!!        |          | If MAXORD exceeds the default value, it will
!!        |          | be reduced to the default value.
!!        |          | If MAXORD is changed during the problem, it may
!!        |          | cause the current order to be reduced.
!!        |          |
!!  MXSTEP| IWORK(6) | maximum number of (internally defined) steps
!!        |          | allowed during one call to the solver.
!!        |          | The default value is 500.
!!        |          |
!!  MXHNIL| IWORK(7) | maximum number of messages printed (per problem)
!!        |          | warning that T + H = T on a step (H = step size).
!!        |          | This must be positive to result in a non-default
!!        |          | value.  The default value is 10.
!!
!!#### Optional Outputs.
!!
!! As optional additional output from DLSODES, the variables listed
!! below are quantities related to the performance of DLSODES
!! which are available to the user.  These are communicated by way of
!! the work arrays, but also have internal mnemonic names as shown.
!! Except where stated otherwise, all of these outputs are defined
!! on any successful return from DLSODES, and on any return with
!! ISTATE = -1, -2, -4, -5, or -6.  On an illegal input return
!! (ISTATE = -3), they will be unchanged from their existing values
!! (if any), except possibly for TOLSF, LENRW, and LENIW.
!! On any error return, outputs relevant to the error will be defined,
!! as noted below.
!!
!!  Name  | Location |     Meaning
!! ------ | -------- | --------------------------------------------------
!!  HU    | RWORK(11)| the step size in t last used (successfully).
!!        |          |
!!  HCUR  | RWORK(12)| the step size to be attempted on the next step.
!!        |          |
!!  TCUR  | RWORK(13)| the current value of the independent variable
!!        |          | which the solver has actually reached, i.e. the
!!        |          | current internal mesh point in t.  On output, TCUR
!!        |          | will always be at least as far as the argument
!!        |          | T, but may be farther (if interpolation was done).
!!        |          |
!!  TOLSF | RWORK(14)| a tolerance scale factor, greater than 1.0,
!!        |          | computed when a request for too much accuracy was
!!        |          | detected (ISTATE = -3 if detected at the start of
!!        |          | the problem, ISTATE = -2 otherwise).  If ITOL is
!!        |          | left unaltered but RTOL and ATOL are uniformly
!!        |          | scaled up by a factor of TOLSF for the next call,
!!        |          | then the solver is deemed likely to succeed.
!!        |          | (The user may also ignore TOLSF and alter the
!!        |          | tolerance parameters in any other way appropriate.)
!!        |          |
!!  NST   | IWORK(11)| the number of steps taken for the problem so far.
!!        |          |
!!  NFE   | IWORK(12)| the number of f evaluations for the problem so far,
!!        |          | excluding those for structure determination
!!        |          | (MOSS = 2).
!!        |          |
!!  NJE   | IWORK(13)| the number of Jacobian evaluations for the problem
!!        |          | so far, excluding those for structure determination
!!        |          | (MOSS = 1).
!!        |          |
!!  NQU   | IWORK(14)| the method order last used (successfully).
!!        |          |
!!  NQCUR | IWORK(15)| the order to be attempted on the next step.
!!        |          |
!!  IMXER | IWORK(16)| the index of the component of largest magnitude in
!!        |          | the weighted local error vector ( E(i)/EWT(i) ),
!!        |          | on an error return with ISTATE = -4 or -5.
!!        |          |
!!  LENRW | IWORK(17)| the length of RWORK actually required.
!!        |          | This is defined on normal returns and on an illegal
!!        |          | input return for insufficient storage.
!!        |          |
!!  LENIW | IWORK(18)| the length of IWORK actually required.
!!        |          | This is defined on normal returns and on an illegal
!!        |          | input return for insufficient storage.
!!        |          |
!!  NNZ   | IWORK(19)| the number of nonzero elements in the Jacobian
!!        |          | matrix, including the diagonal (MITER = 1 or 2).
!!        |          | (This may differ from that given by IA(NEQ+1)-1
!!        |          | if MOSS = 0, because of added diagonal entries.)
!!        |          |
!!  NGP   | IWORK(20)| the number of groups of column indices, used in
!!        |          | difference quotient Jacobian aproximations if
!!        |          | MITER = 2.  This is also the number of extra f
!!        |          | evaluations needed for each Jacobian evaluation.
!!        |          |
!!  NLU   | IWORK(21)| the number of sparse LU decompositions for the
!!        |          | problem so far.
!!        |          |
!!  LYH   | IWORK(22)| the base address in RWORK of the history array YH,
!!        |          | described below in this list.
!!        |          |
!!  IPIAN | IWORK(23)| the base address of the structure descriptor array
!!        |          | IAN, described below in this list.
!!        |          |
!!  IPJAN | IWORK(24)| the base address of the structure descriptor array
!!        |          | JAN, described below in this list.
!!        |          |
!!  NZL   | IWORK(25)| the number of nonzero elements in the strict lower
!!        |          | triangle of the LU factorization used in the chord
!!        |          | iteration (MITER = 1 or 2).
!!        |          |
!!  NZU   | IWORK(26)| the number of nonzero elements in the strict upper
!!        |          | triangle of the LU factorization used in the chord
!!        |          | iteration (MITER = 1 or 2).
!!        |          | The total number of nonzeros in the factorization
!!        |          | is therefore NZL + NZU + NEQ.
!!        |          |
!!
!! The following four arrays are segments of the RWORK array which
!! may also be of interest to the user as optional outputs.
!! For each array, the table below gives its internal name,
!! its base address, and its description.
!! For YH and ACOR, the base addresses are in RWORK (a real array).
!! The integer arrays IAN and JAN are to be obtained by declaring an
!! integer array IWK and identifying IWK(1) with RWORK(21), using either
!! an equivalence statement or a subroutine call.  Then the base
!! addresses IPIAN (of IAN) and IPJAN (of JAN) in IWK are to be obtained
!! as optional outputs IWORK(23) and IWORK(24), respectively.
!! Thus IAN(1) is IWK(IPIAN), etc.
!!
!! Name  | Base Address  |   Description
!! ----- | ------------- | ----------------------------------------------
!! IAN   |IPIAN (in IWK) | structure descriptor array of size NEQ + 1.
!!       |               |
!! JAN   |IPJAN (in IWK) | structure descriptor array of size NNZ.
!!       | (see above)   | IAN and JAN together describe the sparsity
!!       |               | structure of the Jacobian matrix, as used by
!!       |               | DLSODES when MITER = 1 or 2.
!!       |               | JAN contains the row indices of the nonzero
!!       |               | locations, reading in columnwise order, and
!!       |               | IAN contains the starting locations in JAN of
!!       |               | the descriptions of columns 1,...,NEQ, in
!!       |               | that order, with IAN(1) = 1.  Thus for each
!!       |               | j = 1,...,NEQ, the row indices i of the
!!       |               | nonzero locations in column j are
!!       |               | i = JAN(k),  IAN(j) .le. k .lt. IAN(j+1).
!!       |               | Note that IAN(NEQ+1) = NNZ + 1.
!!       |               | (If MOSS = 0, IAN/JAN may differ from the
!!       |               | input IA/JA because of a different ordering
!!       |               | in each column, and added diagonal entries.)
!!       |               |
!! YH    | LYH           | the Nordsieck history array, of size NYH by
!!       |  (optional    | (NQCUR + 1), where NYH is the initial value
!!       |   output)     | of NEQ.  For j = 0,1,...,NQCUR, column j+1
!!       |               | of YH contains HCUR\*\*j/factorial(j) times
!!       |               | the j-th derivative of the interpolating
!!       |               | polynomial currently representing the solution,
!!       |               | evaluated at t = TCUR.  The base address LYH
!!       |               | is another optional output, listed above.
!!       |               |
!! ACOR  |  LENRW-NEQ+1  | array of size NEQ used for the accumulated
!!       |               | corrections on each step, scaled on output
!!       |               | to represent the estimated local error in y
!!       |               | on the last step.  This is the vector E  in
!!       |               | the description of the error control.  It is
!!       |               | defined only on a successful return from
!!       |               | DLSODES.
!!
!!-----------------------------------------------------------------------
!!#### Part 2.  Other Routines Callable.
!!
!! The following are optional calls which the user may make to
!! gain additional capabilities in conjunction with DLSODES.
!! (The routines XSETUN and XSETF are designed to conform to the
!! SLATEC error handling package.)
!!
!!  Form of Call               |       Function
!!  -------------------------- | -----------------------------------------
!!   CALL XSETUN(LUN)          | Set the logical unit number, LUN, for
!!                             | output of messages from DLSODES, if
!!                             | the default is not desired.
!!                             | The default value of LUN is 6.
!!                             |
!!   CALL XSETF(MFLAG)         | Set a flag to control the printing of
!!                             | messages by DLSODES.
!!                             | MFLAG = 0 means do not print. (Danger:
!!                             | This risks losing valuable information.)
!!                             | MFLAG = 1 means print (the default).
!!                             |
!!                             | Either of the above calls may be made at
!!                             | any time and will take effect immediately.
!!                             |
!!   CALL DSRCMS(RSAV,ISAV,JOB)| saves and restores the contents of
!!                             | the internal Common blocks used by
!!                             | DLSODES (see Part 3 below).
!!                             | RSAV must be a real array of length 224
!!                             | or more, and ISAV must be an integer
!!                             | array of length 71 or more.
!!                             | JOB=1 means save Common into RSAV/ISAV.
!!                             | JOB=2 means restore Common from RSAV/ISAV.
!!                             |
!!                             | DSRCMS is useful if one is
!!                             | interrupting a run and restarting
!!                             | later, or alternating between two or
!!                             | more problems solved with DLSODES.
!!                             |
!!   CALL DINTDY(,,,,,)        | Provide derivatives of y, of various
!!        (see below)          | orders, at a specified point t, if
!!                             | desired.  It may be called only after
!!                             | a successful return from DLSODES.
!!
!! The detailed instructions for using DINTDY are as follows.
!! The form of the call is:
!!```fortran
!!      LYH = IWORK(22)
!!      CALL DINTDY (T, K, RWORK(LYH), NYH, DKY, IFLAG)
!!```
!! The input parameters are:
!!
!! T
!!
!! : value of independent variable where answers are desired
!! (normally the same as the T last returned by DLSODES).
!! For valid results, T must lie between TCUR - HU and TCUR.
!! (See optional outputs for TCUR and HU.)
!!
!! K
!!
!! : integer order of the derivative desired.  K must satisfy
!! 0 .le. K .le. NQCUR, where NQCUR is the current order
!! (See optional outputs).  The capability corresponding
!! to K = 0, i.e. computing y(T), is already provided
!! by DLSODES directly.  Since NQCUR .ge. 1, the first
!! derivative dy/dt is always available with DINTDY.
!!
!! LYH
!!
!! : the base address of the history array YH, obtained
!! as an optional output as shown above.
!! NYH
!!
!! : column length of YH, equal to the initial value of NEQ.
!!
!! The output parameters are:
!!
!! DKY
!!
!! : a real array of length NEQ containing the computed value
!! of the K-th derivative of y(t).
!!
!! IFLAG
!!
!! : integer flag, returned as 0 if K and T were legal,
!! -1 if K was illegal, and -2 if T was illegal.
!! On an error return, a message is also written.
!!
!!-----------------------------------------------------------------------
!!#### Part 3.  Save and Restore Problem State
!!
!! If the solution of a given problem by DLSODES is to be interrupted
!! and then later continued, such as when restarting an interrupted run
!! or alternating between two or more problems, the user should save,
!! following the return from the last DLSODES call prior to the
!! interruption, the contents of the call sequence variables and the
!! internal state variables, and later restore these values before the
!! next DLSODES call for that problem.  To save and restore the Common
!! blocks, use Subroutine DSRCMS (see Part 2 above).
!!
!!-----------------------------------------------------------------------
!!#### Part 4.  Optionally Replaceable Solver Routines.
!!
!! Below are descriptions of two routines in the DLSODES package which
!! relate to the measurement of errors.  Either routine can be
!! replaced by a user-supplied version, if desired.  However, since such
!! a replacement may have a major impact on performance, it should be
!! done only when absolutely necessary, and only with great caution.
!! (Note: The means by which the package version of a routine is
!! superseded by the user's version may be system-dependent.)
!!
!!#### (a) DEWSET.
!! The following subroutine is called just before each internal
!! integration step, and sets the array of error weights, EWT, as
!! described under ITOL/RTOL/ATOL above:
!!```fortran
!!     Subroutine DEWSET (NEQ, ITOL, RTOL, ATOL, YCUR, EWT)
!!```
!! where NEQ, ITOL, RTOL, and ATOL are as in the DLSODES call sequence,
!! YCUR contains the current dependent variable vector, and
!! EWT is the array of weights set by DEWSET.
!!
!! If the user supplies this subroutine, it must return in EWT(i)
!! (i = 1,...,NEQ) a positive quantity suitable for comparing errors
!! in y(i) to.  The EWT array returned by DEWSET is passed to the DVNORM
!! routine (see below), and also used by DLSODES in the computation
!! of the optional output IMXER, the diagonal Jacobian approximation,
!! and the increments for difference quotient Jacobians.
!!
!! In the user-supplied version of DEWSET, it may be desirable to use
!! the current values of derivatives of y.  Derivatives up to order NQ
!! are available from the history array YH, described above under
!! optional outputs.  In DEWSET, YH is identical to the YCUR array,
!! extended to NQ + 1 columns with a column length of NYH and scale
!! factors of H\*\*j/factorial(j).  On the first call for the problem,
!! given by NST = 0, NQ is 1 and H is temporarily set to 1.0.
!! NYH is the initial value of NEQ.  The quantities NQ, H, and NST
!! can be obtained by including in DEWSET the statements:
!!```fortran
!!     DOUBLE PRECISION RLS
!!     COMMON /DLS001/ RLS(218),ILS(37)
!!     NQ = ILS(33)
!!     NST = ILS(34)
!!     H = RLS(212)
!!```
!! Thus, for example, the current value of dy/dt can be obtained as
!! YCUR(NYH+i)/H  (i=1,...,NEQ)  (and the division by H is
!! unnecessary when NST = 0).
!!
!!#### (b) DVNORM.
!! The following is a real function routine which computes the weighted
!! root-mean-square norm of a vector v:
!! ```text
!!    D = DVNORM (N, V, W)
!! ```
!! where
!!$$ \begin{aligned}
!!   N &= \text{the length of the vector,} \\
!!   V &= \text{real array of length N containing the vector,} \\
!!   W &= \text{real array of length N containing weights,} \\
!!   D &= \sqrt{\frac{1}{N} \sum_{i=1}^{N} \bigl(V(i)\,W(i)\bigr)^2}.
!!   \end{aligned} $$
!! DVNORM is called with N = NEQ and with W(i) = 1.0/EWT(i), where
!! EWT is as set by Subroutine DEWSET.
!!
!! If the user supplies this function, it should return a non-negative
!! value of DVNORM suitable for use in the error control in DLSODES.
!! None of the arguments should be altered by DVNORM.
!! For example, a user-supplied DVNORM routine might:
!!
!!  - substitute a max-norm of (V(i)\*W(i)) for the RMS-norm, or
!!  - ignore some components of V in the norm, with the effect of
!!    suppressing the error control on those components of y.
!!
!!-----------------------------------------------------------------------
!!
!! References:
!!
!! 1.  Alan C. Hindmarsh,  ODEPACK, A Systematized Collection of ODE
!!     Solvers, in Scientific Computing, R. S. Stepleman et al. (Eds.),
!!     North-Holland, Amsterdam, 1983, pp. 55-64.
!!
!! 2.  S. C. Eisenstat, M. C. Gursky, M. H. Schultz, and A. H. Sherman,
!!     Yale Sparse Matrix Package: I. The Symmetric Codes,
!!     Int. J. Num. Meth. Eng., 18 (1982), pp. 1145-1151.
!!
!! 3.  S. C. Eisenstat, M. C. Gursky, M. H. Schultz, and A. H. Sherman,
!!     Yale Sparse Matrix Package: II. The Nonsymmetric Codes,
!!     Research Report No. 114, Dept. of Computer Sciences, Yale
!!     University, 1977.
!!
!!-----------------------------------------------------------------------
!!```text
!! Authors:    Alan C. Hindmarsh
!!             Center for Applied Scientific Computing, L-561
!!             Lawrence Livermore National Laboratory
!!             Livermore, CA 94551
!!
!!             Andrew H. Sherman
!!             J. S. Nolen and Associates
!!             Houston, TX 77084
!!```
!!### Pedigree:
!! This version of DLSODES is derived from the the 12 November 2003 version of
!! "DLSODES: Livermore Solver for Ordinary Differential Equations
!!          with general Sparse Jacobian matrix."
!!
!! This version is in double precision.
!!
!
! ### REVISION HISTORY  (YYYYMMDD)
!  19810120  DATE WRITTEN
!  19820315  Upgraded MDI in ODRV package: operates on M + M-transpose.
!  19820426  Numerous revisions in use of work arrays;
!            use wordlength ratio LENRAT; added IPISP & LRAT to Common;
!            added optional outputs IPIAN/IPJAN;
!            numerous corrections to comments.
!  19830503  Added routine CNTNZU; added NZL and NZU to /LSS001/;
!            changed ADJLR call logic; added optional outputs NZL & NZU;
!            revised counter initializations; revised PREP stmt. numbers;
!            corrections to comments throughout.
!  19870320  Corrected jump on test of umax in CDRV routine;
!            added ISTATE = -7 return.
!  19870330  Major update: corrected comments throughout;
!            removed TRET from Common; rewrote EWSET with 4 loops;
!            fixed t test in INTDY; added Cray directives in STODE;
!            in STODE, fixed DELP init. and logic around PJAC call;
!            combined routines to save/restore Common;
!            passed LEVEL = 0 in error message calls (except run abort).
!  20010425  Major update: convert source lines to upper case;
!            added *DECK lines; changed from 1 to * in dummy dimensions;
!            changed names R1MACH/D1MACH to RUMACH/DUMACH;
!            renamed routines for uniqueness across single/double prec.;
!            converted intrinsic names to generic form;
!            removed ILLIN and NTREP (data loaded) from Common;
!            removed all 'own' variables from Common;
!            changed error messages to quoted strings;
!            replaced XERRWV/XERRWD with 1993 revised version;
!            converted prologues, comments, error messages to mixed case;
!            converted arithmetic IF statements to logical IF statements;
!            numerous corrections to prologues and internal comments.
!  20010507  Converted single precision source to double precision.
!  20020502  Corrected declarations in descriptions of user routines.
!  20031105  Restored 'own' variables to Common blocks, to enable
!            interrupt/restart feature.
!  20031112  Added SAVE statements for data-loaded constants.
!
! ------------------------------------------------------------------------
!  Other routines in the DLSODES package.
!
!  In addition to Subroutine DLSODES, the DLSODES package includes the
!  following subroutines and function routines:
!   DIPREP   acts as an interface between DLSODES and DPREP, and also does
!            adjusting of work space pointers and work arrays.
!   DPREP    is called by DIPREP to compute sparsity and do sparse matrix
!            preprocessing if MITER = 1 or 2.
!   JGROUP   is called by DPREP to compute groups of Jacobian column
!            indices for use when MITER = 2.
!   ADJLR    adjusts the length of required sparse matrix work space.
!            It is called by DPREP.
!   CNTNZU   is called by DPREP and counts the nonzero elements in the
!            strict upper triangle of J + J-transpose, where J = df/dy.
!   DINTDY   computes an interpolated value of the y vector at t = TOUT.
!   DSTODE   is the core integrator, which does one step of the
!            integration and the associated error control.
!   DCFODE   sets all method coefficients and test constants.
!   DPRJS    computes and preprocesses the Jacobian matrix J = df/dy
!            and the Newton iteration matrix P = I - h*l0*J.
!   DSOLSS   manages solution of linear system in chord iteration.
!   DEWSET   sets the error weight vector EWT before each step.
!   DVNORM   computes the weighted RMS-norm of a vector.
!   DSRCMS   is a user-callable routine to save and restore
!            the contents of the internal Common blocks.
!   ODRV     constructs a reordering of the rows and columns of
!            a matrix by the minimum degree algorithm.  ODRV is a
!            driver routine which calls Subroutines MD, MDI, MDM,
!            MDP, MDU, and SRO.  See Ref. 2 for details.  (The ODRV
!            module has been modified since Ref. 2, however.)
!   CDRV     performs reordering, symbolic factorization, numerical
!            factorization, or linear system solution operations,
!            depending on a path argument ipath.  CDRV is a
!            driver routine which calls Subroutines NROC, NSFC,
!            NNFC, NNSC, and NNTC.  See Ref. 3 for details.
!            DLSODES uses CDRV to solve linear systems in which the
!            coefficient matrix is  P = I - con*J, where I is the
!            identity, con is a scalar, and J is an approximation to
!            the Jacobian df/dy.  Because CDRV deals with rowwise
!            sparsity descriptions, CDRV works with P-transpose, not P.
!   XERRWD, XSETUN, XSETF, and IXSAV handle the printing of all
!            error messages and warnings.  XERRWD is machine-dependent.
!  Note:  DVNORM, and IXSAV are function routines.
!  All the others are subroutines.
!
recursive subroutine dlsodes(me,Neq,Y,T,Tout,Itol,Rtol,Atol,Itask,Istate,Iopt,Rwork,Lrw,Iwork,Liw,Mf)
    class(odepack_class), intent(inout) :: me   !! the solver state
    !
    real(wp), dimension(*) :: Y   !! on input (ISTATE = 1), the initial values of y(t) at t = T, of length
                                  !! NEQ(1); on output, the values at the new T
    real(wp), dimension(*), intent(in) :: Atol   !! the absolute tolerance (an array of length NEQ if ITOL = 2 or 4)
    real(wp), dimension(*), intent(in) :: Rtol   !! the relative tolerance (an array of length NEQ if ITOL = 3 or 4)
    integer, intent(in) :: Iopt   !! 0 if no optional inputs are used, 1 if they are (in RWORK and IWORK)
    integer, intent(inout) :: Istate   !! on input, 1 for the first call of a problem, 2 for a subsequent call,
                                       !! 3 for a subsequent call with changed inputs; on output, 2 on success,
                                       !! 1 if nothing was done (TOUT = T), or negative on an error (see Part 1 of the description above)
    integer, intent(in) :: Itask   !! the task: 1 for normal computation of output values of y at
                                   !! t = TOUT; 2 to 5 for the other options (see Part 1 of the description above)
    integer, intent(in) :: Itol   !! the type of error control, 1 to 4: RTOL and ATOL scalars (1), ATOL
                                  !! an array (2), RTOL an array (3), or both arrays (4)
    integer, intent(in) :: Liw   !! the declared length of IWORK
    integer, intent(in) :: Lrw   !! the declared length of RWORK
    integer, intent(in) :: Mf   !! the method flag, 100*MOSS + 10*METH + MITER: 10 for a nonstiff
                                !! problem; 21 or 22 for a stiff problem with IA/JA supplied (21 if JAC
                                !! is supplied, 22 if not); 121 for a stiff problem with JAC supplied,
                                !! but not IA/JA; 222 with neither (see Part 1 of the description above)
    integer, intent(inout), dimension(Liw) :: Iwork   !! the integer work array, with the optional inputs (and IA and JA if
                                                      !! MOSS = 0) and outputs; its minimum length is given in Part 1 of the
                                                      !! description above
    integer, dimension(*) :: Neq   !! the number of first-order ODEs, in NEQ(1); NEQ(2),... may hold
                                   !! other integer data for F and JAC
    real(wp), intent(inout), dimension(Lrw) :: Rwork   !! the real work array, with the optional inputs and outputs; its
                                                       !! minimum length is given in Part 1 of the description above
    real(wp), intent(inout) :: T   !! on input, the value of the independent variable; on output, the
                                   !! current value of t (normally TOUT)
    real(wp), intent(in) :: Tout   !! the next value of t at which output is desired

    real(wp) :: no_ydoti(1)   !! (DLSODES has no YDOTI)

    call dlsodes_common(me,Neq,Y,no_ydoti,T,Tout,Itol,Rtol,Atol,Itask,Istate,Iopt,Rwork,Lrw,Iwork,Liw,Mf,VARIANT_DLSODES)

end subroutine dlsodes

!-----------------------------------------------------------------------
!> The body of DLSODES and of DLSODIS (the implicit form, with sparse
!! matrices): the two drivers differ only in the problem form (the
!! preprocessing, the initial dy/dt, the step routine and its error
!! returns) and in the wording of a few messages.
recursive subroutine dlsodes_common(me,Neq,Y,Ydoti,T,Tout,Itol,Rtol,Atol,Itask,Istate,Iopt,Rwork,Lrw,Iwork,Liw,Mf,variant)
    class(odepack_class), intent(inout) :: me   !! the solver state
    integer, dimension(*) :: Neq   !! the number of equations, in NEQ(1); NEQ(2),... may hold other
                                   !! integer data for the user routines
    real(wp), dimension(*) :: Y   !! on input (ISTATE = 0 or 1), the initial values of y(t) at t = T; on
                                  !! output, the values at the new T
    real(wp), dimension(*) :: Ydoti   !! DLSODIS only: the initial value of dy/dt (ISTATE = 1), and work
                                      !! space, of length NEQ (a placeholder for DLSODES)
    real(wp), intent(inout) :: T   !! on input, the value of the independent variable; on output, the
                                   !! current value of t (normally TOUT)
    real(wp), intent(in) :: Tout   !! the next value of t at which output is desired
    integer, intent(in) :: Itol   !! the type of error control, 1 to 4: RTOL and ATOL scalars (1), ATOL
                                  !! an array (2), RTOL an array (3), or both arrays (4)
    real(wp), dimension(*), intent(in) :: Rtol   !! the relative tolerance (an array of length NEQ if ITOL = 3 or 4)
    real(wp), dimension(*), intent(in) :: Atol   !! the absolute tolerance (an array of length NEQ if ITOL = 2 or 4)
    integer, intent(in) :: Itask   !! the task: 1 for normal computation of output values of y at
                                   !! t = TOUT; 2 to 5 for the other options (see the drivers)
    integer, intent(inout) :: Istate   !! the state of the calculation, as described in the drivers
    integer, intent(in) :: Iopt   !! 0 if no optional inputs are used, 1 if they are (in RWORK and IWORK)
    integer, intent(in) :: Lrw   !! the declared length of RWORK
    real(wp), intent(inout), dimension(Lrw) :: Rwork   !! the real work array, with the optional inputs and outputs
    integer, intent(in) :: Liw   !! the declared length of IWORK
    integer, intent(inout), dimension(Liw) :: Iwork   !! the integer work array, with the optional inputs (and the
                                                      !! sparsity structure, if given) and outputs
    integer, intent(in) :: Mf   !! the method flag, 100*MOSS + 10*METH + MITER (see the drivers)
    integer, intent(in) :: variant   !! the driver: `VARIANT_DLSODES` or `VARIANT_DLSODIS`

    logical :: first_step   !! the first step of the problem (ISTATE = 0 or 1)
    logical :: implicit   !! DLSODIS: the implicit form A dy/dt = g(t,y)
    logical :: ia_ja_given   !! IA and JA are given in IWORK
    character(len=9) :: pfx   !! the start of the messages: the driver's name
    real(wp) :: atoli, ewti, h0, hmax, rh, rtoli, tcrit, tolsf, tp
    integer :: i, ier, igo, imax, imul, imxer, ipflag, ipgo, irem, ires, istate_min, j, kgo, leniw, &
             & lenrw, lenyht, lf0, lia, lic, lja, ljc, lrtem, lwtem, lyd0, lyhd, lyhn, mf1, ncolm
    logical :: h_cut   !! H was cut so as not to pass TCRIT
    logical :: ihit
    integer, parameter :: mxhnl0 = 10, mxstp0 = 500   !! default MXHNIL, MXSTEP
    integer, parameter :: mord(2) = [12, 5]   !! default maximum orders (Adams, BDF)
    character(60) :: msg
    integer, allocatable :: iwm(:)   !! the integer work space of the sparse solvers
    !
    ! -----------------------------------------------------------------------
    !  The following two internal Common blocks contain
    !  (a) variables which are local to any subroutine but whose values must
    !      be preserved between calls to the routine ("own" variables), and
    !  (b) variables which are communicated between subroutines.
    !  The block DLS001 is declared in subroutines DLSODES, DIPREP, DPREP,
    !  DINTDY, DSTODE, DPRJS, and DSOLSS.
    !  The block DLSS01 is declared in subroutines DLSODES, DIPREP, DPREP,
    !  DPRJS, and DSOLSS.
    !  Groups of variables are replaced by dummy arrays in the Common
    !  declarations in routines where those variables are not used.
    ! -----------------------------------------------------------------------

    ! -----------------------------------------------------------------------
    !  LENRAT, the ratio of the wordlength for a real number to that for an
    !  integer (1 for single precision, 2 for double, 4 for quadruple), is
    !  set in odepack_kinds from the real kind.
    ! -----------------------------------------------------------------------
    implicit = variant==VARIANT_DLSODIS
    if ( implicit ) then
        pfx = 'DLSODIS- '
        istate_min = 0
    else
        pfx = 'DLSODES- '
        istate_min = 1
    end if
    ! -----------------------------------------------------------------------
    !  Block A.
    !  This code block is executed on every call.
    !  It tests ISTATE and ITASK for legality and branches appropriately.
    !  If ISTATE .gt. 1 but the flag INIT shows that initialization has
    !  not yet been done, an error return occurs.
    !  If ISTATE = 1 (DLSODIS: 0 or 1) and TOUT = T, return immediately.
    ! -----------------------------------------------------------------------
    ihit = .false.
    first_step = .false.
    if ( Istate<istate_min .or. Istate>3 ) then
        ! -----------------------------------------------------------------------
        !  Block I.
        !  The following block handles all error returns due to illegal input
        !  (ISTATE = -3), as detected before calling the core integrator.
        !  First the error message routine is called.  If the illegal input
        !  is a negative ISTATE, the run is aborted (apparent infinite loop).
        ! -----------------------------------------------------------------------
        msg = pfx//'ISTATE (=I1) illegal.'
        call me%xerrwd(msg,30,1,0,1,Istate,0,0,0.0_wp,0.0_wp)
        if ( Istate>=0 ) then
            call illegal_input()
            return
        end if
        !
        msg = pfx//'Run aborted.. apparent infinite loop.    '
        call me%xerrwd(msg,50,303,2,0,0,0,0,0.0_wp,0.0_wp)
        return
    else
        if ( Itask<1 .or. Itask>5 ) then
            msg = pfx//'ITASK (=I1) illegal. '
            call me%xerrwd(msg,30,2,0,1,Itask,0,0,0.0_wp,0.0_wp)
            call illegal_input()
            return
        else
            if ( Istate<=1 ) then
                me%dls1%init = 0
                if ( Tout==T ) return
            elseif ( me%dls1%init==0 ) then
                if ( implicit ) then
                    msg = 'DLSODIS-ISTATE .gt. 1 but DLSODIS not initialized.'
                else
                    msg = 'DLSODES- ISTATE.gt.1 but DLSODES not initialized. '
                end if
                call me%xerrwd(msg,50,3,0,0,0,0,0,0.0_wp,0.0_wp)
                call illegal_input()
                return
            end if
            if ( Istate/=2 ) then   ! (ISTATE = 2: skip to the stop conditions, Block D)
                ! -----------------------------------------------------------------------
                !  Block B.
                !  The next code block is executed for the initial call (ISTATE = 1,
                !  or 0 or 1 in DLSODIS), or for a continuation call with parameter
                !  changes (ISTATE = 3).
                !  It contains checking of all inputs and various initializations.
                !  If ISTATE = 0 or 1, the final setting of work space pointers, the matrix
                !  preprocessing, and other initializations are done in Block C.
                !
                !  First check legality of the non-optional inputs NEQ, ITOL, IOPT,
                !  and MF.
                ! -----------------------------------------------------------------------
                if ( Neq(1)<=0 ) then
                    msg = pfx//'NEQ (=I1) .lt. 1     '
                    call me%xerrwd(msg,30,4,0,1,Neq(1),0,0,0.0_wp,0.0_wp)
                    call illegal_input()
                    return
                else
                    if ( Istate>1 ) then
                        if ( Neq(1)>me%dls1%n ) then
                            msg = pfx//'ISTATE = 3 and NEQ increased (I1 to I2). '
                            call me%xerrwd(msg,50,5,0,2,me%dls1%n,Neq(1),0,0.0_wp,0.0_wp)
                            call illegal_input()
                            return
                        end if
                    end if
                    me%dls1%n = Neq(1)
                    if ( Itol<1 .or. Itol>4 ) then
                        msg = pfx//'ITOL (=I1) illegal.  '
                        call me%xerrwd(msg,30,6,0,1,Itol,0,0,0.0_wp,0.0_wp)
                        call illegal_input()
                        return
                    elseif ( Iopt<0 .or. Iopt>1 ) then
                        msg = pfx//'IOPT (=I1) illegal.  '
                        call me%xerrwd(msg,30,7,0,1,Iopt,0,0,0.0_wp,0.0_wp)
                        call illegal_input()
                        return
                    else
                        me%dlss%moss = Mf/100
                        mf1 = Mf - 100*me%dlss%moss
                        me%dls1%meth = mf1/10
                        me%dls1%miter = mf1 - 10*me%dls1%meth
                        if ( implicit ) then
                            if ( me%dlss%moss<0 .or. me%dlss%moss>4 ) then
                                call mf_illegal()
                                return
                            end if
                            if ( me%dls1%miter==2 .and. me%dlss%moss==1 ) me%dlss%moss = me%dlss%moss + 1
                            if ( me%dls1%miter==2 .and. me%dlss%moss==3 ) me%dlss%moss = me%dlss%moss + 1
                            if ( me%dls1%miter==1 .and. me%dlss%moss==2 ) me%dlss%moss = me%dlss%moss - 1
                            if ( me%dls1%miter==1 .and. me%dlss%moss==4 ) me%dlss%moss = me%dlss%moss - 1
                        else
                            if ( me%dlss%moss<0 .or. me%dlss%moss>2 ) then
                                call mf_illegal()
                                return
                            end if
                        end if
                        if ( me%dls1%meth<1 .or. me%dls1%meth>2 ) then
                            call mf_illegal()
                            return
                        end if
                        if ( implicit ) then
                            if ( me%dls1%miter<1 .or. me%dls1%miter>2 ) then
                                call mf_illegal()
                                return
                            end if
                        else
                            if ( me%dls1%miter<0 .or. me%dls1%miter>3 ) then
                                call mf_illegal()
                                return
                            end if
                            if ( me%dls1%miter==0 .or. me%dls1%miter==3 ) me%dlss%moss = 0
                        end if
                        !  Next process and check the optional inputs. --------------------------
                        if ( Iopt==1 ) then
                            me%dls1%maxord = Iwork(5)
                            if ( me%dls1%maxord<0 ) then
                                msg = pfx//'MAXORD (=I1) .lt. 0  '
                                call me%xerrwd(msg,30,11,0,1,me%dls1%maxord,0,0,0.0_wp,0.0_wp)
                                call illegal_input()
                                return
                            else
                                if ( me%dls1%maxord==0 ) me%dls1%maxord = 100
                                me%dls1%maxord = min(me%dls1%maxord,mord(me%dls1%meth))
                                me%dls1%mxstep = Iwork(6)
                                if ( me%dls1%mxstep<0 ) then
                                    msg = pfx//'MXSTEP (=I1) .lt. 0  '
                                    call me%xerrwd(msg,30,12,0,1,me%dls1%mxstep,0,0,0.0_wp,0.0_wp)
                                    call illegal_input()
                                    return
                                else
                                    if ( me%dls1%mxstep==0 ) me%dls1%mxstep = mxstp0
                                    me%dls1%mxhnil = Iwork(7)
                                    if ( me%dls1%mxhnil<0 ) then
                                        msg = pfx//'MXHNIL (=I1) .lt. 0  '
                                        call me%xerrwd(msg,30,13,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                                        call illegal_input()
                                        return
                                    else
                                        if ( me%dls1%mxhnil==0 ) me%dls1%mxhnil = mxhnl0
                                        if ( Istate<=1 ) then
                                            h0 = Rwork(5)
                                            if ( (Tout-T)*h0<0.0_wp ) then
                                                msg = pfx//'TOUT (=R1) behind T (=R2)      '
                                                call me%xerrwd(msg,40,14,0,0,0,0,2,Tout,T)
                                                msg = '      Integration direction is given by H0 (=R1)  '
                                                call me%xerrwd(msg,50,14,0,0,0,0,1,h0,0.0_wp)
                                                call illegal_input()
                                                return
                                            end if
                                        end if
                                        hmax = Rwork(6)
                                        if ( hmax<0.0_wp ) then
                                            msg = pfx//'HMAX (=R1) .lt. 0.0  '
                                            call me%xerrwd(msg,30,15,0,0,0,0,1,hmax,0.0_wp)
                                            call illegal_input()
                                            return
                                        else
                                            me%dls1%hmxi = 0.0_wp
                                            if ( hmax>0.0_wp ) me%dls1%hmxi = 1.0_wp/hmax
                                            me%dls1%hmin = Rwork(7)
                                            if ( me%dls1%hmin<0.0_wp ) then
                                                msg = pfx//'HMIN (=R1) .lt. 0.0  '
                                                call me%xerrwd(msg,30,16,0,0,0,0,1,me%dls1%hmin,0.0_wp)
                                                call illegal_input()
                                                return
                                            elseif ( .not.implicit ) then
                                                me%dlss%seth = Rwork(8)
                                                if ( me%dlss%seth<0.0_wp ) then
                                                    msg = 'DLSODES- SETH (=R1) .lt. 0.0  '
                                                    call me%xerrwd(msg,30,9,0,0,0,0,1,me%dlss%seth,0.0_wp)
                                                    call illegal_input()
                                                    return
                                                end if
                                            end if
                                        end if
                                    end if
                                end if
                            end if
                        else
                            me%dls1%maxord = mord(me%dls1%meth)
                            me%dls1%mxstep = mxstp0
                            me%dls1%mxhnil = mxhnl0
                            if ( Istate<=1 ) h0 = 0.0_wp
                            me%dls1%hmxi = 0.0_wp
                            me%dls1%hmin = 0.0_wp
                            if ( .not.implicit ) me%dlss%seth = 0.0_wp
                        end if
                        !  Check RTOL and ATOL for legality. ------------------------------------
                        rtoli = Rtol(1)
                        atoli = Atol(1)
                        do i = 1, me%dls1%n
                            if ( Itol>=3 ) rtoli = Rtol(i)
                            if ( Itol==2 .or. Itol==4 ) atoli = Atol(i)
                            if ( rtoli<0.0_wp ) then
                                if ( implicit ) then
                                    msg = 'DLSODIS- RTOL(=I1) is R1 .lt. 0.0       '
                                else
                                    msg = 'DLSODES- RTOL(I1) is R1 .lt. 0.0        '
                                end if
                                call me%xerrwd(msg,40,19,0,1,i,0,1,rtoli,0.0_wp)
                                call illegal_input()
                                return
                            elseif ( atoli<0.0_wp ) then
                                if ( implicit ) then
                                    msg = 'DLSODIS- ATOL(=I1) is R1 .lt. 0.0       '
                                else
                                    msg = 'DLSODES- ATOL(I1) is R1 .lt. 0.0        '
                                end if
                                call me%xerrwd(msg,40,20,0,1,i,0,1,atoli,0.0_wp)
                                call illegal_input()
                                return
                            end if
                        end do
                        ! -----------------------------------------------------------------------
                        !  Compute required work array lengths, as far as possible, and test
                        !  these against LRW and LIW.  Then set tentative pointers for work
                        !  arrays.  Pointers to RWORK/IWORK segments are named by prefixing L to
                        !  the name of the segment.  E.g., the segment YH starts at RWORK(LYH).
                        !  Segments of RWORK (in order) are denoted  WM, YH, SAVF, EWT, ACOR
                        !  (SAVR for SAVF in DLSODIS).
                        !  If MITER = 1 or 2, the required length of the matrix work space WM
                        !  is not yet known, and so a crude minimum value is used for the
                        !  initial tests of LRW and LIW, and YH is temporarily stored as far
                        !  to the right in RWORK as possible, to leave the maximum amount
                        !  of space for WM for matrix preprocessing.  Thus if MITER = 1 or 2
                        !  and MOSS .ne. 2 (DLSODIS: MOSS .ne. 2 or 4), some of the segments of
                        !  RWORK are temporarily omitted, as they are not needed in the
                        !  preprocessing.  These omitted segments are: ACOR if ISTATE = 1,
                        !  EWT and ACOR if ISTATE = 3 and MOSS = 1, and SAVF, EWT, and ACOR if
                        !  ISTATE = 3 and MOSS = 0.
                        ! -----------------------------------------------------------------------
                        me%dlss%lrat = lenrat
                        if ( Istate<=1 ) me%dls1%nyh = me%dls1%n
                        me%dlss%lwmin = 0
                        if ( me%dls1%miter==1 ) me%dlss%lwmin = 4*me%dls1%n + 10*me%dls1%n/me%dlss%lrat
                        if ( me%dls1%miter==2 ) me%dlss%lwmin = 4*me%dls1%n + 11*me%dls1%n/me%dlss%lrat
                        if ( me%dls1%miter==3 ) me%dlss%lwmin = me%dls1%n + 2
                        me%dlss%lenyh = (me%dls1%maxord+1)*me%dls1%nyh
                        me%dlss%lrest = me%dlss%lenyh + 3*me%dls1%n
                        lenrw = 20 + me%dlss%lwmin + me%dlss%lrest
                        Iwork(17) = lenrw
                        leniw = 30
                        if ( implicit ) then
                            ia_ja_given = me%dlss%moss/=1 .and. me%dlss%moss/=2
                        else
                            ia_ja_given = me%dlss%moss==0 .and. me%dls1%miter/=0 .and. me%dls1%miter/=3
                        end if
                        if ( ia_ja_given ) leniw = leniw + me%dls1%n + 1
                        Iwork(18) = leniw
                        if ( lenrw>Lrw ) then
                            call rwork_insufficient()
                            return
                        end if
                        if ( leniw>Liw ) then
                            call iwork_insufficient()
                            return
                        end if
                        lia = 31
                        if ( ia_ja_given ) leniw = leniw + Iwork(lia+me%dls1%n) - 1
                        Iwork(18) = leniw
                        if ( leniw>Liw ) then
                            call iwork_insufficient()
                            return
                        end if
                        lja = lia + me%dls1%n + 1
                        lia = min(lia,Liw)
                        lja = min(lja,Liw)
                        if ( implicit ) then
                            ! IC and JC (the structure of A), if given (MOSS = 0)
                            lic = leniw + 1
                            if ( me%dlss%moss==0 ) leniw = leniw + me%dls1%n + 1
                            Iwork(18) = leniw
                            if ( leniw>Liw ) then
                                call iwork_insufficient()
                                return
                            end if
                            if ( me%dlss%moss==0 ) leniw = leniw + Iwork(lic+me%dls1%n) - 1
                            Iwork(18) = leniw
                            if ( leniw>Liw ) then
                                call iwork_insufficient()
                                return
                            end if
                            ljc = lic + me%dls1%n + 1
                            lic = min(lic,Liw)
                            ljc = min(ljc,Liw)
                        end if
                        me%dls1%lwm = 21
                        if ( Istate<=1 ) me%dls1%nq = Istate
                        ncolm = min(me%dls1%nq+1,me%dls1%maxord+2)
                        me%dlss%lenyhm = ncolm*me%dls1%nyh
                        lenyht = me%dlss%lenyh
                        if ( me%dls1%miter==1 .or. me%dls1%miter==2 ) lenyht = me%dlss%lenyhm
                        imul = 2
                        if ( Istate==3 ) imul = me%dlss%moss
                        if ( Istate==3 .and. me%dlss%moss==3 ) imul = 1
                        if ( me%dlss%moss==2 .or. me%dlss%moss==4 ) imul = 3
                        lrtem = lenyht + imul*me%dls1%n
                        lwtem = me%dlss%lwmin
                        if ( me%dls1%miter==1 .or. me%dls1%miter==2 ) lwtem = Lrw - 20 - lrtem
                        me%dlss%lenwk = lwtem
                        lyhn = me%dls1%lwm + lwtem
                        me%dls1%lsavf = lyhn + lenyht
                        me%dls1%lewt = me%dls1%lsavf + me%dls1%n
                        me%dls1%lacor = me%dls1%lewt + me%dls1%n
                        me%dlss%istatc = Istate
                        if ( Istate<=1 ) then
                            ! -----------------------------------------------------------------------
                            !  Block C.
                            !  The next block is for the initial call only (ISTATE = 0 or 1).
                            !  It contains all remaining initializations, the initial call to F
                            !  (DLSODIS: the call to DAINVGS if ISTATE = 0), the sparse matrix
                            !  preprocessing (MITER = 1 or 2), and the calculation of the initial
                            !  step size.
                            !  The error weights in EWT are inverted after being loaded.
                            ! -----------------------------------------------------------------------
                            me%dls1%lyh = lyhn
                            Iwork(22) = me%dls1%lyh
                            me%dls1%tn = T
                            me%dls1%nst = 0
                            if ( implicit ) me%dls1%nfe = 0
                            me%dls1%h = 1.0_wp
                            me%dlss%nnz = 0
                            me%dlss%ngp = 0
                            me%dlss%nzl = 0
                            me%dlss%nzu = 0
                            !  Load the initial value vector in YH. ---------------------------------
                            do i = 1, me%dls1%n
                                Rwork(i+me%dls1%lyh-1) = Y(i)
                            end do
                            if ( implicit ) then
                                if ( Istate==1 ) then
                                    !  Initial dy/dt was supplied.  Load it into YH (LYD0 points to YH(*,2).)
                                    lyd0 = me%dls1%lyh + me%dls1%nyh
                                    do i = 1, me%dls1%n
                                        Rwork(i+lyd0-1) = Ydoti(i)
                                    end do
                                end if
                            else
                                !  Initial call to F.  (LF0 points to YH(*,2).) -------------------------
                                lf0 = me%dls1%lyh + me%dls1%nyh
                                call me%call_ode_f(Neq,T,Y,Rwork(lf0))
                                me%dls1%nfe = 1
                            end if
                            !  Load and invert the EWT array.  (H is temporarily set to 1.0.) -------
                            i = update_ewt(me,Itol,Rtol,Atol,Rwork)
                            if ( i/=0 ) then
                                call ewt_not_positive()
                                return
                            end if
                            if ( me%dls1%miter/=0 .and. me%dls1%miter/=3 ) then
                                !  DIPREP and DPREP (DIPREPI and DPREPI) do sparse matrix preprocessing
                                !  if MITER = 1 or 2. ---------------------------------------------------
                                me%dls1%lacor = min(me%dls1%lacor,Lrw)
                                call preprocess()
                                select case (ipgo)
                                case (2:9)
                                    call preprocessing_error()
                                    return
                                case default
                                    Iwork(22) = me%dls1%lyh
                                    if ( lenrw>Lrw ) then
                                        call rwork_insufficient()
                                        return
                                    end if
                                endselect
                            end if
                            if ( implicit ) then
                                !  Compute initial dy/dt, if necessary, and load it into YH.-------------
                                lyd0 = me%dls1%lyh + me%dls1%n
                                if ( Istate==0 ) then
                                    call take_iwk(me, me%dlss%lrat*me%dlss%lenwk, iwm)
                                    call dainvgs(me,Neq,T,Y,Rwork(me%dls1%lwm),iwm,Rwork(me%dls1%lacor),Rwork(lyd0),ier)
                                    call give_iwk(me, iwm)
                                    me%dls1%nfe = me%dls1%nfe + 1
                                    igo = ier + 1
                                    select case (igo)
                                    case (2)
                                        !  DAINVGS failed because RES set IRES to 2 or 3. -----------------------
                                        msg = 'DLSODIS- Attempt to initialize dy/dt failed       '
                                        call me%xerrwd(msg,50,209,0,0,0,0,0,0.0_wp,0.0_wp)
                                        msg = '      because residual routine set its error flag '
                                        call me%xerrwd(msg,50,209,0,0,0,0,0,0.0_wp,0.0_wp)
                                        msg = '      to IRES = (I1)'
                                        call me%xerrwd(msg,20,209,0,1,ier,0,0,0.0_wp,0.0_wp)
                                        Istate = -8
                                        return
                                    case (3,4)
                                        !  DAINVGS failed because matrix A was singular. ------------------------
                                        msg = 'DLSODIS- Attempt to initialize dy/dt failed because matrix A'
                                        call me%xerrwd(msg,60,208,0,0,0,0,0,0.0_wp,0.0_wp)
                                        msg = '     was singular.  CDRV returned zero pivot error flag.    '
                                        call me%xerrwd(msg,60,208,0,0,0,0,0,0.0_wp,0.0_wp)
                                        msg = 'DAINVGS set its error flag to IER = (I1)'
                                        call me%xerrwd(msg,40,208,0,1,ier,0,0,0.0_wp,0.0_wp)
                                        Istate = -8
                                        return
                                    case default
                                    endselect
                                end if
                            end if
                            !  Check TCRIT for legality (ITASK = 4 or 5). ---------------------------
                            if ( Itask==4 .or. Itask==5 ) then
                                tcrit = Rwork(1)
                                if ( (tcrit-Tout)*(Tout-T)<0.0_wp ) then
                                    call tcrit_behind_tout()
                                    return
                                end if
                                if ( h0/=0.0_wp .and. (T+h0-tcrit)*h0>0.0_wp ) h0 = tcrit - T
                            end if
                            !  Initialize all remaining parameters. ---------------------------------
                            me%dls1%uround = epsilon(0.0_wp)
                            me%dls1%jstart = 0
                            if ( me%dls1%miter/=0 ) Rwork(me%dls1%lwm) = sqrt(me%dls1%uround)
                            if ( .not.implicit ) then
                                me%dlss%msbj = 50
                                me%dlss%nslj = 0
                                me%dlss%ccmxj = 0.2_wp
                                me%dlss%psmall = 1000.0_wp*me%dls1%uround
                                me%dlss%rbig = 0.01_wp/me%dlss%psmall
                            end if
                            me%dls1%nhnil = 0
                            me%dls1%nje = 0
                            me%dlss%nlu = 0
                            me%dls1%nslast = 0
                            me%dls1%hu = 0.0_wp
                            me%dls1%nqu = 0
                            me%dls1%ccmax = 0.3_wp
                            me%dls1%maxcor = 3
                            me%dls1%msbp = 20
                            me%dls1%mxncf = 10
                            !  The step size H0 to be attempted on the first step, unless the user has
                            !  supplied a value for this (initial_step_size). -----------------------
                            lf0 = me%dls1%lyh + me%dls1%nyh
                            if ( h0==0.0_wp ) then
                                if ( .not.initial_step_size(me,Itol,Rtol,Atol,Y,T,Tout,Rwork(lf0),Rwork(me%dls1%lewt),.false., &
                                                            h0) ) then
                                    msg = pfx//'TOUT(=R1) too close to T(=R2) to start integration.'
                                    call me%xerrwd(msg,60,22,0,0,0,0,2,Tout,T)
                                    call illegal_input()
                                    return
                                end if
                            end if
                            !  Adjust H0 if necessary to meet HMAX bound. ---------------------------
                            rh = abs(h0)*me%dls1%hmxi
                            if ( rh>1.0_wp ) h0 = h0/rh
                            !  Load H with H0 and scale YH(*,2) by H0. ------------------------------
                            me%dls1%h = h0
                            do i = 1, me%dls1%n
                                Rwork(i+lf0-1) = h0*Rwork(i+lf0-1)
                            end do
                            first_step = .true.   ! (skip Block D, and the EWT update before the first step)
                        else
                            ! -----------------------------------------------------------------------
                            !  ISTATE = 3.  Move YH to its new location.
                            !  Note that only the part of YH needed for the next step, namely
                            !  MIN(NQ+1,MAXORD+2) columns, is actually moved.
                            !  A temporary error weight array EWT is loaded if MOSS = 2 (or 4).
                            !  Sparse matrix processing is done in DIPREP/DPREP (DIPREPI/DPREPI)
                            !  if MITER = 1 or 2.
                            !  If MAXORD was reduced below NQ, then the pointers are finally set
                            !  so that SAVF is identical to YH(*,MAXORD+2).
                            ! -----------------------------------------------------------------------
                            lyhd = me%dls1%lyh - lyhn
                            imax = lyhn - 1 + me%dlss%lenyhm
                            !  Move YH.  Move right if LYHD < 0; move left if LYHD > 0. -------------
                            if ( lyhd<0 ) then
                                do i = lyhn, imax
                                    j = imax + lyhn - i
                                    Rwork(j) = Rwork(j+lyhd)
                                end do
                            end if
                            if ( lyhd>0 ) then
                                do i = lyhn, imax
                                    Rwork(i) = Rwork(i+lyhd)
                                end do
                            end if
                            me%dls1%lyh = lyhn
                            Iwork(22) = me%dls1%lyh
                            if ( me%dls1%miter/=0 .and. me%dls1%miter/=3 ) then
                                if ( me%dlss%moss==2 .or. me%dlss%moss==4 ) then
                                    !  Temporarily load EWT if MITER = 1 or 2 and MOSS = 2 (or 4). ----------
                                    i = update_ewt(me,Itol,Rtol,Atol,Rwork)
                                    if ( i/=0 ) then
                                        call ewt_not_positive()
                                        return
                                    end if
                                end if
                                !  DIPREP and DPREP (DIPREPI and DPREPI) do sparse matrix preprocessing
                                !  if MITER = 1 or 2. ---------------------------------------------------
                                me%dls1%lsavf = min(me%dls1%lsavf,Lrw)
                                me%dls1%lewt = min(me%dls1%lewt,Lrw)
                                me%dls1%lacor = min(me%dls1%lacor,Lrw)
                                call preprocess()
                                select case (ipgo)
                                case (2:9)
                                    call preprocessing_error()
                                    return
                                case default
                                    Iwork(22) = me%dls1%lyh
                                    if ( lenrw>Lrw ) then
                                        call rwork_insufficient()
                                        return
                                    end if
                                    if ( .not.implicit ) then
                                        ! The preprocessing overwrote the saved matrix P: have DPRJS
                                        ! evaluate the Jacobian on the next step, instead of reusing P.
                                        me%dlss%nslj = me%dls1%nst - me%dlss%msbj
                                    end if
                                endselect
                            end if
                            !  Set flag to signal parameter changes to DSTODE (DSTODI). -------------
                            me%dls1%jstart = -1
                            if ( implicit ) then
                                if ( me%dls1%nq>me%dls1%maxord ) then
                                    !  MAXORD was reduced below NQ.  Copy YH(*,MAXORD+2) into YDOTI. --------
                                    do i = 1, me%dls1%n
                                        Ydoti(i) = Rwork(i+me%dls1%lsavf-1)
                                    end do
                                end if
                            end if
                            !  If NEQ was reduced, zero part of YH to avoid undefined references. --
                            call zero_yh_beyond_order(me,Rwork)
                        end if
                    end if
                end if
            end if   ! (ISTATE /= 2)
        end if
        ! -----------------------------------------------------------------------
        !  Block D.
        !  The next code block is for continuation calls only (ISTATE = 2 or 3)
        !  and is to check stop conditions before taking a step.
        ! -----------------------------------------------------------------------
        if ( .not.first_step ) then
            me%dls1%nslast = me%dls1%nst
            select case (stop_before_step(me,Itask,Tout,Rwork,Y,T,tcrit,ihit,tp,h_cut,.false.))
            case (STOP_AT_TN)
                call return_at_tn()
                return
            case (STOP_AT_TOUT)
                call return_ok()
                return
            case (STOP_TOUT_BEHIND_TCUR)
                msg = pfx//'ITASK = I1 and TOUT (=R1) behind TCUR - HU (= R2)  '
                call me%xerrwd(msg,60,23,0,1,Itask,0,2,Tout,tp)
                call illegal_input()
                return
            case (STOP_TCRIT_BEHIND_TCUR)
                call tcrit_behind_tcur()
                return
            case (STOP_TCRIT_BEHIND_TOUT)
                call tcrit_behind_tout()
                return
            case (STOP_DINTDY_FAILED)
                call trouble_in_dintdy()
                return
            end select
            if ( h_cut .and. Istate==2 ) me%dls1%jstart = -2
        end if   ! (.not.first_step)
    end if
    ! -----------------------------------------------------------------------
    !  Block E.
    !  The next block is normally executed for all calls and contains
    !  the call to the one-step core integrator DSTODE (DSTODI).
    !
    !  This is a looping point for the integration steps.
    !
    !  First check for too many steps being taken, update EWT (if not at
    !  start of problem), check for too much accuracy being requested, and
    !  check for H below the roundoff level in T.
    ! -----------------------------------------------------------------------
    STEP: do
        if ( .not.first_step ) then
            if ( (me%dls1%nst-me%dls1%nslast)>=me%dls1%mxstep ) then
                ! -----------------------------------------------------------------------
                !  Block H.
                !  The following block handles all unsuccessful returns other than
                !  those for illegal input.  First the error message routine is called.
                !  If there was an error test or convergence test failure, IMXER is set.
                !  Then Y is loaded from YH and T is set to TN.
                !  The optional outputs are loaded into the work arrays before returning.
                ! -----------------------------------------------------------------------
                !  The maximum number of steps was taken before reaching TOUT. ----------
                msg = pfx//'At current T (=R1), MXSTEP (=I1) steps   '
                call me%xerrwd(msg,50,201,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      taken on this call before reaching TOUT     '
                call me%xerrwd(msg,50,201,0,1,me%dls1%mxstep,0,1,me%dls1%tn,0.0_wp)
                Istate = -1
                call error_return_with_ydoti()
                return
            else
                i = update_ewt(me,Itol,Rtol,Atol,Rwork)
                if ( i/=0 ) then
                    !  EWT(i) .le. 0.0 for some i (not at start of problem). ----------------
                    ewti = Rwork(me%dls1%lewt+i-1)
                    msg = pfx//'At T (=R1), EWT(I1) has become R2 .le. 0.'
                    call me%xerrwd(msg,50,202,0,1,i,0,2,me%dls1%tn,ewti)
                    Istate = -6
                    call error_return()
                    return
                end if
            end if
        end if
        first_step = .false.
        tolsf = me%dls1%uround*dvnorm(me%dls1%n,Rwork(me%dls1%lyh),Rwork(me%dls1%lewt))
        if ( tolsf<=1.0_wp ) then
            if ( (me%dls1%tn+me%dls1%h)==me%dls1%tn ) then
                me%dls1%nhnil = me%dls1%nhnil + 1
                if ( me%dls1%nhnil<=me%dls1%mxhnil ) then
                    msg = pfx//'Warning..Internal T (=R1) and H (=R2) are'
                    call me%xerrwd(msg,50,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '      such that in the machine, T + H = T on the next step  '
                    call me%xerrwd(msg,60,101,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '     (H = step size). Solver will continue anyway.'
                    call me%xerrwd(msg,50,101,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                    if ( me%dls1%nhnil>=me%dls1%mxhnil ) then
                        msg = pfx//'Above warning has been issued I1 times.  '
                        call me%xerrwd(msg,50,102,0,0,0,0,0,0.0_wp,0.0_wp)
                        msg = '     It will not be issued again for this problem.'
                        call me%xerrwd(msg,50,102,0,1,me%dls1%mxhnil,0,0,0.0_wp,0.0_wp)
                    end if
                end if
            end if
            call take_iwk(me, me%dlss%lrat*me%dlss%lenwk, iwm)
            if ( implicit ) then
                ! -----------------------------------------------------------------------
                !      CALL DSTODI(NEQ,Y,YH,NYH,YH1,EWT,SAVF,SAVR,ACOR,WM,WM,RES,
                !                  ADDA,JAC,DPRJIS,DSOLSS)
                !  Note: SAVF in DSTODI occupies the same space as YDOTI in DLSODIS.
                ! -----------------------------------------------------------------------
                call dstodi(me,Neq,Y,Rwork(me%dls1%lyh),me%dls1%nyh,Rwork(me%dls1%lewt), &
                          & Ydoti,Rwork(me%dls1%lsavf),Rwork(me%dls1%lacor),           &
                          & Rwork(me%dls1%lwm),iwm,dprjis,dsolss)
            else
                ! -----------------------------------------------------------------------
                !     CALL DSTODE(NEQ,Y,YH,NYH,YH,EWT,SAVF,ACOR,WM,WM,f,JAC,DPRJS,DSOLSS)
                ! -----------------------------------------------------------------------
                call dstode(me,Neq,Y, &
                          & Rwork(me%dls1%lyh), &
                          & me%dls1%nyh, &
                          & Rwork(me%dls1%lewt), Rwork(me%dls1%lsavf),Rwork(me%dls1%lacor), &
                          & Rwork(me%dls1%lwm), iwm,dprjs,dsolss)
            end if
            call give_iwk(me, iwm)
            kgo = 1 - me%dls1%kflag
            !
            !  KGO = 1:success; 2:error test failure; 3:convergence failure;
            !        4 (DLSODES): fatal error from CDRV via DPRJS or DSOLSS;
            !        4 (DLSODIS): RES ordered return; 5:RES returned error;
            !        6:fatal error from CDRV via DPRJIS or DSOLSS.
            select case (kgo)
            case (2)
                !  KFLAG = -1.  Error test failed repeatedly or with ABS(H) = HMIN. -----
                if ( implicit ) then
                    msg = 'DLSODIS- At T (=R1) and step size H (=R2), the    '
                    call me%xerrwd(msg,50,204,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '     error test failed repeatedly or with ABS(H) = HMIN     '
                    call me%xerrwd(msg,60,204,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                else
                    msg = 'DLSODES- At T(=R1) and step size H(=R2), the error'
                    call me%xerrwd(msg,50,204,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '      test failed repeatedly or with ABS(H) = HMIN'
                    call me%xerrwd(msg,50,204,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                end if
                Istate = -4
                call compute_imxer()
                return
            case (3)
                !  KFLAG = -2.  Convergence failed repeatedly or with ABS(H) = HMIN. ----
                msg = pfx//'At T (=R1) and step size H (=R2), the    '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      corrector convergence failed repeatedly     '
                call me%xerrwd(msg,50,205,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      or with ABS(H) = HMIN   '
                call me%xerrwd(msg,30,205,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                Istate = -5
                call compute_imxer()
                return
            case (4,6)
                if ( kgo==4 .and. implicit ) then
                    ! DLSODIS: RES ordered a return (KFLAG = -3); ISTATE = 3 is returned
                    ! at the current T (Block G)
                else
                    !  KFLAG = -3 (DLSODIS: -5).  Fatal error flag returned by DPRJS or
                    !  DSOLSS (DPRJIS or DSOLSS) (CDRV). ------------------------------------
                    msg = pfx//'At T (=R1) and step size H (=R2), a fatal'
                    call me%xerrwd(msg,50,207,0,0,0,0,0,0.0_wp,0.0_wp)
                    msg = '      error flag was returned by CDRV (by way of  '
                    call me%xerrwd(msg,50,207,0,0,0,0,0,0.0_wp,0.0_wp)
                    if ( implicit ) then
                        msg = '      Subroutine DPRJIS or DSOLSS)      '
                    else
                        msg = '      Subroutine DPRJS or DSOLSS)       '
                    end if
                    call me%xerrwd(msg,40,207,0,0,0,0,2,me%dls1%tn,me%dls1%h)
                    if ( implicit ) then
                        Istate = -9
                    else
                        Istate = -7
                    end if
                    call error_return_with_ydoti()
                    return
                end if
            case (5)
                !  IRES = 3 returned by RES, despite retries by DSTODI. -----------------
                msg = 'DLSODIS- At T (=R1) residual routine returned     '
                call me%xerrwd(msg,50,206,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '    error IRES = 3 repeatedly.'
                call me%xerrwd(msg,30,206,1,0,0,0,0,me%dls1%tn,0.0_wp)
                Istate = -7
                call error_return()
                return
            case default
                ! -----------------------------------------------------------------------
                !  Block F.
                !  The following block handles the case of a successful return from the
                !  core integrator (KFLAG = 0).  Test for stop conditions.
                ! -----------------------------------------------------------------------
                me%dls1%init = 1
                select case (stop_after_step(me,Itask,Tout,Rwork,Y,T,tcrit,ihit))
                case (STOP_CONTINUE)
                    cycle STEP
                case (STOP_AT_TOUT)
                    call return_ok()
                    return
                end select   ! (STOP_AT_TN: Block G)
            endselect
        else
            tolsf = tolsf*2.0_wp
            if ( me%dls1%nst==0 ) then
                msg = pfx//'At start of problem, too much accuracy   '
                call me%xerrwd(msg,50,26,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      requested for precision of machine..  See TOLSF (=R1) '
                call me%xerrwd(msg,60,26,0,0,0,0,1,tolsf,0.0_wp)
                Rwork(14) = tolsf
                call illegal_input()
                return
            else
                !  Too much accuracy requested for machine precision. -------------------
                msg = pfx//'At T (=R1), too much accuracy requested  '
                call me%xerrwd(msg,50,203,0,0,0,0,0,0.0_wp,0.0_wp)
                msg = '      for precision of machine..  See TOLSF (=R2) '
                call me%xerrwd(msg,50,203,0,0,0,0,2,me%dls1%tn,tolsf)
                Rwork(14) = tolsf
                Istate = -2
                call error_return()
                return
            end if
        end if
        ! -----------------------------------------------------------------------
        !  Block G.
        !  The following block handles all successful returns from DLSODES
        !  (DLSODIS).
        !  If ITASK .ne. 1, Y is loaded from YH and T is set accordingly.
        !  ISTATE is set to 2, and the optional outputs are loaded into the
        !  work arrays before returning.
        ! -----------------------------------------------------------------------
        call return_at_tn()
        return
    end do STEP

contains

    subroutine preprocess()
        !! the sparse matrix preprocessing (DIPREP, or DIPREPI for DLSODIS), and
        !! the work space it needs; IPGO = 1 on success (otherwise see
        !! preprocessing_error)
        if ( implicit ) then
            call diprepi(me,Neq,Y,Ydoti,Rwork,Lrw,Iwork(lia),Iwork(lja),Iwork(lic),Iwork(ljc),ipflag)
        else
            call diprep(me,Neq,Y,Rwork,Lrw,Iwork(lia),Iwork(lja),ipflag)
        end if
        lenrw = me%dls1%lwm - 1 + me%dlss%lenwk + me%dlss%lrest
        Iwork(17) = lenrw
        if ( ipflag/=-1 ) Iwork(23) = me%dlss%ipian
        if ( ipflag/=-1 ) Iwork(24) = me%dlss%ipjan
        ipgo = -ipflag + 1
    end subroutine preprocess

    subroutine preprocessing_error()
        !! the error return for a failed sparse matrix preprocessing (IPGO = 2
        !! to 9)
        select case (ipgo)
        case (2)
            call rwork_insufficient_for_dprep()
        case (3)
            call rwork_insufficient_for_jgroup()
        case (4)
            call rwork_insufficient_for_odrv()
        case (5)
            call odrv_error()
        case (6)
            call rwork_insufficient_for_cdrv()
        case (7)
            call cdrv_error()
        case (8,9)
            call ires_error_in_dprepi()
        endselect
    end subroutine preprocessing_error

    subroutine return_at_tn()   ! (label 300)
        call load_y_from_yh(me,Rwork,Y)
        T = me%dls1%tn
        if ( Itask==4 .or. Itask==5 ) then
            if ( ihit ) T = tcrit
        end if
        call return_ok()
    end subroutine return_at_tn

    subroutine return_ok()   ! (label 400)
        Istate = 2
        if ( implicit ) then
            if ( me%dls1%kflag==-3 ) Istate = 3
        end if
        call common_outputs(me,Rwork,Iwork)
        Iwork(19) = me%dlss%nnz
        Iwork(20) = me%dlss%ngp
        Iwork(21) = me%dlss%nlu
        Iwork(25) = me%dlss%nzl
        Iwork(26) = me%dlss%nzu
    end subroutine return_ok

    subroutine compute_imxer()   ! (label 500)
        imxer = largest_error_component(me,Rwork)
        Iwork(16) = imxer
        !  Set Y vector, T, and optional outputs (DLSODIS: compute the residual
        !  if relevant). --------------------------------------------------------
        call error_return_with_ydoti()
    end subroutine compute_imxer

    subroutine error_return_with_ydoti()   ! (label 600)
        !! the error return, also with YDOTI (the residual at the current
        !! values, in DLSODIS)
        integer :: i
        if ( .not.implicit ) then
            call error_return()
            return
        end if
        lyd0 = me%dls1%lyh + me%dls1%nyh
        do i = 1, me%dls1%n
            Rwork(i+me%dls1%lsavf-1) = Rwork(i+lyd0-1)/me%dls1%h
            Y(i) = Rwork(i+me%dls1%lyh-1)
        end do
        ires = 1
        call me%call_ode_res(Neq,me%dls1%tn,Y,Rwork(me%dls1%lsavf),Ydoti,ires)
        me%dls1%nfe = me%dls1%nfe + 1
        if ( ires>1 ) then
            msg = 'DLSODIS- Residual routine set its flag IRES       '
            call me%xerrwd(msg,50,210,0,0,0,0,0,0.0_wp,0.0_wp)
            msg = '      to (I1) when called for final output.       '
            call me%xerrwd(msg,50,210,0,1,ires,0,0,0.0_wp,0.0_wp)
        end if
        call error_outputs()
    end subroutine error_return_with_ydoti

    subroutine error_return()   ! (label 700)
        call load_y_from_yh(me,Rwork,Y)
        call error_outputs()
    end subroutine error_return

    subroutine error_outputs()   ! (label 800)
        T = me%dls1%tn
        call common_outputs(me,Rwork,Iwork)
        Iwork(19) = me%dlss%nnz
        Iwork(20) = me%dlss%ngp
        Iwork(21) = me%dlss%nlu
        Iwork(25) = me%dlss%nzl
        Iwork(26) = me%dlss%nzu
    end subroutine error_outputs

    subroutine mf_illegal()   ! (label 900)
        msg = pfx//'MF (=I1) illegal.    '
        call me%xerrwd(msg,30,8,0,1,Mf,0,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine mf_illegal

    subroutine rwork_insufficient()   ! (label 1000)
        msg = pfx//'RWORK length is insufficient to proceed. '
        call me%xerrwd(msg,50,17,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENRW (=I1), exceeds LRW (=I2)'
        call me%xerrwd(msg,60,17,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine rwork_insufficient

    subroutine iwork_insufficient()   ! (label 1100)
        msg = pfx//'IWORK length is insufficient to proceed. '
        call me%xerrwd(msg,50,18,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENIW (=I1), exceeds LIW (=I2)'
        call me%xerrwd(msg,60,18,0,2,leniw,Liw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine iwork_insufficient

    subroutine ewt_not_positive()   ! (label 1200)
        ewti = Rwork(me%dls1%lewt+i-1)
        msg = pfx//'EWT(I1) is R1 .le. 0.0         '
        call me%xerrwd(msg,40,21,0,1,i,0,1,ewti,0.0_wp)
        call illegal_input()
    end subroutine ewt_not_positive

    subroutine tcrit_behind_tcur()   ! (label 1300)
        msg = pfx//'ITASK = 4 or 5 and TCRIT (=R1) behind TCUR (=R2)   '
        call me%xerrwd(msg,60,24,0,0,0,0,2,tcrit,me%dls1%tn)
        call illegal_input()
    end subroutine tcrit_behind_tcur

    subroutine tcrit_behind_tout()   ! (label 1400)
        msg = pfx//'ITASK = 4 or 5 and TCRIT (=R1) behind TOUT (=R2)   '
        call me%xerrwd(msg,60,25,0,0,0,0,2,tcrit,Tout)
        call illegal_input()
    end subroutine tcrit_behind_tout

    subroutine trouble_in_dintdy()   ! (label 1500)
        msg = pfx//'Trouble in DINTDY.  ITASK = I1, TOUT = R1'
        call me%xerrwd(msg,50,27,0,1,Itask,0,1,Tout,0.0_wp)
        call illegal_input()
    end subroutine trouble_in_dintdy

    subroutine rwork_insufficient_for_dprep()   ! (label 1600)
        if ( implicit ) then
            msg = 'DLSODIS- RWORK length insufficient (for Subroutine DPREPI). '
        else
            msg = 'DLSODES- RWORK length insufficient (for Subroutine DPREP).  '
        end if
        call me%xerrwd(msg,60,28,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENRW (=I1), exceeds LRW (=I2)'
        call me%xerrwd(msg,60,28,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine rwork_insufficient_for_dprep

    subroutine rwork_insufficient_for_jgroup()   ! (label 1700)
        msg = pfx//'RWORK length insufficient (for Subroutine JGROUP). '
        call me%xerrwd(msg,60,29,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENRW (=I1), exceeds LRW (=I2)'
        call me%xerrwd(msg,60,29,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine rwork_insufficient_for_jgroup

    subroutine rwork_insufficient_for_odrv()   ! (label 1800)
        msg = pfx//'RWORK length insufficient (for Subroutine ODRV).   '
        call me%xerrwd(msg,60,30,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENRW (=I1), exceeds LRW (=I2)'
        call me%xerrwd(msg,60,30,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine rwork_insufficient_for_odrv

    subroutine odrv_error()   ! (label 1900)
        msg = pfx//'Error from ODRV in Yale Sparse Matrix Package.     '
        call me%xerrwd(msg,60,31,0,0,0,0,0,0.0_wp,0.0_wp)
        imul = (me%dlss%iys-1)/me%dls1%n
        irem = me%dlss%iys - imul*me%dls1%n
        msg = '      At T (=R1), ODRV returned error flag = I1*NEQ + I2.   '
        call me%xerrwd(msg,60,31,0,2,imul,irem,1,me%dls1%tn,0.0_wp)
        call illegal_input()
    end subroutine odrv_error

    subroutine rwork_insufficient_for_cdrv()   ! (label 2000)
        msg = pfx//'RWORK length insufficient (for Subroutine CDRV).   '
        call me%xerrwd(msg,60,32,0,0,0,0,0,0.0_wp,0.0_wp)
        msg = '        Length needed is .ge. LENRW (=I1), exceeds LRW (=I2)'
        call me%xerrwd(msg,60,32,0,2,lenrw,Lrw,0,0.0_wp,0.0_wp)
        call illegal_input()
    end subroutine rwork_insufficient_for_cdrv

    subroutine cdrv_error()   ! (label 2100)
        msg = pfx//'Error from CDRV in Yale Sparse Matrix Package.     '
        call me%xerrwd(msg,60,33,0,0,0,0,0,0.0_wp,0.0_wp)
        imul = (me%dlss%iys-1)/me%dls1%n
        irem = me%dlss%iys - imul*me%dls1%n
        msg = '      At T (=R1), CDRV returned error flag = I1*NEQ + I2.   '
        call me%xerrwd(msg,60,33,0,2,imul,irem,1,me%dls1%tn,0.0_wp)
        if ( imul==2 ) then
            msg = '        Duplicate entry in sparsity structure descriptors.  '
            call me%xerrwd(msg,60,33,0,0,0,0,0,0.0_wp,0.0_wp)
        end if
        if ( imul==3 .or. imul==6 ) then
            msg = '        Insufficient storage for NSFC (called by CDRV).     '
            call me%xerrwd(msg,60,33,0,0,0,0,0,0.0_wp,0.0_wp)
        end if
        !
        call illegal_input()
    end subroutine cdrv_error

    subroutine ires_error_in_dprepi()   ! (label 2200)
        msg = 'DLSODIS- At T (=R1) residual routine (called by DPREPI)     '
        call me%xerrwd(msg,60,34,0,0,0,0,0,0.0_wp,0.0_wp)
        ier = -ipflag - 5
        msg = '     returned error IRES (=I1)'
        call me%xerrwd(msg,30,34,0,1,ier,0,1,me%dls1%tn,0.0_wp)
        !
        call illegal_input()
    end subroutine ires_error_in_dprepi

    subroutine illegal_input()   ! (label 2300)
        Istate = -3
    end subroutine illegal_input

end subroutine dlsodes_common

end module odepack_dlsodes
