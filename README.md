![ODEPACK](https://raw.githubusercontent.com/jacobwilliams/odepack/master/docs/images/odepack.png)

[![Language](https://img.shields.io/badge/-Fortran-734f96?logo=fortran&logoColor=white)](https://github.com/topics/fortran)
![Build Status](https://github.com/jacobwilliams/odepack/actions/workflows/CI.yml/badge.svg?branch=master)
[![Docs](https://img.shields.io/badge/docs-online-blue.svg)](https://jacobwilliams.github.io/odepack/index.html)
[![codecov](https://codecov.io/gh/jacobwilliams/odepack/branch/master/graph/badge.svg)](https://codecov.io/gh/jacobwilliams/odepack)


# ODEPACK for modern Fortran

[ODEPACK](https://computing.llnl.gov/projects/odepack) is Alan Hindmarsh's
collection of nine solvers for the initial value problem for ordinary
differential equations: LSODE and its variants, for stiff and nonstiff
systems, explicit (dy/dt = f(t,y)) or linearly implicit
(A(t,y) dy/dt = g(t,y)), with full, banded, sparse, block tridiagonal or
Krylov (matrix-free) linear algebra, and root finding.

This is ODEPACK in modern Fortran, with an object-oriented interface:

* **One solver type per family** (`lsode_solver`, `lsoda_solver`, ...) in the
  module `odepack`. The user routines take the solver object and
  assumed-shape arrays; the solver sizes and owns its work space.
* **Thread-safe**: no COMMON blocks, `SAVE` variables or other global state.
  Any number of solvers can be used at the same time, nested, copied, or in
  parallel threads.
* **Never prints or stops** unless asked: errors are status codes, and the
  ODEPACK messages are recorded in the solver.
* **The same results as the original**, bit for bit: the computation is that
  of the Fortran 77 code (with its bundled BLAS/LINPACK routines), and a
  compatibility harness checks it against the original sources from netlib.
  A few bugs of the original were fixed along the way (see
  [docs/MODERNIZATION.md](docs/MODERNIZATION.md)).
* Free-form modern Fortran: modules, `implicit none` and intents everywhere,
  no `GO TO`, no `EQUIVALENCE`, no shared real/integer storage, no legacy
  compiler flags.

## Example

The Robertson chemical kinetics problem (stiff), from the DLSODE
documentation ([example/robertson.f90](example/robertson.f90)):

```fortran
program robertson
use odepack
implicit none

type(lsode_solver) :: s
type(ode_stats) :: st
real(wp) :: y(3), tout
integer :: k, status

call s%initialize(3, f, jac=jac, method=ODE_BDF)
call s%set_tolerances(1.0e-4_wp, [1.0e-6_wp, 1.0e-10_wp, 1.0e-6_wp])
call s%start(0.0_wp, [1.0_wp, 0.0_wp, 0.0_wp])

tout = 0.4_wp
do k = 1, 12
    call s%integrate(tout, y, status)
    if (status /= ODE_SUCCESS) error stop s%message()
    write (*, '(A,ES11.4,A,3ES14.6)') ' At t =', tout, '   y =', y
    tout = tout*10.0_wp
end do

st = s%stats()
write (*, '(/A,I4,A,I4,A,I4)') ' No. steps =', st%steps, ',  No. f-s =', st%f_evaluations, &
    ',  No. J-s =', st%jacobian_evaluations

contains

subroutine f(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in) :: t, y(:)
    real(wp), intent(out) :: ydot(:)
    ydot(1) = -0.04_wp*y(1) + 1.0e4_wp*y(2)*y(3)
    ydot(3) = 3.0e7_wp*y(2)*y(2)
    ydot(2) = -ydot(1) - ydot(3)
end subroutine f

subroutine jac(me, t, y, ml, mu, pd)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in) :: t, y(:)
    integer, intent(in) :: ml, mu
    real(wp), intent(inout) :: pd(:,:)
    pd(1, 1) = -0.04_wp
    pd(1, 2) = 1.0e4_wp*y(3)
    pd(1, 3) = 1.0e4_wp*y(2)
    pd(2, 1) = 0.04_wp
    pd(2, 3) = -pd(1, 3)
    pd(3, 2) = 6.0e7_wp*y(2)
    pd(2, 2) = -pd(1, 2) - pd(3, 2)
end subroutine jac

end program robertson
```

## The solvers

| Type | Original | Problem and method |
|---|---|---|
| `lsode_solver` | DLSODE | dy/dt = f(t,y); Adams (nonstiff) or BDF (stiff); full, banded or diagonal Jacobian, user-supplied or internal, or functional iteration |
| `lsoda_solver` | DLSODA | as DLSODE, switching automatically between Adams and BDF |
| `lsodar_solver` | DLSODAR | DLSODA, also finding the roots of functions g(t,y) |
| `lsodes_solver` | DLSODES | DLSODE with a sparse Jacobian; its structure given, or found from calls of `jac` or `f` |
| `lsodpk_solver` | DLSODPK | DLSODE with preconditioned Krylov methods (SPIOM, SPIGMR, PCG, PCGS) for the linear systems |
| `lsodkr_solver` | DLSODKR | DLSODPK with root finding, also switching between functional and Newton iteration |
| `lsodi_solver` | DLSODI | A(t,y) dy/dt = g(t,y) (given as the residual r = g - A s), full or banded matrices |
| `lsoibt_solver` | DLSOIBT | as DLSODI, with block tridiagonal matrices |
| `lsodis_solver` | DLSODIS | as DLSODI, with sparse matrices |

## Using a solver

All the solvers share the methods of the base type `ode_solver`:

| | |
|---|---|
| `initialize(n, ...)` | the problem: its size and user routines, and the method (each type has its own arguments; see below). Resets all the settings. |
| `set_tolerances(rtol, atol)` | relative and absolute tolerances, scalars or vectors |
| `set_step(h0, hmin, hmax)` | the initial step size, and bounds on it |
| `set_limits(max_order, max_steps, max_warnings)` | the maximum order, steps per call, and t + h = t warnings |
| `set_tcrit(tcrit)`, `clear_tcrit()` | a point that the integration must not go past |
| `start(t0, y0)` | start an integration |
| `integrate(tout, y, status)` | integrate to `tout`, returning y(tout) |
| `step(tout, y, status)` | take one step (towards `tout`) |
| `interpolate(t, k, dky)` | the k-th derivative of y at t, in the last step |
| `t()`, `y()`, `stats()` | the current t and y, and the statistics (`ode_stats`: steps, evaluations, orders, step sizes, work space, and each family's own counters) |
| `status()`, `message()` | the status of the last call, and a description of it |
| `messages()`, `set_message_printing(on, unit)` | the ODEPACK messages of the last call (also warnings), and whether they are printed |

Settings changed after `start` apply from the next call, as ISTATE = 3 did.
After an error the integration can go on from where it stopped.

**Status codes.** `ODE_SUCCESS` (0); `ODE_ROOT` (1, `lsodar_solver` and
`lsodkr_solver`: stopped at a root, see `roots()`); `ODE_RES_STOP` (2, the
implicit solvers: `res` set `ires = 2`). Errors are negative, with the
values of ISTATE: `ODE_TOO_MUCH_WORK`, `ODE_TOO_MUCH_ACCURACY`,
`ODE_ILLEGAL_INPUT`, `ODE_ERROR_TEST_FAILURES`,
`ODE_CONVERGENCE_FAILURES`, `ODE_ZERO_ERROR_WEIGHT`, `ODE_RES_ERROR`,
`ODE_INITIAL_YDOT_FAILED`, `ODE_SPARSE_SOLVER_ERROR`. Calling a solver the
wrong way (for example, `integrate` before `start`) is `ODE_ILLEGAL_INPUT`
too.

**User routines.** Their interfaces are given in the module (`ode_rhs`,
`ode_jacobian`, `ode_roots`, `ode_sparse_jacobian`, `ode_residual`,
`ode_add_a`, `ode_residual_jacobian`, `ode_block_add_a`,
`ode_block_jacobian`, `ode_sparse_add_a`, `ode_sparse_residual_jacobian`,
`ode_preconditioner_setup`, `ode_preconditioner_solve`). Each takes the
solver as its first argument, `class(ode_solver)`, so a problem can keep
its data in an extension of the solver type:

```fortran
type, extends(lsode_solver) :: decay_solver
    real(wp) :: k = 1.0_wp      ! the rate
end type decay_solver
...
subroutine decay(me, t, y, ydot)
    class(ode_solver), intent(inout) :: me
    real(wp), intent(in) :: t, y(:)
    real(wp), intent(out) :: ydot(:)
    select type (me)
    class is (decay_solver)
        ydot = -me%k*y
    end select
end subroutine decay
```

**The families' own settings:**

* `lsode_solver%initialize(n, f, jac, method, jacobian, ml, mu)`: `method`
  is `ODE_ADAMS` or `ODE_BDF`; `jacobian` is `ODE_USER_JACOBIAN`,
  `ODE_INTERNAL_JACOBIAN`, `ODE_DIAGONAL_JACOBIAN` or
  `ODE_FUNCTIONAL_ITERATION`; the Jacobian is banded if `ml` and `mu` are
  given (`pd(i-j+mu+1, j)` = df_i/dy_j).
* `lsoda_solver%initialize(n, f, jac, jacobian, ml, mu)` (a user-supplied or
  internal Jacobian, full or banded), `set_max_orders(nonstiff, stiff)`;
  `stats()` also gives the method used and where it last switched. `lsodar_solver` adds
  `set_roots(ng, g)` and `roots()`.
* `lsodes_solver%initialize(n, f, jac, method, jacobian, sparsity, ia, ja,
  nnz)`: the structure of the Jacobian given in compressed columns
  (`ia`, `ja`) or found from calls of `jac` or `f` (`ODE_SPARSITY_*`);
  `set_jacobian_threshold(seth)`; `sparsity(ian, jan)` gives the structure
  used. The work space is enlarged as needed.
* `lsodpk_solver%initialize(n, f, psetup, psol, method, krylov,
  preconditioning, lwp, liwp)`, with `set_krylov_options(maxl, kmp, delt)`;
  `lsodkr_solver` adds `set_roots` and `roots()`.
* `lsodi_solver%initialize(n, res, adda, jac, method, jacobian, ml, mu)`,
  `lsoibt_solver%initialize(mb, nb, res, adda, jac, method, jacobian)` and
  `lsodis_solver%initialize(n, res, adda, jac, method, jacobian, sparsity,
  ia, ja, ic, jc, nnz)`. The initial dy/dt is computed (A must be
  nonsingular at the start), or given with `set_initial_derivative(ydot0)`
  after `start`.

The comments in [src/odepack.f90](src/odepack.f90) document every argument.

## Building

The library is an [fpm](https://fpm.fortran-lang.org) package. With
[pixi](https://pixi.sh), which provides gfortran, fpm and the formatter:

```bash
pixi run fpm build --profile release
pixi run test               # the tests (fpm test --profile release)
pixi run test-threads       # the OpenMP test
pixi run compat             # the comparison with the original Fortran 77 code
pixi run format-check       # the formatting (fformat)
pixi run doc                # the API documentation (fdoc), in docs/fpm-ford
pixi run bench              # the benchmarks (also in build/bench/results.csv)
pixi run bench-scipy        # the lsoda benchmarks, compared with SciPy's LSODA
pixi run bench-libsoda      # the lsoda benchmarks, compared with libsoda-cxx (C++)
pixi run test-lapack        # the tests, with the dense LU done by LAPACK
pixi run fpm run --example robertson
```

The real kind is double precision (`real64`) by default; `-DREAL32` or
`-DREAL128` selects single or quadruple precision (`fpm build --flag
-DREAL128`; see `src/odepack_kinds.F90`). `pixi run test-real128` runs the
tests in quadruple precision, and `pixi run build-real32` builds in single
precision (the tests' tolerances are set for double precision).

The linear algebra is the bundled BLAS/LINPACK subset by default, so there
are no dependencies. With `-DUSE_LAPACK`, the dense LU factorizations of
order N >= 256 (the Newton matrices of problems with a full Jacobian) are
done by an external LAPACK instead (`dgetrf`/`dgetrs`, or `sgetrf`/`sgetrs`
with `-DREAL32`). Smaller matrices, and banded ones, stay with LINPACK,
which is as fast or faster for them. Set the threshold with
`-DLAPACK_MIN_N=…` and link LAPACK and BLAS:

```bash
fpm build --profile release --flag -DUSE_LAPACK --link-flag "-llapack -lblas"
# macOS: Apple's Accelerate, faster than OpenBLAS above n ~ 128
fpm build --profile release --flag "-DUSE_LAPACK -DLAPACK_MIN_N=128" --link-flag "-framework Accelerate"
```

On the dense benchmark problem (`bench/`, Apple M1), an integration is 2.8x
(n = 500) and 5.6x (n = 1000) faster with OpenBLAS, and 4x and 7.6x faster
with Accelerate; the results and the work done are unchanged.
`pixi run test-lapack` runs the tests with every dense LU done by LAPACK,
and `pixi run bench-lapack` runs the benchmarks with `-DUSE_LAPACK`.

Or with fpm alone: `fpm build`, `fpm test`, `fpm run --example '*'`. To use
it in another fpm project:

```toml
[dependencies]
odepack = { git = "https://github.com/jacobwilliams/odepack.git" }
```

## Examples and tests

* [example/](example): the nine demonstration programs of ODEPACK (one per
  solver), using the solver types, and `robertson.f90`.
* [test/](test): the examples of the original documentation, and tests that
  check each solver type against the original calling sequence (bit for
  bit), the Krylov solvers against exact solutions, several solvers at once
  and in threads, and the bugs fixed. See [test/README.md](test/README.md).
* [compat/](compat): the compatibility harness. It builds the original
  ODEPACK sources from netlib (unmodified, plus a patch with the bug fixes)
  and this library, runs the nine demos and 672 scenarios for the driver
  logic and error paths with both, and compares the output byte for byte.
  See [compat/README.md](compat/README.md).
* [bench/](bench): the benchmarks. Stiff and nonstiff problems of several
  kinds and sizes (Robertson, HIRES, Van der Pol, a stiff system with a full
  Jacobian, the 1-D Brusselator with a banded Jacobian, and a 2-D
  reaction-diffusion problem with the
  sparse, banded and Krylov solvers), each timed over repeated integrations,
  with the work done and a checksum of the result. `pixi run bench` writes
  the results to `build/bench/results.csv`; `python bench/compare.py
  BASE.csv NEW.csv` compares two such files (the speedup of each case, and
  any change in the work done or the result). `pixi run bench-quick` runs
  the smallest size of each problem only.

  The `lsoda_*` cases run the same problems with `lsoda_solver`, and
  [bench/scipy_lsoda.py](bench/scipy_lsoda.py) runs them with SciPy's
  LSODA (`scipy.integrate.odeint`, or `solve_ivp` with `--interface
  solve_ivp`), with vectorized NumPy right-hand sides and Jacobians;
  `pixi run bench-scipy` runs both and compares them. The two take the
  same steps (the same counts of steps and evaluations, and the same
  result); on an Apple M1 (SciPy 1.18.1, `odeint`) the median times are:

  | case | n | SciPy (s) | this library (s) | speedup |
  |---|---:|---:|---:|---:|
  | robertson | 3 | 3.2e-4 | 4.0e-5 | 8.1 |
  | hires | 8 | 1.6e-3 | 6.8e-5 | 23.8 |
  | vdp1000 | 2 | 1.1e-3 | 1.1e-4 | 9.8 |
  | dense | 50 | 1.8e-3 | 5.6e-4 | 3.3 |
  | dense | 100 | 3.6e-3 | 2.1e-3 | 1.7 |
  | dense | 250 | 2.5e-2 | 2.5e-2 | 1.0 |
  | bruss1d_band | 1000 | 9.4e-3 | 4.1e-3 | 2.3 |
  | diff2d_band | 400 | 4.3e-3 | 8.7e-4 | 5.0 |
  | diff2d_band | 2500 | 3.9e-2 | 2.2e-2 | 1.8 |

  The difference is mostly the cost of calling the Python f and Jacobian
  (on the small problems, nearly all of SciPy's time); as n grows, the
  linear algebra takes over and the two converge. With `-DUSE_LAPACK
  -DLAPACK_MIN_N=128` and Accelerate, dense(250) takes 1.45e-2 s (1.7x
  faster than SciPy, whose LAPACK here is OpenBLAS); n = 50 and 100 are
  faster with the bundled LINPACK.

  ![LSODA: this library vs SciPy](media/lsoda_vs_scipy.png)

  (`pixi run bench-plot` makes this plot from the results of `pixi run
  bench-scipy`, in `build/bench/lsoda_vs_scipy.png`.)

  [bench/libsoda/libsoda_bench.cpp](bench/libsoda/libsoda_bench.cpp) runs
  them with [libsoda-cxx](https://github.com/dilawar/libsoda-cxx), a C++
  translation of LSODA; `pixi run bench-libsoda` fetches it (at a fixed
  commit, into `build/libsoda-cxx`), builds it with `$CXX` (default `c++`)
  `-O3`, and compares the two. libsoda-cxx has only the internal full
  Jacobian, so the cases are those that use it: hires, vdp1000, and
  `lsoda_robertson_fd` and `lsoda_dense_fd` (robertson and dense without
  the user Jacobian). The two take the same steps; on an Apple M1 (Apple
  clang 21, gfortran 16) the median times are:

  | case | n | libsoda-cxx (s) | this library (s) | speedup |
  |---|---:|---:|---:|---:|
  | robertson_fd | 3 | 3.7e-5 | 3.8e-5 | 0.98 |
  | hires | 8 | 7.3e-5 | 6.5e-5 | 1.13 |
  | vdp1000 | 2 | 1.2e-4 | 1.1e-4 | 1.04 |
  | dense_fd | 50 | 1.1e-3 | 9.7e-4 | 1.14 |
  | dense_fd | 100 | 6.0e-3 | 4.4e-3 | 1.34 |
  | dense_fd | 250 | 8.9e-2 | 6.7e-2 | 1.33 |

  On the small problems the two are the same, within the noise of the
  measurement; on the larger ones, the linear algebra here (column-major
  LINPACK) is faster than that of libsoda-cxx (a `vector` of `vector`s).

## The original calling sequences

The nine drivers with their original calling sequences (`DLSODE(F, NEQ, Y,
T, TOUT, ...)`, with `RWORK`, `IWORK` and `ISTATE`) are kept in the module
`odepack_legacy`, for the compatibility harness and for existing code. They give
the same results as the original. Unlike the original, they keep their
state in a solver object instead of COMMON blocks, and they never stop the
program. The plain routines (`dlsode`, ...) share one built-in solver, as
the original shared its COMMON blocks; the same routines as type-bound
procedures of your own `odepack_solver` objects (`call s%dlsode(...)`) are
independent, and thread-safe. Their documentation is that of ODEPACK, in the
sources ([src/odepack_dlsode.f90](src/odepack_dlsode.f90), ...).

## Documentation

* The API documentation is generated with
  [fdoc](https://github.com/jacobwilliams/fdoc), from the FORD project file
  `ford.md`: `pixi run doc` (which builds fdoc from source the first time,
  into `build/fdoc`). CI publishes it to the `gh-pages` branch:
  <https://jacobwilliams.github.io/odepack/>.
* [docs/MODERNIZATION.md](docs/MODERNIZATION.md): how the code was modernized, phase by
  phase, the design of the new interface, and the bugs found and fixed.

## History and credits

ODEPACK was written by Alan C. Hindmarsh at Lawrence Livermore National
Laboratory, several of the solvers jointly with others: LSODES with A. H.
Sherman, LSODA and LSODAR with L. R. Petzold, LSODPK and LSODKR with P. N.
Brown, LSODI with J. F. Painter, LSOIBT with C. S. Kenney, and LSODIS with
S. Balsdon. The double precision version from
[netlib](https://netlib.org/odepack/) is the starting point here. A first
conversion to free-form Fortran was done with the plusFORT/spag tools, which
the plusFORT team kindly made available for the evaluation. The
modernization since then (modules, the solver state in a derived type, the
new interface, the compatibility harness) is described in
[docs/MODERNIZATION.md](docs/MODERNIZATION.md).

Reference: A. C. Hindmarsh, "ODEPACK, A Systematized Collection of ODE
Solvers," in Scientific Computing, R. S. Stepleman et al. (eds.),
North-Holland, Amsterdam, 1983 (vol. 1 of IMACS Transactions on Scientific
Computation), pp. 55-64.

## License

ODEPACK has been declared to be in the public domain; see
[LICENSE](LICENSE).

## Other Adams-type solvers

* [FVODE](https://github.com/jacobwilliams/fvode)
* [DDEABM](https://github.com/jacobwilliams/ddeabm)

## Appendix: the original description of ODEPACK

The description below is that of the original Fortran 77 package (with a
few notes from the first conversion). Its usage documentation applies to
the original calling sequences (`odepack_legacy`); its installation notes (part
III: the matrix routines, the message package, the non-standard code) no
longer apply to this version.

### Brief Description of ODEPACK - A Systematized Collection of ODE Solvers (Double Precision Version)

```text
Alan C. Hindmarsh
Center for Applied Scientific Computing, L-561
Lawrence Livermore National Laboratory
Livermore, CA 94551, U.S.A.

20 June 2001
```

Work performed under the auspices of the U.S. Department of Energy
by the Lawrence Livermore National Laboratory under contract
No. W-7405-Eng-48, and supported (formerly) by the DOE Office of
Energy Research, Applied Mathematical Sciences Research Program.

---------------------------------------------------------------------------

   ODEPACK is a collection of Fortran solvers for the initial value
problem for ordinary differential equation systems.  It consists of nine
solvers, namely a basic solver called LSODE and eight variants of it --
LSODES, LSODA, LSODAR, LSODPK, LSODKR, LSODI, LSOIBT, and LSODIS.
The collection is suitable for both stiff and nonstiff systems.  It
includes solvers for systems given in explicit form, dy/dt = f(t,y),
and also solvers for systems given in linearly implicit form,
A(t,y) dy/dt = g(t,y).  Two of the solvers use general sparse matrix
solvers for the linear systems that arise.  Two others use iterative
(preconditioned Krylov) methods instead of direct methods for these
linear systems.  The most recent addition is LSODIS, which solves
implicit problems with general sparse treatment of all matrices involved.

   The ODEPACK solvers are written in standard Fortran 77, with a few
exceptions, and with minimal machine dependencies.  There are separate
double and single precision versions of ODEPACK.  The actual solver
names are those given above with a prefix of D- or S- for the double
or single precision version, respectively, i.e. DLSODE/SLSODE, etc.
Each solver consists of a main driver subroutine having the same name
as the solver and some number of subordinate routines.  For each
solver, there is also a demonstration program, which solves one or two
simple problems in a somewhat self-checking manner.

   Recently, the ODEPACK solvers were upgraded to improve their
portability in numerous ways.  Among the improvements are (a) renaming
of routines and Common blocks to distinguish double and single
precision versions, (b) use of generic intrinsic function names, (c)
elimination of the Block Data subprogram, (d) use of a portable
routine to set the unit roundoff, and (e) passing of quoted strings to
the error message handler.  In addition, the prologue and internal
comments were reformatted, and use mixed upper/lower case.  Numerous
minor corrections and improvements were also made.

   The above upgrade operations were applied to LSODE earlier than they
were to the rest of ODEPACK, and the two upgrades were done somewhat
independently.  As a result, some differences will be apparent in the
source files of LSODE and the other solvers -- primarily in the
formatting of the comment line prologue of the main driver routine.
In Subroutines DLSODE/SLSODE and their subordinate routines, the
prologue was written in "SLATEC format", while for the other solvers a
more relaxed style was used.  The differences are entirely cosmetic,
however, and do not affect performance.

   Documentation on the usage of each solver is provided in the
initial block of comment lines in the source file, which (in most
cases) includes a simple example.  A demonstration program (in
separate double/single precision versions) is also available.

   What follows is a summary of the capabilities of ODEPACK, comments
about usage documentation, and notes about installing the collection.
For additional documentation on ODEPACK, see also the papers [1], [2]
(for LSODE), and [3] (for LSODPK and LSODKR), and in the references
cited there.  (However, the document [2] does not reflect the upgrade
operations described above.)

### References:

1.  A. C. Hindmarsh, "[ODEPACK, A Systematized Collection of ODE Solvers](https://computation.llnl.gov/casc/nsde/pubs/u88007.pdf),"
     in Scientific Computing, R. S. Stepleman et al. (eds.), North-Holland,
     Amsterdam, 1983 (vol. 1 of IMACS Transactions on Scientific Computation),
     pp. 55-64.

2.  K. Radhakrishnan and A. C. Hindmarsh, "[Description and Use of LSODE,
     the Livermore Solver for Ordinary Differential Equations](https://computation.llnl.gov/casc/nsde/pubs/u113855.pdf)," LLNL
     report UCRL-ID-113855, December 1993.

3.  P. N. Brown and A. C. Hindmarsh, "[Reduced Storage Matrix Methods
     in Stiff ODE Systems](https://computation.llnl.gov/casc/nsde/pubs/u95088.pdf)," J. Appl. Math. & Comp., 31 (1989), pp.40-91.

---------------------------------------------------------------------------

### I. Summary of the ODEPACK Solvers

#### A. Solvers for explicitly given systems.

For each of the following solvers, it is assumed that the ODEs are
given explicitly, so that the system can be written in the form
dy/dt = f(t,y), where y is the vector of dependent variables, and t is
the independent variable.

1. LSODE (Livermore Solver for Ordinary Differential Equations) is the
   basic solver of the collection.  It solves stiff and nonstiff systems
   of the form dy/dt = f.  In the stiff case, it treats the Jacobian
   matrix df/dy as either a dense (full) or a banded matrix, and as either
   user-supplied or internally approximated by difference quotients.
   It uses Adams methods (predictor-corrector) in the nonstiff case,
   and Backward Differentiation Formula (BDF) methods (the Gear methods)
   in the stiff case.  The linear systems that arise are solved by direct
   methods (LU factor/solve).  LSODE supersedes the older GEAR and GEARB
   packages, and reflects a complete redesign of the user interface
   and internal organization, with some algorithmic improvements.

2. LSODES, written jointly with A. H. Sherman, solves systems dy/dt = f
   and in the stiff case treats the Jacobian matrix in general sparse
   form.  It determines the sparsity structure on its own, or optionally
   accepts this information from the user.  It then uses parts of the
   Yale Sparse Matrix Package (YSMP) to solve the linear systems that
   arise, by a sparse (direct) LU factorization/backsolve method.
   LSODES supersedes, and improves upon, the older GEARS package.

3. LSODA, written jointly with L. R. Petzold, solves systems dy/dt = f
   with a dense or banded Jacobian when the problem is stiff, but it
   automatically selects between nonstiff (Adams) and stiff (BDF)
   methods.  It uses the nonstiff method initially, and dynamically
   monitors data in order to decide which method to use.

4. LSODAR, also written jointly with L. R. Petzold, is a variant of
   LSODA with a rootfinding capability added.  Thus it solves problems
   dy/dt = f with dense or banded Jacobian and automatic method
   selection, and at the same time, it finds the roots of any of a
   set of given functions of the form g(t,y).  This is often useful
   for finding stop conditions, or for finding points at which a switch
   is to be made in the function f.

5. LSODPK, written jointly with Peter N. Brown, is a variant of LSODE
   in which the direct solvers for the linear systems have been replaced
   by a selection of four preconditioned Krylov (iterative) solvers.
   The user must supply a pair of routine to evaluate, preprocess, and
   solve the (left and/or right) preconditioner matrices.  LSODPK also
   includes an option for a user-supplied linear system solver to be used
   without Krylov iteration.

6. LSODKR is a variant of LSODPK with the addition of the same
   rootfinding capability as in LSODAR, and also of automatic switching
   between functional and Newton iteration.  The nonlinear iteration
   method-switching differs from the method-switching in LSODA and LSODAR,
   but provides similar savings by using the cheaper method in the non-stiff
   regions of the problem.  LSODKR also improves on the Krylov methods in
   LSODPK by offering the option to save and reuse the approximate Jacobian
   data underlying the preconditioner.


#### B. Solvers for linearly implicit systems.

The following solvers treat systems in the linearly implicit form
A(t,y) dy/dt = g(t,y), A = a square matrix, i.e. with the derivative
dy/dt implicit, but linearly so.  These solvers allow A to be
singular, in which case the system is a differential-algebraic
equation (DAE) system.  In that case, the user must be very careful
to supply a well-posed problem with consistent initial conditions.

7. LSODI, written jointly with J. F. Painter, solves linearly implicit
   systems in which the matrices involved (A, dg/dy, and d(A dy/dt)/dy)
   are all assumed to be either dense or banded.  LSODI supersedes the
   older GEARIB solver and improves upon it in numerous ways.

8. LSOIBT, written jointly with C. S. Kenney, solves linearly implicit
   systems in which the matrices involved are all assumed to be
   block-tridiagonal.  Linear systems are solved by the LU method.

9. LSODIS, written jointly with S. Balsdon, solves linearly implicit
   systems in which the matrices involved are all assumed to be sparse.
   Like LSODES, LSODIS either determines the sparsity structure or
   accepts it from the user, and uses parts of the Yale Sparse Matrix
   Package to solve the linear systems that arise, by a direct method.

---------------------------------------------------------------------------

### II. Usage Documentation

   Each of the solvers in the ODEPACK collection is headed by a
user-callable driver subroutine, with the same name as the solver
(DLSODE, etc.).  The call sequence of the driver routine includes the
names of one or more user-supplied subroutines that define the ODE
system, and various other problem and solution parameters.  Complete
user documentation is given in the initial block of comment lines
(the prologue) in the driver routine.  In each case, this prologue is
organized as follows:

 * Summary of Usage (short, for standard modes of use)
 * Example Problem, with code and output (except for LSODPK and LSODKR)
 * Full Description of User Interface, further divided as follows:
      1. Call sequence description (including optional inputs/outputs)
      2. Optionally callable routines
      3. Descriptions of internal Common blocks
      4. Optionally user-replaceable routines
 * Revision History, showing date written and dates of revisions
 * Other Routines, a list of all subordinate routines for the solver

First-time users should read only the Summary of Usage and look at the
the Example Problem (or demonstration program), then later refer to the
Full Description if and when more details or nonstandard options are needed.

---------------------------------------------------------------------------

### III. Installation Notes

##### Use of supplied matrix procedures

THe src/M_matrix/ directory  includes modified versions of routines from the
LINPACK and BLAS collections that are needed by the solvers (and by two
of the demonstration programs), for the solution of dense and banded
linear systems and associated basic linear algebra operations.
These routine are:

       _From LINPACK_ :  DGEFA, DGESL, DGBFA, DGBSL
       _From the BLAS_: DAXPY, DCOPY, DDOT, DSCAL, DNRM2, IDAMAX

If your computer system already has these routines, and especially if it
has machine-optimized versions, the copies provided in the M_module
module should probably not be called by your program if high performance
is required.

##### The message package

The second auxiliary source file directory M_da1/ includes a set of five
routines -- XERRWD, XSETUN, XSETF, IXSAV, IUMACH -- which handle error
messages from the solvers.

These routines are slated for elimination and replacement with a
more intuitive interface.

This set is in fact a reduced version (sufficient for the needs of
ODEPACK) of a much larger error handling package from the SLATEC Library.
If your computer system already has the full SLATEC error handler, the
version provided here can be ignored.  If the reduced version is used,
its machine-dependent features should be checked first; see comments in
Subroutine XERRWD.

##### Non-standard code

4. ODEPACK contains a few instances where the Fortran Standard is violated:

   (a) In various places in the LSODES and LSODIS solvers, a call to a
   subroutine has a subscripted real array as an argument where the
   subroutine called expects an integer array.  Calls of this form
   occur in Subroutine DLSODES (to DSTODE), in DIPREP (to DPREP),
   in Subroutine DLSODIS (to DSTODI), and in DIPREPI (to DPREPI).
   Another such call occurs in the DLSODES demonstration program,
   from the main program to Subroutine SSOUT.

   This is done in order
   to use work space in an efficient manner, as the same space is
   sometimes used for real work space and sometimes for integer work
   space.  If your compiler does not accept this feature, one possible
   way to get the desired result is to compile the called routines
   and calling routines in separate jobs, and then combine the binary
   modules in an appropriate manner.

   If this procedure is still not
   acceptable under your system, it will be necessary to radically
   alter the structure of the array RWORK within the LSODES or LSODIS
   solver package.  (See also Note 5 below.)

   (b) Each ODEPACK solver treats the arguments NEQ, Y, RTOL, and ATOL
   as arrays, even though the length may be only 1.  Moreover,
   except for Y, the usage instructions say that these arguments
   may be either arrays or scalars.  If your system does not allow
   such a mismatch, then the documentation of these arguments
   should be changed accordingly.

5. For maximum storage economy, the LSODES and LSODIS solvers make use
of the real to integer wordlength ratio.  This is assumed to be an
integer L such that if a real array R and an integer array M occupy
the same space in memory, R(1) having the same bit address as M(1),
then R(I) has the same address as M((I-1)*L+1).  This ratio L is
usually 2 for double precision, and this is the value used in the
double precision version supplied.  If this value is incorrect, it
needs to be changed in two places:

  (a) The integer LENRAT is DATA-loaded in Subroutines DLSODES and
      DLSODIS to this ratio, shortly below the prologue.

  (b) The integer LRATIO is DATA-loaded in Subroutine CDRV to this
      ratio, shortly below the prologue of that routine.

(See comments in both places.)  If the ratio is not an integer, use
the greatest integer not exceeding the ratio.

6. For installation of ODEPACK on a Cray computer, the source files
supplied include compiler directives for the CFT compiler.  These have
the form CDIR$ IVDEP and occur prior to certain loops that involve
subscript shifts (and would otherwise not be vectorized).  These
directives are (or should be) treated as comments by any other compiler.

7. On first obtaining ODEPACK, the demonstration programs should be
compiled and executed prior to any other use of the solvers.  In most
cases, these exercise all of the major method options in each solver,
and are self-checking.  (In the case of LSODPK and LSODKR, the
demonstration programs are not self-checking, and for LSODKR only one
major method option is used.)  In any case, the output can be compared
with the sample output supplied, which was generated from the double
precision version of ODEPACK on a 32-bit computer.  When comparing your
output with that supplied, differences of 10-20% in the final values of
the various statistical counters can be attributed to differences in
the roundoff properties of different computer systems.

8. If some subset of the whole ODEPACK collection is desired, without
unneeded routines, the appropriate routines must be extracted
accordingly.  The following lists give the routines needed for the
double precision version of each solver.

    The DLSODE solver consists of the routines
  DLSODE, DINTDY, DSTODE, DCFODE, DPREPJ, DSOLSY, DEWSET, DVNORM, DSRCOM,
  DGEFA, DGESL, DGBFA, DGBSL, DAXPY, DSCAL, DDOT, IDAMAX,
  XERRWD, XSETUN, XSETF, IXSAV, IUMACH

    The DLSODES solver consists of the routines
  DLSODES, DIPREP, DPREP, JGROUP, ADJLR, CNTNZU, DINTDY, DSTODE, DCFODE,
  DPRJS, DSOLSS, DEWSET, DVNORM, DSRCMS,
  ODRV, MD, MDI, MDM, MDP, MDU, SRO,
  CDRV, NROC, NSFC, NNFC, NNSC, NNTC,
  XERRWD, XSETUN, XSETF, IXSAV, IUMACH

    The DLSODA solver consists of the routines
  DLSODA, DINTDY, DSTODA, DCFODE, DPRJA, DSOLSY, DEWSET,
  DMNORM, DFNORM, DBNORM, DSRCMA,
  DGEFA, DGESL, DGBFA, DGBSL, DAXPY, DSCAL, DDOT, IDAMAX,
  XERRWD, XSETUN, XSETF, IXSAV, IUMACH

     The DLSODAR solver consists of the routines
  DLSODAR, DRCHEK, DROOTS, DINTDY, DSTODA, DCFODE, DPRJA, DSOLSY, DEWSET,
  DMNORM, DFNORM, DBNORM, DSRCAR,
  DGEFA, DGESL, DGBFA, DGBSL, DAXPY, DSCAL, DDOT, DCOPY, IDAMAX,
  XERRWD, XSETUN, XSETF, IXSAV, IUMACH

     The DLSODPK solver consists of the routines
  DLSODPK, DINTDY, DEWSET, DVNORM, DSTODPK, DCFODE, DPKSET, DSOLPK,
  DSPIOM, DATV, DORTHOG, DHEFA, DHESL, DSPIGMR, DHEQR, DHELS,
  DPCG, DPCGS, DATP, DUSOL, DSRCPK,
  DAXPY, DSCAL, DCOPY, DDOT, DNRM2, IDAMAX,
  XERRWD, XSETUN, XSETF, IXSAV, IUMACH

     The DLSODKR solver consists of the routines
  DLSODKR, DRCHEK, DROOTS, DLHIN, DINTDY, DEWSET, DVNORM, DSTOKA,
  DCFODE, DSETPK, DSOLPK, DSPIOM, DATV, DORTHOG, DHEFA, DHESL, DSPIGMR,
  DHEQR, DHELS, DPCG, DPCGS, DATP, DUSOL, DSRCKR,
  DAXPY, DSCAL, DCOPY, DDOT, DNRM2, IDAMAX,
  XERRWD, XSETUN, XSETF, IXSAV, IUMACH

     The DLSODI solver consists of the routines
  DLSODI, DAINVG, DINTDY, DSTODI, DCFODE, DPREPJI, DSOLSY, DEWSET,
  DVNORM, DSRCOM,
  DGEFA, DGESL, DGBFA, DGBSL, DAXPY, DSCAL, DDOT, IDAMAX,
  XERRWD, XSETUN, XSETF, IXSAV, IUMACH

     The DLSOIBT solver consists of the routines
  DLSOIBT, DAIGBT, DINTDY, DSTODI, DCFODE, DPJIBT, DSLSBT, DEWSET,
  DVNORM, DSRCOM, DDECBT, DSOLBT,
  DGEFA, DGESL, DAXPY, DSCAL, DDOT, IDAMAX,
  XERRWD, XSETUN, XSETF, IXSAV, IUMACH

     The DLSODIS solver consists of the routines
  DLSODIS, DAINVGS, DIPREPI, DPREPI, JGROUP, ADJLR, CNTNZU, DINTDY,
  DSTODI, DCFODE, DPRJIS, DSOLSS, DEWSET, DVNORM, DSRCMS,
  ODRV, MD, MDI, MDM, MDP, MDU, SRO,
  CDRV, NROC, NSFC, NNFC, NNSC, NNTC,
  XERRWD, XSETUN, XSETF, IXSAV, IUMACH
