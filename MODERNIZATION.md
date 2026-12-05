# Modernization log

This file records how ODEPACK is being converted from the netlib Fortran 77
code to a modern, object-oriented, thread-safe Fortran fpm package, along the
lines of [divalib](https://github.com/jacobwilliams/divalib). It covers the
plan, the conversion steps done so far, and the bugs found in the original
code.

- **Reference version:** the original netlib ODEPACK, kept unmodified in
  [compat/odepack](compat/odepack).
- **Equivalence checks:** after every step, these must pass:
  - `pixi run fpm test`, the tests in `test/`;
  - `pixi run compat`, which compares against the F77 code byte for byte
    (see [compat/README.md](compat/README.md)).

## Decisions

- **No backward compatibility** with the original calling sequences
  (`ISTATE`, `IWORK`, `RWORK`, `MF`, ...) in the public API. The old-style
  core stays internal, for the compatibility harness and expert use.
- **One solver type per family:** a common base class (tolerances, step
  control, output, statistics) extended by `lsode_solver`, `lsoda_solver`,
  `lsodar_solver`, `lsodes_solver`, `lsodi_solver`, `lsodis_solver`,
  `lsoibt_solver`, `lsodkr_solver` and `lsodpk_solver`, each with its own
  callbacks.
- **The bundled BLAS/LINPACK routines stay internal** (modernized in place),
  so results stay bit-for-bit identical to the F77 code and there is no
  external dependency.

## Starting point

An earlier conversion (with plusFORT/SPAG and by hand) produced the code in
`src/`:

- All routines are in one module, `M_odepack`, but as 93 `include` files
  (`src/M_main` for the 9 drivers, `src/M_da1` for the support routines,
  `src/M_matrix` for BLAS/LINPACK and the error handler).
- The COMMON blocks became derived types (`dls1`, `dlss`, `dlsa`, `dlsr`,
  `dlpk`, `dls`), but these are still module-level `save` variables: global
  state, so it isn't thread safe and two integrations can't run at the same
  time.
- Remaining legacy code: about 750 GO TOs, EQUIVALENCE in 10 files (the
  sparse solver and minimum degree routines), implicit typing, and implicit
  interfaces for the user routines. The library only builds with
  `implicit-typing = true` and `implicit-external = true` in `fpm.toml`.
- Real and integer data share storage in places (for example `IWK`, the
  integer work space of LSODES and LSODIS, inside `RWORK`).
- `DUMACH` was replaced by `epsilon(0.0d0)` (the same value).
- The nine demo programs were converted to free form in `example/`, and seven
  of the examples from the driver prologues are in `test/`.

## Modernization steps

| # | Step | Status |
|---|---|---|
| 1 | Builds with fpm and gfortran 16 (pixi), debug and release profiles, with `implicit-typing` and `implicit-external` allowed for now. | done |
| 2 | Compatibility harness: netlib sources in `compat/odepack`, the nine demos at full precision, `pixi run compat` in CI. | done |
| 3 | Scenario harness `compat/difftest.F90` for the driver logic and error paths; tests for LSODKR and LSODPK in `test/`. | |
| 4 | Real modules instead of `include` files (Phase 1). | |
| 5 | All state in a derived type; routines type-bound and `recursive` (Phase 2). | |
| 6 | Modern code: `real(wp)`, no EQUIVALENCE, `implicit none` and intents, structured control flow (Phase 3). | |
| 7 | Object-oriented API (Phase 4). | |
| 8 | Thread-safe error reporting (Phase 5). | |

## Plan

Each phase keeps `pixi run fpm test` and `pixi run compat` passing.

### Phase 0 -- groundwork

- **Done:** the netlib sources are in `compat/odepack`, and the nine demo
  programs are compared against them at full precision.
- **Coverage today** (`COVERAGE=1 pixi run compat`): the numerical core is
  well covered (DSTODE 77%, DSTODA 87%, DPREPJ 98%, DPRJS 93%, ...), but the
  drivers are only about 35% covered, and the save/restore routines
  (`DSRCOM`, `DSRCMA`, `DSRCAR`, `DSRCMS`, `DSRCKR`, `DSRCPK`), the error
  handler (`XERRWD`, `XSETF`, `XSETUN`) and DINTDY's error returns not at
  all. For example, a change to DSTODE's handling of new parameters on an
  `ISTATE = 3` call goes unnoticed.
- **To do:** a scenario harness, `compat/difftest.F90`, like divalib's: one
  program, built against both libraries, with each scenario selected by a
  command-line number. Scenarios to cover, for each driver:
  - `ITASK = 1..5`, with `TCRIT` (`RWORK(1)`);
  - continuation with `ISTATE = 2`, and with `ISTATE = 3` after changing
    `RTOL`/`ATOL`, `ITOL`, `MF`, the band widths or the optional inputs;
  - the optional inputs (`H0`, `HMAX`, `HMIN`, `MAXORD`, `MXSTEP`,
    `MXHNIL`, and the driver-specific ones such as LSODA's `MXORDN`/`MXORDS`
    and the LSODKR/LSODPK Krylov settings);
  - `DINTDY` at points inside the last step, and its error returns;
  - `DSRCOM` (and the other `DSRC*`) saving and restoring the state between
    two problems;
  - error returns: bad input (`ISTATE = -3`), too much work (`-1`), too much
    accuracy requested (`-2`), repeated error test or convergence failures
    (`-4`, `-5`), and an error weight becoming zero (`-6`);
  - root finding in LSODAR and LSODKR: several roots, a root at the initial
    point, and roots found again after a restart.
- **Also:** tests for LSODKR and LSODPK in `test/`, the two drivers that only
  have demos.

### Phase 1 -- modules instead of include files

Split `M_odepack` into real modules, each with `private` by default and an
explicit public list:

| Module | Contents |
|---|---|
| `odepack_kinds` | `wp` and constants |
| `odepack_linalg` | the BLAS/LINPACK subset: `dgefa`, `dgesl`, `dgbfa`, `dgbsl`, `daxpy`, `ddot`, `dscal`, `dcopy`, `dnrm2`, `idamax` |
| `odepack_sparse` | the Yale sparse matrix package: `odrv`, `cdrv`, `md*`, `nnfc`, `nnsc`, `nntc`, `nroc`, `nsfc`, `sro`, `adjlr`, `cntnzu`, `jgroup` |
| `odepack_krylov` | `dspiom`, `dspigmr`, `dpcg`, `dpcgs`, `datv`, `datp`, `dorthog`, `dhefa`, `dhesl`, `dheqr`, `dhels`, `dusol` |
| `odepack_core` | the shared state types, `dstode`/`dstoda`/`dstodi`/`dstodpk`/`dstoka`, the Jacobian and solve routines, `dcfode`, `dintdy`, `dewset`, the norms, the error handler |
| `odepack_drivers` | the nine `DLSOD*` drivers and the `DSRC*` routines (the old-style API, internal) |

- Each `.inc` file becomes the body of a module (or is moved into one); no
  `include` statements are left.
- Abstract interfaces for every user routine (`f`, `jac`, `res`, `adda`,
  `g`, `psol`, `jacp`, ...), so `implicit-external = false` works again.

### Phase 2 -- state in a derived type

- Move the module-level state (`dls1`, `dlss`, `dlsa`, `dlsr`, `dlpk`, `dls`)
  and all `save`d locals into one solver class (with extensions where a
  family needs more state).
- All routines take the solver as their first argument; the public ones are
  type-bound. All routines are `recursive`.
- The user routines receive the solver (`class(...)`), so problem data can be
  carried by extending the type.
- The `DSRC*` save/restore routines become unnecessary (each solver holds its
  own state); they are kept only as long as the compatibility harness needs
  them.
- A test like divalib's `test_instances`: two solvers give bit-identical
  results when run alone, interleaved, or one nested inside the other's
  callback.

### Phase 3 -- modern code

- `double precision` / `real(kind=dp)` → `real(wp)`; `1.0d0`-style literals
  → `1.0_wp`.
- Remove the EQUIVALENCEs and the mixed real/integer storage in `RWORK`.
- `implicit none` and `intent` on every argument; then remove
  `implicit-typing` and `implicit-external` from `fpm.toml`, and drop
  `-std=legacy` from the builds.
- Replace all GO TOs, computed GO TOs and labelled DOs with structured code.
  Comparisons keep their branch direction when a NaN is involved.

### Phase 4 -- object-oriented API

- A base class holding what is common to all families (tolerances, step
  limits, `integrate`/`advance`, interpolation, statistics), with one
  extension per family. The solver allocates its own work space: no `LRW`,
  `LIW`, `RWORK` or `IWORK`.
- Named settings instead of `MF`, `IOPT` and the optional input slots (for
  example the method, the Jacobian kind and band widths as arguments of
  `initialize`).
- Status codes and messages instead of `ISTATE` codes.
- `example/` and `test/` rewritten to the new API. The compatibility harness
  keeps calling the internal old-style core.

### Phase 5 -- error reporting

- Replace `XERRWD`/`XSETF`/`XSETUN`/`IXSAV` (global message state) with
  messages stored in the solver and printed only if wanted. Nothing stops
  the program.
- The harness then compares the results only, not the message text.

## Bugs fixed

None yet. Each fix will be listed here, applied to the F77 code in a patch
in `compat/patches/`, and given a regression test in `test/`.

Possible issues to check:

- DLSODKR did not initialize `JROOT`, and neither did the `lsodkr` example
  (noted in `src/M_odepack.f90`).
