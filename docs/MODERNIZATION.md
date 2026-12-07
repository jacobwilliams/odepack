# Modernization log

This file records how ODEPACK is being converted from the netlib Fortran 77
code to a modern, object-oriented, thread-safe Fortran fpm package, along the
lines of [divalib](https://github.com/jacobwilliams/divalib). It covers the
plan, the conversion steps done so far, and the bugs found in the original
code.

- **Reference version:** the original netlib ODEPACK, kept unmodified in
  [compat/odepack](../compat/odepack).
- **Equivalence checks:** after every step, these must pass:
  - `pixi run fpm test`, the tests in `test/`;
  - `pixi run compat`, which compares against the F77 code byte for byte
    (see [compat/README.md](../compat/README.md)).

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

- All routines were in one module, `M_odepack`, but as 93 `include` files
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
| 3 | Scenario harness `compat/difftest.F90` (519 scenarios, now 681) for the driver logic and error paths; tests for LSODKR and LSODPK in `test/`. Found and fixed one bug from the earlier conversion. | done |
| 4 | Real modules instead of `include` files; explicit interfaces for every procedure argument that the library calls; no `-std=legacy`, no implicit typing (Phase 1). | done |
| 5 | All state in a derived type: `odepack_class`, with `odepack_solver` binding the drivers; all routines `recursive`; tested with interleaved, nested, copied and parallel (OpenMP) solvers (Phase 2). | done |
| 6 | Modern code: `real(wp)`, no EQUIVALENCE, `implicit none` and intents, structured control flow (Phase 3). Done: `real(wp)` and `_wp` literals; no EQUIVALENCE; no GO TO (nor any statement label) in the library; intents; no shared real/integer storage (step 4e). | done |
| 7 | Object-oriented API (Phase 4). | |
| 8 | Thread-safe error reporting (Phase 5). | done |

## Plan

Each phase keeps `pixi run fpm test` and `pixi run compat` passing.

### Phase 0 -- groundwork

Done.

- The netlib sources are in `compat/odepack`, and the nine demo programs
  are compared against them at full precision.
- The demos alone covered the numerical core well, but only about 35% of
  each driver. For example, a change to DSTODE's handling of new parameters
  on an `ISTATE = 3` call went unnoticed.
- So `compat/difftest.F90`, like divalib's, runs 519 scenarios (672 after
  Phase 3c, now 681): for each of
  the nine drivers, 6 base configurations plus 3 to 14 more method flags,
  and the same 49 cases:
  - `ITOL = 3, 4`; `ITASK = 2..5` with `TCRIT`; the optional inputs
    (including LSODA's `IXPR`/`MXORDN`/`MXORDS`, LSODES's `SETH` and the
    Krylov `MAXL`/`KMP`/`DELT`);
  - `ISTATE = 3` with new tolerances, method flag, maximum order, `HMAX`,
    `HMIN`;
  - `DINTDY` inside the last step and its error returns;
  - saving and restoring the state with the `DSRC*` routine of each driver,
    with another problem run in between;
  - every `ISTATE` return: too much work (`-1`), too much accuracy (`-2`,
    and `-3` at the start), repeated error test and convergence failures
    (`-4`, `-5`), an error weight becoming zero (`-6`), failing `RES`
    (`-7`), singular `A` (`-8`); 22 kinds of illegal input, and the stop
    after repeated illegal input;
  - failing user routines; roots at the initial point, a change of `NG`,
    roots with `ITASK = 2`; `XSETF`/`XSETUN`; and a scan of too-small `LRW`
    (which reaches the storage checks of the sparse factorizations).
- **Coverage** (`COVERAGE=1 pixi run compat`): 88.5% of the 9,435 lines;
  the drivers 82–93%, the step routines 94–96%. What is not covered:
  - `SRO` and `NNSC`, which ODEPACK never calls;
  - `ADJLR`, called only when reals and integers have the same size
    (`LRAT = 1`);
  - most of the other "insufficient storage" exits in DPREP/DPREPI, and
    `CNTNZU`;
  - the BLAS branches for strides other than 1, which ODEPACK doesn't use.
  Before restructuring a routine, check its coverage in
  `compat/build/new/coverage.txt` and add scenarios where needed.
- `test/dlsodpk_test.f90` and `test/dlsodkr_test.f90` check every method flag
  and preconditioner type against the exact solution of the linear heat
  equation (and, for LSODKR, the exact root time).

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

(Since then: each driver has its own module and file, `odepack_dlsode` to
`odepack_dlsodpk` (2000 to 2800 lines each, most of it documentation);
`odepack_drivers` keeps `odepack_solver`, whose bindings call them, and
re-exports the drivers.  Later, duplicate code was consolidated: the
step routines share their step-size and order control (`rescale`,
`new_order_and_step`, ..., in `odepack_core`, with a flag for the
differences), and DSTODE, DSTODPK and DSTOKA have one body
(`step_body`; DSTODA, with its max-norm and method switching, and
DSTODI keep their own); DPREPJ and DPRJA have one body
(`prepare_jacobian`), as do the two ways DPREP finds the sparsity
structure (from JAC or from F); each pair of similar drivers has one body (`dlsoda_common`
for DLSODA and DLSODAR, `dlsodes_common` for DLSODES and DLSODIS,
`dlsodi_common` for DLSODI and DLSOIBT, `dlsodpk_common` for DLSODPK and
DLSODKR), the second module keeping the documentation and a thin wrapper;
and `odepack_driver_common` has what all the drivers share (the stop tests
before and after a step, the RTOL/ATOL check, the first-call counters,
the initial step size and its scaling of YH, the error weights).  The
messages are unchanged: these routines return a code, and each driver
prints its own text.)

- Each `.inc` file becomes the body of a module (or is moved into one); no
  `include` statements are left.
- Abstract interfaces for every user routine (`f`, `jac`, `res`, `adda`,
  `g`, `psol`, `jacp`, ...), so `implicit-external = false` works again.

**Done:**

- The 93 include files are now in 8 modules (the routine bodies unchanged),
  layered as in the table above; there is no `odepack_kinds` yet (each
  module has its own private `dp`). `odepack_legacy` only re-exports the same
  public names as before, so the tests, examples and the compatibility
  harness are unchanged.
- Five routines (`DSTODE`, `DSTODI`, `DPREP`, `DPREPI`, `DAINVGS`) had
  been left outside the module because of a type mismatch: DLSODES and
  DLSODIS keep integer data inside `RWORK` (`LRAT = 2` integers per real)
  and passed the same `RWORK(LWM)` region both as the real array `WM` and
  as the integer array `IWM`. At those five call sites the integer view is
  now made with `c_f_pointer(c_loc(RWORK(LWM)), IWM, ...)`: the same
  memory, so the same results, but standard Fortran, and the routines are
  in the modules with explicit interfaces. (Removing the shared storage
  itself is part of Phase 3.) The LSODES example had the same aliasing in
  its printout of the sparse structure, fixed the same way.
- With that, the library, tests and examples build with
  `implicit-typing = false` and without `-std=legacy`, in the debug
  profile (with bounds checking) as well as the release profile.
- `odepack_interfaces` has abstract interfaces for the user routines of
  every driver (`ode_f`, `ode_jac`, `lsodes_jac`, `ode_res`, the three
  `ADDA`/`JAC` pairs of DLSODI, DLSOIBT and DLSODIS, `ode_g`, the two Krylov
  `JAC`s and `krylov_psol`) and for the internal `PJAC`/`SLVS` arguments of
  the step routines.
  - Every routine that calls a procedure argument declares it with
    `procedure(...)`; routines that only pass it on keep `external`.
  - The drivers (in `odepack_drivers` and `odepack_legacy`) also declare their
    user routines with these interfaces (`procedure(ode_f) :: f`, ...), and
    `odepack_legacy` exports them. A user routine with an explicit interface (a
    module or internal procedure) must now match it: `NEQ(*)`, `Y(*)` and
    so on, with no `INTENT`s, and `PA(MB,MB,NB)` for DLSOIBT, as the
    original documentation declares them. External routines (implicit
    interfaces, as in the F77 programs) are accepted as before.
    The interfaces found a test that passed DLSODKR's `JAC` (with `JOK`)
    to DLSODPK; DLSOIBT's `ADDA`/`JAC` interfaces now have the documented
    rank-3 `PA`, `PB`, `PC` (they had `PA(*)`).
    Their own calls of `F` and `RES` go through `call_f`/`call_res`.
  - The routines passed as `PJAC` (or `SLVS`) to one step routine now have
    the same characteristics: `FTEM` in DPREPJ and DPRJA, `RTEM` in DPREPJI,
    `WM` and `X` in DSLSBT are now `intent(inout)` (they are written).
  - DAINVG and DAINVGS (initial dy/dt for DLSODI, DLSODIS) took `NEQ` as a
    scalar and passed it to `RES` and `ADDA`, as in the F77 code (where
    only the address matters). They now take `NEQ(*)` and use `NEQ(1)`,
    so `RES` gets the user's `NEQ` array, as everywhere else.
- `compat/run.sh` builds the library with `-fimplicit-none
  -Werror=implicit-interface`. `fpm.toml` still has
  `implicit-external = true`, only for the examples and tests, whose F77
  style programs call their own helper routines as externals (30 calls in
  15 files); they are rewritten in Phase 4 (and since step 4d,
  `implicit-external = false`).

### Phase 2 -- state in a derived type

Done.

- **State type.** The former COMMON blocks (`dls1`, `dls`, `dlss`, `dlsa`,
  `dlsr`, `dlpk`) are components of `odepack_class` (in `odepack_state`).
  All their components are default-initialized to zero, matching the static
  (zero-filled) COMMON storage they replace; for example, DLSODE's
  "ISTATE > 1 but not initialized" check reads `dls1%init` before anything
  sets it.
- **Saved locals.** There were no saved variables other than constants:
  `MORD`, `MXSTP0`, `MXHNL0`, `LENRAT` (in the drivers) and `LRATIO` (in
  ODRV), set by DATA and never changed. They are now parameters.
- **Calls.** The 50 routines that use the state, directly or through the
  routines they call, take it as their first argument, `me`. This includes
  every routine passed as `PJAC` or `SLVS` (their interfaces have `me` too).
  Routines without state (BLAS/LINPACK, the sparse package, the norms) are
  unchanged.
- **`recursive`.** Every routine is `recursive`, so a callback may run
  another integration, and all locals are on the stack.
- **`odepack_solver`** (in `odepack_drivers`) extends `odepack_class` and
  binds the nine drivers and `dintdy`, with the original calling sequences:
  `call s%dlsode(f, neq, y, t, tout, ...)`. Any number of solvers can be
  used at the same time. Copying a solver (`s2 = s1`, with its `RWORK` and
  `IWORK`) replaces the `DSRC*` save/restore routines.
- **`odepack_legacy`** keeps the original routines (`DLSODE`, ..., `DINTDY`,
  `DSRCOM`, ...) working on one built-in solver, so existing programs, the
  examples and the compatibility harness are unchanged (and give the same
  results). It no longer exports the internal routines that now need the
  state (`DSTODE`, `DPREPJ`, `DSOLSY`, `DRCHEK`, ...), nor the former COMMON
  block variables.
- **Tests.** `test/test_instances.f90` checks that solvers give
  bit-identical results when run alone, interleaved (DLSODE, DLSODA and
  DLSODAR in turn), nested (a whole DLSODA integration inside DLSODE's
  `F`), and after copying a solver mid-run; and that the legacy DLSODE
  matches `solver%dlsode`. `test/test_threads.f90` runs 64 sets of these
  integrations in parallel OpenMP threads (`pixi run test-threads`, also
  in CI); all match the serial run.

**Remaining global state:** the message handler's unit and on/off flag
(`XSETUN`, `XSETF`), which are only read when a message is printed. They
are handled in Phase 5 (now per solver).

**Not done here** (moved to Phase 4): the user routines still have the
original arguments; they do not receive the solver. The new API will need
that, so that problem data can be carried by extending the solver type.

### Phase 3 -- modern code

- `double precision` / `real(kind=dp)` → `real(wp)`; `1.0d0`-style literals
  → `1.0_wp`.
- Remove the EQUIVALENCEs and the mixed real/integer storage in `RWORK`.
- `implicit none` and `intent` on every argument; then remove
  `implicit-typing` and `implicit-external` from `fpm.toml`, and drop
  `-std=legacy` from the builds.
- Replace all GO TOs, computed GO TOs and labelled DOs with structured code.
  Comparisons keep their branch direction when a NaN is involved.

**Done so far:**

- **Kinds.** One real kind, `wp` (`real64`), from the new module
  `odepack_kinds`, replaces the private `dp` of each module (and of some
  routines). `real(kind=dp)` and `double precision` are now `real(wp)`;
  the 1,872 `1.0D0`-style literals are `1.0_wp`-style, with the same values
  (`1.D4` is `1.0e4_wp`), so the results are bit-identical.
  - The preconditioner work array `WP` of the Krylov routines and their
    interfaces (DATV, DSPIOM, DSPIGMR, DPCG, DPCGS, DUSOL; the `JAC` and
    `PSOL` interfaces) is now called `wpre`, since `wp` is the kind.
  - There are no default-kind (single precision) real literals in the code.
  - Found: `SQRTN = SQRT(REAL(N))` in DLSODPK and DLSODKR (as in the F77
    code) takes the square root in single precision. Fixed separately, as
    bug 1 below.
- **EQUIVALENCE.** The three left, in the minimum degree ordering routines
  of the sparse package (MD: `VK`/`EK`; MDM, MDU: `VS`/`ES`), were two names
  for one integer: a vertex, and the element it becomes. Each now has one
  name (`vk`, `vs`), with a comment; same storage, same results.
- **Structured control flow** (one routine at a time; before each, its
  uncovered lines are checked and scenarios added where needed):
  - **DSTODE** (31 GO TOs): an `ATTEMPT` loop (one try of a step with the
    current H and order) around a `CORRECTOR` loop and its `ITERATION`
    loop, with internal procedures for the blocks that were reached from
    several places: `set_coefficients` (label 100), `new_h_from_caller`
    (200), `rescale` (300), `predict` (the Pascal triangle product, and its
    inverse, written out three times before), `new_order_and_step` (900 to
    1100), `new_order` and `finish` (1200, 1300). The `JSTART` cases are
    taken in the original order, and negated comparisons are written as
    `.not.(...)`, so they branch the same way with a NaN.
  - New scenarios for it, for all drivers (cases 52-56, 45 scenarios): an
    `ISTATE = 3` call that changes the method (BDF/Adams); one that changes
    H (`TCRIT` inside the next step) and lowers the maximum order at the
    same time; `MXNCF` convergence failures (functional iteration on a
    stiff problem from a huge `H0`); 10 consecutive error test failures,
    and the failure at `HMIN` (new problem 5, y' = -y + 1e100 sin(1e300 t),
    with an absolute tolerance: no step size passes the error test).
  - Not covered: the two exits for an unrecoverable error in PJAC or SLVS
    (`KFLAG = -3`); the dense and banded solvers never report one.
  - **DSTODI** (30 GO TOs): the same structure, with the outcome of a
    corrector attempt (`converged`, `fail_700`: a convergence failure, or
    `fail_800`: an error in RES, PJAC or SLVS) and an internal `residual`
    for the RES calls. Bug 2 below was found in it.
    New scenarios (case 57, 27 for the implicit drivers): RES returns
    IRES = 2, then IRES = 3, after 1 to 15 calls, so at each kind of call
    (the first of a step, inside PJAC, in the iteration). Not covered: a
    negative IERPJ or IERSL, which the solvers report only when the sparse
    factorization runs out of storage or fails, which cannot happen after
    the preprocessing has sized it.
  - **DSTODA** (34 GO TOs): the structure of DSTODE, plus the method
    switching (`switch_method`, every 20 steps: Adams to BDF or back), the
    stability limit of the Adams methods in `rescale` and
    `new_order_and_step`, and the convergence test with the roundoff check
    and the Lipschitz constant estimate (`PDEST`, `PDLAST`).
    New scenarios: for DLSODA(R), cases 55/56 start with a small H0 (its
    functional iteration cannot converge at H0 = 1 on problem 5), case 58
    switches methods with `MXORDN = 1` (BDF above the Adams order), and
    case 59 (all drivers) is the new problem 6, y' = -1000 (y - 1): stiff,
    then constant. Not covered, besides the fatal PJAC/SLVS exits: the
    switch to BDF taken when the error is at roundoff level with a
    stability-limited Adams step (three assignments).
  - **DSTODPK** (31 GO TOs) and **DSTOKA** (34): derived from the new
    DSTODE, with their differences: the preconditioner setup (DPKSET,
    DSETPK with its `JOK` flag) and Krylov solve (DSOLPK, with `SAVX`),
    `EPCON` in the convergence test, the `JACFLG` conditions, the counts
    `MNEWT` and `NCFN`, and H halved after a convergence failure. DSTOKA
    also switches between functional and Newton iteration (`NEWT`, with
    the stiffness estimates `STIFF` and `STIFR`, and the convergence rate
    `ROC`, stopping slow iterations).
    Case 54 now also runs with an `HMIN` that the repeated convergence
    failures reach. Not covered: the two error test exits (at HMIN, and the
    10th failure) of these two routines: on problem 5 their Newton-Krylov
    and functional iterations do not converge, so the error test is never
    reached; these exits are the same as in DSTODE and DSTODA, where they
    are covered.
  - **DPREP** (7 GO TOs) and **DPREPI** (31): the sparse preprocessing of
    DLSODES and DLSODIS. The structure determination is one internal
    function per method (`MOSS`): from IA/JA (and IC/JC), from JAC (and
    ADDA), or from difference quotients with F or RES; then the common part
    (column grouping, ordering, symbolic factorization) with named exits
    for the storage failures. Bug 3 below was found in DPREPI.
    New scenarios: case 60 (DLSODIS: RES failing during the structure
    determination, for each MOSS = 1..4, at several calls) and case 61
    (too little work space for each configuration of DLSODES and DLSODIS).
    Not covered: the storage failures inside DPREP and DPREPI (IPPER < 0);
    for these small problems the drivers' own minimum length is already
    enough.
  - **The drivers** DLSODE, DLSODPK, DLSODI, DLSOIBT, DLSODES, DLSODIS
    (54 to 86 GO TOs each) share a layout, and are converted the same way:
    - The exit blocks after the step loop (successful returns, error
      returns, the illegal-input messages and the final `ISTATE = -3`
      return) are internal procedures, named for what they do
      (`return_at_tn`, `return_ok`, `compute_imxer`, `error_return`,
      `mf_illegal`, `tcrit_behind_tcur`, `rwork_insufficient_for_odrv`,
      ..., `illegal_input`); a block that fell through to the next one
      calls it. A GO TO one of them is `call ...; return`.
    - The checks of the inputs (Block B, C) are skipped for `ISTATE = 2`
      by an `if`, instead of `GO TO 50`.
    - The stop conditions before a step (Block D) are a named `block`,
      left with `exit BLOCKD` (instead of `GO TO 100`), and skipped on the
      first call (`first_step`, instead of `GO TO 200`).
    - The step loop (Block E) is `STEP: do`, with `cycle STEP` for
      `GO TO 100`.
    New scenarios (cases 62-66, all drivers): continuation calls answered
    from the last step (`ITASK = 1` to 5), the stop-condition errors
    (`TOUT` behind `TCUR - HU`, `TCRIT` behind `TCUR`, DINTDY failing),
    `MU` and `MF` illegal, a first call with `ISTATE < 0` (run aborted),
    and `ISTATE = 3` with `NEQ` reduced. Block D is now fully covered.
  - **DLSODKR, DLSODAR** (62, 68 GO TOs): the same, with the root check at
    the initial point (an error if a root is there) in place of the plain
    `GO TO 200`. **DLSODA** (25): the same structure under other labels
    (`IF (ISTATE == 2) GO TO 100`, `GO TO 300` for the first step, Block D
    at 100, the step loop at 200).
    New scenarios: case 67 (DLSODA(R): `LRW` or `LIW` enough for the
    nonstiff method but not for the stiff one: the warning, then
    `ISTATE = -7` at the switch; `MXORDS < 0`), case 68 (the root drivers:
    two roots in one step, the second found at the start of the next call,
    with `ITASK = 1, 2, 5`), and case 58 now prints the method switches.
  - With that, there is no GO TO, computed GO TO or statement label left
    in the library.
- **Intents.** Every dummy argument has an `intent`, except those that the
  library passes on to a user routine (directly, or through other library
  routines): ODEPACK allows F, JAC, RES, ... to define some of their
  arguments (and users pass `NEQ` as an array constructor), so these are
  left without one. The intents were found with the compiler: every other
  argument without one got `intent(in)`, and those that gfortran reported
  as defined (assigned, or passed on to an argument that is defined)
  became `intent(inout)`, until the library compiled (no `intent(out)` was
  added, as it makes an argument undefined on entry). Then:
  - The routines passed as one step routine's PJAC or SLVS have the same
    intents, and their interfaces have them too.
  - `TOUT` of the drivers was `intent(inout)` (from the earlier
    conversion), which rejected a constant or an expression; it is
    `intent(in)`, as ODEPACK never changes it.
  289 arguments got an intent (205 `in`, 84 `inout`); 214 reach a user
  routine.
- **Formatting.** The library, the tests and `compat/difftest.F90` are
  formatted with fformat (in the
  pixi environment), with its defaults (4-space indentation, procedure
  bodies indented) and `--align-declarations --align-comments
  --relational symbols --double-colon` (the `::` and the end-of-line
  comments of consecutive lines lined up, `<` rather than `.lt.`, `::` in
  every declaration): `pixi run format`; CI runs `pixi run format-check`.
  `example/` (to be rewritten in Phase 4) and the frozen `compat/demos/` are
  left as they are.

### Phase 4 -- object-oriented API

Modelled on divalib's `diva_solver`.

**Design.**

- A new public module, `odepack`, with one solver type per family:
  `lsode_solver`, `lsoda_solver`, `lsodar_solver`, `lsodes_solver`,
  `lsodi_solver`, `lsoibt_solver`, `lsodis_solver`, `lsodpk_solver`,
  `lsodkr_solver`. They extend a common base type, `ode_solver`, which holds
  what all families share:
  - `set_tolerances(rtol, atol)` (scalars or vectors: ITOL),
    `set_step(h0, hmin, hmax)`, `set_limits(max_order, max_steps,
    max_warnings)`, and a critical point that is never stepped past
    (TCRIT: ITASK 4, 5);
  - `start(t0, y0)`, then `integrate(tout, y, status)` (ITASK 1 or 4) or
    `step(y, status)` (one step: ITASK 2 or 5), `interpolate(t, k, dky)`
    (DINTDY), and `t()`, `y()`, `stats()` (the optional outputs: steps,
    evaluations, the last step size and order, ...);
  - an optional `status` argument (named constants instead of ISTATE), and
    `message()`.
- Each family's `initialize` takes the user routines and named settings
  instead of `MF`, `JT`, `IOPT` and the IWORK/RWORK input slots: the method
  (Adams/BDF), the kind of Jacobian (none, user or internal; full, banded,
  diagonal, sparse, block tridiagonal), band widths, the sparsity structure
  (or how to find it), the Krylov method and preconditioning, and so on.
  The root finding drivers add `set_roots(ng, g)`, with a status for a root
  and `roots()` (JROOT).
- **User routines** receive the solver object, with assumed-shape arrays, as
  in divalib, e.g. `f(me, t, y, ydot)` with `class(lsode_solver),
  intent(inout) :: me`. Problem data is carried by extending the solver
  type.
- The solver allocates its own work space (no `LRW`, `LIW`, `RWORK`,
  `IWORK`).
- `odepack_legacy` (the original calling sequences) is kept for the compatibility
  harness, but is no longer the documented interface. `example/` and
  `test/` are rewritten for the new API, and then `implicit-external` can
  be removed from `fpm.toml`.

**How the core reaches the solver object.** ODEPACK has no reverse
communication: the core calls F, JAC, RES, ... itself. So every such call
goes through a type-bound procedure of the state class `odepack_class`
(`call me%call_ode_f(f, neq, t, y, ydot)`, one for each kind of user
routine), whose default just calls the procedure argument (so the original
calling sequences, and the results, are unchanged). The solver types extend
`odepack_class` and override these to call the user's routines with the
solver object.

**Steps.**

| # | Step | Status |
|---|---|---|
| 4a | All calls of user routines in the core go through `odepack_class`'s type-bound procedures; the user routine interfaces move to a module of their own (`odepack_callbacks`). | done |
| 4b | `ode_solver` and `lsode_solver`, the `odepack` module; tests against the original calling sequence (same results). | done |
| 4c | The other eight families. | done |
| 4d | `example/` and `test/` rewritten for the new API; `implicit-external = false`. | done |
| 4e | The solver's own work space; the shared real/integer storage of DLSODES and DLSODIS replaced by separate arrays (the end of the `c_f_pointer` views). | done |
| 4f | The user routines are no longer arguments of the drivers, step routines and Jacobian routines: the core calls them through the solver state (`me%call_<interface>(...)`, without the routine), and the original calling sequences (`odepack_legacy`) store the user's routines in procedure pointers of the state. | done |

Step 4a: the 14 kinds of user routine (the interfaces `ode_f`, `ode_jac`,
`lsodes_jac`, `ode_res`, the `ADDA`/`JAC` pairs of DLSODI, DLSOIBT and
DLSODIS, `ode_g`, the two Krylov `JAC`s and `krylov_psol`) each have a
type-bound procedure `call_<interface>` in `odepack_class`, which calls the
routine passed. All 101 calls of user routines in the core, the Krylov
routines and the drivers go through them, and DAIGBT, DAINVG, DLHIN and
DUSOL, which call user routines, now take the solver state too. The
drivers' `call_f`/`call_res` helpers are gone.

The `call_<interface>` wrappers are the smallest change that keeps every
result identical; the end state is step 4f: procedure pointers in the
solver state, called directly by the core, so the procedure arguments no
longer need to be passed through every routine. (Two alternatives were
rejected: a module variable holding the current solver, which is global
state again; and internal procedures passed as the callbacks, which with
gfortran need trampolines on an executable stack.)

Step 4b: the module `odepack` (`src/odepack.f90`), with `ode_solver` and
`lsode_solver`:

```fortran
type(lsode_solver) :: s
call s%initialize(3, f, jac=jac, method=ODE_BDF)  ! or ODE_ADAMS; jacobian=ODE_USER_JACOBIAN,
                                                  ! ODE_INTERNAL_JACOBIAN, ODE_DIAGONAL_JACOBIAN,
                                                  ! ODE_FUNCTIONAL_ITERATION; ml=, mu= (banded)
call s%set_tolerances(1.0e-4_wp, [1.0e-6_wp, 1.0e-10_wp, 1.0e-6_wp])  ! scalars or vectors
call s%set_step(h0=, hmin=, hmax=);  call s%set_limits(max_order=, max_steps=, max_warnings=)
call s%set_tcrit(tcrit)                  ! (then integrate/step do not go past tcrit)
call s%start(0.0_wp, y0)
call s%integrate(tout, y, status)        ! or s%step(tout, y, status): one step
call s%interpolate(t, k, dky)            ! the k-th derivative in the last step
st = s%stats();  s%t();  s%y();  s%message()
```

- `f(me, t, y, ydot)` and `jac(me, t, y, ml, mu, pd)` take
  `class(ode_solver)` and assumed-shape arrays; a banded Jacobian is
  `pd(ml+mu+1, n)`, with df_i/dy_j in `pd(i-j+mu+1, j)`. Problem data:
  extend `lsode_solver`, and `select type` in the routines.
- `status` is `ODE_SUCCESS` (0) or a negative code (the ISTATE values:
  `ODE_TOO_MUCH_WORK`, `ODE_TOO_MUCH_ACCURACY`, `ODE_ILLEGAL_INPUT`,
  `ODE_ERROR_TEST_FAILURES`, `ODE_CONVERGENCE_FAILURES`,
  `ODE_ZERO_ERROR_WEIGHT`), with `message()`. Wrong use (e.g. `integrate`
  before `start`) is `ODE_ILLEGAL_INPUT`, nothing printed. After a failure
  the integration can go on. (The ODEPACK error messages are still
  printed: Phase 5. Since then they are recorded, not printed: see
  `messages()`.)
- Changing a setting after `start` is passed on as ISTATE = 3.
- The solver allocates the work arrays (with DLSODE's own formula), and
  always passes the optional inputs (IOPT = 1, 0 meaning the default, as
  DLSODE reads them).
- The drivers now take `class(odepack_class)` (the plain state), so the
  solver types extend it without the legacy drivers as methods;
  `odepack_solver` keeps them as one-line wrappers. The overrides of the
  `call_<interface>` procedures are public, as those are (they are
  internal).
- `test/test_lsode_solver.f90`: twelve configurations (the three methods of
  Jacobian, banded and full, Adams with functional iteration, TCRIT, one
  step at a time, the optional inputs, new tolerances after the start,
  `interpolate`) give bit-identical results and statistics with DLSODE;
  plus problem data in an extension, and the error statuses.
  `example/robertson.f90` is the DLSODE example with the new interface.

Step 4c:

- `explicit_solver` (abstract, extends `ode_solver`) holds what the solvers
  for dy/dt = f(t,y) share: the user's `f` and `jac`, the band widths, and
  the calls of these from the core. `lsode_solver` extends it.
- `lsoda_solver` (DLSODA): `initialize(n, f, jac, jacobian, ml, mu)` (a
  user or internal Jacobian, full or banded: JT), `set_max_orders(nonstiff,
  stiff)` (MXORDN, MXORDS; otherwise `set_limits`' `max_order` for both),
  `set_print_switches` (IXPR). `stats()` also gives `method_used`,
  `next_method`, `t_switch`.
- `lsodar_solver` (DLSODAR) extends it: `set_roots(ng, g)` with
  `g(me, t, y, gout)`; `integrate` and `step` return `ODE_ROOT` (1) at a
  root, `roots()` is JROOT, and calling again goes on. `stats()` also gives
  `g_evaluations`.
- Each family sets its own slots of IWORK (IWORK(5) is MAXORD for DLSODE but
  IXPR for DLSODA) and adds its own statistics (`add_stats`).
- `test/test_lsoda_solver.f90`: eleven configurations (user and internal,
  full and banded Jacobians; van der Pol with mu = 100, which switches
  methods; the maximum orders; TCRIT; one step at a time; roots, also one
  step at a time) give bit-identical results, statistics and JROOT with
  DLSODA and DLSODAR.
- `lsodpk_solver` (DLSODPK) extends `explicit_solver`:
  `initialize(n, f, psetup, psol, method, krylov, preconditioning, lwp,
  liwp)`, where `krylov` is MITER (`ODE_SPIOM`, `ODE_SPIGMR` (default),
  `ODE_PCG`, `ODE_PCGS`, `ODE_PRECONDITIONER_ONLY` or
  `ODE_FUNCTIONAL_ITERATION`) and `preconditioning` is JPRE; JACFLG is 1
  when `psetup` is given. The user routines are
  `psetup(me, t, y, ysv, rewt, fty, v, hl0, jok, wpre, iwp, ier)` (JAC; one
  interface for both families, with `jok = -1` from DLSODPK) and
  `psol(me, t, y, fty, wk, hl0, wpre, iwp, b, lr, ier)`, with the
  preconditioner data `wpre(lwp)` and `iwp(liwp)` held in the solver's work
  arrays. `set_krylov_options(maxl, kmp, delt)`. `stats()` also gives the
  Krylov counters (NNI, NLI, NPS, NCFN, NCFL).
- `lsodkr_solver` (DLSODKR) extends it with roots, as `lsodar_solver`
  (`set_roots`, `roots()`, both from a shared `root_set` component), and
  also gives `functional_steps` (NSFI), `jacobian_data_evaluations` (NJEV)
  and `g_evaluations`.
- The drivers pass `IWORK(31)` as IWM even when LENIW is 30, which is out of
  bounds with `-fcheck=bounds` (harmless otherwise: it is not used then); the
  solvers allocate at least 31.
- `lsodes_solver` (DLSODES) extends `explicit_solver`:
  `initialize(n, f, jac, method, jacobian, sparsity, ia, ja, nnz)`. The
  structure (MOSS) is `ODE_SPARSITY_GIVEN` (`ia`, `ja`: compressed columns,
  checked), `..._FROM_JAC` or `..._FROM_F`, by default from what is given.
  `jac(me, t, y, j, pdj)` gives column j of df/dy (IAN and JAN are not
  passed: they are undefined during the structure determination).
  `set_jacobian_threshold(seth)` (SETH). `stats()` also gives `nonzeros`,
  `column_groups`, `lu_decompositions`, `nonzeros_l`, `nonzeros_u`.
- The real work space of DLSODES cannot be computed in advance (it depends
  on the fill-in of the factorization), and the documented formula is only
  a lower bound. `lsodes_solver` starts from the formula, with an
  estimated (or given, `nnz`) number of nonzeros doubled for the fill-in,
  and when DLSODES stops with `ISTATE = -3` and `LENRW > LRW` (it has not
  started integrating then), enlarges RWORK and calls it again. So
  `call_driver` now takes the work arrays as allocatables. (Since Phase 5,
  only the messages of the last attempt are kept, and none is printed.)
- `test/test_lsodes_solver.f90`: eighteen configurations (each structure
  source with user and internal Jacobians, Adams, the diagonal Jacobian,
  functional iteration, SETH and MAXORD, one step at a time, MAXORD
  changed after the start (`ISTATE = 3`), and a work space that has to be
  enlarged) give bit-identical results and statistics with DLSODES. (It
  found bug 4.)
- `implicit_solver` (abstract, extends `ode_solver`) holds what the
  solvers for the linearly implicit A(t,y) dy/dt = g(t,y) share: the
  residual `res(me, t, y, s, r, ires)` (r = g - A s), and the initial
  dy/dt. By default it is computed (ISTATE = 0: A must be nonsingular at
  the start); `set_initial_derivative(ydot0)` after `start` gives it
  (ISTATE = 1). `ires = 2` from `res` returns `ODE_RES_STOP` (2; ISTATE =
  3), and calling again goes on: the base type's `interrupt_status` gives
  the status of an ISTATE = 3 return (`ODE_ROOT` otherwise). New error
  statuses: `ODE_RES_ERROR` (-7), `ODE_INITIAL_YDOT_FAILED` (-8),
  `ODE_SPARSE_SOLVER_ERROR` (-9).
- `lsodi_solver` (DLSODI): `initialize(n, res, adda, jac, method,
  jacobian, ml, mu)`; banded if `ml` and `mu` are given.
  `adda(me, t, y, ml, mu, p)` adds A to `p`, and `jac(me, t, y, s, ml, mu,
  p)` gives dr/dy, full (n,n) or banded (ml+mu+1,n) as in `lsode_solver`.
- `lsoibt_solver` (DLSOIBT): `initialize(mb, nb, res, adda, jac, method,
  jacobian)`, with `adda` and `jac` filling the blocks as
  `pa(mb,mb,nb)`, `pb(...)`, `pc(...)` (rank 3, instead of the flat arrays
  of the original).
- `lsodis_solver` (DLSODIS): `initialize(n, res, adda, jac, method,
  jacobian, sparsity, ia, ja, ic, jc, nnz)`. The structure of A is given
  (`ia`, `ja`) or found from `adda`; that of dr/dy is given (`ic`, `jc`),
  or found from `jac` or `res` (`ODE_SPARSITY_FROM_RES`): MOSS 0 to 4
  follow. `adda(me, t, y, j, p)` adds column j of A, `jac(me, t, y, s, j,
  pdj)` gives column j of dr/dy. The work space is enlarged as for
  `lsodes_solver` (the shared code: `sparse_lrw`, `enlarge`,
  `sparse_stats`).
- `test/test_implicit_solver.f90`: 33 configurations of the three
  families (full and banded, user and internal Jacobians, Adams, every
  MOSS, a mass matrix, dy/dt given, one step at a time, a stop by `res`,
  A singular at the start, an enlarged work space, MAXORD changed after
  the start) give bit-identical results and statistics with DLSODI,
  DLSOIBT and DLSODIS. (DLSODIS does not have bug 4: DPRJIS always
  evaluates the matrix.)
- `test/test_krylov_solver.f90`: 33 configurations (the thirteen MF/JPRE
  combinations of `dlsodpk_test` for both families; no preconditioner
  routines; the Krylov options and MAXORD; one step at a time; a root, also
  one step at a time) give bit-identical results and statistics with DLSODPK
  and DLSODKR.

Step 4d:

- The nine ODEPACK demo programs in `example/` use the odepack module.
  Each prints exactly what the original printed (checked by diffing the
  outputs before and after; the frozen F77-style copies in `compat/demos`
  are unchanged). Their original header documentation is kept, with a
  note on the new interface; problem data passed in common blocks became
  host variables of the program.
- Where the originals reached into the work arrays, the solvers now give
  what was needed: `lsodes_solver%sparsity(ian, jan)` and
  `lsodis_solver%sparsity(ian, jan)` (the structure descriptors IAN, JAN,
  from IWORK(23), IWORK(24)); the second run of the DLSODES demo (a check
  of LENRW and LENIW) is kept, though the solver sizes its own arrays.
- The DLSODPK and DLSODKR demos kept data after Y (an array of length
  2*NEQ, the interaction rates) and in common blocks (q3, q4), relying on
  the last call of F; these are program variables now. Their
  preconditioners use the library's DGEFA, DGESL, DAXPY, DCOPY, DSCAL
  (`odepack_linalg`) and DVNORM (`odepack_norms`), so the arithmetic is
  that of the originals.
- `lsodar_solver` and `lsodkr_solver` clear JROOT before each call of the
  driver (which sets it only at a root), so `roots()` is all 0 after a
  return that is not at a root.
- `example/` is formatted with fformat too (`pixi run format`).
- The documentation examples in `test/` (`d*_ex.f90`) use the odepack module
  too, and still print the documented output first. All real constants of
  the examples and demos are `wp` constants now; some of the originals had
  default real ones (`-.04*Y(1)`, `DATA ETA/0.05/`), so the results of
  `dlsoda_ex`, `dlsodar_ex` and `dlsodi_ex` changed in the last digits, at
  late times in components below their tolerances.
- `dlsodpk_test`, `dlsodkr_test`, `test_instances` and `test_threads` use
  the solver types; `heat_problem` gives the heat equation with both
  interfaces. Only the comparison tests, `test_legacy_workspace` and
  `test_regressions` use the original calling sequences.
- `fpm.toml`: `implicit-external = false`. Nothing in the project calls a
  procedure without an explicit interface.

Step 4e:

- DLSODES and DLSODIS kept their integer data (the structure descriptors
  IAN, JAN, the column groups, the orderings, and the integer part of the
  Yale solver's work space) in RWORK(LWM:), LRAT = 2 integers per real, seen
  through `c_f_pointer` views. The integer data now has its own array in
  the solver state, `me%dlss%iwk`, with the same layout: integer k of the
  old view of RWORK(LWM:) is `iwk(k)`. The integer and real data never
  overlapped (each part of the work space is one or the other), so with
  the same offsets nothing else changes: LENRW, LYH, IPIAN and IPJAN, the
  storage checks of DPREP, ODRV and CDRV (and where they fail) are those of
  the original, and the compatibility harness still matches byte for byte.
- The array is as long as the old view during the sparse preprocessing
  (which uses all the space it is given), then trimmed to LRAT*LENWK.
  It is moved out of the state for the calls that use it
  (`take_iwk`, `give_iwk`, `trim_iwk`), as an argument next to `me`.
- DSRCMS also saves and restores it: in the original it stayed in the
  user's RWORK when switching problems.
- The one visible difference: IAN and JAN are no longer in RWORK, where
  IWORK(23) and IWORK(24) pointed. The solver types give them with
  `sparsity()`; `odepack_legacy` gives the integer array with `sparse_iwork()`,
  which the harness copy of the DLSODES demo uses (under `NEWLIB` only).
- No `c_f_pointer` (nor any other type punning) is left in the library.

Step 4f:

- The procedure arguments for the user routines (`F`, `JAC`, `RES`,
  `ADDA`, `G`, `PSOL`) are gone from the drivers, the step routines, the
  Jacobian and preconditioner routines, DAINVG(S), DAIGBT, DLHIN, DRCHEK,
  the Krylov routines and the internal interfaces (`pjac_explicit`, ...):
  the core calls `me%call_<interface>(<the original arguments>)`. (The
  internal `PJAC`/`SLVS` procedure arguments of the step routines stay.)
  Done by a script, as in 4a: every dummy argument that is a user routine
  was removed from the header, the declarations and every call passing it.
- `odepack_class` has a procedure pointer per kind of user routine,
  `user_<interface>`, with the original interfaces; `call_<interface>`
  calls it by default. The legacy wrappers (`odepack_solver`'s `dlsode` and
  the others, which `odepack_legacy` uses) store the routines given in these
  pointers, then call the driver. For the Krylov JACs, which get F as an
  argument, `me%user_ode_f` is passed.
- The solver types of the odepack module override `call_<interface>` (as
  since 4b), and call their own pointers (with `class(ode_solver)`
  interfaces). The plan was for the core to call pointers directly, but a
  pointer declared in the core (which only knows `odepack_class`) cannot
  hold routines taking `class(ode_solver)` (the dummy types must be the
  same), so the call goes through the type-bound procedure.
- The `no_f`, `no_jac`, ... stubs (passed to the drivers by the solver
  types) are gone.
- gfortran 16 rejects a call through a `nopass` procedure pointer
  component of a polymorphic object when an argument is an assumed-size
  array ("the upper bound in the last dimension must appear"); the
  `call_<interface>` procedures copy the pointer to a local one and call
  that.
- The documentation of the drivers still describes the original calling
  sequences, which are those of `odepack_legacy`.

### Phase 5 -- error reporting

Done:

- `XERRWD` is a type-bound procedure of `odepack_class` (`me%xerrwd`,
  called from the 528 places that called XERRWD): it records the message
  in the solver state (`message_log`, as the lines XERRWD printed), and
  prints it only if the solver's `mesflg` is 1, on its `lunit`. The global
  settings of `XSETF`/`XSETUN` (the `SAVE` variables of `IXSAV`) are gone,
  and with them the last global state of the library: `odepack_messages`
  is deleted.
- Nothing stops the program: `XERRWD` with `LEVEL = 2` ("Run aborted..
  apparent infinite loop", for a call with ISTATE < 0) stopped it; the
  drivers now return (with ISTATE unchanged).
- The original calling sequences (`odepack_legacy`) print as before (`mesflg`
  = 1 by default): `XSETF` and `XSETUN` set the printing of the built-in
  solver, and `XERRWD` writes a message as it does. Each call keeps only
  its own messages.
- The solver types of the odepack module print nothing by default:
  `messages()` gives the messages of the last call (including warnings of
  successful calls), and `set_message_printing(on, unit)` also prints
  them. The sparse solvers keep only the messages of the last attempt
  when they enlarge their work space.
- The harness still compares the message text (printed by `odepack_legacy`).
  For a call with ISTATE < 0, where the F77 code stops the program, the
  harness stops itself under `NEWLIB` after the call, to compare like with
  like (scenarios 26, 27 and 65 of each driver).
- `test_lsode_solver` checks that the messages are recorded, only those of
  the last call, and printed (the same text) when asked.

## Bugs fixed

### In the original ODEPACK code

Each fix is also applied to the F77 code, in
[compat/patches/odepack-bugfixes.patch](../compat/patches/odepack-bugfixes.patch)
(so the compatibility harness compares like with like; `UNPATCHED=1` compares
against the original), and has a regression test in
[test/test_regressions.f90](../test/test_regressions.f90).

1. **DLSODPK and DLSODKR computed `SQRT(N)` in single precision.**
   - **Code:** `SQRTN = SQRT(REAL(N))` (the default `REAL` is single
     precision), then `RSQRTN = 1.0D0/SQRTN`.
   - **Effect:** `SQRTN` and `RSQRTN` scale the error weights for the Krylov
     iterations (DSOLPK); the single precision value is wrong in about the
     8th digit (for N = 20: 4.4721360206604 instead of 4.4721359549996), so
     the scaled weights were slightly off, and scaling down and up again
     did not return them to their values as closely as it should.
   - **Also:** the performance statistics `AVDIM`, `RCFN`, `RCFL`, which
     decide the "poor performance" warnings, were computed in single
     precision.
   - **Fix:** `SQRT(DBLE(N))`, and `DBLE` in the statistics (`real(..., wp)`
     in `src/`).
   - **Tests:** the Krylov demos and 61 scenarios now differ from the
     unpatched code (in the last digits); `test/test_regressions.f90`
     checks `SQRTN` and `RSQRTN` exactly.

2. **DSTODI could read IRES before setting it** (latent).
   - **Code:** after a failure, DSTODI tests `IRES .EQ. 2` (after label
     445) to see whether RES asked to stop. But the failure can also come
     from PJAC (`IERPJ < 0`) or SLVS (`IERSL < 0`) before RES was called in
     that step, and `IRES` is a local variable, not saved: its value is then
     undefined (in practice whatever an earlier call left in static
     storage). A stray 2 would report "RES asked to stop" instead of the
     solver failure.
   - **Fix:** `IRES = 1` at the start of DSTODI.
   - **Tests:** none possible: those PJAC/SLVS failures happen only when the
     sparse factorization runs out of storage, which the preprocessing
     prevents. Found while restructuring DSTODI (in the recursive code the
     value would be stack garbage, not even the previous call's).

3. **DPREPI ignored an error from RES during the structure determination.**
   - **Code:** with `MOSS = 2` or `4`, the structure of the iteration
     matrix is found from N + 1 calls to RES. After each call in that loop,
     `IF (IER .GT. 1) RETURN`: the routine returned without setting its
     error flag `IPPER`, which the caller (DIPREPI) had set to 0, so the
     solver went on with a half-built structure. The other three RES calls
     in DPREPI go to label 370, which sets `IPPER = -IER - 5`.
   - **Effect:** instead of stopping with "residual routine (called by
     DPREPI) returned error IRES" (`ISTATE = -3`), DLSODIS integrated with a
     wrong sparsity structure, and failed later with an unrelated message,
     or not at all.
   - **Fix:** `GO TO 370` there too (in `src/`, the `res_error` status).
   - **Tests:** scenario 760 differs from the unpatched code;
     `test/test_regressions.f90` checks that DLSODIS stops with
     `ISTATE = -3` (it fails with the unfixed code).

4. **DLSODES reused a stale matrix after ISTATE = 3.**
   - **Code:** with `ISTATE = 3` and `MITER = 1` or `2`, DLSODES redoes the
     sparse preprocessing (DIPREP: the structure, the ordering, the symbolic
     factorization), in a new layout of the work space, overwriting the
     saved matrix P. But `NSLJ` (the step of the last Jacobian) is
     unchanged, so on the next step DPRJS could take its `JOK = 1` path,
     "reconstruct new P from old P", and read whatever the preprocessing
     left where P now is.
   - **Effect:** the results after a call with `ISTATE = 3` depended on
     LRW and on old data in RWORK (for example the Robertson problem with
     MF = 222 and MAXORD changed: different results with LRW = 120 than
     with LRW = 200 or more), and were not those of a fresh Jacobian.
   - **Fix:** `NSLJ = NST - MSBJ` after the preprocessing at `ISTATE = 3`,
     so DPRJS evaluates the Jacobian on the next step.
   - **Tests:** scenarios 413, 414, 418, 452, 453 and 466 differ from the
     unpatched code; `test/test_regressions.f90` checks that the results
     do not depend on LRW (it fails with the unfixed code). Found by
     `test/test_lsodes_solver.f90`, where `lsodes_solver` (with a work
     space of its own size) and DLSODES (with LRW = 5000) disagreed.

### In the earlier f90 conversion in this repository

These were differences from the original code, found by the compatibility
harness. They are fixed by restoring the original behavior, so no patch to
the F77 code is needed.

1. **Root finding (DRCHEK, used by DLSODAR and DLSODKR) searched the wrong
   interval.**
   - **Symptom:** with `ITASK = 2, 3` or `5` the solver could hang, or call
     DINTDY with a nonsense time ("T (=R1) illegal"). With `ITASK = 1`, a
     root beyond `TOUT` but inside the last step was returned (with `T`
     past `TOUT`) instead of first stopping at `TOUT`, and roots were
     located slightly differently.
   - **Cause:** the restructured code for label 300 of DRCHEK set
     `T1 = TOUTC` and then always overwrote it with `T1 = TN`; and when
     `ITASK = 2, 3` or `5` it never set `T1` at all, so DROOTS used an
     undefined value.
   - **Fix:** `T1 = TOUTC` (with `Y` interpolated there) when `TOUT` is
     inside the last step and the stopping mode allows it, otherwise
     `T1 = TN`, as in the original.
   - **Tests:** scenarios 303, 308, 309, 311, 316, 325, 372, 909, 925 of the
     harness; `test/test_regressions.f90`.

2. **DNRM2 overflowed for large values.**
   - **Code:** the DNRM2 here is LAPACK 3.10's algorithm (not the original
     BLAS one), which scales very large and very small values before
     squaring them. Two of its scaling constants were transcribed wrong:
     `sbig` used `(maxexponent - digits + 1)` and `ssml` used
     `(minexponent - 1)`, where LAPACK's `la_constants` has
     `(maxexponent + digits - 1)` and `(minexponent - digits)`.
   - **Effect:** large values were not scaled down enough, and their squares
     overflowed: the norm of (0.3, 0.4)*huge was Infinity in double
     precision, and in single precision already for values near 1e35.
     ODEPACK never passes such values, so no result of the solvers changes.
   - **Fix:** LAPACK's constants.
   - **Tests:** `test/test_linalg.f90` (values near `huge` and `tiny`; it
     fails with the unfixed code). Found when building in single precision.

3. **DLSODAR and DLSODKR did not move YH when NG was increased.**
   - **Code:** with `ISTATE = 3` right after a root, NG may be changed, and
     YH is then moved to its new place in RWORK (after the G arrays). The
     original does this with `DCOPY(LENYH, RWORK(LYH), I1, RWORK(LYHNEW), I1)`,
     with `I1 = -1` (copy backwards, for the overlap) when YH moves up. The
     conversion replaced it with `RWORK(LYHNEW:LYHNEW+LENYH-1:I1) = ...`,
     and with `I1 = -1` both sections are empty, so nothing was copied.
   - **Effect:** after an increase of NG, the integration went on from
     whatever was in RWORK at the new place (a decrease worked).
   - **Fix:** a plain array assignment (which handles the overlap).
   - **Tests:** `test/test_regressions.f90` (NG from 1 to 2 after a root;
     it fails with the unfixed code). Found by the coverage report: the
     harness never changes NG.

### Aliased arguments in the original code

([issue #14](https://github.com/jacobwilliams/odepack/issues/14)) Fortran
does not allow one array to be passed as two arguments when either of them
is changed: the compiler may assume they do not overlap. The original code
did this in two places. Both are fixed without changing any result (the
compatibility harness still matches the original byte for byte, so no patch
to the F77 code is needed).

1. **YH and YH1 in the step routines.**
   - **Code:** the drivers called DSTODE, DSTODA, DSTODI, DSTODPK and
     DSTOKA with `RWORK(LYH)` as both YH (`YH(NYH,*)`) and YH1 (`YH1(*)`,
     "a one-dimensional array occupying the same space as YH"). The
     prediction (the Pascal triangle product) changed the history array
     through YH1, the corrector through YH.
   - **Fix:** YH1 is gone. The prediction works on the columns of YH, with
     the same operations in the same order; where YH1 was passed on (to
     DMNORM, and as the saved y to DPKSET and DSETPK), the first column of
     YH is.

2. **V and MARK in MD (the minimum degree ordering of the sparse solvers).**
   - **Code:** ODRV called MD with `ISP(V)` as both V and MARK, and MD
     changes both. MD keeps the marks in the first N elements and the
     element lists after them, so in practice they do not overlap.
   - **Fix:** MARK is an array of its own (allocated in ODRV). The results
     are unchanged, which also confirms that the two uses never overlapped.

The other calls that pass a work array more than once are allowed:
`CDRV(..., A, B, Z, ...)` with the same section for all three, but on path
5 (the symbolic factorization) none of them is used; and `NEQ(1)` passed
twice, but neither is changed.
