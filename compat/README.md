# Compatibility tests against the original ODEPACK code

This directory checks that the library in `src/` gives exactly the same
results as the original Fortran 77 ODEPACK from netlib.

| Path | Contents |
|---|---|
| `odepack/` | The original sources, unmodified: `opkdmain.f`, `opkda1.f` and `opkda2.f` are byte-identical to <https://netlib.org/odepack/>. Also the original demo programs (`demos/*.f`) and their output (`output/`). Never edit these. |
| `demos/` | The nine ODEPACK demo programs (copies of `example/*.f90`), with all real output printed at full precision (`es25.16e3`). Each is compiled twice: against the F77 objects, and with `-DNEWLIB` against `src/`. These are frozen copies: they stay as they are when `example/` moves to the new API. (One change, for `-DNEWLIB` only: the DLSODES demo gets IAN and JAN from `sparse_iwork()`, since they are no longer in RWORK; see step 4e in docs/MODERNIZATION.md.) |
| `patches/odepack-bugfixes.patch` | The bug fixes made in `src/`, applied by `run.sh` to a copy of the F77 code, so the two versions can still be compared. See [../docs/MODERNIZATION.md](../docs/MODERNIZATION.md). |
| `difftest.F90` | 681 scenarios for the driver logic and error paths (see below), compiled the same two ways. |
| `run.sh` | Builds everything in `compat/build/` and compares the output byte for byte. |

Both libraries are compiled with `-g -O0`, so that restructured code is not
rounded differently because of FMA contraction or reordering. The F77 code
is also compiled with `-fno-automatic` (static locals, as the F77
compilers of its time had).

## Running

```sh
pixi run compat            # or: pixi run bash compat/run.sh
```

Options, set as environment variables:

| Variable | Effect |
|---|---|
| `FC=...` | Use a different compiler (default `gfortran`). |
| `DEMOS="lsode lsoda"` | Run only these demos (and no scenarios, unless `SCENARIOS` is set too). |
| `SCENARIOS="303 925"` | Run only these scenarios. |
| `COVERAGE=1` | Also build the modern library with gcov and write line coverage to `compat/build/new/coverage.txt` (summary per file in `coverage-summary.txt`). |
| `UNPATCHED=1` | Compare against the F77 code without the patch. The scenarios that hit the fixed bugs then differ. |
| `SRC_DIR=...` | Test another copy of the library sources instead of `src/` (for example, to check that a deliberate change is detected). |

## What is covered

The demos exercise most of the numerical core: the step routines, the
Jacobian, preconditioner and linear-system routines, the sparse (Yale)
routines and the Krylov methods. The scenarios in `difftest.F90` cover the
driver logic: every `ITASK` and `ISTATE`, the optional inputs, `ISTATE = 3`
changes, DINTDY, saving and restoring the state, every error return and
every kind of illegal input, for all nine drivers. Together they cover
88.5% of the library's lines; see
[../docs/MODERNIZATION.md](../docs/MODERNIZATION.md) for what is not covered, and
check the coverage of a routine (`COVERAGE=1`) before restructuring it.

To run one scenario by hand: `compat/build/new/difftest 303` (after a
`pixi run compat`). `difftest` with no argument lists the scenario numbers:
100 × driver + case, as described at the top of `difftest.F90`.

## Rules for changes

- **Refactoring that should not change behavior** (restructuring, renaming,
  kind changes, and so on): `run.sh` must still pass.
- **A bug fix:** make the same fix in `patches/odepack-bugfixes.patch`
  (applied by `run.sh` to a copy of `odepack/`), so the comparison stays
  like for like. Add a regression test to `test/` and
  record the bug in `docs/MODERNIZATION.md`.
- **A new feature:** add a demo or scenario here only if the F77 code can
  run it too.
- **No Inf or NaN in the tests.** The F77 code has arithmetic IFs, and where
  an arithmetic IF sends a NaN depends on the processor.
