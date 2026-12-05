# Compatibility tests against the original ODEPACK code

This directory checks that the library in `src/` gives exactly the same
results as the original Fortran 77 ODEPACK from netlib.

| Path | Contents |
|---|---|
| `odepack/` | The original sources, unmodified: `opkdmain.f`, `opkda1.f` and `opkda2.f` are byte-identical to <https://netlib.org/odepack/>. Also the original demo programs (`demos/*.f`) and their output (`output/`). Never edit these. |
| `demos/` | The nine ODEPACK demo programs (copies of `example/*.f90`), with all real output printed at full precision (`es25.16e3`). Each is compiled twice: against the F77 objects, and with `-DNEWLIB` against `src/`. These are frozen copies: they stay as they are when `example/` moves to the new API. |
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
| `DEMOS="lsode lsoda"` | Run only these demos. |
| `COVERAGE=1` | Also build the modern library with gcov and write line coverage to `compat/build/new/*.gcov`. |
| `SRC_DIR=...` | Test another copy of the library sources instead of `src/` (for example, to check that a deliberate change is detected). |

## What is covered

The demos exercise most of the numerical core: the step routines
(DSTODE, DSTODA, DSTODI, DSTODPK, DSTOKA), the Jacobian, preconditioner and
linear-system routines, the sparse (Yale) routines and the Krylov methods.
They do not cover most of the driver logic: continuation with `ISTATE = 3`,
`ITASK = 2..5`, the optional inputs, the save/restore routines (`DSRC*`),
or any error path. That is the job of a scenario harness still to be
written (see [../MODERNIZATION.md](../MODERNIZATION.md)). Check coverage
with `COVERAGE=1`.

## Rules for changes

- **Refactoring that should not change behavior** (restructuring, renaming,
  kind changes, and so on): `run.sh` must still pass.
- **A bug fix:** make the same fix in a patch to the F77 code (in
  `patches/`, applied by `run.sh` to a copy of `odepack/`), so the
  comparison stays like for like. Add a regression test to `test/` and
  record the bug in `MODERNIZATION.md`.
- **A new feature:** add a demo or scenario here only if the F77 code can
  run it too.
- **No Inf or NaN in the tests.** The F77 code has arithmetic IFs, and where
  an arithmetic IF sends a NaN depends on the processor.
