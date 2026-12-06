# Tests

Run them all with `pixi run test` (and `pixi run test-threads` for the
OpenMP test).

The examples of the original ODEPACK documentation, with the odepack
module (each prints the documented output, then its own):

 + dlsode_ex.f90, dlsoda_ex.f90, dlsodar_ex.f90, dlsodes_ex.f90,
   dlsodi_ex.f90, dlsoibt_ex.f90, dlsodis_ex.f90

Tests that check their results:

 + test_lsode_solver.f90, test_lsoda_solver.f90, test_lsodes_solver.f90,
   test_krylov_solver.f90, test_implicit_solver.f90: the solver types of the
   odepack module against the original calling sequences (DLSODE, ...),
   which must give exactly the same results and statistics.
 + dlsodpk_test.f90, dlsodkr_test.f90: every method and preconditioner type
   of lsodpk_solver and lsodkr_solver on the linear heat equation
   (heat_problem.f90), against the exact solution (and the exact root time).
 + test_instances.f90 (with instances_problems.f90): several solvers at once
   (interleaved, nested, copied) give exactly the results of each run alone.
 + test_threads.f90: the same integrations in parallel OpenMP threads
   (`pixi run test-threads`; without OpenMP it runs serially).
 + test_api.f90: the odepack module beyond the comparisons: wrong use of each
   solver type (statuses and messages), the accessors before and after an
   integration, and the run-time error statuses.
 + test_linalg.f90: the bundled BLAS/LINPACK subset in the ways ODEPACK does
   not use it (strides, transposed solves, banded pivoting, a singular
   matrix, the scaling of DNRM2).
 + test_regressions.f90: regression tests for the bugs listed in
   ../docs/MODERNIZATION.md (with the original calling sequences, where the bugs
   were).

Only the comparison tests and test_regressions use the original calling
sequences (the internal module odepack_legacy).
