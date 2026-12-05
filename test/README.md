
The example programs contained in the comments of the original package
updated to more modern syntax and to use the updated ODEPACK:

 + dlsoda_ex.f90
 + dlsodar_ex.f90
 + dlsode_ex.f90
 + dlsodes_ex.f90
 + dlsodi_ex.f90
 + dlsodis_ex.f90
 + dlsoibt_ex.f90

tested using

 + GNU Fortran (Ubuntu 10.3.0-1ubuntu1~20.04) 10.3.0
 + nvfortran 21.5-0 LLVM 64-bit target on x86-64 Linux -tp nehalem 
 + ifort (IFORT) 2021.3.0 20210609

using the commands

```bash
fpm test --compiler gfortran --profile release --flag -std=legacy|tee gf.
fpm test --compiler nvfortran --profile release |tee nv.
fpm test --compiler ifort --profile release |tee if.
```

Tests that check their results:

 + dlsodpk_test.f90, dlsodkr_test.f90: every method flag and preconditioner
   type of DLSODPK and DLSODKR on the linear heat equation
   (heat_problem.f90), against the exact solution (and the exact root time).
 + test_regressions.f90: regression tests for the bugs listed in
   ../MODERNIZATION.md.

Run them all with `pixi run test`.
