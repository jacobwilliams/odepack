#!/usr/bin/env bash
#
# Compatibility tests: compare the library in src/ against the original
# ODEPACK F77 code from netlib (compat/odepack, never edited), with the
# bug fixes in compat/patches applied to a copy.
#
#   Each program in compat/demos is built against both libraries and run;
#   the output (printed at full precision) and the exit codes must be
#   byte-identical.
#
# usage:   pixi run compat          (or: pixi run bash compat/run.sh)
#   env:   FC       compiler (default gfortran)
#          DEMOS    space-separated list of demos to run (default: all; if
#                   given, the scenarios are skipped unless SCENARIOS is too)
#          SCENARIOS  space-separated list of difftest scenarios (default: all)
#          COVERAGE=1  build the modern library with gcov instrumentation and
#                      write line coverage to compat/build/new/coverage.txt
#          UNPATCHED=1 compare against the F77 code without the bug fixes in
#                      compat/patches (the scenarios that hit them then differ)

set -u
here="$(cd "$(dirname "$0")" && pwd)"
root="$(dirname "$here")"
src=${SRC_DIR:-$root/src}   # (another source tree can be tested instead)
FC=${FC:-gfortran}
# -O0: no FMA contraction or reordering, so that restructured code gives
# the same rounding as the original.
FL=(-g -O0 -fno-range-check)
B="$here/build"

rm -rf "$B"
mkdir -p "$B/orig" "$B/new" "$B/out"

# --- original library (netlib ODEPACK, with the bug fixes made in src/) ------
cp "$here"/odepack/opkdmain.f "$here"/odepack/opkda1.f "$here"/odepack/opkda2.f "$B/orig/"
if [ -z "${UNPATCHED:-}" ]; then
    (cd "$B/orig" && patch -s -p1 < "$here/patches/odepack-bugfixes.patch") || exit 1
fi
# -fno-automatic: static locals, as the F77 compilers of its time had.
(cd "$B/orig" && "$FC" -std=legacy -w -fno-automatic "${FL[@]}" \
    -c opkdmain.f opkda1.f opkda2.f) || exit 1
orig_objs=(opkdmain.o opkda1.o opkda2.o)

# --- modern library ----------------------------------------------------------
# The library sources, in compilation order.
new_srcs=(odepack_kinds.F90 odepack_linalg.F90 odepack_sparse.f90 odepack_callbacks.f90 odepack_state.f90 odepack_interfaces.f90
          odepack_norms.f90 odepack_krylov.f90 odepack_core.f90 odepack_driver_common.f90 odepack_dlsode.f90 odepack_dlsoda.f90
          odepack_dlsodar.f90 odepack_dlsodes.f90 odepack_dlsodi.f90 odepack_dlsodis.f90 odepack_dlsoibt.f90
          odepack_dlsodpk.f90 odepack_dlsodkr.f90 odepack_drivers.f90
          odepack_legacy.f90)
NFL=("${FL[@]}")
if [ -n "${COVERAGE:-}" ]; then NFL+=(--coverage); fi
new_objs=()
(cd "$B/new" && for f in "${new_srcs[@]}"; do
    # (strict: no implicit typing, no calls through implicit interfaces)
    "$FC" "${NFL[@]}" -fimplicit-none -Werror=implicit-interface -c "$src/$f" || exit 1
done) || exit 1
for f in "${new_srcs[@]}"; do f=${f%.f90}; new_objs+=("${f%.F90}.o"); done

link() {  # compile and link a demo; hide the macOS linker's duplicate -rpath noise
    "$FC" "$@" 2> >(grep -v "duplicate -rpath" >&2)
}

run() {  # run with a 60 second time limit, and at most 20 MB of output
    (ulimit -f 40960; perl -e 'alarm 60; exec @ARGV' "$@")
}

demos=${DEMOS:-$(cd "$here/demos" && ls *.F90 | sed 's/\.F90$//')}
fail=0
for d in $demos; do
    (cd "$B/orig" && link "${FL[@]}" -std=legacy -w -cpp "$here/demos/$d.F90" \
        "${orig_objs[@]}" -o "$d") || { echo "$d: BUILD FAILED (orig)"; fail=1; continue; }
    (cd "$B/new" && link "${NFL[@]}" -std=legacy -w -cpp -DNEWLIB "$here/demos/$d.F90" \
        "${new_objs[@]}" -o "$d") || { echo "$d: BUILD FAILED (new)"; fail=1; continue; }
    (cd "$B/out" && run "$B/orig/$d" > "$d.orig" 2>&1); r1=$?
    (cd "$B/out" && run "$B/new/$d"  > "$d.new"  2>&1); r2=$?
    if cmp -s "$B/out/$d.orig" "$B/out/$d.new" && [ "$r1" = "$r2" ]; then
        echo "$d: same  ($(wc -l < "$B/out/$d.new" | tr -d ' ') lines)"
    else
        echo "$d: DIFFERENT (rc=$r1/$r2)  diff $B/out/$d.orig $B/out/$d.new"
        diff "$B/out/$d.orig" "$B/out/$d.new" | head -20
        fail=1
    fi
done

# --- scenarios -----------------------------------------------------------------
if [ -z "${DEMOS:-}" ] || [ -n "${SCENARIOS:-}" ]; then
    (cd "$B/orig" && link "${FL[@]}" -std=legacy -w -cpp "$here/difftest.F90" \
        "${orig_objs[@]}" -o difftest) || exit 1
    (cd "$B/new" && link "${NFL[@]}" -std=legacy -w -cpp -DNEWLIB "$here/difftest.F90" \
        "${new_objs[@]}" -o difftest) || exit 1
    scenarios=${SCENARIOS:-$("$B/orig/difftest")}
    nsame=0; ndiff=0
    for i in $scenarios; do
        (cd "$B/out" && run "$B/orig/difftest" "$i" > "s$i.orig" 2>&1); r1=$?
        (cd "$B/out" && run "$B/new/difftest"  "$i" > "s$i.new"  2>&1); r2=$?
        if cmp -s "$B/out/s$i.orig" "$B/out/s$i.new" && [ "$r1" = "$r2" ]; then
            nsame=$((nsame + 1))
        else
            ndiff=$((ndiff + 1))
            echo "scenario $i: DIFFERENT (rc=$r1/$r2)  diff $B/out/s$i.orig $B/out/s$i.new"
            diff "$B/out/s$i.orig" "$B/out/s$i.new" | head -10
            fail=1
        fi
    done
    echo "scenarios: $nsame same, $ndiff different"
fi

if [ -n "${COVERAGE:-}" ]; then
    # (run from the source directory, so that gcov finds the include files)
    (cd "$src" && for f in "${new_srcs[@]}"; do gcov -t -o "$B/new" "$f" 2> /dev/null; done) \
        > "$B/new/coverage.txt"
    (cd "$src" && for f in "${new_srcs[@]}"; do gcov -n -o "$B/new" "$f" 2> /dev/null; done) \
        > "$B/new/coverage-summary.txt"
    echo "coverage: $B/new/coverage.txt (per line), $B/new/coverage-summary.txt (per file)"
fi

if [ $fail = 0 ]; then echo "All compatibility tests PASSED"; else echo "Compatibility tests FAILED"; fi
exit $fail
