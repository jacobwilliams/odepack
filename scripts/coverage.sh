#!/usr/bin/env bash
# Line coverage of the library by the tests: build and run the tests with
# --coverage, and the compatibility harness (compat/run.sh, its 9 demos and
# 672 scenarios) with the library built for coverage; then collect the data
# of both with lcov into build/coverage/coverage.info, for the files in src/
# only. Run it in the pixi environment (pixi run coverage), whose gcov
# matches its gfortran.
set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)
cd "$root"
out=build/coverage
flags="--coverage -O0"

fpm test --profile debug --flag "$flags"

# the compatibility harness, with the library built for coverage (into
# compat/build/new)
mkdir -p "$out"
if ! COVERAGE=1 bash compat/run.sh > "$out/compat.log" 2>&1; then
    tail -20 "$out/compat.log" >&2
    echo "coverage.sh: the compatibility harness failed" >&2
    exit 1
fi

# fpm builds each set of flags in its own build/gfortran_<hash> directory:
# take the one with the coverage data (the .gcno files)
gcno=$(find build -path 'build/gfortran_*' -name '*.gcno' | head -1)
if [[ -z $gcno ]]; then
    echo "coverage.sh: no coverage data (.gcno files) found in build/" >&2
    exit 1
fi
covdir=$(echo "$gcno" | cut -d/ -f1-2)

rm -f "$out"/*.info "$out"/coverage.*
errs=inconsistent,source,unused,empty
for d in "$covdir" compat/build/new; do
    name=$(basename "$d")
    lcov --capture --initial --base-directory . --directory "$d" --ignore-errors "$errs" \
         --output-file "$out/$name.base"
    lcov --capture --base-directory . --directory "$d" --ignore-errors "$errs" \
         --output-file "$out/$name.capture"
done
lcov $(for f in "$out"/*.base "$out"/*.capture; do echo --add-tracefile "$f"; done) \
     --output-file "$out/coverage.all" --ignore-errors "$errs"
# only the library: the files in src/
lcov --extract "$out/coverage.all" "$root/src/*" \
     --output-file "$out/coverage.info" --ignore-errors inconsistent
# (the intermediate files, which also cover the tests and examples, go)
rm -f "$out"/*.base "$out"/*.capture "$out/coverage.all"
lcov --summary "$out/coverage.info" --ignore-errors inconsistent
