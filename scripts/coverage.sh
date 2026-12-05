#!/usr/bin/env bash
# Line coverage of the library by the tests: build and run the tests with
# --coverage, then collect the data with lcov into
# build/coverage/coverage.info, for the files in src/ only. Run it in the
# pixi environment (pixi run coverage), whose gcov matches its gfortran.
set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)
cd "$root"
out=build/coverage
flags="--coverage -O0"

fpm test --profile debug --flag "$flags"

# fpm builds each set of flags in its own build/gfortran_<hash> directory:
# take the one with the coverage data (the .gcno files)
gcno=$(find build -path 'build/gfortran_*' -name '*.gcno' | head -1)
if [[ -z $gcno ]]; then
    echo "coverage.sh: no coverage data (.gcno files) found in build/" >&2
    exit 1
fi
covdir=$(echo "$gcno" | cut -d/ -f1-2)

rm -rf "$out"
mkdir -p "$out"
lcov_opts=(--base-directory . --directory "$covdir" --ignore-errors inconsistent)
lcov --capture --initial "${lcov_opts[@]}" --output-file "$out/coverage.base"
lcov --capture "${lcov_opts[@]}" --output-file "$out/coverage.capture"
lcov --add-tracefile "$out/coverage.base" --add-tracefile "$out/coverage.capture" \
     --output-file "$out/coverage.all" --ignore-errors inconsistent
# only the library: the files in src/
lcov --extract "$out/coverage.all" "$root/src/*" \
     --output-file "$out/coverage.info" --ignore-errors inconsistent
# (the intermediate files, which also cover the tests and examples, go)
rm -f "$out/coverage.base" "$out/coverage.capture" "$out/coverage.all"
lcov --summary "$out/coverage.info" --ignore-errors inconsistent
