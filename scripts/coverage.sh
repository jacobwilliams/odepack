#!/usr/bin/env bash
# Line coverage of the library (the files in src/), from the tests and the
# compatibility harness (compat/run.sh: its 9 demos and 672 scenarios). Run it
# in the pixi environment, whose gcov matches its gfortran:
#
#   bash scripts/coverage.sh tests     run the tests, built with --coverage
#                                      (pixi run test-coverage)
#   bash scripts/coverage.sh compat    run the compatibility harness, with the
#                                      library built with --coverage
#                                      (pixi run compat-coverage)
#   bash scripts/coverage.sh report    collect the data of both with lcov into
#                                      build/coverage/coverage.info
#                                      (pixi run coverage-report)
#   bash scripts/coverage.sh           all three (pixi run coverage)
#
# CI runs the stages as its test steps, so each suite runs only once.
set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)
cd "$root"
out=build/coverage
flags="--coverage -O0"

run_tests() {
    fpm test --profile debug --flag "$flags"
}

run_compat() {
    # (the library is built into compat/build/new)
    COVERAGE=1 bash compat/run.sh
}

report() {
    local gcno covdir d name errs
    # fpm builds each set of flags in its own build/gfortran_<hash> directory:
    # take the one with the coverage data (the .gcno files)
    gcno=$(find build -path 'build/gfortran_*' -name '*.gcno' | head -1)
    if [[ -z $gcno ]]; then
        echo "coverage.sh: no coverage data of the tests in build/ (run the tests stage first)" >&2
        exit 1
    fi
    covdir=$(echo "$gcno" | cut -d/ -f1-2)
    if ! ls compat/build/new/*.gcda > /dev/null 2>&1; then
        echo "coverage.sh: no coverage data of the harness (run the compat stage first)" >&2
        exit 1
    fi
    mkdir -p "$out"
    rm -f "$out"/*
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
}

case "${1:-all}" in
    tests) run_tests ;;
    compat) run_compat ;;
    report) report ;;
    all)
        run_tests
        run_compat
        report
        ;;
    *)
        echo "usage: coverage.sh [tests|compat|report]" >&2
        exit 2
        ;;
esac
