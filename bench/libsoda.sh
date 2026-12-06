#!/usr/bin/env bash
# The lsoda_* benchmarks with this library and with libsoda-cxx
# (bench/libsoda/libsoda_bench.cpp), and the speedup (base: libsoda-cxx).
#
#     bash bench/libsoda.sh [--quick] [FILTER]     (pixi run bench-libsoda)
#
# libsoda-cxx is fetched at a fixed commit into build/libsoda-cxx and built
# with $CXX (default c++) -O3. --quick and FILTER (default lsoda_) go to
# both benchmark programs. Results in build/bench/lsoda-fortran-libsoda.csv and
# build/bench/lsoda-libsoda.csv.
set -euo pipefail

REPO=https://github.com/dilawar/libsoda-cxx
COMMIT=ace1f3d207b7e1b49df96dfe965e0e204136946c
SRC=build/libsoda-cxx
OUT=build/bench
CXX=${CXX:-c++}

mkdir -p "$OUT"
if [ ! -d "$SRC/.git" ] || [ "$(git -C "$SRC" rev-parse HEAD)" != "$COMMIT" ]; then
    rm -rf "$SRC"
    git clone --quiet "$REPO" "$SRC"
    git -C "$SRC" checkout --quiet "$COMMIT"
fi

"$CXX" -std=c++17 -O3 -DNDEBUG -w -I "$SRC/src" \
    bench/libsoda/libsoda_bench.cpp "$SRC/src/LSODA.cpp" -o "$OUT/libsoda_bench"

filter=lsoda_
args=()
for a in "$@"; do
    case "$a" in
        --quick) args+=("$a") ;;
        *) filter="$a" ;;
    esac
done
fpm run --example odepack_bench --profile release -- --csv "$OUT/lsoda-fortran-libsoda.csv" ${args[@]+"${args[@]}"} "$filter"
"$OUT/libsoda_bench" --csv "$OUT/lsoda-libsoda.csv" ${args[@]+"${args[@]}"} "$filter"
python bench/compare.py "$OUT/lsoda-libsoda.csv" "$OUT/lsoda-fortran-libsoda.csv"
