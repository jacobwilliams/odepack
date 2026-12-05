#!/usr/bin/env bash
# Build fdoc (https://github.com/jacobwilliams/fdoc), the documentation
# generator, from source: cloned at a fixed version into build/fdoc/src, and
# installed as build/fdoc/bin/fdoc. Nothing is done if that version is
# already built. Run it in the pixi environment (pixi run fdoc-build), which
# has the gfortran and fpm that fdoc needs.
# (A stopgap: when fdoc is on conda-forge, it becomes a dependency in
# pixi.toml, and this script goes.)
set -euo pipefail

FDOC_VERSION=${FDOC_VERSION:-0.1.3}          # a tag of the fdoc repository
FDOC_REPO=https://github.com/jacobwilliams/fdoc.git

root=$(cd "$(dirname "$0")/.." && pwd)
dir=$root/build/fdoc
bin=$dir/bin/fdoc
stamp=$dir/VERSION

if [[ -x $bin && -f $stamp && $(cat "$stamp") == "$FDOC_VERSION" ]]; then
    echo "fdoc $FDOC_VERSION is already built: $bin"
    exit 0
fi

rm -rf "$dir"
mkdir -p "$dir"
git clone --quiet --depth 1 --branch "$FDOC_VERSION" "$FDOC_REPO" "$dir/src"
(cd "$dir/src" && fpm install --profile release --prefix "$dir")
echo "$FDOC_VERSION" > "$stamp"
echo "fdoc $FDOC_VERSION built: $bin"
