#!/usr/bin/env bash
# Build one project CLI for a local install or a Conda-backed task.
set -euo pipefail
name=${1:?expected trio-evaluate or stratify-prepare-sort}
outdir=${2:?expected destination bin directory}
root=$(dirname "$(dirname "$(realpath "$0")")")
mkdir -p "$outdir"
tmp=$(mktemp -d "$outdir/.build.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
export TMPDIR=$(realpath "$tmp")
case $name in
    trio-evaluate)
        HTSLIB_PREFIX=${HTSLIB_PREFIX:-${CONDA_PREFIX:?set HTSLIB_PREFIX or activate Conda}} bash "$root/tools/trio-evaluate/build.sh" "$tmp/binary" ;;
    stratify-prepare-sort)
        "${CC:-cc}" -std=c11 -O3 -Wall -Wextra -Werror "$root/tools/stratify-prepare/prepare.c" -o "$tmp/binary" ;;
    *) echo "Unknown native CLI: $name" >&2; exit 2 ;;
esac
mv -f -- "$tmp/binary" "$outdir/$name"
