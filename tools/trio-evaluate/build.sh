#!/usr/bin/env bash
set -euo pipefail
prefix=${HTSLIB_PREFIX:-${CONDA_PREFIX:?set HTSLIB_PREFIX to the HTSlib installation}}
out=${1:?usage: build.sh OUTPUT_EXECUTABLE}
src=$(dirname "$(realpath "$0")")/evaluate.c
grep -Eqx 'Version: 1[.](23[.]1|24)' "$prefix/lib/pkgconfig/htslib.pc" || { echo 'HTSlib 1.23.1 or 1.24 required' >&2; exit 1; }
compiler=${CC:-cc}
if [[ -z ${CC:-} && -x $prefix/bin/x86_64-conda-linux-gnu-cc ]]; then compiler=$prefix/bin/x86_64-conda-linux-gnu-cc; fi
"$compiler" -std=c11 -O3 -Wall -Wextra -Werror -pthread -I"$prefix/include" "$src" -L"$prefix/lib" -Wl,-rpath,"$prefix/lib" -Wl,--allow-shlib-undefined -lhts -lsqlite3 -o "$out"
