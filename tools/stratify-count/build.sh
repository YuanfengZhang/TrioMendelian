#!/usr/bin/env bash
set -euo pipefail
prefix=${HTSLIB_PREFIX:-${CONDA_PREFIX:?set HTSLIB_PREFIX to the HTSlib installation}}
out=${1:?usage: build.sh OUTPUT_EXECUTABLE}
src=${COUNT_SOURCE_DIR:-$(dirname "$(realpath "$0")")}
version=${HTSLIB_REQUIRED_VERSION:-1.23.1}
grep -Fxq "Version: $version" "$prefix/lib/pkgconfig/htslib.pc" || { echo "HTSlib $version required" >&2; exit 1; }
compiler=${CC:-cc}
if [[ -z ${CC:-} && -x $prefix/bin/x86_64-conda-linux-gnu-cc ]]; then compiler=$prefix/bin/x86_64-conda-linux-gnu-cc; fi
export PKG_CONFIG_PATH="${PKG_CONFIG_PATH:+$PKG_CONFIG_PATH:}$prefix/lib/pkgconfig"
pkg-config --print-errors --exists 'arrow-glib = 24.0.0' 'parquet-glib = 24.0.0'
read -ra cflags <<< "$(pkg-config --cflags arrow-glib parquet-glib)"
read -ra libs <<< "$(pkg-config --libs arrow-glib parquet-glib)"
"$compiler" -std=c11 -O3 -Wall -Wextra -Werror -pthread -I"$prefix/include" "${cflags[@]}" \
    "$src/count.c" "$src/parquet_index.c" -L"$prefix/lib" -Wl,--disable-new-dtags \
    -Wl,-rpath,"${COUNT_RUNTIME_LIBDIRS:-$prefix/lib}" -Wl,--allow-shlib-undefined -lhts "${libs[@]}" -o "$out"
