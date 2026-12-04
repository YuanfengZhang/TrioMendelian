#!/usr/bin/env bash
set -euo pipefail

mkdir -p /build/{pc,runtime,tmp}
export TMPDIR=/build/tmp PKG_CONFIG_PATH=/build/pc LD_LIBRARY_PATH=/build/cpp
for name in arrow arrow-compute arrow-acero arrow-csv arrow-filesystem arrow-json parquet; do
    lib=${name//-/_}
    case $name in
        arrow-csv|arrow-filesystem|arrow-json) lib=arrow ;;
    esac
    test -f "/build/cpp/lib$lib.so.2400"
    printf 'Name: %s\nDescription: PyArrow wheel library\nVersion: 24.0.0\nLibs: -L/build/cpp -l:lib%s.so.2400\nCflags: -I/build/cpp/include\n' "$name" "$lib" > "/build/pc/$name.pc"
done

meson setup /build/obj /src/arrow/c_glib \
    --prefix=/opt/arrow-glib --libdir=lib \
    --buildtype=release --wrap-mode=nofallback
ninja -C /build/obj -j4 \
    arrow-glib/libarrow-glib.so.2400.0.0 \
    parquet-glib/libparquet-glib.so.2400.0.0
meson install --no-rebuild -C /build/obj --tags runtime,devel
cp -P /opt/arrow-glib/lib/*.so.2400* /build/runtime/

export PKG_CONFIG_PATH="/opt/arrow-glib/lib/pkgconfig:$PKG_CONFIG_PATH"
export COUNT_RUNTIME_LIBDIRS=/opt/vbt-htslib/lib:/opt/arrow-glib/lib:/opt/happy-deps/lib/python3.14/site-packages/pyarrow:/opt/happy-deps/lib
HTSLIB_PREFIX=/opt/vbt-htslib HTSLIB_REQUIRED_VERSION=1.22.1 \
    bash /src/stratify-count/build.sh /build/stratify-count-native
