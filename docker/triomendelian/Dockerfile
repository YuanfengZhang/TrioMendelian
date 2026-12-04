# syntax=docker/dockerfile:1.7
# All source inputs are local, immutable git archives supplied as named contexts.
ARG BUILD_BASE
ARG ARROW_RUNTIME=unified
ARG NATIVE_RUNTIME=runtime
ARG HAPPY_BASE=ghcr.io/yuanfengzhang/hap.py@sha256:bb1bfade63d8af72c159170663cd77ed8f45d850525ff6987ebcc7f87b4eb15c
FROM ${BUILD_BASE} AS dependencies
ARG BCFTOOLS_SHA
ARG HTSLIB_SHA
ARG RTG_SHA
ARG VBT_SHA
ARG VBT_HTSLIB_SHA
# Pin package versions through a complete, reviewed package list at build time.
ARG BUILD_PACKAGES
RUN test -n "$BUILD_PACKAGES" && \
    apt-get update && \
    apt-get install -y --no-install-recommends $BUILD_PACKAGES && \
    rm -rf /var/lib/apt/lists/*
FROM dependencies AS builder
ARG BCFTOOLS_SHA
ARG HTSLIB_SHA
ARG RTG_SHA
ARG VBT_SHA
ARG VBT_HTSLIB_SHA
COPY --from=bcftools-src / /src/bcftools/
COPY --from=htslib-src / /src/htslib/
COPY --from=rtg-src / /src/rtg-tools/
COPY --from=vbt-src / /src/vbt/
COPY --from=vbt-htslib-src / /src/vbt-htslib/
ENV TMPDIR=/build/tmp
RUN mkdir -p /build/tmp /opt/triomendelian/bin /opt/triomendelian/libexec /opt/triomendelian/plugins \
    /opt/triomendelian/licenses /opt/triomendelian/revisions
# Git archives omit .git, so htslib's Git-only version-header rule is inactive.
RUN cd /src/htslib && \
    codec_version=$(sed -n 's/^AC_INIT(htscodecs, \(.*\))/\1/p' htscodecs/configure.ac) && \
    test -n "$codec_version" && \
    printf '#define HTSCODECS_VERSION_TEXT "%s"\n' "$codec_version" > htscodecs/htscodecs/version.h && \
    autoreconf -i && ./configure --disable-libcurl && make -j2 && \
    cd /src/bcftools && make -j2 HTSDIR=/src/htslib && \
    cp bcftools /opt/triomendelian/bin/ && cp plugins/mendelian2.so /opt/triomendelian/plugins/
RUN cd /src/rtg-tools && ant -Drtg.vcs.commit.revision="$RTG_SHA" rtg-tools.jar && \
    cp build/rtg-tools.jar /opt/triomendelian/libexec/
# VBT must use headers and libraries from one fixed htslib build.
RUN cd /src/vbt-htslib && autoreconf -i && ./configure --prefix=/opt/vbt-htslib --disable-libcurl && \
    make -j2 && make install
# The fork builds repo-root vbt against the explicit htslib prefix.
RUN cd /src/vbt && make -j2 HTSLIB_PREFIX=/opt/vbt-htslib && \
    cp vbt /opt/triomendelian/bin/
RUN printf '%s\n' '#!/bin/sh' \
    'exec java -Xmx${RTG_MEM:-1g} ${RTG_JAVA_OPTS:-} -jar /opt/triomendelian/libexec/rtg-tools.jar "$@"' \
    > /opt/triomendelian/bin/rtg && chmod +x /opt/triomendelian/bin/rtg && \
    printf '%s\n' "$BCFTOOLS_SHA" > /opt/triomendelian/revisions/bcftools && \
    printf '%s\n' "$RTG_SHA" > /opt/triomendelian/revisions/rtg-tools && \
    printf '%s\n' "$VBT_SHA" > /opt/triomendelian/revisions/vbt && \
    printf '%s\n' "$HTSLIB_SHA" > /opt/triomendelian/revisions/htslib && \
    printf '%s\n' "$VBT_HTSLIB_SHA" > /opt/triomendelian/revisions/vbt-htslib
# Keep complete license/notice texts supplied by every local source context.
RUN for project in bcftools htslib rtg-tools vbt vbt-htslib; do \
      mkdir -p /opt/triomendelian/licenses/$project; \
      for file in /src/$project/LICENSE* /src/$project/COPYING* /src/$project/NOTICE* /src/$project/THIRD-PARTY-LICENSE*; do \
        [ ! -f "$file" ] || cp "$file" /opt/triomendelian/licenses/$project/; \
      done; \
      test -n "$(ls -A /opt/triomendelian/licenses/$project)"; \
    done

RUN cp /src/htslib/htscodecs/LICENSE* /opt/triomendelian/licenses/htslib/ && \
    cp /src/vbt-htslib/htscodecs/LICENSE* /opt/triomendelian/licenses/vbt-htslib/ && \
    cp /src/rtg-tools/installer/README.txt /opt/triomendelian/licenses/rtg-tools/third-party-README.txt

FROM ${BUILD_BASE} AS runtime
ARG RUNTIME_PACKAGES
RUN test -n "$RUNTIME_PACKAGES" && \
    apt-get update && \
    apt-get install -y --no-install-recommends $RUNTIME_PACKAGES && \
    rm -rf /var/lib/apt/lists/*
COPY --from=builder /opt/triomendelian /opt/triomendelian
COPY --from=builder /opt/vbt-htslib /opt/vbt-htslib
ENV PATH=/opt/triomendelian/bin:$PATH \
    BCFTOOLS_PLUGINS=/opt/triomendelian/plugins \
    LD_LIBRARY_PATH=/opt/vbt-htslib/lib \
    TMPDIR=/work/.tmp
ARG PIPELINE_SHA
ARG BCFTOOLS_SHA
ARG HTSLIB_SHA
ARG RTG_SHA
ARG VBT_SHA
ARG VBT_HTSLIB_SHA
LABEL org.opencontainers.image.title="TrioMendelian" \
    org.opencontainers.image.source="https://github.com/YuanfengZhang/TrioMendelian" \
    org.opencontainers.image.revision="$PIPELINE_SHA" \
    org.triomendelian.xy.policy="xy-native-v1" \
    org.triomendelian.bcftools.revision="$BCFTOOLS_SHA" \
    org.triomendelian.htslib.revision="$HTSLIB_SHA" \
    org.triomendelian.rtg-tools.revision="$RTG_SHA" \
    org.triomendelian.vbt.revision="$VBT_SHA" \
    org.triomendelian.vbt-htslib.revision="$VBT_HTSLIB_SHA"
WORKDIR /work

FROM ${HAPPY_BASE} AS native-builder
COPY --from=evaluate-src / /src/trio-evaluate/
COPY --from=prepare-src /prepare.c /src/stratify-prepare/prepare.c
RUN mkdir -p /build/tmp /build/bin && TMPDIR=/build/tmp HTSLIB_PREFIX=/opt/bootstrap-source/.pixi/envs/default bash /src/trio-evaluate/build.sh /build/bin/trio-evaluate && TMPDIR=/build/tmp cc -std=c11 -O3 -Wall -Wextra -Werror /src/stratify-prepare/prepare.c -o /build/bin/stratify-prepare-sort

# Drop only development resources after native compilation, before the runtime COPY.
RUN cd /opt/bootstrap-source/.pixi/envs/default && \
    rm -rf include/boost share/cmake-4.4 lib/python3.14/site-packages/pandas/tests && \
    rm -f bin/cmake bin/ccmake bin/ctest bin/cpack lib/jvm/lib/src.zip

FROM ${NATIVE_RUNTIME} AS unified
COPY --from=native-builder /opt/bootstrap-source/.pixi/envs/default /opt/bootstrap-source/.pixi/envs/default
COPY --from=native-builder /opt/happy/bin/bcftools /opt/happy/bin/tabix /opt/happy/bin/
COPY --from=native-builder /build/bin/ /usr/local/bin/
RUN ln -s /opt/bootstrap-source/.pixi/envs/default /opt/happy-deps
ENV TRIOMENDELIAN_ANNOTATE_PREFIX=/opt/bootstrap-source/.pixi/envs/default

FROM ${ARROW_RUNTIME} AS native-arrow
ENV PATH="${PATH}:/opt/happy-deps/bin"
RUN --mount=type=bind,from=wheels,target=/wheels set -eu; \
    w=/wheels/pyarrow-24.0.0-cp314-cp314-manylinux_2_28_x86_64.whl; \
    echo "0ec237d7f7fb5331cc72ef15f7f4207a  $w" | md5sum -c -; \
    /opt/happy-deps/bin/python3 -I -m zipfile -e "$w" /opt/happy-deps/lib/python3.14/site-packages; \
    /opt/happy-deps/bin/python3 -I -c 'import pyarrow.parquet; import pyarrow as pa; assert pa.Codec.is_available("lz4")'; \
    ln -sf /opt/happy-deps/bin/python3 /usr/local/bin/python3

# Compile the GLib bindings against the same Arrow C++ libraries shipped at runtime.
FROM dependencies AS reader-builder
RUN apt-get update && apt-get install -y --no-install-recommends meson ninja-build libglib2.0-dev && rm -rf /var/lib/apt/lists/*
COPY --from=native-arrow /opt/bootstrap-source/.pixi/envs/default/lib/python3.14/site-packages/pyarrow /build/cpp/
COPY --from=arrow-src /c_glib /src/arrow/c_glib/
COPY --from=arrow-src /LICENSE.txt /NOTICE.txt /src/arrow/
COPY build-reader.sh /build/build-reader.sh
COPY --from=builder /opt/vbt-htslib /opt/vbt-htslib
COPY --from=stratify-src / /src/stratify-count/
RUN bash /build/build-reader.sh

FROM native-arrow AS release
COPY --from=reader-builder /build/runtime/ /opt/arrow-glib/lib/
COPY --from=reader-builder /src/arrow/LICENSE.txt /src/arrow/NOTICE.txt /opt/triomendelian/licenses/arrow-glib/
COPY --from=reader-builder /build/stratify-count-native /opt/triomendelian/bin/
RUN ln -sf stratify-count-native /opt/triomendelian/bin/stratify-count && \
    ldd -r /opt/triomendelian/bin/stratify-count-native > /work/count-libs && \
    grep -F libparquet-glib /work/count-libs && ! grep -E 'not found|undefined symbol' /work/count-libs && rm /work/count-libs
RUN --mount=type=bind,from=stratify-src,target=/checks python3 -I /checks/test_parquet_index.py /opt/triomendelian/bin/stratify-count /work
LABEL org.opencontainers.image.version="0.1.1"
LABEL org.triomendelian.arrow-glib.revision="31b4b6c0a0a7e7c117312d285541a21446675ec6"
