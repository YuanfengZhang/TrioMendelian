# syntax=docker/dockerfile:1.7
# All source inputs are local, immutable git archives supplied as named contexts.
ARG BUILD_BASE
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
RUN mkdir -p /build/tmp /opt/xy-tools/bin /opt/xy-tools/libexec /opt/xy-tools/plugins \
    /opt/xy-tools/licenses /opt/xy-tools/revisions
# Git archives omit .git, so htslib's Git-only version-header rule is inactive.
RUN cd /src/htslib && \
    codec_version=$(sed -n 's/^AC_INIT(htscodecs, \(.*\))/\1/p' htscodecs/configure.ac) && \
    test -n "$codec_version" && \
    printf '#define HTSCODECS_VERSION_TEXT "%s"\n' "$codec_version" > htscodecs/htscodecs/version.h && \
    autoreconf -i && ./configure --disable-libcurl && make -j2 && \
    cd /src/bcftools && make -j2 HTSDIR=/src/htslib && \
    cp bcftools /opt/xy-tools/bin/ && cp plugins/mendelian2.so /opt/xy-tools/plugins/
RUN cd /src/rtg-tools && ant -Drtg.vcs.commit.revision="$RTG_SHA" rtg-tools.jar && \
    cp build/rtg-tools.jar /opt/xy-tools/libexec/
# VBT must use headers and libraries from one fixed htslib build.
RUN cd /src/vbt-htslib && autoreconf -i && ./configure --prefix=/opt/vbt-htslib --disable-libcurl && \
    make -j2 && make install
COPY --from=stratify-src /count.c /src/stratify-count/count.c
RUN cc -std=c11 -O3 -Wall -Wextra -Werror -I/opt/vbt-htslib/include /src/stratify-count/count.c \
    -L/opt/vbt-htslib/lib -lhts -pthread -o /opt/xy-tools/bin/stratify-count-native && \
    ln -s stratify-count-native /opt/xy-tools/bin/stratify-count
# The fork builds repo-root vbt against the explicit htslib prefix.
RUN cd /src/vbt && make -j2 HTSLIB_PREFIX=/opt/vbt-htslib && \
    cp vbt /opt/xy-tools/bin/
RUN printf '%s\n' '#!/bin/sh' \
    'exec java -Xmx${RTG_MEM:-1g} ${RTG_JAVA_OPTS:-} -jar /opt/xy-tools/libexec/rtg-tools.jar "$@"' \
    > /opt/xy-tools/bin/rtg && chmod +x /opt/xy-tools/bin/rtg && \
    printf '%s\n' "$BCFTOOLS_SHA" > /opt/xy-tools/revisions/bcftools && \
    printf '%s\n' "$RTG_SHA" > /opt/xy-tools/revisions/rtg-tools && \
    printf '%s\n' "$VBT_SHA" > /opt/xy-tools/revisions/vbt && \
    printf '%s\n' "$HTSLIB_SHA" > /opt/xy-tools/revisions/htslib && \
    printf '%s\n' "$VBT_HTSLIB_SHA" > /opt/xy-tools/revisions/vbt-htslib
# Keep complete license/notice texts supplied by every local source context.
RUN for project in bcftools htslib rtg-tools vbt vbt-htslib; do \
      mkdir -p /opt/xy-tools/licenses/$project; \
      for file in /src/$project/LICENSE* /src/$project/COPYING* /src/$project/NOTICE* /src/$project/THIRD-PARTY-LICENSE*; do \
        [ ! -f "$file" ] || cp "$file" /opt/xy-tools/licenses/$project/; \
      done; \
      test -n "$(ls -A /opt/xy-tools/licenses/$project)"; \
    done

RUN cp /src/htslib/htscodecs/LICENSE* /opt/xy-tools/licenses/htslib/ && \
    cp /src/vbt-htslib/htscodecs/LICENSE* /opt/xy-tools/licenses/vbt-htslib/ && \
    cp /src/rtg-tools/installer/README.txt /opt/xy-tools/licenses/rtg-tools/third-party-README.txt

FROM ${BUILD_BASE} AS runtime
ARG RUNTIME_PACKAGES
RUN test -n "$RUNTIME_PACKAGES" && \
    apt-get update && \
    apt-get install -y --no-install-recommends $RUNTIME_PACKAGES && \
    rm -rf /var/lib/apt/lists/*
COPY --from=builder /opt/xy-tools /opt/xy-tools
COPY --from=builder /opt/vbt-htslib /opt/vbt-htslib
ENV PATH=/opt/xy-tools/bin:$PATH \
    BCFTOOLS_PLUGINS=/opt/xy-tools/plugins \
    LD_LIBRARY_PATH=/opt/vbt-htslib/lib \
    TMPDIR=/work/.tmp
ARG PIPELINE_SHA
ARG BCFTOOLS_SHA
ARG HTSLIB_SHA
ARG RTG_SHA
ARG VBT_SHA
ARG VBT_HTSLIB_SHA
LABEL org.opencontainers.image.title="TrioMendelian" \
    org.opencontainers.image.source="https://github.com/YuanfengZhang/TrioAnalysis" \
    org.opencontainers.image.revision="$PIPELINE_SHA" \
    org.triomendelian.xy.policy="xy-native-v1" \
    org.triomendelian.bcftools.revision="$BCFTOOLS_SHA" \
    org.triomendelian.htslib.revision="$HTSLIB_SHA" \
    org.triomendelian.rtg-tools.revision="$RTG_SHA" \
    org.triomendelian.vbt.revision="$VBT_SHA" \
    org.triomendelian.vbt-htslib.revision="$VBT_HTSLIB_SHA"
WORKDIR /work

FROM ${HAPPY_BASE} AS py2c-builder
COPY --from=evaluate-src / /src/trio-evaluate/
COPY --from=prepare-src /prepare.c /src/stratify-prepare/prepare.c
RUN mkdir -p /build/tmp /build/bin && TMPDIR=/build/tmp HTSLIB_PREFIX=/opt/bootstrap-source/.pixi/envs/default bash /src/trio-evaluate/build.sh /build/bin/trio-evaluate && TMPDIR=/build/tmp cc -std=c11 -O3 -Wall -Wextra -Werror /src/stratify-prepare/prepare.c -o /build/bin/stratify-prepare-sort

FROM ${NATIVE_RUNTIME} AS unified
COPY --from=py2c-builder /opt/bootstrap-source/.pixi/envs/default /opt/bootstrap-source/.pixi/envs/default
COPY --from=py2c-builder /opt/happy/bin/bcftools /opt/happy/bin/tabix /opt/happy/bin/
COPY --from=py2c-builder /build/bin/ /usr/local/bin/
RUN ln -s /opt/bootstrap-source/.pixi/envs/default /opt/happy-deps
ENV TRIOMENDELIAN_ANNOTATE_PREFIX=/opt/bootstrap-source/.pixi/envs/default
