FROM community.wave.seqera.io/library/htslib_samtools@sha256:6df2a43541963ac73551a79c48bf2dbd743b37ab8dd1bdec364de1d6bc8cd7f0 AS runtime
FROM bioconductor/bioconductor_docker@sha256:5053f59de1c1a79b5a05d820ba722bae62ded0c1042e547189aa0226f111ea7e AS builder
COPY --from=runtime /opt/conda/include /opt/conda/include
COPY --from=runtime /opt/conda/lib/libhts.so* /opt/conda/lib/
COPY --from=runtime /opt/conda/lib/pkgconfig/htslib.pc /opt/conda/lib/pkgconfig/htslib.pc
COPY build.sh count.c /src/
RUN mkdir /build && TMPDIR=/build HTSLIB_PREFIX=/opt/conda /src/build.sh /build/stratify-count-native
FROM runtime
COPY --from=builder /build/stratify-count-native /usr/local/bin/
RUN ln -s stratify-count-native /usr/local/bin/stratify-count
