# Local native XY image

Build `triomendelian:local` from the fixed source revisions in `sources.json`. The image contains the three native SM evaluators and is built locally. Supply eight source-only BuildKit named contexts: `bcftools-src`, `htslib-src`, `rtg-src`, `vbt-src`, `vbt-htslib-src`, `stratify-src`, `evaluate-src`, and `prepare-src`. Export each fixed commit into a fresh directory and verify archive checksums. Include the pinned recursive htscodecs content in the bcftools htslib context. VBT uses the official htslib 1.22.1 release archive with its bundled htscodecs; the URL and SHA256 are in `sources.json`. Each context should contain only the required source tree.

The bcftools htslib archive omits `.git`, disabling its Git-only htscodecs version-header rule. The Dockerfile generates `HTSCODECS_VERSION_TEXT` from the archived `AC_INIT` version (1.6.7). RTG receives its revision through `-Drtg.vcs.commit.revision`. VBT builds against a separate htslib 1.22.1 prefix so headers and libraries match.

`build-versions.env` pins the Ubuntu base digest and directly requested package versions, including JDK 17 and Ant 1.10.14. Apt resolves transitive dependencies from the configured Ubuntu repositories; this is not a snapshot lock. Retain the image ID and installed-package inventory. Both htslib builds disable libcurl, so network-backed inputs need a separate dependency review.

Run from the project root with source contexts at the relative paths below. Set `PIPELINE_SHA` to the parent-project revision.

```bash
set -a
source docker/xy-tools/build-versions.env
set +a
: "${PIPELINE_SHA:?Set the parent-project revision}"
BCFTOOLS_SHA=5bc3ff0ef07aef152c9a473d3d9bb42b2d1a1d50
HTSLIB_SHA=36ef0a191cf1c9ec2b2236640384926454a503fe
RTG_SHA=28efc237da11b09ba8fddae2156666e9dc099fd0
VBT_SHA=b16d868f1e74a99f71f5b09ebf277a487b3efff4
VBT_HTSLIB_SHA=1.22.1
docker buildx build --load \
  -f docker/xy-tools/Dockerfile \
  --build-context evaluate-src=tools/trio-evaluate \
  --build-context prepare-src=tools/stratify-prepare \
  --build-context stratify-src=tools/stratify-count \
  --build-context bcftools-src=.local/resources/image-contexts/bcftools \
  --build-context htslib-src=.local/resources/image-contexts/htslib \
  --build-context rtg-src=.local/resources/image-contexts/rtg-tools \
  --build-context vbt-src=.local/resources/image-contexts/vbt \
  --build-context vbt-htslib-src=.local/resources/image-contexts/vbt-htslib \
  --build-arg BUILD_BASE="$BUILD_BASE" \
  --build-arg BUILD_PACKAGES="$BUILD_PACKAGES" \
  --build-arg RUNTIME_PACKAGES="$RUNTIME_PACKAGES" \
  --build-arg PIPELINE_SHA="$PIPELINE_SHA" \
  --build-arg BCFTOOLS_SHA="$BCFTOOLS_SHA" \
  --build-arg HTSLIB_SHA="$HTSLIB_SHA" \
  --build-arg RTG_SHA="$RTG_SHA" \
  --build-arg VBT_SHA="$VBT_SHA" \
  --build-arg VBT_HTSLIB_SHA="$VBT_HTSLIB_SHA" \
  -t triomendelian:local docker/xy-tools
```

The image provides `bcftools +mendelian2`, `rtg`, `vbt`, and the C/HTSlib BED counter (`stratify-count-native`, also available as `stratify-count`) on PATH. Revisions are under `/opt/xy-tools/revisions`; licenses and notices are under `/opt/xy-tools/licenses`. Run `scripts/test_images.sh` to check the local image interfaces. Native evaluation tests are described in [tests/native_xy/README.md](../../tests/native_xy/README.md).

Nextflow uses this image for `BCF_MENDEL`, `RTG_MENDEL`, `VBT_MENDEL`, and `STRATIFY_COUNT`. Other tasks use the images listed in [the container guide](../../docs/containers.md).

For offline candidate builds from the accepted local images, run `docker/xy-tools/build-candidate.sh triomendelian:py2c-candidate-UNIQUE`. It refuses existing tags and verifies both source image IDs. ANNOTATE and STRATIFY_PREPARE use the same unified image; only these tasks select the copied hap.py environment. For standalone use, activate the module Conda environment, run `scripts/install_py2c_cli.sh trio-evaluate "$CONDA_PREFIX/bin"` and `scripts/install_py2c_cli.sh stratify-prepare-sort "$CONDA_PREFIX/bin"`.
