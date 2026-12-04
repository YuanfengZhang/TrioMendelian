# TrioMendelian runtime image

Build `triomendelian:v0.1.1` locally before running the workflow with `-profile docker`. It provides `bcftools +mendelian2`, `rtg mendelian`, and `vbt mendelian` for small variants, and the shared annotation, stratification, and reporting tools for both analysis modes. PHAB, SURVIVOR, and Jasmine run in [separate images](../../conf/containers.config).

The v0.1 image does not include the native Parquet reader; do not retag it as v0.1.1.

## Prerequisites

Run **all host commands below from the TrioMendelian repository root**, not from this Dockerfile's directory. Use Bash, Git, Docker with a running daemon, and Buildx with BuildKit named-context support. The required wheel targets Linux x86-64. The builder must have access to the Dockerfile frontend, the pinned Ubuntu and hap.py base images, and Ubuntu repositories serving the versions in [build-versions.env](build-versions.env). The base digest and the packages in `build-versions.env` (including JDK 17 and Ant) are pinned. The reader builder also installs Meson, Ninja and GLib development headers; apt resolves dependencies without a snapshot lock. No host JDK or compiler is required.

The modified evaluator sources are registered in the parent repository's [.gitmodules](../../.gitmodules). Use the recorded commits, not the current branch tips.

| Evaluator | Checkout | Public remote |
| --- | --- | --- |
| VBT | `tools/VBT-TrioAnalysis` | https://github.com/YuanfengZhang/VBT-TrioAnalysis |
| RTG Tools | `tools/rtg-tools` | https://github.com/YuanfengZhang/rtg-tools |
| bcftools | `tools/bcftools` | https://github.com/YuanfengZhang/bcftools |

Start anywhere inside a clean TrioMendelian release checkout. Change to its root and initialize the pinned sources. Run every subsequent block in this same Bash shell:

```bash
cd TrioMendelian
git submodule update --init --recursive
```

## Prepare the build contexts

The build takes nine source contexts and one wheel context. The three pipeline tool directories come from the checkout. For the remaining inputs, set these shell variables to **absolute paths** and keep the same shell for the build:

- `CTX`: a fresh empty directory for source exports.
- `HTS_REPO`, `HTSCODECS_REPO`: local samtools/htslib and samtools/htscodecs Git repositories containing the bcftools dependency commits in [sources.json](sources.json). A Git archive does not recursively include the codec sources.
- `VBT_TARBALL`: the official `htslib-1.22.1.tar.bz2` release archive at `vbt.htslib_source` in `sources.json`. It contains bundled htscodecs; a GitHub-generated repository archive is not equivalent.
- `WHEELS`: a directory containing `pyarrow-24.0.0-cp314-cp314-manylinux_2_28_x86_64.whl`. The Dockerfile checks its MD5 (`0ec237d7f7fb5331cc72ef15f7f4207a`), imports the Parquet module, and checks LZ4 support.

```bash
set -euo pipefail
: "${CTX:?}" "${HTS_REPO:?}" "${HTSCODECS_REPO:?}" "${VBT_TARBALL:?}" "${WHEELS:?}"
PIPELINE_SHA=$(git rev-parse HEAD)
BCFTOOLS_SHA=$(git rev-parse HEAD:tools/bcftools)
RTG_SHA=$(git rev-parse HEAD:tools/rtg-tools)
VBT_SHA=$(git rev-parse HEAD:tools/VBT-TrioAnalysis)
HTSLIB_SHA=36ef0a191cf1c9ec2b2236640384926454a503fe
CODECS_SHA=b9fc194f772e45bb0a1f44b08cbf8697a1384bae
VBT_HTSLIB_SHA=1.22.1
mkdir -p "$CTX"/{arrow,bcftools,rtg-tools,vbt,htslib,vbt-htslib}
export_tree() { git -C "$1" archive "$2" | tar -x -C "$3"; }
git -C tools/arrow archive 31b4b6c0a0a7e7c117312d285541a21446675ec6 c_glib LICENSE.txt NOTICE.txt | tar -x -C "$CTX/arrow"
export_tree tools/bcftools "$BCFTOOLS_SHA" "$CTX/bcftools"
export_tree tools/rtg-tools "$RTG_SHA" "$CTX/rtg-tools"
export_tree tools/VBT-TrioAnalysis "$VBT_SHA" "$CTX/vbt"
export_tree "$HTS_REPO" "$HTSLIB_SHA" "$CTX/htslib"
mkdir -p "$CTX/htslib/htscodecs"
export_tree "$HTSCODECS_REPO" "$CODECS_SHA" "$CTX/htslib/htscodecs"
tar -xjf "$VBT_TARBALL" --strip-components=1 -C "$CTX/vbt-htslib"
```

## Build and load the image

From the repository root, run the following command. `docker/triomendelian` is the build context, not the directory to change into. `--load` makes the tagged image available to the local Docker daemon.

```bash
source docker/triomendelian/build-versions.env
docker buildx build --platform linux/amd64 --load \
  -f docker/triomendelian/Dockerfile \
  --build-context "wheels=$WHEELS" \
  --build-context "arrow-src=$CTX/arrow" \
  --build-context evaluate-src=tools/trio-evaluate \
  --build-context prepare-src=tools/stratify-prepare \
  --build-context stratify-src=tools/stratify-count \
  --build-context "bcftools-src=$CTX/bcftools" \
  --build-context "htslib-src=$CTX/htslib" \
  --build-context "rtg-src=$CTX/rtg-tools" \
  --build-context "vbt-src=$CTX/vbt" \
  --build-context "vbt-htslib-src=$CTX/vbt-htslib" \
  --build-arg "BUILD_BASE=$BUILD_BASE" --build-arg "BUILD_PACKAGES=$BUILD_PACKAGES" \
  --build-arg "RUNTIME_PACKAGES=$RUNTIME_PACKAGES" --build-arg "PIPELINE_SHA=$PIPELINE_SHA" \
  --build-arg "BCFTOOLS_SHA=$BCFTOOLS_SHA" --build-arg "HTSLIB_SHA=$HTSLIB_SHA" \
  --build-arg "RTG_SHA=$RTG_SHA" --build-arg "VBT_SHA=$VBT_SHA" \
  --build-arg "VBT_HTSLIB_SHA=$VBT_HTSLIB_SHA" \
  -t triomendelian:v0.1.1 docker/triomendelian
```

## Verify the local image

Inspect the image and check the installed interfaces first. Commands passed to `docker run` below execute in the image's default `/work` directory. Retain the image ID and installed-package inventory with your build record. Component revisions and license notices are under `/opt/triomendelian/revisions` and `/opt/triomendelian/licenses` inside the image.

```bash
docker image inspect --format '{{.Id}}' triomendelian:v0.1.1
docker run --rm triomendelian:v0.1.1 sh -ec '
  for tool in bcftools rtg vbt trio-evaluate stratify-count-native stratify-count stratify-prepare-sort; do command -v "$tool"; done
  bcftools plugin -l | grep -Fx mendelian2
  python3 -I -c "import pyarrow.parquet; import pyarrow as pa; assert pa.Codec.is_available(\"lz4\")"
'
docker run --rm --network none -v "$PWD/tools/stratify-count/test_parquet_index.py:/check.py:ro" \
  triomendelian:v0.1.1 python3 -I /check.py /opt/triomendelian/bin/stratify-count /work
docker run --rm triomendelian:v0.1.1 dpkg-query -W
```

For workflow-level checks using this image, see the [nf-test instructions](../../docs/usage.md#resources-and-checks).
