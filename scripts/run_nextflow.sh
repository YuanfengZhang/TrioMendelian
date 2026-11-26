#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p .work/cache .work/tmp
export TMPDIR="$PWD/.work/tmp"
export NXF_HOME="${NXF_HOME:-$HOME/.nextflow}"
export NXF_OFFLINE=true NXF_DISABLE_CHECK_LATEST=true
export NXF_TEMP="$PWD/.work/tmp"
nextflow_bin="${NEXTFLOW_BIN:-nextflow}"
exec "$nextflow_bin" "$@"
