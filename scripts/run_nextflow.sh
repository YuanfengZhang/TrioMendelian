#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p .local/cache .local/tmp
export TMPDIR="$PWD/.local/tmp"
export NXF_HOME="${NXF_HOME:-$HOME/.nextflow}"
export NXF_OFFLINE=true NXF_DISABLE_CHECK_LATEST=true
export NXF_TEMP="$PWD/.local/tmp"
nextflow_bin="${NEXTFLOW_BIN:-nextflow}"
exec "$nextflow_bin" "$@"
